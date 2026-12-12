"""BAM/CRAM adapter for eveHap.

Extracts mtDNA allele profiles from aligned read files using pysam.
"""

import os
import shlex
from collections.abc import Iterable, Sequence
from dataclasses import replace
from pathlib import Path
from typing import (
    TYPE_CHECKING,
    Any,
    NamedTuple,
)

import pysam

from evehap.adapters.alignments import (  # noqa: F401 (rcrs_md5: imported from here)
    MIN_BASE_QUALITY,
    MTDNA_CONTIGS,
    elongation,
    find_rcrs_contig,
    open_alignments,
    rcrs_md5,
)
from evehap.adapters.bam_indels import (
    ALLELES,
    NO_READ,
    IndelCounts,
    ReadFilters,
    call_insertions,
    count_indel_regions,
    origin_insertions,
)
from evehap.adapters.bam_insertion_evidence import unspanned_anchors
from evehap.adapters.base import InputAdapter
from evehap.adapters.consensus import major_base
from evehap.adapters.contigs import is_mtdna_name, no_mtdna_contig
from evehap.adapters.deletions import right_align_deleted
from evehap.adapters.vcf_calls import MIN_MAJOR_ALLELE_FRACTION
from evehap.core.minor_haplotype import DAMAGE_REMOVED_MIXED_SITES
from evehap.core.mixed_sites import is_heteroplasmy
from evehap.core.profile import (
    DAMAGE_FILTERED,
    DAMAGE_MASKED_BASES,
    MTDNA_LENGTH,
    READS_FORMAT,
    AlleleObservation,
    AlleleProfile,
)
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from evehap.resources import RCRS_FASTA

if TYPE_CHECKING:
    from evehap.core.damage import DamageFilter

#: Reads needed to call a position unless --min-depth says otherwise
DEFAULT_MIN_DEPTH = 1


#: Placeholder distance for a base no read showed
_NO_READ = NO_READ

#: What pysam raises for a file or region it cannot read: unreadable or truncated
#: (OSError) or a region, contig or index it refuses (ValueError) (TASKS.md B10)
PYSAM_READ_ERRORS = (OSError, ValueError)

#: Read-group sample names (SM) that name no sample, compared in lower case: a BAM with
#: only these is named after its file
PLACEHOLDER_SAMPLE_NAMES = frozenset({"", "sample", "sm", "unknown", "na"})
#: Warning: the read groups name several samples; the reads of all were classified as one
POOLED_SAMPLES = "POOLED_SAMPLES"
#: Warning: the read groups' sample name is a file name (FILE_NAME_SUFFIXES)
SAMPLE_NAME_IS_FILE_NAME = "SAMPLE_NAME_IS_FILE_NAME"
#: Endings (any case) that make a read-group sample name a file name: a FASTQ or an
#: alignment file, as 27 of 100 AADR BAMs name theirs (AL_JK_2067_S0_L005_R1_001.fastq)
FILE_NAME_SUFFIXES = (
    *(f".{fastq}{packed}" for fastq in ("fastq", "fq") for packed in ("", ".gz", ".bz2", ".zst")),
    ".bam",
    ".sam",
    ".cram",
)
#: Suffixes (any case) dropped from a file name to give the sample ID; none ends another, so
#: their order does not matter (a.chrMT is a, not a.chr). The pipelines' sample ids strip the
#: same (TASKS.md L15)
SAMPLE_SUFFIXES = (".chrM", ".MT", ".chrMT", ".mito")
#: Share of the called positions differing from rCRS above which the reads are refused
#: as aligned to another sequence of rCRS's length (a reference rotated to start
#: elsewhere, such as GATK's chrM shifted by 8000 bases): any rotation differs at about
#: 70%, a human genome at under 1% (about 100 positions), damage and sequencing errors
#: at low depth add a few percent
MAX_RCRS_DIFFERENCE = 0.25
#: Called positions needed before the share is judged
MIN_JUDGED_POSITIONS = 200
#: Index of each base in a position's counts
BASE_INDEX = {"A": 0, "C": 1, "G": 2, "T": 3}

# CIGAR operations (SAM specification): insertion, and those that consume query bases
_CIGAR_INS = 1
_CIGAR_QUERY_OPS = frozenset({0, 1, 4, 7, 8})  # M, I, S, =, X


def _is_vote(read: pysam.AlignedSegment, min_mapping_quality: int, elongation: int = 0) -> bool:
    """Whether a read counts in the consensus: a mapped primary alignment at the mapping
    quality, neither a duplicate (a copy of a molecule already counted) nor QC-failed
    (TASKS.md A28; the damage estimate skips the same reads). On an elongated contig
    (``elongation`` > 0) a read below the mapping quality counts too if it is only
    unplaced between its two copies (``is_repeat_twin``)."""
    if (
        read.is_unmapped
        or read.is_secondary
        or read.is_supplementary
        or read.is_duplicate
        or read.is_qcfail
    ):
        return False
    if read.mapping_quality >= min_mapping_quality:
        return True
    return elongation > 0 and is_repeat_twin(read, elongation)


def is_repeat_twin(read: pysam.AlignedSegment, elongation: int) -> bool:
    """Whether a read lies wholly in the repeated part of an elongated contig (rCRS's
    first ``elongation`` bases, at 1 and again past 16569) and its one other hit is its
    own copy there, 16,569 positions away: the aligner could not choose between two
    placements of the same rCRS positions, which is why its mapping quality is low.
    CircularMapper's RealignSAMFile reads such a read the same way (TASKS.md H10). The
    copy is told by bwa's XA tag (one hit, on the same contig and strand, 16,569 away), or by XT:A:R
    with X0 2 (two best hits) without XA."""
    start, end = read.reference_start, read.reference_end
    if end is None:
        return False
    in_first = 0 <= start and end <= elongation
    in_copy = MTDNA_LENGTH <= start and end <= MTDNA_LENGTH + elongation
    if not (in_first or in_copy):
        return False
    if read.has_tag("XA"):
        hits = [hit for hit in str(read.get_tag("XA")).split(";") if hit]
        if len(hits) != 1:
            return False
        fields = hits[0].split(",")
        if len(fields) < 2 or fields[0] != read.reference_name:
            return False
        try:
            signed = int(fields[1])
        except ValueError:
            return False
        same_strand = (signed < 0) == read.is_reverse  # XA gives the strand as the sign
        return same_strand and abs(abs(signed) - 1 - start) == MTDNA_LENGTH
    return (
        read.has_tag("XT")
        and read.get_tag("XT") == "R"
        and read.has_tag("X0")
        and read.get_tag("X0") == 2
    )


def _masked_insertions(
    read: pysam.AlignedSegment,
    damage_filter: "DamageFilter",
    min_base_quality: int,
) -> int:
    """How many of the read's inserted bases the damage filter masks, of those passing
    the base quality filter (as aligned bases are counted, TASKS.md A7)."""
    sequence = read.query_sequence or ""
    qualities = read.query_qualities
    masked, query = 0, 0
    for op, size in read.cigartuples or []:
        for index in range(query, query + size) if op == _CIGAR_INS else ():
            base = sequence[index].upper()
            if base not in "ACGT" or (
                qualities is not None and qualities[index] < min_base_quality
            ):
                continue
            masked += damage_filter.should_filter(base, index, len(sequence), read.is_reverse)
        query += size if op in _CIGAR_QUERY_OPS else 0
    return masked


def _ref_allele(pos_0based: int) -> str:
    """The bundled rCRS's base at a 0-based position, whatever FASTA a CRAM was decoded
    with; ``N`` for anything but A, C, G, T (rCRS 3107)."""
    source = rcrs_sequence()
    base = source[pos_0based].upper() if pos_0based < len(source) else "N"
    return base if base in "ACGT" else "N"


def _consensus(counts: Sequence[Sequence[int]]) -> str:
    """The commonest base at each position of the pileup's (A, C, G, T) counts, rCRS's
    where no read shows one (the first of a tie)."""
    reference = rcrs_sequence()
    bases = []
    for position, site in enumerate(counts):
        best = max(range(len(BASE_INDEX)), key=lambda k: site[k])
        fallback = reference[position] if position < len(reference) else "N"
        bases.append("ACGT"[best] if site[best] else fallback)
    return "".join(bases)


class Thresholds(NamedTuple):
    """Base and mapping quality a base and its read need to be counted, and the
    contig's elongation (``alignments.elongation``: 0 for rCRS) the mapping quality is
    waived in for a read between its two copies (``_is_vote``)."""

    base: int
    mapping: int
    elongation: int = 0


def _read_group_samples(header: dict[str, Any]) -> set[str]:
    """The sample names of the header's read groups, placeholders left out."""
    names = {str(group.get("SM", "")).strip() for group in header.get("RG", [])}
    return {name for name in names if name.lower() not in PLACEHOLDER_SAMPLE_NAMES}


def _sample_id(path: Path, header: dict[str, Any] | None = None) -> str:
    """The sample ID: the ``SM`` of the header's read groups when they name exactly one
    sample (TASKS.md B11), a placeholder (PLACEHOLDER_SAMPLE_NAMES) not counted;
    otherwise (none, or several pooled in one file: POOLED_SAMPLES) the file name
    without its extension or a contig suffix (SAMPLE_SUFFIXES, in any case); a stem that is
    the suffix alone (.chrM.bam) is kept, as stripping it would leave no id."""
    samples = _read_group_samples(header or {})
    if len(samples) == 1:
        return samples.pop()
    stem = path.stem
    for suffix in SAMPLE_SUFFIXES:
        if stem.lower().endswith(suffix.lower()):
            return stem[: -len(suffix)] or stem
    return stem


#: The index files samtools index writes beside an alignment file (FILE.bam.bai); some
#: tools write FILE.bai (FILE.csi, FILE.crai), which are looked for too
INDEX_SUFFIXES = (".bai", ".csi", ".crai")


def _read_failure(
    bam: pysam.AlignmentFile, action: str, contig: str, error: Exception
) -> InputError:
    """Why the reads of ``contig`` could not be read for ``action``, and what to do: index
    a file without an index (pysam ignores one it cannot read), else check the file
    (TASKS.md M7)."""
    path = os.fsdecode(bam.filename)
    quoted = shlex.quote(path)
    if not bam.has_index():
        named = [Path(path + suffix) for suffix in INDEX_SUFFIXES]
        named += [Path(path).with_suffix(suffix) for suffix in INDEX_SUFFIXES]
        if any(index.exists() for index in named):
            return InputError(
                f"{path}: its index cannot be read, so the reads on {contig!r} cannot be "
                f"fetched; make the index again with samtools index {quoted}"
            )
        return InputError(
            f"{path}: the file has no index, so the reads on {contig!r} cannot be fetched; "
            f"index it with samtools index {quoted} and run again"
        )
    return InputError(
        f"{path}: failed to {action} on {contig!r}: {error}; check the file with samtools "
        f"quickcheck {quoted}"
    )


def _count_coverage(
    bam: pysam.AlignmentFile, contig: str, length: int, thresholds: Thresholds
) -> list[tuple[int, ...]]:
    """For each position the reads per base (A, C, G, T), by pysam's count_coverage.

    Raises:
        ValueError: If the BAM cannot be counted
    """
    try:
        coverage = bam.count_coverage(
            contig,
            start=0,
            stop=length,
            quality_threshold=thresholds.base,
            read_callback=lambda read: _is_vote(read, thresholds.mapping, thresholds.elongation),
        )
    except PYSAM_READ_ERRORS as e:
        raise _read_failure(bam, "count coverage", contig, e) from e
    counts = [list(site) for site in zip(*coverage, strict=True)]
    _add_past_end(bam, contig, length, thresholds, counts)
    return [tuple(site) for site in counts]


def _add_past_end(
    bam: pysam.AlignmentFile,
    contig: str,
    length: int,
    thresholds: Thresholds,
    counts: list[list[int]],
) -> None:
    """Add to ``counts`` the bases of reads aligned past the contig's end, at positions 1
    onwards: the genome is circular, and a tool that maps to an extended reference and
    moves the reads back (CircularMapper) leaves a read across the origin running past
    16569 (TASKS.md H4). pysam's count_coverage stops at the contig's end.

    Raises:
        InputError: If the BAM cannot be read
    """
    try:
        for read in bam.fetch(contig, length - 1):  # to the contig's end
            if read.reference_end is None or read.reference_end <= length:
                continue
            if (
                not _is_vote(read, thresholds.mapping, thresholds.elongation)
                or not read.query_sequence
            ):
                continue
            qualities = read.query_qualities
            for query_pos, ref_pos in read.get_aligned_pairs(matches_only=True):
                base = read.query_sequence[query_pos].upper()
                if ref_pos < length or base not in BASE_INDEX:
                    continue
                if qualities is not None and qualities[query_pos] < thresholds.base:
                    continue
                counts[ref_pos % length][BASE_INDEX[base]] += 1
    except PYSAM_READ_ERRORS as e:
        raise _read_failure(bam, "count coverage", contig, e) from e


def _count_read(
    read: pysam.AlignedSegment,
    counts: list[list[int]],
    distances: list[list[int]],
    min_base_quality: int,
    damage_filter: "DamageFilter | None",
) -> int:
    """Add the read's aligned bases passing the filters to ``counts`` and
    ``distances`` (this run's accumulators); return how many the damage filter masked.
    Bases aligned past the contig's end are positions 1 onwards (``_add_past_end``)."""
    sequence = read.query_sequence or ""
    qualities = read.query_qualities
    masked = 0
    for query_pos, aligned_pos in read.get_aligned_pairs(matches_only=True):
        ref_pos = aligned_pos % len(counts)
        base = sequence[query_pos].upper()
        if (qualities and qualities[query_pos] < min_base_quality) or base not in BASE_INDEX:
            continue
        from_end = min(query_pos, len(sequence) - 1 - query_pos)
        if damage_filter is not None and damage_filter.should_filter(
            base, query_pos, len(sequence), read.is_reverse
        ):
            masked += 1
            continue
        counts[ref_pos][BASE_INDEX[base]] += 1
        distances[ref_pos][BASE_INDEX[base]] = min(distances[ref_pos][BASE_INDEX[base]], from_end)
    return masked


def _without_damaged_minority(
    site: Sequence[int], on_reverse: Sequence[int], damage_filter: "DamageFilter"
) -> tuple[tuple[int, ...], int]:
    """A site's reads per allele with the minority bases that are a damage-type change
    from its majority left out (``DamageFilter.is_damage_change``, TASKS.md I14), and how
    many were. ``on_reverse`` counts the site's bases on reverse reads. The majority is the
    commonest base, ahead of every other allele; a tie, or a deletion ahead, drops
    nothing."""
    ranked = sorted(range(len(site)), key=lambda i: site[i], reverse=True)
    first = ranked[0]
    if first >= len(BASE_INDEX) or not site[first] or site[ranked[1]] == site[first]:
        return tuple(site), 0
    major = "ACGT"[first]
    kept = list(site)
    for allele, base in enumerate("ACGT"):
        reverse = on_reverse[allele]
        forward = site[allele] - reverse
        kept[allele] -= forward * damage_filter.is_damage_change(major, base, False)
        kept[allele] -= reverse * damage_filter.is_damage_change(major, base, True)
    return tuple(kept), sum(site) - sum(kept)


def _refuse_if_not_rcrs(path: str, profile: AlleleProfile, by_length: str = "") -> None:
    """Refuse reads whose called bases differ from rCRS at more than MAX_RCRS_DIFFERENCE
    of MIN_JUDGED_POSITIONS or more positions: they were aligned to another sequence of
    rCRS's length, whose header has no M5 to tell it (TASKS.md H4). ``by_length`` names
    a contig taken as an elongated rCRS by its length alone, which the message then
    blames (TASKS.md H10).

    Raises:
        InputError: Naming the file and the share
    """
    rcrs = rcrs_sequence()
    called = [o for o in profile.observations.values() if o.major_allele in BASE_INDEX]
    if len(called) < MIN_JUDGED_POSITIONS:
        return
    differing = sum(1 for o in called if o.major_allele != rcrs[o.position - 1])
    if differing / len(called) > MAX_RCRS_DIFFERENCE and by_length:
        raise InputError(
            f"{path}: {differing:,} of the {len(called):,} positions the reads show differ "
            f"from rCRS (over {MAX_RCRS_DIFFERENCE:.0%}): the contig {by_length!r}, taken as "
            "the mtDNA by its length alone as CircularMapper's elongated rCRS, is another "
            "sequence. Name the mtDNA contig chrM or MT, or realign to rCRS: chrM of hg38, "
            "or MT of GRCh37."
        )
    if differing / len(called) > MAX_RCRS_DIFFERENCE:
        raise InputError(
            f"{path}: {differing:,} of the {len(called):,} positions the reads show differ "
            f"from rCRS (over {MAX_RCRS_DIFFERENCE:.0%}): the reads were aligned to another "
            "sequence of rCRS's length, such as a reference rotated to start elsewhere "
            "(GATK's chrM shifted by 8000 bases). Realign to rCRS: chrM of hg38, or MT of "
            "GRCh37."
        )


class BAMAdapter(InputAdapter):
    """Adapter for BAM/CRAM aligned read files.

    Uses pysam to efficiently extract allele observations from
    aligned reads covering the mitochondrial genome.
    """

    def __init__(
        self,
        reference_path: str | None = None,
        min_base_quality: int = MIN_BASE_QUALITY,
        min_mapping_quality: int = 20,
        min_depth: int = DEFAULT_MIN_DEPTH,
        min_major_fraction: float = MIN_MAJOR_ALLELE_FRACTION,
    ) -> None:
        """Initialize BAM adapter.

        Args:
            reference_path: The FASTA a CRAM is decoded with, which must hold the CRAM's
                contig by name; None or the bundled rCRS: the bundled rCRS under the CRAM's
                own contig name (``evehap.adapters.alignments.open_alignments``). Reference
                bases are always the bundled rCRS's. The command line passes None
            min_base_quality: Minimum base quality to include (default: 20)
            min_mapping_quality: Minimum mapping quality to include (default: 20)
            min_depth: Reads needed to call a position (default: 1); below it the
                position is uncovered
            min_major_fraction: Share of the reads the commonest base needs for a call
                (default 0.9, as for VCF input); below 1.0 one discordant read is
                tolerated from 4 reads up whatever the share, at 1.0 every read must
                agree (``evehap.adapters.consensus``). A site
                not called, or a tie, is heteroplasmic and unobserved

        Raises:
            ValueError: If min_depth is below 1 or min_major_fraction not in (0.5, 1]
        """
        if min_depth < 1:
            raise ValueError(f"min_depth must be at least 1, got {min_depth}")
        if not 0.5 < min_major_fraction <= 1.0:
            raise ValueError(f"min_major_fraction must be in (0.5, 1], got {min_major_fraction}")
        self.reference_path = reference_path
        self.min_base_quality = min_base_quality
        self.min_mapping_quality = min_mapping_quality
        self.min_depth = min_depth
        self.min_major_fraction = min_major_fraction

    def can_handle(self, file_path: str) -> bool:
        """Check if file is a BAM or CRAM."""
        return file_path.endswith((".bam", ".cram"))

    @property
    def format_name(self) -> str:
        """Return format name."""
        return READS_FORMAT

    def extract_profile(
        self,
        file_path: str,
        damage_filter: "DamageFilter | None" = None,
        region: str = "chrM",
        **kwargs: Any,
    ) -> AlleleProfile:
        """Extract profile from BAM/CRAM.

        Uses pysam to count alleles at each position, applying quality filters.
        Optionally applies damage filtering for ancient DNA.

        Args:
            file_path: Path to BAM/CRAM file
            region: Genomic region to extract (default: chrM)
            damage_filter: Optional damage filter for ancient DNA

        Returns:
            AlleleProfile extracted from the BAM

        Raises:
            FileNotFoundError: If BAM file doesn't exist
            ValueError: If mtDNA contig cannot be found
        """
        bam_path = Path(file_path)
        if not bam_path.exists():
            raise FileNotFoundError(f"BAM file not found: {file_path}")
        with open_alignments(file_path, self._cram_reference(), region) as bam:
            profile = self._new_profile(bam_path, bam.header.to_dict())
            mt_contig = self._find_mtdna_contig(bam, region)
            if mt_contig is None:
                raise no_mtdna_contig(file_path, list(bam.references))
            # rCRS's length; an elongated contig's positions past it are 1 onwards
            # (``_add_past_end``; ``contigs.elongation``, TASKS.md H10)
            mt_length = MTDNA_LENGTH
            extra = max(elongation(bam.get_reference_length(mt_contig)), 0)
            thresholds = Thresholds(self.min_base_quality, self.min_mapping_quality, extra)
            counted = self._counted(bam, mt_contig, mt_length, thresholds, damage_filter)
            counts, on_reverse, distances, masked = counted
            consensus = _consensus(counts)
            indels = self._count_indels(
                bam, mt_contig, mt_length, thresholds, damage_filter, consensus
            )
            masked += self._add_sites(profile, counts, distances, indels, on_reverse, damage_filter)
            if damage_filter is not None:
                profile.metadata[DAMAGE_FILTERED] = True
                profile.metadata[DAMAGE_MASKED_BASES] = masked
            by_length = mt_contig if extra > 0 and not is_mtdna_name(mt_contig) else ""
        _refuse_if_not_rcrs(file_path, profile, by_length)
        return profile

    def _new_profile(self, bam_path: Path, header: dict[str, Any]) -> AlleleProfile:
        """An empty profile named from the header's read groups (else the file), with a
        warning if they name several samples, or one whose name is the file's."""
        profile = AlleleProfile(
            sample_id=_sample_id(bam_path, header), source_format=self.format_name
        )
        samples = _read_group_samples(header)
        if len(samples) > 1:
            profile.input_warnings.append(POOLED_SAMPLES)
        if len(samples) == 1 and profile.sample_id.lower().endswith(FILE_NAME_SUFFIXES):
            profile.input_warnings.append(SAMPLE_NAME_IS_FILE_NAME)
        return profile

    def _counted(
        self,
        bam: pysam.AlignmentFile,
        contig: str,
        length: int,
        thresholds: Thresholds,
        damage_filter: "DamageFilter | None",
    ) -> tuple[
        Sequence[Sequence[int]],
        Sequence[Sequence[int]] | None,
        Sequence[Sequence[int]] | None,
        int,
    ]:
        """For each position the reads per base, those on reverse reads and the fewest
        bases to a read end per base (both None without ``damage_filter``), and the bases
        the damage filter masked: read by read with ``damage_filter`` (``_count_reads``),
        else by the pileup (``_count_coverage``)."""
        if damage_filter is not None:
            return self._count_reads(bam, contig, length, thresholds, damage_filter)
        return _count_coverage(bam, contig, length, thresholds), None, None, 0

    def _count_reads(
        self,
        bam: pysam.AlignmentFile,
        contig: str,
        length: int,
        thresholds: Thresholds,
        damage_filter: "DamageFilter | None",
    ) -> tuple[list[list[int]], list[list[int]], list[list[int]], int]:
        """Read by read, for each position the reads per base (A, C, G, T), those of
        them on reverse reads (``_without_damaged_minority``), the fewest bases to a read
        end per base (core/backoff.py: damage-like support), and the bases the damage
        filter masked (TASKS.md A7), with the damage filter applied."""
        forward: list[list[int]] = [[0, 0, 0, 0] for _ in range(length)]
        reverse: list[list[int]] = [[0, 0, 0, 0] for _ in range(length)]
        distances: list[list[int]] = [[_NO_READ] * 4 for _ in range(length)]
        masked = 0
        for read in bam.fetch(contig):  # an elongated contig's past 16569 too
            if (
                not _is_vote(read, thresholds.mapping, thresholds.elongation)
                or not read.query_sequence
            ):
                continue
            strand = reverse if read.is_reverse else forward
            masked += _count_read(read, strand, distances, thresholds.base, damage_filter)
            if damage_filter is not None:
                masked += _masked_insertions(read, damage_filter, thresholds.base)
        counts = [
            [f + r for f, r in zip(*site, strict=True)]
            for site in zip(forward, reverse, strict=True)
        ]
        return counts, reverse, distances, masked

    def _count_indels(
        self,
        bam: pysam.AlignmentFile,
        contig: str,
        length: int,
        thresholds: Thresholds,
        damage_filter: "DamageFilter | None",
        consensus: str,
    ) -> IndelCounts:
        """The indel regions counted from the reads (``evehap.adapters.bam_indels``),
        ``consensus`` the sample's bases by the pileup (``_consensus``)."""
        filters = ReadFilters(
            is_vote=lambda read: _is_vote(read, thresholds.mapping, thresholds.elongation),
            min_base_quality=thresholds.base,
            damage_filter=damage_filter,
            consensus=consensus,
        )
        try:
            return count_indel_regions(bam, contig, length, filters)
        except PYSAM_READ_ERRORS as e:
            raise _read_failure(bam, "read indels", contig, e) from e

    def _add_sites(
        self,
        profile: AlleleProfile,
        counts: Iterable[Sequence[int]],
        end_distances: Sequence[Sequence[int]] | None,
        indels: IndelCounts,
        on_reverse: Sequence[Sequence[int]] | None = None,
        damage_filter: "DamageFilter | None" = None,
    ) -> int:
        """Call each position from its (A, C, G, T) read counts (TASKS.md A19), and the
        insertions and deletions the reads carry (A21, ``evehap.adapters.bam_indels``);
        return how many minority bases ``damage_filter`` left out.

        Where reads carry an indel, a position's counts are those of the reads spanning
        the indel's region, with deleted reads as a fifth allele (``-``). A position below
        ``min_depth`` is left uncovered. A site ``major_base`` does not call (a tie, or
        more discordant reads than ``min_major_fraction`` and the one-read allowance
        permit) is recorded as heteroplasmic (reported, unobserved), as in VCF input. A
        run of deleted positions is moved to its 3'-most placement, as in FASTA and VCF
        input. ``end_distances`` (per position and base, the fewest bases to a read end)
        gives a called site its ``read_end_distance``. With ``damage_filter`` (and
        ``on_reverse``, the counts on reverse reads), minority bases that are a damage-type
        change from the site's majority are left out first (``_without_damaged_minority``),
        in a region's counts as in a single base's.
        """
        observed: dict[int, AlleleObservation] = {}
        dropped = 0
        removed_mixed = 0
        for pos_0based, bases in enumerate(counts):
            filtered = self._filtered_site(pos_0based, bases, indels, on_reverse, damage_filter)
            site, left_out, removed = filtered
            dropped += left_out
            removed_mixed += removed
            distances = None
            if end_distances is not None:
                distances = indels.end_distances.get(pos_0based, end_distances[pos_0based])
            total = sum(site)
            if total == 0 or total < self.min_depth:
                continue
            called = major_base(site, self.min_major_fraction)
            obs = self._observation(pos_0based, site)
            if called is None:
                profile.add_heteroplasmic_site(obs, [obs.position])
            else:
                end_distance = distances[called] if distances is not None else None
                observed[obs.position] = replace(obs, read_end_distance=end_distance)
        self._add_called(profile, observed, indels)
        if damage_filter is not None:
            profile.metadata[DAMAGE_REMOVED_MIXED_SITES] = removed_mixed
        return dropped

    def _filtered_site(
        self,
        pos_0based: int,
        bases: Sequence[int],
        indels: IndelCounts,
        on_reverse: Sequence[Sequence[int]] | None,
        damage_filter: "DamageFilter | None",
    ) -> tuple[Sequence[int], int, bool]:
        """A position's reads per allele (its indel region's where reads carry an indel),
        with ``damage_filter``'s minority bases left out (``_without_damaged_minority``);
        how many were left out, and whether leaving them out took a mixed site away."""
        site: Sequence[int] = indels.counts.get(pos_0based, (*bases, 0))
        if damage_filter is None or on_reverse is None:
            return site, 0, False
        reverse = indels.reverse_counts.get(pos_0based, on_reverse[pos_0based])
        filtered, left_out = _without_damaged_minority(site, reverse, damage_filter)
        removed = bool(left_out) and self._is_mixed(pos_0based, site)
        return filtered, left_out, removed and not self._is_mixed(pos_0based, filtered)

    def _is_mixed(self, pos_0based: int, site: Sequence[int]) -> bool:
        """Whether a site with these reads per allele is a mixed site, as
        ``evehap.core.mixed_sites`` counts one (TASKS.md H3)."""
        if sum(site) < max(self.min_depth, 1):
            return False
        obs = self._observation(pos_0based, site)
        called = major_base(site, self.min_major_fraction) is not None
        return is_heteroplasmy(obs) and (not called or obs.is_heteroplasmic)

    def _add_called(
        self,
        profile: AlleleProfile,
        observed: dict[int, AlleleObservation],
        indels: IndelCounts,
    ) -> None:
        """Add the called sites, deletion runs at their 3'-most placement, and the
        insertions. Where the reads disagree about a deletion, only the positions
        they disagree at are unobserved (heteroplasmic sites, ``_add_sites``), each
        sequence being read once against rCRS (``evehap.adapters.region_alleles``). An
        anchor whose insertion is not called keeps its base, its insertion unknown
        (``unknown_insertions``); so, outside the regions, does an anchor too few reads
        span the repeat of (``evehap.adapters.bam_insertion_evidence``)."""
        kept = {p: o for p, o in observed.items() if p not in profile.unobserved_positions}
        unobserved = frozenset(profile.unobserved_positions)
        for obs in right_align_deleted(kept, rcrs_sequence(), unobserved=unobserved).values():
            profile.add_observation(obs)
        profile.observes_insertions = True
        inserted, unknown = call_insertions(indels, self.min_depth, self.min_major_fraction)
        inserted, at_origin = origin_insertions(inserted, indels.origin_anchors)
        unknown = unknown | at_origin
        for anchor, inserted_bases in inserted.items():
            profile.add_insertion(anchor, inserted_bases)
        rcrs = rcrs_sequence()
        in_regions = {  # one across the origin ends past 16569
            (p - 1) % len(rcrs) + 1 for low, high in indels.regions for p in range(low, high + 1)
        }
        anchors = sorted(profile.covered_positions - in_regions)
        changed = {
            p: o.major_allele
            for p, o in profile.observations.items()
            if o.major_allele != rcrs[p - 1]
        }
        profile.unknown_insertions = (
            profile.unknown_insertions
            | unknown
            | unspanned_anchors(indels.segments, anchors, self.min_depth, changed, indels.across)
        )

    def _observation(self, pos_0based: int, site: Sequence[int]) -> AlleleObservation:
        """The observation of a site from its reads per allele of ALLELES."""
        total = sum(site)
        return AlleleObservation(
            position=pos_0based + 1,
            ref_allele=_ref_allele(pos_0based),
            alleles={allele: n / total for allele, n in zip(ALLELES, site, strict=True) if n},
            depth=total,
            quality=None,
            source=self.format_name,
        )

    def _cram_reference(self) -> str | None:
        """The FASTA to decode a CRAM with: ``reference_path`` unless it is the bundled
        rCRS, whose sequence name (``rCRS``) no CRAM contig has (TASKS.md B15)."""
        if not self.reference_path:
            return None
        if Path(self.reference_path).resolve() == RCRS_FASTA:
            return None
        return self.reference_path

    def _find_mtdna_contig(self, bam: pysam.AlignmentFile, preferred: str) -> str | None:
        """Find the mtDNA contig name in the BAM file: the first known name that is rCRS
        (``find_rcrs_contig``, TASKS.md B16).

        Args:
            bam: Open pysam AlignmentFile
            preferred: Preferred contig name to try first

        Returns:
            Contig name or None if not found

        Raises:
            ValueError: If no known mtDNA contig is rCRS
        """
        return find_rcrs_contig(bam, preferred)
