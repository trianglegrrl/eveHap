"""BAM/CRAM adapter for eveHap.

Extracts mtDNA allele profiles from aligned read files using pysam.
"""

from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, Iterable, List, Optional, Sequence

import pysam

from evehap.adapters.alignments import (  # noqa: F401 (rcrs_md5: imported from here)
    MTDNA_CONTIGS,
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
)
from evehap.adapters.bam_insertion_evidence import unspanned_anchors
from evehap.adapters.base import InputAdapter
from evehap.adapters.consensus import major_base
from evehap.adapters.deletions import right_align_deleted
from evehap.adapters.vcf_calls import MIN_MAJOR_ALLELE_FRACTION
from evehap.core.profile import (
    DAMAGE_FILTERED,
    DAMAGE_MASKED_BASES,
    MTDNA_LENGTH,
    AlleleObservation,
    AlleleProfile,
)
from evehap.core.roots import rcrs_sequence

if TYPE_CHECKING:
    from evehap.core.damage import DamageFilter

# Bundled rCRS reference, inside the installed package (evehap/data/).
PACKAGE_DIR = Path(__file__).parent.parent
DEFAULT_REFERENCE = PACKAGE_DIR / "data" / "reference" / "rCRS.fasta"

# Cached rCRS sequence
_RCRS_SEQUENCE: Optional[str] = None


#: Placeholder distance for a base no read showed
_NO_READ = NO_READ

#: What pysam raises for a file or region it cannot read: unreadable or truncated
#: (OSError) or a region, contig or index it refuses (ValueError) (TASKS.md B10)
PYSAM_READ_ERRORS = (OSError, ValueError)

# CIGAR operations (SAM specification): insertion, and those that consume query bases
_CIGAR_INS = 1
_CIGAR_QUERY_OPS = frozenset({0, 1, 4, 7, 8})  # M, I, S, =, X


def _is_vote(read: pysam.AlignedSegment, min_mapping_quality: int) -> bool:
    """Whether a read counts in the consensus: a mapped primary alignment at the mapping
    quality, neither a duplicate (a copy of a molecule already counted) nor QC-failed
    (TASKS.md A28; the damage estimate skips the same reads)."""
    return not (
        read.is_unmapped
        or read.is_secondary
        or read.is_supplementary
        or read.is_duplicate
        or read.is_qcfail
        or read.mapping_quality < min_mapping_quality
    )


def _masked_insertions(
    read: pysam.AlignedSegment,
    damage_filter: "DamageFilter",
    min_base_quality: int,
    read_end_length: Optional[int],
) -> int:
    """How many of the read's inserted bases the damage filter masks, of those passing
    the base quality and read-end filters (as aligned bases are counted, TASKS.md A7)."""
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
            from_end = min(index, len(sequence) - 1 - index)
            if read_end_length is not None and from_end < read_end_length:
                continue
            masked += damage_filter.should_filter(base, index, len(sequence), read.is_reverse)
        query += size if op in _CIGAR_QUERY_OPS else 0
    return masked


def _load_rcrs_sequence() -> str:
    """Load the bundled rCRS reference sequence (cached).

    Raises:
        FileNotFoundError: If the bundled reference is missing. Classifying
            without a reference gives wrong calls, so there is no fallback.
    """
    global _RCRS_SEQUENCE
    if _RCRS_SEQUENCE is None:
        if not DEFAULT_REFERENCE.is_file():
            raise FileNotFoundError(
                f"Bundled rCRS reference not found at {DEFAULT_REFERENCE}. "
                "The evehap installation is incomplete; reinstall evehap."
            )
        with open(DEFAULT_REFERENCE) as f:
            _RCRS_SEQUENCE = "".join(line.strip() for line in f if not line.startswith(">"))
    return _RCRS_SEQUENCE


def _ref_allele(ref_seq: Optional[str], pos_0based: int) -> str:
    """Reference base at a 0-based position: from the given FASTA if it covers it, else
    the bundled rCRS; ``N`` for anything but A, C, G, T (rCRS 3107)."""
    source = ref_seq if ref_seq and pos_0based < len(ref_seq) else _load_rcrs_sequence()
    base = source[pos_0based].upper() if pos_0based < len(source) else "N"
    return base if base in "ACGT" else "N"


class BAMAdapter(InputAdapter):
    """Adapter for BAM/CRAM aligned read files.

    Uses pysam to efficiently extract allele observations from
    aligned reads covering the mitochondrial genome.
    """

    def __init__(
        self,
        reference_path: Optional[str] = None,
        min_base_quality: int = 20,
        min_mapping_quality: int = 20,
        min_depth: int = 1,
        adaptive_quality: bool = False,
        filter_read_ends: bool = False,
        read_end_length: int = 3,
        min_major_fraction: float = MIN_MAJOR_ALLELE_FRACTION,
    ) -> None:
        """Initialize BAM adapter.

        Args:
            reference_path: Reference FASTA. A CRAM is decoded with it if it is not the
                bundled rCRS; otherwise with the bundled rCRS under the CRAM's own contig
                name (``evehap.adapters.alignments.open_alignments``)
            min_base_quality: Minimum base quality to include (default: 20)
            min_mapping_quality: Minimum mapping quality to include (default: 20)
            min_depth: Reads needed to call a position (default: 1); below it the
                position is uncovered
            adaptive_quality: Automatically lower quality thresholds for low-coverage samples
            filter_read_ends: Exclude bases within read_end_length of read start/end (default: False)
            read_end_length: Number of bases to filter from read ends (default: 3)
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
        self.adaptive_quality = adaptive_quality
        self.filter_read_ends = filter_read_ends
        self.read_end_length = read_end_length
        self.min_major_fraction = min_major_fraction

    def can_handle(self, file_path: str) -> bool:
        """Check if file is a BAM or CRAM."""
        return file_path.endswith((".bam", ".cram"))

    @property
    def format_name(self) -> str:
        """Return format name."""
        return "BAM"

    def extract_profile(
        self,
        file_path: str,
        damage_filter: Optional["DamageFilter"] = None,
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

        # Extract sample ID from filename
        sample_id = bam_path.stem
        # Remove common suffixes like .chrM
        for suffix in [".chrM", ".MT", ".chrMT", ".mito"]:
            if sample_id.endswith(suffix):
                sample_id = sample_id[: -len(suffix)]
                break

        profile = AlleleProfile(sample_id=sample_id, source_format=self.format_name)

        with open_alignments(file_path, self._cram_reference(), region) as bam:
            # Find the mtDNA contig
            mt_contig = self._find_mtdna_contig(bam, region)
            if mt_contig is None:
                raise ValueError(f"Could not find mtDNA contig. Tried: {region}, {MTDNA_CONTIGS}")

            # Get reference length
            ref_lengths = dict(zip(bam.references, bam.lengths, strict=True))
            mt_length = ref_lengths.get(mt_contig, MTDNA_LENGTH)

            # Get reference sequence for determining ref allele
            ref_seq = self._get_reference_sequence(bam, mt_contig, mt_length)

            # If adaptive quality is enabled, estimate coverage first to adjust thresholds
            effective_base_quality = self.min_base_quality
            effective_mapping_quality = self.min_mapping_quality
            if self.adaptive_quality:
                # Quick pass with low thresholds to estimate coverage
                try:
                    quick_coverage = bam.count_coverage(
                        mt_contig,
                        start=0,
                        stop=mt_length,
                        quality_threshold=5,  # Very low threshold for estimation
                        read_callback=lambda read: _is_vote(read, 5),
                    )
                    # Calculate coverage fraction
                    a_quick, c_quick, g_quick, t_quick = quick_coverage
                    covered_positions = sum(
                        1
                        for i in range(mt_length)
                        if (a_quick[i] + c_quick[i] + g_quick[i] + t_quick[i]) > 0
                    )
                    coverage_fraction = covered_positions / mt_length

                    # Adjust thresholds based on coverage
                    if coverage_fraction < 0.25:
                        effective_base_quality = 10
                        effective_mapping_quality = 10
                    elif coverage_fraction < 0.50:
                        effective_base_quality = 15
                        effective_mapping_quality = 15
                    # Otherwise use provided thresholds
                except PYSAM_READ_ERRORS:
                    # If estimation fails, use provided thresholds
                    pass

            # If damage filter is provided or read-end filtering is enabled,
            # we need to iterate through reads to track read position and strand
            if damage_filter is not None or self.filter_read_ends:
                # Initialize position counters: [A, C, G, T] counts for each position
                position_counts: List[List[int]] = [[0, 0, 0, 0] for _ in range(mt_length)]
                # Bases the damage filter ignored, reported with the result (TASKS.md A7)
                masked_bases = 0
                # Per position and base, the fewest bases to a read end among the reads
                # counted for that base (core/backoff.py: damage-like support)
                end_distances: List[List[int]] = [[_NO_READ] * 4 for _ in range(mt_length)]

                # Iterate through reads to count alleles with damage filtering
                for read in bam.fetch(mt_contig, 0, mt_length):
                    # Apply read-level filters (use effective threshold if adaptive)
                    map_qual_threshold = (
                        effective_mapping_quality
                        if self.adaptive_quality
                        else self.min_mapping_quality
                    )
                    if not _is_vote(read, map_qual_threshold):
                        continue

                    query_seq = read.query_sequence
                    query_quals = read.query_qualities
                    if not query_seq:
                        continue

                    read_len = len(query_seq)
                    is_reverse = read.is_reverse

                    # Get aligned pairs (query_pos, ref_pos)
                    aligned_pairs = read.get_aligned_pairs(matches_only=False)

                    for query_pos, ref_pos in aligned_pairs:
                        if ref_pos is None or ref_pos < 0 or ref_pos >= mt_length:
                            continue
                        if query_pos is None or query_pos < 0 or query_pos >= len(query_seq):
                            continue

                        # Check base quality (use effective threshold if adaptive)
                        base_qual_threshold = (
                            effective_base_quality
                            if self.adaptive_quality
                            else self.min_base_quality
                        )
                        if query_quals and query_quals[query_pos] < base_qual_threshold:
                            continue

                        base = query_seq[query_pos].upper()
                        if base not in "ACGT":
                            continue

                        # Check if this base should be filtered due to read-end position
                        if self.filter_read_ends:
                            # Calculate distance from read ends
                            if is_reverse:
                                dist_from_5prime = read_len - 1 - query_pos
                                dist_from_3prime = query_pos
                            else:
                                dist_from_5prime = query_pos
                                dist_from_3prime = read_len - 1 - query_pos

                            # Filter bases within read_end_length of either end
                            if (
                                dist_from_5prime < self.read_end_length
                                or dist_from_3prime < self.read_end_length
                            ):
                                continue  # Skip this base (at read end)

                        # Check if this base should be filtered due to damage
                        if damage_filter is not None:
                            if damage_filter.should_filter(base, query_pos, read_len, is_reverse):
                                masked_bases += 1
                                continue  # Skip this base (damage pattern)

                        # Count this base
                        base_idx = {"A": 0, "C": 1, "G": 2, "T": 3}[base]
                        position_counts[ref_pos][base_idx] += 1
                        from_end = min(query_pos, read_len - 1 - query_pos)
                        if from_end < end_distances[ref_pos][base_idx]:
                            end_distances[ref_pos][base_idx] = from_end

                    if damage_filter is not None:
                        masked_bases += _masked_insertions(
                            read,
                            damage_filter,
                            effective_base_quality,
                            self.read_end_length if self.filter_read_ends else None,
                        )

                if damage_filter is not None:
                    profile.metadata[DAMAGE_FILTERED] = True
                    profile.metadata[DAMAGE_MASKED_BASES] = masked_bases
                counts: Sequence[Sequence[int]] = position_counts
                distances: Optional[Sequence[Sequence[int]]] = end_distances
            else:
                # Fast path: use count_coverage when no damage filter
                # This returns 4 arrays (A, C, G, T) of coverage at each position
                try:
                    # Use effective thresholds if adaptive quality is enabled
                    base_qual_threshold = (
                        effective_base_quality if self.adaptive_quality else self.min_base_quality
                    )
                    map_qual_threshold = (
                        effective_mapping_quality
                        if self.adaptive_quality
                        else self.min_mapping_quality
                    )
                    coverage = bam.count_coverage(
                        mt_contig,
                        start=0,
                        stop=mt_length,
                        quality_threshold=base_qual_threshold,
                        read_callback=lambda read: _is_vote(read, map_qual_threshold),
                    )
                except PYSAM_READ_ERRORS as e:
                    raise ValueError(f"Failed to count coverage for {mt_contig}: {e}") from e

                # coverage is a tuple of 4 arrays: (A, C, G, T)
                counts, distances = list(zip(*coverage, strict=True)), None

            filters = ReadFilters(
                is_vote=lambda read: _is_vote(read, effective_mapping_quality),
                min_base_quality=effective_base_quality,
                read_end_length=self.read_end_length if self.filter_read_ends else None,
                damage_filter=damage_filter,
            )
            try:
                indels = count_indel_regions(bam, mt_contig, mt_length, filters)
            except PYSAM_READ_ERRORS as e:
                raise ValueError(f"Failed to read indels for {mt_contig}: {e}") from e
            self._add_sites(profile, counts, ref_seq, distances, indels)

        return profile

    def _add_sites(
        self,
        profile: AlleleProfile,
        counts: Iterable[Sequence[int]],
        ref_seq: Optional[str],
        end_distances: Optional[Sequence[Sequence[int]]],
        indels: IndelCounts,
    ) -> None:
        """Call each position from its (A, C, G, T) read counts (TASKS.md A19), and the
        insertions and deletions the reads carry (A21, ``evehap.adapters.bam_indels``).

        Where reads carry an indel, a position's counts are those of the reads spanning
        the indel's region, with deleted reads as a fifth allele (``-``). A position below
        ``min_depth`` is left uncovered. A site ``major_base`` does not call (a tie, or
        more discordant reads than ``min_major_fraction`` and the one-read allowance
        permit) is recorded as heteroplasmic (reported, unobserved), as in VCF input. A
        run of deleted positions is moved to its 3'-most placement, as in FASTA and VCF
        input. ``end_distances`` (per position and base, the fewest bases to a read end)
        gives a called site its ``read_end_distance``.
        """
        observed: Dict[int, AlleleObservation] = {}
        for pos_0based, bases in enumerate(counts):
            site: Sequence[int] = indels.counts.get(pos_0based, (*bases, 0))
            distances = None
            if end_distances is not None:
                distances = indels.end_distances.get(pos_0based, end_distances[pos_0based])
            total = sum(site)
            if total == 0 or total < self.min_depth:
                continue
            called = major_base(site, self.min_major_fraction)
            obs = self._observation(pos_0based, site, ref_seq)
            if called is None:
                profile.add_heteroplasmic_site(obs, [obs.position])
            else:
                end_distance = distances[called] if distances is not None else None
                observed[obs.position] = replace(obs, read_end_distance=end_distance)
        self._add_called(profile, observed, indels)

    def _add_called(
        self,
        profile: AlleleProfile,
        observed: Dict[int, AlleleObservation],
        indels: IndelCounts,
    ) -> None:
        """Add the called sites, deletion runs at their 3'-most placement, and the
        insertions. Where the reads disagree about a deletion, only the positions
        they disagree at are unobserved (heteroplasmic sites, ``_add_sites``), each
        sequence being read once against rCRS (``evehap.adapters.region_alleles``); so
        is an anchor whose insertion is not called. Outside the regions, an anchor
        too few reads span the repeat of is not known to have no insertion
        (``evehap.adapters.bam_insertion_evidence``)."""
        kept = {p: o for p, o in observed.items() if p not in profile.unobserved_positions}
        unobserved = frozenset(profile.unobserved_positions)
        for obs in right_align_deleted(kept, rcrs_sequence(), unobserved=unobserved).values():
            profile.add_observation(obs)
        profile.observes_insertions = True
        inserted, unknown = call_insertions(indels, self.min_depth, self.min_major_fraction)
        for anchor, inserted_bases in inserted.items():
            profile.add_insertion(anchor, inserted_bases)
        for anchor in unknown:
            profile.mark_unobserved(anchor)
        in_regions = {p for low, high in indels.regions for p in range(low, high + 1)}
        anchors = sorted(profile.covered_positions - in_regions)
        rcrs = rcrs_sequence()
        changed = {
            p: o.major_allele
            for p, o in profile.observations.items()
            if o.major_allele != rcrs[p - 1]
        }
        profile.unknown_insertions = unspanned_anchors(
            indels.segments, anchors, self.min_depth, changed
        )

    def _observation(
        self, pos_0based: int, site: Sequence[int], ref_seq: Optional[str]
    ) -> AlleleObservation:
        """The observation of a site from its reads per allele of ALLELES."""
        total = sum(site)
        return AlleleObservation(
            position=pos_0based + 1,
            ref_allele=_ref_allele(ref_seq, pos_0based),
            alleles={allele: n / total for allele, n in zip(ALLELES, site, strict=True) if n},
            depth=total,
            quality=None,
            source=self.format_name,
        )

    def _cram_reference(self) -> Optional[str]:
        """The FASTA to decode a CRAM with: ``reference_path`` unless it is the bundled
        rCRS, whose sequence name (``rCRS``) no CRAM contig has (TASKS.md B15)."""
        if not self.reference_path:
            return None
        if Path(self.reference_path).resolve() == DEFAULT_REFERENCE.resolve():
            return None
        return self.reference_path

    def _find_mtdna_contig(self, bam: pysam.AlignmentFile, preferred: str) -> Optional[str]:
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

    def _get_reference_sequence(
        self, bam: pysam.AlignmentFile, contig: str, length: int
    ) -> Optional[str]:
        """Get reference sequence for the contig if available.

        Args:
            bam: Open pysam AlignmentFile
            contig: Contig name
            length: Expected sequence length

        Returns:
            Reference sequence string or None if not available
        """
        # If we have a reference file, try to get the sequence
        if self.reference_path:
            try:
                with pysam.FastaFile(self.reference_path) as fasta:
                    if contig in fasta.references:
                        result: str = fasta.fetch(contig)
                        return result
            except PYSAM_READ_ERRORS:  # unreadable reference: the data gives the bases
                pass

        # Otherwise return None - we'll infer from the data
        return None
