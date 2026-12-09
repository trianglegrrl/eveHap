"""FASTA adapter for eveHap.

Extracts mtDNA allele profiles from FASTA consensus sequences.
Uses alignment-aware comparison to handle insertions/deletions
relative to the rCRS reference.
"""

import gzip
import shlex
import zlib
from pathlib import Path
from typing import (
    TYPE_CHECKING,
    Any,
    Dict,
    FrozenSet,
    Iterable,
    Iterator,
    List,
    NamedTuple,
    Optional,
    Set,
    TextIO,
    Tuple,
)

from evehap.adapters.base import InputAdapter, SampleProfile
from evehap.adapters.deletions import placements_across_codes, right_align_deleted
from evehap.adapters.fasta_junction import junction
from evehap.adapters.fasta_placement import (
    COMPLETE_GENOME_SLACK,
    MAX_UNANCHORED_LENGTH,
    ROTATED,
    Placement,
    place,
)
from evehap.adapters.samples import read_sample, select_samples
from evehap.adapters.vcf import GZIP_MAGIC
from evehap.core.indels import right_align_insertion
from evehap.core.profile import INSERTED_BASES, MTDNA_LENGTH, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from evehap.output.result import AMBIGUOUS_BASE

if TYPE_CHECKING:
    from evehap.core.damage import DamageFilter

# IUPAC ambiguity codes for nucleotides
# Maps each ambiguity code to the bases it represents
IUPAC_CODES: Dict[str, str] = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",  # Treat U as T
    "R": "AG",  # purine
    "Y": "CT",  # pyrimidine
    "S": "GC",  # strong
    "W": "AT",  # weak
    "K": "GT",  # keto
    "M": "AC",  # amino
    "B": "CGT",  # not A
    "D": "AGT",  # not C
    "H": "ACT",  # not G
    "V": "ACG",  # not T
    "N": "",  # any/unknown - treat as missing
    "-": "",  # gap - treat as missing
    ".": "",  # gap - treat as missing
}

# Characters an aligned FASTA uses for a gap
ALIGNMENT_GAPS = ("-", ".")

#: Most bases of one record kept while a FASTA is read (TASKS.md B5): about 600 mtDNA
#: genomes, far above a genome padded with a megabase of N (still read), far below a
#: nuclear chromosome (46 Mb and up) given by mistake, whose bases are then not held
MAX_RECORD_BASES = 10_000_000
#: Characters read at a time from a FASTA line, so that a record on one unwrapped line
#: is held a piece at a time
READ_CHUNK = 64 * 1024

# A file whose records are all shorter than this share of the genome looks like the
# fragments of one sample (TASKS.md B4); each is still classified as its own sample
FRAGMENT_FRACTION = 0.5

# Reference positions not observed at each end of a fragment. Its ends are free, so the
# bases between an end and a nearby indel are cheaper to misplace than to open a gap for:
# the 8281-8289 deletion read as reference from a record starting at 8271, or as 8279C
# from one starting at 8270. Measured over fragments starting or ending 0-40 bases from
# the common length variants (309.1C, 315.1C, 16193.1C, 8281-8289d, ...) and 200 random
# indels of 1-10 bases (insertions as tandem duplications, the hardest kind): misreads
# reached the 18th position from an end for the common variants and the 40th for a
# 10-base duplication; with 40 none is left (17,138 fragments)
FRAGMENT_END_MARGIN = 40
# Matching bases a margin's gapless run starts with. A fragment end misplaced to avoid
# a gap (shifted past a 20-30 base duplication) mismatches about
# half its bases, so it rarely holds 8 matches in a row: none of 31,428 fragments with
# an indel or duplication of 1-30 bases 0-80 bases from an end is misread at 8 or 12.
# Human sequence with dense variants (L lineages' control region) holds 8 sooner than
# 12: of 1,500 windows of 100-300 bases, 127 lose more than 5 positions beyond the
# margins at 8, 245 at 12
MARGIN_SEED = 8
#: Warning code: no base of a fragment lay beyond its end margins
FRAGMENT_ENDS_ONLY = "FRAGMENT_ENDS_ONLY"


class FASTAAdapter(InputAdapter):
    """Adapter for FASTA consensus sequences.

    Extracts allele profiles by aligning sample sequences to the rCRS
    reference and extracting variants from the alignment. This properly
    handles insertions and deletions in the sample sequence.

    Uses BioPython's PairwiseAligner for global alignment when needed,
    with a fast path for sequences that are already aligned (exact length
    match with few differences).
    """

    # Threshold for naive comparison: if fewer differences than this,
    # assume the sequence is pre-aligned and skip alignment
    NAIVE_DIFF_THRESHOLD = 100

    def __init__(
        self,
        reference_path: str,
        sequence_index: int = 0,
        force_alignment: bool = False,
        sample_id: Optional[str] = None,
    ) -> None:
        """Initialize FASTA adapter.

        Args:
            reference_path: Path to rCRS reference FASTA
            sequence_index: Which sequence ``extract_profile`` reads from a multi-FASTA
                (default: 0)
            force_alignment: If True, always use alignment even for exact-length sequences
            sample_id: The one sequence ``extract_profiles`` reads (None: every one)
        """
        self.reference_path = reference_path
        self.sequence_index = sequence_index
        self.force_alignment = force_alignment
        self.sample_id = sample_id
        self._ref_sequence: Optional[str] = None
        self._aligners: Dict[bool, Any] = {}

    def can_handle(self, file_path: str) -> bool:
        """Check if file is a FASTA."""
        return file_path.endswith((".fasta", ".fa", ".fna"))

    @property
    def format_name(self) -> str:
        """Return format name."""
        return "FASTA"

    def _get_aligner(self, fragment: bool = False) -> Any:
        """Get or create the pairwise aligner.

        Uses settings optimized for mtDNA comparison:
        - Global alignment (end-to-end); for a ``fragment``, reference bases before or
          after the sample are free (semi-global), so that it lies where it matches
          (TASKS.md B4). Not for a complete genome: an N-masked one scores better as
          one long insertion than as its N mismatches once the reference ends are free
        - Strong gap penalties (indels are rare in mtDNA)
        """
        if fragment not in self._aligners:
            from Bio.Align import PairwiseAligner

            aligner = PairwiseAligner()
            # Global alignment
            aligner.mode = "global"
            # Scoring: favor matches, penalize gaps heavily
            aligner.match_score = 2
            aligner.mismatch_score = -1
            aligner.open_gap_score = -10
            aligner.extend_gap_score = -0.5
            if fragment:
                _free_reference_ends(aligner)
            self._aligners = {**self._aligners, fragment: aligner}
        return self._aligners[fragment]

    def _get_reference(self) -> str:
        """Get reference sequence, loading if needed."""
        if self._ref_sequence is None:
            self._ref_sequence = self._load_reference()
        return self._ref_sequence

    def _count_naive_differences(self, ref: str, sample: str) -> int:
        """Count differences using naive position-by-position comparison.

        Used to determine if alignment is needed.
        """
        max_len = min(len(ref), len(sample))
        return sum(1 for i in range(max_len) if ref[i].upper() != sample[i].upper())

    def _needs_alignment(self, ref_sequence: str, sample_sequence: str) -> bool:
        """Determine if alignment is needed.

        Returns False (skip alignment) if:
        - force_alignment is False
        - Sequence lengths match exactly
        - Naive comparison shows few differences

        This provides a fast path for pre-aligned sequences.
        """
        if self.force_alignment:
            return True

        # If lengths differ, alignment is definitely needed
        if len(sample_sequence) != len(ref_sequence):
            return True

        # For exact-length sequences, check naive difference count
        naive_diffs = self._count_naive_differences(ref_sequence, sample_sequence)
        return naive_diffs > self.NAIVE_DIFF_THRESHOLD

    def _align_sequences(self, ref: str, sample: str, fragment: bool = False) -> Tuple[str, str]:
        """Align sample to reference using global pairwise alignment.

        Args:
            ref: Reference sequence
            sample: Sample sequence
            fragment: Align semi-globally (free reference ends): the sample is a fragment

        Returns:
            Tuple of (aligned_ref, aligned_sample) with gaps inserted
        """
        aligner = self._get_aligner(fragment)

        # The first optimal alignment. Not len(alignments): that counts every optimal
        # alignment, and raised OverflowError past 2**63 for a reverse complement (B4)
        best = next(iter(aligner.align(ref.upper(), sample.upper())), None)
        if best is None:
            raise ValueError("Failed to align sequences")

        # Extract aligned sequences
        # The alignment object can be indexed to get the aligned sequences
        aligned_ref = ""
        aligned_sample = ""

        # Walk through alignment blocks
        ref_pos = 0
        sample_pos = 0

        for (ref_start, ref_end), (sample_start, sample_end) in zip(
            best.aligned[0], best.aligned[1], strict=True
        ):
            # Add gaps for any unaligned prefix in reference
            while ref_pos < ref_start:
                aligned_ref += ref[ref_pos]
                aligned_sample += "-"
                ref_pos += 1

            # Add gaps for any unaligned prefix in sample
            while sample_pos < sample_start:
                aligned_ref += "-"
                aligned_sample += sample[sample_pos]
                sample_pos += 1

            # Add aligned block
            aligned_ref += ref[ref_start:ref_end]
            aligned_sample += sample[sample_start:sample_end]
            ref_pos = ref_end
            sample_pos = sample_end

        # Add any trailing unaligned portions
        while ref_pos < len(ref):
            aligned_ref += ref[ref_pos]
            aligned_sample += "-"
            ref_pos += 1

        while sample_pos < len(sample):
            aligned_ref += "-"
            aligned_sample += sample[sample_pos]
            sample_pos += 1

        return aligned_ref, aligned_sample

    def _extract_variants_from_alignment(
        self,
        aligned_ref: str,
        aligned_sample: str,
        sample_id: str,
        rotation: int = 0,
        fragment: bool = False,
        unknown: FrozenSet[int] = frozenset(),
    ) -> AlleleProfile:
        """The profile of an aligned sample: an observation for each reference position
        it covers, deletion runs at their 3'-most placement, and its insertions. For a
        ``fragment``, reference positions before the sample's first aligned base or
        after its last are not observed, and sample bases beyond them are not
        insertions: the record does not reach there (TASKS.md B4); nor are the
        FRAGMENT_END_MARGIN positions within each end, which may hide a nearby indel.

        Args:
            aligned_ref: Aligned reference sequence (with gaps)
            aligned_sample: Aligned sample sequence (with gaps)
            sample_id: Sample identifier
            rotation: 0-based reference index at which ``aligned_ref`` starts (a
                reference rotated for a record read around the origin)
            fragment: The sample is a fragment, not a complete genome
            unknown: Anchors whose inserted bases are unobserved, not an insertion
        """
        span = _aligned_span(aligned_ref, aligned_sample) if fragment else (0, len(aligned_ref))
        observed, inserted = self._walk_alignment(aligned_ref, aligned_sample, rotation, span)
        margins = _end_margins(aligned_ref, aligned_sample, span, rotation) if fragment else set()
        profile = AlleleProfile(sample_id=sample_id, source_format=self.format_name)
        profile.mixed_site_warning = AMBIGUOUS_BASE
        # The alignment shows every inserted base, so no insertion means none
        profile.observes_insertions = True
        aligned = _placed_deletions(profile, observed)
        _add_calls(profile, [obs for obs in aligned if obs.position not in margins])
        length = len(aligned_ref) - aligned_ref.count("-")
        _add_insertions(profile, inserted, margins, length, unknown)
        return profile

    def _walk_alignment(
        self, aligned_ref: str, aligned_sample: str, rotation: int, span: Tuple[int, int]
    ) -> Tuple[Dict[int, AlleleObservation], Dict[int, str]]:
        """The observation at each reference position of the alignment columns in
        ``span``, and the bases inserted after each (insertions before the first
        reference position have no anchor), by 1-based position on the unrotated
        reference."""
        first, last = span
        length = len(aligned_ref) - aligned_ref.count("-")
        observed: Dict[int, AlleleObservation] = {}
        inserted: Dict[int, str] = {}
        ref_pos = 0  # 1-based position in aligned_ref of the last reference base seen
        columns = zip(aligned_ref.upper(), aligned_sample.upper(), strict=True)
        for i, (ref_base, sample_base) in enumerate(columns):
            inside = first <= i <= last
            if ref_base == "-":
                if ref_pos > 0 and sample_base != "-" and inside:
                    anchor = (ref_pos - 1 + rotation) % length + 1
                    inserted[anchor] = inserted.get(anchor, "") + sample_base
                continue
            ref_pos += 1
            # a base at rCRS's placeholder N (3107) is kept: core/tree_spellings.py
            known = ref_base in "ACGT" or sample_base in "ACGT"
            alleles = _alleles(sample_base) if inside and known else None
            if alleles is not None:
                position = (ref_pos - 1 + rotation) % length + 1
                observed[position] = AlleleObservation(
                    position=position,
                    ref_allele=ref_base,
                    alleles=alleles,
                    depth=None,
                    quality=None,
                    source=self.format_name,
                )
        return observed, inserted

    def _extract_variants_naive(
        self,
        ref_sequence: str,
        sample_sequence: str,
        sample_id: str,
    ) -> AlleleProfile:
        """Extract variants using naive position-by-position comparison.

        Used as fast path when sequences are already aligned (same length,
        few differences).

        Args:
            ref_sequence: Reference sequence
            sample_sequence: Sample sequence
            sample_id: Sample identifier

        Returns:
            AlleleProfile with observations
        """
        profile = AlleleProfile(
            sample_id=sample_id,
            source_format=self.format_name,
        )
        profile.mixed_site_warning = AMBIGUOUS_BASE
        # An unaligned sequence of rCRS length with few differences has no insertion.
        # A gapped (pre-aligned) one may have had its insertion columns removed.
        profile.observes_insertions = not any(gap in sample_sequence for gap in ALIGNMENT_GAPS)

        max_len = min(len(ref_sequence), len(sample_sequence))
        observed: Dict[int, AlleleObservation] = {}

        for pos_0based in range(max_len):
            pos_1based = pos_0based + 1

            ref_base = ref_sequence[pos_0based].upper()
            sample_base = sample_sequence[pos_0based].upper()

            # Skip a reference that is not a standard base, but for a base at rCRS's
            # placeholder N (3107): core/tree_spellings.py
            if ref_base not in "ACGT" and sample_base not in "ACGT":
                continue

            # Handle deletion marker
            if sample_base == "-":
                alleles = {"-": 1.0}
            else:
                # Resolve IUPAC code
                resolved_bases = IUPAC_CODES.get(sample_base, "")

                if not resolved_bases:
                    continue

                if len(resolved_bases) == 1:
                    alleles = {resolved_bases: 1.0}
                else:
                    freq = 1.0 / len(resolved_bases)
                    alleles = dict.fromkeys(resolved_bases, freq)

            observed[pos_1based] = AlleleObservation(
                position=pos_1based,
                ref_allele=ref_base,
                alleles=alleles,
                depth=None,
                quality=None,
                source=self.format_name,
            )

        _add_calls(profile, _placed_deletions(profile, observed))
        return profile

    def extract_profile(
        self,
        file_path: str,
        damage_filter: Optional["DamageFilter"] = None,
        **kwargs: Any,
    ) -> AlleleProfile:
        """Extract profile from FASTA.

        Uses alignment-aware comparison to properly handle insertions
        and deletions in the sample sequence. Falls back to naive
        comparison for pre-aligned sequences (exact length match with
        few differences) for efficiency.

        Args:
            file_path: Path to FASTA file
            damage_filter: Optional damage filter (not typically used for FASTA)

        Returns:
            AlleleProfile extracted from the FASTA

        Raises:
            FileNotFoundError: If FASTA or reference file doesn't exist
            ValueError: If FASTA is empty or invalid
        """
        self._check_paths(file_path)
        sample_id, sample_sequence = self._load_sample_sequence(file_path)
        return self._profile(sample_id, sample_sequence)

    def extract_profiles(
        self, file_path: str, damage_filter: Optional["DamageFilter"] = None
    ) -> Iterator[SampleProfile]:
        """Every sequence of the FASTA (or the adapter's ``sample_id`` only), one at a
        time, in file order (TASKS.md B3). A sequence that cannot be read, or whose id is
        on another header too, is yielded with its error.

        Raises:
            FileNotFoundError: If the FASTA or the reference does not exist
            ValueError: If it has no sequences, or none with the adapter's ``sample_id``
        """
        self._check_paths(file_path)
        ids = [record.id for record in _records(file_path)]
        selected = {s.file_index: s for s in select_samples(file_path, ids, self.sample_id)}
        for index, record in enumerate(_records(file_path)):
            chosen = selected.get(index)
            if chosen is not None:
                error = chosen.error if chosen.error is not None else record.error
                yield self._sample_profile(record.id, record.sequence, error)

    def _sample_profile(self, sample_id: str, sequence: str, error: Optional[str]) -> SampleProfile:
        """The sequence's profile, or ``error`` or the reason it cannot be read."""
        if error is not None:
            return SampleProfile(sample_id, error=error)
        return read_sample(sample_id, lambda: self._profile(sample_id, sequence))

    def _check_paths(self, file_path: str) -> None:
        """Raise FileNotFoundError if the FASTA or the reference does not exist."""
        if not Path(file_path).exists():
            raise FileNotFoundError(f"FASTA file not found: {file_path}")
        if not Path(self.reference_path).exists():
            raise FileNotFoundError(f"Reference file not found: {self.reference_path}")

    def _profile(self, sample_id: str, sample_sequence: str) -> AlleleProfile:
        """The profile of one sample sequence, aligned to the reference if needed.

        A reverse-complemented record is read turned, and a record that runs past the
        reference's end is aligned to the reference rotated to its start (``place``);
        the profile's warnings say so (TASKS.md B4).
        """
        ref_sequence = self._get_reference()
        if len(sample_sequence) > MAX_UNANCHORED_LENGTH:  # end Ns show nothing: not aligned
            sample_sequence = sample_sequence.strip("Nn")
        placement = place(sample_sequence, ref_sequence)
        sequence, rotation = placement.sequence, placement.rotation
        if placement.cut is not None:
            return self._cut_genome_profile(sample_id, placement)
        if rotation or self._needs_alignment(ref_sequence, sequence):
            fragment = len(sequence) < len(ref_sequence) - COMPLETE_GENOME_SLACK
            reference = ref_sequence[rotation:] + ref_sequence[:rotation]
            aligned_ref, aligned_sample = self._align_sequences(reference, sequence, fragment)
            profile = self._extract_variants_from_alignment(
                aligned_ref, aligned_sample, sample_id, rotation, fragment
            )
            ends_only = fragment and not profile.covered_positions and _has_bases(sequence)
            profile.input_warnings.extend((FRAGMENT_ENDS_ONLY,) * ends_only)
        else:
            # Use fast naive extraction
            profile = self._extract_variants_naive(ref_sequence, sequence, sample_id)
        profile.input_warnings.extend(placement.warnings)
        return profile

    def _cut_genome_profile(self, sample_id: str, placement: Placement) -> AlleleProfile:
        """The profile of a complete genome cut at an anchor (``place``): its own start
        and end meet inside the alignment, where bases inserted are not known to be the
        genome's and are unobserved; ROTATED if it runs across the origin."""
        ref_sequence, rotation = self._get_reference(), placement.rotation
        reference = ref_sequence[rotation:] + ref_sequence[:rotation]
        aligned_ref, aligned_sample = self._align_sequences(reference, placement.sequence)
        start = (len(placement.sequence) - (placement.cut or 0)) % len(placement.sequence)
        ends = junction(aligned_ref, aligned_sample, rotation, start)
        profile = self._extract_variants_from_alignment(
            aligned_ref, aligned_sample, sample_id, rotation, unknown=ends.insertions
        )
        profile.input_warnings.extend(placement.warnings + (ROTATED,) * ends.crosses)
        return profile

    def file_notes(self, file_path: str) -> List[str]:
        """A warning when the file has several records and every one is shorter than
        FRAGMENT_FRACTION of the genome: they look like the fragments of one sample.
        Each is still classified as its own sample (TASKS.md B4)."""
        lengths = [len(record.sequence) for record in _records(file_path)]
        genome = len(self._get_reference())
        if len(lengths) < 2 or max(lengths) >= FRAGMENT_FRACTION * genome:
            return []
        return [
            f"{file_path}: all {len(lengths)} records are shorter than "
            f"{FRAGMENT_FRACTION:.0%} of the {genome:,}-bp genome; they look like "
            "fragments. Each record is classified as its own sample: join the fragments "
            "of one sample into one record to classify them together"
        ]

    def _load_reference(self) -> str:
        """Load reference sequence from FASTA.

        Returns:
            Reference sequence string
        """
        sequences = self._parse_fasta(self.reference_path)
        if not sequences:
            raise InputError(f"No sequences found in reference: {self.reference_path}")

        # Return first sequence
        return list(sequences.values())[0]

    def _load_sample_sequence(self, file_path: str) -> tuple:
        """Load sample sequence from FASTA.

        Args:
            file_path: Path to FASTA file

        Returns:
            Tuple of (sample_id, sequence)
        """
        sequences = self._parse_fasta(file_path)
        if not sequences:
            raise InputError(f"No sequences found in: {file_path}")

        # Get sequence by index
        sample_ids = list(sequences.keys())
        if self.sequence_index >= len(sample_ids):
            sample_id = sample_ids[0]
        else:
            sample_id = sample_ids[self.sequence_index]

        return sample_id, sequences[sample_id]

    def _parse_fasta(self, file_path: str) -> Dict[str, str]:
        """Parse FASTA file into dictionary.

        Args:
            file_path: Path to FASTA file

        Returns:
            Dictionary mapping sequence IDs to sequences (a repeated id: its last
            sequence)
        """
        return dict(self._fasta_records(file_path))

    def _fasta_records(self, file_path: str) -> Iterator[Tuple[str, str]]:
        """Each (id, sequence) of a FASTA file in order, one sequence held at a time.

        Raises:
            ValueError: At a record holding a byte that is not text
        """
        for record in _records(file_path):
            if record.error is not None:
                raise InputError(f"{file_path}: record {record.id!r}: {record.error}")
            yield record.id, record.sequence

    def list_sequences(self, file_path: str) -> list:
        """List all sequence IDs in a FASTA file.

        Args:
            file_path: Path to FASTA file

        Returns:
            List of sequence IDs
        """
        fasta_path = Path(file_path)
        if not fasta_path.exists():
            raise FileNotFoundError(f"FASTA file not found: {file_path}")

        sequences = self._parse_fasta(file_path)
        return list(sequences.keys())


class FastaRecord(NamedTuple):
    """One record of a FASTA file: its id, its sequence, and why it cannot be read (the
    first line holding a byte that is not text), or None."""

    id: str
    sequence: str
    error: Optional[str]


def _records(file_path: str) -> Iterator[FastaRecord]:
    """Each record of a FASTA file in order, one sequence held at a time. The id is the
    header's first word; lines before the first header are ignored. A byte that is not
    UTF-8 text fails its record only (an id shows it as \\xff). A file compressed with
    gzip or bgzip (told by its first bytes) is decompressed as it is read, a piece at a
    time, and read as the plain file is (TASKS.md H8).

    Raises:
        InputError: If compressed data is truncated or damaged
    """
    with _open_text(file_path) as handle:
        try:
            yield from _handle_records(handle)
        except GZIP_ERRORS as error:
            raise InputError(_bad_gzip(file_path, error)) from error


#: What reading a truncated or damaged gzip stream raises: EOFError at a cut, zlib.error
#: at bad deflate data, BadGzipFile (an OSError) at a bad header or checksum
GZIP_ERRORS = (EOFError, zlib.error, gzip.BadGzipFile)


def _open_text(file_path: str) -> TextIO:
    """``file_path`` opened as text, through gzip if it starts with the gzip magic
    bytes (BGZF too: its blocks are gzip members). Undecodable bytes are kept as
    surrogates (``_undecoded``)."""
    with open(file_path, "rb") as probe:
        compressed = probe.read(len(GZIP_MAGIC)) == GZIP_MAGIC
    if compressed:
        return gzip.open(file_path, "rt", encoding="utf-8", errors="surrogateescape")
    return open(file_path, encoding="utf-8", errors="surrogateescape")


def _bad_gzip(file_path: str, error: Exception) -> str:
    """Why a gzip-compressed FASTA cannot be read, and what to do."""
    reason = str(error) or type(error).__name__
    return (
        f"{file_path}: the gzip data is truncated or damaged ({reason}); check it with "
        f"gzip -t {shlex.quote(file_path)}, then download or compress the FASTA again"
    )


def _handle_records(handle: TextIO) -> Iterator[FastaRecord]:
    """The records of ``_records`` from an open text handle."""
    record: Optional[FastaRecord] = None
    parts: List[str] = []
    length = 0
    for number, line_start, piece in _pieces(handle):
        if line_start and piece.lstrip().startswith(">"):
            if record is not None:
                yield record._replace(sequence="".join(parts))
            header = piece.strip()[1:].split()
            record = FastaRecord(_readable(header[0]) if header else "unknown", "", None)
            parts, length = [], 0
            bases = ""
        else:
            bases = "".join(piece.split())
        if bases and record is not None and length <= MAX_RECORD_BASES:
            parts.append(bases)
            length += len(bases)
            if length > MAX_RECORD_BASES:  # its bases are dropped, not held
                parts = []
                record = record._replace(error=_too_long())
        if record is not None and record.error is None and _undecoded(piece):
            record = record._replace(error=f"line {number}: {_undecoded(piece)}")
    if record is not None:
        yield record._replace(sequence="".join(parts))


def _pieces(handle: TextIO) -> Iterator[Tuple[int, bool, str]]:
    """The file's lines as pieces of at most READ_CHUNK characters, so that one long
    unwrapped line is never held whole (TASKS.md B5): each with its line number and
    whether it starts its line. A header line is given whole up to READ_CHUNK; the rest
    of a longer header is skipped (only its first word is the id)."""
    number, line_start, in_header = 1, True, False
    while True:
        piece = handle.readline(READ_CHUNK)
        if not piece:
            return
        if line_start:
            in_header = piece.lstrip().startswith(">")
            yield number, True, piece
        elif not in_header:
            yield number, False, piece
        line_start = piece.endswith("\n")
        number += line_start


def _too_long() -> str:
    """Why a record over MAX_RECORD_BASES is not read."""
    return (
        f"the record has more than {MAX_RECORD_BASES:,} bases; an mtDNA genome has "
        f"{MTDNA_LENGTH:,}: it is not an mtDNA sequence (a nuclear chromosome or a whole "
        "genome?), and was not read"
    )


def _has_bases(sequence: str) -> bool:
    """Whether ``sequence`` holds a base of A, C, G or T."""
    return any(base in "ACGT" for base in sequence.upper())


def _undecoded(line: str) -> Optional[str]:
    """What is wrong with a line read with surrogateescape, if a byte was not text."""
    for column, char in enumerate(line, start=1):
        if "\udc80" <= char <= "\udcff":
            return f"byte 0x{ord(char) - 0xDC00:02x} at column {column} is not UTF-8 text"
    return None


def _readable(text: str) -> str:
    """``text`` with each undecoded byte shown as \\xNN."""
    return text.encode("utf-8", "surrogateescape").decode("utf-8", "backslashreplace")


def _free_reference_ends(aligner: Any) -> None:
    """Make reference bases before and after the sample free (Biopython 1.85 renamed
    ``query_end_gap_score`` to ``end_deletion_score``)."""
    try:
        aligner.end_deletion_score = 0
    except AttributeError:  # Biopython before the rename
        aligner.query_end_gap_score = 0


def _aligned_span(aligned_ref: str, aligned_sample: str) -> Tuple[int, int]:
    """The first and last alignment columns where both sequences have a base; (0, -1)
    if there is none."""
    both = [
        i
        for i, (ref_base, sample_base) in enumerate(zip(aligned_ref, aligned_sample, strict=True))
        if ref_base != "-" and sample_base != "-"
    ]
    return (both[0], both[-1]) if both else (0, -1)


def _alleles(sample_base: str) -> Optional[Dict[str, float]]:
    """The alleles a sample base (upper case) stands for: a gap is a deletion, an IUPAC
    ambiguity code splits equally between its bases; None for N or an unknown code."""
    if sample_base == "-":
        return {"-": 1.0}
    resolved = IUPAC_CODES.get(sample_base, "")
    if not resolved:
        return None
    return dict.fromkeys(resolved, 1.0 / len(resolved))


def _placed_deletions(
    profile: AlleleProfile, observed: Dict[int, AlleleObservation]
) -> Iterable[AlleleObservation]:
    """``observed`` with its deletions at their 3'-most placement. An ambiguity code is
    not a call there: one holding the base the repeat needs is crossed and carried with
    the shift, staying a mixed site; one without stops the deletion (a code read as its
    first base was lost; one never crossed left the deletion inside the repeat, 8272-8280
    for 8281-8289d). Crossing or not is the same sequence, so each placement is kept in
    ``profile.deletion_placements`` for the tree's states to choose between
    (``evehap.core.deletion_placement``: always crossing read M2a2's 8501-8502 written R
    as 8502d, against its 8502G)."""
    mixed = {position for position, obs in observed.items() if len(obs.alleles) > 1}
    reference = rcrs_sequence()
    profile.deletion_placements = placements_across_codes(observed, reference, mixed)
    return right_align_deleted(observed, reference, mixed=mixed).values()


def _add_calls(profile: AlleleProfile, observations: Iterable[AlleleObservation]) -> None:
    """Add each of ``observations`` to ``profile``: one base or a deletion as a call; an
    ambiguity code (two or three bases) as a mixed site, reported (AMBIGUOUS_BASE) but
    unobserved, as a VCF's or BAM's is (R was read as A, the first of its bases, a guess)."""
    for obs in observations:
        if len(obs.alleles) > 1:
            profile.add_heteroplasmic_site(obs, [obs.position])
        else:
            profile.add_observation(obs)


def _add_insertions(
    profile: AlleleProfile,
    inserted: Dict[int, str],
    margins: Set[int],
    length: int,
    unknown: FrozenSet[int],
) -> None:
    """Add each insertion to ``profile`` at its 3'-most placement (see
    AlleleProfile.add_insertion). One stored in an end margin is not observed; one
    stored just before an end margin, or at an ``unknown`` anchor, is present but its
    bases are unknown: its anchor is marked unobserved. One holding N or an ambiguity
    code is inserted bases, but not which: the insertion is unknown wherever they may be
    stored (AlleleProfile.add_unknown_insertion), not N matching nothing."""
    for anchor, bases in inserted.items():
        stored = _stored_anchor(anchor, bases)
        if stored in margins:
            continue
        if anchor in unknown or stored % length + 1 in margins:
            profile.mark_unobserved(stored)
        elif set(bases) <= INSERTED_BASES - {"N"}:
            profile.add_insertion(anchor, bases)
        else:
            profile.add_unknown_insertion(anchor, bases)


def _end_margins(
    aligned_ref: str, aligned_sample: str, span: Tuple[int, int], rotation: int
) -> Set[int]:
    """The reference positions at either end of a fragment's aligned span (columns
    ``span``, on ``aligned_ref`` rotated by ``rotation``) up to the end of its first
    FRAGMENT_END_MARGIN consecutive columns without a gap that start with MARGIN_SEED
    matching ones. Counted in the record's own aligned bases, and restarted after a gap
    or a misplaced stretch of mismatches, a false gap or shift at a free end does not
    use the margin up."""
    first, last = span
    columns = _columns(aligned_ref, aligned_sample, rotation)[first : last + 1]
    return _margin(columns) | _margin(columns[::-1])


def _columns(
    aligned_ref: str, aligned_sample: str, rotation: int
) -> List[Tuple[Optional[int], Optional[bool]]]:
    """For each alignment column: the 1-based position on the unrotated reference (None
    at an insertion), and whether the sample base differs from the reference's (None
    for a gap; N and ambiguity codes do not)."""
    length = len(aligned_ref) - aligned_ref.count("-")
    columns: List[Tuple[Optional[int], Optional[bool]]] = []
    ref_pos = 0
    for ref_base, sample_base in zip(aligned_ref.upper(), aligned_sample.upper(), strict=True):
        ref_pos += ref_base != "-"
        position = None if ref_base == "-" else (ref_pos - 1 + rotation) % length + 1
        gap = position is None or sample_base == "-"
        differs = None if gap else sample_base in "ACGT" and sample_base != ref_base
        columns.append((position, differs))
    return columns


def _margin(columns: List[Tuple[Optional[int], Optional[bool]]]) -> Set[int]:
    """The reference positions of ``columns`` up to and including their first
    FRAGMENT_END_MARGIN consecutive ones without a gap (``None``) whose first
    MARGIN_SEED match the reference."""
    run = end = 0
    while end < len(columns) and run < FRAGMENT_END_MARGIN:
        differs = columns[end][1]
        run = run + 1 if differs is not None and (run >= MARGIN_SEED or not differs) else 0
        end += 1
    return {position for position, _ in columns[:end] if position is not None}


def _stored_anchor(anchor: int, bases: str) -> int:
    """Where AlleleProfile.add_insertion stores bases inserted after ``anchor``: their
    3'-most placement, if they are bases it takes."""
    if not set(bases) <= INSERTED_BASES:
        return anchor
    stored, _ = right_align_insertion(anchor, bases, rcrs_sequence())
    return stored
