"""FASTA adapter for eveHap.

Extracts mtDNA allele profiles from FASTA consensus sequences.
Uses alignment-aware comparison to handle insertions/deletions
relative to the rCRS reference.
"""

import os
from collections.abc import Iterator
from pathlib import Path
from typing import (
    TYPE_CHECKING,
    Any,
)

from evehap.adapters.aligner_threads import pairwise_aligner
from evehap.adapters.base import InputAdapter, SampleProfile
from evehap.adapters.fasta_alignment import (
    FREE_ENDS,
    FREE_LEFT_END,
    FREE_RIGHT_END,
    MAX_ALIGNED_CELLS,
    NO_FREE_ENDS,
    Found,
    align,
    anchor_chain,
)
from evehap.adapters.fasta_columns import (
    ALIGNMENT_GAPS,
    AMBIGUITY_CODES,
    _add_calls,
    _add_insertions,
    _aligned_span,
    _alleles,
    _end_margins,
    _naive_observation,
    _placed_deletions,
)
from evehap.adapters.fasta_columns import FRAGMENT_END_MARGIN as FRAGMENT_END_MARGIN
from evehap.adapters.fasta_columns import IUPAC_CODES as IUPAC_CODES
from evehap.adapters.fasta_junction import junction
from evehap.adapters.fasta_placement import (
    COMPLETE_GENOME_SLACK,
    MAX_UNANCHORED_LENGTH,
    ROTATED,
    Anchors,
    Placement,
    placed,
)
from evehap.adapters.fasta_profile import (
    aligned_profile,
    differing_bases,
    naive_profile,
    reads_reference,
)
from evehap.adapters.fasta_reading import _records, scan
from evehap.adapters.fasta_reference_coding import (
    CODING_REGION_IS_REFERENCE,
    coding_region_is_reference,
)
from evehap.adapters.fasta_switch import FAST, default_engine
from evehap.adapters.region_alleles import (
    EXTEND_GAP_SCORE,
    MATCH_SCORE,
    MISMATCH_SCORE,
    OPEN_GAP_SCORE,
)
from evehap.adapters.samples import SelectedSample, read_sample, select_samples
from evehap.core.letter_case import upper_case
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.errors import InputError
from evehap.output.result import AMBIGUOUS_BASE
from evehap.reference_fasta import EXPECTED, is_rcrs
from evehap.resources import RCRS_FASTA

if TYPE_CHECKING:
    from evehap.core.damage import DamageFilter

#: How a FASTA names its samples, said of one that names none (TASKS.md M7)
NO_SAMPLES = (
    "each sample is a record that starts with a '>' line naming it; add a '>' line naming "
    "the sample before each sequence"
)

# A file whose records are all shorter than this share of the genome looks like the
# fragments of one sample (TASKS.md B4); each is still classified as its own sample
FRAGMENT_FRACTION = 0.5

#: Warning code: no base of a fragment lay beyond its end margins
FRAGMENT_ENDS_ONLY = "FRAGMENT_ENDS_ONLY"


#: What to do about a reference_path that cannot be used
REFERENCE_FIX = "give a FASTA holding the rCRS, such as the bundled evehap.resources.RCRS_FASTA"


class FASTAAdapter(InputAdapter):
    """Adapter for FASTA consensus sequences.

    Extracts allele profiles by aligning sample sequences to the rCRS
    reference and extracting variants from the alignment. This properly
    handles insertions and deletions in the sample sequence.

    Uses BioPython's PairwiseAligner for global alignment when needed,
    with a fast path for sequences that are already aligned (exact length
    match with few differences).

    A record is read by one of two readers that give one profile (``engine``,
    ``evehap.adapters.fasta_switch``): the fast one, or the reference reader it is held
    to, whose code is the rest of each method here that starts by handing over to the
    fast one (TASKS.md R13).
    """

    # Threshold for naive comparison: if fewer differences than this,
    # assume the sequence is pre-aligned and skip alignment
    NAIVE_DIFF_THRESHOLD = 100

    def __init__(
        self,
        reference_path: str,
        sequence_index: int = 0,
        force_alignment: bool = False,
        sample_id: str | None = None,
    ) -> None:
        """Initialize FASTA adapter.

        Args:
            reference_path: A FASTA that must hold the rCRS (``reference_fasta.rcrs_name``;
                InputError on reading if it does not); samples are aligned to the bundled
                rCRS, as every input is read against it (TASKS.md I1)
            sequence_index: Which sequence ``extract_profile`` reads from a multi-FASTA
                (default: 0)
            force_alignment: If True, always use alignment even for exact-length sequences
            sample_id: The one sequence ``extract_profiles`` reads (None: every one)
        """
        self.reference_path = reference_path
        self.sequence_index = sequence_index
        self.force_alignment = force_alignment
        self.sample_id = sample_id
        #: The reader, taken from ``$EVEHAP_FASTA`` when the adapter is made
        self.engine = default_engine()
        self._aligners: dict[str, Any] = {}
        self._reference_checked = False
        #: The last file scanned: what it was (``_scanned``), and its ids and lengths
        self._scan: tuple[tuple[str, int, int, int], list[tuple[str, int]]] | None = None

    def can_handle(self, file_path: str) -> bool:
        """Check if file is a FASTA."""
        return file_path.endswith((".fasta", ".fa", ".fna"))

    @property
    def format_name(self) -> str:
        """Return format name."""
        return "FASTA"

    def _get_aligner(self, ends: str = NO_FREE_ENDS) -> Any:
        """Get or create the pairwise aligner.

        Uses settings optimized for mtDNA comparison:
        - Global alignment (end-to-end); for a fragment, reference bases before or
          after the sample are free (semi-global), so that it lies where it matches
          (TASKS.md B4): ``ends`` says which (``fasta_alignment``; a fragment aligned in
          pieces frees the left end in its first piece, the right in its last). Not for a
          complete genome: an N-masked one scores better as one long insertion than as
          its N mismatches once the reference ends are free
        - Strong gap penalties (indels are rare in mtDNA)
        """
        if ends not in self._aligners:
            aligner = pairwise_aligner()
            # Global alignment
            aligner.mode = "global"
            # Scoring: favor matches, penalize gaps heavily
            aligner.match_score = MATCH_SCORE
            aligner.mismatch_score = MISMATCH_SCORE
            aligner.open_gap_score = OPEN_GAP_SCORE
            aligner.extend_gap_score = EXTEND_GAP_SCORE
            _free_reference_ends(aligner, ends)
            self._aligners = {**self._aligners, ends: aligner}
        return self._aligners[ends]

    def _get_reference(self) -> str:
        """The sequence samples are aligned to: the bundled rCRS, whatever
        ``reference_path`` names, as for every other input (TASKS.md I1)."""
        return rcrs_sequence()

    def _count_naive_differences(self, ref: str, sample: str) -> int:
        """Count differences using naive position-by-position comparison.

        Used to determine if alignment is needed. An N or another ambiguity code is
        missing, not a difference: a masked record is not aligned for its Ns (TASKS.md F3).
        """
        if self.engine == FAST and ref.isascii() and sample.isascii():
            return differing_bases(ref, sample)
        max_len = min(len(ref), len(sample))
        return sum(
            1
            for i in range(max_len)
            if ref[i].upper() != upper_case(sample[i])
            and upper_case(sample[i]) not in AMBIGUITY_CODES
        )

    def _needs_alignment(
        self, ref_sequence: str, sample_sequence: str, anchors: Anchors | None = None
    ) -> bool:
        """Determine if alignment is needed. ``anchors`` are the sample's as the placement
        found them, if it handed them on (``fasta_placement.Placed``).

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
        if naive_diffs > self.NAIVE_DIFF_THRESHOLD:
            return True
        # An insertion and a deletion that keep the length shift the bases between them,
        # which Ns may hide from the count: every anchor must lie on its own position
        found = (anchors, 0) if anchors is not None else None
        chain = anchor_chain(ref_sequence, sample_sequence, self.engine, found)
        return any(i != r for i, r in chain)

    def _align_sequences(
        self, ref: str, sample: str, fragment: bool = False, found: Found | None = None
    ) -> tuple[str, str]:
        """Align sample to reference globally, in pieces between exact matches
        (``fasta_alignment``; TASKS.md F1).

        Args:
            ref: Reference sequence
            sample: Sample sequence
            fragment: Align semi-globally (free reference ends): the sample is a fragment
            found: The sample's anchors as the placement found them, and the index
                ``ref`` starts at (``fasta_alignment.anchor_chain``)

        Returns:
            Tuple of (aligned_ref, aligned_sample) with gaps inserted
        """
        return align(self._get_aligner, ref, sample, fragment, self.engine, found)

    def _extract_variants_from_alignment(
        self,
        aligned_ref: str,
        aligned_sample: str,
        sample_id: str,
        rotation: int = 0,
        fragment: bool = False,
        unknown: frozenset[int] = frozenset(),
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
        if self.engine == FAST and reads_reference(aligned_ref, rotation):
            return aligned_profile(
                aligned_ref,
                aligned_sample,
                sample_id,
                self.format_name,
                rotation,
                fragment,
                unknown,
            )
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
        self, aligned_ref: str, aligned_sample: str, rotation: int, span: tuple[int, int]
    ) -> tuple[dict[int, AlleleObservation], dict[int, str]]:
        """The observation at each reference position of the alignment columns in
        ``span``, and the bases inserted after each (insertions before the first
        reference position have no anchor), by 1-based position on the unrotated
        reference."""
        first, last = span
        length = len(aligned_ref) - aligned_ref.count("-")
        observed: dict[int, AlleleObservation] = {}
        inserted: dict[int, str] = {}
        ref_pos = 0  # 1-based position in aligned_ref of the last reference base seen
        columns = zip(aligned_ref.upper(), upper_case(aligned_sample), strict=True)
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
        if self.engine == FAST and ref_sequence == rcrs_sequence():
            return naive_profile(ref_sequence, sample_sequence, sample_id, self.format_name)
        profile = AlleleProfile(
            sample_id=sample_id,
            source_format=self.format_name,
        )
        profile.mixed_site_warning = AMBIGUOUS_BASE
        # An unaligned sequence of rCRS length with few differences has no insertion.
        # A gapped (pre-aligned) one may have had its insertion columns removed.
        profile.observes_insertions = not any(gap in sample_sequence for gap in ALIGNMENT_GAPS)

        observed: dict[int, AlleleObservation] = {}
        for pos_0based in range(min(len(ref_sequence), len(sample_sequence))):
            obs = _naive_observation(ref_sequence, sample_sequence, pos_0based, self.format_name)
            if obs is not None:
                observed[obs.position] = obs

        _add_calls(profile, _placed_deletions(profile, observed))
        return profile

    def extract_profile(
        self,
        file_path: str,
        damage_filter: "DamageFilter | None" = None,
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
        self, file_path: str, damage_filter: "DamageFilter | None" = None
    ) -> Iterator[SampleProfile]:
        """Every sequence of the FASTA (or the adapter's ``sample_id`` only), one at a
        time, in file order (TASKS.md B3). A sequence that cannot be read, or whose id is
        on another header too, is yielded with its error.

        Raises:
            FileNotFoundError: If the FASTA or the reference does not exist
            ValueError: If it has no sequences, or none with the adapter's ``sample_id``
        """
        for sample_id, sequence, error in self.chosen_records(file_path):
            yield self.sample(sample_id, sequence, error)

    def chosen_count(self, file_path: str) -> int:
        """How many records ``chosen_records`` gives, from the first pass alone.

        Raises:
            As ``extract_profiles``
        """
        return len(self._selected(file_path))

    def chosen_records(self, file_path: str) -> Iterator[tuple[str, str, str | None]]:
        """The id, the sequence and the error (None if it can be read) of each record
        ``extract_profiles`` reports, in file order, one sequence held at a time: what
        ``sample`` makes a profile of, here or in another process (TASKS.md R27).

        Raises:
            As ``extract_profiles``
        """
        selected = self._selected(file_path)
        for index, record in enumerate(_records(file_path)):
            chosen = selected.get(index)
            if chosen is not None:
                error = chosen.error if chosen.error is not None else record.error
                yield record.id, record.sequence, error

    def sample(self, sample_id: str, sequence: str, error: str | None) -> SampleProfile:
        """One of ``chosen_records`` as a sample: its profile, or why it has none."""
        return self._sample_profile(sample_id, sequence, error)

    def _selected(self, file_path: str) -> dict[int, SelectedSample]:
        """The records to report, by their place in the file (``select_samples``)."""
        self._check_paths(file_path)
        ids = [name for name, _ in self._scanned(file_path)]
        chosen = select_samples(file_path, ids, self.sample_id, NO_SAMPLES)
        return {sample.file_index: sample for sample in chosen}

    def _scanned(self, file_path: str) -> list[tuple[str, int]]:
        """Each record's id and length (``fasta_reading.scan``), from one pass over the
        file for its notes and its profiles both (TASKS.md R19): kept for the last file
        scanned, as long as its size, its time and its inode are what they were."""
        status = os.stat(file_path)
        key = (file_path, status.st_ino, status.st_size, status.st_mtime_ns)
        if self._scan is None or self._scan[0] != key:
            self._scan = (key, list(scan(file_path)))
        return self._scan[1]

    def _sample_profile(self, sample_id: str, sequence: str, error: str | None) -> SampleProfile:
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
        if not self._reference_checked and Path(self.reference_path).resolve() != RCRS_FASTA:
            self._check_reference()
            self._reference_checked = True

    def _check_reference(self) -> None:
        """Refuse a reference that holds no rCRS (``reference_fasta.is_rcrs``), reading it as
        a sample FASTA is read: plain or compressed, with no index, writing nothing.

        Raises:
            InputError: If it holds no rCRS or cannot be read, naming it and the fix
        """
        path = self.reference_path
        try:
            found = any(r.error is None and is_rcrs(r.sequence) for r in _records(path))
        except (OSError, InputError) as e:
            raise InputError(f"reference {path}: {e}; {REFERENCE_FIX}") from e
        if not found:
            raise InputError(f"reference {path}: holds no {EXPECTED}; {REFERENCE_FIX}")

    def _profile(self, sample_id: str, sample_sequence: str) -> AlleleProfile:
        """The profile of one sample sequence, aligned to the reference if needed.

        A reverse-complemented record is read turned, and a record that runs past the
        reference's end is aligned to the reference rotated to its start (``placed``);
        the profile's warnings say so (TASKS.md B4).
        """
        ref_sequence = self._get_reference()
        # The Ns at the ends of a record too long to judge or to align whole show
        # nothing: they are not aligned (TASKS.md B5)
        too_long = len(sample_sequence) > MAX_UNANCHORED_LENGTH
        if too_long or len(sample_sequence) * len(ref_sequence) > MAX_ALIGNED_CELLS:
            sample_sequence = sample_sequence.strip("Nn")
        placement, anchors = placed(sample_sequence, ref_sequence, self.engine)
        sequence, rotation = placement.sequence, placement.rotation
        if placement.cut is not None:
            return self._cut_genome_profile(sample_id, placement)
        if rotation or self._needs_alignment(ref_sequence, sequence, anchors):
            fragment = len(sequence) < len(ref_sequence) - COMPLETE_GENOME_SLACK
            reference = ref_sequence[rotation:] + ref_sequence[:rotation]
            found = (anchors, rotation) if anchors is not None else None
            aligned_ref, aligned_sample = self._align_sequences(
                reference, sequence, fragment, found
            )
            profile = self._extract_variants_from_alignment(
                aligned_ref, aligned_sample, sample_id, rotation, fragment
            )
            ends_only = fragment and not profile.covered_positions and _has_bases(sequence)
            profile.input_warnings.extend((FRAGMENT_ENDS_ONLY,) * ends_only)
        else:
            # Use fast naive extraction
            profile = self._extract_variants_naive(ref_sequence, sequence, sample_id)
        profile.input_warnings.extend(placement.warnings)
        return self._coding_region_noted(profile)

    def _coding_region_noted(self, profile: AlleleProfile) -> AlleleProfile:
        """``profile`` with CODING_REGION_IS_REFERENCE added if the record's coding region
        is the rCRS's, base for base (TASKS.md A41). Nothing else of it changes. A record
        read against another reference sequence than the rCRS is not judged."""
        if self._get_reference() == rcrs_sequence() and coding_region_is_reference(profile):
            profile.input_warnings.append(CODING_REGION_IS_REFERENCE)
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
        return self._coding_region_noted(profile)

    def file_notes(self, file_path: str) -> list[str]:
        """A warning when the file has several records and every one is shorter than
        FRAGMENT_FRACTION of the genome: they look like the fragments of one sample.
        Each is still classified as its own sample (TASKS.md B4)."""
        lengths = [length for _, length in self._scanned(file_path)]
        genome = len(self._get_reference())
        if len(lengths) < 2 or max(lengths) >= FRAGMENT_FRACTION * genome:
            return []
        return [
            f"{file_path}: all {len(lengths)} records are shorter than "
            f"{FRAGMENT_FRACTION:.0%} of the {genome:,}-bp genome; they look like "
            "fragments. Each record is classified as its own sample: join the fragments "
            "of one sample into one record to classify them together"
        ]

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

    def _parse_fasta(self, file_path: str) -> dict[str, str]:
        """Parse FASTA file into dictionary.

        Args:
            file_path: Path to FASTA file

        Returns:
            Dictionary mapping sequence IDs to sequences (a repeated id: its last
            sequence)
        """
        return dict(self._fasta_records(file_path))

    def _fasta_records(self, file_path: str) -> Iterator[tuple[str, str]]:
        """Each (id, sequence) of a FASTA file in order, one sequence held at a time.

        Raises:
            InputError: At a record holding a byte that is not text, or if the file's
                gzip data is truncated or damaged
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


def _has_bases(sequence: str) -> bool:
    """Whether ``sequence`` holds a base of A, C, G or T."""
    return any(base in "ACGT" for base in upper_case(sequence))


def _free_reference_ends(aligner: Any, ends: str) -> None:
    """Make the reference bases before and/or after the sample free, as ``ends`` says
    (Biopython 1.85 renamed ``query_left_gap_score`` to ``left_deletion_score``)."""
    sides = {FREE_ENDS: ("left", "right"), FREE_LEFT_END: ("left",), FREE_RIGHT_END: ("right",)}
    for side in sides.get(ends, ()):
        try:
            setattr(aligner, f"{side}_deletion_score", 0)
        except AttributeError:  # Biopython before the rename
            setattr(aligner, f"query_{side}_gap_score", 0)
