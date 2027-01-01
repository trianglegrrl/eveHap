"""HSD format adapter for eveHap.

Parses Haplogrep HSD (Haplogroup Sequence Data) format files.
HSD files contain tab-delimited polymorphism data with notation like:
  - 73G (substitution at position 73 to G)
  - 315.1C (insertion after position 315)
  - 523d or 523DEL (deletion at position 523)
"""

import re
from collections.abc import Callable, Iterator, Mapping
from collections.abc import Set as AbstractSet
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING, Any, NamedTuple

from evehap.adapters.base import InputAdapter, SampleProfile
from evehap.adapters.deletions import placements_across_codes
from evehap.adapters.fasta import IUPAC_CODES
from evehap.adapters.hsd_guidance import EMPOP, TWO_BASES, said
from evehap.adapters.hsd_line import Parsed, by_stored_anchor, read_states, refusals
from evehap.adapters.hsd_notation import by_convention, checked, joined
from evehap.adapters.hsd_notes import (
    SKIPPED_POLYS_KEY,
    SKIPPED_REASONS_KEY,
    TWO_TOKENS_KEY,
    record_deleted,
    tokens_of,
    with_notes,
)
from evehap.adapters.samples import SelectedSample, read_sample, select_samples
from evehap.core.polys import Deletion, Insertion, State, Substitution
from evehap.core.profile import MTDNA_LENGTH, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.shared_observations import register
from evehap.errors import InputError
from evehap.output.result import AMBIGUOUS_BASE

if TYPE_CHECKING:
    from evehap.core.damage import DamageFilter

# Regular expressions for polymorphism parsing
# Substitution: optional ref base, position, alt base (e.g., "73G" or "A73G")
SUBST_PATTERN = re.compile(r"^([ACGT])?(\d+)([ACGT])$", re.IGNORECASE)

#: How an HSD file names its samples, said of one that names none (TASKS.md M7)
NO_SAMPLES = (
    "each sample is a line of its id, a tab and its range, then its haplogroup and polys, "
    "tab-separated; a line starting with # is a comment; add a line for each sample"
)

#: The adapter's format name, and the source of the observations it makes
HSD_FORMAT = "HSD"
#: The source of the observation of a position a row's range covers and the row does not list
REFERENCE_SOURCE = "reference"
#: How many range columns, as written, are kept read (``_range_reading``). A file's rows
#: nearly all have one range; each kept is at most about a megabyte
RANGES_KEPT = 8

# Substitution to an IUPAC ambiguity code or N: no clear call (e.g. "16519Y", "188N").
# Not D (A/G/T): in HSD "568d" or "568D" is a deletion (DELETE_PATTERN)
AMBIGUOUS_PATTERN = re.compile(r"^([ACGT])?(\d+)([RYSWKMBHVN])$", re.IGNORECASE)

# Insertion: position.index, bases (e.g., "315.1C" or "309.1CC"). An inserted N or
# ambiguity code ("2156.1N") says bases are inserted but not which: the insertion is unknown
INSERT_PATTERN = re.compile(r"^(\d+)\.(\d+)([ACGTRYSWKMBDHVN]+)$", re.IGNORECASE)

# Deletion: position(s) + d/del/DEL (e.g., "523d", "523DEL", "8281-8289d")
DELETE_PATTERN = re.compile(r"^(\d+)(?:-(\d+))?[dD](?:EL)?$", re.IGNORECASE)

# The spellings ISFG, EMPOP and SWGDAM write and Haplogrep's HSD does not (TASKS.md B21;
# docs/notation.md has the source of each).
# The rCRS base before the position and nothing after: no difference ("T152", ISFG 3.2)
REFERENCE_PATTERN = re.compile(r"^([ACGT])(\d+)$", re.IGNORECASE)
# A deletion of one base as a dash, with or without the rCRS base first ("249-", "A249-")
DASH_PATTERN = re.compile(r"^([ACGT])?(\d+)-$", re.IGNORECASE)
# A deletion with the deleted base before the position or after del ("A249del", "249delA")
DELETED_BASE_PATTERN = re.compile(r"^(?:([ACGT])(\d+)del|(\d+)del([ACGT]))$", re.IGNORECASE)
# An insertion after a dash ("-315.1C"), and with + or ins, numbered from 1 ("315+C",
# "309+CC", "490insT")
DASH_INSERT_PATTERN = re.compile(r"^-(\d+)\.(\d+)([ACGTRYSWKMBDHVN]+)$", re.IGNORECASE)
PLUS_INSERT_PATTERN = re.compile(r"^(\d+)(?:\+|ins)([ACGTRYSWKMBDHVN]+)$", re.IGNORECASE)

# One segment of the range column: "16024-16569" or "73"
RANGE_PATTERN = re.compile(r"^(\d+)(?:-(\d+))?$")
# Between range segments: ";" (Haplogrep), "," or whitespace; spaces around "-" are dropped.
# The one exception is RANGE_LOST_DASH below
RANGE_SEPARATOR = re.compile(r"[;,\s]+")
RANGE_DASH = re.compile(r"\s*-\s*")
# A ";"-separated segment of exactly two single positions joined by commas and/or whitespace
# ("16024 16569", "16024,16569", "16024,,16569", alone or as in "1-576;16024 16569"): as
# likely a range whose "-" was lost as two positions, so refused. Haplogrep writes two
# positions as "a;b" (genepi/haplogrep3 example data: "16024-576;1119;8392"); three or more
# positions, or positions beside a range, within a segment cannot be a lost "-" and are read
# as a list
RANGE_LOST_DASH = re.compile(r"^[,\s]*(\d+)[,\s]+(\d+)[,\s]*$")
#: The separator that makes two single positions unambiguous
POSITION_SEPARATOR = ";"

# Tab-separated columns an HSD line needs: the id and the range (TASKS.md B6). A line with
# one column (no tab) is not HSD; it used to be a sample named after the whole line
MIN_HSD_COLUMNS = 2

# QC warning codes this adapter raises (keys of evehap.output.result.QC_WARNINGS)
NO_RANGE_WARNING = "HSD_NO_RANGE"
SKIPPED_WARNING = "HSD_SKIPPED_POLYS"


def parse_polymorphism(poly_str: str) -> tuple[str | None, State]:
    """Parse a polymorphism notation string.

    Args:
        poly_str: Polymorphism string (e.g., "73G", "A73G", "315.1C", "523d", "8281-8289d"),
            or one of ISFG's and EMPOP's other spellings ("249-", "A249del", "315+C", "T152")

    Returns:
        (the reference base written before the position, or None; the typed state). A
        deletion range is returned as written, even one that ends before it starts
        (``deleted_positions`` refuses it).

    Raises:
        ValueError: If polymorphism cannot be parsed
    """
    poly_str = poly_str.strip()

    match = SUBST_PATTERN.match(poly_str)
    if match:
        ref = match.group(1).upper() if match.group(1) else None
        return ref, Substitution(int(match.group(2)), match.group(3).upper())

    match = INSERT_PATTERN.match(poly_str)
    if match:
        anchor, index = int(match.group(1)), int(match.group(2))
        return None, Insertion(anchor, index, match.group(3).upper())

    match = DELETE_PATTERN.match(poly_str)
    if match:
        start = int(match.group(1))
        return None, Deletion(start, int(match.group(2)) if match.group(2) else start)

    other = _other_spelling(poly_str)
    if other is None:
        raise InputError(f"Cannot parse polymorphism: {poly_str}")
    return other


def _other_spelling(token: str) -> tuple[str | None, State] | None:
    """``token`` as (the base written for the reference, the state) if it is one of the
    spellings ISFG and EMPOP write and Haplogrep's HSD does not (TASKS.md B21), else None.
    The rCRS base alone (``T152``) is that base at the position: no difference, and
    observed. A base that is not the rCRS's is refused by the line's reader
    (``hsd_line.refusals``), as ``A3010G`` is."""
    match = REFERENCE_PATTERN.match(token)
    if match:
        return match.group(1).upper(), Substitution(int(match.group(2)), match.group(1).upper())
    match = DASH_PATTERN.match(token)
    if match:
        ref = match.group(1).upper() if match.group(1) else None
        return ref, Deletion(int(match.group(2)), int(match.group(2)))
    match = DELETED_BASE_PATTERN.match(token)
    if match:
        position = int(match.group(2) or match.group(3))
        return (match.group(1) or match.group(4)).upper(), Deletion(position, position)
    match = DASH_INSERT_PATTERN.match(token)
    if match:
        return None, Insertion(int(match.group(1)), int(match.group(2)), match.group(3).upper())
    match = PLUS_INSERT_PATTERN.match(token)
    if match:
        return None, Insertion(int(match.group(1)), 1, match.group(2).upper())
    return None


#: Range column values that say nothing about which positions were observed
UNKNOWN_RANGES = frozenset({"", "?", "."})


def parse_range(text: str) -> frozenset[int] | None:
    """Positions an HSD range column covers, or None if it gives no range.

    Segments are separated by ``;`` (``16024-16569;1-576``); each is ``start-end`` or a
    single position. A segment whose start is after its end wraps through 16569/1
    (``16024-576``), as the control region does on the circular genome. The spellings
    Haplogrep writes and hand-edited files carry are accepted: a trailing ``;``,
    surrounding quotes, commas or spaces between segments, spaces around ``-``. A
    ``;``-separated part of exactly two single positions joined by a space or comma
    (``16024 16569``, ``1-576;16024,16569``) may be a range that lost its ``-`` and is
    refused; two positions are written ``16024;16569``, as Haplogrep writes them.

    Raises:
        ValueError: If a segment is not a position or range within 1-16569, or a
            ``;``-separated part is two single positions joined by a space or comma
    """
    text = text.strip().strip("\"'").strip()
    if text in UNKNOWN_RANGES:
        return None
    for part in RANGE_DASH.sub("-", text).split(POSITION_SEPARATOR):
        _refuse_lost_dash(text, part)
    positions: set[int] = set()
    segments = RANGE_SEPARATOR.split(RANGE_DASH.sub("-", text))
    for segment in (part for part in segments if part):
        match = RANGE_PATTERN.match(segment)
        if match is None:
            raise InputError(
                f"Cannot read HSD range {text!r}: segment {segment!r} is not a position or "
                f"START-END; write positions and ranges joined by ';', as 16024-16569;1-576"
            )
        start = int(match.group(1))
        end = int(match.group(2)) if match.group(2) else start
        if not (1 <= start <= MTDNA_LENGTH and 1 <= end <= MTDNA_LENGTH):
            raise InputError(
                f"HSD range {text!r} is outside 1-{MTDNA_LENGTH}; give positions within "
                f"1-{MTDNA_LENGTH}"
            )
        if start <= end:
            positions.update(range(start, end + 1))
        else:
            positions.update(range(start, MTDNA_LENGTH + 1))
            positions.update(range(1, end + 1))
    return frozenset(positions)


class _RangeReading(NamedTuple):
    """A range column, read once for the rows that write it the same way (TASKS.md R22)."""

    #: ``parse_range`` of the column
    positions: frozenset[int] | None
    #: The reference's observation at each of ``positions`` that has one, in position
    #: order. Never handed out or changed: a profile takes what it needs into its own
    #: dictionary (``_observed``)
    reference: dict[int, AlleleObservation]


@lru_cache(maxsize=1)
def _reference_observations() -> dict[int, AlleleObservation]:
    """The observation of the rCRS's own base at each position that has one (3107, its
    placeholder N, has none), made once a process and shared by every row's profile. An
    ``AlleleObservation`` cannot change; this dictionary of them never leaves the module."""
    observations: dict[int, AlleleObservation] = {}
    for position, base in enumerate(rcrs_sequence(), start=1):
        if base in "ACGT":
            obs = AlleleObservation(
                position=position, ref_allele=base, alleles={base: 1.0}, source=REFERENCE_SOURCE
            )
            # found now, so that nothing is ever written to a shared observation
            _ = obs.major_allele
            observations[position] = obs
    # classifying reads a profile only where it is not these (TASKS.md R20)
    register(HSD_FORMAT, observations)
    return observations


@lru_cache(maxsize=RANGES_KEPT)
def _range_reading(text: str) -> _RangeReading:
    """The range column ``text`` read, and the reference's observations in it. Kept by the
    column as written, not by any object; a column that cannot be read is refused each
    time it is met.

    Raises:
        ValueError: As ``parse_range``
    """
    positions = parse_range(text)
    if positions is None:
        return _RangeReading(None, {})
    shared = _reference_observations()
    in_range = {position: shared[position] for position in sorted(positions & shared.keys())}
    return _RangeReading(positions, in_range)


def _observed(
    variants: dict[int, AlleleObservation], reading: _RangeReading, unclear: frozenset[int]
) -> dict[int, AlleleObservation]:
    """A profile's own dictionary of a row's observations: its ``variants`` in their
    order, then the reference's base at every other position of its range, in position
    order, but for the ``unclear`` ones (listed as a code, an N or a token that cannot be
    read), which are observed only where a variant is (TASKS.md A6). With no range, only
    the variants are observed: such a reading has no reference observations. Those of a
    range are shared between profiles (TASKS.md R22)."""
    observed = dict(variants)
    # the reference's, after the variants and in position order; then the variants back
    # in the places they had
    observed.update(reading.reference)
    observed.update(variants)
    for position in unclear - variants.keys():
        observed.pop(position, None)
    return observed


def _refuse_lost_dash(text: str, part: str) -> None:
    """Raise ValueError if ``part`` of the range field ``text`` is two single positions
    joined by a space or comma (RANGE_LOST_DASH). A position outside 1-16569 is left to
    ``parse_range``'s range check: that, not a lost ``-``, is the error (``0 5``)."""
    lost_dash = RANGE_LOST_DASH.match(part)
    if lost_dash is None:
        return
    first, second = lost_dash.group(1), lost_dash.group(2)
    if not all(1 <= int(position) <= MTDNA_LENGTH for position in (first, second)):
        return
    raise InputError(
        f"Cannot read HSD range {text!r}: two positions joined by a space or comma may be "
        f"a range that lost its '-'; write {first}-{second} for a range or "
        f"{first}{POSITION_SEPARATOR}{second} for two positions"
    )


def deleted_positions(deletion: Deletion, poly_str: str) -> range:
    """Positions a deletion deletes: ``523d`` -> 523, ``8281-8289d`` -> 8281-8289.

    Raises:
        ValueError: If its range ends before it starts (``poly_str`` as written)
    """
    if deletion.end < deletion.position:
        raise InputError(
            f"Deletion range ends before it starts: {poly_str}; write the first position "
            "first, as 8281-8289d"
        )
    return range(deletion.position, deletion.end + 1)


def _unclear_calls(
    polymorphisms: list[str], said: dict[int, str]
) -> tuple[list[str], dict[int, str]]:
    """The tokens other than an ambiguity code or N (``AMBIGUOUS_PATTERN``), and the
    bases each of those stands for by position ("" for N), with the positions ``said``
    unclear already. Two unclear tokens at a position join their bases (``247R 247Y``: any
    base), so the order they are written in says nothing."""
    kept: list[str] = []
    unclear = dict(said)
    for token in polymorphisms:
        match = AMBIGUOUS_PATTERN.match(token.strip())
        position = int(match.group(2)) if match else 0
        if match and 1 <= position <= MTDNA_LENGTH:
            bases = IUPAC_CODES[match.group(3).upper()]
            unclear[position] = joined(unclear.get(position), bases)
        else:
            kept.append(token)
    return kept, unclear


def _parsed(token: str) -> Parsed:
    """``token`` as written, the base before its position and its state; no state if it
    cannot be parsed.

    Raises:
        ValueError: If it is a deletion range that ends before it starts
    """
    try:
        ref, state = parse_polymorphism(token)
    except InputError:
        return token, None, None
    if isinstance(state, Deletion):
        deleted_positions(state, token)
    return token, ref, state


def _beside_calls(
    variants: dict[int, AlleleObservation], unclear: dict[int, str], lower: AbstractSet[int]
) -> tuple[dict[int, AlleleObservation], dict[int, str]]:
    """(variants, unclear) where a position has both a call and an unclear token. An
    ambiguity code beside a call (``188R 188G``) leaves a mixed site and no call: the call
    is one reading of the code, or against it. So does a lower-case base that is unclear
    (``lower``; ``152C 152c``, TASKS.md B23): it may be a mixture. An N beside a call leaves
    the call: N says nothing, as a VCF's N record beside a G record."""
    mixed = {p for p, bases in unclear.items() if bases or p in lower}
    kept = {p: obs for p, obs in variants.items() if p not in mixed}
    return kept, {p: bases for p, bases in unclear.items() if bases or p not in variants}


def _add_unclear(profile: AlleleProfile, unclear: dict[int, str]) -> None:
    """Each position of ``unclear`` unobserved: an ambiguity code a mixed site, reported
    (AMBIGUOUS_BASE) but not scored, as a FASTA's is; N unobserved only (both
    were skipped, and inside the range read as the reference base, a guess)."""
    rcrs = rcrs_sequence()
    for position, bases in unclear.items():
        if not bases:
            profile.mark_unobserved(position)
            continue
        site = AlleleObservation(
            position=position,
            ref_allele=rcrs[position - 1],
            alleles=dict.fromkeys(bases, 1.0 / len(bases)),
            source=HSD_FORMAT,
        )
        profile.add_heteroplasmic_site(site, [position])


def _keep_placements(profile: AlleleProfile, unclear: dict[int, str]) -> None:
    """Each placement of a deletion the sample's sequence lets cross a listed ambiguity
    code, kept for the tree's states to choose between, as a FASTA's are
    (``evehap.core.deletion_placement``). The deletion stops at the code, a listed
    token: ``248d 249R`` read 248d, not F's 249d, and ``8272-8280d 8281Y`` 8272-8280d,
    where the same sequence from FASTA found 8281-8289d."""
    codes = {p: profile.heteroplasmic_sites[p] for p, bases in unclear.items() if bases}
    if codes:
        profile.deletion_placements = placements_across_codes(
            {**profile.observations, **codes}, rcrs_sequence(), codes.keys()
        )


def _is_polymorphism_column(column: list[str]) -> bool:
    """True if the third column of an HSD line holds polymorphisms, not a haplogroup: the
    line has no haplogroup column. A haplogroup is one name beginning with a letter; a
    column with several space-separated entries, or one beginning with a digit (``73G``),
    is polymorphisms. A lone ``A73G`` there is still read as a haplogroup name."""
    tokens = column[0].split() if column else []
    return len(tokens) > 1 or (len(tokens) == 1 and tokens[0][0].isdigit())


#: A line starting with this is a comment, not a sample
COMMENT_PREFIX = "#"


class HSDAdapter(InputAdapter):
    """Adapter for Haplogrep HSD format.

    HSD files are tab-delimited with columns:
    - ID: Sample identifier
    - Range: Covered region (e.g., "1-16569")
    - Haplogroup: (optional) Known haplogroup
    - Polymorphisms: Space-separated polymorphism notations

    Polymorphisms describe differences from the rCRS reference.
    """

    def __init__(self, sample_id: str | None = None, notation: str | None = None) -> None:
        """Initialize HSD adapter.

        Args:
            sample_id: The one sample ``extract_profiles`` reads (None: every sample), and
                ``extract_profile``'s default (None: the first)
            notation: ``--notation``: the convention the polymorphisms are read by,
                ``phylotree`` or ``empop`` (None: eveHap's default reading, with a warning
                where the conventions differ; ``evehap.adapters.hsd_notation``)

        Raises:
            ValueError: If ``notation`` is neither
        """
        self.sample_id = sample_id
        self.notation = checked(notation)

    def file_notes(self, file_path: str) -> list[str]:
        """What ``--notation empop`` says of the file's reading and of the output, which
        is not an EMPOP profile (TASKS.md B23, R-287); nothing without the option."""
        return [f"{file_path}: {said(EMPOP)}"] if self.notation == EMPOP else []

    def can_handle(self, file_path: str) -> bool:
        """Check if file is an HSD file."""
        return file_path.endswith(".hsd")

    @property
    def format_name(self) -> str:
        """Return format name."""
        return HSD_FORMAT

    def list_samples(self, file_path: str) -> list[str]:
        """List all samples in the HSD file.

        Args:
            file_path: Path to HSD file

        Returns:
            List of sample IDs
        """
        hsd_path = Path(file_path)
        if not hsd_path.exists():
            raise FileNotFoundError(f"HSD file not found: {file_path}")

        samples = []
        first_line = True
        with open(file_path) as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue

                parts = line.split("\t")
                if not parts:
                    continue

                sample_id = parts[0].strip()

                # Skip header line
                if first_line:
                    first_line = False
                    if sample_id.lower() in ("id", "sampleid", "sample_id", "sample"):
                        continue

                samples.append(sample_id)

        return samples

    def extract_profile(
        self,
        file_path: str,
        damage_filter: "DamageFilter | None" = None,
        sample_id: str | None = None,
        **kwargs: Any,
    ) -> AlleleProfile:
        """Extract profile from HSD file.

        Parses polymorphism notation and converts to AlleleObservations. Positions in the
        sample's range that are not listed are reference; positions outside it are
        unobserved (TASKS.md A6). With no range (empty or ``?``) only the listed
        polymorphisms are observed and the profile carries HSD_NO_RANGE. Polymorphisms that
        cannot be read or lie outside 1-16569 are skipped with HSD_SKIPPED_POLYS (B13).

        Args:
            file_path: Path to HSD file
            sample_id: Sample ID to extract (None = the adapter's ``sample_id``, else
                the first sample)
            damage_filter: Optional damage filter (not typically used for HSD)

        Returns:
            AlleleProfile extracted from the HSD

        Raises:
            FileNotFoundError: If HSD file doesn't exist
            ValueError: If sample not found in HSD, or its range cannot be read
        """
        hsd_path = Path(file_path)
        if not hsd_path.exists():
            raise FileNotFoundError(f"HSD file not found: {file_path}")

        # Parse HSD file
        samples_data = self._parse_hsd(file_path)

        if not samples_data:
            raise InputError(f"No samples found in HSD file: {file_path}")

        # Select target sample
        sample_id = sample_id if sample_id is not None else self.sample_id
        if sample_id is None:
            target_id = list(samples_data.keys())[0]
        else:
            if sample_id not in samples_data:
                available = list(samples_data.keys())[:5]
                raise InputError(
                    f"Sample '{sample_id}' not found in HSD. Available: {available}..."
                )
            target_id = sample_id
        return self._profile(target_id, samples_data[target_id])

    def extract_profiles(
        self, file_path: str, damage_filter: "DamageFilter | None" = None
    ) -> Iterator[SampleProfile]:
        """Every sample of the HSD file (or the adapter's ``sample_id`` only), one line at
        a time, in file order (TASKS.md B3). A line that cannot be read, or whose id is on
        another line too, is yielded with its error.

        Raises:
            FileNotFoundError: If the file does not exist
            ValueError: If it has no samples, or none with the adapter's ``sample_id``
        """
        _, rows = self.chosen_rows(file_path)
        for sample_id, sample_data, error in rows:
            yield self.sample(file_path, sample_id, sample_data, error)

    def chosen_rows(self, file_path: str) -> tuple[int, Iterator[tuple[str, dict, str | None]]]:
        """How many samples ``extract_profiles`` reports, and each one's id, line data and
        error (None if it can be read), in file order, read a line at a time as they are
        asked for: what ``sample`` makes a profile of, here or in another process
        (TASKS.md R28). The file is read once here, for its ids, and once by the rows.

        Raises:
            As ``extract_profiles``
        """
        if not Path(file_path).exists():
            raise FileNotFoundError(f"HSD file not found: {file_path}")
        ids = [sample_id for sample_id, _ in self._hsd_entries(file_path)]
        selected = {
            s.file_index: s for s in select_samples(file_path, ids, self.sample_id, NO_SAMPLES)
        }
        return len(selected), self._rows(file_path, selected)

    def _rows(
        self, file_path: str, selected: dict[int, SelectedSample]
    ) -> Iterator[tuple[str, dict, str | None]]:
        """The ``selected`` sample lines of the file (``chosen_rows``)."""
        for index, (sample_id, sample_data) in enumerate(self._hsd_entries(file_path)):
            chosen = selected.get(index)
            if chosen is not None:
                yield sample_id, sample_data, chosen.error

    def sample(
        self, file_path: str, sample_id: str, sample_data: dict, error: str | None
    ) -> SampleProfile:
        """One of ``chosen_rows`` as a sample: its profile, or why it has none, with the
        note of what its line skipped."""
        sample = self._sample_profile(sample_id, sample_data, error)
        return with_notes(file_path, sample)

    def _sample_profile(
        self, sample_id: str, sample_data: dict, error: str | None
    ) -> SampleProfile:
        """The sample's profile, or ``error`` or the reason its line cannot be read."""
        if error is not None:
            return SampleProfile(sample_id, error=error)
        return read_sample(sample_id, lambda: self._profile(sample_id, sample_data))

    def _profile(self, target_id: str, sample_data: dict) -> AlleleProfile:
        """The profile of one HSD line's sample.

        Raises:
            ValueError: If the line has no range column, or its range cannot be read
        """
        if sample_data.get("columns", MIN_HSD_COLUMNS) < MIN_HSD_COLUMNS:
            raise InputError(
                "the line has no tab-separated range column after the id: not an HSD line; "
                "separate the id and the range with a tab"
            )
        reading = _range_reading(sample_data["range"])
        observed_range = reading.positions

        profile = AlleleProfile(sample_id=target_id, source_format=self.format_name)
        profile.mixed_site_warning = AMBIGUOUS_BASE
        convention = by_convention(sample_data.get("polymorphisms", []), self.notation)
        profile.input_warnings.extend(convention.warnings)
        polymorphisms, unclear = _unclear_calls(convention.tokens, convention.unclear)
        parsed = [_parsed(token) for token in polymorphisms]
        refused, unreadable = refusals(parsed, convention.refused)
        said_unclear = frozenset(unclear.keys() | unreadable)
        if observed_range is not None and said_unclear:
            observed_range = observed_range - said_unclear
        variant_positions, inserted, skipped, contradicted = read_states(
            parsed, refused, observed_range, self.format_name
        )
        lower = convention.unclear.keys()
        variant_positions, unclear = _beside_calls(variant_positions, unclear, lower)
        is_listed = _listed_positions(variant_positions, unclear, unreadable)
        _add_insertions(profile, by_stored_anchor(inserted, is_listed))
        if observed_range is None:
            profile.input_warnings.append(NO_RANGE_WARNING)
        profile.observations = _observed(variant_positions, reading, said_unclear)
        # from an iterator: added one by one, as ``add_observation`` did, so the set is
        # the size it was and iterates in the order it did
        profile.covered_positions = set(iter(profile.observations))
        _add_unclear(profile, unclear)
        for position in unreadable - variant_positions.keys():
            profile.mark_unobserved(position)
        _keep_placements(profile, unclear)
        _record_two_tokens(profile, variant_positions, contradicted)
        record_deleted(profile.metadata, variant_positions)
        _record_skipped(profile, skipped, refused, convention.written)
        return profile

    def _parse_hsd(self, file_path: str) -> dict[str, dict]:
        """Parse HSD file into dictionary.

        Args:
            file_path: Path to HSD file

        Returns:
            Dictionary mapping sample IDs to their data (a repeated id: its last line)
        """
        return dict(self._hsd_entries(file_path))

    def _hsd_entries(self, file_path: str) -> Iterator[tuple[str, dict]]:
        """Each sample line of an HSD file in order: its id and its data (range,
        haplogroup, polymorphisms), read one line at a time. Blank lines, comment lines
        (starting with COMMENT_PREFIX) and a header as the first other line are not
        samples."""
        with open(file_path) as f:
            first_line = True

            for line in f:
                line = line.strip()
                if not line or line.startswith(COMMENT_PREFIX):
                    continue

                parts = line.split("\t")

                # Check if this is a header line
                if first_line:
                    first_line = False
                    # Header contains "ID" or starts with "SampleId" etc.
                    first_col = parts[0].strip().lower()
                    if first_col in ("id", "sampleid", "sample_id", "sample"):
                        continue  # Skip header
                    # Otherwise treat as data

                if len(parts) < 1:
                    continue

                yield parts[0].strip(), _line_data(parts)


def _line_data(parts: list[str]) -> dict:
    """A sample line's data, from its tab-separated columns: how many, the range (column
    2), the haplogroup (column 3, may be empty or missing) and the polymorphisms."""
    # Parse range (column 2)
    range_str = parts[1].strip() if len(parts) > 1 else ""

    # Haplogroup (column 3), may be empty or missing; polymorphisms after it
    first_poly = 2 if _is_polymorphism_column(parts[2:3]) else 3
    haplogroup = parts[2].strip() if first_poly == 3 and len(parts) > 2 else ""

    # Polymorphisms are space- or tab-separated
    polymorphisms = []
    for i in range(first_poly, len(parts)):
        poly_str = parts[i].strip()
        if poly_str:
            # Split by spaces to get individual polymorphisms
            for poly in poly_str.split():
                if poly:
                    polymorphisms.append(poly)

    return {
        "columns": len(parts),
        "range": range_str,
        "haplogroup": haplogroup,
        "polymorphisms": polymorphisms,
    }


def _listed_positions(
    variants: dict[int, AlleleObservation], unclear: dict[int, str], unreadable: AbstractSet[int]
) -> Callable[[int], bool]:
    """Whether a position is one the line lists as not the rCRS base: a variant, two
    tokens, an unclear token or one that cannot be read. An insertion is not moved past
    one (``by_stored_anchor``)."""

    def is_listed(position: int) -> bool:
        found = variants.get(position)
        if found is not None:
            return found.major_allele != found.ref_allele or bool(found.other_states)
        return position in unclear or position in unreadable

    return is_listed


def _record_two_tokens(
    profile: AlleleProfile, variants: dict[int, AlleleObservation], contradicted: frozenset[int]
) -> None:
    """HSD_TWO_BASES on ``profile`` and, for its note, the tokens of each ``contradicted``
    position that is still read (one said unclear too is a mixed site, not two tokens)."""
    twice = sorted(contradicted & variants.keys()) if contradicted else ()
    if twice:
        profile.input_warnings.append(TWO_BASES)
        profile.metadata[TWO_TOKENS_KEY] = tuple(tokens_of(variants[p]) for p in twice)


def _record_skipped(
    profile: AlleleProfile,
    skipped: list[str],
    refused: dict[str, str],
    written: Mapping[str, tuple[str, ...]],
) -> None:
    """HSD_SKIPPED_POLYS on ``profile`` and, for its note, the tokens skipped and why each
    ``refused`` one was; nothing if none was skipped. A token the notation's rules gave the
    reader another way (``written``: ``5752.2N`` for ``5752.2a``) is named as the line
    writes it, which is what the user can find in the file."""
    if not skipped:
        return
    profile.input_warnings.append(SKIPPED_WARNING)
    left = {given: list(tokens) for given, tokens in written.items()}
    named = [left[token].pop(0) if left.get(token) else token for token in skipped]
    profile.metadata[SKIPPED_POLYS_KEY] = tuple(named)
    reasons = {
        name: refused[token] for name, token in zip(named, skipped, strict=True) if token in refused
    }
    if reasons:
        profile.metadata[SKIPPED_REASONS_KEY] = reasons


def _add_insertions(profile: AlleleProfile, stored: dict[int, str]) -> None:
    """The line's insertions on the profile, each at the anchor it is ``stored`` at
    (``by_stored_anchor``). HSD lists insertions like any variant: an observed anchor
    without one has none."""
    profile.observes_insertions = True
    for anchor, bases in stored.items():
        if set(bases) <= set("ACGT"):
            profile.add_insertion(anchor, bases, placed=True)
    for anchor, bases in stored.items():
        if not set(bases) <= set("ACGT"):
            profile.add_unknown_insertion(anchor, bases)
