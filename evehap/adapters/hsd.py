"""HSD format adapter for eveHap.

Parses Haplogrep HSD (Haplogroup Sequence Data) format files.
HSD files contain tab-delimited polymorphism data with notation like:
  - 73G (substitution at position 73 to G)
  - 315.1C (insertion after position 315)
  - 523d or 523DEL (deletion at position 523)
"""

import dataclasses
import re
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, FrozenSet, Iterator, List, Optional, Set, Tuple

from evehap.adapters.base import InputAdapter, SampleProfile
from evehap.adapters.deletions import placements_across_codes, right_align_deleted
from evehap.adapters.fasta import IUPAC_CODES
from evehap.adapters.samples import read_sample, select_samples
from evehap.core.indels import right_align_insertion
from evehap.core.polys import DELETED
from evehap.core.profile import MTDNA_LENGTH, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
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

# Substitution to an IUPAC ambiguity code or N: no clear call (e.g. "16519Y", "188N").
# Not D (A/G/T): in HSD "568d" or "568D" is a deletion (DELETE_PATTERN)
AMBIGUOUS_PATTERN = re.compile(r"^([ACGT])?(\d+)([RYSWKMBHVN])$", re.IGNORECASE)

# Insertion: position.index, bases (e.g., "315.1C" or "309.1CC"). An inserted N or
# ambiguity code ("2156.1N") says bases are inserted but not which: the insertion is unknown
INSERT_PATTERN = re.compile(r"^(\d+)\.(\d+)([ACGTRYSWKMBDHVN]+)$", re.IGNORECASE)

# Deletion: position(s) + d/del/DEL (e.g., "523d", "523DEL", "8281-8289d")
DELETE_PATTERN = re.compile(r"^(\d+)(?:-(\d+))?[dD](?:EL)?$", re.IGNORECASE)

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
#: Profile metadata key: the polymorphisms skipped with SKIPPED_WARNING, as written
SKIPPED_POLYS_KEY = "hsd_skipped_polys"
#: How many skipped polymorphisms a note names before "and N more"
SKIPPED_SHOWN = 5


def parse_polymorphism(poly_str: str) -> Tuple[int, Optional[str], Optional[str], str]:
    """Parse a polymorphism notation string.

    Args:
        poly_str: Polymorphism string (e.g., "73G", "315.1C", "523d")

    Returns:
        Tuple of (position, ref_allele, alt_allele, type)
        where type is "substitution", "insertion", or "deletion"

    Raises:
        ValueError: If polymorphism cannot be parsed
    """
    poly_str = poly_str.strip()

    # Try substitution pattern
    match = SUBST_PATTERN.match(poly_str)
    if match:
        ref = match.group(1).upper() if match.group(1) else None
        pos = int(match.group(2))
        alt = match.group(3).upper()
        return pos, ref, alt, "substitution"

    # Try insertion pattern
    match = INSERT_PATTERN.match(poly_str)
    if match:
        pos = int(match.group(1))
        # index = int(match.group(2))  # e.g., 1 in "315.1"
        alt = match.group(3).upper()
        return pos, None, alt, "insertion"

    # Try deletion pattern
    match = DELETE_PATTERN.match(poly_str)
    if match:
        start_pos = int(match.group(1))
        return start_pos, None, None, "deletion"

    raise InputError(f"Cannot parse polymorphism: {poly_str}")


#: Range column values that say nothing about which positions were observed
UNKNOWN_RANGES = frozenset({"", "?", "."})


def parse_range(text: str) -> Optional[FrozenSet[int]]:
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
    positions: Set[int] = set()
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


def deleted_positions(poly_str: str) -> range:
    """Positions a deletion notation deletes: ``523d`` -> 523, ``8281-8289d`` -> 8281-8289.

    Raises:
        ValueError: If the string is not a deletion, or its range ends before it starts
    """
    match = DELETE_PATTERN.match(poly_str.strip())
    if match is None:
        raise InputError(f"Not a deletion: {poly_str}")
    start = int(match.group(1))
    end = int(match.group(2)) if match.group(2) else start
    if end < start:
        raise InputError(
            f"Deletion range ends before it starts: {poly_str}; write the first position "
            "first, as 8281-8289d"
        )
    return range(start, end + 1)


def insertion_index(poly_str: str) -> int:
    """Index of the first inserted base in an insertion notation (``309.2C`` -> 2).

    Raises:
        ValueError: If the string is not an insertion
    """
    match = INSERT_PATTERN.match(poly_str.strip())
    if match is None:
        raise InputError(f"Not an insertion: {poly_str}")
    return int(match.group(2))


def _unclear_calls(polymorphisms: List[str]) -> Tuple[List[str], Dict[int, str]]:
    """The tokens other than an ambiguity code or N (``AMBIGUOUS_PATTERN``), and the
    bases each of those stands for by position ("" for N)."""
    kept: List[str] = []
    unclear: Dict[int, str] = {}
    for token in polymorphisms:
        match = AMBIGUOUS_PATTERN.match(token.strip())
        position = int(match.group(2)) if match else 0
        if match and 1 <= position <= MTDNA_LENGTH:
            unclear[position] = IUPAC_CODES[match.group(3).upper()]
        else:
            kept.append(token)
    return kept, unclear


#: The position, or start-end span, a token names wherever it stands in the token
NAMED_SPAN = re.compile(r"(\d+)(?:-(\d+))?")


def _unreadable_positions(polymorphisms: List[str]) -> Set[int]:
    """Positions in 1-16569 named by tokens that cannot be read (``73G!``, a back
    mutation; ``(16519C)``; ``188U``). They are skipped (HSD_SKIPPED_POLYS) and say nothing
    usable: unobserved, not read as the reference base inside the range."""
    positions: Set[int] = set()
    for token in polymorphisms:
        try:
            parse_polymorphism(token)
            continue
        except InputError:
            pass
        match = NAMED_SPAN.search(token)
        if match is not None:
            start = int(match.group(1))
            end = int(match.group(2)) if match.group(2) else start
            # clamped first: a junk span may be far longer than the genome
            positions.update(range(max(start, 1), min(end, MTDNA_LENGTH) + 1))
    return positions


def _beside_calls(
    variants: Dict[int, AlleleObservation], unclear: Dict[int, str]
) -> Tuple[Dict[int, AlleleObservation], Dict[int, str]]:
    """(variants, unclear) where a position has both a call and an unclear token. An
    ambiguity code beside a call (``188R 188G``) leaves a mixed site and no call: the call
    is one reading of the code, or against it. An N beside a call leaves the call: N says
    nothing, as a VCF's N record beside a G record."""
    mixed = {p for p, bases in unclear.items() if bases}
    kept = {p: obs for p, obs in variants.items() if p not in mixed}
    return kept, {p: bases for p, bases in unclear.items() if bases or p not in variants}


def _add_unclear(profile: AlleleProfile, unclear: Dict[int, str]) -> None:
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


def _keep_placements(profile: AlleleProfile, unclear: Dict[int, str]) -> None:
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


def _is_polymorphism_column(column: List[str]) -> bool:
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

    def __init__(self, sample_id: Optional[str] = None) -> None:
        """Initialize HSD adapter.

        Args:
            sample_id: The one sample ``extract_profiles`` reads (None: every sample), and
                ``extract_profile``'s default (None: the first)
        """
        self.sample_id = sample_id

    def can_handle(self, file_path: str) -> bool:
        """Check if file is an HSD file."""
        return file_path.endswith(".hsd")

    @property
    def format_name(self) -> str:
        """Return format name."""
        return HSD_FORMAT

    def list_samples(self, file_path: str) -> List[str]:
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
        damage_filter: Optional["DamageFilter"] = None,
        sample_id: Optional[str] = None,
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
        self, file_path: str, damage_filter: Optional["DamageFilter"] = None
    ) -> Iterator[SampleProfile]:
        """Every sample of the HSD file (or the adapter's ``sample_id`` only), one line at
        a time, in file order (TASKS.md B3). A line that cannot be read, or whose id is on
        another line too, is yielded with its error.

        Raises:
            FileNotFoundError: If the file does not exist
            ValueError: If it has no samples, or none with the adapter's ``sample_id``
        """
        if not Path(file_path).exists():
            raise FileNotFoundError(f"HSD file not found: {file_path}")
        ids = [sample_id for sample_id, _ in self._hsd_entries(file_path)]
        selected = {
            s.file_index: s for s in select_samples(file_path, ids, self.sample_id, NO_SAMPLES)
        }
        for index, (sample_id, sample_data) in enumerate(self._hsd_entries(file_path)):
            chosen = selected.get(index)
            if chosen is not None:
                sample = self._sample_profile(sample_id, sample_data, chosen.error)
                yield _with_skipped_note(file_path, sample)

    def _sample_profile(
        self, sample_id: str, sample_data: Dict, error: Optional[str]
    ) -> SampleProfile:
        """The sample's profile, or ``error`` or the reason its line cannot be read."""
        if error is not None:
            return SampleProfile(sample_id, error=error)
        return read_sample(sample_id, lambda: self._profile(sample_id, sample_data))

    def _profile(self, target_id: str, sample_data: Dict) -> AlleleProfile:
        """The profile of one HSD line's sample.

        Raises:
            ValueError: If the line has no range column, or its range cannot be read
        """
        if sample_data.get("columns", MIN_HSD_COLUMNS) < MIN_HSD_COLUMNS:
            raise InputError(
                "the line has no tab-separated range column after the id: not an HSD line; "
                "separate the id and the range with a tab"
            )
        observed_range = parse_range(sample_data["range"])

        profile = AlleleProfile(sample_id=target_id, source_format=self.format_name)
        profile.mixed_site_warning = AMBIGUOUS_BASE
        polymorphisms, unclear = _unclear_calls(sample_data.get("polymorphisms", []))
        unreadable = _unreadable_positions(polymorphisms)
        if observed_range is not None:
            observed_range = observed_range - unclear.keys() - unreadable
        variant_positions, inserted, skipped = self._read_polymorphisms(
            polymorphisms, observed_range
        )
        variant_positions, unclear = _beside_calls(variant_positions, unclear)
        # HSD lists insertions like any variant: an observed anchor without one has none
        profile.observes_insertions = True
        stored = _by_stored_anchor(inserted)
        for anchor, bases in stored.items():
            if set(bases) <= set("ACGT"):
                profile.add_insertion(anchor, bases)
        for anchor, bases in stored.items():
            if not set(bases) <= set("ACGT"):
                profile.add_unknown_insertion(anchor, bases)

        if observed_range is None:
            profile.input_warnings.append(NO_RANGE_WARNING)
        for obs in self._observations(variant_positions, observed_range):
            profile.add_observation(obs)
        _add_unclear(profile, unclear)
        for position in unreadable - variant_positions.keys():
            profile.mark_unobserved(position)
        _keep_placements(profile, unclear)
        if skipped:
            profile.input_warnings.append(SKIPPED_WARNING)
            profile.metadata[SKIPPED_POLYS_KEY] = tuple(skipped)
        return profile

    def _read_polymorphisms(
        self, polymorphisms: List[str], observed_range: Optional[FrozenSet[int]]
    ) -> Tuple[Dict[int, AlleleObservation], Dict[int, Dict[int, str]], List[str]]:
        """Substitution and deletion observations by position, inserted bases by anchor and
        index, and the polymorphisms skipped (unreadable or outside 1-16569), as written.

        A deletion is moved towards its 3'-most placement across unlisted positions inside
        ``observed_range``, the only ones known to be reference, never outside it. With no
        range (None) it is moved across any unlisted position: reporting a deletion means
        that stretch was sequenced, so only a variant listed on the line stops it
        (TASKS.md A24, owner decision of 2026-12-03).
        """
        rcrs = rcrs_sequence()
        variants: Dict[int, AlleleObservation] = {}
        inserted: Dict[int, Dict[int, str]] = {}
        deleted: List[int] = []
        skipped: List[str] = []
        for poly in polymorphisms:
            try:
                pos, ref, alt, ptype = parse_polymorphism(poly)
            except InputError:
                skipped.append(poly)
                continue
            span = deleted_positions(poly) if ptype == "deletion" else range(pos, pos + 1)
            if not (1 <= span[0] and span[-1] <= MTDNA_LENGTH):
                skipped.append(poly)
            elif ptype == "substitution" and alt:
                variants[pos] = AlleleObservation(
                    position=pos,
                    ref_allele=ref or rcrs[pos - 1],
                    alleles={alt: 1.0},
                    source=self.format_name,
                )
            elif ptype == "insertion" and alt:
                # an N or code at an index is kept over a base there, in either order
                at_anchor = inserted.setdefault(pos, {})
                index = insertion_index(poly)
                if set(at_anchor.get(index, "")) <= set("ACGT"):
                    at_anchor[index] = alt
            elif ptype == "deletion":
                deleted.extend(span)
        # Each run of deleted positions at its 3'-most placement in rCRS, where the tree's
        # deletions are compared (evehap.core.indels)
        for pos in deleted:
            variants[pos] = AlleleObservation(
                position=pos,
                ref_allele=rcrs[pos - 1],
                alleles={DELETED: 1.0},
                source=self.format_name,
            )
        outside: FrozenSet[int] = frozenset()
        if observed_range is not None:
            outside = frozenset(range(1, MTDNA_LENGTH + 1)) - observed_range
        return right_align_deleted(variants, rcrs, True, outside), inserted, skipped

    def _observations(
        self, variants: Dict[int, AlleleObservation], observed_range: Optional[FrozenSet[int]]
    ) -> List[AlleleObservation]:
        """The listed variants, and the reference base at every other position in the range
        (TASKS.md A6). With no range, only the listed variants are observed."""
        if observed_range is None:
            return list(variants.values())
        rcrs = rcrs_sequence()
        observations = list(variants.values())
        for pos in sorted(observed_range - variants.keys()):
            base = rcrs[pos - 1]
            if base in "ACGT":
                observations.append(
                    AlleleObservation(
                        position=pos, ref_allele=base, alleles={base: 1.0}, source="reference"
                    )
                )
        return observations

    def _parse_hsd(self, file_path: str) -> Dict[str, Dict]:
        """Parse HSD file into dictionary.

        Args:
            file_path: Path to HSD file

        Returns:
            Dictionary mapping sample IDs to their data (a repeated id: its last line)
        """
        return dict(self._hsd_entries(file_path))

    def _hsd_entries(self, file_path: str) -> Iterator[Tuple[str, Dict]]:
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

                sample_id = parts[0].strip()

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

                yield sample_id, {
                    "columns": len(parts),
                    "range": range_str,
                    "haplogroup": haplogroup,
                    "polymorphisms": polymorphisms,
                }


def _by_stored_anchor(inserted: Dict[int, Dict[int, str]]) -> Dict[int, str]:
    """Inserted bases by the anchor ``AlleleProfile.add_insertion`` stores them at (their
    3'-most placement). Insertions written at two anchors of one repeat end at one
    anchor (``59.1T`` and ``60.1T 60.2T`` at 60): their bases are joined, the 5'-most
    anchor's first, so no inserted base is lost."""
    rcrs = rcrs_sequence()
    stored: Dict[int, str] = {}
    for anchor in sorted(inserted):
        by_index = inserted[anchor]
        bases = "".join(by_index[i] for i in sorted(by_index)).upper()
        moved, rotated = right_align_insertion(anchor, bases, rcrs)
        stored[moved] = stored.get(moved, "") + rotated
    return stored


def _with_skipped_note(file_path: str, sample: SampleProfile) -> SampleProfile:
    """``sample`` with a note naming the polymorphisms its line skipped, if any: the row's
    HSD_SKIPPED_POLYS says some were, the note says which (TASKS.md M7)."""
    if sample.profile is None:
        return sample
    skipped = sample.profile.metadata.get(SKIPPED_POLYS_KEY, ())
    if not skipped:
        return sample
    shown = ", ".join(repr(poly) for poly in skipped[:SKIPPED_SHOWN])
    more = len(skipped) - SKIPPED_SHOWN
    if more > 0:
        shown += f" and {more} more"
    note = (
        f"{file_path}: sample {sample.sample_id!r}: skipped HSD polymorphisms that cannot be "
        f"read or lie outside 1-{MTDNA_LENGTH}: {shown}; write each as 16519C, 315.1C or "
        "8281-8289d"
    )
    return dataclasses.replace(sample, notes=sample.notes + (note,))
