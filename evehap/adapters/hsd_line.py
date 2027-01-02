"""What the parsed tokens of an HSD line say: which are refused, the observations they
make, and where an insertion is stored (TASKS.md B13, A24, B23;
``docs/design/hsd-notation.md``).

``evehap.adapters.hsd`` parses each token once and hands the states here.
"""

import itertools
import re
from collections.abc import Callable
from dataclasses import replace

from evehap.adapters.deletions import right_align_deleted
from evehap.core.indels import right_align_insertion
from evehap.core.polys import DELETED, Deletion, Insertion, State, Substitution
from evehap.core.profile import MTDNA_LENGTH, AlleleObservation
from evehap.core.roots import rcrs_sequence

#: A token as written, the base written before its position (or None), and its state (None
#: for a token that cannot be parsed)
Parsed = tuple[str, str | None, State | None]

#: Why a token that can be parsed is refused (the note of HSD_SKIPPED_POLYS says it)
NOT_RCRS_BASE = "the base before the position is not the rCRS's"
NOT_NUMBERED = "the insertion is not numbered from 1"
TWO_INSERTIONS = "two insertions at one place"
SPLIT_RANGE = "a dash before a later deletion may be a range with a space in it"
#: The longest run of deleted positions a bundled tree has (8281-8289d): a dash and a
#: deletion fewer positions apart than this may be one range; further apart they are two
#: deletions (C1's 249d and 290d)
LONGEST_RUN = 9
#: A deletion as a dash with no base before it, and one written with d or del
_BARE_DASH = re.compile(r"^\d+-$")
_D_DELETION = re.compile(r"^\d+d(?:el)?$", re.IGNORECASE)

#: The position, or start-end span, a token names wherever it stands in the token
NAMED_SPAN = re.compile(r"(\d+)(?:-(\d+))?")
_FIRM = frozenset("ACGT")


def _named_positions(token: str) -> range:
    """The positions in 1-16569 a token that cannot be parsed names, wherever in it."""
    match = NAMED_SPAN.search(token)
    if match is None:
        return range(0)
    start = int(match.group(1))
    end = int(match.group(2)) if match.group(2) else start
    # clamped first: a junk span may be far longer than the genome
    return range(max(start, 1), min(end, MTDNA_LENGTH) + 1)


def _overlap(first: Insertion, second: Insertion) -> bool:
    """Whether two insertion tokens at one anchor both name an inserted place."""
    return first.index < second.index + len(second.bases) and second.index < first.index + len(
        first.bases
    )


def _insertions_reason(tokens: list[Insertion]) -> str | None:
    """Why the insertion tokens written at one anchor cannot be read together, or None.

    One sequence has one base at an inserted place: two firm tokens that are not the same
    token and name one place (``5752.1A 5752.1C``, ``5752.1A 5752.1AA``, ``309.1CC 309.2C``)
    are refused, whatever their order. Haplogrep 3.3.2 gives no reading to copy: it stops
    on the file. An N or code at an index beside a base there is no clash (TASKS.md B18).
    The inserted bases are numbered from 1 without a gap (EMPOP's Mitotype rule: ``309.2C``
    is not possible without ``309.1C``).
    """
    firm = [token for token in dict.fromkeys(tokens) if set(token.bases) <= _FIRM]
    for place, first in enumerate(firm):
        if any(_overlap(first, second) for second in firm[place + 1 :]):
            return TWO_INSERTIONS
    length: dict[int, int] = {}
    for token in tokens:
        length[token.index] = max(length.get(token.index, 0), len(token.bases))
    expected = 1
    for index in sorted(length):
        if index != expected:
            return NOT_NUMBERED
        expected = index + length[index]
    return None


def _split_ranges(parsed: list[Parsed]) -> tuple[dict[str, str], set[int]]:
    """The halves of what may be a deletion range with a space in it (``8281- 8289d`` for
    ``8281-8289d``), each with the reason, and every position from the first to the last.

    Each half can be read alone, as a deletion of one position, and the two together say
    the positions between are the reference: a sequence nobody meant, called another
    haplogroup in silence. Only a dash with no base before it, directly followed by a
    deletion written with d or del more than 1 and fewer than LONGEST_RUN positions on, is
    taken for one: neighbours mean the same either way, and a pair further apart cannot be
    told from two deletions. A split range longer than that is not detected."""
    reasons: dict[str, str] = {}
    positions: set[int] = set()
    for (token, _, state), (after, _, end) in itertools.pairwise(parsed):
        if not token.endswith("-") or state is None or end is None:
            continue
        if not (_BARE_DASH.match(token) and _D_DELETION.match(after)):
            continue
        if 1 < end.position - state.position < LONGEST_RUN:
            reasons[token] = reasons[after] = SPLIT_RANGE
            last = min(end.position, MTDNA_LENGTH)
            positions.update(range(max(state.position, 1), last + 1))
    return reasons, positions


def refusals(parsed: list[Parsed], already: dict[str, str]) -> tuple[dict[str, str], set[int]]:
    """The tokens that can be parsed and are refused all the same, each with the reason,
    and the positions in 1-16569 named by every token that is not read: those and the ones
    that cannot be parsed (``73G!``, a back mutation; ``(16519C)``; ``188U``). All are
    skipped (HSD_SKIPPED_POLYS) and say nothing usable, so their positions are unobserved,
    not read as the reference base inside the range.

    Refused: the tokens the notation refuses (``already``, each with its reason: a range
    with ``d`` as EMPOP's), a base before the position that is not the rCRS base (``A3010G``: the line is
    mistyped, or written against another reference), the insertion tokens of an anchor
    that are not numbered from 1 or give two bases for one place, and the halves of a
    deletion range with a space in it (``_split_ranges``)."""
    rcrs = rcrs_sequence()
    split, positions = _split_ranges(parsed)
    reasons: dict[str, str] = {**already, **split}
    insertions: dict[int, list[tuple[str, Insertion]]] = {}
    for token, ref, state in parsed:
        if token in split:
            continue
        if state is None or token in already:
            positions.update(_named_positions(token))
        elif not 1 <= state.position <= MTDNA_LENGTH:
            continue
        elif ref is not None and ref != rcrs[state.position - 1]:
            reasons[token] = NOT_RCRS_BASE
            positions.add(state.position)
        elif isinstance(state, Insertion):
            insertions.setdefault(state.position, []).append((token, state))
    for anchor, written in insertions.items():
        if len(written) == 1 and written[0][1].index == 1:
            continue
        reason = _insertions_reason([state for _, state in written])
        if reason is not None:
            reasons.update((token, reason) for token, _ in written)
            positions.add(anchor)
    return reasons, positions


def read_states(
    parsed: list[Parsed],
    refused: dict[str, str],
    observed_range: frozenset[int] | None,
    source: str,
) -> tuple[dict[int, AlleleObservation], dict[int, dict[int, str]], list[str], frozenset[int]]:
    """Substitution and deletion observations by position, inserted bases by anchor and
    index, the polymorphisms skipped (unreadable, ``refused`` or outside 1-16569), as
    written, and the positions written with two different states, which hold both
    (``_keep_both``).

    A deletion is moved towards its 3'-most placement across unlisted positions inside
    ``observed_range``, the only ones known to be reference, never outside it. With no
    range (None) it is moved across any unlisted position: reporting a deletion means
    that stretch was sequenced, so only a variant listed on the line stops it
    (TASKS.md A24, owner decision of 2026-12-03).
    """
    rcrs = rcrs_sequence()
    variants: dict[int, AlleleObservation] = {}
    inserted: dict[int, dict[int, str]] = {}
    deleted: list[int] = []
    skipped: list[str] = []
    twice: dict[int, set[str]] = {}
    for token, _, state in parsed:
        if state is None or (refused and token in refused):
            skipped.append(token)
            continue
        pos = state.position
        last = state.end if isinstance(state, Deletion) else pos
        if not (1 <= pos and last <= MTDNA_LENGTH):
            skipped.append(token)
        elif isinstance(state, Substitution):
            prior = variants.get(pos)
            if prior is not None and prior.major_allele != state.base:
                twice.setdefault(pos, {prior.major_allele}).add(state.base)
            variants[pos] = AlleleObservation(
                position=pos, ref_allele=rcrs[pos - 1], alleles={state.base: 1.0}, source=source
            )
        elif isinstance(state, Insertion):
            # an N or code at an index is kept over a base there, in either order
            at_anchor = inserted.setdefault(pos, {})
            if set(at_anchor.get(state.index, "")) <= _FIRM:
                at_anchor[state.index] = state.bases
        else:
            deleted.extend(range(pos, last + 1))
    if twice or (deleted and not variants.keys().isdisjoint(deleted)):
        deleted = _keep_both(variants, deleted, twice)
    contradicted = frozenset(twice)
    placed = _with_deletions(variants, deleted, observed_range, source, contradicted)
    return placed, inserted, skipped, contradicted


def _rank(state: str, ref: str) -> tuple[bool, bool, int]:
    """The place of a state among those written at one position: a base before a
    deletion, a base that is not the reference before the reference, then A, C, G, T."""
    return state == DELETED, state == ref, "ACGT-".index(state)


def _keep_both(
    variants: dict[int, AlleleObservation], deleted: list[int], twice: dict[int, set[str]]
) -> list[int]:
    """Each position written with two different states (``twice``, and a base beside a
    deletion) holds them all in ``variants``: the observation's own state is the first by a
    fixed rank, whatever the order written, and the rest are its ``other_states``. The rank
    only makes the profile one and the same for either order; the tree chooses which state
    counts when the sample is scored (TASKS.md B23, R-286, R-293: both kept, as Haplogrep 3
    keeps them). The positions ``twice`` gains are the base-and-deletion ones. Returns
    ``deleted`` less the positions that hold a base too."""
    for pos in deleted:
        if pos in variants:
            twice.setdefault(pos, {variants[pos].major_allele}).add(DELETED)
    for pos, states in twice.items():
        was = variants[pos]
        first, *others = sorted(states, key=lambda state: _rank(state, was.ref_allele))
        variants[pos] = replace(was, alleles={first: 1.0}, other_states=tuple(others))
    return [pos for pos in deleted if pos not in twice]


def _with_deletions(
    variants: dict[int, AlleleObservation],
    deleted: list[int],
    observed_range: frozenset[int] | None,
    source: str,
    contradicted: frozenset[int] = frozenset(),
) -> dict[int, AlleleObservation]:
    """``variants`` with a deletion at each ``deleted`` position, each run of them moved
    to its 3'-most placement in rCRS, where the tree's deletions are compared
    (evehap.core.indels): only across positions in ``observed_range``, or across any
    unlisted position with no range (``read_states``). A run that touches a ``contradicted``
    position (two states written there) is not moved: such a position is not one sequence,
    so there is none to spell another way (TASKS.md B23)."""
    if not deleted:
        return dict(variants)
    rcrs = rcrs_sequence()
    deletions = {
        pos: AlleleObservation(
            position=pos,
            ref_allele=rcrs[pos - 1],
            alleles={DELETED: 1.0},
            source=source,
        )
        for pos in deleted
    }
    outside: frozenset[int] = frozenset()
    if observed_range is not None:
        outside = frozenset(range(1, MTDNA_LENGTH + 1)) - observed_range
    return right_align_deleted({**variants, **deletions}, rcrs, True, outside | contradicted)


def by_stored_anchor(
    inserted: dict[int, dict[int, str]], is_listed: Callable[[int], bool]
) -> dict[int, str]:
    """Inserted bases by the anchor they are stored at: their 3'-most placement along the
    rCRS, up to and not past the first position the line lists as not the rCRS base
    (``is_listed``). The sample is not the rCRS there, so the repeat the insertion slides
    along ends: ``16191.1C 16192T`` stays at 16191, where moved to 16193 it would be another
    sequence (TASKS.md B23 gap 10). Moving it further along the sample's own sequence is
    re-alignment, which is not done here. Insertions written at two anchors of one repeat
    end at one anchor (``59.1T`` and ``60.1T 60.2T`` at 60): their bases are joined, the
    5'-most anchor's first, so no inserted base is lost."""
    rcrs = rcrs_sequence()
    stored: dict[int, str] = {}
    for anchor in sorted(inserted):
        by_index = inserted[anchor]
        bases = "".join(by_index[i] for i in sorted(by_index)).upper()
        moved, rotated = right_align_insertion(anchor, bases, rcrs)
        if moved > anchor:
            stop = next((p for p in range(anchor + 1, moved + 1) if is_listed(p)), None)
            if stop is not None:
                moved = stop - 1
                turn = (moved - anchor) % len(bases)
                rotated = bases[turn:] + bases[:turn]
        stored[moved] = stored.get(moved, "") + rotated
    return stored
