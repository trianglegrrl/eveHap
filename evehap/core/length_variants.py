"""A sequence's length-variant regions read as the published alignment (TASKS.md A38, A39,
B23 gap 6; ``docs/design/fasta-alignment.md``).

An aligner writes the cheapest gaps, and in a repeat that is rarely the spelling the tree
and the forensic literature use: ``310d`` for ``310C 315d``, ``309.1CT 310C`` for ``309.1C
315.1C``, ``16189d`` for ``16189C 16193d``, ``513d 514d`` for ``513A 523d 524d``. The
published alignment is not a property of the sequence alone. It is the series of events a
database makes likeliest (Bandelt and Parson 2008; Parson et al. 2014; Huber et al. 2018,
SAM 2), and EMPOP's rates are not published. What is done here is SAM 2's event model in
small, with rates counted on the tree in use:

- a window of the rCRS around each length hotspot of Huber's Table 2 (``WINDOWS``);
- the sample's bases there spelled as the cheapest series of substitutions, insertions,
  deletions and steps of a listed repeat (``spell``), an event costing the log of how rare
  it is among the tree's branches, SAM 2's caps for an event no branch has, and 0.4 for a
  step of a repeat;
- a guard (``accepted``): the reader's spelling stands unless the new one has fewer
  steps (or as many, in the two C tracts with a T), or the reader's holds an indel nobody
  publishes, and never at the price of ``16189C`` or of ``310C`` turned into anything but
  the rCRS's T. No more than ``MOST_INSERTED`` bases inserted are looked at, and an
  insertion of ``KEPT_WHOLE_FROM`` bases or more that nobody publishes is not cut into
  pieces;
- a last check (``_decided``): a spelling that does not give the record's own bases back
  is refused, whatever the guard says of it.

The spelling depends on the tree, as scoring does: ``310.1T`` is J2a1a1a's own mutation on
one tree and ``311T 315.1C`` on another. ``read_in_tree_notation`` runs after this and
still reads a window that is exactly one of the tree's motifs in the tree's notation.

A window with one or two unread bases (an N) is spelled once for each base they may be; a
position every reading agrees on gets its state and any other is left unread, so that an
uninterrupted C tract carries ``16189C`` and nothing is claimed of the bases the N may
sit on (A38).
"""

import math
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass
from itertools import product
from types import MappingProxyType

from evehap.core.polys import DELETED
from evehap.core.tree_spellings import Combination, StateKey, indels_of, local_sequence

#: Costs are thousandths of SAM 2's log-likelihood ratio (Huber et al. 2018, 2.4)
#: One unit added to or taken from a listed repeat (Huber works an example at 0.4), and a
#: substitution that is the convention for a length change (16183C)
UNIT_COST = 400
#: A transition no branch of the tree has
UNSEEN_TRANSITION_COST = 2000
#: A transversion no branch has, and each inserted or deleted base no branch has
UNSEEN_COST = 2667
TRANSITIONS = frozenset({("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")})
BASES = "ACGT"
#: An unread base of the sample
UNREAD = "N"
#: More unread bases in a window than this and it is left as the reader wrote it
MOST_UNREAD = 2
#: A window longer than the rCRS by more than this is left as the reader wrote it: the
#: trees' longest insertion in a window is 18 bases (two units after 8289), and a longer
#: one (an 80-base insertion at 72) is no length variant of a repeat
MOST_INSERTED = 18
#: An insertion of the reader's of this many bases or more that nobody publishes (no units
#: of a listed repeat, no insertion of the tree) is not cut into pieces: the trees'
#: longest insertion in a window, the nine-base repeat after 8289 aside, is two bases
#: (``60.1TT``), so a longer one is no length variant the model knows, and its pieces
#: are private variants for one event
KEPT_WHOLE_FROM = 3


@dataclass(frozen=True)
class Run:
    """A repeat whose length varies: ``motif`` repeated over ``first..last`` of the rCRS."""

    first: int
    last: int
    motif: str


@dataclass(frozen=True)
class Window:
    """Positions ``first..last`` of the rCRS that are spelled together.

    Attributes:
        runs: The repeats in it whose length may change at 0.4 a unit
        conventions: Substitutions that are the published way to write a length change
            (Bandelt and Parson 2008, rule 2: the A tract's as 16183C, 16182C, 16181C)
        fixed: The interruption of a long C tract that rule 2 fixes, as (position, the
            base the tract is scored with): (310, "C"), (16189, "C"); None elsewhere
        keeps_fixed: Whether the fixed base, once read, may not go back to the rCRS's
            (16189C is never dropped; 310C may go back to T, A39)
    """

    first: int
    last: int
    runs: tuple[Run, ...] = ()
    conventions: frozenset[StateKey] = frozenset()
    fixed: StateKey | None = None
    keeps_fixed: bool = False


#: Huber et al. 2018, Table 2, each hotspot with its junctions, and 50-70 and 247-249
#: (their section 3.1). 291 is left out: the reader writes it as published
WINDOWS = (
    Window(53, 73, (Run(57, 60, "T"),)),
    Window(246, 250),
    Window(302, 318, (Run(303, 309, "C"), Run(311, 315, "C")), fixed=(310, "C")),
    Window(451, 464, (Run(452, 455, "T"), Run(461, 463, "C"))),
    Window(512, 526, (Run(515, 524, "AC"),)),
    Window(566, 577, (Run(568, 573, "C"),)),
    Window(954, 967, (Run(956, 960, "C"),)),
    Window(5893, 5901, (Run(5895, 5899, "C"),)),
    Window(
        8268,
        8291,
        (Run(8272, 8276, "C"), Run(8281, 8285, "C"), Run(8272, 8289, "CCCCCTCTA")),
    ),
    # from 16175: a window whose first base is changed is not spelled, and 16179T is a
    # state of the tree beside the tract
    Window(
        16175,
        16197,
        (Run(16190, 16193, "C"),),
        frozenset({(16181, "C"), (16182, "C"), (16183, "C")}),
        fixed=(16189, "C"),
        keeps_fixed=True,
    ),
    Window(16257, 16264, (Run(16259, 16262, "C"),)),
)


@dataclass(frozen=True)
class TreeRates:
    """How many branches of a tree write each event.

    Attributes:
        substitutions: By (position, base)
        deletions: By (first, last) of a run of deleted positions
        insertions: By (anchor, the bases inserted after it)
        branches: The tree's nodes
    """

    substitutions: Mapping[StateKey, int]
    deletions: Mapping[tuple[int, int], int]
    insertions: Mapping[tuple[int, str], int]
    branches: int

    def cost(self, count: int, cap: int) -> int:
        """The cost of an event ``count`` branches write, ``cap`` at most."""
        rate = count / self.branches
        return min(cap, max(1, round(1000 * math.log10((1 - rate) / rate) / 3)))


def tree_rates(
    branches: Iterable[tuple[frozenset[StateKey], frozenset[StateKey]]], length: int
) -> TreeRates:
    """The events new on each branch, counted.

    Args:
        branches: For each node, its expected (position, state key) pairs and its
            parent's (none for the root)
        length: The reference's length
    """
    substitutions: Counter[StateKey] = Counter()
    deletions: Counter[tuple[int, int]] = Counter()
    insertions: Counter[tuple[int, str]] = Counter()
    count = 0
    for own, parent in branches:
        count += 1
        for position, key in own - parent:
            if not _is_indel(key):
                substitutions[(position, key)] += 1
        # most branches change no indel, and a node's indels are made of its indel
        # states alone: the rest is not looked at (half a second a run otherwise)
        if not any(_is_indel(key) for _, key in own ^ parent):
            continue
        before = indels_of(frozenset(s for s in parent if _is_indel(s[1])), length)
        for kind, first, last, bases in (
            indels_of(frozenset(s for s in own if _is_indel(s[1])), length) - before
        ):
            if kind == "del":
                deletions[(first, last)] += 1
            else:
                insertions[(first, bases)] += 1
    return TreeRates(
        MappingProxyType(dict(substitutions)),
        MappingProxyType(dict(deletions)),
        MappingProxyType(dict(insertions)),
        count,
    )


def _is_indel(key: str) -> bool:
    """Whether a state key is a deleted position or inserted bases."""
    return key == DELETED or key.startswith(".")


#: A step of an alignment: ("M",), ("S", position, base), ("D", first position, bases
#: deleted, kind) or ("I", anchor, bases inserted, kind)
Move = tuple
#: (cost, events)
Cost = tuple[int, int]
_NEVER: Cost = (10**9, 10**9)
#: In a traceback from the 3' end an indel is taken before a substitution or a match, so
#: that it lies as far 3' as a cheapest alignment has it (Bandelt and Parson's rule 3)
_ORDER = {"I": 0, "D": 1, "S": 2, "M": 3}


def spell(window: Window, bases: str, rates: TreeRates, reference: str) -> Combination:
    """``bases``, the sample's sequence over ``window``, as the cheapest series of events
    against ``reference``: what is not the reference's, and the bases inserted."""
    ref = reference[window.first - 1 : window.last]
    back = _filled(window, ref, bases, rates)
    alleles: dict[int, str] = {}
    inserted: dict[int, str] = {}
    i, j = len(ref), len(bases)
    while (i, j) != (0, 0):
        i, j, move = min(back[i][j], key=lambda step: (_ORDER[step[2][0]], step[2]))
        if move[0] == "S":
            alleles[move[1]] = move[2]
        elif move[0] == "D":
            alleles.update(dict.fromkeys(range(move[1], move[1] + move[2]), DELETED))
        elif move[0] == "I":
            inserted[move[1]] = move[2] + inserted.get(move[1], "")
    alleles = _deletions_placed(window, alleles, inserted, reference)
    return Combination(tuple(sorted(alleles.items())), tuple(sorted(inserted.items())))


def _filled(
    window: Window, ref: str, bases: str, rates: TreeRates
) -> list[list[list[tuple[int, int, Move]]]]:
    """For each (reference index, sample index), the steps a cheapest alignment of the
    prefixes ends in, each with the cell it comes from."""
    n, m = len(ref), len(bases)
    best = [[_NEVER] * (m + 1) for _ in range(n + 1)]
    back: list[list[list[tuple[int, int, Move]]]] = [
        [[] for _ in range(m + 1)] for _ in range(n + 1)
    ]
    best[0][0] = (0, 0)
    tree = _tree_moves(window, rates)
    for i in range(n + 1):
        for j in range(m + 1):
            if best[i][j] == _NEVER:
                continue
            for i2, j2, cost, move in _moves(window, ref, bases, rates, tree, i, j):
                total = (best[i][j][0] + cost, best[i][j][1] + (move[0] != "M"))
                if total < best[i2][j2]:
                    best[i2][j2] = total
                    back[i2][j2] = [(i, j, move)]
                elif total == best[i2][j2]:
                    back[i2][j2].append((i, j, move))
    return back


#: The tree's deletions that start at a reference index, as (length, cost), and its
#: insertions before it, as (bases, cost)
_TreeMoves = tuple[dict[int, list[tuple[int, int]]], dict[int, list[tuple[str, int]]]]


def _tree_moves(window: Window, rates: TreeRates) -> _TreeMoves:
    deletions: dict[int, list[tuple[int, int]]] = {}
    for (first, last), count in rates.deletions.items():
        if window.first <= first and last <= window.last:
            cost = rates.cost(count, UNSEEN_COST)
            deletions.setdefault(first - window.first, []).append((last - first + 1, cost))
    insertions: dict[int, list[tuple[str, int]]] = {}
    for (anchor, bases), count in rates.insertions.items():
        if window.first <= anchor < window.last:
            cost = rates.cost(count, UNSEEN_COST)
            insertions.setdefault(anchor - window.first + 1, []).append((bases, cost))
    return deletions, insertions


def _moves(
    window: Window, ref: str, bases: str, rates: TreeRates, tree: _TreeMoves, i: int, j: int
) -> Iterator[tuple[int, int, int, Move]]:
    """Every step from (reference index ``i``, sample index ``j``): the cell it leads to,
    its cost and the step."""
    position = window.first + i
    if i < len(ref) and j < len(bases):
        yield i + 1, j + 1, *_base_move(window, rates, position, ref[i], bases[j])
    for run in window.runs:
        size = len(run.motif)
        within = run.first <= position and position + size - 1 <= run.last
        if within and ref[i : i + size] == run.motif:
            yield i + size, j, UNIT_COST, ("D", position, size, "unit")
        if run.first <= position - 1 <= run.last and bases[j : j + size] == run.motif:
            yield i, j + size, UNIT_COST, ("I", position - 1, run.motif, "unit")
    for size, cost in tree[0].get(i, ()):
        yield i + size, j, cost, ("D", position, size, "tree")
    for inserted, cost in tree[1].get(i, ()):
        if bases[j : j + len(inserted)] == inserted:
            yield i, j + len(inserted), cost, ("I", position - 1, inserted, "tree")
    if i < len(ref):
        yield i + 1, j, UNSEEN_COST, ("D", position, 1, "generic")
    if j < len(bases):
        yield i, j + 1, UNSEEN_COST, ("I", position - 1, bases[j], "generic")


def _base_move(
    window: Window, rates: TreeRates, position: int, ref: str, base: str
) -> tuple[int, Move]:
    """The cost and the step of reading ``base`` at ``position``."""
    if ref == base:
        return 0, ("M",)
    move = ("S", position, base)
    if (position, base) in window.conventions:
        return UNIT_COST, move
    unseen = UNSEEN_TRANSITION_COST if (ref, base) in TRANSITIONS else UNSEEN_COST
    count = rates.substitutions.get((position, base))
    return (unseen if count is None else rates.cost(count, unseen)), move


def _deletions_placed(
    window: Window, alleles: dict[int, str], inserted: Mapping[int, str], reference: str
) -> dict[int, str]:
    """``alleles`` with each run of deleted positions moved 3' over the reference's own
    bases while the sequence stays the same, inside the window, as a reader's deletion is
    (``evehap.adapters.deletions``): units of a repeat and a base beside them are one
    deletion to whoever reads the row."""
    placed = dict(alleles)
    for first, last in reversed(_deleted_runs(placed)):
        while (
            last < window.last
            and reference[first - 1] == reference[last]
            and last + 1 not in placed
            and not any(anchor in inserted for anchor in range(first - 1, last + 2))
        ):
            del placed[first]
            placed[last + 1] = DELETED
            first, last = first + 1, last + 1
    return placed


def _deleted_runs(alleles: Mapping[int, str]) -> list[tuple[int, int]]:
    """(first, last) of each run of deleted positions, 5' to 3'."""
    runs: list[tuple[int, int]] = []
    for position in sorted(p for p, allele in alleles.items() if allele == DELETED):
        if runs and runs[-1][1] == position - 1:
            runs[-1] = (runs[-1][0], position)
        else:
            runs.append((position, position))
    return runs


def steps(window: Window, spelling: Combination) -> int:
    """The differences of a spelling: a substitution, an indel, and each unit of a length
    change of a listed repeat. Counting each unit is eveHap's choice for the guard (nine
    inserted C are not one difference to be had for three substitutions); Huber counts a
    length change once and makes its cost grow with each unit."""
    alleles = dict(spelling.alleles)
    count = sum(1 for allele in alleles.values() if allele != DELETED)
    for first, last in _deleted_runs(alleles):
        size = last - first + 1
        units = [
            len(run.motif)
            for run in window.runs
            if run.first <= first and last <= run.last and size % len(run.motif) == 0
        ]
        count += size // max(units) if units else 1
    for anchor, bases in spelling.insertions:
        units = [
            len(run.motif)
            for run in window.runs
            if run.first <= anchor <= run.last
            and bases == run.motif * (len(bases) // len(run.motif))
        ]
        count += len(bases) // max(units) if units else 1
    return count


def unpublished_indels(
    window: Window, spelling: Combination, rates: TreeRates, reference: str
) -> int:
    """The indels of a spelling that are neither whole units of a listed repeat nor an
    indel the tree writes: what no source publishes."""
    count = 0
    for first, last in _deleted_runs(dict(spelling.alleles)):
        size = last - first + 1
        unit = any(
            run.first <= first
            and last <= run.last
            and size % len(run.motif) == 0
            and reference[first - 1 : last] == run.motif * (size // len(run.motif))
            for run in window.runs
        )
        count += not unit and (first, last) not in rates.deletions
    for anchor, bases in spelling.insertions:
        count += not _is_published(window, anchor, bases, rates)
    return count


def _is_published(window: Window, anchor: int, bases: str, rates: TreeRates) -> bool:
    """Whether an insertion is whole units of a listed repeat or one the tree writes."""
    unit = any(
        run.first <= anchor <= run.last and bases == run.motif * (len(bases) // len(run.motif))
        for run in window.runs
    )
    return unit or (anchor, bases) in rates.insertions


def cut_into_pieces(window: Window, old: Combination, new: Combination, rates: TreeRates) -> bool:
    """Whether ``new`` makes pieces of an insertion of the reader's that is one event: of
    ``KEPT_WHOLE_FROM`` bases or more, nobody's published length variant, and ``new``
    has at least two more tokens than ``old`` (one more is a repeat's units taken out of
    it, ``5894.1AACCCC`` as ``5894.1AA 5899.1CCCC``)."""
    whole = any(
        len(bases) >= KEPT_WHOLE_FROM and not _is_published(window, anchor, bases, rates)
        for anchor, bases in old.insertions
    )
    more = len(new.insertions) + len(new.alleles) - len(old.insertions) - len(old.alleles)
    return whole and more >= 2


def accepted(
    window: Window, old: Combination, new: Combination, rates: TreeRates, reference: str
) -> bool:
    """Whether ``new`` may take the place of the reader's ``old``: least differences,
    unless the reader's is a spelling nobody publishes (SWGDAM 2024, 4.4), never at
    the price of the base a long C tract is scored with, and never as pieces of one
    long insertion."""
    if window.fixed is not None:
        position, base = window.fixed
        rcrs = reference[position - 1]
        was = dict(old.alleles).get(position, rcrs)
        now = dict(new.alleles).get(position, rcrs)
        allowed = (base,) if window.keeps_fixed else (base, rcrs)
        if was == base and now not in allowed:
            return False
    if cut_into_pieces(window, old, new, rates):
        return False
    if unpublished_indels(window, old, rates, reference):
        return True
    before, after = steps(window, old), steps(window, new)
    return after < before or (after == before and window.fixed is not None)


@dataclass(frozen=True)
class Reading:
    """What a profile shows in a window.

    Attributes:
        bases: Its sequence there, ``UNREAD`` for an unread base
        spelling: The states that are not the reference's and the bases inserted
        unread: The positions of the unread bases, in order
    """

    bases: str
    spelling: Combination
    unread: tuple[int, ...]


@dataclass(frozen=True)
class Respelling:
    """What a window is read as instead: ``spelling`` at the positions that are read,
    and ``unread``, the positions nothing is claimed of."""

    spelling: Combination
    unread: tuple[int, ...]


def respelled(
    window: Window, reading: Reading, rates: TreeRates, reference: str
) -> Respelling | None:
    """What ``reading`` is read as instead, or None if it stands: it is spelled as it
    would be already, the guard keeps it, it is too long, an event of it touches the
    window's edge, or its unread bases leave an insertion undecided."""
    if len(reading.bases) - (window.last - window.first + 1) > MOST_INSERTED:
        return None
    if _at_the_edge(window, reading.spelling):
        return None
    if not reading.unread:
        new = _decided(window, reading.bases, reading.spelling, rates, reference)
        return None if new == reading.spelling else Respelling(new, ())
    readings = [
        _decided(window, bases, old, rates, reference)
        for bases, old in _completions(reading, reference)
    ]
    merged = _agreed(window, readings, reading, reference)
    if merged is None or (merged.spelling, merged.unread) == (reading.spelling, reading.unread):
        return None
    return merged


def _at_the_edge(window: Window, spelling: Combination) -> bool:
    """Whether the first or last position is deleted or bases follow the last: the event
    may go on outside the window."""
    alleles = dict(spelling.alleles)
    edges = (alleles.get(window.first), alleles.get(window.last))
    return DELETED in edges or window.last in dict(spelling.insertions)


def _decided(
    window: Window, bases: str, old: Combination, rates: TreeRates, reference: str
) -> Combination:
    """The model's spelling of ``bases`` if the guard takes it and it gives ``bases``
    back, else ``old``.

    The model may put an insertion of its own at the position before the window, where
    ``old`` may hold one of the record's that is no part of ``bases``; written there it
    would replace the record's. Such a spelling does not give the window's bases and the
    reader's stands."""
    new = spell(window, bases, rates, reference)
    if new == old or not accepted(window, old, new, rates, reference):
        return old
    if not _gives(window, new, bases, reference):
        return old
    return new


def _gives(window: Window, spelling: Combination, bases: str, reference: str) -> bool:
    """Whether ``spelling`` within ``window`` is the sequence ``bases``."""
    written = local_sequence(
        window.first, window.last, dict(spelling.alleles), dict(spelling.insertions), reference
    )
    return written == bases


def _completions(reading: Reading, reference: str) -> Iterator[tuple[str, Combination]]:
    """The reading with each base its unread bases may be: the sequence and the
    reader's spelling of it."""
    places = [i for i, base in enumerate(reading.bases) if base == UNREAD]
    for filled in product(BASES, repeat=len(places)):
        bases = list(reading.bases)
        alleles = dict(reading.spelling.alleles)
        for place, position, base in zip(places, reading.unread, filled, strict=True):
            bases[place] = base
            if base != reference[position - 1]:
                alleles[position] = base
        yield "".join(bases), Combination(
            tuple(sorted(alleles.items())), reading.spelling.insertions
        )


def _agreed(
    window: Window, readings: list[Combination], reading: Reading, reference: str
) -> Respelling | None:
    """The state every one of ``readings`` has at a position, and the positions they
    differ at, or that were unread, left unread; None if they differ in what is inserted."""
    if len({spelling.insertions for spelling in readings}) != 1:
        return None
    alleles: dict[int, str] = {}
    unread = set(reading.unread)
    for position in range(window.first, window.last + 1):
        rcrs = reference[position - 1]
        states = {dict(spelling.alleles).get(position, rcrs) for spelling in readings}
        if len(states) != 1:
            unread.add(position)
        elif position not in unread and (state := states.pop()) != rcrs:
            alleles[position] = state
    return Respelling(
        Combination(tuple(sorted(alleles.items())), readings[0].insertions),
        tuple(sorted(unread)),
    )
