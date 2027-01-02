"""Whether a sample's insertion or deletion is the same bases as another spelling the tree
has (TASKS.md B23, R-306; ``docs/design/hsd-notation.md``, "An indel the tree writes another
way").

An HSD line is read as written. Moving each indel to its 3'-most place along the rCRS, and
reading a cluster of the tree in the tree's notation (``evehap.core.tree_spellings``), make
most spellings one. What is left is a line whose tokens and the tree's are different events
for the same bases, further apart than a cluster: ``513d 514d`` for M30a's ``513A`` with
the hotspot ``523d 524d``. Such a line is not re-aligned (that is B25); it is found here, so
that the row can say so.

Nothing here reads a list of such pairs. A window of the sample is compared, base for
base, with what each node of the tree carries there.
"""

from collections.abc import Collection, Iterable, Iterator
from typing import NamedTuple

from evehap.core.hotspots import parsed_hotspots
from evehap.core.indels import deletion_runs
from evehap.core.polys import DELETED, UNSCORED_INSERTION, UNSCORED_POSITION, Mutation
from evehap.core.profile import MTDNA_LENGTH
from evehap.core.tree_spellings import Combination, StateKey, combination_of, local_sequence

#: A state at a position: a base, ``DELETED``, or INSERTED and the bases inserted after it
Token = tuple[int, str]
INSERTED = "+"
#: Positions either side of an unknown indel that are compared. The tree's spelling of the
#: AC repeat, 513A with 523d 524d, is 11 from 513d; of the C tract, 16183C, 10 from 16193.1C
REACH = 12
#: More spellings of one window than this and none is named
MOST_SPELLINGS = 64
#: A merged window of more positions than this is not judged: only a line with an unknown
#: indel every few positions makes one, and the search goes one call deeper a position
WIDEST = 200


class Respelling(NamedTuple):
    """What a sample reads in a window and what the tree writes for the same bases."""

    #: The sample's tokens the tree's spelling does not hold, in position order
    read: tuple[Token, ...]
    #: The tokens of the tree's spelling the sample does not hold
    tree: tuple[Token, ...]
    #: Those of ``tree`` that are a state of a node (the others are hotspots)
    unmatched: tuple[Token, ...]


def tokens_of(combination: Combination) -> frozenset[Token]:
    """A combination's alleles and insertions as tokens."""
    inserted = ((anchor, INSERTED + bases) for anchor, bases in combination.insertions)
    return frozenset([*combination.alleles, *inserted])


def is_indel(token: Token) -> bool:
    """Whether a token is a deleted position or inserted bases."""
    return token[1] == DELETED or token[1].startswith(INSERTED)


class TreeSpellings:
    """What a tree writes: the states of its nodes, its hotspots, and the states each node
    carries in a window. Made once for a tree, in one pass over its nodes' states with
    nothing parsed; what is asked of a window or an anchor is worked out then, and kept."""

    def __init__(
        self,
        node_keys: Iterable[Collection[StateKey]],
        node_sequences: Iterable[Collection[StateKey]],
        hotspots: Iterable[str],
        unscored: Iterable[Mutation] = (),
    ) -> None:
        """
        Args:
            node_keys: Each node's (position, state key) pairs as it is scored
            node_sequences: Each node's pairs that spell its sequence, in the same order
            hotspots: The tree's hotspot polys (``Phylotree.hotspot_polys``)
            unscored: The tree's polys that say no definite state (``965.XC``, ``8289``)
        """
        keyed = list(node_keys)
        #: The nodes, by number, that carry each state in the spelling of their sequence
        self._nodes_of: dict[StateKey, list[int]] = {}
        for index, states in enumerate(node_sequences):
            for state in states:
                self._nodes_of.setdefault(state, []).append(index)
        # a state some node is scored by and none spells (an insertion keyed past the
        # node's own state): the keys of the nodes that have one are kept whole
        only_keyed = set().union(*keyed) - self._nodes_of.keys()
        self._keyed = [keys for keys in keyed if not only_keyed.isdisjoint(keys)]
        self._states = frozenset(self._nodes_of.keys() | only_keyed)
        self._keys_at: dict[int, list[str]] = {}
        for position, key in self._states:
            self._keys_at.setdefault(position, []).append(key)
        #: The hotspot polys, each a token
        self.hotspots = frozenset(
            (position, INSERTED + bases if inserted else bases)
            for position, inserted, bases in parsed_hotspots(hotspots)
        )
        #: Hotspot deletions that touch are one deletion (523d with 524d)
        deleted = sorted(position for position, state in self.hotspots if state == DELETED)
        self.hotspot_runs = tuple(
            frozenset((position, DELETED) for position in range(first, last + 1))
            for first, last in deletion_runs(deleted, MTDNA_LENGTH)
        )
        #: Where the tree writes an insertion of a length it does not say (965.XC: the
        #: anchor and the repeated bases), or a position and no state (8289)
        self._repeats = frozenset(
            (poly.position, poly.derived) for poly in unscored if poly.kind == UNSCORED_INSERTION
        )
        self._bare = frozenset(p.position for p in unscored if p.kind == UNSCORED_POSITION)
        self._inserted: dict[int, frozenset[str]] = {}
        self._motifs: dict[tuple[int, int], frozenset[frozenset[Token]]] = {}
        #: The answer for a window and the tokens of a sample there, kept by whoever asks
        self.answers: dict[tuple[int, int, frozenset[Token]], Respelling | None] = {}

    def _by_node(self, positions: Iterable[int], insertions: bool) -> list[list[StateKey]]:
        """The states each node carries at ``positions`` in the spelling of its sequence
        (only its insertion keys, if ``insertions``), a list for each node that has any."""
        found: dict[int, list[StateKey]] = {}
        for position in positions:
            for key in self._keys_at.get(position, ()):
                if insertions and not key.startswith("."):
                    continue
                for node in self._nodes_of.get((position, key), ()):
                    found.setdefault(node, []).append((position, key))
        return list(found.values())

    def _inserted_at(self, anchor: int) -> frozenset[str]:
        """The bases some node has inserted after ``anchor``, by its sequence or its keys."""
        found = self._inserted.get(anchor)
        if found is None:
            carried = self._by_node([anchor], insertions=True)
            carried += [
                [(p, key) for p, key in keys if p == anchor and key.startswith(".")]
                for keys in self._keyed
            ]
            read = (combination_of(states) for states in carried if states)
            found = frozenset(bases for c in read if c is not None for _, bases in c.insertions)
            self._inserted[anchor] = found
        return found

    def is_state(self, token: Token) -> bool:
        """Whether a node carries this state."""
        position, state = token
        if state.startswith(INSERTED):
            return state[1:] in self._inserted_at(position)
        return token in self._states

    def knows(self, token: Token) -> bool:
        """Whether the tree writes this state: a node or a hotspot has it, or the tree
        writes an insertion of those bases there without saying how many, or the position
        without a state."""
        position, state = token
        if token in self.hotspots or position in self._bare or self.is_state(token):
            return True
        if not state.startswith(INSERTED):
            return False
        return any(
            anchor == position and state[1:] == unit * (len(state[1:]) // len(unit))
            for anchor, unit in self._repeats
        )

    def motifs(self, first: int, last: int) -> frozenset[frozenset[Token]]:
        """The states each node carries in ``first..last``, one of each; the reference's,
        none, is one of them. A node whose states there cannot be one sequence adds none."""
        found = self._motifs.get((first, last))
        if found is None:
            carried = {frozenset(states) for states in self._by_node(range(first, last + 1), False)}
            read = (combination_of(states) for states in carried)
            found = frozenset([frozenset(), *(tokens_of(c) for c in read if c is not None)])
            self._motifs[(first, last)] = found
        return found


def windows(unknown: Iterable[int], length: int, reach: int = REACH) -> list[tuple[int, int]]:
    """(first, last) of the window of each run of ``unknown`` positions: ``reach`` either
    side, cut at 1 and ``length``, two that meet made one."""
    spans: list[tuple[int, int]] = []
    for position in sorted(set(unknown)):
        first, last = max(1, position - reach), min(length, position + reach)
        if spans and first <= spans[-1][1] + 1:
            first, last = spans[-1][0], max(last, spans[-1][1])
            spans = spans[:-1]
        spans.append((first, last))
    return spans


def _cost(tokens: Iterable[Token]) -> int:
    """The differences a spelling holds: a substituted or deleted position and an inserted
    base each count one."""
    return sum(len(state) - 1 if state.startswith(INSERTED) else 1 for _, state in tokens)


def _choices(tokens: Iterable[Token]) -> tuple[dict[int, set[str]], dict[int, set[str]]]:
    """``tokens`` as the alleles and the inserted bases offered at each position."""
    alleles: dict[int, set[str]] = {}
    inserted: dict[int, set[str]] = {}
    for position, state in tokens:
        if state.startswith(INSERTED):
            inserted.setdefault(position, set()).add(state[1:])
        else:
            alleles.setdefault(position, set()).add(state)
    return alleles, inserted


def _spellings(
    sequence: str,
    window: tuple[int, int],
    motif: frozenset[Token],
    optional: frozenset[Token],
    reference: str,
) -> Iterator[frozenset[Token]]:
    """Every set of tokens in ``window`` that gives exactly ``sequence`` and is all of
    ``motif`` with any of ``optional`` (none at a position or anchor ``motif`` has)."""
    first, last = window
    forced, forced_in = _choices(motif)
    offered, offered_in = _choices(optional)
    dead: set[tuple[int, int]] = set()

    def rest(position: int, at: int) -> Iterator[tuple[Token, ...]]:
        if position > last:
            if at == len(sequence):
                yield ()
            return
        if (position, at) in dead:
            return
        ref = reference[position - 1]
        alleles = forced.get(position) or {ref, *offered.get(position, ())}
        insertions = forced_in.get(position) or {"", *offered_in.get(position, ())}
        found = False
        for allele in sorted(alleles):
            for bases in sorted(insertions):
                here = ("" if allele == DELETED else allele) + bases
                if not sequence.startswith(here, at):
                    continue
                tokens = (() if allele == ref else ((position, allele),)) + (
                    ((position, INSERTED + bases),) if bases else ()
                )
                for later in rest(position + 1, at + len(here)):
                    found = True
                    yield tokens + later
        if not found:
            dead.add((position, at))

    return (frozenset(tokens) for tokens in rest(first, 0))


def _one_indel_apart(longer: str, shorter: str) -> bool:
    """Whether ``shorter`` is ``longer`` with one run of bases taken out (or the same)."""
    if len(longer) < len(shorter):
        longer, shorter = shorter, longer
    same = 0
    while same < len(shorter) and longer[same] == shorter[same]:
        same += 1
    return longer.endswith(shorter[same:])


def _is_written(
    spelling: frozenset[Token], window: tuple[int, int], tree: TreeSpellings, reference: str
) -> bool:
    """Whether a spelling is one a tree would write. Not one that holds part of a hotspot
    deletion (``523d`` without ``524d``), and not one in which a deleted position and
    inserted bases together are one shorter indel (``523d 524.1AC`` is ``522.1C``)."""
    if any(0 < len(run & spelling) < len(run) for run in tree.hotspot_runs):
        return False
    whole = _sequence(spelling, window, reference)
    deleted = [token for token in spelling if token[1] == DELETED]
    inserted = [token for token in spelling if token[1].startswith(INSERTED)]
    for deletion in deleted:
        for insertion in inserted:
            without = _sequence(spelling - {deletion, insertion}, window, reference)
            if _one_indel_apart(whole, without):
                return False
    return True


def _sequence(tokens: Iterable[Token], window: tuple[int, int], reference: str) -> str:
    """The bases ``tokens`` give over ``window``."""
    alleles, inserted = {}, {}
    for position, state in tokens:
        if state.startswith(INSERTED):
            inserted[position] = state[1:]
        else:
            alleles[position] = state
    return local_sequence(*window, alleles, inserted, reference)


def respelling(
    shown: Combination, window: tuple[int, int], tree: TreeSpellings, reference: str
) -> Respelling | None:
    """The tree's spelling of what a sample shows in ``window``, if it has exactly one
    with the fewest differences, other than the sample's own; None if it has none, or two.

    A spelling is all the states one node carries in the window, with any of the tree's
    hotspots and of the sample's own substitutions there, that gives the sample's bases
    and keeps every state of a node the sample has: nothing the sample gives the tree is
    given up.
    """
    first, last = window
    if last - first + 1 > WIDEST:
        return None
    sample = tokens_of(shown)
    sequence = _sequence(sample, window, reference)
    own = frozenset(token for token in sample if not is_indel(token))
    kept = frozenset(token for token in sample if tree.is_state(token))
    in_window = frozenset(t for t in tree.hotspots if first <= t[0] <= last)
    fewest: int | None = None
    best: set[frozenset[Token]] = set()
    seen = 0
    for motif in tree.motifs(first, last):
        if not kept <= motif | own:
            continue
        for spelling in _spellings(sequence, window, motif, in_window | own, reference):
            seen += 1
            if seen > MOST_SPELLINGS:
                return None
            cost = _cost(spelling)
            if not kept <= spelling or (fewest is not None and cost > fewest):
                continue
            if not _is_written(spelling, window, tree, reference):
                continue
            best = {spelling} if fewest is None or cost < fewest else best | {spelling}
            fewest = cost
    if len(best) != 1 or sample in best:
        return None
    (spelling,) = best
    written = tuple(sorted(spelling - sample))
    if not written:  # an insertion and a deletion that cancel: the tree writes nothing there
        return None
    return Respelling(
        read=tuple(sorted(sample - spelling)),
        tree=written,
        unmatched=tuple(token for token in written if tree.is_state(token)),
    )
