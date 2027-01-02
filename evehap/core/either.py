"""A tree state that is either of several: an ambiguous symbol in a mitoLeaf motif
(TASKS.md A43, ``docs/design/motif-ambiguity.md``).

mitoLEAF writes its motifs in EMPOP's notation. A symbol that names several states
(``16093Y``: C or T; lower-case ``965c``: C or a deletion) replaces the motif's state at
the position, and a sample with any state the symbol contains costs nothing there: "for an
ambiguous symbol in the haplogroup motif the LLR is chosen as the minimal LLR of all unique
symbols contained in the motif symbol" (Dür et al. 2022, section 3.2,
doi:10.1016/j.csbj.2022.06.053; the symbols, section 2.1; lower case reserved for them,
Huber et al. 2025, doi:10.1093/nargab/lqaf079).

Here such a state is keyed by its symbol, (16093, ``Y``), and a node that expects it
scores the best of what it would score with each state the symbol contains. A sample is
read against the rCRS, so that is, state by state (``carried``):

- a state of the symbol that is not the rCRS's: carried, and the variant is the node's;
- anything else, where the symbol contains the rCRS's base: no answer, as for a state
  that was not observed (the reading in which the node expects the rCRS's base, which
  expects nothing, is the best one);
- anything else, where the symbol does not contain the rCRS's base: not carried.

``N`` contains every base and says nothing: it stays unscored (``evehap.core.polys``).
"""

from collections.abc import Iterable, Sequence

from evehap.core.polys import DELETED, state_of
from evehap.core.roots import rcrs_sequence

_IUPAC = {
    "R": "AG",
    "Y": "CT",
    "S": "CG",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
}
#: The states each symbol contains, by state key: an upper-case IUPAC code of two or three
#: bases, and a lower-case base, which is that base or a deletion
MEMBERS: dict[str, frozenset[str]] = {
    **{symbol: frozenset(bases) for symbol, bases in _IUPAC.items()},
    **{base.lower(): frozenset((base, DELETED)) for base in "ACGT"},
}
#: The symbols, as one string for a pattern's character class
SYMBOLS = "".join(sorted(MEMBERS))


def members_of(key: str) -> frozenset[str] | None:
    """The states the state key ``key`` contains if it is an either state's symbol; None
    for a firm state's key (a base, ``-``, an insertion's)."""
    return MEMBERS.get(key)


def is_either(key: str) -> bool:
    """Whether the state key is an either state's symbol."""
    return key in MEMBERS


def contains_reference(position: int, key: str) -> bool:
    """Whether the either state ``key`` at ``position`` contains the rCRS's base there."""
    return _reference_base(position) in MEMBERS[key]


def added_states(position: int, key: str) -> tuple[str, ...]:
    """The states of the either state ``key`` at ``position`` that are not the rCRS's, in
    order: the variants a sample can show that the state explains."""
    reference = _reference_base(position)
    return tuple(sorted(MEMBERS[key] - {reference}))


def carried(shown: str | None, position: int, key: str) -> bool | None:
    """Whether a sample that shows the state ``shown`` at ``position`` (None: it shows
    nothing there) carries the either state ``key``: True, False, or None for no answer
    (module docstring)."""
    members = MEMBERS[key]
    reference = _reference_base(position)
    if shown is not None and shown != reference and shown in members:
        return True
    if shown is None or reference in members:
        return None
    return False


def carried_of(shown: Sequence[str | None], position: int, key: str) -> bool | None:
    """``carried`` for a sample that shows several states at ``position``, the first its
    own and the others written beside it (an HSD line's two tokens, TASKS.md B23): carried
    if any of them is, else the answer for its own."""
    if any(carried(state, position, key) for state in shown[1:]):
        return True
    return carried(shown[0], position, key)


def is_open(position: int, key: str) -> bool:
    """Whether the state is an either state that contains the rCRS's base: one the
    reference sequence itself fits, so a node with only such states expects nothing."""
    return key in MEMBERS and contains_reference(position, key)


def never_answered(
    states: Iterable[tuple[int, str]], hotspots: frozenset[str]
) -> frozenset[tuple[int, str]]:
    """Those of ``states`` that are either states no sample answers for: each contains the
    rCRS's base, and every state it adds is one of the ``hotspots`` (polys as the tree
    writes them), which are left out of every sample before it is classified."""
    return frozenset(
        (pos, key)
        for pos, key in states
        if is_open(pos, key)
        and all(state_of(pos, state).poly in hotspots for state in added_states(pos, key))
    )


def _reference_base(position: int) -> str:
    rcrs = rcrs_sequence()
    return rcrs[position - 1].upper() if position <= len(rcrs) else ""
