"""Typed tree mutations and the grammar of PhyloTree poly notation.

Every notation found in the bundled Haplogrep XML trees parses to a ``Mutation``:

- ``73G``: substitution; the letter is the state reached.
- ``249d``, ``8281-8289d``: deletion of a position or of a range.
- ``2232.1A``, ``8289.1CCCCCTCTA``: insertion of bases after an anchor position,
  with the index of the first inserted base.
- A trailing ``!`` or ``!!`` (``152C!``, ``182T!!``, ``5899.1C!``) marks a back mutation.
  ``evehap.core.expected`` decides what state it leaves on a node's path.
- ``16172Y`` (IUPAC code), ``8289`` (bare position) and ``573.XC`` (insertion of an
  unspecified length) say no definite state; they are parsed into named unscored kinds,
  counted, and never scored.

Any other text raises ``UnrecognisedPolyError``.
"""

import re
from dataclasses import dataclass, replace
from functools import cached_property
from re import Match
from typing import TYPE_CHECKING

from evehap.errors import TreeError

if TYPE_CHECKING:
    from evehap.core.profile import AlleleProfile

SUBSTITUTION = "substitution"
DELETION = "deletion"
INSERTION = "insertion"
#: A state that is either of several: a mitoLeaf motif's ambiguous symbol (``16093Y``,
#: ``965c``), scored by ``evehap.core.either`` (TASKS.md A43). Its ``derived`` is the symbol
EITHER = "either"
UNSCORED_IUPAC = "unscored_iupac"
UNSCORED_POSITION = "unscored_position"
UNSCORED_INSERTION = "unscored_insertion"

UNSCORED_KINDS = frozenset({UNSCORED_IUPAC, UNSCORED_POSITION, UNSCORED_INSERTION})

# Allele written for a deleted position, as the adapters write it
DELETED = "-"
# Ancestral allele when the parser does not know it
UNKNOWN_BASE = "N"
# Index written in place of a number for an insertion of unspecified length
UNSPECIFIED_INDEX = "X"

_POLY = re.compile(
    r"""
    (?P<pos>\d+)
    (?:
        -(?P<end>\d+)(?P<range_del>d)
      | (?P<del>d)
      | \.(?P<index>\d+|X)(?P<inserted>[ACGT]+)
      | (?P<base>[ACGT])
      | (?P<iupac>[RYSWKMBDHVN])
    )?
    (?P<back>!{0,2})
    """,
    re.VERBOSE,
)


_INSERTION_KEY = re.compile(r"\.(\d+)([ACGT]+)")


class UnrecognisedPolyError(TreeError):
    """A poly string is not one of the notations the grammar knows."""


@dataclass(frozen=True, slots=True)
class Substitution:
    """The base a position carries.

    Attributes:
        position: 1-based rCRS position
        base: The base there
    """

    position: int
    base: str

    @property
    def key(self) -> str:
        """The state key (``G``): what the sample must show at the position."""
        return self.base

    @property
    def poly(self) -> str:
        """PhyloTree spelling: ``73G``."""
        return f"{self.position}{self.base}"


@dataclass(frozen=True, slots=True)
class Deletion:
    """Positions ``position`` to ``end`` deleted (``end == position`` for one).

    Not checked on construction: ``hsd.parse_polymorphism`` returns a range as written,
    so ``end`` may be before ``position`` (``8289-8281d``); ``hsd.deleted_positions``
    refuses it.

    Attributes:
        position: First deleted 1-based rCRS position
        end: Last deleted position
    """

    position: int
    end: int

    @property
    def key(self) -> str:
        """The state key of each deleted position: ``-``."""
        return DELETED

    @property
    def poly(self) -> str:
        """PhyloTree spelling: ``8281d``, or ``8281-8289d`` for a range."""
        if self.end > self.position:
            return f"{self.position}-{self.end}d"
        return f"{self.position}d"


@dataclass(frozen=True, slots=True)
class Insertion:
    """Bases inserted after an anchor position.

    ``bases`` may be empty: a mitoLeaf lost insertion (``-5899.1``) is parsed as a back
    insertion with no bases, a placeholder the tree loader fills from the path
    (``phylotree._lost_insertion``) or makes unscored.

    Attributes:
        position: 1-based rCRS anchor the bases follow
        index: Index of the first inserted base (``.1`` is the first after the anchor)
        bases: The inserted bases
    """

    position: int
    index: int
    bases: str

    @property
    def key(self) -> str:
        """The state key (``.1A``); it never equals a base, so it never matches the
        anchor's allele."""
        return f".{self.index}{self.bases}"

    @property
    def poly(self) -> str:
        """PhyloTree spelling: ``2232.1A``."""
        return f"{self.position}{self.key}"


#: A resulting state: what a node expects, or a sample shows, at a position or slot
State = Substitution | Deletion | Insertion


@dataclass(frozen=True)
class Mutation:
    """One mutation on a tree branch, or one variant reported for a sample.

    Attributes:
        position: 1-based rCRS position (the anchor for an insertion, the first
            deleted position for a deletion)
        ancestral: Ancestral allele, ``N`` when unknown
        derived: State reached: a base, ``-`` for a deletion, the inserted bases
            for an insertion
        is_backmutation: True if written with a trailing ``!``
        kind: One of SUBSTITUTION, DELETION, INSERTION or an unscored kind
        insertion_index: Index of the first inserted base (insertions only)
        end: Last deleted position (deletions only)
        notation: The text as written in the tree, empty when built in code
    """

    position: int
    ancestral: str
    derived: str
    is_backmutation: bool = False
    kind: str = SUBSTITUTION
    insertion_index: int | None = None
    end: int | None = None
    notation: str = ""

    @property
    def is_scored(self) -> bool:
        """False for notations that state no definite sequence change."""
        return self.kind not in UNSCORED_KINDS

    @property
    def label(self) -> str:
        """Kind, prefixed with ``back_`` for a back mutation (used for counts)."""
        return f"back_{self.kind}" if self.is_backmutation else self.kind

    @cached_property
    def state(self) -> State | None:
        """The state the mutation writes, typed; None for an unscored notation. An either
        state (``EITHER``) is keyed as a substitution by its symbol: ``16093Y``, key ``Y``.

        For a back mutation this is its letter as written: what state it leaves on a
        node's path is decided by replaying the path (``evehap.core.expected``), whose
        results carry the state reached.
        """
        if not self.is_scored:
            return None
        if self.kind == INSERTION:
            index = self.insertion_index if self.insertion_index is not None else 1
            return Insertion(self.position, index, self.derived)
        if self.kind == DELETION or self.derived == DELETED:
            return Deletion(self.position, self.end if self.end is not None else self.position)
        return Substitution(self.position, self.derived)

    @property
    def state_key(self) -> str:
        """What the sample must carry, keyed with the position: ``G``, ``-`` or ``.1A``
        (``State.key``; the written letter for an unscored notation).

        ``f"{position}{state_key}"`` is also the mutation's key in the weights file.
        """
        state = self.state
        return self.derived if state is None else state.key

    def matches(self, profile: "AlleleProfile") -> bool | None:
        """Check if profile has this mutation.

        Args:
            profile: AlleleProfile to check

        Returns:
            True if present, False if absent, None if the profile cannot tell
        """
        if not self.is_scored:
            return None
        if self.kind == EITHER:
            from evehap.core import either  # it imports this module

            return either.carried(profile.get_allele(self.position), self.position, self.derived)
        if self.kind == INSERTION:
            index = self.insertion_index if self.insertion_index is not None else 1
            return profile.has_insertion(self.position, index, self.derived)
        if self.kind == DELETION and self.end is not None and self.end > self.position:
            # Every position of the range is deleted; one that is not decides False
            found = [profile.is_derived(p, DELETED) for p in range(self.position, self.end + 1)]
            if False in found:
                return False
            return None if None in found else True
        return profile.is_derived(self.position, self.derived)

    @property
    def canonical(self) -> str:
        """The state in one notation for output: ``73G``, ``8281d``, ``8281-8289d``,
        ``2232.1A``. No back-mutation mark: what a sample carries, not how the tree
        reached it. Unscored notations are written as in the tree."""
        state = self.state
        if state is not None:
            return state.poly
        return self.notation.rstrip("!") or f"{self.position}{self.derived}"

    def __repr__(self) -> str:
        """Return the notation, or a string like '73G' for a mutation built in code."""
        return self.notation or f"{self.position}{self.derived}"


def _build(match: Match, text: str) -> Mutation:
    pos = int(match.group("pos"))
    back = bool(match.group("back"))
    # A bare position; every other notation replaces the fields that differ
    bare = Mutation(
        position=pos,
        ancestral=UNKNOWN_BASE,
        derived="",
        is_backmutation=back,
        kind=UNSCORED_POSITION,
        notation=text,
    )
    if match.group("range_del") or match.group("del"):
        end = int(match.group("end") or pos)
        if end < pos:
            raise UnrecognisedPolyError(f"deletion range ends before it starts: {text!r}")
        return replace(bare, derived=DELETED, kind=DELETION, end=end)
    if match.group("inserted"):
        index = match.group("index")
        inserted = replace(bare, ancestral=DELETED, derived=match.group("inserted"))
        if index == UNSPECIFIED_INDEX:
            return replace(inserted, kind=UNSCORED_INSERTION)
        return replace(inserted, kind=INSERTION, insertion_index=int(index))
    if match.group("base"):
        return replace(bare, derived=match.group("base"), kind=SUBSTITUTION)
    if match.group("iupac"):
        return replace(bare, derived=match.group("iupac"), kind=UNSCORED_IUPAC)
    if back:
        raise UnrecognisedPolyError(f"back mutation without a state: {text!r}")
    return bare


def parse_poly(text: str) -> Mutation:
    """Parse one poly string from a PhyloTree XML file.

    Args:
        text: Poly text, surrounding whitespace allowed

    Returns:
        The typed mutation

    Raises:
        UnrecognisedPolyError: If the text is not a known notation
    """
    stripped = text.strip()
    match = _POLY.fullmatch(stripped)
    if match is None:
        raise UnrecognisedPolyError(f"unrecognised poly notation: {text!r}")
    return _build(match, stripped)


def state_of(position: int, key: str) -> State:
    """The typed state of a state key at a position: the one reader of the keys
    ``State.key`` writes (``G``, ``-``, ``.1A``). A key that is neither ``-`` nor an
    insertion's is a substitution's."""
    if key == DELETED:
        return Deletion(position, position)
    if key[:1] == ".":
        match = _INSERTION_KEY.fullmatch(key)
        if match is not None:
            return Insertion(position, int(match.group(1)), match.group(2))
    return Substitution(position, key)
