"""The poly notation of mitoLeaf JSON trees (TASKS.md A9).

mitoLeaf (https://github.com/forensicgenomics/mitoLeaf) writes each node's polys in the
notation of its EMPOP-derived source, read against rCRS from an rCRS root: the top node
(``mt-MRCA``) lists the RSRS's differences from rCRS, and each node below lists what
changes on its branch. Every form found in the tree (2026-08-19, 18,114 polys):

- ``73G``: substitution; the letter is the state reached (never the rCRS base).
- ``A263``: the letter first: the position returns to that base, which is always the
  rCRS base (688 polys; the PhyloTree XML trees write the same event ``263G!``).
- ``8281-``: deletion of that one position (a run is written one position at a time).
- ``573.1C``: insertion after the anchor, with the index of the first inserted base.
- ``-5899.1``: the insertion at that slot, set higher up the path, is lost.
- ``16519Y``: an IUPAC code of two or three bases (457 polys): either state, which
  replaces the state at the position (``evehap.core.either``, TASKS.md A43). ``N`` says
  nothing and is never scored.
- A lower-case base: 12 polys: an extended IUPAC uncertainty, ``c`` meaning C or a
  deletion (Huber et al. 2025, the mitoLEAF paper, PMC12153335: "we reserve lowercase
  letters solely for expressing extended IUPAC uncertainties"). The 3 at a position
  (``16193c``, ``965c``, ``16195t``) are either state too: the base or a deletion; the
  PhyloTree XML tree has a deletion at two of them (``16193d``, ``965d``). The 9
  insertions (``315.1c``, ``573.1c``, ``60.1t``) are left unscored: each is a length
  variant of a run of one base, and ``315.1C`` is a hotspot poly no sample keeps.

Sources: the paper (above) states that variants are written relative to rCRS, writes a
deletion ``16183-`` and uses the letter-first form (``C16187``) in its Table 2, but defines
neither the letter-first form nor ``-5899.1``. Their readings here rest on the data: all
688 letter-first polys name the rCRS base, H2a2a1 replays to rCRS, and 3,851 of 3,851
PhyloTree truth sequences whose states both trees share are called as themselves
(TASKS.md A9).

Any other text is read as PhyloTree notation (``evehap.core.polys``: ``522-523d``,
``152C!``, ``5899.XC``), which eveHap JSON trees may use; text neither reads raises
``UnrecognisedPolyError``.
"""

import re
from dataclasses import replace

from evehap.core.either import SYMBOLS
from evehap.core.polys import (
    DELETED,
    DELETION,
    EITHER,
    INSERTION,
    SUBSTITUTION,
    UNKNOWN_BASE,
    UNSCORED_INSERTION,
    UNSCORED_POSITION,
    Mutation,
    UnrecognisedPolyError,
    parse_poly,
)

_REVERSION = re.compile(r"(?P<base>[ACGT])(?P<pos>\d+)")
_DELETION = re.compile(r"(?P<pos>\d+)-")
_LOST_INSERTION = re.compile(r"-(?P<pos>\d+)\.(?P<index>\d+)")
_EITHER = re.compile(rf"(?P<pos>\d+)(?P<symbol>[{SYMBOLS}])")
_LOWER_CASE = re.compile(r"(?P<pos>\d+)(?:\.(?P<index>\d+))?(?P<bases>[acgt]+)")


def parse_mitoleaf_poly(text: str) -> Mutation:
    """Parse one poly of a mitoLeaf JSON tree's ``HG`` text.

    A lost insertion (``-5899.1``) is returned as a back insertion with no bases
    (``derived`` empty); the tree loader fills them in from the node's path.

    Raises:
        UnrecognisedPolyError: If the text is neither mitoLeaf nor PhyloTree notation
    """
    stripped = text.strip()
    for read in (_reversion, _deletion, _lost_insertion, _either, _lower_case):
        mutation = read(stripped)
        if mutation is not None:
            return mutation
    try:
        return parse_poly(stripped)
    except UnrecognisedPolyError:
        raise UnrecognisedPolyError(f"unrecognised mitoLeaf poly notation: {text!r}") from None


def returns_to_base(mutation: Mutation) -> bool:
    """Whether the mutation was written letter first (``A263``): a return to that base."""
    return _REVERSION.fullmatch(mutation.notation) is not None


def _reversion(stripped: str) -> Mutation | None:
    """``A263``: the position returns to the base; None for other text."""
    match = _REVERSION.fullmatch(stripped)
    if not match:
        return None
    return Mutation(
        position=int(match.group("pos")),
        ancestral=UNKNOWN_BASE,
        derived=match.group("base"),
        kind=SUBSTITUTION,
        notation=stripped,
    )


def _deletion(stripped: str) -> Mutation | None:
    """``8281-``: one position deleted; None for other text."""
    match = _DELETION.fullmatch(stripped)
    if not match:
        return None
    position = int(match.group("pos"))
    return Mutation(
        position=position,
        ancestral=UNKNOWN_BASE,
        derived=DELETED,
        kind=DELETION,
        end=position,
        notation=stripped,
    )


def _lost_insertion(stripped: str) -> Mutation | None:
    """``-5899.1``: the insertion at that slot lost, its bases not yet known; None for
    other text."""
    match = _LOST_INSERTION.fullmatch(stripped)
    if not match:
        return None
    return Mutation(
        position=int(match.group("pos")),
        ancestral=UNKNOWN_BASE,
        derived="",
        is_backmutation=True,
        kind=INSERTION,
        insertion_index=int(match.group("index")),
        notation=stripped,
    )


def _either(stripped: str) -> Mutation | None:
    """``16093Y``, ``965c``: either of the states the symbol contains
    (``evehap.core.either``); None for other text."""
    match = _EITHER.fullmatch(stripped)
    if not match:
        return None
    return Mutation(
        position=int(match.group("pos")),
        ancestral=UNKNOWN_BASE,
        derived=match.group("symbol"),
        kind=EITHER,
        notation=stripped,
    )


def _lower_case(stripped: str) -> Mutation | None:
    """A lower-case insertion, or several lower-case bases at a position: unscored; None
    for other text."""
    match = _LOWER_CASE.fullmatch(stripped)
    if not match:
        return None
    kind = UNSCORED_INSERTION if match.group("index") else UNSCORED_POSITION
    return Mutation(
        position=int(match.group("pos")),
        ancestral=UNKNOWN_BASE,
        derived=match.group("bases").upper(),
        kind=kind,
        notation=stripped,
    )


def with_lost_bases(lost: Mutation, inserted: Mutation) -> Mutation:
    """``lost`` (``-5899.1``) naming the bases of ``inserted``, the insertion it undoes."""
    return replace(lost, derived=inserted.derived, ancestral=DELETED)
