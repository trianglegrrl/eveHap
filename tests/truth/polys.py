"""Classify every poly notation that occurs in the bundled PhyloTree XML files.

Notations, with examples from the files:

- ``73G``: substitution; the letter is the state reached.
- ``152C!`` / ``182T!!``: back mutation (one or two ``!``). See ``haplotype.py`` for how the
  letter is read.
- ``249d``, ``8281-8289d``: deletion of one position or of a range.
- ``315.1C``, ``8289.1CCCCCTCTA``: insertion after a position, with its index.
- ``5899.1C!``: an insertion being undone.
- ``573.XC``: insertion of an unspecified number of bases.
- ``16172Y``: IUPAC ambiguity code (heteroplasmy); the state is not resolved.
- ``8289``: a bare position with no state; the meaning is not recoverable.

Anything else raises ``UnrecognisedPolyError``: nothing is dropped silently.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from enum import StrEnum


class PolyKind(StrEnum):
    SUBSTITUTION = "substitution"
    BACK_SUBSTITUTION = "back_substitution"
    DELETION = "deletion"
    BACK_DELETION = "back_deletion"
    INSERTION = "insertion"
    INSERTION_UNSPECIFIED_LENGTH = "insertion_unspecified_length"
    BACK_INSERTION = "back_insertion"
    IUPAC = "iupac"
    BARE_POSITION = "bare_position"


#: Kinds whose effect on the sequence is not determined by the notation.
UNRESOLVED_KINDS = frozenset(
    {PolyKind.INSERTION_UNSPECIFIED_LENGTH, PolyKind.IUPAC, PolyKind.BARE_POSITION}
)

_SUBSTITUTION = re.compile(r"(\d+)([ACGT])(!*)")
_DELETION = re.compile(r"(\d+)(?:-(\d+))?d(!*)")
_INSERTION = re.compile(r"(\d+)\.(\d+|X)([ACGT]+)(!*)")
_IUPAC = re.compile(r"(\d+)([RYSWKMBDHVN])")
_BARE = re.compile(r"(\d+)")


class UnrecognisedPolyError(ValueError):
    """A poly string matched none of the known notations."""


@dataclass(frozen=True)
class Poly:
    """One parsed poly. Positions are 1-based rCRS coordinates."""

    raw: str
    kind: PolyKind
    start: int
    end: int
    allele: str = ""
    insertion_index: int | None = None
    bangs: int = 0


def _parse_substitution(text: str) -> Poly | None:
    m = _SUBSTITUTION.fullmatch(text)
    if m is None:
        return None
    pos, bangs = int(m.group(1)), len(m.group(3))
    kind = PolyKind.BACK_SUBSTITUTION if bangs else PolyKind.SUBSTITUTION
    return Poly(text, kind, pos, pos, allele=m.group(2), bangs=bangs)


def _parse_deletion(text: str) -> Poly | None:
    m = _DELETION.fullmatch(text)
    if m is None:
        return None
    start = int(m.group(1))
    end = int(m.group(2) or start)
    bangs = len(m.group(3))
    kind = PolyKind.BACK_DELETION if bangs else PolyKind.DELETION
    return Poly(text, kind, start, end, bangs=bangs)


def _parse_insertion(text: str) -> Poly | None:
    m = _INSERTION.fullmatch(text)
    if m is None:
        return None
    pos, index, bases, bangs = int(m.group(1)), m.group(2), m.group(3), len(m.group(4))
    if bangs:
        kind = PolyKind.BACK_INSERTION
    elif index == "X":
        kind = PolyKind.INSERTION_UNSPECIFIED_LENGTH
    else:
        kind = PolyKind.INSERTION
    number = None if index == "X" else int(index)
    return Poly(text, kind, pos, pos, allele=bases, insertion_index=number, bangs=bangs)


def _parse_unresolved(text: str) -> Poly | None:
    m = _IUPAC.fullmatch(text)
    if m is not None:
        pos = int(m.group(1))
        return Poly(text, PolyKind.IUPAC, pos, pos, allele=m.group(2))
    m = _BARE.fullmatch(text)
    if m is not None:
        pos = int(m.group(1))
        return Poly(text, PolyKind.BARE_POSITION, pos, pos)
    return None


_PARSERS = (_parse_substitution, _parse_deletion, _parse_insertion, _parse_unresolved)


def parse_poly(text: str) -> Poly:
    """Parse one poly string, or raise ``UnrecognisedPolyError``."""
    stripped = text.strip()
    for parser in _PARSERS:
        poly = parser(stripped)
        if poly is not None:
            return poly
    raise UnrecognisedPolyError(f"unrecognised poly notation: {text!r}")
