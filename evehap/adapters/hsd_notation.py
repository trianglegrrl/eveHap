"""An HSD line's tokens whose reading depends on the notation (TASKS.md B23;
``docs/design/hsd-notation.md``, "The readings"; ``docs/notation.md``).

PhyloTree writes a transversion in lower case (``4763a``); ISFG and EMPOP write a mixture of
a base with a deletion so (Parson et al. 2014, recommendation 8). A line does not say which
it follows, so by the owner's ruling (R-284) a lower-case base is read by a split rule: the
rCRS base, a transition from it or an inserted base is unclear and not scored; a
transversion is the firm base. The row says so (``HSD_LOWER_CASE``).

A ``D`` after a position is IUPAC's code for A, G or T in ISFG and EMPOP notation, and a
deletion to Haplogrep. It is read as a deletion (R-285), and the row says so
(``HSD_CAPITAL_D``).
"""

import re
from typing import NamedTuple

from evehap.adapters.hsd_guidance import CAPITAL_D, LOWER_CASE
from evehap.core.profile import MTDNA_LENGTH
from evehap.core.roots import rcrs_sequence

#: A line none of whose tokens this finds is read as it is written, with no second pass: a
#: lower-case letter other than the ``d``, ``e``, ``l`` of a deletion, or a capital ``D``
#: that is not ``DEL``'s
HINT = re.compile(r"[a-cf-km-z]|D(?![Ee])")
#: A deletion of a position or a range written with a capital ``D`` and no more: IUPAC's
#: code for A, G or T, which Haplogrep and eveHap read as a deletion (R-285)
D_DELETION = re.compile(r"^\d+(?:-\d+)?D$")
#: A substitution whose base is lower case, with or without a base before the position
LOWER_BASE = re.compile(r"^([ACGTacgt])?(\d+)([acgt])$")
#: A lower-case base before the position and nothing after (ISFG 3.2 writes the rCRS base
#: so: ``T152``)
LOWER_FIRST = re.compile(r"^([acgt])(\d+)$")
#: An insertion with a lower-case base among its bases
LOWER_INSERTED = re.compile(r"^(\d+\.\d+)([ACGTacgt]*[acgt][ACGTacgt]*)$")
TRANSITIONS = frozenset({"AG", "GA", "CT", "TC"})
#: What an inserted base that is not known is written as for the reader (``5752.1N``)
UNKNOWN_BASE = "N"


class Conventional(NamedTuple):
    """A line's tokens after the notation's rules."""

    #: The tokens to read as written: the line's, less those made unclear, with a firm
    #: lower-case token in upper case
    tokens: list[str]
    #: The positions a token leaves unclear whatever else the line writes there, and the
    #: bases each may be ("": not said)
    unclear: dict[int, str]
    #: The row's warning codes, each once, in the order met
    warnings: tuple[str, ...]


AS_WRITTEN = Conventional([], {}, ())


def joined(was: str | None, bases: str) -> str:
    """The bases a position may be when one token says ``was`` (None: no token yet) and
    another says ``bases``: all of them, in one order whatever the tokens' order."""
    if was is None or was == bases:
        return bases
    return "".join(sorted(set(was) | set(bases)))


def by_convention(tokens: list[str]) -> Conventional:
    """``tokens`` read by the default rule. A line without a hint of it is returned as it
    is (``AS_WRITTEN`` with its tokens), at the cost of one search."""
    if HINT.search(" ".join(tokens)) is None:
        return AS_WRITTEN._replace(tokens=tokens)
    rcrs = rcrs_sequence()
    kept: list[str] = []
    unclear: dict[int, str] = {}
    warnings: dict[str, None] = {}
    for token in tokens:
        position, reading = _lower_case(token, rcrs)
        if reading is None:
            if D_DELETION.match(token):
                warnings[CAPITAL_D] = None
            kept.append(token)
            continue
        warnings[LOWER_CASE] = None
        if position:
            unclear[position] = joined(unclear.get(position), reading)
        else:
            kept.append(reading)
    return Conventional(kept, unclear, tuple(warnings))


def _lower_case(token: str, rcrs: str) -> tuple[int, str | None]:
    """How a token with a lower-case base is read: (position, "") if it leaves the position
    unclear, (0, token to read) if it is read firm or with its lower-case inserted bases
    unknown, (0, None) if the rule says nothing of it and it is read as written.

    A token whose base before the position is not the rCRS's is read as written: the
    reader refuses it, with its reason, whatever its case."""
    match = LOWER_BASE.match(token) or LOWER_FIRST.match(token)
    if match is not None and 1 <= int(match[2]) <= MTDNA_LENGTH:
        position = int(match[2])
        ref = rcrs[position - 1]
        if match[1] and match[1].upper() != ref:
            return 0, None
        base = match[3].upper() if match.lastindex == 3 else ref
        if base != ref and ref + base not in TRANSITIONS:
            return 0, token.upper()
        return position, ""
    inserted = LOWER_INSERTED.match(token)
    if inserted is not None:
        bases = "".join(UNKNOWN_BASE if base.islower() else base for base in inserted[2])
        return 0, f"{inserted[1]}{bases}"
    return 0, None
