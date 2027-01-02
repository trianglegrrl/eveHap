"""An HSD line's tokens whose reading depends on the notation (TASKS.md B23;
``docs/design/hsd-notation.md``, "The readings"; ``docs/notation.md``).

PhyloTree writes a transversion in lower case (``4763a``); ISFG and EMPOP write a mixture of
a base with a deletion so (Parson et al. 2014, recommendation 8). A ``D`` after a position
is IUPAC's code for A, G or T to them, and a deletion to Haplogrep; ``d`` is that code with
a deletion, or PhyloTree's deletion. A line does not say which it follows.

With no notation said, the owner's rulings apply (R-284, R-285): the rCRS base, a
transition from it or an inserted base in lower case is unclear and not scored, a
lower-case transversion is the firm base (``HSD_LOWER_CASE``), and ``d`` and ``D`` are a
deletion (``D`` with ``HSD_CAPITAL_D``). ``--notation`` reads the whole file one way, with
no warning of a convention (R-292): ``phylotree`` reads every base firm whatever its case;
``empop`` reads each of these as the mixture ISFG means, a mixed site that is not scored.
"""

import re
from collections.abc import Mapping
from types import MappingProxyType
from typing import NamedTuple

from evehap.adapters.fasta import IUPAC_CODES
from evehap.adapters.hsd_guidance import CAPITAL_D, EMPOP, LOWER_CASE, NOTATIONS, PHYLOTREE
from evehap.core.polys import DELETED
from evehap.core.profile import MTDNA_LENGTH
from evehap.core.roots import rcrs_sequence

_LOWER = r"[a-cf-km-z]"
#: A line none of whose tokens this finds is read as it is written, with no second pass: a
#: lower-case letter other than the ``d``, ``e``, ``l`` of a deletion; with no notation
#: said, a capital ``D`` that is not ``DEL``'s too; as EMPOP's, a ``d`` that is not ``del``'s
HINTS = {
    None: re.compile(_LOWER + r"|D(?![Ee])"),
    PHYLOTREE: re.compile(_LOWER),
    EMPOP: re.compile(_LOWER + r"|[Dd](?![Ee])"),
}
#: A substitution whose base is lower case, with or without a base before the position
LOWER_BASE = re.compile(r"^([ACGTacgt])?(\d+)([acgt])$")
#: A lower-case base before the position and nothing after (ISFG 3.2 writes the rCRS base
#: so: ``T152``)
LOWER_FIRST = re.compile(r"^([acgt])(\d+)$")
#: An ambiguity code in lower case: the code with a deletion (Dür et al. 2022, 2.1)
LOWER_CODE = re.compile(r"^([ACGTacgt])?(\d+)([ryswkmbhvn])$")
#: An insertion of bases in either case, in any of its spellings (``5752.1a``,
#: ``-5752.1a``, ``5752+a``, ``5752insa`` with ``ins`` in any case, as the reader takes it).
#: One run of bases, so a long token that is no insertion is passed over once; whether a
#: base is lower case is asked of the match (``_unknown_inserted``)
LOWER_INSERTED = re.compile(r"^(-?\d+\.\d+|\d+(?:\+|(?i:ins)))([ACGTacgt]+)$")
#: A deletion of a position or a range written with a capital ``D`` and no more
D_DELETION = re.compile(r"^\d+(?:-\d+)?D$")
#: ``d`` or ``D`` after one position, and after a range
D_AT = re.compile(r"^(\d+)([Dd])$")
D_RANGE = re.compile(r"^\d+-\d+[Dd]$")
#: A firm base at a position, and any base or code there in either case
FIRM_BASE = re.compile(r"^[ACGT]?(\d+)([ACGT])$")
ANY_BASE = re.compile(r"^[ACGT]?(\d+)[ACGTRYSWKMBHVN]$", re.IGNORECASE)
TRANSITIONS = frozenset({"AG", "GA", "CT", "TC"})
#: What an inserted base that is not known is written as for the reader (``5752.1N``)
UNKNOWN_BASE = "N"
#: IUPAC's D: not C
D_BASES = "AGT"
#: Why a range with ``d`` is refused as EMPOP's notation (the note of HSD_SKIPPED_POLYS)
NOT_EMPOP_RANGE = "a range with d is not EMPOP notation"


class Conventional(NamedTuple):
    """A line's tokens after the notation's rules."""

    #: The tokens to read as written: the line's, less those made unclear, with a firm
    #: lower-case token in upper case
    tokens: list[str]
    #: The positions a token leaves unclear whatever else the line writes there, and the
    #: states each may be ("": not said; ``-`` among them: a deletion)
    unclear: dict[int, str]
    #: The row's warning codes, each once, in the order met
    warnings: tuple[str, ...]
    #: The tokens among ``tokens`` that are refused, each with the reason
    refused: dict[str, str]
    #: The tokens among ``tokens`` that the line writes another way, each with what the
    #: line writes, in its order (``5752.1N``: ``5752.1a``): a note quotes those
    written: Mapping[str, tuple[str, ...]] = MappingProxyType({})


AS_WRITTEN = Conventional([], {}, (), {})


def checked(notation: str | None) -> str | None:
    """``notation``, if it is one.

    Raises:
        ValueError: If it is neither notation nor None
    """
    if notation is not None and notation not in NOTATIONS:
        raise ValueError(f"notation={notation!r}: notation takes {', '.join(NOTATIONS)}")
    return notation


def joined(was: str | None, states: str) -> str:
    """The states a position may be when one token says ``was`` (None: no token yet) and
    another says ``states``: all of them, in one order whatever the tokens' order."""
    if was is None or was == states:
        return states
    return "".join(sorted(set(was) | set(states)))


def by_convention(tokens: list[str], notation: str | None = None) -> Conventional:
    """``tokens`` read as ``notation`` says, or by the default rule. A line without a hint
    of a token the rules touch is returned as it is, at the cost of one search."""
    if HINTS[notation].search(" ".join(tokens)) is None:
        return AS_WRITTEN._replace(tokens=tokens)
    if notation == EMPOP:
        return _as_empop(tokens)
    return _as_phylotree(tokens) if notation == PHYLOTREE else _by_default(tokens)


def _lower_base(token: str, rcrs: str) -> tuple[int, str] | None:
    """(position, base) of a token that writes one base in lower case within 1-16569, the
    base after the position or, with none there, the rCRS base before it (``c299``); None
    for any other token, and for one whose base before the position is not the rCRS's: the
    reader refuses that with its reason, whatever its case."""
    match = LOWER_BASE.match(token) or LOWER_FIRST.match(token)
    if match is None or not 1 <= int(match[2]) <= MTDNA_LENGTH:
        return None
    position = int(match[2])
    ref = rcrs[position - 1]
    if match[1] and match[1].upper() != ref:
        return None
    return position, match[3].upper() if match.lastindex == 3 else ref


def _as_given(written: dict[str, tuple[str, ...]], token: str, given: str) -> str:
    """``given``, the token the reader gets for the line's ``token``, noted in ``written``
    if it is not the token itself."""
    if given != token:
        written[given] = (*written.get(given, ()), token)
    return given


def _unknown_inserted(token: str) -> str | None:
    """An insertion token with a lower-case base, those bases unknown; None for another."""
    inserted = LOWER_INSERTED.match(token)
    if inserted is None or inserted[2].isupper():
        return None
    return inserted[1] + "".join(UNKNOWN_BASE if b.islower() else b for b in inserted[2])


def _by_default(tokens: list[str]) -> Conventional:
    """No notation said: the split rule for lower case, and ``D`` a deletion, each with its
    warning."""
    rcrs = rcrs_sequence()
    kept: list[str] = []
    unclear: dict[int, str] = {}
    warnings: dict[str, None] = {}
    written: dict[str, tuple[str, ...]] = {}
    for token in tokens:
        lower = _lower_base(token, rcrs)
        inserted = _unknown_inserted(token) if lower is None else None
        if lower is None and inserted is None:
            if D_DELETION.match(token):
                warnings[CAPITAL_D] = None
            kept.append(token)
            continue
        warnings[LOWER_CASE] = None
        if inserted is not None:
            kept.append(_as_given(written, token, inserted))
        elif lower is not None and _is_transversion(rcrs[lower[0] - 1], lower[1]):
            kept.append(_as_given(written, token, token.upper()))
        elif lower is not None:
            unclear[lower[0]] = joined(unclear.get(lower[0]), "")
    return Conventional(kept, unclear, tuple(warnings), {}, written)


def _is_transversion(ref: str, base: str) -> bool:
    return base != ref and ref + base not in TRANSITIONS


def _as_phylotree(tokens: list[str]) -> Conventional:
    """PhyloTree's and Haplogrep's reading: a base is firm whatever its case. The rCRS base
    written in lower case before the position (``c299``) says nothing."""
    rcrs = rcrs_sequence()
    kept: list[str] = []
    written: dict[str, tuple[str, ...]] = {}
    for token in tokens:
        lower = _lower_base(token, rcrs)
        if lower is not None and LOWER_FIRST.match(token):
            continue
        is_lower = lower is not None or _unknown_inserted(token) is not None
        kept.append(_as_given(written, token, token.upper() if is_lower else token))
    return Conventional(kept, {}, (), {}, written)


def _as_empop(tokens: list[str]) -> Conventional:
    """ISFG's and EMPOP's reading: a lower-case base or code is that with a deletion, ``D``
    is A, G or T, and ``d`` is that with a deletion, or the deletion part of the mixture
    the other tokens at its position spell (``16183g 16183t 16183d``; ``152C 152d``,
    R-293). Each is a mixed site. An inserted base in lower case is unknown. A range with
    ``d`` is refused: nothing is guessed (R-292)."""
    rcrs = rcrs_sequence()
    bases_at = {int(m[1]) for m in map(ANY_BASE.match, tokens) if m is not None}
    kept: list[str] = []
    unclear: dict[int, str] = {}
    refused: dict[str, str] = {}
    written: dict[str, tuple[str, ...]] = {}
    for token in tokens:
        position, states = _empop_states(token, rcrs, bases_at)
        if position:
            unclear[position] = joined(unclear.get(position), states)
            continue
        if D_RANGE.match(token):
            refused[token] = NOT_EMPOP_RANGE
        kept.append(_as_given(written, token, _unknown_inserted(token) or token))
    for token in kept:
        firm = FIRM_BASE.match(token)
        if firm is not None and int(firm[1]) in unclear:
            # the base a firm token writes beside a mixture's token is one of its states
            unclear[int(firm[1])] = joined(unclear[int(firm[1])], firm[2])
    return Conventional(kept, unclear, (), refused, written)


def _empop_states(token: str, rcrs: str, bases_at: set[int]) -> tuple[int, str]:
    """(position, states) of a token EMPOP's notation reads as a mixture; (0, "") for any
    other. A lower-case ``n`` is no call: every base, or none."""
    lower = _lower_base(token, rcrs)
    if lower is not None:
        return lower[0], lower[1] + DELETED
    code = LOWER_CODE.match(token)
    if code is not None and 1 <= int(code[2]) <= MTDNA_LENGTH:
        bases = IUPAC_CODES[code[3].upper()]
        return int(code[2]), bases + DELETED if bases else ""
    d = D_AT.match(token)
    if d is not None and 1 <= int(d[1]) <= MTDNA_LENGTH:
        position = int(d[1])
        if d[2] == "D":
            return position, D_BASES
        return position, DELETED if position in bases_at else D_BASES + DELETED
    return 0, ""
