"""Generated FASTA records for comparing the two FASTA readers (TASKS.md R13).

No sequence here is a person's: each is the sequence of a tree node (its substitutions,
deletions and insertions put into the rCRS, ``tests.truth.haplotype``) or the rCRS, changed
by a seeded generator in a way a real file may be written: turned, rotated, cut, masked,
written with ambiguity codes, gap characters, lower case, ``U`` or a letter outside ASCII.
``records`` gives the same records for the same arguments.

A kind says how a record was made, not which code reads it: the comparison counts the lines
of the reader each record reaches (``evehap.adapters.fasta_engines``).
"""

from __future__ import annotations

import random
from collections.abc import Callable, Iterator
from typing import NamedTuple

from evehap.adapters.fasta_placement import reverse_complement
from tests.truth.haplotype import haplotype, rcrs_sequence
from tests.truth.tree import load_tree

#: The trees whose nodes are drawn
TREES = ("rcrs", "rsrs")
CODES = "RYSWKMBDHV"
#: 1-based positions where length variants are common (the C tracts at 303-315 and
#: 16184-16193, the CA repeat at 514-523, the 9-bp repeat at 8272-8289) or where a
#: deletion's placement was once wrong (248, 8501)
INDEL_SITES = (248, 303, 310, 315, 514, 523, 8272, 8281, 8289, 8501, 16183, 16188, 16193)
SHARP_S = "\u00df"  # its upper case is two letters, SS
E_ACUTE = "\u00e9"  # its upper case is one letter outside ASCII
LONG_S = "\u017f"  # its upper case is S, an ambiguity code

Maker = Callable[[random.Random, str], str]


class Record(NamedTuple):
    """A generated record."""

    #: How it was made
    kind: str
    #: Its id in a FASTA file: unique among the records of one call
    name: str
    sequence: str
    #: Whether it is read with ``force_alignment``
    force: bool


class Aligned(NamedTuple):
    """An alignment written by hand, for what no record makes the aligner give."""

    kind: str
    name: str
    aligned_ref: str
    aligned_sample: str
    rotation: int
    fragment: bool
    unknown: frozenset[int]


def _swapped(rng: random.Random, sequence: str, count: int, letters: str = "ACGT") -> str:
    bases = list(sequence)
    for _ in range(count):
        bases[rng.randrange(len(bases))] = rng.choice(letters)
    return "".join(bases)


def _put(sequence: str, index: int, text: str, replacing: int = 0) -> str:
    return sequence[:index] + text + sequence[index + replacing :]


def _rotated(rng: random.Random, sequence: str) -> str:
    start = rng.randrange(100, len(sequence) - 100)
    return sequence[start:] + sequence[:start]


def _junk(rng: random.Random, length: int) -> str:
    return "".join(rng.choice("ACGT") for _ in range(length))


def _masked_runs(rng: random.Random, sequence: str, share: float) -> str:
    bases = list(sequence)
    left = int(len(bases) * share)
    while left > 0:
        length = rng.randint(30, 400)
        start = rng.randrange(len(bases))
        bases[start : start + length] = "N" * len(bases[start : start + length])
        left -= length
    return "".join(bases)


def _masked_bases(rng: random.Random, sequence: str, share: float) -> str:
    return "".join("N" if rng.random() < share else base for base in sequence)


def _site(rng: random.Random) -> int:
    return rng.choice((rng.randrange(200, 16300), *INDEL_SITES))


def _code_beside_deletion(rng: random.Random, sequence: str) -> str:
    """Deletions in and beside the repeats, each with an ambiguity code near it."""
    bases = list(sequence)
    for _ in range(6):
        start, length = _site(rng), rng.choice((1, 1, 2, 3, 9))
        bases[start - 1 : start - 1 + length] = [""] * length
        near = start + rng.randint(-12, 12)
        if bases[near]:
            bases[near] = rng.choice(CODES)
    return "".join(bases)


def _gaps_in_place(rng: random.Random, gap: str) -> str:
    """The rCRS with substitutions and runs of ``gap`` written over its bases."""
    bases = list(_swapped(rng, rcrs_sequence(), 20))
    for _ in range(4):
        start = _site(rng)
        for index in range(start, start + rng.choice((1, 2, 9))):
            bases[index] = gap
    return "".join(bases)


def _insertion_and_deletion(rng: random.Random, _: str) -> str:
    """The rCRS's length kept by three bases inserted and three deleted elsewhere."""
    reference = rcrs_sequence()
    first, second = sorted(rng.sample(range(300, 16200), 2))
    return reference[:first] + "ACG" + reference[first:second] + reference[second + 3 :]


def _duplicated(rng: random.Random, sequence: str) -> str:
    start, length = rng.randrange(200, 16000), rng.randint(20, 1500)
    return sequence[:start] + sequence[start : start + length] + sequence[start:]


def _fragment_at_indel(rng: random.Random, sequence: str) -> str:
    """A fragment that starts or ends within 60 bases of a common length variant."""
    site, length = rng.choice(INDEL_SITES), rng.randint(300, 900)
    if rng.random() < 0.5:
        start = max(site - rng.randint(0, 60), 0)
        return sequence[start : start + length]
    end = site + rng.randint(0, 60)
    return sequence[max(end - length, 0) : end]


def _inserted_code(rng: random.Random, sequence: str) -> str:
    """Bases inserted that hold an N or an ambiguity code, at a few places."""
    for _ in range(3):
        text = rng.choice(("N", rng.choice(CODES), "A" + rng.choice(CODES), "NN"))
        sequence = _put(sequence, _site(rng), text)
    return sequence


def _c_tract(_: random.Random, __: str) -> str:
    """A39: the rCRS with a C inserted after 309 and one after 315, which the aligner
    gives as ``309.1CT 310C``."""
    reference = rcrs_sequence()
    return reference[:309] + "C" + reference[309:315] + "C" + reference[315:]


def _index(rng: random.Random, sequence: str) -> int:
    return rng.randrange(50, len(sequence) - 50)


#: How each kind of record is made from a tree node's sequence: (kind, maker, forced, slow).
#: A slow kind takes seconds a record on either reader (it has no anchors, so it is aligned
#: whole)
KINDS: tuple[tuple[str, Maker, bool, bool], ...] = (
    ("tree node", lambda rng, s: s, False, False),
    ("tree node, 5 substitutions", lambda rng, s: _swapped(rng, s, 5), False, False),
    ("reverse complement", lambda rng, s: reverse_complement(s), False, False),
    ("rotated", _rotated, False, False),
    (
        "rotated, reverse complement",
        lambda rng, s: reverse_complement(_rotated(rng, s)),
        False,
        False,
    ),
    (
        "rotated, junk where its ends meet",
        lambda rng, s: _rotated(rng, _junk(rng, 13) + s + _junk(rng, rng.randint(0, 9))),
        False,
        False,
    ),
    ("start trimmed", lambda rng, s: s[rng.randint(1, 40) :], False, False),
    ("end trimmed", lambda rng, s: s[: -rng.randint(1, 40)], False, False),
    ("bases before the start", lambda rng, s: _junk(rng, rng.randint(1, 30)) + s, False, False),
    ("written twice", lambda rng, s: s * 2, False, False),
    ("cut short by 200", lambda rng, s: s[100:-100], False, False),
    ("5 kb fragment", lambda rng, s: s[(i := rng.randrange(11000)) : i + 5000], False, False),
    ("control region", lambda rng, s: s[16023:] + s[:576], False, False),
    ("HVS-I", lambda rng, s: s[16000:16400], False, False),
    ("fragment at a common indel", _fragment_at_indel, False, False),
    (
        "fragment, reverse complement",
        lambda rng, s: reverse_complement(_fragment_at_indel(rng, s)),
        False,
        False,
    ),
    ("fragment, codes", lambda rng, s: _swapped(rng, s[16000:16500], 8, CODES), False, False),
    (
        "fragment, code beside a deletion",
        lambda rng, s: _code_beside_deletion(rng, s)[8000:8600],
        False,
        False,
    ),
    ("N in runs", lambda rng, s: _masked_runs(rng, s, 0.7), False, False),
    ("N base by base", lambda rng, s: _masked_bases(rng, s, 0.3), False, True),
    ("ambiguity codes", lambda rng, s: _swapped(rng, s, 40, CODES), False, False),
    ("code beside a deletion", _code_beside_deletion, False, False),
    ("inserted N or code", _inserted_code, False, False),
    ("lower case", lambda rng, s: _swapped(rng, s, 5).lower(), False, False),
    ("mixed case", lambda rng, s: s[:5000].lower() + s[5000:], False, False),
    ("'-' in place, rCRS length", lambda rng, s: _gaps_in_place(rng, "-"), False, False),
    ("'.' in place, rCRS length", lambda rng, s: _gaps_in_place(rng, "."), False, False),
    (
        "'-' added, another length",
        lambda rng, s: _put(s, _index(rng, s), "-" * rng.randint(1, 4)),
        False,
        False,
    ),
    (
        "'.' added, another length",
        lambda rng, s: _put(s, _index(rng, s), "." * rng.randint(1, 4)),
        False,
        False,
    ),
    ("U for T", lambda rng, s: s.replace("T", "U"), False, True),
    ("u for T", lambda rng, s: s.replace("T", "u"), False, True),
    ("rCRS length by an insertion and a deletion", _insertion_and_deletion, False, False),
    ("tandem duplication", _duplicated, False, False),
    (
        "base at 3107, rCRS length",
        lambda rng, s: _put(_swapped(rng, rcrs_sequence(), 10), 3106, "C", 1),
        False,
        False,
    ),
    ("base at 3107, tree node", lambda rng, s: s.replace("N", "A"), False, False),
    (
        "code at 3107, rCRS length",
        lambda rng, s: _put(_swapped(rng, rcrs_sequence(), 10), 3106, rng.choice(CODES), 1),
        False,
        False,
    ),
    ("'-' at 3107, tree node", lambda rng, s: s.replace("N", "-"), False, False),
    ("base at 3107, rotated", lambda rng, s: _rotated(rng, s.replace("N", "G")), False, False),
    ("C tract with 309.1C 315.1C", _c_tract, False, False),
    ("rCRS", lambda rng, s: rcrs_sequence(), False, False),
    (
        "sharp s in place, rCRS length",
        lambda rng, s: _put(rcrs_sequence(), _index(rng, s), SHARP_S, 1),
        False,
        False,
    ),
    ("sharp s last, rCRS length", lambda rng, s: rcrs_sequence()[:-1] + SHARP_S, False, False),
    ("sharp s added", lambda rng, s: _put(s, _index(rng, s), SHARP_S), False, False),
    (
        "sharp s in place, tree node",
        lambda rng, s: _put(s, _index(rng, s), SHARP_S, 1),
        False,
        False,
    ),
    ("sharp s in a fragment", lambda rng, s: _put(s[2000:3000], 500, SHARP_S, 1), False, False),
    (
        "sharp s in a rotated record",
        lambda rng, s: _put(_rotated(rng, s), 9000, SHARP_S, 1),
        False,
        False,
    ),
    (
        "e acute in place, rCRS length",
        lambda rng, s: _put(rcrs_sequence(), _index(rng, s), E_ACUTE, 1),
        False,
        False,
    ),
    ("e acute added", lambda rng, s: _put(s, _index(rng, s), E_ACUTE), False, False),
    (
        "long s in place, rCRS length",
        lambda rng, s: _put(rcrs_sequence(), _index(rng, s), LONG_S, 1),
        False,
        False,
    ),
    ("long s in place, tree node", lambda rng, s: _put(s, _index(rng, s), LONG_S, 1), False, False),
    ("all N", lambda rng, s: "N" * len(s), False, False),
    ("ten bases", lambda rng, s: s[(i := _index(rng, s)) : i + 10], False, False),
    ("not mtDNA", lambda rng, s: _junk(rng, 600), False, False),
    ("forced: rCRS length", lambda rng, s: _swapped(rng, rcrs_sequence(), 10), True, False),
    ("forced: tree node", lambda rng, s: s, True, False),
    ("forced: '-' in place", lambda rng, s: _gaps_in_place(rng, "-"), True, False),
    ("forced: '.' in place", lambda rng, s: _gaps_in_place(rng, "."), True, False),
    (
        "forced: sharp s in place",
        lambda rng, s: _put(rcrs_sequence(), _index(rng, s), SHARP_S, 1),
        True,
        False,
    ),
    (
        "forced: e acute in place",
        lambda rng, s: _put(rcrs_sequence(), _index(rng, s), E_ACUTE, 1),
        True,
        False,
    ),
)


def _nodes(rng: random.Random) -> Iterator[str]:
    """The sequence of one resolved node after another, drawn from ``TREES`` in turn."""
    names = {tree: sorted(load_tree(tree).nodes) for tree in TREES}
    while True:
        for tree in TREES:
            drawn = haplotype(tree, rng.choice(names[tree]))
            if drawn.is_resolved:
                yield drawn.sequence()


def records(per_kind: int, seed: int = 13, slow: bool = False) -> list[Record]:
    """``per_kind`` records of each kind (each from its own node), the same for the same
    arguments; without ``slow``, none of the kinds that take seconds a record."""
    rng = random.Random(seed)
    nodes = _nodes(rng)
    found = []
    for kind, make, force, is_slow in KINDS:
        if is_slow and not slow:
            continue
        for number in range(per_kind):
            name = f"{kind.replace(' ', '_')}#{number}"
            found.append(Record(kind, name, make(rng, next(nodes)), force))
    return found


def _with_insertions(insertions: dict[int, str]) -> tuple[str, str]:
    """The rCRS aligned to itself with ``insertions`` (bases after each 1-based position)."""
    aligned_ref, aligned_sample = [], []
    for position, base in enumerate(rcrs_sequence(), start=1):
        bases = insertions.get(position, "")
        aligned_ref.append(base + "-" * len(bases))
        aligned_sample.append(base + bases)
    return "".join(aligned_ref), "".join(aligned_sample)


def _rotated_reference(rotation: int) -> str:
    reference = rcrs_sequence()
    return reference[rotation:] + reference[:rotation]


def _only(sequence: str, first: int, last: int) -> str:
    """``sequence`` with gaps but for its columns ``first`` to ``last``."""
    return "-" * first + sequence[first : last + 1] + "-" * (len(sequence) - last - 1)


def aligned_by_hand() -> list[Aligned]:
    """Alignments no generated record makes the aligner give: insertions apart in one
    repeat (two pieces can each hold one), which are joined; an insertion at an anchor
    said to be unknown; insertions in and beside a fragment's end margins; a fragment
    with no base aligned to one of the reference's; a fragment of a rotated reference
    that starts after the origin; and a reference that is not the bundled one, or is
    started at an index it does not have."""
    none: frozenset[int] = frozenset()
    reference = rcrs_sequence()
    apart = _with_insertions({304: "C", 307: "C"})
    tracts = _with_insertions({303: "C", 305: "C", 308: "C", 16184: "C", 16187: "C"})
    one = _with_insertions({315: "C", 8289: "CCCCCTCTA"})
    ends = _with_insertions(
        {10: "A", 39: "G", 40: "T", 41: "C", 16528: "A", 16529: "G", 16540: "T"}
    )
    turned = _rotated_reference(16000)
    other = reference[:99] + ("A" if reference[99] != "A" else "C") + reference[100:]
    return [
        Aligned("by hand: two insertions joined", "joined", *apart, 0, False, none),
        Aligned("by hand: insertions joined in two tracts", "tracts", *tracts, 0, False, none),
        Aligned(
            "by hand: an insertion at an unknown anchor",
            "unknown",
            *one,
            0,
            False,
            frozenset({315}),
        ),
        Aligned("by hand: insertions at a fragment's ends", "ends", *ends, 0, True, none),
        Aligned(
            "by hand: a fragment beside the reference",
            "beside",
            reference + "----",
            "-" * len(reference) + "ACGT",
            0,
            True,
            none,
        ),
        Aligned(
            "by hand: a rotated fragment after the origin",
            "after",
            turned,
            _only(turned, 700, 1200),
            16000,
            True,
            none,
        ),
        Aligned(
            "by hand: a rotated fragment across the origin",
            "across",
            turned,
            _only(turned, 100, 1200),
            16000,
            True,
            none,
        ),
        Aligned(
            "by hand: a rotated fragment before the origin",
            "before",
            turned,
            _only(turned, 100, 400),
            16000,
            True,
            none,
        ),
        Aligned("by hand: another reference", "other", other, reference, 0, False, none),
        Aligned(
            "by hand: a start the reference does not have",
            "start",
            reference,
            reference,
            len(reference) + 5,
            False,
            none,
        ),
    ]
