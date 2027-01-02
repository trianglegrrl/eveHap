"""The 36 numbered nomenclature examples of the SWGDAM interpretation guidelines for
mitochondrial DNA analysis (2024-09-09, Supplemental Information): for each, the sample's
sequence over the range the example shows and its phylogenetic alignment against the rCRS,
both as printed. They are the
acceptance list for reading a sequence as the published alignment (TASKS.md B23, gap 6).

The examples are constructed by SWGDAM to show a rule; none is a person's profile."""

from __future__ import annotations

import re

from tests.empop_notation_forms import motif

#: example number: (the first position shown, the sample's bases from there as printed,
#: without the gaps of the layout, and the phylogenetic alignment)
EXAMPLES: dict[int, tuple[int, str, str]] = {
    1: (16180, "AAAACCCCCCCCCTCATG", "16189C 16191.1C 16192T"),
    2: (16180, "AAAACCCCTCCCCTCATG", "16188T 16189C 16191.1C 16192T"),
    3: (16180, "AACCCCCCTCCCCCATG", "16182C 16183C 16188T 16189C"),
    4: (16180, "AAAACTCCCCCCCATG", "16185T 16189C 16193DEL"),
    5: (16180, "AAAACCTCCCCCCATG", "16186T 16189C 16193DEL"),
    6: (16180, "AAACACCCCCCCCCCATG", "16183C 16184A 16189C 16193.1C"),
    7: (16180, "AAACACCCCCCCCCATG", "16183C 16184A 16189C"),
    8: (16180, "AAAACCCCCCTCCCCCATG", "16189C 16190T 16193.1C 16193.2C"),
    9: (16180, "AAACCCCCTCCCCCCATG", "16183C 16188T 16189C 16193.1C"),
    10: (16180, "AAAACCCCCCCTCCCATG", "16189C 16191DEL 16192T 16193.1C 16193.2C"),
    11: (16180, "AAAACCCCCCCCCATG", "16189C 16193DEL"),
    12: (16180, "AAACCCCCCCCCCCCAG", "16183C 16189C 16193.1C 16195DEL"),
    13: (16180, "AAGACCCCCCCCCTCATG", "16182G 16189C 16191.1C 16192T"),
    14: (16180, "AAAACCCCCCTCCCCATG", "16189C 16190T 16193.1C"),
    15: (16180, "AAACCCCCCCCCCCCG", "16183C 16189C 16193- 16194C 16195C"),
    16: (55, "CACTTTTCGTCTGGG", "55C 57C 60.1T"),
    17: (55, "TATCTTTCGTTTGGG", "58C 60.1T 64T"),
    18: (55, "TTATTCGTCTTTGGGGGT", "55.1T 59DEL 60DEL 65.1T 66T"),
    19: (55, "TTACTCTCGTCTGGGGGGT", "55.1T 57C 59C"),
    20: (55, "TATCTTTTCGTAGGGGGT", "58C 60.1T 60.2T 64- 65- 66A"),
    21: (55, "CGTTTTCGTCTGGGGGT", "55C 56G 71DEL"),
    22: (55, "TTATTCGTCTGGGGGGGT", "55.1T 59- 60- 71.1G"),
    23: (55, "TTATTCGTCTTTG", "55.1T 59- 60- 65.1T 66T"),
    24: (57, "TTTTCGCTCGGGGG", "63C 64T 65C"),
    25: (240, "AACAATTAATGTCTG", "247A 249DEL"),
    26: (
        291,
        "AACATCATAACAAAAAATTTT",
        "291.1A 291.2C 291.3A 291.4T 291.5C 291.6A 291.7T 291.8A "
        "291.9A 291.10C 291.11A 291.12A 291.13A 291.14A 291.15A 291.16A 295T",
    ),
    27: (302, "ACCCCCCCCCCCCGC", "310C 315DEL"),
    28: (302, "ACCCCCCTCCTCCCCCCG", "309T 309.1C 309.2C 315.1C"),
    29: (303, "CCCCCCCCCCC", "310C 314- 315-"),
    30: (303, "CCCCCCCCTCTCCCCG", "309.1C 312T 315.1C"),
    31: (309, "CCCCCTCCTCCCCCCG", "309.1C 309.2C 309.3C 309.4C 313T 315.1C 315.2C 315.3C 315.4C"),
    32: (303, "CCCCCCCTTCCCCCCG", "311T 315.1C 315.2C"),
    33: (309, "CTCTCCCCCCG", "312T 315.1C 315.2C 315.3C"),
    34: (570, "CCCCCCCAGTTT", "573.1C 574C"),
    35: (570, "CCCCCAGTTT", "573DEL 574C"),
    36: (
        8270,
        "TACCCCCTCTAGAG",
        "8270T 8281DEL 8282DEL 8283DEL 8284DEL 8285DEL 8286DEL 8287DEL 8288DEL 8289DEL",
    ),
}

#: The sequence each example is built into: the rCRS itself, and the motifs of two nodes of
#: the bundled rCRS tree that have no variant inside any example's range. H has no 73G and U
#: has it, two bases past the end of the 55-72 examples (17 and 18 turn on it). The bare
#: rCRS has no marker of its own, so one misread variant there moves the call more than it
#: does on a real sample
BACKGROUNDS = {"rCRS": "", "H": motif("H"), "U": motif("U")}

_TOKEN = re.compile(r"(\d+)(?:\.(\d+))?(DEL|-|[ACGT])")


def plain(tokens: str) -> list[str]:
    """``tokens`` in the spelling of ``tests.empop_notation_forms.spelled``: ``DEL`` and
    ``-`` as ``d``."""
    found = [_TOKEN.fullmatch(token) for token in tokens.split()]
    assert all(found), tokens
    return [
        f"{m[1]}{'.' + m[2] if m[2] else ''}{'d' if m[3] in ('DEL', '-') else m[3]}"
        for m in found
        if m is not None
    ]


def published(background: str, example: int) -> list[str]:
    """The variants of ``example`` on ``background``, in plain spelling."""
    return BACKGROUNDS[background].split() + plain(EXAMPLES[example][2])


#: What fails today, by "background:example": "fasta" (the sequence's row lists other
#: variants), "hsd" (the line's row does), "call" (the sequence and the line get two calls)
TODAY: dict[str, str] = {
    "rCRS:1": "fasta",
    "rCRS:2": "fasta",
    "rCRS:6": "fasta",
    "rCRS:8": "fasta",
    "rCRS:9": "fasta",
    "rCRS:10": "fasta",
    "rCRS:12": "fasta",
    "rCRS:13": "fasta",
    "rCRS:14": "fasta call",
    "rCRS:15": "fasta",
    "rCRS:16": "fasta call",
    "rCRS:18": "fasta call",
    "rCRS:20": "fasta",
    "rCRS:22": "fasta call",
    "rCRS:23": "fasta call",
    "rCRS:27": "fasta call",
    "rCRS:28": "fasta call",
    "rCRS:29": "fasta call",
    "rCRS:30": "fasta",
    "rCRS:31": "fasta call",
    "rCRS:32": "fasta call",
    "rCRS:33": "fasta",
    "rCRS:35": "fasta call",
    "H:1": "fasta",
    "H:2": "fasta",
    "H:6": "fasta",
    "H:8": "fasta",
    "H:9": "fasta",
    "H:10": "fasta",
    "H:12": "fasta",
    "H:13": "fasta",
    "H:14": "fasta",
    "H:15": "fasta",
    # the line is H15 by the depth rule (two of its three sites, TASKS.md A42); the
    # sequence, not read as the published alignment, is H
    "H:16": "fasta call",
    "H:18": "fasta",
    "H:20": "fasta",
    "H:22": "fasta",
    "H:23": "fasta",
    "H:27": "fasta",
    "H:28": "fasta",
    "H:29": "fasta",
    "H:30": "fasta",
    "H:31": "fasta",
    "H:32": "fasta",
    "H:33": "fasta",
    "H:35": "fasta",
    "U:1": "fasta",
    "U:2": "fasta",
    "U:6": "fasta",
    "U:8": "fasta",
    "U:9": "fasta",
    "U:10": "fasta",
    "U:12": "fasta",
    "U:13": "fasta",
    "U:14": "fasta",
    "U:15": "fasta",
    "U:16": "fasta",
    "U:17": "fasta",
    "U:20": "fasta",
    "U:22": "fasta",
    "U:27": "fasta",
    "U:28": "fasta",
    "U:29": "fasta",
    "U:30": "fasta",
    "U:31": "fasta",
    "U:32": "fasta",
    "U:33": "fasta",
    "U:35": "fasta",
}
