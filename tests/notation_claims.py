"""What each clause of a sentence the HSD reader prints promises, as a line to run and the
value the row must show (TASKS.md B23, step 11; ``docs/design/hsd-notation.md``, "The
guidance in the output").

The values are the tree's (``motif``: a node's own motif is called that node, and H+152 is
H with 152C, H40a is H40 with 5752.1A, H2a5b1 is H2a5b with 249d, H1am is H1 with 4763A),
the rCRS's bases, Haplogrep 3's hotspot list, and the notation's own rules (ISFG 2014,
recommendation 8; TASKS.md B23's decisions). M30a is M30 with 513A, and Bandelt and Parson
2008 (p. 16, Table 1) write M30a's AC repeat `513A 523d 524d`, the same bases as `513d
514d`; ISFG 3.2 rule 2 writes `16183C 16189C` for `16183d 16189C 16193.1C`. None is taken
from a run of eveHap.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Claim:
    """One clause of the sentence ``sentence``: ``tokens`` on the motif of ``node`` (less
    ``without``), run
    with ``options``, is called ``haplogroup`` and shows what the other fields say."""

    sentence: str
    clause: str
    node: str
    tokens: str
    haplogroup: str
    options: tuple[str, ...] = ()
    #: Tokens of the node's motif left out of the line, for ``tokens`` to write again
    without: str = ""
    #: In ``extra_mutations``
    private: tuple[str, ...] = ()
    #: In none of the row's lists of mutations
    unlisted: tuple[str, ...] = ()
    #: Mixed sites reported, as (position, alleles joined in the row's order); None where
    #: the clause says nothing of them, () where it says there is none
    mixed: tuple[tuple[int, str], ...] | None = None
    #: Positions of the 16,568 not covered (3107 is never covered)
    uncovered: int = 0
    warnings: tuple[str, ...] = ()
    #: A code the row must not carry
    not_warned: str = ""

    @property
    def id(self) -> str:
        return f"{self.sentence}: {self.clause}"


TWO_BASES = "HSD_TWO_BASES"
UNALIGNED = "HSD_UNALIGNED_INDEL"
LOWER_CASE = "HSD_LOWER_CASE"
CAPITAL_D = "HSD_CAPITAL_D"
#: The sentence of ``--notation empop``, which is of the option and has no code
EMPOP = "empop"
#: The sentence for two tokens at 3107, which has the code HSD_TWO_BASES and its own words
AT_3107 = "two-at-3107"
MIXED = "AMBIGUOUS_BASE"
AS_EMPOP = ("--notation", "empop")
AS_PHYLOTREE = ("--notation", "phylotree")
HOTSPOT = "HOTSPOT_VARIANT"

CLAIMS = [
    Claim(
        LOWER_CASE,
        "the rCRS base in lower case is unclear and not scored",
        "H2a5b",
        "249a",
        "H2a5b",
        uncovered=1,
        warnings=(LOWER_CASE,),
    ),
    Claim(
        LOWER_CASE,
        "a transition from it in lower case is unclear and not scored",
        "H",
        "152c",
        "H",
        unlisted=("152C",),
        uncovered=1,
        warnings=(LOWER_CASE,),
    ),
    Claim(
        LOWER_CASE,
        "so is an inserted base (with and without the insertion)",
        "H40",
        "5752.1a",
        "H40",
        unlisted=("5752.1A",),
        warnings=(LOWER_CASE,),
    ),
    Claim(
        LOWER_CASE,
        "a lower-case transversion is read as the firm base",
        "H1",
        "4763a",
        "H1am",
        warnings=(LOWER_CASE,),
    ),
    Claim(
        CAPITAL_D,
        "a capital D after a position is read as a deletion",
        "H2a5b",
        "249D",
        "H2a5b1",
        warnings=(CAPITAL_D,),
    ),
    Claim(
        CAPITAL_D,
        "a capital D after a range is read as a deletion of the range",
        "B4",
        "8281-8289D",
        "B4",
        without=" ".join(f"{position}d" for position in range(8281, 8290)),
        warnings=(CAPITAL_D,),
    ),
    Claim(
        LOWER_CASE,
        "--notation phylotree reads the whole file one way: a transition is firm",
        "H",
        "152c",
        "H+152",
        options=AS_PHYLOTREE,
    ),
    Claim(
        LOWER_CASE,
        "--notation empop reads the whole file one way: a transversion is a mixture",
        "H1",
        "4763a",
        "H1",
        options=AS_EMPOP,
        unlisted=("4763A",),
        mixed=((4763, "A-"),),
        uncovered=1,
        warnings=(MIXED,),
    ),
    Claim(
        CAPITAL_D,
        "--notation phylotree reads the whole file one way: D is a deletion, in silence",
        "H2a5b",
        "249D",
        "H2a5b1",
        options=AS_PHYLOTREE,
    ),
    Claim(
        CAPITAL_D,
        "--notation empop reads the whole file one way: D is A, G or T",
        "H2a5b",
        "249D",
        "H2a5b",
        options=AS_EMPOP,
        mixed=((249, "AGT"),),
        uncovered=1,
        warnings=(MIXED,),
    ),
    Claim(
        TWO_BASES,
        "--notation empop reads a base beside a deletion as a mixture",
        "H",
        "152C 152d",
        "H",
        options=AS_EMPOP,
        unlisted=("152C", "152d"),
        mixed=((152, "C-"),),
        uncovered=1,
        warnings=(MIXED,),
    ),
    Claim(
        EMPOP,
        "a lower-case base is a mixture with a deletion",
        "H",
        "152c",
        "H",
        options=AS_EMPOP,
        unlisted=("152C",),
        mixed=((152, "C-"),),
        uncovered=1,
        warnings=(MIXED,),
    ),
    Claim(
        EMPOP,
        "D is A, G or T",
        "H2a5b",
        "249D",
        "H2a5b",
        options=AS_EMPOP,
        mixed=((249, "AGT"),),
        uncovered=1,
        warnings=(MIXED,),
    ),
    Claim(
        EMPOP,
        "d is that or a deletion",
        "H2a5b",
        "249d",
        "H2a5b",
        options=AS_EMPOP,
        mixed=((249, "AGT-"),),
        uncovered=1,
        warnings=(MIXED,),
    ),
    Claim(
        EMPOP,
        "An inserted base in lower case is not scored",
        "H40",
        "5752.1a",
        "H40",
        options=AS_EMPOP,
        unlisted=("5752.1A",),
        mixed=(),
    ),
    Claim(
        EMPOP,
        "its lists leave out hotspots such as 16519C, 309.1C and 315.1C",
        "H",
        "16519C 309.1C 315.1C",
        "H",
        options=AS_EMPOP,
        unlisted=("16519C", "309.1C", "315.1C"),
        # a hotspot substitution is left out by leaving its position unobserved
        # (``evehap.core.hotspots.exclude_hotspots``); an insertion's anchor stays observed
        uncovered=1,
        warnings=(HOTSPOT,),
    ),
    Claim(
        EMPOP,
        "its lists leave out hotspots: a length variant that is no hotspot is listed",
        "H",
        "573.1C",
        "H",
        options=AS_EMPOP,
        private=("573.1C",),
    ),
    Claim(
        TWO_BASES,
        "a state the called haplogroup expects counts for it",
        "H",
        "152C 152A",
        "H+152",
        private=("152A",),
        warnings=(TWO_BASES,),
    ),
    Claim(
        TWO_BASES,
        "any other is listed as private: the tree expects both",
        "H2a5b",
        "249d 249G",
        "H2a5b1",
        private=("249G",),
        warnings=(TWO_BASES,),
    ),
    Claim(
        TWO_BASES,
        "any other is listed as private: the tree expects neither",
        "H",
        "3010C 3010T",
        "H",
        private=("3010C", "3010T"),
        warnings=(TWO_BASES,),
    ),
    Claim(
        TWO_BASES,
        "unless it is the rCRS base",
        "H",
        "152C 152T",
        "H+152",
        unlisted=("152T",),
        warnings=(TWO_BASES,),
    ),
    Claim(
        TWO_BASES,
        "unless it is an excluded hotspot",
        "H",
        "16183C 16183d",
        "H",
        private=("16183d",),
        unlisted=("16183C",),
        warnings=(TWO_BASES, HOTSPOT),
    ),
    Claim(
        AT_3107,
        "neither is read: two bases",
        "H",
        "3107C 3107T",
        "H",
        unlisted=("3107C", "3107T"),
        warnings=(TWO_BASES,),
    ),
    Claim(
        AT_3107,
        "neither is read: a base and a deletion",
        "H",
        "3107A 3107d",
        "H",
        unlisted=("3107A", "3107d"),
        warnings=(TWO_BASES,),
    ),
    Claim(
        UNALIGNED,
        "READ is read",
        "M30a",
        "513d 514d",
        "M30",
        without="513A",
        private=("513d", "514d"),
        warnings=(UNALIGNED,),
    ),
    Claim(
        UNALIGNED,
        "nothing matches the tree's STATES; if the sample's haplogroup has a mutation in "
        "these bases, the call may be shallower",
        "M30a",
        "513d 514d",
        "M30",
        without="513A",
        unlisted=("513A",),
        warnings=(UNALIGNED,),
    ),
    Claim(
        UNALIGNED,
        "where the tree writes the same bases as TREE: written so, the line is M30a",
        "M30a",
        "523d 524d",
        "M30a",
        # a hotspot's positions are left out: not counted as covered
        uncovered=2,
        warnings=(HOTSPOT,),
    ),
    Claim(
        UNALIGNED,
        "eveHap does not re-align an HSD line: the tokens stay what the line writes",
        "H1+16189",
        "16183d 16193.1C",
        "H1+16189",
        private=("16183d",),
        warnings=(HOTSPOT, UNALIGNED),
    ),
    Claim(
        UNALIGNED,
        "the row does not leave out TREE as a hotspot: written so, 16183C is left out",
        "H1+16189",
        "16183C",
        "H1+16189",
        unlisted=("16183C", "16183d"),
        uncovered=1,
        warnings=(HOTSPOT,),
    ),
]
