"""What each clause of a sentence the HSD reader prints promises, as a line to run and the
value the row must show (TASKS.md B23, step 11; ``docs/design/hsd-notation.md``, "The
guidance in the output").

The values are the tree's (``motif``: a node's own motif is called that node, and H+152 is
H with 152C, H40a is H40 with 5752.1A, H2a5b1 is H2a5b with 249d, H1am is H1 with 4763A),
the rCRS's bases, Haplogrep 3's hotspot list, and the notation's own rules (ISFG 2014,
recommendation 8; TASKS.md B23's decisions). None is taken from a run of eveHap.
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Claim:
    """One clause of the sentence ``sentence``: ``tokens`` on the motif of ``node``, run
    with ``options``, is called ``haplogroup`` and shows what the other fields say."""

    sentence: str
    clause: str
    node: str
    tokens: str
    haplogroup: str
    options: tuple[str, ...] = ()
    #: In ``extra_mutations``
    private: tuple[str, ...] = ()
    #: In none of the row's lists of mutations
    unlisted: tuple[str, ...] = ()
    #: Mixed sites reported, as (position, alleles joined in the row's order)
    mixed: tuple[tuple[int, str], ...] = ()
    #: Positions of the 16,568 not covered (3107 is never covered)
    uncovered: int = 0
    warnings: tuple[str, ...] = ()
    #: A code the row must not carry
    not_warned: str = ""

    @property
    def id(self) -> str:
        return f"{self.sentence}: {self.clause}"


TWO_BASES = "HSD_TWO_BASES"
LOWER_CASE = "HSD_LOWER_CASE"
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
]
