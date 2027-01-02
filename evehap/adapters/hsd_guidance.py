"""The sentences the HSD reader prints where its reading of a token depends on the notation
(TASKS.md B23, step 11; ``docs/design/hsd-notation.md``, "The guidance in the output").

Each sentence ends with a link to its section of ``docs/notation.md``, which holds it word
for word. ``tests/test_notation_guidance.py`` holds each sentence to the page, and each
clause of it to a run of what it claims (``tests/notation_claims.py``).
"""

from typing import NamedTuple

#: The warning code of a line that writes two different tokens at one position
TWO_BASES = "HSD_TWO_BASES"
#: The warning code of a line with a lower-case base read by the default rule
LOWER_CASE = "HSD_LOWER_CASE"
#: The warning code of a line that writes a deletion with a capital D
CAPITAL_D = "HSD_CAPITAL_D"
#: The warning code of a line whose insertion or deletion the tree writes another way
UNALIGNED = "HSD_UNALIGNED_INDEL"
#: What follows from it, by whether a state of a node is among what the tree writes
UNMATCHED = (
    "nothing matches the tree's {states}; if the sample's haplogroup has a mutation in "
    "these bases, the call may be shallower"
)
NOT_LEFT_OUT = "the row does not leave out {tree} as a hotspot"
#: The values of ``--notation``: PhyloTree's and Haplogrep's reading of an HSD line, and
#: ISFG's and EMPOP's (TASKS.md B23, R-292)
PHYLOTREE = "phylotree"
EMPOP = "empop"
#: The key of the sentence for two tokens at 3107, which carry HSD_TWO_BASES
TWO_AT_PLACEHOLDER = "two-at-3107"
NOTATIONS = (PHYLOTREE, EMPOP)

#: The codes whose sentence is the same for every sample, and so is said once for a file
ONCE_A_FILE = (LOWER_CASE, CAPITAL_D)

#: The notation page of one version of eveHap, by the tag of that version: the link a run
#: prints shows the page as it was for the program that printed it, and resolves as soon
#: as the version's tag exists, a release candidate's too
PAGE = "https://github.com/trianglegrrl/eveHap/blob/v{version}/docs/notation.md"


class Guidance(NamedTuple):
    """A sentence, the anchor of its section of the notation page, and the words between
    the sentence and the link. An anchor a release has printed is never renamed."""

    anchor: str
    text: str
    lead: str = "See"


GUIDANCE = {
    LOWER_CASE: Guidance(
        "lower-case",
        "a lower-case base is read by eveHap's default: the rCRS base or a transition from "
        "it in lower case is unclear and not scored (EMPOP writes a mixture with a deletion "
        "so), and so is an inserted base (with and without the insertion); a lower-case "
        "transversion is read as the firm base PhyloTree writes so (as 4763a is 4763A), "
        "where EMPOP means a mixture with a deletion. --notation phylotree or --notation "
        "empop reads the whole file one way.",
    ),
    CAPITAL_D: Guidance(
        "d-and-d",
        "a capital D after a position is read as a deletion, as Haplogrep reads it; in ISFG "
        "and EMPOP notation D is A, G or T. --notation phylotree or --notation empop reads "
        "the whole file one way.",
    ),
    TWO_BASES: Guidance(
        "two-tokens",
        "two different tokens at one position ({tokens}): both are kept, as Haplogrep 3 "
        "keeps them. A state the called haplogroup expects counts for it; any other is "
        "listed as private, unless it is the rCRS base or an excluded hotspot. Write one "
        "token a position, or an IUPAC code for a mixture; --notation empop reads a base "
        "beside a deletion as a mixture.",
    ),
    # of HSD_TWO_BASES where its own sentence would be false: nothing at 3107 is read
    TWO_AT_PLACEHOLDER: Guidance(
        "two-tokens",
        "two different tokens at 3107 ({tokens}): neither is read. 3107 is the rCRS's "
        "placeholder, where no sequence has a base, so nothing written there is scored or "
        "listed.",
    ),
    UNALIGNED: Guidance(
        "unaligned-indels",
        "{read} is read where the tree writes the same bases as {tree}. eveHap does not "
        "re-align an HSD line to the tree's spelling, so {effect}.",
    ),
    # of the option, not of a token: said for every HSD file read with --notation empop
    EMPOP: Guidance(
        "empop",
        "read as ISFG and EMPOP notation: a lower-case base is a mixture with a deletion, D "
        "is A, G or T, and d is that or a deletion: each a mixed site that is not scored. An "
        "inserted base in lower case is not scored. The output is written as Haplogrep "
        "writes it and is not an EMPOP profile: its lists leave out hotspots such as 16519C, "
        "309.1C and 315.1C.",
        "How to write one:",
    ),
}


def page_link(anchor: str) -> str:
    """The link to the section ``anchor`` of this version's notation page."""
    from evehap import __version__

    return f"{PAGE.format(version=__version__)}#{anchor}"


def said(key: str, **values: str) -> str:
    """The sentence ``key`` with ``values`` filled in and its link."""
    guidance = GUIDANCE[key]
    return f"{guidance.text.format(**values)} {guidance.lead} {page_link(guidance.anchor)}"
