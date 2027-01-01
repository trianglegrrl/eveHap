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

#: The codes whose sentence is the same for every sample, and so is said once for a file
ONCE_A_FILE = (LOWER_CASE, CAPITAL_D)

#: The notation page of one version of eveHap, by the tag of that version: the link a run
#: prints shows the page as it was for the program that printed it, and resolves as soon
#: as the version's tag exists, a release candidate's too
PAGE = "https://github.com/trianglegrrl/eveHap/blob/v{version}/docs/notation.md"


class Guidance(NamedTuple):
    """A sentence, and the anchor of its section of the notation page. An anchor a release
    has printed is never renamed."""

    anchor: str
    text: str


GUIDANCE = {
    LOWER_CASE: Guidance(
        "lower-case",
        "a lower-case base is read by eveHap's default: the rCRS base or a transition from "
        "it in lower case is unclear and not scored (EMPOP writes a mixture with a deletion "
        "so), and so is an inserted base (with and without the insertion); a lower-case "
        "transversion is read as the firm base PhyloTree writes so (as 4763a is 4763A), "
        "where EMPOP means a mixture with a deletion.",
    ),
    CAPITAL_D: Guidance(
        "d-and-d",
        "a capital D after a position is read as a deletion, as Haplogrep reads it; in ISFG "
        "and EMPOP notation D is A, G or T.",
    ),
    TWO_BASES: Guidance(
        "two-tokens",
        "two different tokens at one position ({tokens}): both are kept, as Haplogrep 3 "
        "keeps them. A state the called haplogroup expects counts for it; any other is "
        "listed as private, unless it is the rCRS base or an excluded hotspot. Write one "
        "token a position, or an IUPAC code for a mixture.",
    ),
}


def page_link(anchor: str) -> str:
    """The link to the section ``anchor`` of this version's notation page."""
    from evehap import __version__

    return f"{PAGE.format(version=__version__)}#{anchor}"


def said(key: str, **values: str) -> str:
    """The sentence ``key`` with ``values`` filled in and its link."""
    guidance = GUIDANCE[key]
    return f"{guidance.text.format(**values)} See {page_link(guidance.anchor)}"
