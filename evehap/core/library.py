"""Where deamination shows in a read, by library type (TASKS.md H6).

A deaminated C reads T. In a double-stranded library the 5' end of a molecule shows C>T
and the 3' end G>A (the library copies the complementary strand there). A
single-stranded library sequences the original strand, so both ends show C>T.

A BAM stores a reverse-strand read reverse-complemented. For a double-stranded library
that puts C>T at the alignment's left end and G>A at its right end on either strand. For
a single-stranded library a forward read shows C>T at both alignment ends and a reverse
read G>A at both.

``end_substitutions`` gives, for one read, the substitution to look for at the
molecule's 5' end and at its 3' end, in stored (reference) orientation, and which end of
the alignment each is.
"""

from typing import NamedTuple, Tuple

DOUBLE_STRANDED = "double-stranded"
SINGLE_STRANDED = "single-stranded"
LIBRARY_TYPES = (DOUBLE_STRANDED, SINGLE_STRANDED)


class EndSubstitution(NamedTuple):
    """A damage substitution at one end of a read, in stored orientation.

    Attributes:
        from_left: True if the end is the alignment's left end, else its right end
        ref: Reference base that deamination changes
        alt: Base the read shows instead
    """

    from_left: bool
    ref: str
    alt: str


_LEFT_C_TO_T = EndSubstitution(True, "C", "T")
_RIGHT_C_TO_T = EndSubstitution(False, "C", "T")
_LEFT_G_TO_A = EndSubstitution(True, "G", "A")
_RIGHT_G_TO_A = EndSubstitution(False, "G", "A")


def check_library(library: str) -> str:
    """``library`` if it is a known library type.

    Raises:
        ValueError: If it is not one of LIBRARY_TYPES
    """
    if library not in LIBRARY_TYPES:
        raise ValueError(f"library must be one of {', '.join(LIBRARY_TYPES)}; got {library!r}")
    return library


def end_substitutions(library: str, is_reverse: bool) -> Tuple[EndSubstitution, EndSubstitution]:
    """(5'-end, 3'-end) damage substitutions of one read, in stored orientation.

    For a double-stranded library the pair does not depend on the strand: the left end's
    C>T and the right end's G>A (a reverse read's 5' C>T and 3' G>A are stored there,
    swapped and complemented). For a single-stranded library it is C>T at both ends of a
    forward read and G>A at both ends of a reverse read, the 5' end being the right end
    of a reverse read.
    """
    if check_library(library) == DOUBLE_STRANDED:
        return _LEFT_C_TO_T, _RIGHT_G_TO_A
    if is_reverse:
        return _RIGHT_G_TO_A, _LEFT_G_TO_A
    return _LEFT_C_TO_T, _RIGHT_C_TO_T
