"""Text read as bases in upper case, one character for each of its characters (TASKS.md
B22).

``str.upper`` makes some letters longer: the sharp s (U+00DF) becomes ``SS``, U+0149
becomes an apostrophe and an ``N``, the ligature U+FB05 ``ST``; 102 characters in all. A
FASTA record upper-cased whole was then longer than itself, and a position found in the
upper case (an anchor, a cut of the alignment, an aligned block) was used in the record a
base off for each such letter before it; inserted bases held a base more. Such a letter is
kept as it is: one character that is no base and no code, as a letter whose upper case is
one letter outside ASCII (an e acute) already was.
"""


def upper_case(sequence: str) -> str:
    """``sequence`` in upper case and of the same length: each character's upper case
    where that is one character, else the character itself."""
    upper = sequence.upper()
    if len(upper) == len(sequence):  # no letter grew, and none shrinks
        return upper
    return "".join(
        character if len(raised := character.upper()) != 1 else raised for character in sequence
    )
