"""Which characters eveHap writes out rather than prints, and refuses in a tree's names.

The rule is by Unicode general category, not a list (review-cc: U+202E RIGHT-TO-LEFT
OVERRIDE, outside the control ranges once matched, reached the terminal raw and could
make a name read backwards). Letters, marks and symbols of every script print as they
are: an accent, a CJK name or a combining mark is not touched.
"""

import unicodedata

#: Categories written out: Cc, a control character (C0, DEL, C1: an ESC starts a
#: terminal sequence); Cf, a format character (bidirectional overrides, embeddings and
#: isolates, zero-width spaces and joiners, word joiner, invisible operators, BOM, soft
#: hyphen, tags); Cs, a lone surrogate (how Python holds a path's byte that is not
#: UTF-8); Zl and Zp, the line and paragraph separators
UNPRINTABLE_CATEGORIES = frozenset({"Cc", "Cf", "Cs", "Zl", "Zp"})


def is_unprintable(char: str) -> bool:
    """Whether the one character ``char`` is of an UNPRINTABLE_CATEGORIES category."""
    return unicodedata.category(char) in UNPRINTABLE_CATEGORIES


def has_unprintable(text: str) -> bool:
    """Whether ``text`` holds a character ``is_unprintable`` names."""
    if text.isascii() and text.isprintable():
        return False
    return any(map(is_unprintable, text))
