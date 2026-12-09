"""Haplogroup names as read from tree files.

The RSRS XML has 214 names with a trailing space (``'L3b1a+152C! '``) and some with
typographic quotes (``M4’’67``). Names are stripped and the quotes made ASCII at load,
so that output, ``--haplogroup``-style lookups and comparisons see one spelling.
"""

from evehap.errors import TreeError

# Typographic apostrophes and primes, all written ``'`` in PhyloTree's ASCII names
_QUOTES = str.maketrans({"‘": "'", "’": "'", "′": "'", "ʼ": "'"})


class DuplicateHaplogroupError(TreeError):
    """Two haplogroups in one tree have the same name after normalisation."""


def lookup_key(name: str) -> str:
    """``name`` stripped and with ASCII quotes, as names are stored; may be empty."""
    return name.translate(_QUOTES).strip()


def normalise_name(name: str) -> str:
    """Strip surrounding whitespace and replace typographic quotes with ``'``.

    Raises:
        TreeError: If nothing is left
    """
    normalised = lookup_key(name)
    if not normalised:
        raise TreeError(f"empty haplogroup name: {name!r}")
    return normalised
