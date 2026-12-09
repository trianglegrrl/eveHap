"""The errors eveHap raises on purpose (TASKS.md B10).

A bad input raises ``InputError`` with a message for the user: every refusal of the
readers (``evehap/adapters``) does. The per-file and per-sample catches (``FILE_ERRORS``,
``INPUT_ERRORS``) take it, and not a plain ValueError, which is a bug (``int()`` of a
string a check let through) and is reported as an unexpected error (``evehap.debug``).
``InputError`` is still a ValueError, so a caller catching ValueError around a reader
keeps working. A ValueError raised inside the core (an invalid observation, an unknown
method) is a broken invariant, not a bad input.
"""


class EveHapError(Exception):
    """An error eveHap raises on purpose, its message written for the user."""


class InputError(EveHapError, ValueError):
    """An input file or sample cannot be read: the message names it and says why."""


class TreeError(InputError):
    """A tree file cannot be used: the message says what is wrong with it (TASKS.md B10)."""
