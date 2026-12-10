"""The errors eveHap raises on purpose (TASKS.md B10).

A bad input raises ``InputError`` with a message for the user: every refusal of the
readers (``evehap/adapters``) does. The per-file and per-sample catches (``FILE_ERRORS``,
``INPUT_ERRORS``) take it, and not a plain ValueError, which is a bug (``int()`` of a
string a check let through) and is reported as an unexpected error (``evehap.debug``).
``InputError`` is still a ValueError, so a caller catching ValueError around a reader
keeps working. A ValueError raised inside the core (an invalid observation, an unknown
method) is a broken invariant, not a bad input.
"""

from typing import Optional


class EveHapError(Exception):
    """An error eveHap raises on purpose, its message written for the user."""


class InputError(EveHapError, ValueError):
    """An input file or sample cannot be read: the message names it and says why."""


class TreeError(InputError):
    """A tree file cannot be used: the message says what is wrong with it (TASKS.md B10)."""


class ReferenceDataError(EveHapError):
    """The tree, its weights or the reference cannot be loaded: what ``evehap classify``
    exits 3 for. ``evehap.classify`` raises it with the message the command prints
    (TASKS.md I1)."""


class OptionError(EveHapError, ValueError):
    """An option, or a pair of options, that cannot be used: a usage error (exit 2) on the
    command line, a ValueError from ``evehap.classify`` (TASKS.md I1). ``param_hint``
    names the option when the command line says "Invalid value for" it."""

    def __init__(self, message: str, param_hint: Optional[str] = None) -> None:
        super().__init__(message)
        self.param_hint = param_hint
