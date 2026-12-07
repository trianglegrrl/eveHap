"""The errors eveHap raises on purpose (TASKS.md B10).

A bad input raises ``InputError`` with a message for the user. It is a ValueError, as
every adapter's refusal has been, so the per-file and per-sample catches
(``FILE_ERRORS``, ``INPUT_ERRORS``) that report a ValueError as a bad input still do;
new refusals raise ``InputError``. Anything else a command meets is a bug, reported as
an unexpected error (``evehap.debug``).
"""


class EveHapError(Exception):
    """An error eveHap raises on purpose, its message written for the user."""


class InputError(EveHapError, ValueError):
    """An input file or sample cannot be read: the message names it and says why."""
