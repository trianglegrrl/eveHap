"""Printing a warning, an error or a progress line on stderr without click (TASKS.md I1).

``say`` writes what ``click.echo(line, err=True)`` wrote, so the shared steps
(``evehap.run``, ``evehap.inputs``) print the same bytes from the command and from
``evehap.classify``. Like click, it writes UTF-8 to a stderr whose encoding is ASCII
(``PYTHONIOENCODING=ascii``), where printing would escape the arrow of a call line.
"""

import codecs
import sys


def _is_ascii(encoding: str) -> bool:
    try:
        return codecs.lookup(encoding).name == "ascii"
    except LookupError:
        return False


def say(line: str) -> None:
    """Print ``line`` on stderr, as it happens."""
    stream = sys.stderr
    buffer = getattr(stream, "buffer", None)
    if buffer is not None and _is_ascii(getattr(stream, "encoding", None) or "ascii"):
        stream.flush()
        buffer.write(f"{line}\n".encode("utf-8", "replace"))
        buffer.flush()
        return
    print(line, file=stream, flush=True)
