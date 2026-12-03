"""The file a command writes its results to (``classify -o``).

The results were written with a bare ``open`` after every sample was classified, so an
output path in a directory that does not exist ended in a FileNotFoundError traceback,
after all the work. The path is checked when the option is parsed, and a write that
fails anyway is a click error naming the path. A missing directory is never created.
"""

from pathlib import Path
from typing import Optional

import click


def check_output_path(
    ctx: click.Context, param: click.Parameter, value: Optional[str]
) -> Optional[str]:
    """Refuse an output path in a directory that does not exist (``click.Path(dir_okay=
    False)`` refuses one that is a directory). Runs before the command does any work."""
    if value is None:
        return None
    parent = Path(value).parent
    if not parent.is_dir():
        raise click.BadParameter(
            f"cannot write {value}: {parent} is not an existing directory (it is not created)"
        )
    return value


def write_output(path: str, text: str) -> None:
    """Write ``text`` to ``path``.

    Raises:
        click.FileError: If the file cannot be written (the message names it)
    """
    try:
        with open(path, "w") as handle:
            handle.write(text)
    except OSError as e:
        raise click.FileError(path, hint=e.strerror or str(e)) from e
