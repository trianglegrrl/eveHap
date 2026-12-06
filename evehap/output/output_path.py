"""The file a command writes its results to (``classify -o``).

The results were written with a bare ``open`` after every sample was classified, so an
output path in a directory that does not exist ended in a FileNotFoundError traceback,
after all the work. The path is checked when the option is parsed (its directory exists
and is writable, and an existing file is writable), and a write that fails anyway is a
click error naming the path. A missing directory is never created.
"""

import os
from pathlib import Path
from typing import Optional

import click

from evehap.output.result import as_typed_line


def check_output_path(
    ctx: click.Context, param: click.Parameter, value: Optional[str]
) -> Optional[str]:
    """Refuse an output path in a directory that does not exist or is not writable, or
    an existing file that is not writable (``click.Path(dir_okay=False)`` refuses one that
    is a directory), all checked where the path leads after symlinks. Runs before the
    command does any work."""
    if value is None:
        return None
    path = _write_target(value)
    parent = path.parent
    if not parent.is_dir():
        raise click.BadParameter(
            f"cannot write {as_typed_line(value)}: {as_typed_line(str(parent))} is not an "
            "existing directory (it is not created)"
        )
    if path.exists():
        if not os.access(path, os.W_OK):
            raise click.BadParameter(
                f"cannot write {as_typed_line(value)}: the file is not writable"
            )
    elif not os.access(parent, os.W_OK | os.X_OK):
        raise click.BadParameter(
            f"cannot write {as_typed_line(value)}: {as_typed_line(str(parent))} is not writable"
        )
    return value


def _write_target(value: str) -> Path:
    """What a write to ``value`` would touch: a symlink's target, even one not yet
    created (review-o).

    Raises:
        click.BadParameter: If ``value`` is a symlink loop. Python before 3.13 raises
            RuntimeError resolving one; 3.13 and later return a path that is still a
            symlink (a resolved path never is otherwise)
    """
    loop = f"cannot write {as_typed_line(value)}: it leads to a loop of symbolic links"
    try:
        path = Path(value).resolve()
    except (RuntimeError, OSError) as e:
        raise click.BadParameter(loop) from e
    if path.is_symlink():
        raise click.BadParameter(loop)
    return path


def write_output(path: str, text: str) -> None:
    """Write ``text`` to ``path``, ending with exactly one newline, as stdout does
    (review-w: a TSV or JSON file had none, so ``wc -l`` undercounted it).

    Raises:
        click.ClickException: If the file cannot be written (the message names it)
    """
    try:
        with open(path, "w") as handle:
            handle.write(text.rstrip("\n") + "\n")
    except OSError as e:
        reason = e.strerror or str(e) or type(e).__name__
        raise click.ClickException(f"Could not write {as_typed_line(path)}: {reason}") from e
