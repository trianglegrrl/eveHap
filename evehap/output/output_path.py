"""The file a command writes its results to (``classify -o``).

The results were written with a bare ``open`` after every sample was classified, so an
output path in a directory that does not exist ended in a FileNotFoundError traceback,
after all the work. The path is checked when the option is parsed (its directory exists
and is writable, and an existing file is writable), and a write that fails anyway is a
click error naming the path. A missing directory is never created.
"""

import os
import tempfile
from pathlib import Path
from typing import Optional

import click

from evehap.output.result import as_typed_line

#: Permission bits of a file kept when it is replaced
PERMISSION_BITS = 0o7777
#: What a new file gets before the umask, as ``open(path, "w")`` gives it
NEW_FILE_MODE = 0o666
#: What many tools read as standard output; here it would be a file named "-"
STDOUT_DASH = "-"
#: How to reach standard output instead, by option given "-"
DASH_HINTS = {
    "--output": "to write the rows to standard output, leave -o out",
    "--json-output": "for JSON on standard output, use --output-format json without -o",
}
#: Ends the name of the temporary file written beside the target
TEMPORARY_SUFFIX = ".tmp"


def check_output_path(
    ctx: click.Context, param: click.Parameter, value: Optional[str]
) -> Optional[str]:
    """Refuse an output path in a directory that does not exist or is not writable, or
    an existing file that is not writable (``click.Path(dir_okay=False)`` refuses one that
    is a directory), all checked where the path leads after symlinks, and ``-``, which
    would be a file of that name, not stdout. Runs before the command does any work.
    Whether the file can be read is not asked (``click.Path(readable=False)``), so
    ``/dev/stdout`` and a write-only file are written."""
    if value is None:
        return None
    if value == STDOUT_DASH:
        option = f"--{param.name.replace('_', '-')}" if param.name else "the option"
        hint = DASH_HINTS.get(option, DASH_HINTS["--output"])
        raise click.BadParameter(f"{option} - would be a file named -; {hint}")
    path = _write_target(value)
    parent = path.parent
    if not parent.is_dir():
        raise click.BadParameter(
            f"cannot write {as_typed_line(value)}: {as_typed_line(str(parent))} is not an "
            "existing directory (it is not created); create it first, as with mkdir -p"
        )
    if path.exists() and not os.access(path, os.W_OK):
        raise click.BadParameter(
            f"cannot write {as_typed_line(value)}: the file is not writable; make it "
            "writable (chmod u+w) or give another file"
        )
    # A regular file is written beside its target and moved into place (write_output)
    replaced_in_place = path.exists() and not path.is_file()
    if not replaced_in_place and not os.access(parent, os.W_OK | os.X_OK):
        raise click.BadParameter(
            f"cannot write {as_typed_line(value)}: {as_typed_line(str(parent))} is not "
            "writable; give a file in a directory you can write"
        )
    return value


def _write_target(value: str) -> Path:
    """What a write to ``value`` would touch: a symlink's target, even one not yet
    created.

    Raises:
        click.BadParameter: If ``value`` is a symlink loop. Python before 3.13 raises
            RuntimeError resolving one; 3.13 and later return a path that is still a
            symlink (a resolved path never is otherwise)
    """
    loop = (
        f"cannot write {as_typed_line(value)}: it leads to a loop of symbolic links; give "
        "another --output, or remove the link"
    )
    try:
        path = Path(value).resolve()
    except (RuntimeError, OSError) as e:
        raise click.BadParameter(loop) from e
    if path.is_symlink():
        raise click.BadParameter(loop)
    return path


def same_file(first: str, second: str) -> bool:
    """Whether writing ``first`` would write ``second``: one file reached by a symlink, a
    hard link, or another spelling the file system reads as the same name (another case
    where case folds, another Unicode normal form on APFS). Files that exist are compared
    by device and inode. Two names not yet created in one directory are asked of the file
    system itself: the first is created, the second looked for, and the first removed.
    Both directories exist, as ``check_output_path`` saw to."""
    if os.path.exists(first) and os.path.exists(second):
        try:
            return os.path.samefile(first, second)
        except OSError:  # removed or replaced since it was seen: compared by name below
            pass
    one, other = _write_target(first), _write_target(second)
    if one == other:
        return True
    if not _same_directory(one.parent, other.parent):
        return False
    if one.exists() or other.exists():  # one exists and the other's name does not reach it
        return False
    return _aliased(one, other)


def _same_directory(one: Path, other: Path) -> bool:
    try:
        return one.is_dir() and other.is_dir() and os.path.samefile(one, other)
    except OSError:  # removed since it was seen
        return False


def _aliased(one: Path, other: Path) -> bool:
    """Whether the file system reads the new name ``other`` as the new name ``one``: ``one``
    is created, ``other`` looked for, and ``one`` removed.

    Raises:
        click.BadParameter: If ``one`` cannot be created (the message names the directory)
    """
    try:
        descriptor = os.open(one, os.O_CREAT | os.O_EXCL | os.O_WRONLY, NEW_FILE_MODE)
    except OSError as e:
        reason = e.strerror or str(e) or type(e).__name__
        raise click.BadParameter(
            f"cannot tell whether {as_typed_line(one.name)} and {as_typed_line(other.name)} "
            f"are one file in {as_typed_line(str(one.parent))}: {reason}"
        ) from e
    try:
        return other.exists() and os.path.samefile(one, other)
    except OSError:  # other removed since it was seen
        return False
    finally:
        os.close(descriptor)
        one.unlink(missing_ok=True)


def write_output(path: str, text: str) -> bool:
    """Write ``text`` to ``path``, ending with exactly one newline, as stdout does
    (a TSV or JSON file had none, so ``wc -l`` undercounted it).

    The text goes to a temporary file in the target's directory, which is then moved over
    the target (TASKS.md B7): a write that fails, or Ctrl-C, leaves the old file whole and
    no temporary behind. A symlink stays and its target is replaced; a file replaced keeps
    its permissions. A path that is not a regular file (``/dev/null``, a pipe) is written
    in place: it cannot be replaced.

    Returns:
        Whether an existing regular file was replaced

    Raises:
        click.ClickException: If the file cannot be written (the message names it)
    """
    target = Path(path).resolve()
    content = text.rstrip("\n") + "\n"
    try:
        if target.exists() and not target.is_file():
            with open(target, "w") as handle:
                handle.write(content)
            return False
        replaced = target.exists()
        _replace_atomically(target, content)
    except OSError as e:
        reason = e.strerror or str(e) or type(e).__name__
        raise click.ClickException(f"Could not write {as_typed_line(path)}: {reason}") from e
    return replaced


def _replace_atomically(target: Path, content: str) -> None:
    """Write ``content`` to a temporary file beside ``target`` with ``target``'s
    permissions (or a new file's), sync it to disk, then move it over ``target``; the temporary file is
    removed if anything fails, Ctrl-C included."""
    mode = target.stat().st_mode & PERMISSION_BITS if target.exists() else _new_file_mode()
    descriptor, temporary = tempfile.mkstemp(
        dir=target.parent, prefix=f".{target.name}.", suffix=TEMPORARY_SUFFIX
    )
    try:
        with os.fdopen(descriptor, "w") as handle:
            handle.write(content)
            handle.flush()
            os.fsync(handle.fileno())  # on disk before the rename makes it the target
        os.chmod(temporary, mode)
        os.replace(temporary, target)
    except BaseException:
        Path(temporary).unlink(missing_ok=True)
        raise


def _new_file_mode() -> int:
    """The permissions ``open(path, "w")`` gives a new file: 0o666 less the umask (read by
    setting it, the only way to read it, and setting it back at once)."""
    umask = os.umask(0)
    os.umask(umask)
    return NEW_FILE_MODE & ~umask
