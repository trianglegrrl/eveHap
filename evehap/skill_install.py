"""``evehap install-skill``: copy the agent skill shipped in the package (``evehap/skill/``)
to where Claude Code finds personal skills, or to any directory (TASKS.md M1)."""

import shutil
import sys
import tempfile
from importlib import resources
from importlib.resources.abc import Traversable
from pathlib import Path

import click

from evehap import __version__
from evehap.debug import echo_traceback
from evehap.exit_codes import EXIT_INPUT_FAILED
from evehap.output.result import as_typed_line

#: Where Claude Code looks for a personal skill named evehap
SKILL_DEST = "~/.claude/skills/evehap"
#: The line of SKILL.md's frontmatter that marks a directory as this skill
SKILL_NAME_LINE = "\nname: evehap\n"


class InstallRefused(Exception):
    """The destination holds something install-skill must not replace."""


@click.command("install-skill")
@click.option(
    "--dest",
    default=SKILL_DEST,
    show_default=True,
    help="Directory to install the skill into (~ is expanded); the default is Claude "
    "Code's personal skills",
)
@click.option(
    "--force",
    is_flag=True,
    help="Replace an earlier copy of the eveHap skill at --dest",
)
def install_skill(dest: str, force: bool) -> None:
    """Install the eveHap agent skill (SKILL.md, one file per command, python-api.md).

    The skill ships inside the package and documents this version's commands, so
    reinstall it with --force after upgrading eveHap. A directory holding anything
    but an eveHap skill is never replaced. Exits 1 when it refuses or cannot write.
    """
    target = Path(dest).expanduser()
    try:
        _check_target(target, force)
        count = _install(resources.files("evehap") / "skill", target)
    except InstallRefused as e:
        click.echo(f"Error: {e}", err=True)
        sys.exit(EXIT_INPUT_FAILED)
    except OSError as e:
        echo_traceback(e)
        click.echo(f"Error: could not install the skill: {as_typed_line(str(e))}", err=True)
        sys.exit(EXIT_INPUT_FAILED)
    click.echo(
        f"Installed the eveHap {__version__} skill ({count} files) to {as_typed_line(str(target))}"
    )


def _check_target(target: Path, force: bool) -> None:
    """Refuse a target that is not a directory, holds something else, or holds an
    eveHap skill when ``force`` is not given."""
    shown = as_typed_line(str(target))
    if target.is_symlink():
        raise InstallRefused(f"{shown} is a symbolic link; remove it or choose another --dest")
    if not target.exists():
        return
    if not target.is_dir():
        raise InstallRefused(f"{shown} exists and is not a directory; choose another --dest")
    if not any(target.iterdir()):
        return
    if not _is_evehap_skill(target):
        raise InstallRefused(f"{shown} is not empty and not an eveHap skill; choose another --dest")
    if not force:
        raise InstallRefused(f"{shown} already holds an eveHap skill; use --force to replace it")


def _is_evehap_skill(path: Path) -> bool:
    """Whether ``path`` holds a copy of this skill (so --force may replace it)."""
    skill_md = path / "SKILL.md"
    try:
        return skill_md.is_file() and SKILL_NAME_LINE in skill_md.read_text(
            encoding="utf-8", errors="replace"
        )
    except OSError:
        return False


def _install(source: Traversable, target: Path) -> int:
    """Copy ``source`` to ``target`` through a directory beside it, so that a copy that
    fails leaves ``target`` as it was; the number of files copied."""
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=f".{target.name}-", dir=target.parent))
    try:
        count = _copy_tree(source, staging / "skill")
        if target.exists():
            shutil.rmtree(target)
        (staging / "skill").rename(target)
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    return count


def _copy_tree(source: Traversable, dest: Path) -> int:
    """Copy a package resource directory to ``dest``; the number of files copied."""
    dest.mkdir()
    count = 0
    for item in sorted(source.iterdir(), key=lambda p: p.name):
        if item.name == "__pycache__":
            continue
        if item.is_dir():
            count += _copy_tree(item, dest / item.name)
        else:
            (dest / item.name).write_bytes(item.read_bytes())
            count += 1
    return count
