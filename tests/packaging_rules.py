"""What the build does, for the tests that hold files to it (TASKS.md R11): which files of
the package a wheel holds, and how Cargo spells the version.

setuptools shipped the files that ``[tool.setuptools.package-data]`` named, so a data file
nobody listed was left out (0.1.1 had no ``rCRS.fasta.fai``). maturin ships every file under
``evehap/`` that git does not ignore and that no ``[tool.maturin] exclude`` pattern matches,
so a file is left out only if one of those two names it. ``.github/scripts/check_dist.py``
holds the built wheels to the tracked files, in CI and for a release.
"""

from __future__ import annotations

import fnmatch
import re
import subprocess
import tomllib
from collections.abc import Iterable
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def _pyproject() -> dict:
    table: dict = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    return table


def left_out_of_the_wheel(paths: Iterable[Path]) -> list[str]:
    """The files among ``paths`` (inside the checkout) that a wheel built here would lack."""
    pyproject = _pyproject()
    assert pyproject["build-system"]["build-backend"] == "maturin", "this is maturin's rule"
    excluded = pyproject["tool"]["maturin"].get("exclude", [])
    names = [path.resolve().relative_to(ROOT).as_posix() for path in paths]
    left_out = {n for n in names if any(fnmatch.fnmatchcase(n, pattern) for pattern in excluded)}
    if names and (ROOT / ".git").exists():
        ignored = subprocess.run(
            ["git", "check-ignore", "--no-index", "--stdin"],
            cwd=ROOT,
            input="\n".join(names),
            capture_output=True,
            text=True,
            check=False,
        )
        left_out.update(filter(None, ignored.stdout.splitlines()))
    return sorted(left_out)


def cargo_spelling(version: str) -> str:
    """A PEP 440 version as Cargo writes it: ``2.0.0rc1`` is ``2.0.0-rc.1``, ``1.2.3`` is
    itself. maturin turns it back when it writes the wheel's metadata."""
    match = re.fullmatch(r"(\d+\.\d+\.\d+)(?:(a|b|rc)(\d+))?", version)
    assert match is not None, f"{version} is neither a final release nor an a, b or rc"
    release, kind, number = match.groups()
    if kind is None:
        return release
    name = {"a": "alpha", "b": "beta", "rc": "rc"}[kind]
    return f"{release}-{name}.{number}"
