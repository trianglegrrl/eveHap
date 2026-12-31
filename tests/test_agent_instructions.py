"""The project instructions for agents (TASKS.md M9) name commands and paths that exist.

AGENTS.md is the instructions; CLAUDE.md imports it. Every repository path AGENTS.md names
in backticks or in a command exists, every ``python -m`` module there can be imported, every
pytest marker expression uses declared markers, and the files it lists as carrying the
version are exactly the tracked files that do.
"""

from __future__ import annotations

import configparser
import importlib.util
import re
import shlex
import shutil
import subprocess
import sys
from collections.abc import Iterator
from pathlib import Path

import pytest

from evehap import __version__
from tests.packaging_rules import cargo_spelling

ROOT = Path(__file__).resolve().parent.parent
AGENTS = ROOT / "AGENTS.md"
CLAUDE = ROOT / "CLAUDE.md"
CODE_BLOCK = re.compile(r"```bash\n(.*?)```", re.S)
INLINE = re.compile(r"(?<!`)`([^`\n]+)`(?!`)")
PATH_LIKE = re.compile(r"^[\w.\-/]+$")
FILE_SUFFIX = re.compile(r"\.(md|py|toml|ini|cff|yml|yaml|json|tsv|sh|config|txt|gz|in|lock)$")
#: Made by the setup commands, not tracked
MADE_BY_SETUP = (".venv/",)
VERSION_SECTION = "### Files that carry the version"
#: Files that name the current version as history or data, not as the version to bump
VERSION_HISTORY = (
    "CHANGELOG.md",
    "TASKS.md",
    "SPEC.md",
    "AGENTS.md",
    "DEVIATIONS.md",
    "docs/review/",
    "docs/validation/",
    "validation/",
)


def agents_text() -> str:
    return AGENTS.read_text(encoding="utf-8")


def is_repo_path(token: str) -> bool:
    if not PATH_LIKE.match(token) or token.startswith(("-", "../", "~", *MADE_BY_SETUP)):
        return False
    return "/" in token or FILE_SUFFIX.search(token) is not None


def inline_paths(text: str) -> set[str]:
    prose = CODE_BLOCK.sub("", text)
    return {t.rstrip("/") for t in INLINE.findall(prose) if is_repo_path(t)}


def command_lines(text: str) -> Iterator[str]:
    for block in CODE_BLOCK.findall(text):
        for line in block.replace("\\\n", " ").splitlines():
            line = line.split(" #")[0].strip()
            if line and not line.startswith("#"):
                yield line


def command_tokens(text: str) -> Iterator[str]:
    for line in command_lines(text):
        yield from shlex.split(line)


def after_dash_m(text: str) -> tuple[set[str], set[str]]:
    """(modules run with ``python -m``, pytest ``-m`` marker expressions) in the commands."""
    modules: set[str] = set()
    markers: set[str] = set()
    for line in command_lines(text):
        tokens = shlex.split(line)
        for before, flag, value in zip(tokens, tokens[1:], tokens[2:], strict=False):
            if flag == "-m":
                (modules if before.endswith("python") else markers).add(value)
    return modules, markers


def test_claude_md_imports_agents_md() -> None:
    assert "@AGENTS.md" in CLAUDE.read_text(encoding="utf-8")


def test_every_path_named_in_prose_exists() -> None:
    missing = sorted(p for p in inline_paths(agents_text()) if not (ROOT / p).exists())
    assert missing == []


def test_every_path_in_a_command_exists() -> None:
    paths = {t.rstrip("/") for t in command_tokens(agents_text()) if is_repo_path(t)}
    missing = sorted(p for p in paths if not (ROOT / p).exists())
    assert missing == []


def test_every_python_module_in_a_command_can_be_imported() -> None:
    modules = after_dash_m(agents_text())[0]
    sys.path.insert(0, str(ROOT))
    try:
        missing = sorted(m for m in modules if importlib.util.find_spec(m) is None)
    finally:
        sys.path.remove(str(ROOT))
    assert "pytest" in modules
    assert missing == []


def declared_markers() -> set[str]:
    parser = configparser.ConfigParser()
    parser.read(ROOT / "pytest.ini")
    lines = parser["pytest"]["markers"].strip().splitlines()
    return {re.split(r"[:(]", line.strip())[0] for line in lines}


def test_every_marker_in_a_command_is_declared() -> None:
    expressions = after_dash_m(agents_text())[1]
    words = {w for e in expressions for w in re.findall(r"\w+", e)} - {"not", "and", "or"}
    assert "slow" in words
    assert words - declared_markers() == set()


def version_section_paths() -> set[str]:
    section = agents_text().split(VERSION_SECTION, 1)[1].split("\n#", 1)[0]
    return {t for t in INLINE.findall(section) if is_repo_path(t)}


def carries(text: str, version: str) -> bool:
    """Whether ``text`` names ``version`` itself, not a part of a longer number."""
    # a full stop may end a sentence after it, but not continue the version (1.1.0.dev0,
    # 1.1.0.post1); nor may a letter, digit, + or - (1.1.0rc1, 1.1.0-beta, 1.1.0+local)
    pattern = rf"(?<!\d)(?<!\d\.){re.escape(version)}(?![0-9A-Za-z+\-])(?!\.[0-9A-Za-z])"
    return re.search(pattern, text) is not None


def version_text(name: str, text: str) -> str:
    """The part of a file that states the version: CITATION.cff's ``version:`` line only, so
    that ``cff-version`` cannot stand in for it. That the line is the package version is
    tests/test_packaging.py's test_citation_version_is_the_package_version."""
    if name == "CITATION.cff":
        return "\n".join(re.findall(r"^version:.*$", text, re.M))
    return text


#: Cargo's files, which spell a pre-release its own way: 2.0.0rc1 is 2.0.0-rc.1 there
CARGO_FILES = ("Cargo.toml", "Cargo.lock")


def version_as_written_in(name: str, version: str) -> str:
    """The version as ``name`` spells it. A file carries the version the same whether it is
    a release candidate or final, so the list in AGENTS.md does not change between them."""
    return cargo_spelling(version) if name in CARGO_FILES else version


def files_carrying_the_version() -> set[str]:
    listing = subprocess.run(
        ["git", "ls-files", "-z"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    found = set()
    for name in filter(None, listing.split("\0")):
        path = ROOT / name
        if name.startswith(VERSION_HISTORY) or name.startswith("tests/") or not path.is_file():
            continue
        try:
            text = version_text(name, path.read_text(encoding="utf-8"))
            if carries(text, version_as_written_in(name, __version__)):
                found.add(name)
        except UnicodeDecodeError:
            continue
    return found


def test_the_version_files_listed_are_the_ones_that_carry_it() -> None:
    if shutil.which("git") is None or not (ROOT / ".git").exists():
        pytest.skip("not a git checkout")
    assert version_section_paths() == files_carrying_the_version()


def test_cargo_s_files_carry_the_version_in_cargo_s_spelling() -> None:
    assert version_as_written_in("Cargo.lock", "2.0.0rc1") == "2.0.0-rc.1"


def test_other_files_carry_the_version_as_python_spells_it() -> None:
    assert version_as_written_in("CITATION.cff", "2.0.0rc1") == "2.0.0rc1"


def test_cargo_s_files_are_listed_as_carrying_the_version() -> None:
    assert set(CARGO_FILES) <= version_section_paths()


def test_a_version_inside_a_longer_one_does_not_count() -> None:
    assert not carries("cff-version: 11.1.0.2", "1.1.0")


def test_a_version_ending_a_sentence_counts() -> None:
    assert carries("This skill documents eveHap 1.1.0.", "1.1.0")


def test_a_version_after_a_v_counts() -> None:
    assert carries("eveHap v1.1.0 is installed", "1.1.0")


@pytest.mark.parametrize("text", ["1.1.0.dev0", "1.1.0rc1", "1.1.0-beta", "1.1.0.post1"])
def test_a_pre_dev_or_post_release_does_not_count(text: str) -> None:
    assert not carries(f"version {text} here", "1.1.0")
