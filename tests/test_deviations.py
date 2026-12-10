"""DEVIATIONS.md (TASKS.md M3): the entries are numbered D1, D2, ... in order, each says what
differs, why, and the tests that pin it, and every test it cites exists.

A test is cited as its file (``- `tests/....py` ``) followed by its names (``  - `::name` `` or
``  - `::Class::name` ``); together they are the pytest node id."""

from __future__ import annotations

import ast
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DEVIATIONS = ROOT / "DEVIATIONS.md"
ENTRY = re.compile(r"^### (D\d+)\. ", re.MULTILINE)
CITED_FILE = re.compile(r"^- `(tests/[^`]+\.py)`$")
CITED_NAME = re.compile(r"^  - `::([^`]+)`$")


def _text() -> str:
    return DEVIATIONS.read_text(encoding="utf-8")


def _entries() -> list[tuple[str, str]]:
    """(id, text) of each entry, in order."""
    text = _text()
    starts = [(m.group(1), m.start()) for m in ENTRY.finditer(text)]
    ends = [start for _, start in starts[1:]] + [len(text)]
    return [(name, text[start:end]) for (name, start), end in zip(starts, ends, strict=True)]


def cited_tests(text: str) -> list[str]:
    """Every node id cited in ``text``."""
    ids, current = [], None
    for line in text.splitlines():
        if match := CITED_FILE.match(line):
            current = match.group(1)
        elif (match := CITED_NAME.match(line)) and current is not None:
            ids.append(f"{current}::{match.group(1)}")
        elif not line.startswith("  "):
            current = None
    return ids


def _defined(path: Path) -> set[str]:
    """``name`` of each module-level test function and ``Class::name`` of each method."""
    tree = ast.parse(path.read_text(encoding="utf-8"))
    names = set()
    for node in tree.body:
        if isinstance(node, ast.FunctionDef | ast.AsyncFunctionDef):
            names.add(node.name)
        elif isinstance(node, ast.ClassDef):
            names |= {
                f"{node.name}::{item.name}"
                for item in node.body
                if isinstance(item, ast.FunctionDef | ast.AsyncFunctionDef)
            }
    return names


def test_entries_are_numbered_in_order() -> None:
    names = [name for name, _ in _entries()]
    assert names == [f"D{i}" for i in range(1, len(names) + 1)]
    assert len(names) >= 10


def test_each_entry_says_what_differs_why_and_what_pins_it() -> None:
    for name, text in _entries():
        for heading in ("**What differs.**", "**Why.**", "**Pinned by.**"):
            assert heading in text, (name, heading)
        assert cited_tests(text), name


def test_every_cited_test_exists() -> None:
    missing = []
    for node_id in cited_tests(_text()):
        file_name, name = node_id.split("::", 1)
        path = ROOT / file_name
        if not path.is_file() or not name.startswith(("test_", "Test")):
            missing.append(node_id)
        elif name not in _defined(path):
            missing.append(node_id)
    assert missing == []


def test_a_missing_test_is_caught() -> None:
    text = "- `tests/test_deviations.py`\n  - `::test_no_such_test`\n"
    (node_id,) = cited_tests(text)
    assert "test_no_such_test" not in _defined(ROOT / node_id.split("::")[0])


def test_the_readme_links_it() -> None:
    """PyPI renders the README, so the link is the full GitHub URL."""
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    assert "(https://github.com/trianglegrrl/eveHap/blob/main/DEVIATIONS.md)" in readme


def test_lines_are_at_most_100_characters() -> None:
    assert [line for line in _text().splitlines() if len(line) > 100] == []
