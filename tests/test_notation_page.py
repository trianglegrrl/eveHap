"""The notation page and the skill's copy of it (TASKS.md B23, step 11;
``docs/design/hsd-notation.md``, "The guidance in the output").

``docs/notation.md`` is the one text. The skill's ``empop-notation.md`` is written from it by
``scripts/notation_page.py``. The sentences eveHap prints link to sections of the page, so
the anchors of those sections are fixed: a released version's links must keep resolving.
"""

import importlib.util
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs" / "notation.md"
COPY = ROOT / "evehap" / "skill" / "empop-notation.md"

_SPEC = importlib.util.spec_from_file_location(
    "notation_page", ROOT / "scripts" / "notation_page.py"
)
assert _SPEC is not None and _SPEC.loader is not None
notation_page = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(notation_page)

#: The anchors the printed sentences link to. Never rename one that a release has printed
ANCHORS = ("lower-case", "d-and-d", "two-tokens", "empop", "unaligned-indels")


def heading_ids(text: str) -> list[str]:
    """The id GitHub gives each heading of a Markdown text: lower case, punctuation but
    ``-`` and ``_`` dropped, each space a ``-`` (its rule for a heading's anchor)."""
    ids = []
    for heading in re.findall(r"^#{1,6} +(.+?) *$", text, flags=re.MULTILINE):
        kept = re.sub(r"[^\w\- ]", "", heading.lower())
        ids.append(kept.replace(" ", "-"))
    return ids


def test_the_skill_copy_is_what_the_script_writes_from_the_page():
    wanted = notation_page.skill_copy(PAGE.read_text(encoding="utf-8"))
    assert COPY.read_text(encoding="utf-8") == wanted


def test_the_check_fails_when_the_copy_differs(tmp_path, monkeypatch):
    other = tmp_path / "copy.md"
    other.write_text(PAGE.read_text(encoding="utf-8") + "one line more\n", encoding="utf-8")
    monkeypatch.setattr(notation_page, "COPY", other)
    monkeypatch.setattr(notation_page, "ROOT", tmp_path)
    monkeypatch.setattr(notation_page, "PAGE", tmp_path / "page.md")
    (tmp_path / "page.md").write_text(PAGE.read_text(encoding="utf-8"), encoding="utf-8")
    assert notation_page.main(["--check"]) == 1


def test_the_check_passes_on_the_repository():
    assert notation_page.main(["--check"]) == 0


@pytest.mark.parametrize("anchor", ANCHORS)
def test_the_page_has_a_heading_for_each_anchor(anchor):
    assert heading_ids(PAGE.read_text(encoding="utf-8")).count(anchor) == 1


def test_a_heading_id_is_lower_case_with_hyphens():
    assert heading_ids("### d and D\n## EMPOP's query and its file\n") == [
        "d-and-d",
        "empops-query-and-its-file",
    ]


def test_the_page_links_nothing_by_a_relative_path():
    links = re.findall(r"\]\(([^)]+)\)", PAGE.read_text(encoding="utf-8"))
    assert [link for link in links if not link.startswith(("http", "#"))] == []
