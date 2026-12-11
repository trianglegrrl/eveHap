"""The skill's Python API reference keeps up with the package (TASKS.md M1).

``python-api.md`` names every member of ``evehap.__all__``, and every field, property and
method of each public class in that class's own section, so a name or field added,
renamed or removed without its documentation fails here. Its ``# runs`` Python blocks
run. The repository's ``skills/evehap`` is the same skill, not a copy.
"""

from __future__ import annotations

import dataclasses
import inspect
import re
import shutil
import sys
from pathlib import Path

import pytest

import evehap
from evehap.adapters.bam import BAMAdapter
from evehap.adapters.base import SampleProfile
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.hsd import HSDAdapter
from evehap.adapters.microarray import MicroarrayAdapter
from evehap.adapters.vcf import VCFAdapter

ROOT = Path(__file__).resolve().parent.parent
SKILL = ROOT / "evehap" / "skill"
API_PATH = SKILL / "python-api.md"
FIXTURES = ROOT / "tests" / "fixtures"

CLASSES = sorted(n for n in evehap.__all__ if inspect.isclass(getattr(evehap, n)))


def api() -> str:
    return API_PATH.read_text(encoding="utf-8")


def section(heading: str) -> str:
    """The text under ``heading`` up to the next heading of its level or above."""
    text = api()
    level = heading.split(" ", 1)[0]
    start = text.index(heading + "\n")
    stop = re.compile(rf"^#{{1,{len(level)}}} ", re.M).search(text, start + len(heading) + 1)
    return text[start : stop.start() if stop else len(text)]


def members(cls: type) -> list[str]:
    """A class's dataclass fields, and its public properties and methods."""
    names = [f.name for f in dataclasses.fields(cls)] if dataclasses.is_dataclass(cls) else []
    return names + [
        k
        for k, v in vars(cls).items()
        if not k.startswith("_")
        and (isinstance(v, (property, staticmethod, classmethod)) or callable(v))
        and k not in names
    ]


def python_blocks(text: str) -> list[tuple[int, str]]:
    """(line number, body) of every ```python block."""
    return [
        (text[: m.start()].count("\n") + 2, m.group(1))
        for m in re.finditer(r"^```python\n(.*?)^```", text, re.S | re.M)
    ]


@pytest.mark.parametrize("name", sorted(evehap.__all__))
def test_every_public_name_is_documented(name: str) -> None:
    assert f"`{name}`" in api()


def test_public_names_table_is_exactly_all() -> None:
    names = re.findall(r"^\| `([^`]+)` \|", section("## Public names"), re.M)
    assert sorted(names) == sorted(evehap.__all__)


@pytest.mark.parametrize("name", CLASSES)
def test_every_member_is_documented_in_its_section(name: str) -> None:
    text = section(f"### `{name}`")
    missing = [
        m for m in members(getattr(evehap, name)) if not re.search(rf"`{re.escape(m)}(\(|`)", text)
    ]
    assert missing == []


def test_skill_md_points_to_the_api_reference() -> None:
    assert "(python-api.md)" in (SKILL / "SKILL.md").read_text(encoding="utf-8")


def test_python_blocks_are_marked() -> None:
    unmarked = [
        line
        for line, body in python_blocks(api())
        if not (body.startswith("# runs\n") or body.startswith("# not run: "))
    ]
    assert unmarked == []


RUNS = (
    [b for _, b in python_blocks(api()) if b.startswith("# runs\n")] if API_PATH.is_file() else []
)


#: What an example that classifies calls: each takes seconds, so it is marked slow by its
#: content rather than by its number, which shifts when an example is added above it
CLASSIFIES = re.compile(r"\.classify\(|\bmain\(")


@pytest.mark.parametrize(
    "body",
    [
        pytest.param(
            body,
            id=f"python-api.md#{i}",
            marks=[pytest.mark.slow] if CLASSIFIES.search(body) else [],
        )
        for i, body in enumerate(RUNS, start=1)
    ],
)
def test_python_example_runs(body: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    for name in ("ERR1341839.chrM.bam", "ERR1341839.chrM.bam.bai"):
        shutil.copy(FIXTURES / name, tmp_path / name)
    monkeypatch.chdir(tmp_path)
    exec(compile(body, "python-api.md", "exec"), {"__name__": "__skill_example__"})


@pytest.mark.skipif(
    sys.platform == "win32" and not (ROOT / "skills" / "evehap").is_symlink(),
    reason="git checked the symlink out as a file (core.symlinks false)",
)
def test_the_repository_skill_is_the_package_skill() -> None:
    linked = ROOT / "skills" / "evehap"
    assert linked.is_symlink()
    assert linked.resolve() == SKILL.resolve()


def test_the_adapters_section_documents_sample_profile() -> None:
    """``extract_profiles`` yields ``SampleProfile``s, not profiles."""
    text = section("## The same call as the command line")
    assert "`SampleProfile`" in text
    missing = [f.name for f in dataclasses.fields(SampleProfile) if f"`{f.name}`" not in text]
    assert missing == []


ADAPTERS = [BAMAdapter, VCFAdapter, FASTAAdapter, HSDAdapter, MicroarrayAdapter]


def adapter_entry(adapter: type) -> str:
    """The list item of python-api.md that begins with the adapter's call."""
    text = section("## The same call as the command line")
    match = re.search(rf"^- `{adapter.__name__}\(.*?(?=^- |^\n|\Z)", text, re.S | re.M)
    assert match, f"python-api.md has no item for {adapter.__name__}"
    return match.group(0)


@pytest.mark.parametrize("adapter", ADAPTERS, ids=lambda a: a.__name__)
def test_every_adapter_keyword_is_documented_in_its_own_entry(adapter: type) -> None:
    """A keyword the command line does not pass is still reached from Python (TASKS.md H5)."""
    entry = adapter_entry(adapter)
    keywords = list(inspect.signature(adapter).parameters)
    assert [k for k in keywords if f"`{k}`" not in entry] == []


def test_the_damage_filter_and_library_mismatch_are_documented() -> None:
    text = section("## The same call as the command line")
    assert "damage_filter=DamageFilter(" in text
    assert "`LIBRARY_MISMATCH`" in text


def test_the_runnable_example_checks_itself_against_the_command_line() -> None:
    assert any("from evehap.cli import main" in body for body in RUNS)
