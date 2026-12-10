"""Every test fixture says where it came from (TASKS.md E7).

``tests/fixtures/README.md`` records each file at the top of ``tests/fixtures`` and in
``dbsnp/`` with its sha256; the other directories have their own README.
"""

import hashlib
import re
from pathlib import Path

import pytest

FIXTURES = Path(__file__).parent / "fixtures"
README = FIXTURES / "README.md"
#: Directories whose own README records their files
DOCUMENTED_DIRECTORIES = ("circularmapper", "golden", "mitoleaf")


def _recorded() -> dict[str, str]:
    """The README's table rows: file name (relative to tests/fixtures) to sha256."""
    rows = re.findall(r"^\| `([^`]+)` \|.*\| `([0-9a-f]{64})` \|$", README.read_text(), re.M)
    return dict(rows)


def _files() -> list[Path]:
    top = [p for p in FIXTURES.iterdir() if p.is_file() and p != README]
    return sorted(top + list((FIXTURES / "dbsnp").iterdir()))


def test_every_fixture_file_is_recorded() -> None:
    names = {p.relative_to(FIXTURES).as_posix() for p in _files()}
    assert names == set(_recorded())


@pytest.mark.parametrize("path", _files(), ids=lambda p: p.name)
def test_each_recorded_sha256_matches(path: Path) -> None:
    name = path.relative_to(FIXTURES).as_posix()
    assert _recorded()[name] == hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.mark.parametrize("run", ["ERR1341819", "ERR1341839"])
def test_each_bam_names_its_ena_run_study_and_sample(run: str) -> None:
    text = README.read_text()
    section = text.split(f"### {run}", 1)[1].split("\n### ", 1)[0]
    assert "PRJEB13123" in section
    assert re.search(r"SAMEA\d+", section)


@pytest.mark.parametrize("directory", DOCUMENTED_DIRECTORIES)
def test_the_other_directories_have_their_own_readme(directory: str) -> None:
    assert (FIXTURES / directory / "README.md").is_file()
    assert f"`{directory}/`" in README.read_text()
