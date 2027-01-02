"""Every test fixture says where it came from (TASKS.md E7).

``tests/fixtures/README.md`` records each file at the top of ``tests/fixtures`` and in
``dbsnp/`` with its sha256; each file in ``arrays/`` says how it was made in its header; the
other directories have their own README. The files are those git tracks.
"""

import hashlib
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
FIXTURES = Path(__file__).parent / "fixtures"
#: Outside a git checkout (an sdist, a git archive) there is no list of tracked files
HAS_GIT = shutil.which("git") is not None and (ROOT / ".git").exists()
needs_git = pytest.mark.skipif(not HAS_GIT, reason="needs a git checkout")
README = FIXTURES / "README.md"
#: Directories whose own README records their files
DOCUMENTED_DIRECTORIES = ("circularmapper", "golden", "mitoleaf", "own_weights")
#: Directories whose files say in their header how they were made
SELF_DESCRIBED_DIRECTORIES = ("arrays",)
#: Directories the README's table records file by file
TABLED_DIRECTORIES = ("dbsnp",)
#: How many header lines a self-described file may take to say it
HEADER_LINES = 5


def _recorded() -> dict[str, str]:
    """The README's table rows: file name (relative to tests/fixtures) to sha256."""
    rows = re.findall(r"^\| `([^`]+)` \|.*\| `([0-9a-f]{64})` \|$", README.read_text(), re.M)
    return dict(rows)


def _tracked() -> list[str]:
    """The fixture files git tracks, relative to tests/fixtures; none outside a checkout."""
    if not HAS_GIT:
        return []
    listed = subprocess.run(
        ["git", "ls-files", "-z", "--", "."],
        cwd=FIXTURES,
        capture_output=True,
        check=True,
        text=True,
    ).stdout
    return sorted(name for name in listed.split("\0") if name)


def _files() -> list[Path]:
    """The tracked files the README's table must record: top level and tabled directories."""
    tabled = [
        name
        for name in _tracked()
        if "/" not in name or name.split("/", 1)[0] in TABLED_DIRECTORIES
    ]
    return [FIXTURES / name for name in tabled if FIXTURES / name != README]


@needs_git
def test_every_fixture_file_is_recorded() -> None:
    names = {p.relative_to(FIXTURES).as_posix() for p in _files()}
    assert names == set(_recorded())


@needs_git
@pytest.mark.parametrize("path", _files(), ids=lambda p: p.name)
def test_each_recorded_sha256_matches(path: Path) -> None:
    name = path.relative_to(FIXTURES).as_posix()
    recorded = _recorded()
    assert name in recorded, f"tests/fixtures/README.md has no table row for {name}"
    assert recorded[name] == hashlib.sha256(path.read_bytes()).hexdigest()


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


@needs_git
def test_every_tracked_directory_is_documented() -> None:
    directories = {name.split("/", 1)[0] for name in _tracked() if "/" in name}
    known = set(DOCUMENTED_DIRECTORIES + SELF_DESCRIBED_DIRECTORIES + TABLED_DIRECTORIES)
    assert directories <= known, f"undocumented fixture directories: {directories - known}"


@needs_git
@pytest.mark.parametrize(
    "name",
    [n for n in _tracked() if n.split("/", 1)[0] in SELF_DESCRIBED_DIRECTORIES],
)
def test_each_array_file_s_header_says_how_it_was_made(name: str) -> None:
    with (FIXTURES / name).open(encoding="utf-8") as handle:
        header = [next(handle, "") for _ in range(HEADER_LINES)]
    assert any("Synthetic" in line for line in header if line.startswith("#")), name
