"""The built wheel, installed, run from outside the source tree (TASKS.md K3, B1, B2).

The normal test run imports eveHap from the checkout, so it cannot see a file the wheel
leaves out or a path that only resolves in a source tree; 0.1.1 shipped a BAM reader that
fell back to an empty reference that way (B1). CI's ``installed`` job builds the wheel,
installs it in a new venv, makes the install read-only, copies this file and two fixture
files to a directory outside the checkout, and runs::

    python -I -m pytest -p no:cacheprovider --rootdir "$dir" -c /dev/null "$dir"

This file imports nothing from the repository (``tests`` is not importable there), and
pytest.ini leaves ``tests/installed`` out of the normal run, where eveHap is the checkout.
"""

from __future__ import annotations

import csv
import hashlib
import io
import os
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

import evehap

HERE = Path(__file__).resolve().parent
PACKAGE = Path(evehap.__file__).resolve().parent
DATA = PACKAGE / "data"
RCRS = DATA / "reference" / "rCRS.fasta"
#: md5 of the rCRS (upper case, as a SAM @SQ M5): what every input is read against
RCRS_MD5 = "c68f52674c9fb33aef52dcf399755519"
#: The fixture BAM the job copies beside this file (an AADR sample, MT contig)
FIXTURE_BAM = HERE / "ERR1341839.chrM.bam"
#: J1c2's substitutions from rCRS on the bundled rCRS tree (tests/truth replays the tree;
#: this file cannot import it)
J1C2 = {
    73: "G", 185: "A", 188: "G", 228: "A", 263: "G", 295: "T", 462: "T", 489: "C",
    750: "G", 1438: "G", 2706: "G", 3010: "A", 4216: "C", 4769: "G", 7028: "T",
    8860: "G", 10398: "G", 11251: "G", 11719: "A", 12612: "G", 13708: "A", 14766: "T",
    14798: "C", 15326: "G", 15452: "A", 16069: "T", 16126: "C",
}  # fmt: skip


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _rcrs_sequence() -> str:
    lines = RCRS.read_text(encoding="ascii").splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">"))


def _j1c2_sequence() -> str:
    bases = list(_rcrs_sequence())
    for position, base in J1C2.items():
        bases[position - 1] = base
    return "".join(bases)


def _evehap(*args: str, cwd: Path, home: Path | None = None) -> subprocess.CompletedProcess:
    """Run the installed console script, with no PYTHONPATH and the cwd outside the repo."""
    script = Path(sys.executable).parent / "evehap"
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    if home is not None:
        env["HOME"] = str(home)
    return subprocess.run(
        [str(script), *args], cwd=cwd, env=env, capture_output=True, text=True, check=False
    )


def _classify(path: Path, tree_type: str, cwd: Path) -> dict[str, str]:
    run = _evehap(
        "classify", str(path), "--tree-type", tree_type, "-q", "--output-format", "tsv", cwd=cwd
    )
    assert run.returncode == 0, run.stderr
    rows = list(csv.DictReader(io.StringIO(run.stdout), delimiter="\t"))
    assert len(rows) == 1, run.stdout
    return rows[0]


def _write_bam(path: Path, sequence: str, read_length: int = 100, step: int = 20) -> Path:
    """Error-free forward reads tiling ``sequence`` (depth read_length / step), indexed."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "MT", "LN": len(sequence)}]}
    starts = list(range(0, len(sequence) - read_length + 1, step))
    starts.append(len(sequence) - read_length)
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for i, start in enumerate(starts):
            read = pysam.AlignedSegment()
            read.query_name = f"r{i}"
            read.reference_id = 0
            read.reference_start = start
            read.mapping_quality = 60
            read.cigartuples = [(0, read_length)]
            read.query_sequence = sequence[start : start + read_length]
            read.query_qualities = pysam.qualitystring_to_array("I" * read_length)
            bam.write(read)
    pysam.index(str(path))
    return path


def test_evehap_is_imported_from_site_packages_not_a_checkout() -> None:
    assert PACKAGE.parent.name == "site-packages", PACKAGE
    assert not (PACKAGE.parent / "pyproject.toml").exists()
    assert str(PACKAGE).startswith(sys.prefix), (PACKAGE, sys.prefix)


def test_the_compiled_module_is_installed_inside_the_package() -> None:
    """TASKS.md R11: the wheel carries the extension module, built for this platform."""
    import evehap._core as core

    assert Path(str(core.__file__)).resolve().parent == PACKAGE


def test_the_compiled_module_was_built_at_the_package_s_version() -> None:
    """Cargo writes a pre-release as 2.0.0-rc.1 where Python writes 2.0.0rc1."""
    import evehap._core as core

    spelt = core.version().replace("-alpha.", "a").replace("-beta.", "b").replace("-rc.", "rc")
    assert spelt == evehap.__version__


def test_the_installed_data_is_read_only() -> None:
    """The job takes write permission away, as a container or shared install does (B2)."""
    assert not os.access(DATA / "reference", os.W_OK)


def test_the_reference_index_is_shipped() -> None:
    """pysam would otherwise write rCRS.fasta.fai beside the FASTA, and fail here (B2)."""
    assert (DATA / "reference" / "rCRS.fasta.fai").is_file()


def test_every_file_the_notice_lists_is_installed() -> None:
    """The wheel carries every bundled file NOTICE records, unchanged, and no other
    (TASKS.md E4, E5)."""
    from evehap.notice import NOTICE_FILE, bundled_sources

    installed = {
        p.relative_to(DATA).as_posix(): p
        for p in DATA.rglob("*")
        if p.is_file() and p.resolve() != NOTICE_FILE.resolve() and "__pycache__" not in p.parts
    }
    sources = {source.file: source.sha256 for source in bundled_sources()}
    assert set(installed) == set(sources)
    for name, sha256 in sources.items():
        assert _sha256(installed[name]) == sha256, name


def test_version_lists_the_bundled_data(tmp_path: Path) -> None:
    run = _evehap("version", cwd=tmp_path)
    assert run.returncode == 0, run.stderr
    assert f"eveHap v{evehap.__version__}" in run.stdout
    assert f"Package directory: {PACKAGE}" in run.stdout
    for name in ("tree-rcrs.xml", "tree-rsrs.xml", "tree-rcrs17.xml"):
        assert f"({name}, " in run.stdout, name
    for name in ("rCRS.fasta", "RSRS.fasta"):
        assert f"    ✓ {name}  (" in run.stdout, name


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs", "rcrs17"])
def test_the_bundled_rcrs_is_a_high_h2a2a1(tmp_path: Path, tree_type: str) -> None:
    row = _classify(RCRS, tree_type, tmp_path)
    assert row["sample_id"] == "rCRS"
    assert row["haplogroup"] == "H2a2a1"
    assert row["quality"] == "high"


def test_a_fasta_is_called_on_the_installed_reference(tmp_path: Path) -> None:
    fasta = tmp_path / "j1c2.fasta"
    fasta.write_text(f">j1c2\n{_j1c2_sequence()}\n", encoding="ascii")
    row = _classify(fasta, "rcrs", tmp_path)
    assert row["haplogroup"] == "J1c2"
    assert row["quality"] == "high"
    assert row["reference_md5"] == RCRS_MD5


def test_a_bam_is_called_on_the_installed_reference(tmp_path: Path) -> None:
    """B1: the wheel read BAMs against an empty reference and called J1c2 L3, at "high"."""
    bam = _write_bam(tmp_path / "j1c2.bam", _j1c2_sequence())
    row = _classify(bam, "rcrs", tmp_path)
    assert row["haplogroup"] == "J1c2"
    assert row["quality"] == "high"
    assert row["reference"] == "rcrs"
    assert row["reference_sequence"] == "rCRS"
    assert row["reference_md5"] == RCRS_MD5
    assert row["tree_sha256"] == _sha256(DATA / "phylotree" / "tree-rcrs.xml")


def test_the_fixture_bam_is_read(tmp_path: Path) -> None:
    """A real BAM with its own index, read through pysam; its low call is still moving
    (the back-off work), so only the row is checked."""
    row = _classify(FIXTURE_BAM, "rcrs", tmp_path)
    assert row["sample_id"] == "ERR1341839"
    assert row["status"] == "ok"
    assert row["error"] == ""


def _engines_compared(path: Path, tree_type: str) -> tuple[int, list[str]]:
    """The node scores compared between the Rust and the Python scorer while ``path`` is
    classified on ``tree_type``, and the ones that differ."""
    from evehap.core.scorer_engines import comparing

    with comparing() as tally:
        rows = evehap.classify(path, tree_type=tree_type)
    assert [row.status for row in rows] == ["ok"]
    return tally.node_scores, tally.differing


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs", "rcrs17"])
def test_the_compiled_scorer_equals_the_python_one_on_this_platform(
    tmp_path: Path, tree_type: str
) -> None:
    """TASKS.md R12, and docs/design/rust-core.md, Risks, 6: every node's score equal to
    the bit, its evaluated count, rank and tie group equal, in the wheel as it was built
    for this platform. The bundled rCRS is scored at the node that expects nothing."""
    fasta = tmp_path / "two.fasta"
    fasta.write_text(f">j1c2\n{_j1c2_sequence()}\n", encoding="ascii")
    assert [_engines_compared(path, tree_type)[1] for path in (fasta, RCRS)] == [[], []]


def test_the_comparison_on_this_platform_covers_every_node(tmp_path: Path) -> None:
    """6,381 nodes on the rCRS tree, less the root, for each profile scored."""
    compared = _engines_compared(RCRS, "rcrs")[0]
    assert compared > 0 and compared % 6380 == 0


def test_the_comparison_on_this_platform_covers_the_list_score_all_returns() -> None:
    """``compare`` holds the list the compiled engine returns to the Python ranking, name
    by name and score by score to the bit; here, that it had entries to hold."""
    from evehap.core.scorer_engines import comparing

    with comparing() as tally:
        evehap.classify(RCRS, tree_type="rcrs")
    assert tally.ranked > 0


def test_the_fixture_bam_s_reads_score_equally_on_both_engines() -> None:
    assert _engines_compared(FIXTURE_BAM, "rcrs")[1] == []


def test_the_skill_installs_into_home(tmp_path: Path) -> None:
    home = tmp_path / "home"
    home.mkdir()
    run = _evehap("install-skill", cwd=tmp_path, home=home)
    assert run.returncode == 0, run.stderr
    installed = home / ".claude" / "skills" / "evehap"
    for name in ("SKILL.md", "python-api.md"):
        assert (installed / name).read_bytes() == (PACKAGE / "skill" / name).read_bytes(), name
    shipped = sorted(p.name for p in (PACKAGE / "skill" / "commands").glob("*.md"))
    assert shipped
    assert sorted(p.name for p in (installed / "commands").glob("*.md")) == shipped


def test_this_file_runs_outside_the_checkout() -> None:
    """The job copies this file out; run from tests/installed it would test the checkout."""
    assert [p for p in HERE.parents if (p / "pyproject.toml").exists()] == []
