"""The bundled data ships with its upstream notices (TASKS.md E1).

The trees and weights are MIT-licensed work of the Institute of Genetic Epidemiology;
the MIT notice must travel with them. ``evehap/data/NOTICE`` lists every bundled file
with its source, commit, sha256, licence and citation, and ``evehap version`` prints the
sources.
"""

import fnmatch
import hashlib
import re
import shutil
import subprocess
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.notice import NOTICE_FILE, bundled_sources

DATA = Path(__file__).parent.parent / "evehap" / "data"
PYPROJECT = Path(__file__).parent.parent / "pyproject.toml"


def _data_files() -> list[Path]:
    return sorted(p for p in DATA.rglob("*") if p.is_file() and p != NOTICE_FILE)


def test_every_bundled_file_has_a_notice_entry_with_its_sha256() -> None:
    sources = bundled_sources()
    entries = {source.file: source for source in sources}
    assert len(entries) == len(sources), "a file has two records"
    files = {p.relative_to(DATA).as_posix(): p for p in _data_files()}
    assert files, "no bundled data found"
    assert set(files) == set(entries)
    for name, path in files.items():
        assert entries[name].sha256 == hashlib.sha256(path.read_bytes()).hexdigest(), name


def test_every_entry_names_source_licence_and_citation() -> None:
    for source in bundled_sources():
        assert source.source, source.file
        assert source.licence, source.file
        assert source.citation, source.file


def test_notice_carries_the_upstream_mit_notice() -> None:
    text = NOTICE_FILE.read_text(encoding="utf-8")
    assert "Copyright (c) 2022 Institute of Genetic Epidemiology" in text
    assert "Permission is hereby granted, free of charge" in text
    assert 'THE SOFTWARE IS PROVIDED "AS IS"' in text
    for commit in (
        "75fde97f82642daf1c7e619a643eaa94dd6b98ca",
        "1b6e6778b836ec2dacceb03c8322f24e8dcca6d9",
        "4fc8e791790bc9a19ee3f68f7c1444a17822d23f",
    ):
        assert commit in text


def test_version_prints_one_source_line_per_bundled_file() -> None:
    output = CliRunner().invoke(main, ["version"]).output
    lines = [line for line in output.splitlines() if line.strip().startswith("Source: ")]
    sources = bundled_sources()
    assert len(lines) == len(sources)
    for source, line in zip(sources, lines, strict=True):
        assert source.file in line
        assert source.source in line


def test_notice_is_listed_as_package_data() -> None:
    table = re.search(
        r"^\[tool\.setuptools\.package-data\]\n(.*?)^\]",
        PYPROJECT.read_text(encoding="utf-8"),
        re.S | re.M,
    )
    assert table is not None
    assert '"data/NOTICE"' in table.group(1)


def _package_data_patterns() -> list[str]:
    table = re.search(
        r"^\[tool\.setuptools\.package-data\]\n(.*?)^\]",
        PYPROJECT.read_text(encoding="utf-8"),
        re.S | re.M,
    )
    assert table is not None
    return re.findall(r'^\s*"([^"]+)"', table.group(1), re.M)


def test_every_bundled_file_is_package_data() -> None:
    """A file in evehap/data that no package-data pattern matches is left out of the wheel
    (TASKS.md E4, E5)."""
    patterns = _package_data_patterns()
    package = DATA.parent
    for path in _data_files():
        name = path.relative_to(package).as_posix()
        assert any(fnmatch.fnmatchcase(name, pattern) for pattern in patterns), name


def _notice_with(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, text: str) -> None:
    path = tmp_path / "NOTICE"
    path.write_text(text, encoding="utf-8")
    monkeypatch.setattr("evehap.notice.NOTICE_FILE", path)


RECORD = "File: a\nSource: s\nCommit: c\nSHA-256: h\nLicence: MIT\nCitation: x\n"


def test_a_wrapped_continuation_line_is_an_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _notice_with(tmp_path, monkeypatch, RECORD + "  continued here\n")
    with pytest.raises(ValueError, match="continued here"):
        bundled_sources()


def test_a_duplicate_file_record_is_an_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _notice_with(tmp_path, monkeypatch, RECORD + "\n" + RECORD)
    with pytest.raises(ValueError, match="twice"):
        bundled_sources()


def test_version_lines_are_short() -> None:
    output = CliRunner().invoke(main, ["version"]).output
    for line in output.splitlines():
        if line.strip().startswith("Source: "):
            assert len(line) < 200, line
            assert "Copyright" not in line
            # The permalink in the source URL holds the full sha once; the commit is not repeated in full
            assert len(re.findall(r"[0-9a-f]{40}", line)) <= 1


def test_the_readme_names_the_third_party_test_fixture_and_its_licence():
    """The mitoLeaf fragment (MPL-2.0) is in the source tree, not the packages; the README
    says so where the source archive's readers look (review of A9)."""
    readme = (Path(__file__).resolve().parents[1] / "README.md").read_text()
    section = readme.split("### Third-party files in the source tree", 1)[1].split("\n## ", 1)[0]
    assert "tests/fixtures/mitoleaf/tree-fragment.json" in section
    assert "Mozilla Public License 2.0" in section


#: genepi/phylotree-rsrs-17 src/rsrs.fasta at commit 1b6e677, as served (CRLF line endings)
RSRS_SHA256 = "56402d7344cc3986cb415edcbca86f9f44e5824939e1b49a3fb4a2140cc8f1eb"


def test_rsrs_is_bundled_as_published() -> None:
    path = DATA / "reference" / "RSRS.fasta"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == RSRS_SHA256


def test_the_rcrs_notice_names_the_file_it_is_byte_identical_to() -> None:
    record = {source.file: source for source in bundled_sources()}["reference/rCRS.fasta"]
    assert record.source == "http://phylotree.org/resources/rCRS.fasta"


def test_version_lists_the_bundled_rsrs_with_its_path() -> None:
    output = CliRunner().invoke(main, ["version"]).output
    references = output.split("\n  References:\n", 1)[1].split("\n\n", 1)[0]
    assert f"✓ RSRS.fasta  ({DATA / 'reference' / 'RSRS.fasta'}, 16.7 KB)" in references


@pytest.mark.skipif(
    shutil.which("git") is None or not (DATA.parents[1] / ".git").exists(),
    reason="needs a git checkout",
)
def test_the_package_holds_the_only_copy_of_the_data() -> None:
    """The root data/ directory duplicated evehap/data (TASKS.md E4): one copy now, in the
    package; test-only files are under tests/fixtures."""
    root = DATA.parents[1]
    tracked = subprocess.run(
        ["git", "ls-files", "data"], cwd=root, capture_output=True, text=True, check=True
    ).stdout
    assert tracked == ""


#: Haplogrep 3's current alignment rules: genepi/phylotree-rcrs-17 src/rules.csv at
#: 4fc8e79, the same at phylotree-fu-rcrs 1.3 (5c74097); read with curl on 2026-12-10
RULES_SHA256 = "0a4834cdbc780b810e406b570a88597868d60e854bd38146930455518f35d43b"


def test_the_bundled_rules_are_haplogreps_current_ones() -> None:
    path = DATA / "phylotree" / "rules.csv"
    assert hashlib.sha256(path.read_bytes()).hexdigest() == RULES_SHA256


def test_the_rules_record_names_the_rcrs17_commit() -> None:
    record = {source.file: source for source in bundled_sources()}["phylotree/rules.csv"]
    assert record.commit == "4fc8e791790bc9a19ee3f68f7c1444a17822d23f"
