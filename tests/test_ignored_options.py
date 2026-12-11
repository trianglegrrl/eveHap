"""An option that a mode would ignore is a usage error that says why (TASKS.md M6).

The audit is ``docs/review/m6-option-audit.md``. ``--include-filtered`` reads a VCF's
records whose FILTER is not PASS; no other format has a FILTER column, and it was silently
ignored for them (and recorded in the row's provenance). ``evehap download --list`` reads
none of ``--category``, ``--resource``, ``--force`` or ``--check-updates``;
``--check-updates`` downloads nothing, so ``--force`` does nothing; ``--resource`` names
the resources itself, so ``--category`` does nothing.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner, Result

import evehap
from evehap import downloads
from evehap.cli import main
from tests.error_triggers.base import _hsd, _vcf

FIXTURES = Path(__file__).parent / "fixtures"
BAM = FIXTURES / "ERR1341839.chrM.bam"
CRAM = FIXTURES / "circularmapper" / "elongated.cram"
FASTA_GZ = FIXTURES / "golden" / "1kg_phase3_chrMT_golden.fasta.gz"
ARRAY = FIXTURES / "arrays" / "yoruba_23andme.txt"


def _fasta(tmp: Path) -> str:
    path = tmp / "sample.fasta"
    path.write_text(">s1\n" + "ACGT" * 100 + "\n")
    return str(path)


#: An input of each format that has no FILTER column, and the format it is detected as
NOT_VCF = {
    "bam": (lambda tmp: str(BAM), "bam"),
    "cram": (lambda tmp: str(CRAM), "bam"),
    "fasta": (_fasta, "fasta"),
    "fasta-gz": (lambda tmp: str(FASTA_GZ), "fasta"),
    "hsd": (_hsd, "hsd"),
    "microarray": (lambda tmp: str(ARRAY), "microarray"),
}


def _classify(*args: str) -> Result:
    return CliRunner().invoke(main, ["classify", "-q", *args])


@pytest.mark.parametrize("kind", sorted(NOT_VCF))
def test_include_filtered_without_a_vcf_exits_2(tmp_path: Path, kind: str) -> None:
    make, _ = NOT_VCF[kind]
    assert _classify("--include-filtered", make(tmp_path)).exit_code == 2


@pytest.mark.parametrize("kind", sorted(NOT_VCF))
def test_the_refusal_names_the_input_and_its_format(tmp_path: Path, kind: str) -> None:
    make, fmt = NOT_VCF[kind]
    path = make(tmp_path)
    assert f"{path} is {fmt}" in _classify("--include-filtered", path).stderr


def test_the_refusal_says_why_and_what_to_do(tmp_path: Path) -> None:
    stderr = _classify("--include-filtered", _hsd(tmp_path)).stderr
    assert "no FILTER column, so it would do nothing" in stderr
    assert "leave --include-filtered out" in stderr


def test_the_refusal_comes_before_any_row_is_written(tmp_path: Path) -> None:
    out = tmp_path / "rows.tsv"
    _classify("--include-filtered", "-o", str(out), _hsd(tmp_path))
    assert not out.exists()


def test_a_vcf_among_other_formats_does_not_lift_the_refusal(tmp_path: Path) -> None:
    hsd = _hsd(tmp_path)
    result = _classify("--include-filtered", _vcf(tmp_path), hsd)
    assert result.exit_code == 2
    assert f"{hsd} is hsd" in result.stderr


def test_include_filtered_still_reads_a_vcf(tmp_path: Path) -> None:
    assert _classify("--include-filtered", _vcf(tmp_path)).exit_code == 0


def test_the_function_refuses_include_filtered_without_a_vcf(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="--include-filtered"):
        evehap.classify(_hsd(tmp_path), include_filtered=True)


@pytest.fixture
def no_network(monkeypatch: pytest.MonkeyPatch) -> None:
    """A download or upstream check that is not refused does nothing, offline."""
    monkeypatch.setattr(downloads, "_check_updates", lambda *args: None)
    monkeypatch.setattr(downloads, "_download_all", lambda *args: [])


#: download options another option makes do nothing: the arguments, and the option
IGNORED_DOWNLOAD = {
    "list-force": (["--list", "--force"], "--force"),
    "list-category": (["--list", "--category", "phylotree"], "--category"),
    "list-resource": (["--list", "--resource", "mitoleaf-tree"], "--resource"),
    "list-check-updates": (["--list", "--check-updates"], "--check-updates"),
    "check-updates-force": (["--check-updates", "--force"], "--force"),
    "resource-category": (["--resource", "mitoleaf-tree", "--category", "phylotree"], "--category"),
}


def _download(tmp_path: Path, *args: str) -> Result:
    return CliRunner().invoke(main, ["download", "--outdir", str(tmp_path / "out"), *args])


@pytest.mark.parametrize("case", sorted(IGNORED_DOWNLOAD))
@pytest.mark.usefixtures("no_network")
def test_a_download_option_that_would_do_nothing_exits_2(tmp_path: Path, case: str) -> None:
    args, _ = IGNORED_DOWNLOAD[case]
    assert _download(tmp_path, *args).exit_code == 2


@pytest.mark.parametrize("case", sorted(IGNORED_DOWNLOAD))
@pytest.mark.usefixtures("no_network")
def test_the_download_refusal_says_to_leave_the_option_out(tmp_path: Path, case: str) -> None:
    args, option = IGNORED_DOWNLOAD[case]
    assert f"Leave {option} out" in _download(tmp_path, *args).stderr


@pytest.mark.usefixtures("no_network")
def test_the_download_refusal_makes_no_directory(tmp_path: Path) -> None:
    _download(tmp_path, "--resource", "mitoleaf-tree", "--category", "phylotree")
    assert not (tmp_path / "out").exists()


@pytest.mark.usefixtures("no_network")
def test_category_all_given_with_resource_is_refused_too(tmp_path: Path) -> None:
    """Refused because it was given, not because of its value: ``all`` is the default."""
    args = ["--resource", "mitoleaf-tree", "--category", "all"]
    assert _download(tmp_path, *args).exit_code == 2


@pytest.mark.usefixtures("no_network")
def test_resource_without_category_is_not_refused(tmp_path: Path) -> None:
    assert _download(tmp_path, "--resource", "mitoleaf-tree").exit_code == 0


#: A mixed batch for each refused option: the options, and the inputs (one can use them)
MIXED = {
    "damage-filter": (["--damage-filter"], "bam"),
    "min-depth": (["--min-depth", "2"], "bam"),
    "min-major-fraction": (["--min-major-fraction", "0.8"], "bam"),
    "sample-id": (["--sample-id", "s1"], "hsd-bam"),
    "callable-bed": (["--callable-bed", "BED"], "vcf"),
    "include-filtered": (["--include-filtered"], "vcf"),
}


def _mixed_batch(tmp: Path, case: str) -> list[str]:
    options, kind = MIXED[case]
    bed = tmp / "calls.bed"
    bed.write_text("chrM\t0\t16569\n")
    options = [str(bed) if word == "BED" else word for word in options]
    usable = {"bam": str(BAM), "vcf": _vcf(tmp), "hsd-bam": _hsd(tmp)}[kind]
    other = str(BAM) if kind == "hsd-bam" else _hsd(tmp)
    return [*options, usable, other]


@pytest.mark.parametrize("case", sorted(MIXED))
def test_a_mixed_batch_is_told_to_run_the_formats_apart(tmp_path: Path, case: str) -> None:
    """One input that cannot use the option refuses the run; the message says to drop the
    option or classify the formats in separate runs."""
    assert "in a run of their own" in _classify(*_mixed_batch(tmp_path, case)).stderr


def test_one_input_is_told_only_to_leave_the_option_out(tmp_path: Path) -> None:
    assert "in a run of their own" not in _classify("--damage-filter", _hsd(tmp_path)).stderr
