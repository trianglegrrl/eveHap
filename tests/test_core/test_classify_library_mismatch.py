"""``classify --damage-filter`` warns when the damage fits the other library type (TASKS.md H6).

The filter drops what ``--library-type`` says deamination looks like. On single-stranded
data filtered as double-stranded (the default) it leaves the T at a forward read's right
end, which is damage; the owner's decision is a warning only: the library fit is measured
(``evehap.core.library_fit``) and, when it names the other library, the result carries
LIBRARY_MISMATCH and a line goes to stderr. Nothing is switched; "cannot tell" is silent.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.library import DOUBLE_STRANDED, SINGLE_STRANDED
from evehap.errors import InputError
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.haplotype import all_haplotypes

FIXTURE = Path(__file__).parent.parent / "fixtures" / "ERR1341839.chrM.bam"
WARNING = "LIBRARY_MISMATCH"
# Few enough reads (0.05x of 50 bp) that the fit cannot tell
THIN_DEPTH = 0.05


def _bam(path: Path, single_stranded: bool, depth: float = 3.0) -> Path:
    hap = all_haplotypes("rcrs")["H2a2a1"]
    return write_damaged_bam(path, hap, depth=depth, seed=5, single_stranded=single_stranded)


@pytest.fixture(scope="module")
def bams(tmp_path_factory: pytest.TempPathFactory) -> dict:
    d = tmp_path_factory.mktemp("mismatch")
    return {
        "ds": _bam(d / "ds.bam", False),
        "ss": _bam(d / "ss.bam", True),
        "thin": _bam(d / "thin.bam", True, depth=THIN_DEPTH),
    }


def _classify(bam: Path, library: str | None, damage_filter: bool = True, quiet: bool = False):
    args = ["classify", str(bam), "--tree-type", "rcrs", "--output-format", "json"]
    if quiet:
        args.append("-q")
    if damage_filter:
        args.append("--damage-filter")
    if library is not None:
        args += ["--library-type", library]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    (row,) = json.loads(result.stdout)
    return row, result.stderr


@pytest.mark.parametrize(
    "data, library",
    [("ds", None), ("ds", DOUBLE_STRANDED), ("ss", SINGLE_STRANDED)],
)
def test_no_warning_when_the_fit_agrees(bams: dict, data: str, library: str | None) -> None:
    row, stderr = _classify(bams[data], library)
    assert WARNING not in row["warnings"]
    assert "--library-type" not in stderr


@pytest.mark.parametrize(
    "data, library, fitted",
    [
        ("ss", None, SINGLE_STRANDED),
        ("ss", DOUBLE_STRANDED, SINGLE_STRANDED),
        ("ds", SINGLE_STRANDED, DOUBLE_STRANDED),
    ],
)
def test_warning_when_the_fit_names_the_other_library(
    bams: dict, data: str, library: str | None, fitted: str
) -> None:
    row, stderr = _classify(bams[data], library)
    assert WARNING in row["warnings"]
    assert f"fits a {fitted} library" in stderr
    assert f"--library-type {library or DOUBLE_STRANDED}" in stderr


def test_quiet_keeps_the_warning_code_and_drops_the_line(bams: dict) -> None:
    """-q silences per-sample stderr lines (the call, the damage filter's count); the
    warning stays in the result, as BACKED_OFF and the other codes do."""
    row, stderr = _classify(bams["ss"], DOUBLE_STRANDED, quiet=True)
    assert WARNING in row["warnings"]
    assert "fits a" not in stderr


def test_the_warning_switches_nothing(bams: dict) -> None:
    """The run that warns masks what the library it was given says, not the fitted one."""
    warned, _ = _classify(bams["ss"], DOUBLE_STRANDED)
    as_given, _ = _classify(bams["ss"], None)
    keys = ("haplogroup", "confidence", "damage_masked_bases")
    assert {k: warned[k] for k in keys} == {k: as_given[k] for k in keys}
    refitted, _ = _classify(bams["ss"], SINGLE_STRANDED)
    assert refitted["damage_masked_bases"] != warned["damage_masked_bases"]


def test_no_warning_when_the_fit_cannot_tell(bams: dict) -> None:
    row, stderr = _classify(bams["thin"], DOUBLE_STRANDED)
    assert WARNING not in row["warnings"]
    assert "--library-type" not in stderr


def test_no_fit_without_the_damage_filter(bams: dict) -> None:
    row, stderr = _classify(bams["ss"], None, damage_filter=False)
    assert WARNING not in row["warnings"]
    assert "--library-type" not in stderr


@pytest.mark.skipif(not FIXTURE.exists(), reason="no fixture")
def test_err1341839_cannot_tell_and_no_run_warns() -> None:
    """ERR1341839's single-stranded-only signal is 15 of 16 bases, but its
    double-stranded-only one is 0 of 2: too few bases to call it absent (owner decision,
    TASKS.md H6), so the fit cannot tell and neither library type warns. It used to fit
    single-stranded and warn on the default double-stranded run."""
    for library in (None, SINGLE_STRANDED):
        row, stderr = _classify(FIXTURE, library)
        assert WARNING not in row["warnings"]
        assert "--library-type" not in stderr
    output = CliRunner().invoke(main, ["damage", str(FIXTURE)]).output
    assert "Library fit: cannot tell" in output


@pytest.mark.parametrize(
    "error",
    [
        OSError("unreadable index"),
        FileNotFoundError("BAM file not found"),
        InputError("no rCRS contig"),
    ],
)
@pytest.mark.parametrize("quiet", [False, True])
def test_a_failing_fit_keeps_the_classification(
    bams: dict, monkeypatch: pytest.MonkeyPatch, error: Exception, quiet: bool
) -> None:
    """The fit runs after the sample is classified; if it fails, the call stands and a note
    says the fit was not measured, under -q too (nothing else records it)."""
    expected, _ = _classify(bams["ss"], DOUBLE_STRANDED)

    def failing_fit(path: str) -> None:
        raise error

    monkeypatch.setattr("evehap.inputs.fit_library", failing_fit)
    row, stderr = _classify(bams["ss"], DOUBLE_STRANDED, quiet=quiet)
    keys = ("haplogroup", "confidence", "damage_masked_bases")
    assert {k: row[k] for k in keys} == {k: expected[k] for k in keys}
    assert WARNING not in row["warnings"]
    assert f"library fit not measured: {error}" in stderr


@pytest.mark.parametrize("quiet", [False, True])
def test_a_failing_fit_note_names_the_file_and_sample(
    bams: dict, monkeypatch: pytest.MonkeyPatch, quiet: bool
) -> None:
    """Two inputs whose fit fails give two notes that can be told apart."""

    def failing_fit(path: str) -> None:
        raise OSError("boom")

    monkeypatch.setattr("evehap.inputs.fit_library", failing_fit)
    args = ["classify", str(bams["ss"]), str(bams["ds"]), "--tree-type", "rcrs"]
    args += ["--output-format", "json", "--damage-filter"] + (["-q"] if quiet else [])
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    rows = json.loads(result.stdout)
    notes = [line for line in result.stderr.splitlines() if "library fit not measured" in line]
    assert len(notes) == 2
    for bam, row, note in zip(("ss", "ds"), rows, notes, strict=True):
        assert note == (
            f"  Warning: {bams[bam]}: {row['sample_id']}: library fit not measured: boom"
        )


def test_a_failing_fit_with_no_message_is_named_by_its_type(
    bams: dict, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An exception with an empty message still says something after the colon."""

    def failing_fit(path: str) -> None:
        raise OSError()

    monkeypatch.setattr("evehap.inputs.fit_library", failing_fit)
    _, stderr = _classify(bams["ss"], DOUBLE_STRANDED, quiet=True)
    assert stderr.rstrip().endswith("library fit not measured: OSError")


def test_a_programming_error_in_the_fit_is_not_a_note(
    bams: dict, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Only the errors a bad or unreadable file raises are a note; anything else is the
    sample's failure, as for any other step."""

    def broken_fit(path: str) -> None:
        raise RuntimeError("a bug")

    monkeypatch.setattr("evehap.inputs.fit_library", broken_fit)
    args = ["classify", str(bams["ss"]), "--tree-type", "rcrs", "--output-format", "json"]
    result = CliRunner().invoke(main, args + ["--damage-filter", "-q"])
    assert "library fit not measured" not in result.stderr
    (row,) = json.loads(result.stdout)
    assert row["status"] == "error"
    assert "a bug" in row["error"]


def test_the_mismatch_warning_is_added_to_a_new_result(monkeypatch: pytest.MonkeyPatch) -> None:
    """LIBRARY_MISMATCH was appended to the classifier's result in place."""
    from types import SimpleNamespace

    from evehap.inputs import warn_on_library_mismatch
    from evehap.output.result import HaplogroupResult

    monkeypatch.setattr(
        "evehap.inputs.fit_library", lambda path: SimpleNamespace(verdict=SINGLE_STRANDED)
    )
    given = HaplogroupResult(sample_id="s", haplogroup="H", warnings=["BACKED_OFF"])
    returned = warn_on_library_mismatch("x.bam", DOUBLE_STRANDED, given, quiet=True)
    assert given.warnings == ["BACKED_OFF"]
    assert returned.warnings == ["BACKED_OFF", WARNING]
    assert returned.haplogroup == "H"
