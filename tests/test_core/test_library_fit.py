"""``evehap damage`` measures both library models and says which fits (TASKS.md H6).

The hint after an "ancient" verdict used to repeat ``--library-type``, so double-stranded
data measured with ``--library-type single-stranded`` (30% at the 5' end, the shared
substitution) was told to classify as single-stranded. The fit uses only the
substitutions one library type makes and the other does not, and never changes the
library the command measured with.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.damage import BaseCount
from evehap.core.library import DOUBLE_STRANDED, SINGLE_STRANDED
from evehap.core.library_fit import (
    CANNOT_TELL,
    MIN_FIT_BASES,
    LibraryFit,
    Signal,
    measure_libraries,
)
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.haplotype import all_haplotypes

SS_HINT = "--library-type single-stranded"
# Few enough reads (0.05x of 50 bp, ~17 reads) that neither signal has MIN_FIT_BASES
THIN_DEPTH = 0.05


def _bam(path: Path, single_stranded: bool, depth: float = 3.0, rates=None) -> str:
    kw = {} if rates is None else {"rates": rates}
    hap = all_haplotypes("rcrs")["H2a2a1"]
    return str(
        write_damaged_bam(path, hap, depth=depth, seed=5, single_stranded=single_stranded, **kw)
    )


@pytest.fixture(scope="module")
def bams(tmp_path_factory: pytest.TempPathFactory) -> dict:
    d = tmp_path_factory.mktemp("fit")
    return {
        "ds": _bam(d / "ds.bam", False),
        "ss": _bam(d / "ss.bam", True),
        "none": _bam(d / "none.bam", False, rates=()),
        "thin": _bam(d / "thin.bam", True, depth=THIN_DEPTH),
    }


def _damage(bam: str, *extra: str):
    result = CliRunner().invoke(main, ["damage", bam, *extra])
    assert result.exit_code == 0, result.output
    return result.output


@pytest.mark.parametrize(
    "kind, expected",
    [("ds", DOUBLE_STRANDED), ("ss", SINGLE_STRANDED), ("none", CANNOT_TELL)],
)
def test_the_fit_names_the_simulated_library(bams: dict, kind: str, expected: str) -> None:
    _, fit = measure_libraries(bams[kind])
    assert fit.verdict == expected


def test_thin_evidence_cannot_tell(bams: dict) -> None:
    _, fit = measure_libraries(bams["thin"])
    assert all(s.terminal.total < MIN_FIT_BASES for _, s in fit.signals)
    assert fit.verdict == CANNOT_TELL


def _fit(ds: tuple, ss: tuple) -> LibraryFit:
    interior = BaseCount(0, 1000)
    return LibraryFit(
        (
            (DOUBLE_STRANDED, Signal(BaseCount(*ds), interior)),
            (SINGLE_STRANDED, Signal(BaseCount(*ss), interior)),
        )
    )


def test_both_signals_cannot_tell() -> None:
    """A mixture of library types (or contamination) shows both."""
    assert _fit((30, 100), (30, 100)).verdict == CANNOT_TELL


def test_below_the_minimum_cannot_tell() -> None:
    n = MIN_FIT_BASES - 1
    assert _fit((n, n), (0, n)).verdict == CANNOT_TELL
    assert _fit((n + 1, n + 1), (0, n + 1)).verdict == DOUBLE_STRANDED


def test_double_stranded_data_measured_single_stranded_is_not_told_single_stranded(
    bams: dict,
) -> None:
    """Was: "Consider: evehap classify ... --damage-filter --library-type single-stranded"."""
    output = _damage(bams["ds"], "--library-type", "single-stranded")
    assert "Library: single-stranded" in output  # what was measured is unchanged
    assert SS_HINT not in output.split("Consider:")[-1]
    assert "fits double-stranded" in output
    assert "Consider: evehap classify ... --damage-filter\n" in output


def test_single_stranded_data_measured_double_stranded_is_told(bams: dict) -> None:
    output = _damage(bams["ss"])
    assert "Library: double-stranded" in output
    assert "fits single-stranded" in output
    assert f"--damage-filter {SS_HINT}" in output


def test_undamaged_data_cannot_tell(bams: dict) -> None:
    output = _damage(bams["none"])
    assert "Library fit: cannot tell" in output
    assert "Consider:" not in output


class TestJson:
    def _json(self, bam: str, *extra: str) -> dict:
        return json.loads(_damage(bam, "--output-format", "json", *extra))

    def test_reports_both_models_and_the_fit(self, bams: dict) -> None:
        report = self._json(bams["ss"])
        assert report["library_type"] == DOUBLE_STRANDED
        assert set(report["models"]) == {DOUBLE_STRANDED, SINGLE_STRANDED}
        ss = report["models"][SINGLE_STRANDED]
        assert ss["verdict"] == "ancient"
        assert ss["three_prime"]["substitution"] == "C->T"
        assert len(ss["five_prime"]["by_position"]) == 5
        assert report["library_fit"]["verdict"] == SINGLE_STRANDED
        signals = report["library_fit"]["signals"]
        assert signals[SINGLE_STRANDED]["terminal"]["total"] >= MIN_FIT_BASES
        assert report["verdict"] == report["models"][DOUBLE_STRANDED]["verdict"]
        assert report["suggested_options"] == [
            "--damage-filter",
            SS_HINT.split()[0],
            SINGLE_STRANDED,
        ]

    def test_cannot_tell_and_no_suggestion(self, bams: dict) -> None:
        report = self._json(bams["none"])
        assert report["library_fit"]["verdict"] == CANNOT_TELL
        assert report["suggested_options"] is None

    def test_errors_go_to_stderr_and_exit_1(self, tmp_path: Path) -> None:
        bad = tmp_path / "bad.bam"
        bad.write_bytes(b"not a bam")
        result = CliRunner().invoke(main, ["damage", str(bad), "--output-format", "json"])
        assert result.exit_code == 1
        assert "could not estimate damage" in result.output
