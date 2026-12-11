"""``evehap damage`` measures both library models and says which fits (TASKS.md H6).

The hint after an "ancient" verdict used to repeat ``--library-type``, so double-stranded
data measured with ``--library-type single-stranded`` (30% at the 5' end, the shared
substitution) was told to classify as single-stranded. The fit uses only the
substitutions one library type makes and the other does not, and never changes the
library the command measured with.
"""

from __future__ import annotations

import inspect
import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.damage import DEFAULT_MAX_READS, NO_READS_FIX, BaseCount
from evehap.core.library import DOUBLE_STRANDED, SINGLE_STRANDED
from evehap.core.library_fit import (
    CANNOT_TELL,
    MIN_FIT_BASES,
    LibraryFit,
    Signal,
    fit_library,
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
        row: dict = json.loads(_damage(bam, "--output-format", "json", *extra))
        return row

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
        assert signals[SINGLE_STRANDED]["present"]
        assert not signals[SINGLE_STRANDED]["absent"]
        assert signals[DOUBLE_STRANDED]["absent"]
        assert not signals[DOUBLE_STRANDED]["present"]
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


# The owner's minimum for naming a library, and for calling the other one's signal absent
# (TASKS.md H6, 2026-12-03)
OWNER_MIN_BASES = 10
# Interior rate high enough that 10 of 100 terminal changes is no excess (lower bound
# 5.5%, less 9%)
HIGH_INTERIOR = BaseCount(90, 1000)


def test_the_minimum_is_the_owners() -> None:
    assert MIN_FIT_BASES == OWNER_MIN_BASES
    n = OWNER_MIN_BASES
    assert _fit((n, n), (0, n)).verdict == DOUBLE_STRANDED
    assert _fit((n - 1, n - 1), (0, n)).verdict == CANNOT_TELL


def test_the_other_signal_is_absent_only_on_enough_bases() -> None:
    """ERR1341839 fitted single-stranded from 0 of 2 double-stranded-only bases: two
    bases cannot show a signal is absent."""
    n = OWNER_MIN_BASES
    assert _fit((0, n), (30, 100)).verdict == SINGLE_STRANDED
    assert _fit((0, n - 1), (30, 100)).verdict == CANNOT_TELL
    assert _fit((0, 2), (15, 16)).verdict == CANNOT_TELL


def test_a_strong_signal_on_too_few_bases_is_not_absent() -> None:
    """Not present (too few bases) is not the same as absent."""
    n = OWNER_MIN_BASES - 1
    assert _fit((30, 100), (n, n)).verdict == CANNOT_TELL


def test_the_interior_rate_is_subtracted() -> None:
    signal = Signal(BaseCount(10, 100), HIGH_INTERIOR)
    assert not signal.is_present
    assert Signal(BaseCount(10, 100), BaseCount(0, 1000)).is_present


def _read(reference: str, start: int, changes: dict, reverse: bool = False):
    """A read of READ_LENGTH bases matching ``reference`` from ``start``, with the read
    bases at the given offsets replaced."""
    import pysam

    header = pysam.AlignmentHeader.from_dict({"SQ": [{"SN": "chrM", "LN": len(reference)}]})
    seq = list(reference[start : start + READ_LENGTH])
    for offset, base in changes.items():
        seq[offset] = base
    read = pysam.AlignedSegment(header)
    read.query_name, read.reference_id, read.reference_start = "r", 0, start
    read.query_sequence = "".join(seq)
    read.cigarstring = f"{READ_LENGTH}M"
    read.mapping_quality, read.is_reverse = 60, reverse
    return read


READ_LENGTH = 30


def _counts(read, reference: str):
    from evehap.core.library_fit import _FitCounts

    counts = _FitCounts()
    counts.add_read(read, reference)
    return counts.fit()


def test_only_the_last_base_is_terminal() -> None:
    """Forward read, double-stranded-only G>A at the right end: one base in from it is
    neither terminal nor interior."""
    reference = "T" * 28 + "GT" + "T" * 10
    fit = _counts(_read(reference, 0, {28: "A"}), reference)
    assert fit.signal(DOUBLE_STRANDED).terminal == BaseCount(0, 0)
    fit = _counts(_read(reference, 0, {29: "A"}), "T" * 29 + "G" + "T" * 10)
    assert fit.signal(DOUBLE_STRANDED).terminal == BaseCount(1, 1)


def test_the_interior_is_far_from_both_ends() -> None:
    """A G>A one base from the left end is near that end, not interior, though it is far
    from the right end the double-stranded-only signal is measured from."""
    reference = "TG" + "T" * 38
    fit = _counts(_read(reference, 0, {1: "A"}), reference)
    assert fit.signal(DOUBLE_STRANDED).interior == BaseCount(0, 0)
    middle = "T" * 15 + "G" + "T" * 24
    fit = _counts(_read(middle, 0, {15: "A"}), middle)
    assert fit.signal(DOUBLE_STRANDED).interior == BaseCount(1, 1)


def _bam_without_measurable_double_stranded_ends(path: Path, right_end: str = "C") -> str:
    """Forward reads whose left-end base is not C and right-end base is C, never G: the
    double-stranded model (C at the left end, G at the right) measures nothing, the
    single-stranded one (C at either end of a forward read) measures the right end. With
    ``right_end="AT"`` neither end is C or G and neither model measures anything."""
    import pysam

    from evehap.core.roots import rcrs_sequence

    rcrs = rcrs_sequence()
    starts = [
        s
        for s in range(0, len(rcrs) - READ_LENGTH)
        if rcrs[s] not in "CG" and rcrs[s + READ_LENGTH - 1] in right_end
    ][:200]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrM", "LN": len(rcrs)}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, start in enumerate(starts):
            read = _read(rcrs, start, {})
            out.write(
                pysam.AlignedSegment.from_dict({**read.to_dict(), "name": f"r{i}"}, out.header)
            )
    pysam.index(str(path))
    return str(path)


def test_nothing_measured_is_refused(tmp_path: Path) -> None:
    bam = _bam_without_measurable_double_stranded_ends(tmp_path / "nods.bam")
    with pytest.raises(ValueError, match="Could not estimate damage"):
        measure_libraries(bam, library=DOUBLE_STRANDED)


def test_the_refusal_names_the_model_and_what_the_other_one_saw(tmp_path: Path) -> None:
    """The double-stranded model measured nothing, but the single-stranded one counted the
    reads' reference C at the right end: the message said "none with a reference C or G
    at a read end", which was untrue (owner decision, 2026-12-03)."""
    bam = _bam_without_measurable_double_stranded_ends(tmp_path / "nods.bam")
    stats, _ = measure_libraries(bam, library=SINGLE_STRANDED)
    seen = stats[SINGLE_STRANDED].ct_by_position[0].total
    seen += stats[SINGLE_STRANDED].ga_by_position[0].total
    with pytest.raises(ValueError) as refused:
        measure_libraries(bam, library=DOUBLE_STRANDED)
    message = str(refused.value)
    assert f"the {DOUBLE_STRANDED} model" in message
    assert f"the {SINGLE_STRANDED} model counted {seen} read-end bases" in message
    assert f"--library-type {SINGLE_STRANDED} will report them" in message
    assert "none with a reference C or G at a read end" not in message


def _bam_starting_on_g(path: Path) -> str:
    """Forward reads with a reference G at the left end and A or T at the right: no
    model counts a G at a read's left end, so neither measures anything,
    although every read has a reference G at a read end."""
    import pysam

    from evehap.core.roots import rcrs_sequence

    rcrs = rcrs_sequence()
    starts = [
        s
        for s in range(0, len(rcrs) - READ_LENGTH)
        if rcrs[s] == "G" and rcrs[s + READ_LENGTH - 1] in "AT"
    ][:200]
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrM", "LN": len(rcrs)}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for i, start in enumerate(starts):
            read = _read(rcrs, start, {})
            out.write(
                pysam.AlignedSegment.from_dict({**read.to_dict(), "name": f"r{i}"}, out.header)
            )
    pysam.index(str(path))
    return str(path)


@pytest.mark.parametrize("ends", ["AT at both ends", "G at the left end"])
@pytest.mark.parametrize("library", [DOUBLE_STRANDED, SINGLE_STRANDED])
def test_the_refusal_says_plainly_when_no_model_measured(tmp_path: Path, library, ends) -> None:
    """It said "neither library model found a reference C or G at a read end", untrue of
    reads that start on a reference G, which no model counts there."""
    if ends == "G at the left end":
        bam = _bam_starting_on_g(tmp_path / "leftG.bam")
    else:
        bam = _bam_without_measurable_double_stranded_ends(tmp_path / "none.bam", right_end="AT")
    with pytest.raises(ValueError) as refused:
        measure_libraries(bam, library=library)
    message = str(refused.value)
    assert f"the {library} model" in message
    assert message.endswith("; no library model counted a read-end base; " + NO_READS_FIX)
    assert "reference C or G" not in message
    assert "--library-type" not in message


def test_the_damage_command_still_exits_1_with_the_hint(tmp_path: Path) -> None:
    bam = _bam_without_measurable_double_stranded_ends(tmp_path / "nods.bam")
    result = CliRunner().invoke(main, ["damage", bam, "--library-type", DOUBLE_STRANDED])
    assert result.exit_code == 1
    assert f"--library-type {SINGLE_STRANDED} will report them" in result.stderr


def test_a_bam_measurable_only_single_stranded_is_measured_single_stranded(
    tmp_path: Path,
) -> None:
    """Was exit 1: only the double-stranded model's counts were checked."""
    bam = _bam_without_measurable_double_stranded_ends(tmp_path / "nods.bam")
    stats, _ = measure_libraries(bam, library=SINGLE_STRANDED)
    assert stats[SINGLE_STRANDED].ga_by_position[0].total > 0
    result = CliRunner().invoke(main, ["damage", bam, "--library-type", "single-stranded"])
    assert result.exit_code == 0, result.output


def test_the_fit_samples_as_many_reads_as_the_damage_estimate(tmp_path: Path) -> None:
    """``fit_library`` reads the same sample as ``measure_libraries``. Weak damage (10% at
    the last base, 3x) is told double-stranded on that sample, and not on 50 reads."""
    assert inspect.signature(fit_library).parameters["max_reads"].default == DEFAULT_MAX_READS
    hap = all_haplotypes("rcrs")["H2a2a1"]
    bam = write_damaged_bam(tmp_path / "weak.bam", hap, depth=3.0, rates=(0.1,), seed=5)
    assert fit_library(str(bam)).verdict == DOUBLE_STRANDED
    assert fit_library(str(bam), max_reads=50).verdict == CANNOT_TELL


@pytest.mark.parametrize("library", ["triple-stranded", 5000])
def test_an_unknown_library_is_refused_by_name(tmp_path: Path, library) -> None:
    """A ``library`` that names no library model is refused as such, not with a KeyError."""
    bam = _bam_without_measurable_double_stranded_ends(tmp_path / "nods.bam")
    with pytest.raises(ValueError, match="library must be one of"):
        measure_libraries(bam, library=library)


@pytest.mark.parametrize(
    "call",
    [
        # Each passes positionally what is keyword-only, as the test means it to
        lambda bam: measure_libraries(bam, DOUBLE_STRANDED),  # type: ignore[call-arg]
        lambda bam: measure_libraries(bam, 5000),  # type: ignore[call-arg, arg-type]
        lambda bam: fit_library(bam, 5000),  # type: ignore[call-arg]
    ],
    ids=["measure-library", "measure-max-reads", "fit-max-reads"],
)
def test_library_and_max_reads_are_keyword_only(tmp_path: Path, call) -> None:
    """``measure_libraries(path, 5000)`` once meant 5000 reads, then the library model
    (``library`` was inserted before ``max_reads``). Both are keyword-only,
    so a positional call fails before any read is counted."""
    bam = write_damaged_bam(tmp_path / "x.bam", all_haplotypes("rcrs")["H2a2a1"], depth=1.0)
    with pytest.raises(TypeError, match="positional argument"):
        call(str(bam))
