"""``--weights`` together with ``--notation`` (TASKS.md H12 and B23): the notation decides
how the HSD line is read, the weights how what was read is scored, and neither changes the
other.

The tree, weights and samples are the hand-written ones of ``tests/fixtures/own_weights``,
whose README works ``between`` out: ``P1`` at 0.968 with the tree's weights, ``P2`` at 0.881
with every mutation weighing the same. Those samples are written in upper case, which both
notations read alike. ``lower`` is the same file with ``16223T`` of the sample ``p1``
written ``16223t``: under ``empop`` a mixture of T with a deletion, which is a mixed site
and not scored (``docs/notation.md``), so ``p1`` keeps its other two ``P1`` mutations and
its call.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main

MADE = Path(__file__).resolve().parent / "fixtures" / "own_weights"
TREE, WEIGHTS, SAMPLES = MADE / "tree.xml", MADE / "weights.txt", MADE / "samples.hsd"
NOTATIONS = ("empop", "phylotree")


def _rows(samples: Path, *args: str) -> dict[str, dict]:
    command = ["classify", str(samples), "--output-format", "json", "-q"]
    result = CliRunner().invoke(main, [*command, "--tree", str(TREE), "--root", "rcrs", *args])
    assert result.exit_code == 0, result.output
    return {row["sample_id"]: row for row in json.loads(result.stdout)}


def _called(rows: dict[str, dict]) -> dict[str, tuple[str, float]]:
    return {name: (row["haplogroup"], row["score"]) for name, row in rows.items()}


def _options(rows: dict[str, dict]) -> list[str]:
    options: str = rows["between"]["provenance"]["options"]
    return options.split(";")


@pytest.fixture(scope="module")
def weighted() -> dict[str, dict]:
    return _rows(SAMPLES, "--weights", str(WEIGHTS))


@pytest.fixture(scope="module")
def lower(tmp_path_factory: pytest.TempPathFactory) -> Path:
    path = tmp_path_factory.mktemp("lower") / "samples.hsd"
    text = SAMPLES.read_text(encoding="utf-8")
    assert text.count("16223T") == 1
    path.write_text(text.replace("16223T", "16223t"), encoding="utf-8")
    return path


def test_the_run_without_notation_calls_between_p1_as_worked_by_hand(
    weighted: dict[str, dict],
) -> None:
    assert _called(weighted)["between"] == ("P1", pytest.approx(0.968, abs=0.0005))


@pytest.mark.parametrize("notation", NOTATIONS)
def test_a_notation_moves_no_call_or_score_of_the_weighted_run(
    notation: str, weighted: dict[str, dict]
) -> None:
    rows = _rows(SAMPLES, "--weights", str(WEIGHTS), "--notation", notation)
    assert _called(rows) == _called(weighted)


@pytest.mark.parametrize("notation", NOTATIONS)
def test_the_options_record_the_notation_and_then_the_weights(notation: str) -> None:
    rows = _rows(SAMPLES, "--weights", str(WEIGHTS), "--notation", notation)
    assert _options(rows)[-2:] == [f"notation={notation}", f"weights={WEIGHTS}"]


def test_no_weights_with_empop_calls_and_scores_as_no_weights_alone() -> None:
    rows = _rows(SAMPLES, "--weights", "none", "--notation", "empop")
    assert _called(rows) == _called(_rows(SAMPLES, "--weights", "none"))


def test_no_weights_with_empop_calls_between_p2_as_worked_by_hand() -> None:
    rows = _rows(SAMPLES, "--weights", "none", "--notation", "empop")
    assert _called(rows)["between"] == ("P2", pytest.approx(0.881, abs=0.0005))


def test_no_weights_with_empop_records_both() -> None:
    rows = _rows(SAMPLES, "--weights", "none", "--notation", "empop")
    assert _options(rows)[-2:] == ["notation=empop", "weights=none"]


@pytest.fixture(scope="module")
def lower_empop(lower: Path) -> dict[str, dict]:
    return _rows(lower, "--weights", str(WEIGHTS), "--notation", "empop")


@pytest.fixture(scope="module")
def lower_phylotree(lower: Path) -> dict[str, dict]:
    return _rows(lower, "--weights", str(WEIGHTS), "--notation", "phylotree")


def test_a_lower_case_base_is_a_mixed_site_under_empop(lower_empop: dict[str, dict]) -> None:
    assert lower_empop["p1"]["mixed_sites"] == 1


def test_a_lower_case_base_is_no_mixed_site_under_phylotree(
    lower_phylotree: dict[str, dict],
) -> None:
    assert lower_phylotree["p1"]["mixed_sites"] == 0


def test_a_lower_case_base_is_warned_of_under_empop(lower_empop: dict[str, dict]) -> None:
    assert "AMBIGUOUS_BASE" in lower_empop["p1"]["warnings"]


def test_a_lower_case_base_is_not_warned_of_under_phylotree(
    lower_phylotree: dict[str, dict],
) -> None:
    assert "AMBIGUOUS_BASE" not in lower_phylotree["p1"]["warnings"]


def test_a_lower_case_base_is_not_scored_under_empop(lower_empop: dict[str, dict]) -> None:
    assert "16223T" not in lower_empop["p1"]["found_mutations"]


def test_a_lower_case_base_is_scored_under_phylotree(lower_phylotree: dict[str, dict]) -> None:
    assert "16223T" in lower_phylotree["p1"]["found_mutations"]


def test_a_lower_case_base_moves_no_call_or_score_of_the_weighted_run(
    lower_empop: dict[str, dict], weighted: dict[str, dict]
) -> None:
    assert _called(lower_empop) == _called(weighted)
