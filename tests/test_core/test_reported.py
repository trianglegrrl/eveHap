"""The numbers reported for a placed sample describe the reported node (TASKS.md G9)."""

from __future__ import annotations

import json
import re

import pytest

from evehap.cli import format_output
from evehap.core.backoff import BranchEvidence, Placement
from evehap.core.classifier import KulczynskiScorer
from evehap.core.polys import DELETED, parse_poly
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.reported import (
    BACKED_OFF_MAX_CONFIDENCE,
    _carried,
    backed_off_quality,
    backed_off_score,
    branch_score,
    coverage_adjusted,
    own_branch_evidence,
    placed_result,
    quality,
)
from evehap.core.roots import rcrs_sequence
from evehap.inputs import _echo_result
from evehap.output.report import QCReport
from evehap.output.result import HaplogroupResult, format_confidence
from tests.test_core.test_backoff import _tree_and_parents

NO_EVIDENCE = BranchEvidence(support=0, conflict=0, unobserved=0)


def _not_shown(pos: int, key: str) -> None:
    """A sample read as showing no state (these tests do not look at found or missing)."""
    return None


@pytest.mark.parametrize(
    ("support", "conflict", "unobserved", "score"),
    [(2, 0, 9, 1.0), (3, 1, 0, 0.75), (0, 0, 5, 0.0), (0, 2, 0, 0.0)],
)
def test_branch_score_is_the_observed_fraction_as_expected(support, conflict, unobserved, score):
    evidence = BranchEvidence(support=support, conflict=conflict, unobserved=unobserved)
    assert branch_score(evidence) == score


def test_a_backed_off_score_is_at_most_the_best_scoring_node_score():
    own = BranchEvidence(support=4, conflict=0, unobserved=0)
    assert backed_off_score(own, 0.73) == 0.73
    assert backed_off_score(BranchEvidence(3, 1, 0), 0.9) == 0.75


@pytest.mark.parametrize(
    ("confidence", "label"), [(1.0, "medium"), (0.95, "medium"), (0.8, "medium"), (0.5, "low")]
)
def test_a_backed_off_call_is_at_most_medium(confidence, label):
    """However well its own branch is supported: the best-scoring node was not."""
    assert backed_off_quality(confidence) == label


@pytest.mark.parametrize(
    ("coverage", "factor"),
    [(1.0, 1.0), (0.5, 1.0), (0.49, 0.7), (0.25, 0.7), (0.2, 0.5), (0.1, 0.5), (0.05, 0.3)],
)
def test_coverage_adjustment_is_unchanged(coverage, factor):
    assert coverage_adjusted(0.8, coverage) == pytest.approx(0.8 * factor)


def test_quality_thresholds_are_unchanged():
    assert [quality(c) for c in (0.95, 0.9, 0.8, 0.7, 0.3)] == [
        "high",
        "high",
        "medium",
        "medium",
        "low",
    ]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_own_branch_evidence_is_the_node_branch_alone(tree_type):
    """L3'4'6 on a sample that shows only 4104A and 10810T: 4104A is its own branch's
    support; 10810T is its parent L2'3'4'6's and is not counted."""
    tree, parents = _tree_and_parents(tree_type)
    shown = {4104: "A", 10810: "T"}
    evidence = own_branch_evidence(
        tree,
        parents,
        "L3'4'6",
        KulczynskiScorer(tree).expected_states,
        lambda pos, key: (shown[pos] == key) if pos in shown else None,
    )
    assert (evidence.support, evidence.conflict) == (1, 0)


@pytest.mark.parametrize(
    ("start", "best", "tied", "called", "backed_off_from"),
    [
        # A tie resolved at the tied nodes' common ancestor, without walking further
        ("H1", "H1a", ("H1a", "H1b"), "H1", "H1a"),
        # The walk went above the tied nodes' common ancestor
        ("H1", "H1a", ("H1a", "H1b"), "H", "H1"),
        # One best node, backed off from it
        ("H1a", "H1a", ("H1a",), "H", "H1a"),
    ],
)
def test_every_backed_off_call_names_where_the_back_off_started(
    start, best, tied, called, backed_off_from
):
    tree, _ = _tree_and_parents("rcrs")
    placement = Placement(node=tree.nodes[called], start=start, best=best, tied=tied)
    profile = AlleleProfile(sample_id="s", source_format="BAM")
    result = placed_result(
        profile, tree, placement, [(n, 0.5) for n in tied], 0.0, NO_EVIDENCE, _not_shown
    )
    assert "BACKED_OFF" in result.warnings
    assert result.backed_off_from == backed_off_from
    assert result.best_haplogroups == list(tied)


@pytest.mark.parametrize("own_support", [4, 1])
def test_a_backed_off_confidence_prints_below_high_in_every_format(own_support):
    """The label of a backed-off call is at most "medium"; its number was not capped and
    printed up to 0.98 (review-g pertvcf g01076 D4j3a 0.982 medium), which a filter on the
    number reads as "high" (TASKS.md G9). Full coverage, own branch all as expected, best
    node scoring 1.0: below 0.9 in text, TSV and JSON alike."""
    tree, _ = _tree_and_parents("rcrs")
    profile = AlleleProfile(sample_id="s", source_format="BAM")
    rcrs = rcrs_sequence()
    for pos in range(1, len(rcrs) + 1):
        profile.add_observation(AlleleObservation(pos, rcrs[pos - 1], {rcrs[pos - 1]: 1.0}))
    placement = Placement(node=tree.nodes["H"], start="H1a", best="H1a", tied=("H1a",))
    own = BranchEvidence(support=own_support, conflict=0, unobserved=0)
    result = placed_result(profile, tree, placement, [("H1a", 1.0)], 0.0, own, _not_shown)
    assert result.quality == "medium"
    assert result.confidence < 0.9
    assert float(result.to_tsv_row().split("\t")[3]) < 0.9
    assert json.loads(format_output([result], "json"))[0]["confidence"] < 0.9
    text = format_output([result], "text")
    (line,) = [ln for ln in text.splitlines() if "Confidence:" in ln]
    assert float(line.split()[-1].rstrip("%")) < 90.0
    (report_line,) = [ln for ln in QCReport([result]).to_text().splitlines() if ln.startswith("s:")]
    assert f"confidence: {format_confidence(result.confidence)}," in report_line


def test_every_text_output_prints_a_confidence_alike():
    """Text output, the progress line and QCReport print one format; QCReport printed the
    capped 0.899 as 0.90, the "high" threshold (review-i)."""
    assert format_confidence(BACKED_OFF_MAX_CONFIDENCE) == "0.899"
    result = HaplogroupResult(
        sample_id="s", haplogroup="H", confidence=BACKED_OFF_MAX_CONFIDENCE, quality="medium"
    )
    assert "confidence: 0.899," in QCReport([result]).to_text()
    assert "Confidence: 0.899" in format_output([result], "text")


def _printed_confidences(result: HaplogroupResult, capsys: pytest.CaptureFixture) -> dict:
    """The confidence as every output prints it: TSV, JSON, text, QCReport, progress line."""
    (json_value,) = re.findall(r'"confidence": ([^,\n]+)', format_output([result], "json"))
    (text_value,) = re.findall(r"Confidence: (\S+)", format_output([result], "text"))
    (report_value,) = re.findall(r"\(confidence: ([^,]+),", QCReport([result]).to_text())
    _echo_result(result)
    (progress_value,) = re.findall(r"\(confidence: ([^,]+),", capsys.readouterr().err)
    return {
        "tsv": result.to_tsv_row().split("\t")[3],
        "json": json_value,
        "text": text_value,
        "report": report_value,
        "progress": progress_value,
    }


@pytest.mark.parametrize(
    ("score", "covered", "backed_off"),
    [
        (0.6995, 16569, False),  # rounds up to the "medium" threshold
        (0.69949, 16569, False),  # rounds down, below it
        (0.7, 16569, False),
        (0.8995, 16569, False),  # rounds up to the "high" threshold
        (0.89949, 16569, False),
        (0.9, 16569, False),
        (0.9999999999999999, 6000, False),  # x 0.7 coverage factor: 0.6999999999999998
        (1.0, 16569, True),  # backed off: capped at BACKED_OFF_MAX_CONFIDENCE, 0.899
        (0.89995, 16569, True),
    ],
)
def test_the_printed_confidence_and_its_label_agree_in_every_format(
    score, covered, backed_off, capsys
):
    """Every format prints the same three-decimal confidence (TASKS.md G13: owner decision),
    and the label is the one that printed value earns, at the 0.7 and 0.9 thresholds and at
    the back-off cap. TSV printed four digits and text a percentage (review-k 8)."""
    tree, _ = _tree_and_parents("rcrs")
    profile = AlleleProfile(sample_id="s", source_format="FASTA")
    rcrs = rcrs_sequence()
    for pos in range(1, covered + 1):
        profile.add_observation(AlleleObservation(pos, rcrs[pos - 1], {rcrs[pos - 1]: 1.0}))
    start = "H1a" if backed_off else "H"
    placement = Placement(node=tree.nodes["H"], start=start, best=start, tied=(start,))
    own = BranchEvidence(support=1, conflict=0, unobserved=0)
    result = placed_result(profile, tree, placement, [(start, score)], score, own, _not_shown)
    printed = _printed_confidences(result, capsys)
    # A JSON number drops trailing zeros (0.7 for 0.700): it must be the same number
    json_value = printed["json"]
    others = {fmt: shown for fmt, shown in printed.items() if fmt != "json"}
    assert len(set(others.values())) == 1, printed
    (value,) = set(others.values())
    assert re.fullmatch(r"\d\.\d{3}", value), value
    assert re.fullmatch(r"\d(\.\d{1,3})?", json_value), json_value
    assert float(json_value) == float(value)
    label = backed_off_quality(float(value)) if backed_off else quality(float(value))
    assert result.quality == label


@pytest.mark.parametrize(
    ("score", "covered", "label"),
    [
        # 0.9999999999999999 x 0.7 is 0.6999999999999998, printed 0.7000 (TASKS.md G13)
        (0.9999999999999999, 6000, "medium"),
        (1.0, 6000, "medium"),
        # 0.8999999999999999 x 1.0 is printed 0.9000
        (0.8999999999999999, 16569, "high"),
        (0.6994, 16569, "low"),
    ],
)
def test_the_label_is_that_of_the_confidence_printed(score, covered, label):
    """A call printed 0.7000 is never "low": the confidence is reported at the step it is
    printed in, and labelled from that value, in every output format."""
    tree, _ = _tree_and_parents("rcrs")
    profile = AlleleProfile(sample_id="s", source_format="FASTA")
    rcrs = rcrs_sequence()
    for pos in range(1, covered + 1):
        profile.add_observation(AlleleObservation(pos, rcrs[pos - 1], {rcrs[pos - 1]: 1.0}))
    placement = Placement(node=tree.nodes["H"], start="H", best="H", tied=("H",))
    result = placed_result(profile, tree, placement, [("H", score)], score, NO_EVIDENCE, _not_shown)
    assert result.quality == label
    printed = float(result.to_tsv_row().split("\t")[3])
    assert json.loads(format_output([result], "json"))[0]["confidence"] == printed
    assert quality(printed) == label


RANGE_DELETION = parse_poly("8281-8289d")


@pytest.mark.parametrize(
    ("states", "carried"),
    [
        ({}, True),
        ({8285: False}, False),
        ({8285: None}, None),
        ({8282: None, 8285: False}, False),
    ],
    ids=["all-deleted", "one-not-deleted", "one-unknown", "unknown-and-not-deleted"],
)
def test_a_range_deletion_with_one_position_not_deleted_is_missing(
    states: dict[int, bool | None], carried: bool | None
) -> None:
    """Review CC: returning None (unknown) for a range with a position not deleted
    survived; such a deletion is missing, even beside a position not known."""
    assert RANGE_DELETION.end == 8289

    def carries(position: int, state: str) -> bool | None:
        assert state == DELETED
        return states.get(position, True)

    assert _carried(RANGE_DELETION, carries) is carried
