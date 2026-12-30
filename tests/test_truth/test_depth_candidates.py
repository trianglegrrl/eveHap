"""The harness that measures the candidate depth rules: ``depth_candidate`` (the patch),
``depth_outcome``, ``depth_run``, ``depth_report`` and ``depth_hg3`` of
``tests.truth.simulation``.

None of the rules is eveHap's. These tests pin that the harness records every candidate
beside eveHap's own call without changing it, applies a rule in force only to complete
input, and counts a recorded run correctly. Expected nodes are read from the rCRS tree by
hand (``tests/test_truth/test_depth_rules.py`` works the same scenario); the golden set's
count comes from the committed validation result.
"""

from __future__ import annotations

import json
from collections.abc import Iterator
from pathlib import Path

import pytest

from evehap.core.classifier import Classifier
from tests.test_truth.test_depth_rules import LIGHT_SITE_AGAINST, _classifier, _whole
from tests.truth.haplotype import all_haplotypes
from tests.truth.simulation import depth_candidate, depth_hg3, depth_report
from tests.truth.simulation.depth_candidate import Call, Trace
from tests.truth.simulation.depth_outcome import detail
from tests.truth.simulation.depth_rules import RULES
from tests.truth.simulation.depth_run import COLUMNS, differing, run_job, sample_rows
from tests.truth.simulation.run import Batch, SimRow

REPOSITORY = Path(__file__).resolve().parents[2]
GOLDEN_FASTA = REPOSITORY / "tests/fixtures/golden/1kg_phase3_chrMT_golden.fasta.gz"
PHASE3 = REPOSITORY / "validation/results/1kg-phase3"


@pytest.fixture
def unpatched() -> Iterator[None]:
    """Leave ``Classifier`` as it was, whatever the test installed."""
    yield
    depth_candidate.uninstall()


def _shallow_reads(node: str, changes: dict[int, str]):
    """The scenario as reads at depth 5: under the depth floor, so not complete."""
    return _whole(node, changes, depth=5)


# depth_outcome: A5a1b's lineage in tree-rcrs.xml is N > A > A5 > A5a > A5a1 > A5a1b


@pytest.mark.parametrize(
    "call, expected",
    [
        ("A5a1b", ("exact", 0)),
        ("A5a1", ("ancestor", 1)),
        ("A5a", ("ancestor", 2)),
        ("A5", ("ancestor", 3)),
        ("A", ("ancestor", 4)),
        ("N", ("ancestor", 5)),
        ("NA", ("NA", 0)),
        ("B2e", ("wrong lineage", 0)),
        ("no such node", ("wrong lineage", 0)),
    ],
)
def test_a_call_is_placed_against_the_truth(call, expected):
    assert detail("rcrs", "A5a1b", call, all_haplotypes("rcrs")["A5a1b"]) == expected


def test_a_descendant_the_sample_does_not_show_is_a_descendant():
    assert detail("rcrs", "A5a", "A5a1b", all_haplotypes("rcrs")["A5a"]) == ("descendant", 0)


def test_a_descendant_the_sample_shows_is_exact():
    """As ``tests.truth.outcome.score_call``: the sample was written with A5a1b's states."""
    assert detail("rcrs", "A5a", "A5a1b", all_haplotypes("rcrs")["A5a1b"]) == ("exact", 0)


# depth_candidate


def test_no_mode_leaves_the_classifier_unpatched(unpatched):
    before = Classifier._place
    depth_candidate.install("none")
    assert Classifier._place is before


def test_uninstall_puts_the_classifier_back(unpatched):
    before = Classifier._place
    depth_candidate.install("record")
    depth_candidate.uninstall()
    assert Classifier._place is before


def test_an_unknown_mode_is_refused(unpatched):
    with pytest.raises(ValueError, match="unknown mode"):
        depth_candidate.install("Z")


def test_record_leaves_the_call_as_it_is(unpatched):
    depth_candidate.install("record")
    assert _classifier().classify(_whole(*LIGHT_SITE_AGAINST)).haplogroup == "B2"


def test_record_lists_every_candidate(unpatched):
    depth_candidate.install("record")
    _classifier().classify(_whole(*LIGHT_SITE_AGAINST))
    assert tuple(depth_candidate.take_traces()["s"].calls) == tuple(RULES)


@pytest.mark.parametrize("rule, node", [("current", "B2"), ("B", "B2e"), ("E", "B2")])
def test_record_gives_each_candidates_node(unpatched, rule, node):
    depth_candidate.install("record")
    _classifier().classify(_whole(*LIGHT_SITE_AGAINST))
    assert depth_candidate.take_traces()["s"].calls[rule].call == node


def test_record_says_a_whole_sequence_is_complete(unpatched):
    depth_candidate.install("record")
    _classifier().classify(_whole(*LIGHT_SITE_AGAINST))
    assert depth_candidate.take_traces()["s"].complete is True


def test_record_says_shallow_reads_are_not_complete(unpatched):
    depth_candidate.install("record")
    _classifier().classify(_shallow_reads(*LIGHT_SITE_AGAINST))
    assert depth_candidate.take_traces()["s"].complete is False


def test_traces_are_forgotten_once_taken(unpatched):
    depth_candidate.install("record")
    _classifier().classify(_whole(*LIGHT_SITE_AGAINST))
    depth_candidate.take_traces()
    assert depth_candidate.take_traces() == {}


def test_a_rule_in_force_decides_the_call_of_complete_input(unpatched):
    depth_candidate.install("B")
    assert _classifier().classify(_whole(*LIGHT_SITE_AGAINST)).haplogroup == "B2e"


def test_a_rule_in_force_leaves_other_input_on_evehaps_rule(unpatched):
    plain = _classifier().classify(_shallow_reads(*LIGHT_SITE_AGAINST)).haplogroup
    depth_candidate.install("A")
    assert _classifier().classify(_shallow_reads(*LIGHT_SITE_AGAINST)).haplogroup == plain


def test_shallow_reads_would_move_under_the_rule_if_it_applied(unpatched):
    """Guards the test above: the rule is refused by the depth floor, not by the sample."""
    depth_candidate.install("record")
    _classifier().classify(_shallow_reads(*LIGHT_SITE_AGAINST))
    calls = depth_candidate.take_traces()["s"].calls
    assert calls["A"].call != calls["current"].call


# depth_run


@pytest.fixture(scope="module")
def job_rows() -> Iterator[list[dict]]:
    """A complete cell and a sparse one, two nodes each, on the rCRS tree."""
    batch = Batch("rcrs", (("a_fasta", "B2e"), ("a_fasta", "A5a1b"), ("c_hvs1", "B2e")))
    yield run_job(batch)
    depth_candidate.uninstall()


@pytest.mark.slow
def test_a_job_gives_a_row_per_sample_and_candidate(job_rows):
    assert len(job_rows) == 3 * len(RULES)


@pytest.mark.slow
def test_a_jobs_rows_have_the_columns_of_the_calls_file(job_rows):
    assert tuple(job_rows[0]) == COLUMNS


@pytest.mark.slow
def test_a_complete_cell_is_marked_complete(job_rows):
    assert {row["complete"] for row in job_rows if row["cell"] == "a_fasta"} == {"yes"}


@pytest.mark.slow
def test_a_sparse_cell_is_not_marked_complete(job_rows):
    assert {row["complete"] for row in job_rows if row["cell"] == "c_hvs1"} == {"no"}


@pytest.mark.slow
def test_every_candidate_calls_an_error_free_complete_sample_exactly(job_rows):
    complete = [row for row in job_rows if row["cell"] == "a_fasta"]
    assert {row["outcome"] for row in complete} == {"exact"}


@pytest.mark.slow
def test_a_sample_that_is_not_complete_keeps_evehaps_call_under_every_candidate(job_rows):
    sparse = [row for row in job_rows if row["cell"] == "c_hvs1"]
    assert {row["call"] for row in sparse} == {sparse[0]["evehap"]}


def _traced(complete: bool) -> list[dict]:
    """The rows of a B2e sample eveHap calls B2, where ``A`` alone would call B2e."""
    calls = {name: Call("B2", "medium") for name in RULES} | {"A": Call("B2e", "high")}
    trace = Trace("s0000", complete, 0.9999, None, calls)
    return sample_rows(SimRow("rcrs", "b1_hot", "B2e", "B2", "medium", "ancestor"), trace)


def _of(rows: list[dict], candidate: str) -> dict:
    return next(row for row in rows if row["candidate"] == candidate)


def test_a_candidates_call_is_applied_to_a_complete_sample():
    assert _of(_traced(True), "A")["call"] == "B2e"


def test_a_candidates_call_is_not_applied_to_a_sample_that_is_not_complete():
    assert _of(_traced(False), "A")["call"] == "B2"


def test_the_candidates_own_walk_is_kept_beside_the_applied_call():
    assert _of(_traced(False), "A")["raw_call"] == "B2e"


def test_an_applied_call_is_scored_against_the_truth():
    row = _of(_traced(True), "current")
    assert (row["outcome"], row["steps"]) == ("ancestor", "1")


def test_a_sample_with_no_trace_has_evehaps_row_under_every_candidate():
    rows = sample_rows(SimRow("rcrs", "c_n2", "B2e", "NA", "", "NA"), None)
    assert {(row["call"], row["raw_call"], row["complete"]) for row in rows} == {("NA", "NA", "no")}


def test_own_rows_differing_from_a_baseline_are_counted():
    own = [SimRow("rcrs", "a_fasta", "B2e", "B2e", "high", "exact")]
    baseline = [SimRow("rcrs", "a_fasta", "B2e", "B2", "medium", "ancestor")]
    assert differing(own, baseline) == (1, 1)


def test_a_sample_in_only_one_of_the_runs_differs():
    own = [SimRow("rcrs", "a_fasta", "B2e", "B2e", "high", "exact")]
    assert differing(own, []) == (1, 1)


def test_the_same_rows_do_not_differ():
    own = [SimRow("rcrs", "a_fasta", "B2e", "B2e", "high", "exact")]
    assert differing(own, list(own)) == (1, 0)


# depth_report


def _row(candidate: str, call: str, outcome: str, steps: int, sample: dict) -> dict:
    row = {
        "tree": "rcrs",
        "cell": "b1_hot",
        "node": "B2e",
        "complete": "yes",
        "coverage": "0.9999",
        "depth": "",
        "evehap": "",
        "evehap_quality": "medium",
        "evehap_outcome": "",
        "candidate": candidate,
        "call": call,
        "quality": "high",
        "outcome": outcome,
        "steps": str(steps),
        "raw_call": call,
        "raw_quality": "high",
        "raw_outcome": outcome,
        "raw_steps": str(steps),
    }
    return row | sample


def _sample(current: tuple[str, str, int], a: tuple[str, str, int], **sample: str) -> list[dict]:
    """The rows of one sample under ``current`` and ``A``; eveHap's call is ``current``'s."""
    sample = {"evehap": current[0], **sample}
    return [_row("current", *current, sample), _row("A", *a, sample)]


RECORDED = [
    *_sample(("B2", "ancestor", 1), ("B2e", "exact", 0)),
    *_sample(("B4", "ancestor", 4), ("B2e", "wrong lineage", 0), node="B2h"),
    *_sample(("B2e", "exact", 0), ("B2e", "exact", 0), cell="c_hvs1", complete="no"),
]


def test_the_tally_counts_a_candidates_exact_calls_on_complete_input():
    assert depth_report.tally(RECORDED)[("A", "rcrs", "complete")]["exact"] == 1


def test_the_tally_counts_ancestors_by_steps():
    counts = depth_report.tally(RECORDED)[("current", "rcrs", "complete")]
    assert (counts["anc1"], counts["anc2"], counts["anc3"], counts["anc4+"]) == (1, 0, 0, 1)


def test_the_tally_counts_wrong_calls_labelled_high():
    assert depth_report.tally(RECORDED)[("A", "rcrs", "complete")]["wrong_high"] == 1


def test_the_tally_keeps_other_input_apart():
    assert depth_report.tally(RECORDED)[("A", "rcrs", "other")]["n"] == 1


def test_the_tally_sums_both_trees():
    assert depth_report.tally(RECORDED)[("A", "both", "all")]["n"] == 3


def test_moves_are_counted_by_direction_against_current():
    assert depth_report.moves(RECORDED)[("A", "rcrs", "complete")] == {
        ("ancestor", "exact"): 1,
        ("ancestor", "wrong lineage"): 1,
    }


def test_a_candidate_that_moves_nothing_has_no_moves():
    assert ("current", "rcrs", "complete") not in depth_report.moves(RECORDED)


def test_the_control_counts_rows_where_current_is_not_evehaps_call():
    off = {"node": "B2i", "evehap": "B2"}
    broken = [*RECORDED, _row("current", "B", "ancestor", 9, off)]
    assert depth_report.control(broken) == (4, 1)


def test_the_cell_split_counts_complete_samples_per_cell():
    assert depth_report.cell_split(RECORDED) == {
        ("rcrs", "b1_hot"): (2, 2),
        ("rcrs", "c_hvs1"): (0, 1),
    }


def test_the_report_names_every_candidate():
    text = depth_report.render(RECORDED, {})
    assert [name for name in RULES if f"\n{name} " not in text] == []


# depth_hg3


def test_hg3_counts_each_candidates_relation_to_haplogrep():
    calls = {"s1": {"current": "B2", "A": "B2e"}, "s2": {"current": "B2e", "A": "A5a"}}
    expected = {"s1": "B2e", "s2": "B2e"}
    counts = depth_hg3.relations(calls, expected, "rcrs")
    assert (dict(counts["current"]), dict(counts["A"])) == (
        {"ancestor": 1, "exact": 1},
        {"exact": 1, "other": 1},
    )


@pytest.mark.slow
def test_hg3_before_matches_the_committed_result_on_the_golden_set(unpatched):
    """The 1000 Genomes golden records (public, committed) against the committed
    Haplogrep 3 calls: ``before`` has the relations ``validation`` recorded for them. The
    committed result (``validation/results/1kg-phase3``, at 20131fb) is of eveHap before
    TASKS.md A42; when it is re-run, this is ``current``'s test again."""
    stored = json.loads((PHASE3 / "fasta.rcrs.json").read_text())["samples"]
    expected = depth_hg3.read_haplogrep(PHASE3 / "haplogrep3.fasta.rcrs.txt")
    calls = depth_hg3.classify(GOLDEN_FASTA, "rcrs")
    recorded = {s["sample_id"]: s["outcome"] for s in stored if s["sample_id"] in calls}
    found = depth_hg3.outcomes(calls, expected, "rcrs")["before"]
    assert found == recorded
