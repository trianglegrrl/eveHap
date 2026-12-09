"""``python -m validation.rescore`` scores a results file again without running eveHap.

It reads each row's call and expected haplogroup, scores them with the current scorer on the
same tree (the tree's sha256 must match the one recorded), and records the re-scoring beside
the original provenance.
"""

import json
from pathlib import Path

import pytest

from tests.external_data import EVEHAP_ROOT
from tests.subtrees import write_subtree
from tests.validation_source import commit_outside_git
from validation.rescore import main as rescore
from validation.run_validation import main as run

pytestmark = pytest.mark.usefixtures(commit_outside_git.__name__)

HSD = EVEHAP_ROOT / "tests" / "fixtures" / "synthetic_samples.hsd"


@pytest.fixture
def results(tmp_path: Path) -> Path:
    expected = tmp_path / "expected.tsv"
    expected.write_text("SampleID\tHaplogroup\nEurope01\tHV+73\nAfrica01\tHV+73\n")
    output = tmp_path / "results.json"
    args = [str(HSD), "--expected", str(expected), "--expected-source", "t", "-o", str(output)]
    assert run(args) == 0
    return output


def test_a_results_file_is_scored_again(results: Path, tmp_path: Path) -> None:
    old = json.loads(results.read_text())
    for sample in old["samples"]:
        sample["outcome"] = "other"  # as an older scorer might have left it
    old["summary"] = {}
    results.write_text(json.dumps(old))
    output = tmp_path / "rescored.json"
    assert rescore([str(results), "--tree-type", "rcrs", "-o", str(output)]) == 0
    new = json.loads(output.read_text())
    assert {s["sample_id"]: s["outcome"] for s in new["samples"]} == {
        "Africa01": "exact",
        "Europe01": "ancestor",
    }
    assert new["summary"]["outcomes"]["exact"]["count"] == 1
    assert new["provenance"]["tree"] == old["provenance"]["tree"]
    rescored = new["provenance"]["rescored"]
    assert rescored["scoring_root"] == "mt-MRCA"
    assert rescored["arguments"] == [str(results), "--tree-type", "rcrs", "-o", str(output)]
    assert rescored["source_commit"]


def test_a_different_tree_is_refused(results: Path, tmp_path: Path) -> None:
    with pytest.raises(SystemExit, match="sha256"):
        rescore([str(results), "--tree-type", "rsrs", "-o", str(tmp_path / "r.json")])


def test_recorded_calls_are_scored_against_another_expected_file(
    results: Path, tmp_path: Path
) -> None:
    """Classify once, score against each reference: the calls are reused, not re-run."""
    other = tmp_path / "other.tsv"
    other.write_text("SampleID\tHaplogroup\nAfrica01\tHV\nEurope01\tU\n")
    output = tmp_path / "rescored.json"
    args = [str(results), "--tree-type", "rcrs", "-o", str(output)]
    assert rescore([*args, "--expected", str(other), "--expected-source", "other"]) == 0
    new = json.loads(output.read_text())
    assert {s["sample_id"]: (s["expected"], s["outcome"]) for s in new["samples"]} == {
        "Africa01": ("HV", "descendant"),
        "Europe01": ("U", "other"),
    }
    assert new["provenance"]["expected"]["source"] == "other"
    assert new["provenance"]["rescored"]["original_expected"]["source"] == "t"


def test_a_sample_whose_call_was_not_recorded_is_refused(results: Path, tmp_path: Path) -> None:
    other = tmp_path / "other.tsv"
    other.write_text("SampleID\tHaplogroup\nAsia01\tHV\n")  # classified, but not kept
    args = [str(results), "--tree-type", "rcrs", "-o", str(tmp_path / "r.json")]
    with pytest.raises(SystemExit, match="Asia01"):
        rescore([*args, "--expected", str(other), "--expected-source", "other"])


def test_a_tree_run_with_root_is_rescored_from_the_root_recorded(tmp_path: Path) -> None:
    tree = write_subtree("rcrs", "P", tmp_path / "sub.xml")
    expected = tmp_path / "expected.tsv"
    expected.write_text("SampleID\tHaplogroup\nEurope01\tP\n")
    results = tmp_path / "results.json"
    args = [str(HSD), "--expected", str(expected), "--expected-source", "t", "-o", str(results)]
    assert run([*args, "--tree", str(tree), "--root", "rcrs"]) == 0
    output = tmp_path / "rescored.json"
    argv = [str(results), "--tree-type", "rcrs", "--tree", str(tree), "-o", str(output)]
    assert rescore(argv) == 0
