"""A mitoLeaf tree's derived weights apply only above a read-depth floor (TASKS.md A35).

A sample read from BAM or CRAM reads whose mean depth is below 5 is scored with every
mutation weighing the same, as before the derived weights; every other sample is scored with
them. The tree, the sample and both hand-worked scores are those of
``tests/test_core/test_derived_weights.py``: with the derived weights the sample is Ad at
0.9379, and with every mutation weighing the same it is ``A+@16111`` at 0.9118. Here the same
sample is given as reads of a stated depth.
"""

from __future__ import annotations

import hashlib
import json
import pickle
import re
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.classifier import WEIGHTS_MIN_READ_DEPTH, Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import READS_FORMAT, VCF_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.weights import load_mutation_weights
from evehap.output.result import HaplogroupResult
from evehap.resources import TREE_TYPES
from tests.test_core.test_derived_weights import SAMPLE, TABLE, TREE
from tests.truth.bam_writer import write_bam
from tests.truth.haplotype import Haplotype

UNWEIGHTED = "UNWEIGHTED_LOW_DEPTH"
#: The hand-worked scores of SAMPLE, 0.9379 and 0.9118, to the three decimals a result keeps
WEIGHTED_SCORE, UNWEIGHTED_SCORE = 0.938, 0.912


def _tree(tmp_path: Path) -> Phylotree:
    path = tmp_path / "tree.json"
    path.write_text(json.dumps(TREE))
    return Phylotree.load(str(path))


def _profile(depths: dict[int, float], source: str = READS_FORMAT) -> AlleleProfile:
    """SAMPLE observed at every position, read ``depths[position]`` times (default 5)."""
    reference = rcrs_sequence()
    carried = {int(poly[:-1]): poly[-1] for poly in SAMPLE}
    profile = AlleleProfile("s1", source)
    for position in range(1, len(reference) + 1):
        base = carried.get(position, reference[position - 1])
        depth = depths.get(position, 5)
        profile.add_observation(
            AlleleObservation(position, reference[position - 1], {base: 1.0}, depth=depth)
        )
    return profile


def _classify(
    tmp_path: Path, depths: dict[int, float], source: str = READS_FORMAT
) -> HaplogroupResult:
    classifier = Classifier(_tree(tmp_path), reference=rcrs_sequence())
    return classifier.classify(_profile(depths, source))


# --- the floor ------------------------------------------------------------------------------


def test_the_floor_is_five() -> None:
    assert WEIGHTS_MIN_READ_DEPTH == 5


def test_reads_just_below_the_floor_are_scored_unweighted(tmp_path: Path) -> None:
    """Every position read 5 times but one read 4 times: a mean depth just under 5."""
    assert _classify(tmp_path, {1: 4}).confidence == UNWEIGHTED_SCORE


def test_reads_just_below_the_floor_get_the_unweighted_call(tmp_path: Path) -> None:
    assert _classify(tmp_path, {1: 4}).haplogroup == "A+@16111"


def test_reads_just_below_the_floor_say_so(tmp_path: Path) -> None:
    assert UNWEIGHTED in _classify(tmp_path, {1: 4}).warnings


def test_reads_at_the_floor_are_scored_with_the_weights(tmp_path: Path) -> None:
    """A mean depth of exactly 5.0 is not below the floor."""
    assert _classify(tmp_path, {}).confidence == WEIGHTED_SCORE


def test_reads_at_the_floor_get_the_weighted_call(tmp_path: Path) -> None:
    assert _classify(tmp_path, {}).haplogroup == "Ad"


def test_reads_at_the_floor_carry_no_such_warning(tmp_path: Path) -> None:
    assert UNWEIGHTED not in _classify(tmp_path, {}).warnings


def test_reads_just_above_the_floor_are_scored_with_the_weights(tmp_path: Path) -> None:
    assert _classify(tmp_path, {1: 6}).confidence == WEIGHTED_SCORE


def test_a_vcf_with_low_depth_is_scored_with_the_weights(tmp_path: Path) -> None:
    """The floor is for reads: a VCF's DP does not switch the weights off."""
    assert _classify(tmp_path, {1: 4}, VCF_FORMAT).confidence == WEIGHTED_SCORE


def test_a_vcf_with_low_depth_carries_no_such_warning(tmp_path: Path) -> None:
    assert UNWEIGHTED not in _classify(tmp_path, {1: 4}, VCF_FORMAT).warnings


# --- what the floor leaves alone ----------------------------------------------------------------


def test_weights_given_are_used_at_any_depth(tmp_path: Path) -> None:
    """A weights file given in Python is neither the derived table nor none: reads below
    the floor are scored with it, and the row carries no warning."""
    weights = tmp_path / "weights.txt"
    weights.write_text("16111T\t1.0\n")
    path = tmp_path / "tree.json"
    path.write_text(json.dumps(TREE))
    tree = Phylotree.load(str(path), str(weights))
    result = Classifier(tree, reference=rcrs_sequence()).classify(_profile({1: 4}))
    assert UNWEIGHTED not in result.warnings


# The rsrs tree has a second weights file below the floor (TASKS.md A44,
# tests/test_core/test_rsrs_branch_weights.py); neither scorer of it is unweighted
@pytest.mark.parametrize("tree_type", ["rcrs", "rcrs17"])
def test_a_bundled_tree_has_no_unweighted_scorer(tree_type: str) -> None:
    config = TREE_TYPES[tree_type]
    classifier = Classifier(Phylotree.load(str(config["tree"])), reference=rcrs_sequence())
    assert classifier._low_depth is None


@pytest.mark.parametrize("tree_type", ["rcrs", "rcrs17"])
def test_a_bundled_tree_scores_low_depth_reads_with_its_file(tree_type: str) -> None:
    config = TREE_TYPES[tree_type]
    classifier = Classifier(Phylotree.load(str(config["tree"])), reference=rcrs_sequence())
    scorer = classifier._scorer_for(_profile({1: 4}))
    assert scorer.weights == load_mutation_weights(str(config["weights"]))


# --- one choice for a sample -------------------------------------------------------------------


def test_the_unweighted_scorer_has_no_weights(tmp_path: Path) -> None:
    classifier = Classifier(_tree(tmp_path), reference=rcrs_sequence())
    assert classifier._scorer_for(_profile({1: 4})).weights == {}


def _tree_positions(node: dict) -> set[int]:
    """Every position a poly of the hand-written tree names."""
    found = {int(number) for number in re.findall(r"\d+", node.get("HG") or "")}
    return found.union(*(_tree_positions(child) for child in node.get("children") or ()))


def _asked_of_each_scorer(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> dict[str, int]:
    """How often each scorer ranks the tree for one sample below the floor that has a
    minor haplotype to classify: every position read 4 times, but the tree's own positions
    12 times and three mixed sites 20 times (9540, 10398 and 10400, the minor allele in 35% of
    the reads). The
    sample's mean depth is below 5. Its minor haplotype is read from the positions at
    least 10 reads deep only, so its own mean depth is above 5."""
    classifier = Classifier(_tree(tmp_path), reference=rcrs_sequence())
    depths = dict.fromkeys(range(1, 16570), 4.0) | dict.fromkeys(_tree_positions(TREE), 12.0)
    profile = _profile(depths)
    reference = rcrs_sequence()
    for position, minor in ((9540, "C"), (10398, "G"), (10400, "T")):
        major = reference[position - 1]
        mixed = AlleleObservation(position, major, {major: 0.65, minor: 0.35}, depth=20)
        profile.add_heteroplasmic_site(mixed, [position])
    asked = {"weighted": 0, "unweighted": 0}
    unweighted = classifier._scorer_for(_profile({1: 4}))
    for name, scorer in (("weighted", classifier._scorer), ("unweighted", unweighted)):
        ranked = scorer.ranked  # what a classifier asks a scorer since R21

        def counted(*args, _name=name, _ranked=ranked, **kwargs):
            asked[_name] += 1
            return _ranked(*args, **kwargs)

        monkeypatch.setattr(scorer, "ranked", counted)
    result = classifier.classify(profile)
    assert result.minor_haplogroup is not None  # the minor haplotype was classified
    return asked


def test_a_shallow_samples_minor_haplotype_is_scored_unweighted(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The call and its minor haplotype: two rankings, both by the unweighted scorer."""
    assert _asked_of_each_scorer(tmp_path, monkeypatch)["unweighted"] == 2


def test_a_shallow_samples_minor_haplotype_never_asks_the_weights(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert _asked_of_each_scorer(tmp_path, monkeypatch)["weighted"] == 0


def test_a_pickled_classifier_still_chooses_by_sample(tmp_path: Path) -> None:
    """``--workers`` sends the classifier to each worker pickled."""
    classifier = pickle.loads(pickle.dumps(Classifier(_tree(tmp_path), reference=rcrs_sequence())))
    below, at = classifier.classify(_profile({1: 4})), classifier.classify(_profile({}))
    assert (UNWEIGHTED in below.warnings, UNWEIGHTED in at.warnings) == (True, False)


def test_the_two_scorers_share_the_trees_states(tmp_path: Path) -> None:
    """The unweighted scorer replays no node a second time: it reads the same cache."""
    classifier = Classifier(_tree(tmp_path), reference=rcrs_sequence())
    unweighted = classifier._scorer_for(_profile({1: 4}))
    assert unweighted._cache is classifier._scorer._cache


# --- what the run says, from BAM files ------------------------------------------------------------


def _bam(tmp_path: Path, name: str, depth: int) -> Path:
    substitutions = tuple(sorted((int(poly[:-1]), poly[-1]) for poly in SAMPLE))
    return write_bam(tmp_path / f"{name}.bam", Haplotype("s", substitutions, (), (), ()), depth)


def _rows(tmp_path: Path) -> dict[str, dict]:
    """A BAM of 4 reads a position and one of 10, classified in one run."""
    path = tmp_path / "tree.json"
    path.write_text(json.dumps(TREE))
    bams = [str(_bam(tmp_path, "shallow", 4)), str(_bam(tmp_path, "deep", 10))]
    args = ["classify", *bams, "--tree", str(path), "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args)
    return {row["sample_id"]: row for row in json.loads(result.stdout)}


def test_a_shallow_bam_row_records_no_weights(tmp_path: Path) -> None:
    assert _rows(tmp_path)["shallow"]["provenance"]["weights_sha256"] is None


def test_a_shallow_bam_row_carries_the_warning(tmp_path: Path) -> None:
    assert UNWEIGHTED in _rows(tmp_path)["shallow"]["warnings"]


def test_a_deep_bam_row_records_the_derived_table(tmp_path: Path) -> None:
    expected = hashlib.sha256(TABLE.encode()).hexdigest()
    assert _rows(tmp_path)["deep"]["provenance"]["weights_sha256"] == expected


def test_a_deep_bam_row_carries_no_such_warning(tmp_path: Path) -> None:
    assert UNWEIGHTED not in _rows(tmp_path)["deep"]["warnings"]


def test_a_deep_bam_is_called_with_the_weights(tmp_path: Path) -> None:
    assert _rows(tmp_path)["deep"]["haplogroup"] == "Ad"


def test_the_tree_line_claims_neither_for_the_whole_run(tmp_path: Path) -> None:
    path = tmp_path / "tree.json"
    path.write_text(json.dumps(TREE))
    result = CliRunner().invoke(
        main, ["classify", str(_bam(tmp_path, "deep", 10)), "--tree", str(path)]
    )
    said = "weighted by its own branch counts; reads below 5x mean depth are scored unweighted"
    assert said in result.stderr


# --- a row that was not scored (review of 2.0.0rc1) -------------------------------------------
# TOO_FEW_SITES is decided before any score is used, so no scoring was "unweighted": the row
# carries no UNWEIGHTED_LOW_DEPTH, and its weights_sha256 is the run's, the derived table's,
# as a TOO_FEW_SITES row on a bundled tree carries that tree's weights file's.

#: The first positions of the genome: fewer than MIN_INFORMATIVE_SITES of TREE's sites
FEW = 300


def _few_positions(depth: int) -> AlleleProfile:
    """SAMPLE as reads of ``depth``, observed at the first FEW positions only."""
    full = _profile(dict.fromkeys(range(1, FEW + 1), depth))
    profile = AlleleProfile("s1", READS_FORMAT)
    for position in range(1, FEW + 1):
        profile.add_observation(full.observations[position])
    return profile


def _unscored(tmp_path: Path, depth: int = 1) -> HaplogroupResult:
    classifier = Classifier(_tree(tmp_path), reference=rcrs_sequence())
    return classifier.classify(_few_positions(depth))


def test_shallow_reads_at_few_positions_are_too_few_sites(tmp_path: Path) -> None:
    assert "TOO_FEW_SITES" in _unscored(tmp_path).warnings


def test_a_row_with_too_few_sites_is_not_called_unweighted(tmp_path: Path) -> None:
    assert UNWEIGHTED not in _unscored(tmp_path).warnings


def test_reads_showing_nothing_are_not_called_unweighted(tmp_path: Path) -> None:
    classifier = Classifier(_tree(tmp_path), reference=rcrs_sequence())
    assert UNWEIGHTED not in classifier.classify(AlleleProfile("s1", READS_FORMAT)).warnings


def _few_reads_bam(tmp_path: Path) -> Path:
    """The reads of a 1x BAM of SAMPLE that start in the first FEW positions."""
    whole = _bam(tmp_path, "whole", 1)
    few = tmp_path / "few.bam"
    with pysam.AlignmentFile(str(whole)) as source:
        with pysam.AlignmentFile(str(few), "wb", header=source.header) as out:
            for read in source:
                if read.reference_start < FEW:
                    out.write(read)
    pysam.index(str(few))
    return few


def _few_reads_row(tmp_path: Path) -> dict:
    path = tmp_path / "tree.json"
    path.write_text(json.dumps(TREE))
    args = ["classify", str(_few_reads_bam(tmp_path)), "--tree", str(path), "-q"]
    result = CliRunner().invoke(main, [*args, "--output-format", "json"])
    rows: list[dict] = json.loads(result.stdout)
    return rows[0]


def test_a_bam_of_few_reads_is_too_few_sites(tmp_path: Path) -> None:
    assert "TOO_FEW_SITES" in _few_reads_row(tmp_path)["warnings"]


def test_a_bam_row_with_too_few_sites_carries_no_such_warning(tmp_path: Path) -> None:
    assert UNWEIGHTED not in _few_reads_row(tmp_path)["warnings"]


def test_a_bam_row_with_too_few_sites_records_the_runs_weights(tmp_path: Path) -> None:
    expected = hashlib.sha256(TABLE.encode()).hexdigest()
    assert _few_reads_row(tmp_path)["provenance"]["weights_sha256"] == expected
