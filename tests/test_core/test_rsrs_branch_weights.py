"""On the ``rsrs`` tree a state the tree returns to weighs what its branch count gives,
but for reads below the depth floor (TASKS.md A44, owner ruling R-312 of 2027-01-01).

Expected values come from three sources that are not the shipped file: the counts and
weights of the eight states, worked by hand in ``docs/design/rsrs-weights.md`` and counted
here again from the truth simulator's own replay of the tree (``tests.truth.haplotype``,
which shares no code with eveHap's); the hand checks of the measurement
(``validation/results/a44/README.md``: a sample that lacks H1's one site and has 16311C
is H, and one with H82's 16220G and 195C is H82); and, for reads below the floor, the
calls of the commit before this change (``3545be0``), which the floor keeps.
"""

from __future__ import annotations

import dataclasses
import hashlib
import importlib.util
import json
import math
import pickle
from collections import Counter
from collections.abc import Callable
from functools import cache
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import main
from evehap.core.classifier import WEIGHTS_MIN_READ_DEPTH, Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import READS_FORMAT, VCF_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.weights import load_mutation_weights, low_depth_weights_path
from evehap.output.result import HaplogroupResult
from evehap.resources import PHYLOTREE_DIR, RCRS_FASTA, TREE_TYPES
from tests.reference_fastas import write_fasta
from tests.truth.bam_writer import write_bam
from tests.truth.haplotype import Haplotype, all_haplotypes, haplotype
from tests.truth.tree import load_tree

# Loaded by path: scripts/ is not a package, and mypy reads it as top-level modules
_SPEC = importlib.util.spec_from_file_location(
    "make_rsrs_weights", Path(__file__).parents[2] / "scripts" / "make_rsrs_weights.py"
)
assert _SPEC is not None and _SPEC.loader is not None
make_rsrs_weights = importlib.util.module_from_spec(_SPEC)
_SPEC.loader.exec_module(make_rsrs_weights)

LOW_DEPTH = "LOW_DEPTH_WEIGHTS"
#: Haplogrep's file, byte-identical to upstream (``evehap/data/NOTICE``)
HAPLOGREP = PHYLOTREE_DIR / "weights-rsrs.txt"
HAPLOGREP_SHA256 = "c58538f6cb76cf5359833336c46f7a973cb8600ee5eaf185fe016bf742686164"
#: The file made from it, and the sha256 of the candidate the measurement chose ("narrow")
BRANCH_COUNTS = PHYLOTREE_DIR / "weights-rsrs-branch-counts.txt"
BRANCH_COUNTS_SHA256 = "4bfe3fc781679b566aebfd69bec7c8f3627ed51f715b8709dd1c7620092af0ce"
#: The most repeated poly of Haplogrep's file, ``152T!``: its scale
FILE_SCALE = 196
#: Each state the change re-weighs: the branches on which the tree reaches it, and its new
#: weight, ``10 - 9 ln(n) / ln(196)`` worked by hand: 138 gives 1.5986, 113 gives 1.9394,
#: 110 gives 1.9853, 49 gives 3.3639, 20 gives 4.8918, 10 gives 6.0737, 4 gives 7.6361
CHANGED = {
    "16311C": (138, 1.6),
    "195C": (113, 1.9),
    "16189C": (110, 2.0),
    "16278T": (49, 3.4),
    "10398G": (20, 4.9),
    "182T": (10, 6.1),
    "13650T": (4, 7.6),
    "103A": (4, 7.6),
}
#: What the same states weigh in Haplogrep's file
BEFORE = {
    "16311C": 8.8,
    "195C": 8.8,
    "16189C": 8.8,
    "16278T": 8.1,
    "10398G": 10.0,
    "182T": 10.0,
    "13650T": 10.0,
    "103A": 8.1,
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _lines(path: Path) -> dict[str, str]:
    return {line.split("\t")[0]: line for line in path.read_text().splitlines()}


# --- the file ---------------------------------------------------------------------------------


def test_haplogreps_file_is_unchanged() -> None:
    assert _sha256(HAPLOGREP) == HAPLOGREP_SHA256


def test_the_shipped_file_is_the_measured_candidate() -> None:
    assert _sha256(BRANCH_COUNTS) == BRANCH_COUNTS_SHA256


def test_the_generator_makes_the_shipped_file(tmp_path: Path) -> None:
    made = make_rsrs_weights.write_weights(tmp_path / "made.txt")
    assert made.read_bytes() == BRANCH_COUNTS.read_bytes()


def test_the_generator_check_passes_on_the_shipped_file() -> None:
    assert make_rsrs_weights.main(["--check"]) == 0


def test_the_generator_check_fails_on_another_file(tmp_path: Path) -> None:
    other = tmp_path / "other.txt"
    other.write_bytes(HAPLOGREP.read_bytes())
    assert make_rsrs_weights.main(["--check", "--output", str(other)]) == 1


def test_the_rsrs_tree_type_names_the_new_file() -> None:
    assert Path(TREE_TYPES["rsrs"]["weights"]) == BRANCH_COUNTS


def test_only_the_eight_lines_differ_from_haplogreps() -> None:
    before, after = _lines(HAPLOGREP), _lines(BRANCH_COUNTS)
    assert {key for key in before if before[key] != after.get(key)} == set(CHANGED)


def test_no_line_is_added_or_dropped() -> None:
    assert list(_lines(BRANCH_COUNTS)) == list(_lines(HAPLOGREP))


@pytest.mark.parametrize("state", sorted(CHANGED))
def test_a_changed_line_carries_the_new_weight_in_every_column(state: str) -> None:
    weight = f"{CHANGED[state][1]:.1f}"
    assert _lines(BRANCH_COUNTS)[state] == "\t".join([state, *[weight] * 5])


@pytest.mark.parametrize("state", sorted(CHANGED))
def test_haplogreps_file_gave_the_state_a_rare_changes_weight(state: str) -> None:
    assert load_mutation_weights(str(HAPLOGREP))[state] == BEFORE[state]


def _by_hand(count: int) -> float:
    """``10 - 9 ln(n) / ln(196)`` to one decimal; none of the eight is near a half."""
    return round(10 - 9 * math.log(count) / math.log(FILE_SCALE), 1)


@pytest.mark.parametrize("state", sorted(CHANGED))
def test_the_new_weight_is_the_rule_at_the_branch_count(state: str) -> None:
    count, weight = CHANGED[state]
    assert _by_hand(count) == weight


@cache
def _branches_reaching() -> Counter[str]:
    """For each substitution state, the nodes of the ``rsrs`` tree whose sequence has it
    while their parent's has not, the root counting for each state in which it differs
    from the rCRS: counted from the truth simulator's replay and the XML's nesting."""
    tree = load_tree("rsrs")
    sequences = {name: dict(hap.substitutions) for name, hap in all_haplotypes("rsrs").items()}
    reached: Counter[str] = Counter()
    for name, own in sequences.items():
        parent = tree.nodes[name].parent
        above = sequences[parent] if parent is not None else {}
        for position, base in own.items():
            if above.get(position) != base:
                reached[f"{position}{base}"] += 1
    return reached


@pytest.mark.parametrize("state", sorted(CHANGED))
def test_the_tree_reaches_the_state_on_that_many_branches(state: str) -> None:
    assert _branches_reaching()[state] == CHANGED[state][0]


# --- which sample gets which file -------------------------------------------------------------


def test_haplogreps_file_stands_in_below_the_floor() -> None:
    assert low_depth_weights_path(str(BRANCH_COUNTS)) == str(HAPLOGREP)


@pytest.mark.parametrize("tree_type", ["rcrs", "rcrs17"])
def test_another_bundled_trees_weights_have_no_stand_in(tree_type: str) -> None:
    assert low_depth_weights_path(str(TREE_TYPES[tree_type]["weights"])) is None


def test_a_copy_of_the_new_file_elsewhere_has_no_stand_in(tmp_path: Path) -> None:
    copy = tmp_path / BRANCH_COUNTS.name
    copy.write_bytes(BRANCH_COUNTS.read_bytes())
    assert low_depth_weights_path(str(copy)) is None


@cache
def _classifier(tree_type: str = "rsrs") -> Classifier:
    tree = Phylotree.load(str(TREE_TYPES[tree_type]["tree"]))
    return Classifier(tree, reference=rcrs_sequence())


@pytest.mark.parametrize("tree_type", ["rcrs", "rcrs17"])
def test_another_bundled_tree_has_one_scorer(tree_type: str) -> None:
    assert _classifier(tree_type)._low_depth is None


def test_the_rsrs_tree_is_scored_with_the_new_file() -> None:
    assert _classifier()._scorer.weights == load_mutation_weights(str(BRANCH_COUNTS))


def test_the_rsrs_trees_low_depth_scorer_read_haplogreps_file() -> None:
    low = _classifier()._low_depth
    assert low is not None and low.weights == load_mutation_weights(str(HAPLOGREP))


def test_haplogreps_file_given_in_python_is_used_at_any_depth() -> None:
    tree = Phylotree.load(str(TREE_TYPES["rsrs"]["tree"]), str(HAPLOGREP))
    assert Classifier(tree, reference=rcrs_sequence())._low_depth is None


def _made(node: str, position: int, base: str) -> Haplotype:
    """``node`` of the ``rsrs`` tree as the truth simulator replays it, with ``base`` at
    ``position``."""
    hap = haplotype("rsrs", node)
    substitutions = {**dict(hap.substitutions), position: base}
    return dataclasses.replace(hap, node="s", substitutions=tuple(sorted(substitutions.items())))


#: Hand check 1 (HG01747, NA12286): H's sequence with 16311C lacks 3010A, H1's only site,
#: so it is H; Haplogrep's file made it ``H1+16311T!``, a node under H1, on 16311C alone
#: (8.8 for it against 5.4 for the missing 3010A; now 1.6 against 5.4)
H_16311C = ("H", 16311, "C")
#: Hand check 7 (NA20538): H82's sequence (16220G, reached on 2 branches, 8.8) with 195C
#: (``H+195!``): the two tied at 8.8 each and the call was their parent, H; 195C now
#: weighs 1.9 and H82 wins
H82_195C = ("H82", 195, "C")
CASES = {
    "H with 16311C": (H_16311C, "H1+16311T!", "H"),
    "H82 with 195C": (H82_195C, "H", "H82"),
}
#: Each case as (the made sample, the call of ``3545be0``, the call the hand check supports)
CASE = pytest.mark.parametrize("case", sorted(CASES))


def _profile(case: str, depth: float | None, source: str) -> AlleleProfile:
    """The case's sample observed at every position, ``depth`` times where one is given."""
    carried = dict(_made(*CASES[case][0]).substitutions)
    reference = rcrs_sequence()
    profile = AlleleProfile("s", source)
    for position in range(1, len(reference) + 1):
        base = carried.get(position, reference[position - 1])
        if base not in "ACGT":
            continue
        profile.add_observation(
            AlleleObservation(position, reference[position - 1], {base: 1.0}, depth=depth)
        )
    return profile


def _reads(case: str, depth: float) -> HaplogroupResult:
    return _classifier().classify(_profile(case, depth, READS_FORMAT))


def test_the_floor_is_the_mitoleaf_weights_floor() -> None:
    assert WEIGHTS_MIN_READ_DEPTH == 5


@CASE
def test_a_complete_sequence_gets_the_hand_checked_call(case: str, tmp_path: Path) -> None:
    fasta = write_fasta(tmp_path / "s.fasta", ("s", _made(*CASES[case][0]).sequence()))
    profile = FASTAAdapter(str(RCRS_FASTA)).extract_profile(str(fasta))
    assert _classifier().classify(profile).haplogroup == CASES[case][2]


@CASE
def test_a_vcf_with_low_depth_gets_the_hand_checked_call(case: str) -> None:
    """The floor is for reads: a VCF's DP does not choose the file."""
    result = _classifier().classify(_profile(case, 2, VCF_FORMAT))
    assert result.haplogroup == CASES[case][2]


@CASE
def test_a_vcf_with_low_depth_carries_no_warning(case: str) -> None:
    assert LOW_DEPTH not in _classifier().classify(_profile(case, 2, VCF_FORMAT)).warnings


@CASE
def test_reads_below_the_floor_keep_the_call_they_had(case: str) -> None:
    assert _reads(case, 4.9).haplogroup == CASES[case][1]


@CASE
def test_reads_below_the_floor_say_so(case: str) -> None:
    assert LOW_DEPTH in _reads(case, 4.9).warnings


@CASE
def test_reads_at_the_floor_get_the_hand_checked_call(case: str) -> None:
    assert _reads(case, 5).haplogroup == CASES[case][2]


@CASE
def test_reads_at_the_floor_carry_no_warning(case: str) -> None:
    assert LOW_DEPTH not in _reads(case, 5).warnings


@CASE
def test_deep_reads_get_the_hand_checked_call(case: str) -> None:
    assert _reads(case, 30).haplogroup == CASES[case][2]


def test_reads_showing_nothing_carry_no_warning() -> None:
    assert LOW_DEPTH not in _classifier().classify(AlleleProfile("s", READS_FORMAT)).warnings


#: The first positions of the genome: fewer than MIN_INFORMATIVE_SITES of the tree's sites
FEW = 60


def test_shallow_reads_at_too_few_sites_carry_no_warning() -> None:
    whole = _profile("H with 16311C", 1, READS_FORMAT)
    few = AlleleProfile("s", READS_FORMAT)
    for position in range(1, FEW + 1):
        few.add_observation(whole.observations[position])
    result = _classifier().classify(few)
    assert (LOW_DEPTH in result.warnings, "TOO_FEW_SITES" in result.warnings) == (False, True)


def test_a_pickled_classifier_keeps_both_files() -> None:
    # The classifier's own pickle, as a worker receives it before any sample
    # (evehap.workers)
    tree = Phylotree.load(str(TREE_TYPES["rsrs"]["tree"]))
    copy = pickle.loads(pickle.dumps(Classifier(tree, reference=rcrs_sequence())))
    assert copy.classify(_profile("H with 16311C", 2, READS_FORMAT)).haplogroup == "H1+16311T!"


@pytest.mark.parametrize("tree_type", ["rcrs", "rcrs17"])
def test_another_bundled_tree_never_warns(tree_type: str) -> None:
    result = _classifier(tree_type).classify(_profile("H with 16311C", 2, READS_FORMAT))
    assert LOW_DEPTH not in result.warnings


# --- the rows ---------------------------------------------------------------------------------


Rows = Callable[..., dict[str, dict]]


@pytest.fixture(scope="module")
def rows(tmp_path_factory: pytest.TempPathFactory) -> Rows:
    """By tree type (default ``rsrs``), the rows of one run: the first case as a FASTA, a
    BAM of 2 reads a position and one of 10. Each run is made once."""
    made: dict[str, dict[str, dict]] = {}

    def of(tree_type: str = "rsrs") -> dict[str, dict]:
        if tree_type not in made:
            tmp_path = tmp_path_factory.mktemp(tree_type)
            hap = _made(*H_16311C)
            inputs = [
                str(write_fasta(tmp_path / "whole.fasta", ("whole", hap.sequence()))),
                str(write_bam(tmp_path / "shallow.bam", hap, 2)),
                str(write_bam(tmp_path / "deep.bam", hap, 10)),
            ]
            args = ["classify", *inputs, "-q", "--output-format", "json", "--tree-type", tree_type]
            result = CliRunner().invoke(main, args)
            made[tree_type] = {row["sample_id"]: row for row in json.loads(result.stdout)}
        return made[tree_type]

    return of


ROWS = pytest.mark.parametrize(
    ("sample", "call", "sha256", "warned"),
    [
        ("whole", "H", BRANCH_COUNTS_SHA256, False),
        ("shallow", "H1+16311T!", HAPLOGREP_SHA256, True),
        ("deep", "H", BRANCH_COUNTS_SHA256, False),
    ],
)


@ROWS
def test_a_row_has_its_files_call(
    sample: str, call: str, sha256: str, warned: bool, rows: Rows
) -> None:
    assert rows()[sample]["haplogroup"] == call


@ROWS
def test_a_row_records_the_file_that_scored_it(
    sample: str, call: str, sha256: str, warned: bool, rows: Rows
) -> None:
    assert rows()[sample]["provenance"]["weights_sha256"] == sha256


@ROWS
def test_a_row_says_when_it_kept_haplogreps_file(
    sample: str, call: str, sha256: str, warned: bool, rows: Rows
) -> None:
    assert (LOW_DEPTH in rows()[sample]["warnings"]) is warned


@pytest.mark.parametrize("tree_type", ["rcrs", "rcrs17"])
def test_another_tree_types_shallow_row_carries_no_warning(tree_type: str, rows: Rows) -> None:
    assert LOW_DEPTH not in rows(tree_type)["shallow"]["warnings"]


def test_the_tree_line_names_the_floor(tmp_path: Path) -> None:
    fasta = write_fasta(tmp_path / "s.fasta", ("s", _made(*H_16311C).sequence()))
    result = CliRunner().invoke(main, ["classify", str(fasta), "--tree-type", "rsrs"])
    assert "reads below 5x mean depth are scored with Haplogrep's weights" in result.stderr


def test_another_tree_types_line_names_no_floor(tmp_path: Path) -> None:
    fasta = write_fasta(tmp_path / "s.fasta", ("s", _made(*H_16311C).sequence()))
    result = CliRunner().invoke(main, ["classify", str(fasta), "--tree-type", "rcrs"])
    assert "reads below" not in result.stderr
