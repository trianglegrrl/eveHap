"""``evehap classify --tree TREE --weights PATH`` scores a tree with its own weights file
(TASKS.md H12, ``docs/design/tree-own-weights.md``).

The tree, its weights and the samples are written by hand (``tests/fixtures/own_weights``,
whose README works the sample ``between`` out: ``P2`` at 0.881 with every mutation weighing
the same, ``P1`` at 0.968 with the tree's weights). The Haplogrep 3 package is the bundled
Build 17 rCRS tree and weights, its ``tree.xml`` and ``weights.txt`` byte for byte (MIT,
``evehap/data/NOTICE``), copied out of the package directory so that eveHap reads it as any
tree file: scored with its own weights it must give the rows of ``--tree-type rcrs17``.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import warnings
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

import evehap
from evehap.cli import main
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import READS_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer_engines import comparing
from evehap.resources import TREE_TYPES
from tests.workers_inputs import run_command

FIXTURES = Path(__file__).resolve().parent / "fixtures"
MADE = FIXTURES / "own_weights"
TREE, WEIGHTS, SAMPLES = MADE / "tree.xml", MADE / "weights.txt", MADE / "samples.hsd"
WEIGHTS_SHA256 = hashlib.sha256(WEIGHTS.read_bytes()).hexdigest()
LEAF = FIXTURES / "mitoleaf" / "tree-fragment.json"
SYNTHETIC = FIXTURES / "synthetic_samples.hsd"
#: The polys of ``between`` (the fixture's README)
BETWEEN = ("73G", "263G", "750G", "1438G", "2706G", "7028T", "11719A", "14766T") + (
    "8701G",
    "12705T",
    "489C",
    "10398G",
    "10400T",
)
OTHER_TREES_WEIGHTS = "is scored with the weights of --tree-type"


def _run(*args: str, samples: Path = SAMPLES, quiet: bool = True) -> Result:
    command = ["classify", str(samples), "--output-format", "json", *args]
    return CliRunner().invoke(main, [*command, *(["-q"] if quiet else [])])


def _made(*args: str, quiet: bool = True) -> Result:
    return _run("--tree", str(TREE), "--root", "rcrs", *args, quiet=quiet)


def _rows(result: Result) -> dict[str, dict]:
    assert result.exit_code == 0, result.output
    return {row["sample_id"]: row for row in json.loads(result.stdout)}


def _calls(result: Result) -> dict[str, str]:
    return {name: row["haplogroup"] for name, row in _rows(result).items()}


def _scored(row: dict) -> dict:
    """A row without what names the run: its input, tree and provenance."""
    return {k: v for k, v in row.items() if k not in ("input", "tree", "provenance")}


@pytest.fixture(scope="module")
def weighted() -> dict[str, dict]:
    return _rows(_made("--weights", str(WEIGHTS)))


@pytest.fixture(scope="module")
def unweighted() -> dict[str, dict]:
    return _rows(_made("--weights", "none"))


# --- the call the weights imply -------------------------------------------------------------


def test_with_its_weights_the_sample_between_is_p1(weighted: dict[str, dict]) -> None:
    assert weighted["between"]["haplogroup"] == "P1"


def test_with_its_weights_the_sample_between_scores_as_worked_by_hand(
    weighted: dict[str, dict],
) -> None:
    assert weighted["between"]["score"] == 0.968


def test_with_no_weights_the_sample_between_is_p2(unweighted: dict[str, dict]) -> None:
    assert unweighted["between"]["haplogroup"] == "P2"


def test_with_no_weights_the_sample_between_scores_as_worked_by_hand(
    unweighted: dict[str, dict],
) -> None:
    assert unweighted["between"]["score"] == 0.881


def test_the_weights_move_the_call_of_between_and_of_no_other_sample(
    weighted: dict[str, dict], unweighted: dict[str, dict]
) -> None:
    moved = [
        name for name in weighted if weighted[name]["haplogroup"] != unweighted[name]["haplogroup"]
    ]
    assert moved == ["between"]


def test_the_samples_that_are_a_node_are_that_node(weighted: dict[str, dict]) -> None:
    calls = {name: row["haplogroup"] for name, row in weighted.items() if name != "between"}
    assert calls == {"p1": "P1", "p2": "P2", "q": "Q", "stem": "P"}


# --- what the rows record -------------------------------------------------------------------


def test_weights_sha256_is_that_of_the_file_given(weighted: dict[str, dict]) -> None:
    assert {row["provenance"]["weights_sha256"] for row in weighted.values()} == {WEIGHTS_SHA256}


def test_the_options_name_the_file_given(weighted: dict[str, dict]) -> None:
    assert f"weights={WEIGHTS}" in weighted["between"]["provenance"]["options"].split(";")


def test_weights_sha256_is_empty_with_none(unweighted: dict[str, dict]) -> None:
    assert {row["provenance"]["weights_sha256"] for row in unweighted.values()} == {None}


def test_the_options_record_none(unweighted: dict[str, dict]) -> None:
    assert "weights=none" in unweighted["between"]["provenance"]["options"].split(";")


def test_a_run_without_weights_records_no_weights_option() -> None:
    options = _rows(_made())["between"]["provenance"]["options"]
    assert "weights" not in options


def test_a_file_named_none_is_given_as_a_path(tmp_path: Path, monkeypatch) -> None:
    shutil.copy(WEIGHTS, tmp_path / "none")
    monkeypatch.chdir(tmp_path)
    assert _calls(_made("--weights", "./none"))["between"] == "P1"


def test_none_is_honoured_for_a_bundled_tree_s_own_file_given_as_the_tree(tmp_path: Path) -> None:
    """The bundled file loads with its bundled weights unless told otherwise: with ``none``
    it must score as a copy of it elsewhere does, which has no weights to find."""
    bundled = str(TREE_TYPES["rcrs"]["tree"])
    copy = str(shutil.copy(bundled, tmp_path / "copy.xml"))
    scored = [
        [
            _scored(row)
            for row in _rows(_run("--tree", tree, "--weights", "none", samples=SYNTHETIC)).values()
        ]
        for tree in (bundled, copy)
    ]
    assert scored[0] == scored[1]


def test_none_on_the_bundled_tree_s_file_does_not_score_as_its_weights_do() -> None:
    bundled = str(TREE_TYPES["rcrs"]["tree"])
    runs = [
        _rows(_run("--tree", bundled, *weights, samples=SYNTHETIC))
        for weights in ((), ("--weights", "none"))
    ]
    scores = [[row["score"] for row in rows.values()] for rows in runs]
    assert scores[0] != scores[1]


# --- what is said ---------------------------------------------------------------------------


def test_a_tree_given_its_weights_is_not_warned_of_another_tree_s() -> None:
    assert OTHER_TREES_WEIGHTS not in _made("--weights", str(WEIGHTS)).stderr


def test_a_tree_given_no_weights_is_not_warned_of_another_tree_s() -> None:
    assert OTHER_TREES_WEIGHTS not in _made("--weights", "none").stderr


def test_none_asked_for_is_not_warned_of_as_a_tree_loaded_without_weights() -> None:
    assert "loaded with no weights" not in _made("--weights", "none").stderr


def test_the_tree_line_names_the_weights_file() -> None:
    result = _made("--weights", str(WEIGHTS), quiet=False)
    assert f"Tree: {TREE} (a custom tree, with the weights of {WEIGHTS})" in result.stderr


def test_the_tree_line_says_unweighted_for_none() -> None:
    result = _made("--weights", "none", quiet=False)
    assert f"Tree: {TREE} (a custom tree, every mutation weighing the same)" in result.stderr


def test_a_weights_txt_beside_the_tree_is_not_picked_up() -> None:
    assert _rows(_made())["between"]["provenance"]["weights_sha256"] != WEIGHTS_SHA256


def test_a_weights_txt_beside_the_tree_is_named_in_the_warning() -> None:
    assert f"a weights.txt lies beside it: give --weights {WEIGHTS}" in _made().stderr


def test_a_tree_without_a_weights_txt_beside_it_gets_the_warning_as_before(tmp_path: Path) -> None:
    alone = shutil.copy(TREE, tmp_path / "alone.xml")
    result = _run("--tree", str(alone), "--root", "rcrs")
    assert result.stderr.splitlines()[-1].endswith("rcrs, which were made for that tree")


# --- the file against the tree --------------------------------------------------------------


def test_a_file_that_fits_the_tree_is_not_warned_of() -> None:
    assert "Warning" not in _made("--weights", str(WEIGHTS)).stderr


def test_a_mutation_without_a_line_and_a_line_without_a_mutation_are_warned_of(
    tmp_path: Path,
) -> None:
    text = WEIGHTS.read_text().replace("10873C\t10.0\n", "") + "3A\t2.0\n"
    partial = tmp_path / "partial.txt"
    partial.write_text(text)
    result = _made("--weights", str(partial))
    assert (
        f"Warning: {partial}: 1 of the tree's 27 mutations has no line and weighs 5.0 "
        "(10873C); 1 line names no mutation of the tree (3A)" in result.stderr
    )


def test_a_file_that_names_no_mutation_of_the_tree_exits_3(tmp_path: Path) -> None:
    other = tmp_path / "other.txt"
    other.write_text("3A\t2.0\n5C\t3.0\n")
    result = _made("--weights", str(other))
    assert (result.exit_code, "names no mutation of the tree" in result.stderr) == (3, True)


def test_a_bad_line_exits_3_naming_the_file_and_the_line(tmp_path: Path) -> None:
    bad = tmp_path / "bad.txt"
    bad.write_text("73G\t5.0\n263G\t-1\n")
    result = _made("--weights", str(bad))
    assert (result.exit_code, f"{bad}: line 2:" in result.stderr) == (3, True)


def test_a_bad_file_writes_no_row(tmp_path: Path) -> None:
    bad = tmp_path / "bad.txt"
    bad.write_text("73G\tfive\n")
    assert _made("--weights", str(bad)).stdout == ""


def test_a_missing_file_exits_3_naming_it(tmp_path: Path) -> None:
    result = _made("--weights", str(tmp_path / "absent.txt"))
    assert (result.exit_code, f"{tmp_path / 'absent.txt'}: no such file" in result.stderr) == (
        3,
        True,
    )


# --- what is refused ------------------------------------------------------------------------


def test_weights_without_a_tree_is_a_usage_error() -> None:
    result = _run("--weights", str(WEIGHTS))
    assert (result.exit_code, "--weights gives the weights of a --tree file" in result.stderr) == (
        2,
        True,
    )


def test_weights_with_a_mitoleaf_tree_is_a_usage_error() -> None:
    result = _run("--tree", str(LEAF), "--weights", str(WEIGHTS))
    assert (result.exit_code, "weighted by its own branch counts" in result.stderr) == (2, True)


def test_an_empty_weights_is_a_usage_error() -> None:
    result = _made("--weights", "")
    assert (result.exit_code, "--weights is empty" in result.stderr) == (2, True)


# --- low-depth reads ------------------------------------------------------------------------


def _reads(depth: int) -> AlleleProfile:
    """``between`` as reads covering every position ``depth`` times."""
    reference = rcrs_sequence()
    carried = {int(poly[:-1]): poly[-1] for poly in BETWEEN}
    profile = AlleleProfile("between", READS_FORMAT)
    for position in range(1, len(reference) + 1):
        base = carried.get(position, reference[position - 1])
        profile.add_observation(
            AlleleObservation(position, reference[position - 1], {base: 1.0}, depth=depth)
        )
    return profile


def _classifier(weights: Path | None = WEIGHTS) -> Classifier:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # the tree loaded with no weights says so
        phylotree = Phylotree.load(str(TREE), str(weights) if weights else None, rcrs_sequence())
    return Classifier(phylotree, reference=rcrs_sequence())


def test_reads_below_5x_are_scored_with_the_file_given() -> None:
    """Reads this thin are backed off to ``P``; the node they are backed off from is the
    best-scoring one, ``P1`` with the weights."""
    assert _classifier().classify(_reads(2)).backed_off_from == "P1"


def test_the_same_reads_scored_unweighted_would_be_p2() -> None:
    assert _classifier(None).classify(_reads(2)).haplogroup == "P2"


def test_reads_below_5x_are_not_marked_unweighted() -> None:
    assert "UNWEIGHTED_LOW_DEPTH" not in _classifier().classify(_reads(2)).warnings


# --- a Haplogrep 3 package ------------------------------------------------------------------


@pytest.fixture(scope="module")
def package(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Haplogrep 3's phylotree-rcrs package as it is unpacked: ``tree.xml``, ``weights.txt``."""
    folder = tmp_path_factory.mktemp("phylotree-rcrs")
    shutil.copy(TREE_TYPES["rcrs17"]["tree"], folder / "tree.xml")
    shutil.copy(TREE_TYPES["rcrs17"]["weights"], folder / "weights.txt")
    return folder


def test_a_package_with_its_weights_gives_the_rows_of_its_bundled_tree_type(package: Path) -> None:
    own = _rows(
        _run(
            "--tree",
            str(package / "tree.xml"),
            "--weights",
            str(package / "weights.txt"),
            samples=SYNTHETIC,
        )
    )
    bundled = _rows(_run("--tree-type", "rcrs17", samples=SYNTHETIC))
    assert {n: _scored(r) for n, r in own.items()} == {n: _scored(r) for n, r in bundled.items()}


def test_a_package_with_its_weights_records_the_bundled_file_s_sha256(package: Path) -> None:
    own = _rows(
        _run(
            "--tree",
            str(package / "tree.xml"),
            "--weights",
            str(package / "weights.txt"),
            samples=SYNTHETIC,
        )
    )
    bundled = _rows(_run("--tree-type", "rcrs17", samples=SYNTHETIC))
    assert {r["provenance"]["weights_sha256"] for r in own.values()} == {
        r["provenance"]["weights_sha256"] for r in bundled.values()
    }


# --- both engines, workers, Python ----------------------------------------------------------


def test_both_engines_give_the_same_answers_with_the_file_given() -> None:
    with comparing() as tally:
        _made("--weights", str(WEIGHTS))
    assert (tally.profiles > 0, tally.differing) == (True, [])


def test_four_workers_write_the_bytes_of_one(tmp_path: Path) -> None:
    options = ("--tree", str(TREE), "--root", "rcrs", "--weights", str(WEIGHTS), "-q")
    ran = [run_command([str(SAMPLES)], tmp_path / n, *options, "--workers", n) for n in "14"]
    assert ran[0] == ran[1]


def test_four_workers_call_between_p1(tmp_path: Path) -> None:
    options = ("--tree", str(TREE), "--root", "rcrs", "--weights", str(WEIGHTS), "-q")
    ran = run_command([str(SAMPLES)], tmp_path, *options, "--workers", "4")
    calls = {row["sample_id"]: row["haplogroup"] for row in json.loads(ran.json)}
    assert calls["between"] == "P1"


def test_evehap_classify_takes_weights() -> None:
    rows = evehap.classify(str(SAMPLES), tree=str(TREE), root="rcrs", weights=str(WEIGHTS))
    assert {row.sample_id: row.haplogroup for row in rows}["between"] == "P1"


def test_evehap_classify_gives_the_command_s_rows() -> None:
    rows = evehap.classify(str(SAMPLES), tree=str(TREE), root="rcrs", weights=str(WEIGHTS))
    ours = json.loads(json.dumps([row.to_dict() for row in rows]))
    assert ours == json.loads(_made("--weights", str(WEIGHTS)).stdout)


def test_evehap_classify_refuses_weights_without_a_tree() -> None:
    with pytest.raises(ValueError, match="--weights gives the weights of a --tree file"):
        evehap.classify(str(SAMPLES), weights=str(WEIGHTS))
