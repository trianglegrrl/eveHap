"""A weights file someone gives is read once (TASKS.md H12, after its review): the pin, the
check, the row's ``weights_sha256`` and the scores all come from the same bytes.

Before, the check and the scorer each read the file, and read it differently: a file whose
lines end in a form feed or U+2028 passed the check with 27 weights and was scored with
none, in silence; and a file replaced while the run started was scored under the sha256 of
the file it replaced. The tree, weights and sample are those of
``tests/fixtures/own_weights``, whose README works out that ``between`` is ``P1`` with the
weights and ``P2`` without.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import warnings
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner, Result

from evehap import run
from evehap.cli import main
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from evehap.resources import TREE_TYPES
from evehap.tree_weights import checked_weights

MADE = Path(__file__).resolve().parent / "fixtures" / "own_weights"
TREE, WEIGHTS, SAMPLES = (MADE / n for n in ("tree.xml", "weights.txt", "samples.hsd"))
WEIGHTS_SHA256 = hashlib.sha256(WEIGHTS.read_bytes()).hexdigest()
#: The weights file with every poly weighing 5.0: ``between`` is ``P2`` with it
FLAT = WEIGHTS.read_text().replace("10.0", "5.0").replace("1.0", "5.0")
#: Reads at a mean depth of about 1x
LOW_DEPTH_BAM = MADE.parent / "ERR1341839.chrM.bam"
#: Line ends ``str.splitlines`` breaks at and a file read line by line does not
ODD_ENDS = {"form-feed": "\f", "vertical-tab": "\v", "u2028": "\u2028", "u0085": "\u0085"}


def _classify(tree: Path, *args: str) -> Result:
    command = ["classify", str(SAMPLES), "--output-format", "json", "-q"]
    return CliRunner().invoke(main, [*command, "--tree", str(tree), "--root", "rcrs", *args])


def _between(result: Result) -> dict:
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    return next(row for row in rows if row["sample_id"] == "between")


def _made_tree() -> Phylotree:
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Phylotree.load(str(TREE), None, rcrs_sequence())


# --- one parse ------------------------------------------------------------------------------


@pytest.fixture(params=sorted(ODD_ENDS))
def odd(request: pytest.FixtureRequest, tmp_path: Path) -> Path:
    """The weights file with its lines ended by another character than a line feed."""
    path = tmp_path / "odd.txt"
    path.write_text(WEIGHTS.read_text().replace("\n", ODD_ENDS[request.param]), encoding="utf-8")
    return path


def test_the_check_reads_every_weight_of_a_file_with_odd_line_ends(odd: Path) -> None:
    assert checked_weights(str(odd)).weights == checked_weights(str(WEIGHTS)).weights


def test_a_file_with_odd_line_ends_is_scored_with_the_weights_the_check_read(odd: Path) -> None:
    assert _between(_classify(TREE, "--weights", str(odd)))["haplogroup"] == "P1"


def test_the_scorer_s_table_is_the_checked_table(
    odd: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    made: list[KulczynskiScorer] = []
    init = KulczynskiScorer.__init__

    def kept(self: KulczynskiScorer, *args: Any, **kwargs: Any) -> None:
        init(self, *args, **kwargs)
        made.append(self)

    monkeypatch.setattr(KulczynskiScorer, "__init__", kept)
    _classify(TREE, "--weights", str(odd))
    assert made[0].weights == checked_weights(str(odd)).weights


# --- a table given to the scorer and the classifier -----------------------------------------


def test_a_scorer_given_a_table_scores_with_it() -> None:
    table = {"73G": 2.5}
    assert KulczynskiScorer(_made_tree(), weights=table).weights == table


def test_a_scorer_given_a_table_keeps_its_own_copy() -> None:
    table = {"73G": 2.5}
    scorer = KulczynskiScorer(_made_tree(), weights=table)
    table["73G"] = 9.0
    assert scorer.weights == {"73G": 2.5}


def test_a_table_comes_before_the_tree_s_weights_file() -> None:
    tree = Phylotree.load(str(TREE), str(WEIGHTS), rcrs_sequence())
    assert KulczynskiScorer(tree, weights={"73G": 2.5}).weights == {"73G": 2.5}


def test_a_table_given_is_not_the_tree_s_derived_weights() -> None:
    leaf = MADE.parent / "mitoleaf" / "tree-fragment.json"
    scorer = KulczynskiScorer(Phylotree.load(str(leaf)), weights={"73G": 2.5})
    assert scorer.weights_derived is False


def test_a_classifier_given_a_table_scores_with_it() -> None:
    table = checked_weights(str(WEIGHTS)).weights
    classifier = Classifier(_made_tree(), reference=rcrs_sequence(), weights=table)
    assert classifier._scorer.weights == table


# --- no stand-in for low-depth reads (TASKS.md A44, owner's ruling R-325) --------------------


def _rsrs_tree() -> Phylotree:
    """The bundled rsrs tree, whose own weights file has a stand-in for reads below 5x."""
    return Phylotree.load(str(TREE_TYPES["rsrs"]["tree"]))


def test_the_bundled_rsrs_tree_has_a_stand_in_for_low_depth_reads() -> None:
    assert KulczynskiScorer(_rsrs_tree()).low_depth() is not None


def test_a_table_given_has_no_stand_in_for_low_depth_reads() -> None:
    table = checked_weights(str(TREE_TYPES["rsrs"]["weights"])).weights
    assert KulczynskiScorer(_rsrs_tree(), weights=table).low_depth() is None


def _rsrs_copy(tmp_path: Path, own: bool, quiet: bool = True) -> Result:
    """A low-depth BAM on a copy of the rsrs tree: scored with a weights file given
    (``own``), or as its --tree-type is."""
    tree = shutil.copy(TREE_TYPES["rsrs"]["tree"], tmp_path / "tree.xml")
    weights = shutil.copy(TREE_TYPES["rsrs"]["weights"], tmp_path / "weights.txt")
    command = ["classify", str(LOW_DEPTH_BAM), "--output-format", "json"]
    command += ["--tree", str(tree), "--tree-type", "rsrs", "--root", "rsrs"]
    command += ["--weights", str(weights)] if own else []
    return CliRunner().invoke(main, [*command, *(["-q"] if quiet else [])])


def test_low_depth_reads_on_the_rsrs_tree_type_are_scored_with_the_stand_in(
    tmp_path: Path,
) -> None:
    """The contrast: the same tree file without weights of its own."""
    rows = json.loads(_rsrs_copy(tmp_path, own=False).stdout)
    assert "LOW_DEPTH_WEIGHTS" in rows[0]["warnings"]


def test_low_depth_reads_on_a_tree_with_its_own_weights_get_no_stand_in(tmp_path: Path) -> None:
    rows = json.loads(_rsrs_copy(tmp_path, own=True).stdout)
    assert "LOW_DEPTH_WEIGHTS" not in rows[0]["warnings"]


def test_low_depth_reads_on_a_tree_with_its_own_weights_record_the_file_s_sha256(
    tmp_path: Path,
) -> None:
    rows = json.loads(_rsrs_copy(tmp_path, own=True).stdout)
    given = hashlib.sha256(Path(TREE_TYPES["rsrs"]["weights"]).read_bytes()).hexdigest()
    assert rows[0]["provenance"]["weights_sha256"] == given


def test_the_tree_line_of_a_tree_with_its_own_weights_has_no_note_of_a_floor(
    tmp_path: Path,
) -> None:
    assert "reads below" not in _rsrs_copy(tmp_path, own=True, quiet=False).stderr


# --- one read -------------------------------------------------------------------------------


def _swapping_before(monkeypatch: pytest.MonkeyPatch, step: str, weights: Path) -> None:
    """Replace ``weights`` with the flat file just before the run's ``step``."""
    real = getattr(run, step)

    def swapped(*args: Any, **kwargs: Any) -> Any:
        weights.write_text(FLAT)
        return real(*args, **kwargs)

    monkeypatch.setattr(run, step, swapped)


@pytest.fixture
def given(tmp_path: Path) -> Path:
    return Path(shutil.copy(WEIGHTS, tmp_path / "given.txt"))


@pytest.fixture
def stored(tmp_path: Path) -> Path:
    """A tree as ``evehap download`` saves one from an archive, with its weights."""
    tree = Path(shutil.copy(TREE, tmp_path / "stored.xml"))
    shutil.copy(WEIGHTS, tmp_path / "stored.weights.txt")
    manifest = {
        "file": tree.name,
        "sha256": hashlib.sha256(tree.read_bytes()).hexdigest(),
        "weights_file": "stored.weights.txt",
        "weights_member": "weights.txt",
        "weights_sha256": WEIGHTS_SHA256,
    }
    (tmp_path / "stored.xml.manifest.json").write_text(json.dumps(manifest))
    return tree


STEPS = ["_provenance", "_load_classifier"]


@pytest.mark.parametrize("step", STEPS)
def test_a_given_file_swapped_while_the_run_starts_does_not_move_the_call(
    step: str, given: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _swapping_before(monkeypatch, step, given)
    assert _between(_classify(TREE, "--weights", str(given)))["haplogroup"] == "P1"


@pytest.mark.parametrize("step", STEPS)
def test_a_given_file_swapped_while_the_run_starts_keeps_the_sha256_of_what_scored(
    step: str, given: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _swapping_before(monkeypatch, step, given)
    row = _between(_classify(TREE, "--weights", str(given)))
    assert row["provenance"]["weights_sha256"] == WEIGHTS_SHA256


@pytest.mark.parametrize("step", STEPS)
def test_recorded_weights_swapped_while_the_run_starts_do_not_move_the_call(
    step: str, stored: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _swapping_before(monkeypatch, step, stored.with_name("stored.weights.txt"))
    assert _between(_classify(stored))["haplogroup"] == "P1"


@pytest.mark.parametrize("step", STEPS)
def test_recorded_weights_swapped_while_the_run_starts_keep_the_pinned_sha256(
    step: str, stored: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _swapping_before(monkeypatch, step, stored.with_name("stored.weights.txt"))
    assert _between(_classify(stored))["provenance"]["weights_sha256"] == WEIGHTS_SHA256


def test_the_swap_is_seen_by_a_run_that_starts_after_it(given: Path) -> None:
    """The flat file does give ``P2``: the tests above would pass on any file otherwise."""
    given.write_text(FLAT)
    assert _between(_classify(TREE, "--weights", str(given)))["haplogroup"] == "P2"


def test_recorded_weights_over_the_size_limit_are_refused_unread(
    stored: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from evehap import tree_weights

    monkeypatch.setattr(tree_weights, "MAX_WEIGHTS_BYTES", 8)
    result = _classify(stored)
    assert (result.exit_code, "more than 8 bytes" in result.stderr) == (3, True)


def test_a_given_file_is_opened_once(given: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    import builtins
    import io

    opened: list[str] = []
    real_open, real_io_open = builtins.open, io.open

    def counting(file: Any, *args: Any, **kwargs: Any) -> Any:
        if str(file) == str(given):
            opened.append(str(file))
        return real_io_open(file, *args, **kwargs)

    monkeypatch.setattr(builtins, "open", counting)
    monkeypatch.setattr(io, "open", counting)
    _classify(TREE, "--weights", str(given))
    monkeypatch.setattr(builtins, "open", real_open)
    assert len(opened) == 1
