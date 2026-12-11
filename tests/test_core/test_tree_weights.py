"""A tree is scored with its own weights, and a missing weights file is an error (TASKS.md A17).

``Classifier(phylotree)`` once took the bundled RSRS weights whatever the tree, so the
rCRS tree was scored with the RSRS tree's weights; a weights path that did not exist gave
``{}`` (every mutation the same weight) without a word; and with no path the scorer looked
for a weights file in a repository-root ``data/`` directory as well as in the package.

Now a bundled tree loaded without a weights path carries its own bundled weights; any
other tree carries the weights it was loaded with, or none (every mutation weighs the
same); a weights path that does not exist raises.
"""

from __future__ import annotations

import warnings
from pathlib import Path

import pytest

from evehap.cli import INCOMPLETE_INSTALLATION, TREE_TYPES
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from evehap.core.weights import load_mutation_weights


def _load(tree_path: Path, weights_path: str | None = None) -> Phylotree:
    """Load ``tree_path``: a bundled tree's root is inferred, a custom one's is rCRS."""
    bundled = tree_path in {Path(t["tree"]) for t in TREE_TYPES.values() if "tree" in t}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        root = None if bundled else rcrs_sequence()
        return Phylotree.load(str(tree_path), weights_path, root_sequence=root)


def _custom_tree(path: Path) -> Path:
    path.write_text(
        '<?xml version="1.0" encoding="UTF-8"?><phylotree>'
        '<haplogroup name="H2a2a1"><details></details>'
        '<haplogroup name="X1"><details><poly>3010A</poly></details></haplogroup>'
        "</haplogroup></phylotree>"
    )
    return path


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_bundled_tree_is_scored_with_its_own_weights(tree_type):
    config = TREE_TYPES[tree_type]
    classifier = Classifier(_load(Path(config["tree"])), reference=rcrs_sequence())
    assert classifier._scorer.weights == load_mutation_weights(str(config["weights"]))


def test_the_rcrs_and_rsrs_weights_differ():
    """Otherwise the test above could not tell the two trees' weights apart."""
    rcrs = load_mutation_weights(str(TREE_TYPES["rcrs"]["weights"]))
    rsrs = load_mutation_weights(str(TREE_TYPES["rsrs"]["weights"]))
    assert rcrs != rsrs


def test_a_tree_keeps_the_weights_it_was_loaded_with(tmp_path):
    weights = tmp_path / "w.txt"
    weights.write_text("3010A\t7.5\t1\n")
    tree = _load(_custom_tree(tmp_path / "t.xml"), str(weights))
    assert tree.weights_path == str(weights)
    assert KulczynskiScorer(tree).weights == {"3010A": 7.5}


def test_a_custom_tree_loaded_without_weights_is_unweighted(tmp_path):
    tree = _load(_custom_tree(tmp_path / "t.xml"))
    assert tree.weights_path is None
    assert KulczynskiScorer(tree).weights == {}


def test_a_missing_weights_file_is_an_error(tmp_path):
    missing = tmp_path / "missing.txt"
    with pytest.raises(FileNotFoundError, match="missing.txt"):
        load_mutation_weights(str(missing))
    with pytest.raises(FileNotFoundError, match="missing.txt"):
        _load(_custom_tree(tmp_path / "t.xml"), str(missing))
    tree = _load(_custom_tree(tmp_path / "t2.xml"))
    with pytest.raises(FileNotFoundError, match="missing.txt"):
        Classifier(tree, weights_path=str(missing))


def test_weights_are_not_looked_for_outside_the_package():
    """No repository-root ``data/`` fallback (TASKS.md B1): the module names no default."""
    import evehap.core.weights as weights_module

    assert not hasattr(weights_module, "DEFAULT_WEIGHTS_NAMES")
    assert not hasattr(weights_module, "_default_weights_path")


def test_the_cli_exits_3_when_the_tree_s_weights_file_is_missing(tmp_path, monkeypatch):
    """A custom --tree is scored with the --tree-type's weights; a missing file is the
    tree data missing (exit 3), not an unweighted run."""
    from click.testing import CliRunner

    from evehap.cli import main

    missing = tmp_path / "weights-gone.txt"
    monkeypatch.setitem(TREE_TYPES["rcrs"], "weights", missing)
    hsd = tmp_path / "s.hsd"
    hsd.write_text("s1\t1-16569\t?\t73G\n")
    custom = _custom_tree(tmp_path / "t.xml")
    for extra in ([], ["--tree", str(custom)]):
        result = CliRunner().invoke(main, ["classify", str(hsd), "-q", *extra])
        assert result.exit_code == 3, result.output
        assert result.stderr.strip().splitlines() == [
            f"Error: Weights file not found: {missing} (the rcrs tree's weights); "
            f"{INCOMPLETE_INSTALLATION}"
        ]


def test_a_missing_bundled_tree_is_one_line(tmp_path, monkeypatch):
    from click.testing import CliRunner

    from evehap.cli import main

    missing = tmp_path / "tree-gone.xml"
    monkeypatch.setitem(TREE_TYPES["rcrs"], "tree", missing)
    hsd = tmp_path / "s.hsd"
    hsd.write_text("s1\t1-16569\t?\t73G\n")
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q"])
    assert result.stderr.strip().splitlines() == [
        f"Error: Bundled rcrs tree not found at {missing}; {INCOMPLETE_INSTALLATION}"
    ]


def test_a_missing_bundled_reference_is_one_line(tmp_path, monkeypatch):
    from click.testing import CliRunner

    from evehap.cli import main

    missing = tmp_path / "rcrs-gone.fasta"
    monkeypatch.setitem(TREE_TYPES["rcrs"], "reference", missing)
    hsd = tmp_path / "s.hsd"
    hsd.write_text("s1\t1-16569\t?\t73G\n")
    result = CliRunner().invoke(main, ["classify", str(hsd), "-q"])
    assert result.stderr.strip().splitlines() == [
        f"Error: Bundled reference not found at {missing}; {INCOMPLETE_INSTALLATION}"
    ]


def test_a_custom_xml_tree_loaded_without_weights_says_it_is_unweighted(tmp_path):
    """The CLI scores a custom --tree with the --tree-type weights; the API cannot know
    which, so it scores unweighted and says so."""
    from evehap.core.phylotree import UnweightedTreeWarning

    with pytest.warns(UnweightedTreeWarning, match="no weights"):
        Phylotree.load(str(_custom_tree(tmp_path / "t.xml")), root_sequence=rcrs_sequence())


def test_a_bundled_tree_or_one_given_weights_loads_without_that_warning(tmp_path, recwarn):
    from evehap.core.phylotree import UnweightedTreeWarning

    weights = tmp_path / "w.txt"
    weights.write_text("3010A\t7.5\t1\n")
    Phylotree.load(str(_custom_tree(tmp_path / "t.xml")), str(weights), rcrs_sequence())
    Phylotree.load(str(TREE_TYPES["rcrs"]["tree"]))
    assert not [w for w in recwarn if issubclass(w.category, UnweightedTreeWarning)]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_the_cli_and_the_loader_name_the_same_weights_for_a_bundled_tree(tree_type):
    from evehap.core.weights import bundled_weights_path

    config = TREE_TYPES[tree_type]
    weights = bundled_weights_path(str(config["tree"]))
    assert weights is not None
    assert Path(weights) == Path(config["weights"]).resolve()
