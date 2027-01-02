"""Sentences in README.md, docs/ and AGENTS.md that state a fact about the program or the
repository, each checked against it."""

from __future__ import annotations

import warnings
from pathlib import Path

import pytest

from evehap import Classifier, Phylotree
from evehap.core.backoff import MAX_ROOT_DIFFERENCES, branch_of, branch_outcomes, root_tree
from evehap.core.phylotree import UnweightedTreeWarning

ROOT = Path(__file__).parents[1]
#: AGENTS.md with its commands' line continuations joined
AGENTS = " ".join((ROOT / "AGENTS.md").read_text().replace("\\\n", " ").split())
METHOD = " ".join((ROOT / "docs" / "method.md").read_text().split())
PYTHON_API = " ".join((ROOT / "docs" / "python-api.md").read_text().split())
#: Every page that tells how to run the tests
DOCS = [ROOT / "README.md", ROOT / "AGENTS.md", *sorted((ROOT / "docs").glob("*.md"))]
PHYLOTREE = ROOT / "evehap" / "data" / "phylotree"


def test_the_docs_run_the_fast_tests_as_ci_does() -> None:
    """A -m on the command line replaces pytest.ini's, so AGENTS.md (which took the README's
    Testing section in TASKS.md D7) gives CI's whole expression, and no page gives
    -m "not slow" alone (which runs the simulation tier)."""
    ci = (ROOT / ".github" / "workflows" / "ci.yml").read_text()
    marks = '-m "not integration and not simulation and not slow"'
    assert marks in ci
    assert f"--dist loadfile {marks}" in AGENTS
    for page in DOCS:
        assert '-m "not slow"' not in page.read_text(), page.name


def _longest_branch(tree_type: str) -> int:
    """The most states any branch below the root of a bundled tree changes."""
    tree = Phylotree.load(str(PHYLOTREE / f"tree-{tree_type}.xml"))
    expected = Classifier(tree)._scorer.expected_states
    parents = root_tree(tree, expected).parents
    return max(
        len(branch_outcomes(*branch_of(tree, parents, expected, name), lambda p, k: None, None))
        for name, parent in parents.items()
        if parent is not None
    )


def test_the_root_distance_limit_is_the_longest_branch_of_either_tree() -> None:
    rcrs, rsrs = _longest_branch("rcrs"), _longest_branch("rsrs")
    assert max(rcrs, rsrs) == MAX_ROOT_DIFFERENCES
    assert (
        f"{MAX_ROOT_DIFFERENCES} is the most that any branch of either tree changes "
        f"({rcrs} on the rCRS tree, {rsrs} on the RSRS tree)"
    ) in METHOD


# The rsrs tree's own is the file made from Haplogrep's (TASKS.md A44)
@pytest.mark.parametrize(
    ("tree_type", "weights"),
    [("rcrs", "weights-rcrs.txt"), ("rsrs", "weights-rsrs-branch-counts.txt")],
)
def test_a_bundled_tree_loaded_without_weights_gets_its_own(tree_type: str, weights: str) -> None:
    with warnings.catch_warnings():
        warnings.simplefilter("error", UnweightedTreeWarning)
        tree = Phylotree.load(str(PHYLOTREE / f"tree-{tree_type}.xml"))
    assert tree.weights_path == str(PHYLOTREE / weights)
    assert "A bundled tree loaded without a weights file gets its own." in PYTHON_API


def test_another_xml_tree_loaded_without_weights_warns(tmp_path: Path) -> None:
    copy = tmp_path / "tree-rcrs.xml"
    copy.write_bytes((PHYLOTREE / "tree-rcrs.xml").read_bytes())
    with pytest.warns(UnweightedTreeWarning):
        tree = Phylotree.load(str(copy))
    assert tree.weights_path is None
    assert (
        "Any other XML tree is unweighted unless you pass its weights file, and says so "
        "with an `UnweightedTreeWarning`"
    ) in PYTHON_API
