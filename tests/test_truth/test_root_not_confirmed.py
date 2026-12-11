"""An unconfirmed root is NA in every output format, beside a confirmed one (TASKS.md A26).

The RSRS sequence is the root on both trees. With L0's defining sites masked nothing shows
the sample is not in L0, so the root is not positively supported: NA with
NO_SUPPORTED_NODE. The JSON names where the back-off stopped (``backed_off_to``, the root)
and, unless it started there, where it started (``backed_off_from``); TSV columns are
unchanged.
"""

from __future__ import annotations

import json

import pytest

from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import write_fasta

ROOTS = {"rcrs": "mt-MRCA", "rsrs": "mtMRCA"}
#: L0's own branch: the sites it changes from the root (9 added, 263G dropped)
L0_SITES = (263, 1048, 3516, 5442, 6185, 9042, 9347, 10589, 12007, 12720)


def _inputs(tmp_path, tree_type):
    sequence = all_haplotypes(tree_type)[ROOTS[tree_type]].sequence()
    masked = "".join("N" if i + 1 in L0_SITES else b for i, b in enumerate(sequence))
    return [
        write_fasta(tmp_path / "full.fasta", [("full", sequence)]),
        write_fasta(tmp_path / "masked.fasta", [("masked", masked)]),
    ]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_json(tmp_path, tree_type):
    run = classify(_inputs(tmp_path, tree_type), tree_type, ["--output-format", "json"])
    full, masked = json.loads(run.stdout)
    root = ROOTS[tree_type]
    assert full["haplogroup"] == root
    assert full["backed_off_to"] is None
    assert masked["haplogroup"] == "NA"
    assert masked["warnings"] == ["NO_SUPPORTED_NODE"]
    assert masked["backed_off_to"] == root
    # The best-scoring node is the root itself: the back-off started where it stopped
    assert masked["backed_off_from"] != root
    assert masked["best_haplogroups"]
    assert masked["confidence"] == 0.0


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_tsv_and_text(tmp_path, tree_type):
    inputs = _inputs(tmp_path, tree_type)
    rows = classify(inputs, tree_type).rows
    assert [row.haplogroup for row in rows] == [ROOTS[tree_type], "NA"]
    assert "NO_SUPPORTED_NODE" in rows[1].warnings
    text = classify(inputs, tree_type, ["--output-format", "text"]).stdout
    assert f"Back-off stopped at: {ROOTS[tree_type]} (not confirmed)" in text


def _lineage_masked(tmp_path, tree_type, node="L1b1a", top="L1'2'3'4'5'6"):
    """``node``'s sequence with every site its lineage changes, from ``top`` down, masked:
    the best-scoring nodes then run from the root down to ``node``."""
    from evehap.core.backoff import _lineage, phylogenetic_parents
    from tests.test_core.test_backoff_root import _classifier

    classifier = _classifier(tree_type)
    tree, expected = classifier.phylotree, classifier._scorer.expected_states
    parents = phylogenetic_parents(tree, expected)
    lineage = _lineage(node, parents)
    masked = set()
    for name in lineage[lineage.index(top) :]:
        parent = parents[name]
        assert parent is not None, name
        own, before = expected(tree.nodes[name]), expected(tree.nodes[parent])
        masked |= {p for p, _ in own ^ before}
    sequence = all_haplotypes(tree_type)[node].sequence()
    text = "".join("N" if i + 1 in masked else b for i, b in enumerate(sequence))
    return write_fasta(tmp_path / "lineage.fasta", [("lineage", text)])


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_tie_that_spans_the_root_is_not_reported_as_backed_off_from_it(tmp_path, tree_type):
    """The best-scoring nodes include the root itself: the back-off started and stopped
    there, so the row names the best-scoring nodes and where it stopped, and does not say
    it backed off from the root it stopped at."""
    path = _lineage_masked(tmp_path, tree_type)
    (row,) = json.loads(classify([path], tree_type, ["--output-format", "json"]).stdout)
    root = ROOTS[tree_type]
    assert row["haplogroup"] == "NA"
    assert row["backed_off_to"] == root
    assert root in row["best_haplogroups"]
    assert row["backed_off_from"] != root
    text = classify([path], tree_type, ["--output-format", "text"]).stdout
    assert f"Backed off from: {root}" not in text
    assert f"Back-off stopped at: {root} (not confirmed)" in text


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_root_too_far_from_the_sample_is_not_reported_as_unconfirmed(tmp_path, tree_type):
    """The RSRS with 50 transitions: the root is confirmed (both branches below it shown
    in its state), then refused because the sample is too far from it (TASKS.md A32).
    Every format says so; none says the root was not confirmed."""
    from tests.test_core.test_backoff_root import _rsrs_with_changes

    profile = _rsrs_with_changes(tree_type, 50)
    sequence = "".join(profile.observations[p].major_allele for p in range(1, 16570))
    path = write_fasta(tmp_path / "far.fasta", [("far", sequence)])
    root = ROOTS[tree_type]
    (row,) = json.loads(classify([path], tree_type, ["--output-format", "json"]).stdout)
    assert row["haplogroup"] == "NA"
    assert row["backed_off_to"] == root
    assert row["warnings"] == ["ROOT_TOO_DISTANT"]
    (tsv,) = classify([path], tree_type).rows
    assert tsv.haplogroup == "NA"
    assert tsv.warnings == "ROOT_TOO_DISTANT"
    text = classify([path], tree_type, ["--output-format", "text"]).stdout
    assert "not confirmed" not in text
    assert f"Back-off stopped at: {root} (confirmed, but the sample is too far from it)" in text
