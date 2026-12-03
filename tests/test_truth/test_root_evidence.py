"""The haplogroup that expects nothing (H2a2a1, rCRS itself) is called only on evidence
(TASKS.md A11): positions the tree finds informative, observed in the reference state."""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from evehap.core.classifier import KulczynskiScorer
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from tests.truth.bam_writer import write_bam
from tests.truth.cli import classify
from tests.truth.haplotype import DATA_DIR, all_haplotypes

RCRS_NODE = "H2a2a1"
# Reads kept for the low-coverage BAM: those ending at or before this rCRS position
LOW_COVERAGE_END = 330


def _reads_up_to(source: Path, path: Path, last_position: int) -> Path:
    """Copy of ``source`` with only the reads that end at or before ``last_position``."""
    with pysam.AlignmentFile(str(source), "rb") as reads:
        with pysam.AlignmentFile(str(path), "wb", template=reads) as out:
            for read in reads:
                if read.reference_end is not None and read.reference_end <= last_position:
                    out.write(read)
    pysam.index(str(path))
    return path


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_hsd_with_only_an_uninformative_variant_is_not_called(tmp_path, tree_type):
    """16519C is in no tree. With no range nothing else is observed, so nothing can tell
    rCRS from any other node. (With the range 1-16569 every other position is observed as
    rCRS: see the next test, TASKS.md A6.)"""
    path = tmp_path / "s.hsd"
    path.write_text("s\t?\t?\t16519C\n")
    rows = classify([path], tree_type).rows
    assert [(row.haplogroup, row.quality) for row in rows] == [("NA", "low")]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_full_range_hsd_with_only_an_uninformative_variant_is_rcrs(tmp_path, tree_type):
    path = tmp_path / "s.hsd"
    path.write_text("s\t1-16569\t?\t16519C\n")
    rows = classify([path], tree_type).rows
    assert [(row.haplogroup, row.quality) for row in rows] == [(RCRS_NODE, "high")]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_reference_reads_over_a_few_hundred_bases_are_not_a_high_call(tmp_path, tree_type):
    full = write_bam(tmp_path / "full.bam", all_haplotypes(tree_type)[RCRS_NODE])
    path = _reads_up_to(full, tmp_path / "s.bam", LOW_COVERAGE_END)
    rows = classify([path], tree_type).rows
    assert len(rows) == 1
    assert rows[0].quality != "high", rows[0]
    assert float(rows[0].confidence) < 0.5, rows[0]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_full_coverage_rcrs_is_h2a2a1_with_full_confidence(tmp_path, tree_type):
    bam = write_bam(tmp_path / "rcrs.bam", all_haplotypes(tree_type)[RCRS_NODE])
    fasta = DATA_DIR / "reference" / "rCRS.fasta"
    for path in (fasta, bam):
        rows = classify([path], tree_type).rows
        assert [(r.haplogroup, r.confidence, r.quality) for r in rows] == [
            (RCRS_NODE, "1.0000", "high")
        ], path.name


def _two_node_tree(tmp_path: Path) -> Phylotree:
    path = tmp_path / "tree.xml"
    path.write_text(
        '<phylotree><haplogroup name="H2a2a1"><haplogroup name="X">'
        "<details><poly>73G</poly><poly>263G</poly></details>"
        "</haplogroup></haplogroup></phylotree>"
    )
    return Phylotree.load(str(path))


def _observe(profile: AlleleProfile, position: int, ref: str, allele: str) -> None:
    profile.add_observation(AlleleObservation(position, ref, {allele: 1.0}))


def test_root_scores_zero_without_an_informative_position(tmp_path):
    tree = _two_node_tree(tmp_path)
    profile = AlleleProfile("s", "FASTA")
    _observe(profile, 100, "G", "G")
    scorer = KulczynskiScorer(tree)
    assert scorer.score(profile, tree.nodes["H2a2a1"]) == 0.0


def test_root_score_is_the_informative_weight_seen_as_reference(tmp_path):
    """One of the two informative positions observed as rCRS: half the evidence."""
    tree = _two_node_tree(tmp_path)
    scorer = KulczynskiScorer(tree, weights_path=str(tmp_path / "none.txt"))
    profile = AlleleProfile("s", "FASTA")
    _observe(profile, 73, "A", "A")
    assert scorer.score(profile, tree.nodes["H2a2a1"]) == pytest.approx(0.5)
    _observe(profile, 263, "A", "A")
    assert scorer.score(profile, tree.nodes["H2a2a1"]) == pytest.approx(1.0)
