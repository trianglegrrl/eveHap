"""The haplogroup that expects nothing (H2a2a1, rCRS itself) is called only on evidence
(TASKS.md A11): positions the tree finds informative, observed in the reference state."""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from evehap.core.classifier import KulczynskiScorer
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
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
def test_hsd_without_a_range_and_only_a_private_variant_is_not_called(tmp_path, tree_type):
    """16519C is in no tree (16519A is, once). With no range only the listed variant is
    observed, so nothing can tell rCRS from any other node."""
    path = tmp_path / "s.hsd"
    path.write_text("s\t?\t?\t16519C\n")
    rows = classify([path], tree_type).rows
    assert [(row.haplogroup, row.quality) for row in rows] == [("NA", "low")]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_full_range_hsd_with_only_a_private_variant_is_rcrs(tmp_path, tree_type):
    """The range 1-16569 says every position was observed (TASKS.md A6): all are rCRS but
    16519, a private hotspot variant. 16519 is informative (16519A), but 16519C is on
    Haplogrep's hotspot list and left out (A20), so rCRS is called with confidence 1 (it
    was just under 1 before A20) and the result says a hotspot was excluded."""
    path = tmp_path / "s.hsd"
    path.write_text("s\t1-16569\t?\t16519C\n")
    rows = classify([path], tree_type).rows
    assert [(row.haplogroup, row.quality) for row in rows] == [(RCRS_NODE, "high")]
    assert rows[0].score == "1.000"
    assert rows[0].warnings == "HOTSPOT_VARIANT"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_reference_reads_over_a_few_hundred_bases_are_not_a_high_call(tmp_path, tree_type):
    full = write_bam(tmp_path / "full.bam", all_haplotypes(tree_type)[RCRS_NODE])
    path = _reads_up_to(full, tmp_path / "s.bam", LOW_COVERAGE_END)
    rows = classify([path], tree_type).rows
    assert len(rows) == 1
    assert rows[0].quality != "high", rows[0]
    assert float(rows[0].score) < 0.5, rows[0]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_full_coverage_rcrs_is_h2a2a1_with_full_confidence(tmp_path, tree_type):
    bam = write_bam(tmp_path / "rcrs.bam", all_haplotypes(tree_type)[RCRS_NODE])
    fasta = DATA_DIR / "reference" / "rCRS.fasta"
    for path in (fasta, bam):
        rows = classify([path], tree_type).rows
        assert [(r.haplogroup, r.score, r.quality) for r in rows] == [
            (RCRS_NODE, "1.000", "high")
        ], path.name


def _two_node_tree(tmp_path: Path) -> Phylotree:
    path = tmp_path / "tree.xml"
    path.write_text(
        '<phylotree><haplogroup name="H2a2a1"><haplogroup name="X">'
        "<details><poly>73G</poly><poly>263G</poly></details>"
        "</haplogroup></haplogroup></phylotree>"
    )
    return Phylotree.load(str(path), root_sequence=rcrs_sequence())


def _observe(profile: AlleleProfile, position: int, ref: str, allele: str) -> None:
    profile.add_observation(AlleleObservation(position, ref, {allele: 1.0}))


def test_root_scores_zero_without_an_informative_position(tmp_path):
    tree = _two_node_tree(tmp_path)
    profile = AlleleProfile("s", "FASTA")
    _observe(profile, 100, "G", "G")
    scorer = KulczynskiScorer(tree)
    assert scorer.score(profile, tree.nodes["H2a2a1"]) == 0.0


def test_root_score_is_the_covered_informative_weight_seen_as_reference(tmp_path):
    """Scored, like any node, only where the sample was observed: one informative position
    seen as rCRS is full agreement; the other seen derived halves it."""
    tree = _two_node_tree(tmp_path)
    scorer = KulczynskiScorer(tree)  # a custom tree loaded without weights is unweighted
    profile = AlleleProfile("s", "FASTA")
    _observe(profile, 73, "A", "A")
    assert scorer.score(profile, tree.nodes["H2a2a1"]) == pytest.approx(1.0)
    assert scorer._reference_evidence(profile) == (pytest.approx(1.0), 1)
    _observe(profile, 263, "A", "G")
    assert scorer._reference_evidence(profile) == (pytest.approx(0.5), 2)
    # 263G is also a sample variant rCRS does not explain: the sample-side term drops too
    assert scorer.score(profile, tree.nodes["H2a2a1"]) < 0.5
