"""eveHap's path replay seen through a classification of truth samples (TASKS.md A8)."""

from __future__ import annotations

import pysam
import pytest

from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import TREE_TYPES
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from tests.truth.bam_writer import write_bam
from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import write_fasta, write_indexed_vcf

# Path: ... 16192T (U5a) ... 16192T! (own branch)
REVERTED_NODE = "U5a2c3"


@pytest.fixture(scope="module")
def rcrs_classifier() -> Classifier:
    config = TREE_TYPES["rcrs"]
    tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    with pysam.FastaFile(str(config["reference"])) as fasta:
        reference = fasta.fetch(fasta.references[0])
    return Classifier(tree, reference=reference, weights_path=str(config["weights"]))


def test_reverted_mutation_is_neither_expected_nor_missing(tmp_path, rcrs_classifier):
    sequence = all_haplotypes("rcrs")[REVERTED_NODE].sequence()
    path = write_fasta(tmp_path / "s.fasta", [("s", sequence)])
    profile = FASTAAdapter(reference_path=str(TREE_TYPES["rcrs"]["reference"])).extract_profile(
        str(path)
    )
    result = rcrs_classifier.classify(profile)
    assert result.haplogroup == REVERTED_NODE
    assert all(m.position != 16192 for m in result.expected_mutations)
    assert [str(m) for m in result.missing_mutations] == []


@pytest.mark.parametrize(
    "node",
    # U5b1+16189! returns 16189 to the RSRS root state C (rCRS has T); H2a1d's 4769G! is a
    # resulting-state back mutation to the RSRS root state; N and H share the root states
    ["U5b1", "U5b1+16189!", "H2a1", "H2a1d", "N", "H"],
)
def test_rsrs_reversions_to_the_root_state(tmp_path, node):
    path = write_indexed_vcf(tmp_path / "s.vcf.gz", "s", all_haplotypes("rsrs")[node])
    rows = classify([path], "rsrs").rows
    assert [row.haplogroup for row in rows] == [node]


# PG's A16 examples: before, mtMRCA was called L3d3a and L3 W3a1d
A16_NODES = ["mtMRCA", "L1'2'3'4'5'6", "L0", "L3", "M"]


def _input(tmp_path, fmt, hap):
    if fmt == "vcf":
        return write_indexed_vcf(tmp_path / "s.vcf.gz", "s", hap)
    if fmt == "fasta":
        return write_fasta(tmp_path / "s.fasta", [("s", hap.sequence())])
    return write_bam(tmp_path / "s.bam", hap, depth=10)


@pytest.mark.parametrize("fmt", ["vcf", "fasta", "bam"])
@pytest.mark.parametrize("node", A16_NODES)
def test_rsrs_backbone_is_called_as_itself(tmp_path, fmt, node):
    path = _input(tmp_path, fmt, all_haplotypes("rsrs")[node])
    rows = classify([path], "rsrs").rows
    assert [row.haplogroup for row in rows] == [node]


@pytest.mark.parametrize("fmt", ["vcf", "fasta", "bam"])
def test_rsrs_sequence_is_the_root_on_the_rcrs_tree(tmp_path, fmt):
    """The rCRS tree's equivalent of mtMRCA above: the RSRS itself is mt-MRCA (A26)."""
    path = _input(tmp_path, fmt, all_haplotypes("rcrs")["mt-MRCA"])
    rows = classify([path], "rcrs").rows
    assert [row.haplogroup for row in rows] == ["mt-MRCA"]
