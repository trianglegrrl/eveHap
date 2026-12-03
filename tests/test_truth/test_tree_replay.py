"""eveHap's path replay seen through a classification of truth samples (TASKS.md A8)."""

from __future__ import annotations

import pysam
import pytest

from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import TREE_TYPES
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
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
