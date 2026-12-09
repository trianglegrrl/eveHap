"""Insertions are events of their own, scored only where the input can show them (TASKS.md A10)."""

from __future__ import annotations

import pytest

from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import write_fasta, write_hsd, write_indexed_vcf

# (parent, child defined by an insertion alone): 2232.1A, 12310.1A, and 42.1G whose
# inserted base is not the anchor's
PAIRS = [("C4", "C4a'b'c"), ("H1c", "H1c15"), ("H1a3", "H1a3a2")]
NODES = [node for pair in PAIRS for node in pair]


def _vcf(tmp_path, tree_type, node):
    return write_indexed_vcf(tmp_path / "s.vcf.gz", "s", all_haplotypes(tree_type)[node])


def _fasta(tmp_path, tree_type, node):
    sequence = all_haplotypes(tree_type)[node].sequence()
    return write_fasta(tmp_path / "s.fasta", [("s", sequence)])


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("node", NODES)
@pytest.mark.parametrize("writer", [_vcf, _fasta], ids=["vcf", "fasta"])
def test_insertion_decides_between_parent_and_child(tmp_path, writer, tree_type, node):
    rows = classify([writer(tmp_path, tree_type, node)], tree_type).rows
    assert [row.haplogroup for row in rows] == [node]


def test_hsd_insertion_tokens_reach_the_child(tmp_path):
    """HSD writes 2232.1A; the adapter used to store it as allele '+A', matching nothing."""
    haps = all_haplotypes("rcrs")
    path = write_hsd(tmp_path / "s.hsd", [("s", haps["C4a'b'c"])])
    from evehap.adapters.hsd import HSDAdapter
    from evehap.cli import TREE_TYPES

    profile = HSDAdapter(reference_path=str(TREE_TYPES["rcrs"]["reference"])).extract_profile(
        str(path)
    )
    assert profile.insertions == {2232: "A"}
    assert profile.has_insertion(2232, 1, "A") is True
    assert profile.get_allele(2232) != "+A"
