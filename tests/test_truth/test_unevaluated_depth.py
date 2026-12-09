"""A node outranks its ancestor only on states the input evaluated (TASKS.md A22).

A child defined only by a poly the scorer does not read (``960.XC``) has the same evidence
as its parent. The call is then the parent: the deepest node the data supports.

BAM input was such an input for insertions, and a child defined by an insertion alone was
called as its parent. The BAM reader now reads insertions (A21), so the child is called.
"""

from __future__ import annotations

import pytest

from tests.truth.bam_writer import write_bam
from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import write_indexed_vcf

# (tree, node) whose only child-defining poly is unscored, so the child ties it on VCF
VCF_CASES = [("rcrs", "U5a2b"), ("rsrs", "U5a2b"), ("rsrs", "U4a1a")]

# (parent, child defined by an insertion alone)
BAM_PAIRS = [("C4", "C4a'b'c"), ("H1c", "H1c15"), ("H1a3a", "H1a3a2")]


def _call(path, tree_type: str) -> str:
    rows = classify([path], tree_type).rows
    assert len(rows) == 1
    return rows[0].haplogroup


@pytest.mark.parametrize(("tree_type", "node"), VCF_CASES)
def test_vcf_parent_of_unscored_child_is_called_itself(tmp_path, tree_type, node):
    hap = all_haplotypes(tree_type)[node]
    assert _call(write_indexed_vcf(tmp_path / "s.vcf.gz", "s", hap), tree_type) == node


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize(("parent", "child"), BAM_PAIRS)
def test_bam_tells_an_insertion_child_from_its_parent(tmp_path, tree_type, parent, child):
    haps = all_haplotypes(tree_type)
    calls = [
        _call(write_bam(tmp_path / f"{name}.bam", haps[name], depth=10), tree_type)
        for name in (parent, child)
    ]
    assert calls == [parent, child]
