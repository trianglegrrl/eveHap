"""One contradiction on a well-supported branch does not cost a level (TASKS.md A1).

L4b1's own branch has five states (150T 204C 4977C 10813T, and 195C dropped from L4b). A
full VCF of L4b1 with one of them reverted to rCRS still shows four as expected, so L4b1 is
reported; with two reverted the branch is contested and the call backs off.
"""

from __future__ import annotations

import pytest

from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import haplotype_records, index_vcf, write_vcf

NODE = "L4b1"


def _without(tree_type: str, positions: frozenset, tmp_path):
    records = [
        r for r in haplotype_records(all_haplotypes(tree_type)[NODE]) if r.pos not in positions
    ]
    return index_vcf(write_vcf(tmp_path / "s.vcf.gz", ("s",), records))


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_one_reverted_branch_state_keeps_the_node(tmp_path, tree_type):
    run = classify([_without(tree_type, frozenset({4977}), tmp_path)], tree_type)
    assert [row.haplogroup for row in run.rows] == [NODE], run.stderr


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_two_reverted_branch_states_back_off(tmp_path, tree_type):
    run = classify([_without(tree_type, frozenset({4977, 10813}), tmp_path)], tree_type)
    assert [row.haplogroup for row in run.rows] == ["L4b"], run.stderr
