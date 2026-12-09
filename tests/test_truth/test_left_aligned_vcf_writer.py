"""The left-aligned VCF writer spells the node's sequence (truth-test infrastructure).

It moved a deletion or insertion as far left as rCRS allows, across the sample's own
substitutions: L0d2b1b's 15944d went past its 15941C, so the file held another sequence.
Before, 32 rCRS-tree and 31 RSRS-tree nodes were written as another sequence, and 43 and
32 more with two records over one position.
"""

from __future__ import annotations

from collections.abc import Sequence

import pytest

from tests.truth.haplotype import all_haplotypes, rcrs_sequence
from tests.truth.writers import VcfRecord, left_aligned_records


def spelled(records: Sequence[VcfRecord]) -> str | None:
    """rCRS with the records applied; None if two records cover one position."""
    ref = rcrs_sequence()
    parts, pos = [], 1
    for record in sorted(records, key=lambda r: r.pos):
        if record.pos < pos:
            return None
        parts += [ref[pos - 1 : record.pos - 1], record.alt]
        pos = record.pos + len(record.ref)
    return "".join([*parts, ref[pos - 1 :]])


def test_l0d2b1b_deletion_stays_beside_its_substitution() -> None:
    hap = all_haplotypes("rsrs")["L0d2b1b"]
    assert spelled(left_aligned_records(hap)) == hap.sequence()


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_every_node_is_written_as_its_sequence(tree_type: str) -> None:
    wrong = [
        node
        for node, hap in all_haplotypes(tree_type).items()
        if not hap.unresolved and spelled(left_aligned_records(hap)) != hap.sequence()
    ]
    assert wrong == []
