"""A node's own sequence, read back through the BAM adapter, is the node (TASKS.md A21).

The reads are error-free, 100 bp, at depth 10, with each insertion and deletion where BWA
writes it (left-aligned, ``tests.truth.bam_writer.left_aligned_columns``), so the tree's
notation is reached only through ``evehap.core.tree_spellings``. Before the BAM reader read
indels, 25 rCRS-tree and 24 RSRS-tree nodes were defined only by indels, and a B4 without
16217C was called B4'5 from FASTA and R+16189 from BAM.

The sample is the FASTA round trip's (every cluster where the aligner's spelling differed
from the tree's). The sweep over every node is marked ``integration`` (deselected by
default, about 2 minutes per tree on 16 cores). Before, of 6,110 rCRS-tree and 5,207
RSRS-tree nodes, 1,194 and 959 were read differently at a tree site and 103 and 98 were
called as another node.

One node stays read differently, as from FASTA: L1c2b1c (RSRS tree; its 5894d + 5899.1C
is the same sequence as B6a's 5894C; called as itself). L2b3a*2 (rCRS tree) is read
wrongly from BAM as from FASTA for a defect not yet fixed, and is a strict expected
failure (``test_tree_spellings_round_trip.MOVED_PAST_ITS_OWN_STATE``).
"""

from __future__ import annotations

import os
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from pathlib import Path

import pytest

from evehap.adapters.bam import BAMAdapter
from tests.test_truth.test_tree_spellings_round_trip import (
    MOVED_PAST_ITS_OWN_STATE,
    MOVED_PAST_ITS_OWN_STATE_REASON,
    SAMPLE,
    _classifier,
    _misread,
)
from tests.truth.bam_writer import write_bam
from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import write_fasta, write_indexed_vcf

DEPTH = 10
# Node: its call
SPELLED_TWO_WAYS_BY_THE_TREE = {"rcrs": {}, "rsrs": {"L1c2b1c": "L1c2b1c"}}


def _bam_round_trip(tree_type: str, node: str) -> tuple[str, list[str]]:
    """The call for the node's sequence read from a left-aligned BAM, and the tree sites
    where the profile, in the tree's notation, differs from the node."""
    classifier = _classifier(tree_type)
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "s.bam"
        write_bam(path, all_haplotypes(tree_type)[node], depth=DEPTH, left_align=True)
        profile = BAMAdapter().extract_profile(str(path))
    read = classifier.read_in_tree_notation(profile)
    return classifier.classify(profile).haplogroup, _misread(classifier, node, read)


@pytest.mark.parametrize(
    ("tree_type", "node"),
    [(tree_type, node) for tree_type, nodes in SAMPLE.items() for node in nodes],
)
def test_node_sequence_reads_as_the_node_from_bam(tree_type: str, node: str) -> None:
    assert _bam_round_trip(tree_type, node) == (node, [])


@pytest.mark.parametrize(
    ("tree_type", "node", "call"),
    [(t, n, c) for t, nodes in SPELLED_TWO_WAYS_BY_THE_TREE.items() for n, c in nodes.items()],
)
def test_a_sequence_the_tree_spells_two_ways_stays_as_read_from_bam(
    tree_type: str, node: str, call: str
) -> None:
    called, misread = _bam_round_trip(tree_type, node)
    assert called == call and misread != []


@pytest.mark.xfail(strict=True, reason=MOVED_PAST_ITS_OWN_STATE_REASON)
@pytest.mark.parametrize(
    ("tree_type", "node"),
    [(tree_type, node) for tree_type, nodes in MOVED_PAST_ITS_OWN_STATE.items() for node in nodes],
)
def test_a_node_whose_insertion_is_moved_past_its_own_state_reads_as_the_node_from_bam(
    tree_type: str, node: str
) -> None:
    assert _bam_round_trip(tree_type, node) == (node, [])


@pytest.mark.parametrize("left_align", [False, True])
def test_b4_without_16217c_is_called_alike_from_bam_fasta_and_vcf(
    tmp_path: Path, left_align: bool
) -> None:
    hap = all_haplotypes("rcrs")["B4"]
    hap = replace(hap, substitutions=tuple(s for s in hap.substitutions if s[0] != 16217))
    inputs = [
        write_bam(tmp_path / "bam.bam", hap, depth=20, left_align=left_align),
        write_fasta(tmp_path / "fasta.fasta", [("fasta", hap.sequence())]),
        write_indexed_vcf(tmp_path / "vcf.vcf.gz", "vcf", hap),
    ]
    rows = classify(inputs, "rcrs").by_sample()
    assert {sample: row.haplogroup for sample, row in rows.items()} == {
        "bam": "B4'5",
        "fasta": "B4'5",
        "vcf": "B4'5",
    }


def sweep(tree_type: str) -> dict[str, tuple[str, list[str]]]:
    """Every resolved node of the tree: its BAM round trip, by node."""
    tree = _classifier(tree_type).phylotree
    nodes = [
        node
        for node, haplotype in sorted(all_haplotypes(tree_type).items())
        if not haplotype.unresolved and tree.get_haplogroup(node) is not None
    ]
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        results = list(pool.map(_bam_round_trip, [tree_type] * len(nodes), nodes, chunksize=8))
    return dict(zip(nodes, results, strict=True))


@pytest.mark.integration
@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_every_node_sequence_reads_as_the_node_from_bam(tree_type: str) -> None:
    results = sweep(tree_type)
    wrong = {node for node, result in results.items() if result != (node, [])}
    defects = set(MOVED_PAST_ITS_OWN_STATE[tree_type])
    assert wrong - defects == set(SPELLED_TWO_WAYS_BY_THE_TREE[tree_type])
