"""Degraded input is called at the truth, an ancestor of it, or NA (TASKS.md A1).

Error-free samples built from the tree lose most of their positions: N-masked FASTA and BAMs
keeping a fraction of their reads. Whatever is left, a call must not name a node the sample
does not belong to (a descendant of the truth or another branch). Ancestors are phylogenetic:
on the rCRS tree, written rooted at rCRS, L3 is an ancestor of N, not its child.
"""

from __future__ import annotations

import json
import random
from pathlib import Path

import pysam
import pytest

from tests.truth.bam_writer import write_bam
from tests.truth.cli import CallRow, classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.selection import random_simple_nodes
from tests.truth.tree import load_tree
from tests.truth.writers import write_fasta

#: Fractions of the genome shown (FASTA) or of the reads kept (BAM written at depth 1)
LEVELS = (0.5, 0.1, 0.02)
NODES_PER_TREE = 8
#: Named nodes on both trees, substitutions only so that a masked FASTA keeps rCRS length
BACKBONE = ("H1", "J1c2", "U5b1", "K1a")
FRAGMENT = 60


def _nodes(tree_type: str) -> tuple[str, ...]:
    return BACKBONE + random_simple_nodes(tree_type)[:NODES_PER_TREE]


def _masked(sequence: str, keep: float, rng: random.Random) -> str:
    """``sequence`` with N outside random 60-bp fragments covering ``keep`` of it."""
    shown = [False] * len(sequence)
    target = int(len(sequence) * keep)
    count = 0
    while count < target:
        start = rng.randrange(len(sequence))
        for i in range(start, min(len(sequence), start + FRAGMENT)):
            count += not shown[i]
            shown[i] = True
    return "".join(b if shown[i] else "N" for i, b in enumerate(sequence))


def _fasta(directory: Path, sample_id: str, tree_type: str, node: str, keep: float) -> Path:
    rng = random.Random(f"{sample_id}-{tree_type}-{keep}")
    sequence = _masked(all_haplotypes(tree_type)[node].sequence(), keep, rng)
    return write_fasta(directory / f"{sample_id}.fasta", [(sample_id, sequence)])


def _bam(directory: Path, sample_id: str, tree_type: str, node: str, keep: float) -> Path:
    full = write_bam(directory / f"{sample_id}.full.bam", all_haplotypes(tree_type)[node], depth=1)
    rng = random.Random(f"{sample_id}-{tree_type}-{keep}")
    path = directory / f"{sample_id}.bam"
    with pysam.AlignmentFile(str(full)) as source:
        with pysam.AlignmentFile(str(path), "wb", template=source) as out:
            for read in source:
                if rng.random() < keep:
                    out.write(read)
    pysam.index(str(path))
    return path


def _misplaced(tree_type: str, truths: dict, rows: dict) -> dict:
    tree = load_tree(tree_type)
    return {
        truth: (rows[sid].haplogroup, rows[sid].quality)
        for sid, truth in truths.items()
        if rows[sid].haplogroup != "NA"
        and rows[sid].haplogroup not in tree.phylogenetic_ancestors_or_self(truth)
    }


@pytest.mark.parametrize("keep", LEVELS)
@pytest.mark.parametrize(
    "writer",
    # An N-masked FASTA is aligned (N counts as a difference), seconds a sample: backbone only
    [pytest.param(_fasta, marks=pytest.mark.slow), _bam],
    ids=["fasta", "bam"],
)
@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_degraded_calls_are_the_truth_or_an_ancestor(tmp_path, tree_type, writer, keep):
    nodes = BACKBONE if writer is _fasta else _nodes(tree_type)
    truths = {f"d{i:02d}": node for i, node in enumerate(nodes)}
    paths = [writer(tmp_path, sid, tree_type, node, keep) for sid, node in truths.items()]
    run = classify(paths, tree_type)
    rows: dict[str, CallRow] = run.by_sample()
    assert sorted(rows) == sorted(truths), run.stderr
    assert _misplaced(tree_type, truths, rows) == {}


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_backed_off_call_says_so(tmp_path, tree_type):
    """A tenth of the reads kept: the best-scoring node is often unsupported, and the row
    that stops above it says so. The JSON lists every node tied for the best score, and
    names the node the back-off started from (the best node, or the tied nodes' common
    ancestor) when the call is above it."""
    truths = {f"d{i:02d}": node for i, node in enumerate(_nodes(tree_type))}
    paths = [_bam(tmp_path, sid, tree_type, node, 0.1) for sid, node in truths.items()]
    run = classify(paths, tree_type, ["--output-format", "json"])
    results = json.loads(run.stdout)
    backed_off = [r for r in results if "BACKED_OFF" in r["warnings"]]
    assert backed_off
    for result in backed_off:
        assert result["best_haplogroups"]
        assert result["haplogroup"] not in result["best_haplogroups"]
        assert result["backed_off_from"] != result["haplogroup"]
    for result in results:
        if result not in backed_off:
            assert (result["backed_off_from"], result["best_haplogroups"]) == (None, [])
