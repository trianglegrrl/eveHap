"""Degraded input is called at the truth, an ancestor of it, or NA (TASKS.md A1).

Error-free samples built from the tree lose most of their positions: N-masked FASTA and BAMs
keeping a fraction of their reads. Whatever is left, a call must not name a node the sample
does not belong to (a descendant of the truth or another branch). Ancestors are phylogenetic:
on the rCRS tree, written rooted at rCRS, L3 is an ancestor of N, not its child.
"""

from __future__ import annotations

import dataclasses
import json
import random
from pathlib import Path

import pysam
import pytest

from evehap.core.reported import CONFIDENCE_DECIMALS, HIGH_QUALITY_SCORE
from tests.truth.bam_writer import write_bam
from tests.truth.cli import CallRow, classify
from tests.truth.floors import placements
from tests.truth.haplotype import all_haplotypes, rcrs_sequence
from tests.truth.selection import random_simple_nodes
from tests.truth.tree import load_tree
from tests.truth.writers import write_fasta, write_indexed_vcf

#: Fractions of the genome shown (FASTA) or of the reads kept (BAM written at depth 1)
LEVELS = (0.5, 0.1, 0.02)
NODES_PER_TREE = 8
#: Named nodes on both trees, substitutions only so that a masked FASTA keeps rCRS length
BACKBONE = ("H1", "J1c2", "U5b1", "K1a")
FRAGMENT = 60

#: Regression floors, not targets (tests/truth/floors.py): (fewest exact calls, fewest calls
#: made, most mean levels above the truth over ancestor calls) per (tree, input, fraction
#: kept). Measured on ac015b1 and again after the G9/A1 fixes, unchanged
#: (exact/called/levels): rcrs fasta 2/4/2.5, 0/4/5.0, 0/3/9.7; rcrs bam 7/12/1.4,
#: 1/12/6.5, 1/6/7.4; rsrs fasta 3/4/1.0, 0/4/5.8, 0/3/8.3; rsrs bam 8/12/2.0, 0/12/5.0,
#: 0/8/7.0. Margin: one exact call (none below 1), one call made on 12 samples (none on 4),
#: half a level; a classifier one level more cautious fails every row. After A26 (an
#: unconfirmed root is NA) one row moved: rsrs fasta 0.1 0/4/5.8 -> 0/3/3.7 (a root call
#: became NA), floor set to 0/3/4.2. With two states required below an unobserved branch
#: in read input (TASKS.md A25) the BAM rows moved: rcrs 6/12/2.8, 0/11/8.1, 0/2/10.5;
#: rsrs 7/12/2.8, 0/11/9.1, 0/1/11.0; floors set with the same margins, except rsrs 0.02,
#: whose one call made is kept as its floor: with the margin it would be 0, and a
#: classifier answering NA for all would pass. The inputs are seeded, so only a change to
#: the classifier moves these counts. Wrong calls need no ceiling here: the test allows
#: none (``_misplaced``).
FLOORS = {
    ("rcrs", "fasta", 0.5): (1, 4, 3.0),
    ("rcrs", "fasta", 0.1): (0, 4, 5.5),
    ("rcrs", "fasta", 0.02): (0, 3, 10.2),
    ("rcrs", "bam", 0.5): (5, 11, 3.3),
    ("rcrs", "bam", 0.1): (0, 10, 8.6),
    ("rcrs", "bam", 0.02): (0, 1, 11.0),
    ("rsrs", "fasta", 0.5): (2, 4, 1.5),
    ("rsrs", "fasta", 0.1): (0, 3, 4.2),
    ("rsrs", "fasta", 0.02): (0, 3, 8.9),
    ("rsrs", "bam", 0.5): (6, 11, 3.3),
    ("rsrs", "bam", 0.1): (0, 10, 9.6),
    ("rsrs", "bam", 0.02): (0, 1, 11.5),
}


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
    found = placements(tree_type, truths, {s: row.haplogroup for s, row in rows.items()})
    exact, called, levels = FLOORS[(tree_type, "fasta" if writer is _fasta else "bam", keep)]
    assert found.exact >= exact, found
    assert found.called >= called, found
    assert found.mean_levels_above <= levels, found


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_a_backed_off_call_says_so(tmp_path, tree_type):
    """A tenth of the reads kept: the best-scoring node is often unsupported, and the row
    that stops above it says so. The JSON lists every node tied for the best score, and
    names the node the back-off started from: the tied nodes' common ancestor when the call
    is above it, else the best node."""
    truths = {f"d{i:02d}": node for i, node in enumerate(_nodes(tree_type))}
    paths = [_bam(tmp_path, sid, tree_type, node, 0.1) for sid, node in truths.items()]
    run = classify(paths, tree_type, ["--output-format", "json"])
    results = json.loads(run.stdout)
    backed_off = [r for r in results if "BACKED_OFF" in r["warnings"]]
    assert backed_off
    for result in backed_off:
        assert result["best_haplogroups"]
        assert result["haplogroup"] not in result["best_haplogroups"]
        assert result["backed_off_from"] not in (None, result["haplogroup"])
    for result in results:
        if result not in backed_off and result["backed_off_to"] is None:
            assert result["backed_off_from"] is None
            assert result["best_haplogroups"] == []


#: Full VCFs of a node with two path substitutions reverted and three private transitions
#: (a simulated set): (tree, node, reverted, private, call). Before G9's fix the
#: first two printed the lineage's fraction as expected, 0.96 "high", above the best-scoring
#: node's own score (0.73 for H22, 0.85 for H5a7). The last two have their own branch well
#: supported and the best node scoring over 0.9: "high" until backed-off calls were capped
#: at "medium" (0.954 and 0.994). Since a VCF is scored with the same 0.5/0.5 formula as
#: any input (TASKS.md A17), the first two are no longer backed off: H and H5a themselves
#: score best (0.747 and 0.813), so the same calls are "medium" on their own scores.
#: A full VCF is complete input, whose branches are tested by count (TASKS.md A42), so the
#: last two revert half of the node's own branch, read from the tree files: three of
#: B5b3's six sites (189G, 203A, 2626C, 6962A, 8856A, 10103G; the same on both trees).
#: With two of B5b3's reverted, and one of L1c2b2's three (8567C, 13269G, 16320T; 12705 is
#: higher on its path), as this list had them, the nodes themselves are the calls now
#: (COUNTED). L1c2b2 with two of its three reverted is L1c2b, which then scores best: no
#: back-off, so the RSRS tree's case is B5b3 too.
PERTURBED = [
    ("rcrs", "H22", (15326, 16227), (1990, 12727, 14564), "H"),
    ("rsrs", "H5a7", (15175, 750), (1772, 5784, 4896), "H5a"),
    ("rcrs", "B5b3", (2626, 189, 203), (3720, 15054, 4959), "B5b"),
    ("rsrs", "B5b3", (2626, 189, 203), (9453, 10378, 6130), "B5b"),
]
#: (tree, node, reverted, private): more of the node's own branch shown than reverted
COUNTED = [
    ("rcrs", "B5b3", (2626, 189), (3720, 15054, 4959)),
    ("rsrs", "L1c2b2", (12705, 13269), (9453, 10378, 6130)),
]
#: Of PERTURBED, the calls that are the best-scoring node, not backed off
BEST_SCORING = ("H22", "H5a7")
TRANSITIONS = {"A": "G", "G": "A", "C": "T", "T": "C"}


def _perturbed_row(tmp_path, tree_type, node, reverted, private) -> dict:
    """The JSON row of a full VCF of ``node`` with the path substitutions ``reverted`` put
    back to rCRS's base and a transition at each ``private`` position."""
    hap = all_haplotypes(tree_type)[node]
    rcrs = rcrs_sequence()
    subs = {p: b for p, b in hap.substitutions if p not in reverted}
    subs.update({p: TRANSITIONS[rcrs[p - 1]] for p in private})
    perturbed = dataclasses.replace(hap, substitutions=tuple(sorted(subs.items())))
    path = write_indexed_vcf(tmp_path / "s.vcf.gz", "s", perturbed)
    rows: list[dict] = json.loads(classify([path], tree_type, ["--output-format", "json"]).stdout)
    (result,) = rows
    return result


@pytest.mark.slow
@pytest.mark.parametrize(("tree_type", "node", "reverted", "private"), COUNTED)
def test_a_full_vcf_showing_more_of_a_branch_than_not_is_the_node(
    tmp_path, tree_type, node, reverted, private
):
    """TASKS.md A42: a full VCF is complete input, and four of B5b3's six sites, or two
    of L1c2b2's three, are more than the sites against."""
    assert _perturbed_row(tmp_path, tree_type, node, reverted, private)["haplogroup"] == node


@pytest.mark.slow
@pytest.mark.parametrize(("tree_type", "node", "reverted", "private", "call"), PERTURBED)
def test_a_backed_off_call_is_no_more_certain_than_the_best_scoring_node(
    tmp_path, tree_type, node, reverted, private, call
):
    """TASKS.md G9: the confidence of a backed-off call describes its own branch and is
    never above the best-scoring node's score (listed among the alternatives, since the
    call is not one of the best nodes): a vaguer call must not look more certain than the
    precise one the same evidence ranked first. Nor is it 0: its own branch is supported."""
    result = _perturbed_row(tmp_path, tree_type, node, reverted, private)
    assert result["haplogroup"] == call
    if node in BEST_SCORING:
        assert "BACKED_OFF" not in result["warnings"]
        assert 0 < result["confidence"] < HIGH_QUALITY_SCORE
        assert result["quality"] == "medium"
        return
    assert "BACKED_OFF" in result["warnings"]
    best = max(score for _, score in result["alternative_haplogroups"])
    # The confidence is reported at the step it is printed in (TASKS.md G13)
    assert 0 < result["confidence"] <= round(best, CONFIDENCE_DECIMALS)
    assert result["quality"] != "high"
