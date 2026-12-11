"""A node's own sequence, read back through the FASTA adapter, is the node (TASKS.md A21).

Before the tree-spelling step 98 rCRS-tree and 80 RSRS-tree nodes were read differently at
a tree site, because the aligner writes an indel beside a substitution in a repeat another
way (T2f's 8270T + 8281-8289d as 8270-8278d), and 31 and 22 were called as another node.
The sample below covers every cluster where that happened (at least one node each, up to
five), the wrongly called nodes first. The sweep over every node is marked ``integration``
(deselected by default, about 5 minutes per tree on 16 cores).

One node stays read differently, because the tree's states give its sequence two ways:
L1c2b1c (RSRS tree; its 5894d + 5899.1C is the same sequence as B6a's 5894C; called as
itself).

L2b3a*2 (rCRS tree): its sequence is TTTTTCTC at 15940-15946, 15944.1C with 15945T. Every
insertion, the tree's and the sample's, is stored at its 3'-most placement in rCRS whatever
the node's or sample's own substitutions, so its keys are 15946.1C with 15945T, which a VCF
or HSD of it gives too; FASTA and BAM read the sequence as 15945.1T. The tree-spelling step
compares each tree combination's real sequence (its insertions not moved past its own
states, ``Phylotree.sequence_mutations``) and writes the stored keys, so every input calls
it L2b3a*2 (``MOVED_PAST_ITS_OWN_STATE``; it called L2b from FASTA before, TASKS.md A21).
"""

from __future__ import annotations

import os
from concurrent.futures import ProcessPoolExecutor
from functools import cache

import pysam
import pytest

from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import TREE_TYPES
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.polys import Insertion, state_of
from evehap.core.profile import AlleleProfile
from tests.truth.haplotype import all_haplotypes

SAMPLE = {
    "rcrs": (
        "A2af1b2", "B2*1", "B4d3", "B4d3a", "B4d3a*", "C1f", "C5b1a1", "L0d2b1b",
        "L0d2b1b*", "L1c1c", "L1c1c*1", "L1c1c*2", "L1c1c*3", "L1c2b1c", "L1c2b2*2",
        "L3b1a*1", "L3f3", "L5a", "L5a1", "L5a1a", "L5a1b", "L5a1b*", "M1a1d", "M39",
        "M62b1a", "M62b1a*", "M62b1a1", "N9b4", "R0a+60.1T", "T2f", "W5a1a1a", "W5b",
    ),
    "rsrs": (
        "A2af1b2", "B4d3", "B4d3a", "B4d3a1", "C1f", "C5b1a1", "L0d2b1b", "L1c1c", "L3f3",
        "L3f3a", "L3f3b", "L5a", "L5a1", "L5a1a", "L5a1b", "L5a1c", "L5b1", "L5b1a",
        "L5b1b", "M1a1d", "M39", "M39a", "M62b1a", "M62b1a1", "N9b4", "R0a+60.1T", "R24",
        "T2f", "T2f1", "W5a1a1a", "W5b", "W5b1",
    ),
}  # fmt: skip
# Node: its call
SPELLED_TWO_WAYS_BY_THE_TREE = {"rcrs": {}, "rsrs": {"L1c2b1c": "L1c2b1c"}}
# Nodes whose insertion is stored past one of their own substitutions (module docstring)
MOVED_PAST_ITS_OWN_STATE = {"rcrs": ("L2b3a*2",), "rsrs": ()}


@cache
def _classifier(tree_type: str) -> Classifier:
    config = TREE_TYPES[tree_type]
    tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    with pysam.FastaFile(str(config["reference"])) as fasta:
        reference = fasta.fetch(fasta.references[0])
    return Classifier(tree, reference=reference, weights_path=str(config["weights"]))


def _round_trip(tree_type: str, node: str) -> tuple[str, list[str]]:
    """The call for the node's own sequence read through the FASTA adapter, and the tree
    sites where the profile, in the tree's notation, differs from the node."""
    classifier = _classifier(tree_type)
    adapter = FASTAAdapter(reference_path=str(TREE_TYPES[tree_type]["reference"]))
    profile = adapter._profile(node, all_haplotypes(tree_type)[node].sequence())
    read = classifier.read_in_tree_notation(profile)
    return classifier.classify(profile).haplogroup, _misread(classifier, node, read)


def _misread(classifier: Classifier, node: str, profile: AlleleProfile) -> list[str]:
    scorer = classifier._scorer
    haplogroup = classifier.phylotree.get_haplogroup(node)
    assert haplogroup is not None, node
    expected = scorer.expected_states(haplogroup)
    inserted: dict[int, str] = {}
    for pos, key in sorted(expected):
        insertion = state_of(pos, key)
        if isinstance(insertion, Insertion):
            index, bases = insertion.index, insertion.bases
            so_far = inserted.get(pos, "")
            inserted[pos] = so_far[: index - 1] + bases + so_far[index - 1 + len(bases) :]
    wrong = []
    for pos, key in sorted(scorer._informative_states()):
        if isinstance(state_of(pos, key), Insertion):
            shown = profile.inserted_bases(pos)
            if shown is not None and shown != inserted.get(pos, ""):
                wrong.append(f"{pos}.{shown}")
            continue
        carried = scorer.carries(profile, pos, key)
        if carried is not None and carried != ((pos, key) in expected):
            wrong.append(f"{pos}{key}")
    return sorted(set(wrong))


@pytest.mark.parametrize(
    ("tree_type", "node"),
    [(tree_type, node) for tree_type, nodes in SAMPLE.items() for node in nodes],
)
def test_node_sequence_reads_as_the_node(tree_type: str, node: str) -> None:
    assert _round_trip(tree_type, node) == (node, [])


@pytest.mark.parametrize(
    ("tree_type", "node", "call"),
    [(t, n, c) for t, nodes in SPELLED_TWO_WAYS_BY_THE_TREE.items() for n, c in nodes.items()],
)
def test_a_sequence_the_tree_spells_two_ways_stays_as_read(
    tree_type: str, node: str, call: str
) -> None:
    called, misread = _round_trip(tree_type, node)
    assert called == call
    assert misread != []


@pytest.mark.parametrize(
    ("tree_type", "node"),
    [(tree_type, node) for tree_type, nodes in MOVED_PAST_ITS_OWN_STATE.items() for node in nodes],
)
def test_a_node_whose_insertion_is_moved_past_its_own_state_reads_as_the_node(
    tree_type: str, node: str
) -> None:
    assert _round_trip(tree_type, node) == (node, [])


@pytest.mark.integration
@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_every_node_sequence_reads_as_the_node(tree_type: str) -> None:
    tree = _classifier(tree_type).phylotree
    nodes = [
        node
        for node, haplotype in sorted(all_haplotypes(tree_type).items())
        if not haplotype.unresolved and tree.get_haplogroup(node) is not None
    ]
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        results = list(pool.map(_round_trip, [tree_type] * len(nodes), nodes, chunksize=8))
    wrong = {node for node, result in zip(nodes, results, strict=True) if result != (node, [])}
    assert wrong == set(SPELLED_TWO_WAYS_BY_THE_TREE[tree_type])


@pytest.mark.parametrize("input_format", ["fasta", "vcf", "hsd", "bam"])
def test_a_node_whose_insertion_is_moved_past_its_own_state_is_called_from_every_input(
    tmp_path, input_format: str
) -> None:
    """A fix to one side of the placement once traded FASTA for VCF and HSD (TASKS.md A21)."""
    from tests.truth.bam_writer import write_bam
    from tests.truth.cli import classify
    from tests.truth.writers import write_fasta, write_hsd, write_indexed_vcf

    for tree_type, nodes in MOVED_PAST_ITS_OWN_STATE.items():
        for node in nodes:
            hap = all_haplotypes(tree_type)[node]
            path = tmp_path / f"s.{input_format}"
            if input_format == "fasta":
                write_fasta(path, [("s", hap.sequence())])
            elif input_format == "vcf":
                path = write_indexed_vcf(tmp_path / "s.vcf.gz", "s", hap)
            elif input_format == "hsd":
                write_hsd(path, [("s", hap)])
            else:
                write_bam(path, hap, depth=10, left_align=True)
            run = classify([path], tree_type)
            assert run.exit_code == 0, run.stderr
            assert [row.haplogroup for row in run.rows] == [node], (tree_type, node)
