"""An indel in a repeat is one event wherever it is written (TASKS.md A13).

PhyloTree writes the 3' end of the repeat, normalised VCFs (``bcftools norm``, GATK) the 5'
end, and the FASTA aligner anywhere in between. Each node below has an insertion or deletion
in a repeat on its path and was called as its parent from a left-aligned VCF or a FASTA.
"""

from __future__ import annotations

import pytest

from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import write_fasta, write_indexed_vcf, write_left_aligned_vcf

NODES = {
    "rcrs": ("B4", "C4a'b'c", "H1c15", "R0a+60.1T", "I5a1", "T2f", "D4h3a3", "M37a", "N9b4"),
    "rsrs": (
        "B4",
        "C1",
        "C4a'b'c",
        "H1c15",
        "T2f",
        "I5a1",
        "K1c",
        "B4b'd'e'j",
        "D4h3a3a",
        "L3e1b",
        "M37a1",
        "M62b1a1",
        "N9b4",  # 16187d beside 16188T: the deletion must not move across the T
    ),
}


# The FASTA aligner describes these differently, not as a rotation of the tree's event:
# T2f and M62b1a1 carry 8270T next to 8281-8289d, and the aligner deletes 8270-8278
# instead (no substitution); N9b4's 16187d next to 16188T becomes 16189d; R0a+60.1T's
# 57C + 60.1T becomes 56.1C. Not a placement question, so normalisation cannot fix it
# (TASKS.md A21). All were wrong before normalisation too.
FASTA_ALIGNER_DEFECTS = {
    "rcrs": ("R0a+60.1T", "T2f", "N9b4"),
    "rsrs": ("T2f", "M62b1a1", "N9b4"),
}


def _right_vcf(path, sample_id, hap):
    return write_indexed_vcf(path.with_suffix(".vcf.gz"), sample_id, hap)


def _left_vcf(path, sample_id, hap):
    return write_left_aligned_vcf(path.with_suffix(".vcf.gz"), sample_id, hap)


def _fasta(path, sample_id, hap):
    return write_fasta(path.with_suffix(".fasta"), [(sample_id, hap.sequence())])


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize(
    "writer", [_right_vcf, _left_vcf, _fasta], ids=["vcf-phylotree", "vcf-left-aligned", "fasta"]
)
def test_indel_nodes_are_called_whatever_the_placement(tmp_path, tree_type, writer):
    nodes = NODES[tree_type]
    if writer is _fasta:
        nodes = tuple(n for n in nodes if n not in FASTA_ALIGNER_DEFECTS[tree_type])
    assert _wrong_calls(tmp_path, tree_type, writer, nodes) == {}


@pytest.mark.xfail(strict=True, reason="TASKS.md A21: FASTA aligner absorbs a substitution")
@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_fasta_aligner_describes_the_tree_event(tmp_path, tree_type):
    assert _wrong_calls(tmp_path, tree_type, _fasta, FASTA_ALIGNER_DEFECTS[tree_type]) == {}


def _wrong_calls(tmp_path, tree_type, writer, nodes):
    """{node: call} for each node's sample written by ``writer`` and not called as the node."""
    haps = all_haplotypes(tree_type)
    assert all(haps[n].insertions or haps[n].deletions for n in nodes)
    paths = [writer(tmp_path / f"n{i:02d}", f"n{i:02d}", haps[n]) for i, n in enumerate(nodes)]
    rows = classify(paths, tree_type).by_sample()
    calls = {node: rows[f"n{i:02d}"].haplogroup for i, node in enumerate(nodes)}
    return {n: c for n, c in calls.items() if c != n}
