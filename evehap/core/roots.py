"""Root sequences of the bundled PhyloTree XML trees.

The rCRS tree is rooted at rCRS. The RSRS tree is rooted at the Reconstructed Sapiens
Reference Sequence, which is not bundled; it is derived from the bundled rCRS tree,
whose path from rCRS to ``mt-MRCA`` is substitutions only. (Replaying the RSRS tree's
path to ``H2a2a1`` from that root gives rCRS back; ``tests/test_core/test_roots.py``.)
"""

from functools import lru_cache
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
RCRS_FASTA = DATA_DIR / "reference" / "rCRS.fasta"
RCRS_TREE = DATA_DIR / "phylotree" / "tree-rcrs.xml"

# Name of the top haplogroup of an RSRS-rooted PhyloTree XML file
RSRS_TREE_ROOT_NAME = "mtMRCA"
# The rCRS tree's node that corresponds to the RSRS root
RSRS_ROOT_IN_RCRS_TREE = "mt-MRCA"


@lru_cache(maxsize=None)
def rcrs_sequence() -> str:
    """The bundled rCRS sequence, upper case.

    Raises:
        ValueError: If the bundled FASTA holds no sequence
    """
    lines = RCRS_FASTA.read_text().splitlines()
    sequence = "".join(line.strip() for line in lines if not line.startswith(">")).upper()
    if not sequence:
        raise ValueError(f"no sequence in {RCRS_FASTA}")
    return sequence


@lru_cache(maxsize=None)
def rsrs_root_sequence() -> str:
    """The RSRS root sequence, derived from the bundled rCRS tree.

    Raises:
        ValueError: If the rCRS tree's path to mt-MRCA is not substitutions only
    """
    from evehap.core.phylotree import Phylotree
    from evehap.core.polys import SUBSTITUTION

    reference = rcrs_sequence()
    tree = Phylotree.load_xml(str(RCRS_TREE), root_sequence=reference)
    node = tree.get_haplogroup(RSRS_ROOT_IN_RCRS_TREE)
    if node is None:
        raise ValueError(f"{RSRS_ROOT_IN_RCRS_TREE} not found in {RCRS_TREE}")
    root = list(reference)
    for mutation in tree.expected_mutations(node):
        if mutation.kind != SUBSTITUTION:
            raise ValueError(f"path to {RSRS_ROOT_IN_RCRS_TREE} has a non-substitution: {mutation}")
        root[mutation.position - 1] = mutation.derived
    return "".join(root)


def root_sequence_for(top_haplogroup: str) -> str:
    """Root sequence of a PhyloTree XML tree, from the name of its top haplogroup."""
    if top_haplogroup == RSRS_TREE_ROOT_NAME:
        return rsrs_root_sequence()
    return rcrs_sequence()
