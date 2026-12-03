"""Root sequences of PhyloTree XML trees, and the check that a tree fits its root.

Where the roots come from:

- The rCRS tree is rooted at rCRS, read from the bundled ``rCRS.fasta``.
- The RSRS tree is rooted at the Reconstructed Sapiens Reference Sequence. RSRS.fasta
  is not bundled (its source, phylotree.org, states no licence) and is not downloaded.
  The root is derived instead from the bundled rCRS tree: its path from rCRS to
  ``mt-MRCA`` is substitutions only, and applying them to rCRS gives the RSRS root.
  Compared once with the published RSRS FASTA, the derived root differs only at
  523-524, which that FASTA writes as ``N``, and at the hotspot 16519, which neither
  tree carries.

The check: a tree that contains the rCRS-identical haplogroup ``H2a2a1`` must, replayed
from its root, give that node no difference from rCRS. ``verify_polarity`` raises
``RootSequenceError`` otherwise, so a wrong root fails the load instead of skewing
every call. For a user-supplied tree (``--tree``) the root is chosen by the name of
its top haplogroup: ``mtMRCA`` means RSRS, ``H2a2a1`` means rCRS. Any other top name
is assumed rCRS-rooted with a warning, and the check runs if the tree has ``H2a2a1``;
without it the root cannot be verified and a second warning says so.
"""

import warnings
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING, Optional

from evehap.core.expected import Polarity, make_polarity

if TYPE_CHECKING:
    from evehap.core.phylotree import Phylotree

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
RCRS_FASTA = DATA_DIR / "reference" / "rCRS.fasta"
RCRS_TREE = DATA_DIR / "phylotree" / "tree-rcrs.xml"

# Name of the top haplogroup of an RSRS-rooted PhyloTree XML file
RSRS_TREE_ROOT_NAME = "mtMRCA"
# The rCRS tree's node that corresponds to the RSRS root
RSRS_ROOT_IN_RCRS_TREE = "mt-MRCA"
# The haplogroup whose sequence is rCRS, in both trees
RCRS_HAPLOGROUP = "H2a2a1"
# Differences from rCRS listed in an error message
DIFFERENCES_SHOWN = 10


class RootSequenceError(ValueError):
    """A tree does not replay to rCRS at its rCRS-identical haplogroup."""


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
    """The RSRS root sequence, derived from the bundled rCRS tree (see module docstring).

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


def resolve_polarity(top_haplogroup: str, root_sequence: Optional[str]) -> Polarity:
    """Root sequence for a tree, against the bundled rCRS.

    Args:
        top_haplogroup: Name of the tree's top haplogroup
        root_sequence: Root given by the caller; None to choose from the top name
    """
    if root_sequence is None:
        if top_haplogroup == RSRS_TREE_ROOT_NAME:
            root_sequence = rsrs_root_sequence()
        else:
            if top_haplogroup != RCRS_HAPLOGROUP:
                warnings.warn(
                    f"tree root {top_haplogroup!r} is not {RCRS_HAPLOGROUP!r} (rCRS) or "
                    f"{RSRS_TREE_ROOT_NAME!r} (RSRS); assuming the tree is rooted at rCRS",
                    stacklevel=3,
                )
            root_sequence = rcrs_sequence()
    return make_polarity(root_sequence, rcrs_sequence())


def verify_polarity(tree: "Phylotree", top_haplogroup: str) -> None:
    """Check that the tree's rCRS haplogroup replays to rCRS from the tree's root.

    Raises:
        RootSequenceError: If it does not
    """
    node = tree.get_haplogroup(RCRS_HAPLOGROUP)
    if node is None:
        if top_haplogroup not in (RCRS_HAPLOGROUP, RSRS_TREE_ROOT_NAME):
            warnings.warn(
                f"tree has no {RCRS_HAPLOGROUP}; its root sequence cannot be verified",
                stacklevel=3,
            )
        return
    differences = tree.expected_mutations(node)
    if differences:
        shown = ", ".join(str(m) for m in differences[:DIFFERENCES_SHOWN])
        raise RootSequenceError(
            f"{RCRS_HAPLOGROUP} does not replay to rCRS from the root assumed for a tree "
            f"rooted at {top_haplogroup!r}: {len(differences)} differences ({shown})"
        )
