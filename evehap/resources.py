"""Where eveHap's bundled data is: the one place the package directory is found (TASKS.md I1).

Every bundled file (the trees, their weights, the rCRS and RSRS FASTA, NOTICE) is named
here, and every module takes its path from here. Paths are resolved, so a bundled file is
known by its path whatever link the package was reached through.
"""

from pathlib import Path

#: The installed package, ``evehap/``
PACKAGE_DIR = Path(__file__).resolve().parent
#: The bundled data, ``evehap/data/``; ``evehap download`` writes here by default
DATA_DIR = PACKAGE_DIR / "data"
#: The bundled trees and their weights
PHYLOTREE_DIR = DATA_DIR / "phylotree"
#: The bundled rCRS, which every input is read against; ``core.roots.rcrs_sequence`` reads it
RCRS_FASTA = DATA_DIR / "reference" / "rCRS.fasta"
#: The bundled RSRS FASTA: a file for users; samples are always read against rCRS
RSRS_FASTA = DATA_DIR / "reference" / "RSRS.fasta"
#: The provenance of the bundled data (TASKS.md E1)
NOTICE_FILE = DATA_DIR / "NOTICE"

#: Each bundled tree file's weights file, both in PHYLOTREE_DIR. The ``rsrs`` tree's is
#: Haplogrep's ``weights-rsrs.txt`` with eight states re-weighed by the branches on which
#: the tree reaches them (``scripts/make_rsrs_weights.py``, TASKS.md A44)
BUNDLED_TREE_WEIGHTS = {
    "tree-rcrs.xml": "weights-rcrs.txt",
    "tree-rsrs.xml": "weights-rsrs-branch-counts.txt",
    "tree-rcrs17.xml": "weights-rcrs17.txt",
}


#: The weights file that scores reads below the depth floor in place of a bundled one, both
#: in PHYLOTREE_DIR (``evehap.core.classifier.WEIGHTS_MIN_READ_DEPTH``, TASKS.md A44):
#: Haplogrep's own file for the ``rsrs`` tree, as before 2.0
LOW_DEPTH_WEIGHTS = {"weights-rsrs-branch-counts.txt": "weights-rsrs.txt"}


def _bundled(tree_name: str, description: str) -> dict[str, Path | str]:
    """A bundled tree type: its tree, its own weights, the rCRS, and its description."""
    return {
        "tree": PHYLOTREE_DIR / tree_name,
        "weights": PHYLOTREE_DIR / BUNDLED_TREE_WEIGHTS[tree_name],
        "reference": RCRS_FASTA,
        "description": description,
    }


#: The bundled tree types (``--tree-type``): each one's tree, weights, reference and
#: description
TREE_TYPES: dict[str, dict[str, Path | str]] = {
    "rcrs": _bundled("tree-rcrs.xml", "PhyloTree 17 Forensic Update, rooted at rCRS"),
    "rsrs": _bundled("tree-rsrs.xml", "PhyloTree Build 17, rooted at RSRS"),
    # Build 17 itself on rCRS, Haplogrep 3's phylotree-rcrs (TASKS.md E6; bundled by the
    # owner's decision of 2026-12-10)
    "rcrs17": _bundled("tree-rcrs17.xml", "PhyloTree Build 17, rooted at rCRS"),
}
