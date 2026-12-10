"""Haplogrep3-format mutation weights (phylogenetic weights) for the Kulczynski scorer.

Weights belong to a tree (TASKS.md A17): each bundled tree has its own bundled weights
file (``BUNDLED_TREE_WEIGHTS``); any other tree is scored with the weights it is loaded
with, or with none, every mutation then weighing the same.
"""

from pathlib import Path
from typing import Dict, Optional

#: Marks a back mutation in a weights file's mutation column
BACK_MUTATION_MARK = "!"

#: The package's tree and weights directory
BUNDLED_PHYLOTREE_DIR = Path(__file__).resolve().parent.parent / "data" / "phylotree"

#: Each bundled tree file's weights file, both in BUNDLED_PHYLOTREE_DIR
BUNDLED_TREE_WEIGHTS = {
    "tree-rcrs.xml": "weights-rcrs.txt",
    "tree-rsrs.xml": "weights-rsrs.txt",
    "tree-rcrs17.xml": "weights-rcrs17.txt",
}


def bundled_weights_path(tree_path: str) -> Optional[str]:
    """The weights file of ``tree_path`` if it is one of the package's own trees, else
    None. A copy of a bundled tree elsewhere is a custom tree."""
    tree = Path(tree_path).resolve()
    weights_name = BUNDLED_TREE_WEIGHTS.get(tree.name)
    if weights_name is None or tree.parent != BUNDLED_PHYLOTREE_DIR:
        return None
    return str(BUNDLED_PHYLOTREE_DIR / weights_name)


def load_mutation_weights(weights_path: str) -> Dict[str, float]:
    """Load mutation weights from Haplogrep3-format weights file.

    Format: MUTATION<tab>WEIGHT1<tab>WEIGHT2<tab>...
    We use the first weight column.

    Args:
        weights_path: Path to the weights file

    Returns:
        Dict mapping mutation strings (e.g., "73G", "263G") to weights.

    Raises:
        FileNotFoundError: If there is no file at ``weights_path``
    """
    path = Path(weights_path)
    if not path.is_file():
        raise FileNotFoundError(f"Weights file not found: {weights_path}")
    return _read_weights(path)


def _read_weights(path: Path) -> Dict[str, float]:
    """Each mutation's weight: the first weight column of its line, or of its last line if
    it has several. A back mutation (``X!``) is its own key: it does not
    overwrite its forward mutation's weight (``X``, TASKS.md A17), but gives ``X`` its
    weight when ``X`` has no line of its own (the RSRS tree's file lists 152C! and 146C!
    only). A line without a weight, or whose weight is not a number, is skipped, as are
    blank and ``#`` lines."""
    weights: Dict[str, float] = {}
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            mutation = parts[0].strip()
            try:
                weight = float(parts[1])
            except ValueError:
                continue
            weights[mutation] = weight
    for mutation, weight in list(weights.items()):
        if mutation.endswith(BACK_MUTATION_MARK):
            weights.setdefault(mutation[: -len(BACK_MUTATION_MARK)], weight)
    return weights
