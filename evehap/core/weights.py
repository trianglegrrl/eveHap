"""Haplogrep3-format mutation weights (phylogenetic weights) for the Kulczynski scorer.

Weights belong to a tree (TASKS.md A17): each bundled tree has its own bundled weights
file (``BUNDLED_TREE_WEIGHTS``); any other tree is scored with the weights it is loaded
with, or with none, every mutation then weighing the same.
"""

from pathlib import Path
from typing import TYPE_CHECKING

from evehap.resources import BUNDLED_TREE_WEIGHTS, LOW_DEPTH_WEIGHTS, PHYLOTREE_DIR

if TYPE_CHECKING:
    from evehap.core.phylotree import Phylotree

#: Marks a back mutation in a weights file's mutation column
BACK_MUTATION_MARK = "!"

#: The package's tree and weights directory, and each bundled tree file's weights file
#: there (``evehap.resources``)
BUNDLED_PHYLOTREE_DIR = PHYLOTREE_DIR


def bundled_weights_path(tree_path: str) -> str | None:
    """The weights file of ``tree_path`` if it is one of the package's own trees, else
    None. A copy of a bundled tree elsewhere is a custom tree."""
    tree = Path(tree_path).resolve()
    weights_name = BUNDLED_TREE_WEIGHTS.get(tree.name)
    if weights_name is None or tree.parent != BUNDLED_PHYLOTREE_DIR:
        return None
    return str(BUNDLED_PHYLOTREE_DIR / weights_name)


def low_depth_weights_path(weights_path: str) -> str | None:
    """The weights file that scores reads below the depth floor in place of
    ``weights_path`` (``LOW_DEPTH_WEIGHTS``, TASKS.md A44) if that is one of the package's
    own files and has one, else None. A copy of a bundled file elsewhere is a custom file."""
    weights = Path(weights_path).resolve()
    stand_in = LOW_DEPTH_WEIGHTS.get(weights.name)
    if stand_in is None or weights.parent != BUNDLED_PHYLOTREE_DIR:
        return None
    return str(BUNDLED_PHYLOTREE_DIR / stand_in)


def chosen_weights(
    phylotree: "Phylotree", weights_path: str | None, weights: dict[str, float] | None
) -> tuple[dict[str, float], str | None, bool]:
    """The weights a scorer of ``phylotree`` scores with, the file they were read from,
    and whether they are the tree's derived ones: a copy of the table ``weights`` if
    given, and then no file is read (TASKS.md H12); else the weights of the file at
    ``weights_path``, or of the tree's own file; else the tree's derived ones (A35), or
    none (A17).

    Raises:
        FileNotFoundError: If the weights file does not exist
    """
    if weights is not None:
        return dict(weights), None, False
    if weights_path is None:
        weights_path = phylotree.weights_path
    if weights_path is not None:
        return load_mutation_weights(weights_path), weights_path, False
    derived = phylotree.derived_weights
    return dict(derived or {}), None, derived is not None


def load_mutation_weights(weights_path: str) -> dict[str, float]:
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


def _read_weights(path: Path) -> dict[str, float]:
    """Each mutation's weight: the first weight column of its line, or of its last line if
    it has several. A back mutation (``X!``) is its own key: it does not
    overwrite its forward mutation's weight (``X``, TASKS.md A17), but gives ``X`` its
    weight when ``X`` has no line of its own (the RSRS tree's file lists 152C! and 146C!
    only). A line without a weight, or whose weight is not a number, is skipped, as are
    blank and ``#`` lines."""
    weights: dict[str, float] = {}
    with open(path, encoding="utf-8") as f:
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
