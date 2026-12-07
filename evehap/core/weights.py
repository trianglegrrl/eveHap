"""Haplogrep3-format mutation weights (phylogenetic weights) for the Kulczynski scorer."""

from pathlib import Path
from typing import Dict, Optional

#: Marks a back mutation in a weights file's mutation column
BACK_MUTATION_MARK = "!"

#: Weights files tried, in order, when no path is given
DEFAULT_WEIGHTS_NAMES = ("weights-rsrs.txt", "weights-rcrs.txt", "weights.txt")


def load_mutation_weights(weights_path: Optional[str] = None) -> Dict[str, float]:
    """Load mutation weights from Haplogrep3-format weights file.

    Format: MUTATION<tab>WEIGHT1<tab>WEIGHT2<tab>...
    We use the first weight column.

    Args:
        weights_path: Path to weights file. If None, uses bundled default.

    Returns:
        Dict mapping mutation strings (e.g., "73G", "263G") to weights.
    """
    if weights_path is None:
        weights_path = _default_weights_path()
    if weights_path is None:
        return {}
    path = Path(weights_path)
    if not path.exists():
        return {}
    return _read_weights(path)


def _default_weights_path() -> Optional[str]:
    """The bundled weights file: the first of DEFAULT_WEIGHTS_NAMES found in the package
    data directory, then the project data directory; None if there is none."""
    module_dir = Path(__file__).parent.parent
    project_dir = Path(__file__).parent.parent.parent
    for weights_name in DEFAULT_WEIGHTS_NAMES:
        for base_dir in [module_dir, project_dir]:
            candidate = base_dir / "data" / "phylotree" / weights_name
            if candidate.exists():
                return str(candidate)
    return None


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
