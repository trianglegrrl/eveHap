"""Haplogrep3-format mutation weights (phylogenetic weights) for the Kulczynski scorer."""

from pathlib import Path
from typing import Dict, Optional


def load_mutation_weights(weights_path: Optional[str] = None) -> Dict[str, float]:
    """Load mutation weights from Haplogrep3-format weights file.

    Format: MUTATION<tab>WEIGHT1<tab>WEIGHT2<tab>...
    We use the first weight column.

    Args:
        weights_path: Path to weights file. If None, uses bundled default.

    Returns:
        Dict mapping mutation strings (e.g., "73G", "263G") to weights.
    """
    weights: Dict[str, float] = {}

    if weights_path is None:
        # Use bundled weights file
        # Try package data directory first, then project data directory
        module_dir = Path(__file__).parent.parent
        project_dir = Path(__file__).parent.parent.parent

        # Try both RSRS and rCRS weights files
        for weights_name in ["weights-rsrs.txt", "weights-rcrs.txt", "weights.txt"]:
            for base_dir in [module_dir, project_dir]:
                candidate = base_dir / "data" / "phylotree" / weights_name
                if candidate.exists():
                    weights_path = str(candidate)
                    break
            if weights_path:
                break

    if weights_path is None:
        return weights

    path = Path(weights_path)
    if not path.exists():
        return weights

    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split("\t")
            if len(parts) >= 2:
                mutation = parts[0].strip()
                # Remove backmutation marker (!) for lookup
                mutation_clean = mutation.rstrip("!")
                try:
                    weight = float(parts[1])
                    weights[mutation_clean] = weight
                    # Also store with backmutation marker
                    if mutation.endswith("!"):
                        weights[mutation] = weight
                except ValueError:
                    continue

    return weights
