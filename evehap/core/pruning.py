"""Tree-guided pruning of the Kulczynski scores (``KulczynskiScorer.score_all`` with
``use_pruning``): scores the most promising branches instead of every node. Classification
scores every node (``Classifier``), so that all ties are seen; this is for callers that
want a fast top list."""

import heapq
from typing import TYPE_CHECKING, List, Optional, Set, Tuple

from evehap.core.phylotree import PhyloNode
from evehap.core.profile import AlleleProfile

if TYPE_CHECKING:
    from evehap.core.scorer import KulczynskiScorer


def score_with_pruning(
    scorer: "KulczynskiScorer",
    profile: AlleleProfile,
    min_score: float = 0.15,
    top_n: int = 10,
) -> List[Tuple[str, float]]:
    """Score using tree-guided pruning instead of exhaustive search.

    Uses a low min_score (0.15) because for sparse data like microarrays,
    intermediate nodes on the path to the correct haplogroup can score low
    even when the terminal haplogroup scores high.

    Strategy:
    1. Start at root, score all immediate children
    2. Keep exploring children of nodes that score above min_score
    3. Use a priority queue to explore most promising branches first
    4. Early termination when we've explored enough high-scoring nodes

    This typically scores 50-200 haplogroups instead of 5000+, providing
    10-100x speedup for classification.

    Note: For rCRS trees where the root has few children (single reference
    haplogroup), pruning may not be effective. In such cases, we fall back
    to exhaustive search.

    Args:
        scorer: The scorer whose scores are pruned
        profile: Sample profile
        min_score: Minimum score to continue exploring children
        top_n: Number of top results to return

    Returns:
        List of (haplogroup, score) tuples sorted by score descending
    """
    # Find root node
    root_node = scorer.phylotree.get_root()
    if root_node is None:
        # Fallback to exhaustive if no root found
        return scorer.score_all(profile, top_n=top_n, use_pruning=False)

    # Walk down single-child chains to find the "real" root for pruning
    # (e.g., root -> mtMRCA -> L0/L1'2'3'4'5'6 in RSRS trees)
    start_node = root_node
    while len(start_node.children) == 1:
        start_node = start_node.children[0]

    # If we've descended to a leaf or very sparse tree, fall back to exhaustive
    if len(start_node.children) < 2:
        return scorer.score_all(profile, top_n=top_n, use_pruning=False)

    # Pre-compute sample info ONCE (major optimization)
    sample_info = scorer.precompute_sample_info(profile)

    scores: List[Tuple[str, float]] = []
    scored_count = 0

    # Priority queue: (negative_score, haplogroup, node)
    # Use negative score because heapq is a min-heap
    candidates: List[Tuple[float, str, PhyloNode]] = []
    visited: Set[str] = set()

    # Mark all ancestors as visited (we don't need to score them)
    ancestor: Optional[PhyloNode] = start_node
    while ancestor is not None:
        visited.add(ancestor.haplogroup)
        ancestor = ancestor.parent

    # Start with start_node's children
    for child in start_node.children:
        heapq.heappush(candidates, (0.0, child.haplogroup, child))

    # Best scores found so far (for early termination)
    best_scores: List[Tuple[float, str]] = []

    while candidates:
        # Get most promising node (highest score = most negative priority)
        neg_parent_score, hg_name, node = heapq.heappop(candidates)

        if hg_name in visited:
            continue
        visited.add(hg_name)

        # Score this node using pre-computed sample info
        score = scorer.score(profile, node, sample_info=sample_info)
        scored_count += 1

        if score > 0:
            scores.append((hg_name, score))
            heapq.heappush(best_scores, (score, hg_name))
            if len(best_scores) > top_n * 2:
                heapq.heappop(best_scores)

        # Explore children if score is promising
        if score >= min_score:
            for child in node.children:
                if child.haplogroup not in visited:
                    # Priority = negative score (higher score = higher priority)
                    heapq.heappush(candidates, (-score, child.haplogroup, child))

        # Early termination: if we have enough very high-quality results
        # Only terminate early if we have truly excellent matches
        if len(best_scores) >= top_n:
            min_best = best_scores[0][0]  # Smallest score in top N
            # Only terminate if all top_n scores are > 0.8 and we've scored many nodes
            if min_best > 0.8 and scored_count > 500:
                # We have excellent results, safe to stop
                break

    if not scores:
        return []

    # Sort by score descending
    scores.sort(key=lambda x: x[1], reverse=True)

    return scores[:top_n]
