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
    start_node = _pruning_start(scorer)
    if start_node is None:
        return scorer.score_all(profile, top_n=top_n, use_pruning=False)
    scores = _best_first_scores(scorer, profile, start_node, min_score, top_n)
    # Sort by score descending
    scores.sort(key=lambda x: x[1], reverse=True)
    return scores[:top_n]


#: Early termination: stop once the top_n best scores all exceed this ...
EXCELLENT_SCORE = 0.8
#: ... and more than this many nodes were scored
MIN_SCORED_BEFORE_STOP = 500


def _pruning_start(scorer: "KulczynskiScorer") -> Optional[PhyloNode]:
    """The node whose children the search starts from: the root, down its single-child
    chain (root -> mtMRCA -> L0/L1'2'3'4'5'6 in RSRS trees); None (search exhaustively)
    if there is no root or that node has fewer than two children."""
    root_node = scorer.phylotree.get_root()
    if root_node is None:
        return None
    start_node = root_node
    while len(start_node.children) == 1:
        start_node = start_node.children[0]
    if len(start_node.children) < 2:
        return None
    return start_node


def _start_frontier(start_node: PhyloNode) -> Tuple[List[Tuple[float, str, PhyloNode]], Set[str]]:
    """The priority queue (negative score, haplogroup, node; heapq is a min-heap) of the
    start node's children, and the visited set: the start node and its ancestors, which
    need no score."""
    visited: Set[str] = set()
    ancestor: Optional[PhyloNode] = start_node
    while ancestor is not None:
        visited.add(ancestor.haplogroup)
        ancestor = ancestor.parent
    candidates: List[Tuple[float, str, PhyloNode]] = []
    for child in start_node.children:
        heapq.heappush(candidates, (0.0, child.haplogroup, child))
    return candidates, visited


def _best_first_scores(
    scorer: "KulczynskiScorer",
    profile: AlleleProfile,
    start_node: PhyloNode,
    min_score: float,
    top_n: int,
) -> List[Tuple[str, float]]:
    """Every positive score met while exploring, most promising branch first, the
    children of nodes scoring at least ``min_score``, in the order scored."""
    sample_info = scorer.precompute_sample_info(profile)  # once, for every node
    candidates, visited = _start_frontier(start_node)
    scores: List[Tuple[str, float]] = []
    best_scores: List[Tuple[float, str]] = []  # min-heap of the best 2 * top_n
    scored_count = 0
    while candidates:
        _, hg_name, node = heapq.heappop(candidates)
        if hg_name in visited:
            continue
        visited.add(hg_name)
        score = scorer.score(profile, node, sample_info=sample_info)
        scored_count += 1
        if score > 0:
            scores.append((hg_name, score))
            heapq.heappush(best_scores, (score, hg_name))
            if len(best_scores) > top_n * 2:
                heapq.heappop(best_scores)
        if score >= min_score:
            for child in node.children:
                if child.haplogroup not in visited:
                    heapq.heappush(candidates, (-score, child.haplogroup, child))
        if _excellent_enough(best_scores, scored_count, top_n):
            break
    return scores


def _excellent_enough(best_scores: List[Tuple[float, str]], scored_count: int, top_n: int) -> bool:
    """Whether the search may stop: top_n scores found, the least of them above
    EXCELLENT_SCORE, and more than MIN_SCORED_BEFORE_STOP nodes scored."""
    if len(best_scores) < top_n:
        return False
    return best_scores[0][0] > EXCELLENT_SCORE and scored_count > MIN_SCORED_BEFORE_STOP
