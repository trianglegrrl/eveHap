"""Root sequences of PhyloTree XML trees: which one a tree has, and the check that it fits.

Where the roots come from:

- rCRS is read from the bundled ``rCRS.fasta``.
- RSRS (the Reconstructed Sapiens Reference Sequence) is rCRS with the substitutions in
  ``RSRS_ROOT_DIFFERENCES``. RSRS.fasta is not bundled (its source, phylotree.org,
  states no licence). The differences are the bundled rCRS tree's path from rCRS to
  ``mt-MRCA``, substitutions only; a test checks that they still are. Compared once
  with the published RSRS FASTA, the result differs only at 523-524, which that FASTA
  writes as ``N``, and at the hotspot 16519, which neither tree carries.

How a tree's root is chosen (unless the caller gives one): by evidence, not by the top
node's name. Replaying every path from a candidate root, count the forward
substitutions whose letter is the state already present (``redundant_substitutions``).
A tree written against its true root has almost none; read from the other root, every
branch that restores a root difference looks redundant. The root with fewer wins; if
even that one has more than ``MAX_REDUNDANT_FRACTION`` of the tree's substitutions
redundant, the tree fits neither and the load fails.

The check: a tree that contains the rCRS-identical haplogroup ``H2a2a1`` must, replayed
from its root, give that node no difference from rCRS. ``verify_polarity`` raises
``RootSequenceError`` otherwise. Without ``H2a2a1`` a warning says the root cannot be
verified that way.
"""

import warnings
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING, Dict, Iterator, List, Optional, Tuple

from evehap.core.expected import Polarity, make_polarity
from evehap.core.polys import SUBSTITUTION
from evehap.errors import TreeError

if TYPE_CHECKING:
    from evehap.core.phylotree import PhyloNode, Phylotree

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
RCRS_FASTA = DATA_DIR / "reference" / "rCRS.fasta"

# The haplogroup whose sequence is rCRS, in both trees
RCRS_HAPLOGROUP = "H2a2a1"
# Differences from rCRS listed in an error message
DIFFERENCES_SHOWN = 10

# (position, RSRS base) where RSRS differs from rCRS: the bundled rCRS tree's path to
# mt-MRCA (tests/test_core/test_roots.py checks it against the tree)
RSRS_ROOT_DIFFERENCES: Tuple[Tuple[int, str], ...] = (
    (73, "G"),
    (146, "C"),
    (152, "C"),
    (195, "C"),
    (247, "A"),
    (263, "G"),
    (750, "G"),
    (769, "A"),
    (825, "A"),
    (1018, "A"),
    (1438, "G"),
    (2706, "G"),
    (2758, "A"),
    (2885, "C"),
    (3594, "T"),
    (4104, "G"),
    (4312, "T"),
    (4769, "G"),
    (7028, "T"),
    (7146, "G"),
    (7256, "T"),
    (7521, "A"),
    (8468, "T"),
    (8655, "T"),
    (8701, "G"),
    (8860, "G"),
    (9540, "C"),
    (10398, "G"),
    (10664, "T"),
    (10688, "A"),
    (10810, "C"),
    (10873, "C"),
    (10915, "C"),
    (11719, "A"),
    (11914, "A"),
    (12705, "T"),
    (13105, "G"),
    (13276, "G"),
    (13506, "T"),
    (13650, "T"),
    (14766, "T"),
    (15326, "G"),
    (16129, "A"),
    (16187, "T"),
    (16189, "C"),
    (16223, "T"),
    (16230, "G"),
    (16278, "T"),
    (16311, "C"),
)

# Largest share of a tree's forward substitutions that may restate the state already on
# the path, for the chosen root to count as fitting. Measured on the bundled trees
# (forward substitutions to the state already present / all forward substitutions):
#   rCRS tree: 20 / 16,429 (0.12%) from rCRS, 1,337 (8.1%) from RSRS
#   RSRS tree:  0 / 11,801 (0.00%) from RSRS,   216 (1.8%) from rCRS
# (an independent count, also over deletions: 52 vs 1,341 and 26 vs 220).
# 0.5% sits between the two by a factor of four on either side.
MAX_REDUNDANT_FRACTION = 0.005

RCRS_ROOT = "rCRS"
RSRS_ROOT = "RSRS"


class RootSequenceError(TreeError):
    """A tree does not fit its root: neither known root, or H2a2a1 is not rCRS."""


class RootNotInferredError(RootSequenceError):
    """A tree's substitutions do not tell its root: the caller must give it."""


@dataclass(frozen=True)
class Redundancy:
    """Forward substitutions to the state already present, out of all of them."""

    redundant: int
    total: int

    @property
    def fraction(self) -> float:
        return self.redundant / self.total if self.total else 0.0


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
    """The RSRS root sequence: rCRS with ``RSRS_ROOT_DIFFERENCES`` applied."""
    root = list(rcrs_sequence())
    for position, base in RSRS_ROOT_DIFFERENCES:
        root[position - 1] = base
    return "".join(root)


def _walk(tree: "Phylotree") -> Iterator[Tuple["PhyloNode", Dict[int, Tuple[str, ...]]]]:
    """Each node with the state history, per position, of the path above it."""
    History = Dict[int, Tuple[str, ...]]
    top = tree.root.children if tree.root else []
    stack: List[Tuple[PhyloNode, History]] = [(child, {}) for child in top]
    while stack:
        node, history = stack.pop()
        yield node, history
        stack.extend((child, _after(node, history)) for child in node.children)


def _after(node: "PhyloNode", history: Dict[int, Tuple[str, ...]]) -> Dict[int, Tuple[str, ...]]:
    """The history below ``node``: substitutions push a state, back mutations undo one."""
    updated = dict(history)
    for m in node.defining_mutations:
        if m.kind != SUBSTITUTION:
            continue
        states = updated.get(m.position, ())
        if m.is_backmutation and states and states[-1] == m.derived:
            updated[m.position] = states[:-1]
        else:
            updated[m.position] = states + (m.derived,)
    return updated


def redundant_substitutions(tree: "Phylotree", root: str) -> Redundancy:
    """Forward substitutions whose letter is the state already present, read from ``root``.

    Raises:
        TreeError: If a substitution lies beyond the root sequence
    """
    redundant = total = 0
    for node, history in _walk(tree):
        for m in node.defining_mutations:
            if m.kind != SUBSTITUTION or m.is_backmutation:
                continue
            if m.position > len(root):
                raise TreeError(f"tree position {m.position} is beyond the root sequence")
            states = history.get(m.position, ())
            current = states[-1] if states else root[m.position - 1]
            total += 1
            redundant += m.derived == current
            history = {**history, m.position: states + (m.derived,)}
    return Redundancy(redundant, total)


def choose_root(tree: "Phylotree") -> str:
    """The known root the tree's substitutions fit (see module docstring).

    Raises:
        RootNotInferredError: If the tree fits neither root
    """
    candidates = {RCRS_ROOT: rcrs_sequence(), RSRS_ROOT: rsrs_root_sequence()}
    fits = {name: redundant_substitutions(tree, seq) for name, seq in candidates.items()}
    # rCRS first, so it is kept when the tree cannot tell the two apart
    best = min(fits, key=lambda name: fits[name].redundant)
    if fits[best].fraction > MAX_REDUNDANT_FRACTION:
        shown = ", ".join(f"{n}: {f.redundant} of {f.total}" for n, f in fits.items())
        raise RootNotInferredError(
            f"tree fits neither root: too many substitutions restate the state already "
            f"present ({shown}; at most {MAX_REDUNDANT_FRACTION:.1%} allowed)"
        )
    return candidates[best]


def resolve_polarity(tree: "Phylotree", root_sequence: Optional[str]) -> Polarity:
    """Root and reference for a tree: the given root, else ``choose_root``."""
    root = root_sequence if root_sequence is not None else choose_root(tree)
    return make_polarity(root, rcrs_sequence())


def verify_polarity(tree: "Phylotree") -> None:
    """Check that the tree's rCRS haplogroup replays to rCRS from the tree's root.

    Raises:
        RootSequenceError: If it does not
    """
    node = tree.get_haplogroup(RCRS_HAPLOGROUP)
    if node is None:
        warnings.warn(
            f"tree has no {RCRS_HAPLOGROUP}; its root sequence cannot be verified",
            stacklevel=3,
        )
        return
    differences = tree.expected_mutations(node)
    if differences:
        shown = ", ".join(str(m) for m in differences[:DIFFERENCES_SHOWN])
        raise RootSequenceError(
            f"{RCRS_HAPLOGROUP} does not replay to rCRS from the tree's root: "
            f"{len(differences)} differences ({shown})"
        )
