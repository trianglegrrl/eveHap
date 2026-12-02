"""True haplotypes of tree nodes, by replaying the root-to-node path over a per-position state.

Reading of the back-mutation marker (``!`` or ``!!``), applied identically to both trees:

- If the letter equals the current state and that state came from an earlier event on the path,
  the event is undone and the position returns to its previous state (Haplogrep's convention,
  ``182T`` then ``182T!``).
- If the letter differs from the current state, the letter is the state reached (the second RSRS
  convention, ``263A`` on L0 then ``263G!`` on L0a'b'f'g; also ``182T!!`` on H3am).
- If the letter equals the current state and nothing on the path set it, the event cannot be
  replayed; it is recorded in ``Haplotype.unresolved`` and changes nothing.

Unresolved polys (IUPAC codes, bare positions, ``.X`` insertions, unmatched back mutations) are
listed on the haplotype so that callers can keep such nodes out of exact-recovery assertions.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from types import MappingProxyType
from typing import Iterable, Mapping

from tests.truth.polys import UNRESOLVED_KINDS, Poly, PolyKind
from tests.truth.tree import DATA_DIR, load_tree

DELETED = "-"
_UNSPECIFIED_INDEX = 10**6  # sorts ``.X`` insertions after numbered ones
BASES = frozenset("ACGT")


@lru_cache(maxsize=None)
def rcrs_sequence() -> str:
    path = DATA_DIR / "reference" / "rCRS.fasta"
    lines = path.read_text().splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">")).upper()


@dataclass(frozen=True)
class Haplotype:
    """A node's sequence-level differences from rCRS (1-based rCRS coordinates)."""

    node: str
    substitutions: tuple[tuple[int, str], ...]
    deletions: tuple[int, ...]
    insertions: tuple[tuple[int, str], ...]
    unresolved: tuple[str, ...]

    @property
    def is_resolved(self) -> bool:
        return not self.unresolved

    def sequence(self) -> str:
        """The full molecule, with deletions removed and insertions spliced in."""
        ref = rcrs_sequence()
        subs = dict(self.substitutions)
        dels = frozenset(self.deletions)
        ins = dict(self.insertions)
        parts = []
        for pos in range(1, len(ref) + 1):
            if pos not in dels:
                parts.append(subs.get(pos, ref[pos - 1]))
            parts.append(ins.get(pos, ""))
        return "".join(parts)


class _State:
    """Mutable replay state, private to ``replay``; inputs are never modified."""

    def __init__(self, root: str) -> None:
        self.root = root
        self.history: dict[int, list[str]] = {}
        self.insertions: dict[int, dict[int, str]] = {}
        self.unresolved: list[str] = []

    def current(self, pos: int) -> str:
        stack = self.history.get(pos)
        return stack[-1] if stack else self.root[pos - 1]

    def push(self, pos: int, state: str) -> None:
        self.history.setdefault(pos, []).append(state)

    def undo_or_set(self, poly: Poly, pos: int, state: str) -> None:
        if self.current(pos) != state:
            self.push(pos, state)
        elif self.history.get(pos):
            self.history[pos].pop()
        else:
            self.unresolved.append(poly.raw)

    def apply(self, poly: Poly) -> None:
        kind = poly.kind
        if kind == PolyKind.SUBSTITUTION:
            self.push(poly.start, poly.allele)
        elif kind == PolyKind.BACK_SUBSTITUTION:
            self.undo_or_set(poly, poly.start, poly.allele)
        elif kind == PolyKind.DELETION:
            for pos in range(poly.start, poly.end + 1):
                self.push(pos, DELETED)
        elif kind == PolyKind.BACK_DELETION:
            for pos in range(poly.start, poly.end + 1):
                self.undo_or_set(poly, pos, DELETED)
        elif kind in (PolyKind.INSERTION, PolyKind.INSERTION_UNSPECIFIED_LENGTH):
            index = poly.insertion_index or _UNSPECIFIED_INDEX
            self.insertions.setdefault(poly.start, {})[index] = poly.allele
        elif kind == PolyKind.BACK_INSERTION:
            self.remove_insertion(poly)
        if kind in UNRESOLVED_KINDS:
            self.unresolved.append(poly.raw)

    def remove_insertion(self, poly: Poly) -> None:
        at_pos = self.insertions.get(poly.start, {})
        index = poly.insertion_index
        if index in at_pos and at_pos[index] == poly.allele:
            del at_pos[index]
        elif _UNSPECIFIED_INDEX in at_pos:
            del at_pos[_UNSPECIFIED_INDEX]
        else:
            self.unresolved.append(poly.raw)


def _haplotype_from_state(node: str, state: _State, touched: Iterable[int]) -> Haplotype:
    ref = rcrs_sequence()
    subs, dels = [], []
    for pos in sorted(set(touched)):
        allele = state.current(pos)
        if allele == DELETED:
            dels.append(pos)
        elif allele != ref[pos - 1] and ref[pos - 1] in BASES:
            subs.append((pos, allele))
    ins = tuple(
        (pos, "".join(bases[i] for i in sorted(bases)))
        for pos, bases in sorted(state.insertions.items())
        if bases
    )
    return Haplotype(node, tuple(subs), tuple(dels), ins, tuple(state.unresolved))


def replay(node: str, polys: Iterable[Poly], root: str) -> Haplotype:
    """Replay ``polys`` (root to node, in order) starting from the ``root`` sequence."""
    state = _State(root)
    for poly in polys:
        state.apply(poly)
    ref = rcrs_sequence()
    differs_from_rcrs = (i + 1 for i, (a, b) in enumerate(zip(root, ref)) if a != b)
    return _haplotype_from_state(node, state, list(state.history) + list(differs_from_rcrs))


#: The RSRS tree node whose sequence is rCRS (Haplogrep and PhyloTree both place rCRS there).
RCRS_NODE_IN_RSRS = "H2a2a1"
#: The rCRS tree's node for the root of the RSRS tree.
RSRS_ROOT_IN_RCRS = "mt-MRCA"


@lru_cache(maxsize=None)
def derive_rsrs_root() -> str:
    """Reconstruct the RSRS root sequence from the bundled files alone, with no download.

    The rCRS tree is rooted at rCRS and reaches ``mt-MRCA`` through substitutions only, so
    replaying that path from rCRS gives the root of the RSRS tree. The result is checked
    against the RSRS tree: replaying its path to ``H2a2a1`` from this root must give rCRS
    exactly. (Compared once with the published RSRS FASTA it differs only at 523-524, which
    the FASTA writes as ``N``, and at the hotspot 16519, which neither tree carries.)
    """
    mrca = haplotype("rcrs", RSRS_ROOT_IN_RCRS)
    if mrca.deletions or mrca.insertions or mrca.unresolved:
        raise ValueError(f"rCRS-tree path to {RSRS_ROOT_IN_RCRS} is not substitution-only")
    root = list(rcrs_sequence())
    for pos, allele in mrca.substitutions:
        root[pos - 1] = allele
    derived = "".join(root)
    polys = load_tree("rsrs").path_polys(RCRS_NODE_IN_RSRS)
    check = replay(RCRS_NODE_IN_RSRS, polys, derived)
    if check.substitutions or check.deletions or check.insertions or check.unresolved:
        raise ValueError(f"derived RSRS root does not replay to rCRS: {check}")
    return derived


def root_sequence(tree_type: str) -> str:
    if tree_type == "rcrs":
        return rcrs_sequence()
    if tree_type == "rsrs":
        return derive_rsrs_root()
    raise ValueError(f"unknown tree type {tree_type!r}")


def haplotype(tree_type: str, node: str) -> Haplotype:
    tree = load_tree(tree_type)
    return replay(node, tree.path_polys(node), root_sequence(tree_type))


@lru_cache(maxsize=None)
def all_haplotypes(tree_type: str) -> Mapping[str, Haplotype]:
    tree = load_tree(tree_type)
    return MappingProxyType({name: haplotype(tree_type, name) for name in tree.nodes})
