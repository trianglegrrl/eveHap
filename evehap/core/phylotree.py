"""Phylotree parser and data structures for eveHap.

Parses Haplogrep3-format phylotree XML files and provides tree navigation.
"""

import warnings
import xml.etree.ElementTree as ET
from collections import Counter
from dataclasses import dataclass, field, replace
from pathlib import Path

from evehap.core.backmutations import unresolved_back_mutations
from evehap.core.derived_weights import derive_weights
from evehap.core.expected import Polarity, replay_path, replay_sequence, replay_states
from evehap.core.hotspots import HAPLOGREP_HOTSPOTS
from evehap.core.mitoleaf_json import UNPRINTABLE_NAME, load_tree_json
from evehap.core.mitoleaf_polys import parse_mitoleaf_poly, with_lost_bases
from evehap.core.names import DuplicateHaplogroupError, lookup_key, normalise_name
from evehap.core.polys import (
    INSERTION,
    UNSCORED_INSERTION,
    Mutation,
    UnrecognisedPolyError,
    parse_poly,
)
from evehap.core.roots import (
    RootSequenceError,
    check_stated_root,
    rcrs_sequence,
    resolve_polarity,
    verify_polarity,
)
from evehap.core.unprintable import has_unprintable
from evehap.core.weights import bundled_weights_path, load_mutation_weights
from evehap.errors import TreeError

__all__ = [
    "DuplicateHaplogroupError",
    "UnweightedTreeWarning",
    "Mutation",
    "PhyloNode",
    "Phylotree",
    "RootSequenceError",
    "UnrecognisedPolyError",
]


@dataclass(frozen=True)
class PhyloNode:
    """A node in the phylotree (represents a haplogroup).

    Attributes:
        haplogroup: Haplogroup name (e.g., "H2a2a1")
        parent: Parent node (None for root)
        children: List of child nodes
        defining_mutations: Mutations that define this branch
    """

    # Unhashable, as it was before it was frozen (TASKS.md I4)
    __hash__ = None  # type: ignore[assignment]

    haplogroup: str
    parent: "PhyloNode | None" = None
    children: list["PhyloNode"] = field(default_factory=list)
    defining_mutations: list[Mutation] = field(default_factory=list)

    def get_path_from_root(self) -> list["PhyloNode"]:
        """Return path from root to this node."""
        path = []
        node: PhyloNode | None = self
        while node is not None:
            path.append(node)
            node = node.parent
        return list(reversed(path))

    def get_all_expected_mutations(self) -> list[Mutation]:
        """Return all mutations expected for this haplogroup (cumulative from root)."""
        mutations = []
        for node in self.get_path_from_root():
            mutations.extend(node.defining_mutations)
        return mutations


class UnweightedTreeWarning(UserWarning):
    """An XML tree that is not a bundled one was loaded without a weights file, so every
    mutation weighs the same (``evehap classify --tree`` passes the --tree-type's)."""


def _lost_insertion(lost: Mutation, node: PhyloNode) -> Mutation:
    """A mitoLeaf ``-5899.1`` on ``node``: the back mutation of the insertion at that slot
    nearest before it on the path, the node's own earlier polys first. Unscored (and
    counted so, ``Phylotree.unscored_poly_count``) if the path has none, or the nearest
    event at the slot is already a loss: a slot is not lost twice."""
    slot = (lost.position, lost.insertion_index)
    current: PhyloNode | None = node
    while current is not None:
        for mutation in reversed(current.defining_mutations):
            if mutation.kind != INSERTION or (mutation.position, mutation.insertion_index) != slot:
                continue
            if mutation.is_backmutation:
                return replace(lost, kind=UNSCORED_INSERTION)
            return with_lost_bases(lost, mutation)
        current = current.parent
    return replace(lost, kind=UNSCORED_INSERTION)


#: What a tree without a poly is told, by format: where each keeps them
MITOLEAF_NO_POLYS = 'a mitoLeaf JSON node lists them as space-separated text in "HG"'
XML_NO_POLYS = "a PhyloTree XML haplogroup lists them as <details><poly>...</poly></details>"


def _xml_root(tree_path: str) -> ET.Element:
    """The <phylotree> element of a PhyloTree XML file.

    Raises:
        TreeError: If the file is not XML, or its root element is not <phylotree>
    """
    try:
        xml_tree = ET.parse(tree_path)
        root_element = xml_tree.getroot()
    except ET.ParseError as e:
        raise TreeError(f"Failed to parse tree XML: {e}") from e

    # The root element should be <phylotree>
    if root_element.tag != "phylotree":
        raise TreeError(f"Expected <phylotree> root element, got <{root_element.tag}>")
    return root_element


def _placed(parent: PhyloNode) -> str:
    """Where a node whose parent is ``parent`` is, for a message: the names on the path
    to it (``under 'L0' > 'L0a'``), or at the top of the tree."""
    names: list[str] = []
    node: PhyloNode | None = parent
    while node is not None and node.parent is not None:  # the synthetic root is left out
        names = [node.haplogroup, *names]
        node = node.parent
    return "under " + " > ".join(map(repr, names)) if names else "at the top of the tree"


class Phylotree:
    """Complete phylotree structure.

    Attributes:
        root: Root node of the tree
        nodes: Dictionary mapping haplogroup name to node
        mutations: Dictionary mapping position to mutations at that position
    """

    def __init__(self) -> None:
        """Initialize an empty Phylotree."""
        self.root: PhyloNode | None = None
        self.nodes: dict[str, PhyloNode] = {}
        self.mutations: dict[int, list[Mutation]] = {}
        # Polys left out of every sample before classifying (core/hotspots.py, TASKS.md
        # A20): Haplogrep's list for PhyloTree XML and mitoLeaf JSON trees alike (A9);
        # none for a tree built in code
        self.hotspot_polys: tuple[str, ...] = ()
        # Root and reference sequences the replayed states are read against
        self.polarity: Polarity | None = None
        # (haplogroup, poly) back mutations with nothing to revert (core/backmutations.py)
        self.unresolved_back_mutations: tuple[tuple[str, str], ...] = ()
        # The weights file the tree is scored with; None: every mutation weighs the same
        # (core/weights.py, TASKS.md A17)
        self.weights_path: str | None = None
        # A mitoLeaf JSON tree's weights, derived from its own branch counts when it is
        # loaded with no weights file (core/derived_weights.py, TASKS.md A35); else None
        self.derived_weights: dict[str, float] | None = None

    @classmethod
    def load(
        cls,
        tree_path: str,
        weights_path: str | None = None,
        root_sequence: str | None = None,
    ) -> "Phylotree":
        """Load phylotree from file (auto-detects format).

        Args:
            tree_path: Path to tree file (.xml or .json)
            weights_path: The weights file the tree is scored with. Default: a bundled
                tree's own weights (``evehap.core.weights``); for a mitoLeaf JSON tree,
                weights derived from its own branch counts
                (``evehap.core.derived_weights``); none for any other XML tree, every
                mutation then weighing the same, with an ``UnweightedTreeWarning``
                (``evehap classify --tree`` passes the --tree-type's weights instead)
            root_sequence: Root sequence of an XML tree (see ``load_xml``)

        Returns:
            Loaded Phylotree

        Raises:
            FileNotFoundError: If the tree file, or the weights file given, doesn't exist
            TreeError: If tree file cannot be parsed
        """
        tree_file = Path(tree_path)
        if not tree_file.exists():
            raise FileNotFoundError(f"Tree file not found: {tree_path}")

        # Auto-detect format
        if tree_file.suffix.lower() == ".json":
            phylotree = cls.load_mitoleaf(tree_path)
            if weights_path is not None:
                load_mutation_weights(weights_path)  # raises if it is missing
                phylotree.weights_path = weights_path
                phylotree.derived_weights = None  # the file given wins
            return phylotree
        return cls.load_xml(tree_path, weights_path, root_sequence)

    @classmethod
    def load_mitoleaf(cls, tree_path: str) -> "Phylotree":
        """Load phylotree from mitoLeaf JSON format.

        mitoLeaf format has nested nodes with:
        - name: haplogroup name
        - HG: defining mutations as space-separated text, in mitoLeaf notation
          (``evehap.core.mitoleaf_polys``) or PhyloTree notation
        - children: list of child nodes

        The tree is read from an rCRS root, as mitoLeaf writes it, and each node's
        expected state is its replayed path, as for an XML tree (TASKS.md A9). It comes
        without a weights file, so its weights are derived from its own branch counts
        (``derived_weights``, TASKS.md A35).

        Args:
            tree_path: Path to tree.json file

        Returns:
            Loaded Phylotree

        Raises:
            TreeError: If the file is not a mitoLeaf tree, or a poly cannot be read
            RootSequenceError: If H2a2a1 does not replay to rCRS
        """
        tree_file = Path(tree_path)
        if not tree_file.exists():
            raise FileNotFoundError(f"Tree file not found: {tree_path}")

        data = load_tree_json(tree_path)

        phylotree = cls()

        # Create synthetic root
        phylotree.root = PhyloNode(haplogroup="root")
        phylotree.nodes["root"] = phylotree.root

        # Parse the mitoLeaf tree, iteratively (load_tree_json has bounded its depth)
        pending = [(data, phylotree.root)]
        while pending:
            node_data, parent = pending.pop()
            node = phylotree._parse_mitoleaf_node(node_data, parent)
            pending.extend((child, node) for child in reversed(node_data.get("children", [])))

        phylotree.require_polys(MITOLEAF_NO_POLYS)
        phylotree.polarity = resolve_polarity(phylotree, rcrs_sequence())
        verify_polarity(phylotree)
        phylotree.unresolved_back_mutations = unresolved_back_mutations(phylotree)
        phylotree.hotspot_polys = HAPLOGREP_HOTSPOTS
        phylotree.derived_weights = derive_weights(phylotree)
        return phylotree

    def require_polys(self, missing: str) -> None:
        """Refuse a tree in which no haplogroup has a poly: it could place no sample, and
        every one would be ``NA``. ``missing`` says where the format keeps its polys.

        Raises:
            TreeError: If no node defines a mutation
        """
        if not self.mutations:
            raise TreeError(f"no haplogroup defines a mutation: {missing}")

    def _parse_mitoleaf_node(self, node_data: dict, parent: PhyloNode) -> PhyloNode:
        """Add one mitoLeaf JSON node below ``parent``, with its polys; not its children.

        Raises:
            UnrecognisedPolyError: If a poly is neither mitoLeaf nor PhyloTree notation
        """
        haplogroup_name = node_data.get("name", "unknown")
        node = PhyloNode(haplogroup=haplogroup_name, parent=parent)
        parent.children.append(node)
        self.nodes[haplogroup_name] = node
        for text in node_data.get("HG", "").split():
            mutation = parse_mitoleaf_poly(text)
            if mutation.kind == INSERTION and mutation.is_backmutation and not mutation.derived:
                mutation = _lost_insertion(mutation, node)
            node.defining_mutations.append(mutation)
            self.mutations.setdefault(mutation.position, []).append(mutation)
        return node

    @classmethod
    def load_xml(
        cls,
        tree_path: str,
        weights_path: str | None = None,
        root_sequence: str | None = None,
    ) -> "Phylotree":
        """Load phylotree from Haplogrep3 XML format.

        Args:
            tree_path: Path to tree.xml file
            weights_path: Optional path to weights.txt file; a missing file raises.
                Default: a bundled tree's own weights, none for any other tree
            root_sequence: Sequence at the tree's root. Default: rCRS or RSRS,
                whichever the tree's substitutions fit, see ``evehap.core.roots``.

        Returns:
            Loaded Phylotree

        Raises:
            FileNotFoundError: If tree file doesn't exist
            TreeError: If tree file cannot be parsed
            RootSequenceError: If the tree fits neither root, its root cannot be
                inferred (RootNotInferredError), it points to the other known root than
                the one given (RootContradictedError), or H2a2a1 does not replay to rCRS
                from its root
        """
        tree_file = Path(tree_path)
        if not tree_file.exists():
            raise FileNotFoundError(f"Tree file not found: {tree_path}")

        phylotree = cls()
        phylotree._use_weights(tree_path, weights_path)
        phylotree._parse_haplogroups(_xml_root(tree_path))
        phylotree.require_polys(XML_NO_POLYS)
        if root_sequence is not None:
            check_stated_root(phylotree, root_sequence)
        phylotree.polarity = resolve_polarity(phylotree, root_sequence)
        verify_polarity(phylotree)
        phylotree.unresolved_back_mutations = unresolved_back_mutations(phylotree)
        phylotree.hotspot_polys = HAPLOGREP_HOTSPOTS
        return phylotree

    def _use_weights(self, tree_path: str, weights_path: str | None) -> None:
        """Weight the tree with ``weights_path`` if given, or a bundled tree's own; warn
        that any other tree is unweighted (UnweightedTreeWarning).

        Raises:
            FileNotFoundError: If the weights file is missing
        """
        if weights_path is None:
            weights_path = bundled_weights_path(tree_path)
        if weights_path is None:
            warnings.warn(
                UnweightedTreeWarning(
                    f"{tree_path} is not a bundled tree and was loaded with no weights: "
                    "every mutation weighs the same; pass weights_path to weight it"
                ),
                stacklevel=4,  # the caller of load (load -> load_xml -> here)
            )
        if weights_path is not None:
            load_mutation_weights(weights_path)  # raises if it is missing
            self.weights_path = weights_path

    def _parse_haplogroups(self, root_element: ET.Element) -> None:
        """Add a synthetic root, and below it every haplogroup of the XML tree, recursively
        from the top-level <haplogroup> elements."""
        self.root = PhyloNode(haplogroup="root")
        self.nodes["root"] = self.root
        for child_element in root_element:
            if child_element.tag == "haplogroup":
                self._parse_haplogroup_element(child_element, self.root)

    def _parse_haplogroup_element(
        self,
        element: ET.Element,
        parent: PhyloNode,
    ) -> PhyloNode:
        """Parse a <haplogroup> element and its children.

        Args:
            element: XML element representing a haplogroup
            parent: Parent PhyloNode

        Returns:
            Parsed PhyloNode
        """
        raw_name = element.get("name")
        if raw_name is None:
            raise TreeError(f"a haplogroup {_placed(parent)} has no name")
        haplogroup_name = normalise_name(raw_name)
        if has_unprintable(haplogroup_name):
            raise TreeError(f"haplogroup {raw_name!r} {_placed(parent)}: {UNPRINTABLE_NAME}")
        if haplogroup_name in self.nodes:
            raise DuplicateHaplogroupError(
                f"duplicate haplogroup name {haplogroup_name!r} (read as {raw_name!r})"
            )

        # Create node
        node = PhyloNode(haplogroup=haplogroup_name, parent=parent)
        parent.children.append(node)
        self.nodes[haplogroup_name] = node

        # Parse defining mutations from <details><poly>...</poly></details>
        details = element.find("details")
        if details is not None:
            for poly in details.findall("poly"):
                if poly.text and poly.text.strip():
                    self._add_defining_mutation(node, poly.text)

        # Recursively parse child haplogroups
        for child_element in element:
            if child_element.tag == "haplogroup":
                self._parse_haplogroup_element(child_element, node)

        return node

    def _add_defining_mutation(self, node: PhyloNode, text: str) -> None:
        """Parse one poly of a node and index it by position.

        Raises:
            UnrecognisedPolyError: If the poly is not a known notation
        """
        try:
            mutation = parse_poly(text)
        except UnrecognisedPolyError as e:
            raise UnrecognisedPolyError(f"haplogroup {node.haplogroup!r}: {e}") from e
        node.defining_mutations.append(mutation)
        self.mutations.setdefault(mutation.position, []).append(mutation)

    def expected_mutations(self, node: PhyloNode) -> tuple[Mutation, ...]:
        """The mutations a sample of this haplogroup is expected to carry.

        For the XML trees this replays the node's path (see ``evehap.core.expected``),
        so back mutations undo or override earlier states.

        Args:
            node: Haplogroup node

        Returns:
            One mutation per expected state, sorted by position
        """
        path = node.get_all_expected_mutations()
        return replay_path(path, self.polarity)

    def sequence_mutations(self, node: PhyloNode) -> tuple[Mutation, ...]:
        """The node's expected states, with each insertion placed where it spells the
        node's sequence (``evehap.core.expected.replay_sequence``); differs from
        ``expected_mutations`` only where an insertion's key passes the node's own state."""
        if self.polarity is None:
            return self.expected_mutations(node)
        return replay_sequence(node.get_all_expected_mutations(), self.polarity)

    def expected_and_sequence_mutations(
        self, node: PhyloNode
    ) -> tuple[tuple[Mutation, ...], tuple[Mutation, ...]]:
        """(``expected_mutations``, ``sequence_mutations``) of the node from one replay of
        its path (``evehap.core.expected.replay_states``)."""
        if self.polarity is None:
            expected = self.expected_mutations(node)
            return expected, expected
        return replay_states(node.get_all_expected_mutations(), self.polarity)

    def unscored_poly_count(self) -> int:
        """Defining mutations that state no definite sequence change and are never scored
        (an IUPAC code, a bare position, an insertion of unspecified length; in a mitoLeaf
        tree also its lower-case polys and a lost insertion with nothing to lose)."""
        return sum(not m.is_scored for n in self.nodes.values() for m in n.defining_mutations)

    def poly_counts(self) -> Counter:
        """Number of defining mutations of each kind (``Mutation.label``) in the tree."""
        return Counter(m.label for n in self.nodes.values() for m in n.defining_mutations)

    def get_haplogroup(self, name: str) -> PhyloNode | None:
        """Get node by haplogroup name.

        Args:
            name: Haplogroup name (e.g., "H2a2a1")

        Returns:
            PhyloNode or None if not found (the name is normalised as at load)
        """
        return self.nodes.get(lookup_key(name))

    def get_root(self) -> PhyloNode | None:
        """Get the root node of the phylotree (None if the tree is empty)."""
        return self.root

    def get_defining_positions(self) -> set[int]:
        """Get all positions that define haplogroups.

        Returns:
            Set of all mtDNA positions that have defining mutations
        """
        return set(self.mutations.keys())

    def get_mutations_at(self, position: int) -> list[Mutation]:
        """Get all mutations at a position.

        Args:
            position: 1-based mtDNA position

        Returns:
            List of Mutations at this position
        """
        return self.mutations.get(position, [])
