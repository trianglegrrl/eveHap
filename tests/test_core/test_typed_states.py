"""Typed resulting states (TASKS.md I3): one parser of the internal state keys, one
formatter back to each spelling, and each tree mutation's state as a typed value.

Expected spellings are PhyloTree's (``73G``, ``8281-8289d``, ``2232.1A``) and the keys
eveHap scores by (``G``, ``-``, ``.1A``), as ``Mutation.state_key`` and
``Mutation.canonical`` wrote them before I3.
"""

from pathlib import Path

import pytest

from evehap.core.expected import make_polarity, replay_path
from evehap.core.mitoleaf_polys import parse_mitoleaf_poly
from evehap.core.phylotree import Phylotree
from evehap.core.polys import (
    DELETION,
    SUBSTITUTION,
    Deletion,
    Insertion,
    Mutation,
    Substitution,
    parse_poly,
    state_of,
)
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.reported import _described_mutations
from evehap.core.roots import rcrs_sequence

DATA_DIR = Path(__file__).resolve().parents[2] / "evehap" / "data" / "phylotree"


@pytest.mark.parametrize(
    ("position", "key", "state"),
    [
        (73, "G", Substitution(73, "G")),
        (8281, "-", Deletion(8281, 8281)),
        (2232, ".1A", Insertion(2232, 1, "A")),
        (8289, ".1CCCCCTCTA", Insertion(8289, 1, "CCCCCTCTA")),
        (309, ".2C", Insertion(309, 2, "C")),
    ],
)
def test_a_state_key_parses_to_its_typed_state(position, key, state):
    assert state_of(position, key) == state


@pytest.mark.parametrize(("position", "key"), [(73, "G"), (8281, "-"), (2232, ".1A"), (309, ".2C")])
def test_a_typed_state_formats_back_to_its_key(position, key):
    assert state_of(position, key).key == key


@pytest.mark.parametrize(
    ("state", "poly"),
    [
        (Substitution(73, "G"), "73G"),
        (Deletion(8281, 8281), "8281d"),
        (Deletion(8281, 8289), "8281-8289d"),
        (Insertion(2232, 1, "A"), "2232.1A"),
        (Insertion(8289, 1, "CCCCCTCTA"), "8289.1CCCCCTCTA"),
    ],
)
def test_a_typed_state_formats_as_a_poly(state, poly):
    assert state.poly == poly


@pytest.mark.parametrize(
    ("text", "state"),
    [
        ("73G", Substitution(73, "G")),
        ("152C!", Substitution(152, "C")),
        ("249d", Deletion(249, 249)),
        ("8281-8289d", Deletion(8281, 8289)),
        ("2232.1A", Insertion(2232, 1, "A")),
        ("5899.1C!", Insertion(5899, 1, "C")),
    ],
)
def test_a_phylotree_poly_has_the_state_it_writes(text, state):
    assert parse_poly(text).state == state


@pytest.mark.parametrize("text", ["16172Y", "8289", "573.XC"])
def test_an_unscored_poly_has_no_state(text):
    assert parse_poly(text).state is None


@pytest.mark.parametrize(
    ("text", "state"),
    [
        ("A263", Substitution(263, "A")),
        ("8281-", Deletion(8281, 8281)),
        ("573.1C", Insertion(573, 1, "C")),
    ],
)
def test_a_mitoleaf_poly_has_the_state_it_writes(text, state):
    assert parse_mitoleaf_poly(text).state == state


def test_a_variant_built_with_a_deleted_allele_has_a_deletion_state():
    # As the reported extras are built: a sample's deleted position, kind left default
    assert Mutation(position=523, ancestral="C", derived="-").state == Deletion(523, 523)


def _scored_polys(tree_type):
    tree = Phylotree.load(str(DATA_DIR / f"tree-{tree_type}.xml"))
    return [m for ms in tree.mutations.values() for m in ms if m.is_scored]


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs", "rcrs17"])
def test_every_scored_poly_in_a_bundled_tree_spells_as_the_tree_writes_it(tree_type):
    """The output spelling is the tree's text without its back-mutation mark."""
    differ = [
        m.notation
        for m in _scored_polys(tree_type)
        if m.state.poly != m.notation.rstrip("!")  # type: ignore[union-attr]
    ]
    assert differ == []


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs", "rcrs17"])
def test_every_scored_poly_in_a_bundled_tree_reads_back_from_its_key(tree_type):
    differ = [
        m.notation for m in _scored_polys(tree_type) if state_of(m.position, m.state_key) != m.state
    ]
    assert differ == []


def test_a_reported_extra_deletion_is_labelled_a_deletion():
    tree = Phylotree.load(str(DATA_DIR / "tree-rcrs.xml"))
    profile = AlleleProfile(sample_id="s", source_format="HSD")
    profile.add_observation(AlleleObservation(position=523, ref_allele="A", alleles={"-": 1.0}))
    extra = _described_mutations(tree, tree.nodes["H2a2a1"], profile, lambda p, k: None).extra
    assert [m.kind for m in extra] == [DELETION]


def test_a_reported_extra_deletion_ends_at_its_position():
    tree = Phylotree.load(str(DATA_DIR / "tree-rcrs.xml"))
    profile = AlleleProfile(sample_id="s", source_format="HSD")
    profile.add_observation(AlleleObservation(position=523, ref_allele="A", alleles={"-": 1.0}))
    extra = _described_mutations(tree, tree.nodes["H2a2a1"], profile, lambda p, k: None).extra
    assert [m.end for m in extra] == [523]


def test_a_reported_extra_substitution_stays_a_substitution():
    tree = Phylotree.load(str(DATA_DIR / "tree-rcrs.xml"))
    profile = AlleleProfile(sample_id="s", source_format="HSD")
    profile.add_observation(AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}))
    extra = _described_mutations(tree, tree.nodes["H2a2a1"], profile, lambda p, k: None).extra
    assert [(m.kind, m.end) for m in extra] == [(SUBSTITUTION, None)]


def test_an_index_0_insertion_keeps_its_written_key():
    """Before I3 the key of ``302.0C`` was ``.0C`` (5a560a5); I3 changes no key."""
    assert parse_poly("302.0C").state_key == ".0C"


def test_an_index_0_insertion_is_replayed_in_slot_1_and_right_aligned():
    """Before I3 the replay put ``.0`` in slot 1, so ``302.0C`` moved along rCRS's C run
    (303-309) to ``309.1C`` (5a560a5). Refusing ``.0`` would change results: not here."""
    rcrs = rcrs_sequence()
    replayed = replay_path([parse_poly("302.0C")], make_polarity(rcrs, rcrs))
    assert [m.canonical for m in replayed] == ["309.1C"]
