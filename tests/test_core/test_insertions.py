"""Insertions as their own events (TASKS.md A10): profile, Mutation, scorer and adapters."""

import pytest

from evehap.adapters.fasta import shift_insertion_3prime
from evehap.adapters.vcf_calls import inserted_bases
from evehap.core.classifier import KulczynskiScorer
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import parse_poly
from evehap.core.profile import AlleleObservation, AlleleProfile


def _full_coverage(observes_insertions: bool = True) -> AlleleProfile:
    profile = AlleleProfile("s", "vcf", assumes_full_coverage=True)
    profile.observes_insertions = observes_insertions
    return profile


def test_poly_c_insertion_is_not_matched_on_the_anchor_base():
    """315 is C in every sample; 315.1C used to be read as 'C at 315'."""
    profile = _full_coverage()
    profile.add_observation(AlleleObservation(position=315, ref_allele="C", alleles={"C": 1.0}))
    assert parse_poly("315.1C").matches(profile) is False
    profile.add_insertion(315, "C")
    assert parse_poly("315.1C").matches(profile) is True


def test_insertion_index_and_length():
    profile = _full_coverage()
    profile.add_insertion(8289, "CC")
    assert parse_poly("8289.1C").matches(profile) is True
    assert parse_poly("8289.2C").matches(profile) is True
    assert parse_poly("8289.3C").matches(profile) is False
    assert parse_poly("8289.1CCCCCTCTA").matches(profile) is False


def test_input_that_cannot_show_insertions_cannot_tell():
    profile = _full_coverage(observes_insertions=False)
    assert profile.inserted_bases(2232) is None
    assert parse_poly("2232.1A").matches(profile) is None


def test_unobserved_or_uncovered_anchor_cannot_tell():
    profile = _full_coverage()
    profile.mark_unobserved(2232)
    assert profile.has_insertion(2232, 1, "A") is None
    sparse = AlleleProfile("s", "hsd")
    sparse.observes_insertions = True
    assert sparse.has_insertion(2232, 1, "A") is None


@pytest.mark.parametrize("bad", [(0, "A"), (16570, "A"), (10, ""), (10, "AX")])
def test_add_insertion_validates(bad):
    with pytest.raises(ValueError):
        _full_coverage().add_insertion(*bad)


def test_vcf_inserted_bases():
    assert inserted_bases(2232, "A", "AA") == (2232, "A")
    assert inserted_bases(8288, "TC", "TCCC") == (8289, "CC")
    assert inserted_bases(73, "A", "G") is None
    assert inserted_bases(8280, "CACCCCCTCT", "C") is None


def test_fasta_insertion_is_shifted_to_the_end_of_its_run():
    reference = "CTAAAAAATCCC"  # rCRS 2225-2236, so position p is index p - 2225
    anchor, bases = shift_insertion_3prime(2, "A", reference)
    assert (anchor, bases) == (8, "A")
    assert shift_insertion_3prime(8, "A", reference) == (8, "A")
    assert shift_insertion_3prime(1, "TA", "CTATAG") == (5, "TA")  # CTATA+TA+G


@pytest.fixture
def insertion_tree() -> Phylotree:
    tree = Phylotree()
    root = PhyloNode(haplogroup="root")
    parent = PhyloNode(haplogroup="P", parent=root, defining_mutations=[parse_poly("73G")])
    child = PhyloNode(haplogroup="C", parent=parent, defining_mutations=[parse_poly("2232.1A")])
    root.children.append(parent)
    parent.children.append(child)
    tree.root = root
    tree.nodes = {"root": root, "P": parent, "C": child}
    for node in (parent, child):
        for m in node.defining_mutations:
            tree.mutations.setdefault(m.position, []).append(m)
    return tree


def _sample(observes_insertions: bool, with_insertion: bool) -> AlleleProfile:
    profile = _full_coverage(observes_insertions)
    profile.add_observation(AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0}))
    if with_insertion:
        profile.add_insertion(2232, "A")
    return profile


def test_scorer_counts_an_absent_insertion_as_missing(insertion_tree):
    scorer = KulczynskiScorer(insertion_tree, reference="A" * 16569)
    profile = _sample(observes_insertions=True, with_insertion=False)
    parent = scorer.score(profile, insertion_tree.nodes["P"])
    child = scorer.score(profile, insertion_tree.nodes["C"])
    assert child < parent


def test_scorer_credits_a_present_insertion(insertion_tree):
    scorer = KulczynskiScorer(insertion_tree, reference="A" * 16569)
    profile = _sample(observes_insertions=True, with_insertion=True)
    assert scorer.score(profile, insertion_tree.nodes["C"]) > scorer.score(
        profile, insertion_tree.nodes["P"]
    )


def test_scorer_leaves_unobservable_insertions_out(insertion_tree):
    """BAM-like input: the insertion is in neither the numerator nor the denominator."""
    scorer = KulczynskiScorer(insertion_tree, reference="A" * 16569)
    profile = _sample(observes_insertions=False, with_insertion=False)
    expected = scorer._get_expected_positions(insertion_tree.nodes["C"])
    assert scorer._expected_weights(profile, expected) == scorer._expected_weights(
        profile, scorer._get_expected_positions(insertion_tree.nodes["P"])
    )
