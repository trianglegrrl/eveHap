"""A sample's indels are read in the tree's notation where the tree writes the same
sequence another way (TASKS.md A21).

T2f carries 8270T with 8281-8289d; an aligner writes the same molecule as 8270-8278d with
no substitution. R0a+60.1T's 58C with 60.1T is 57.1C. Only a comparison of sequences can
tell them equal.
"""

from __future__ import annotations

import pytest

from evehap.core.indels import (
    deletion_footprint,
    insertion_footprint,
    left_align_anchor,
    left_align_deletion,
)
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.tree_spellings import (
    CLUSTER_REACH,
    Cluster,
    Combination,
    read_in_tree_notation,
    tree_clusters,
)
from tests.truth.cli import classify
from tests.truth.haplotype import Haplotype, haplotype
from tests.truth.writers import write_hsd

REF = rcrs_sequence()
T2F = {(8270, "T"), *((p, DELETED) for p in range(8281, 8290))}
R0A_60 = {(58, "C"), (60, ".1T")}
# A node carrying nothing in either cluster, and one with a substitution away from them
TREE = [set(), {(73, "G")}, T2F, R0A_60]


def _profile(
    alleles: dict[int, str],
    insertions: dict[int, str] | None = None,
    full: bool = True,
    shows_insertions: bool = True,
) -> AlleleProfile:
    """A profile showing ``alleles`` (rCRS elsewhere if ``full``) and ``insertions``."""
    profile = AlleleProfile("s", "HSD", assumes_full_coverage=full)
    profile.observes_insertions = shows_insertions
    for pos, allele in alleles.items():
        profile.add_observation(AlleleObservation(pos, REF[pos - 1], {allele: 1.0}))
    for anchor, bases in (insertions or {}).items():
        profile.add_insertion(anchor, bases)
    return profile


def _clusters() -> tuple[Cluster, ...]:
    return tree_clusters(TREE, REF)


def _deleted(first: int, last: int) -> dict[int, str]:
    return dict.fromkeys(range(first, last + 1), DELETED)


def _shown(profile: AlleleProfile, first: int, last: int) -> dict[int, str | None]:
    return {p: profile.get_allele(p) for p in range(first, last + 1) if p in profile.observations}


def test_clusters_join_an_indel_and_the_states_near_it() -> None:
    assert [(c.first, c.last) for c in _clusters()] == [(56, 61), (8270, 8289)]


def test_another_spelling_of_t2f_is_read_as_the_tree_writes_it() -> None:
    sample = _profile({**_deleted(8270, 8278), 73: "G"})
    read = read_in_tree_notation(sample, _clusters(), REF)
    kept = {p: REF[p - 1] for p in range(8271, 8279)}
    assert _shown(read, 8270, 8289) == {8270: "T", **kept, **_deleted(8281, 8289)}
    assert read.get_allele(73) == "G"
    # The sample given is unchanged
    assert sample.get_allele(8270) == DELETED
    assert sample.get_allele(8281) is None


def test_another_spelling_of_an_insertion_is_read_as_the_tree_writes_it() -> None:
    sample = _profile({}, {57: "C"})
    read = read_in_tree_notation(sample, _clusters(), REF)
    assert read.get_allele(58) == "C"
    assert read.insertions == {60: "T"}
    assert sample.insertions == {57: "C"}
    assert sample.get_allele(58) is None


def test_a_sample_already_in_the_tree_notation_is_returned_as_given() -> None:
    sample = _profile({8270: "T", **_deleted(8281, 8289)})
    assert read_in_tree_notation(sample, _clusters(), REF) is sample


def test_a_sequence_no_tree_combination_gives_keeps_its_reading() -> None:
    # 8270-8278d plus a substitution at 8285: no node carries that sequence
    sample = _profile({**_deleted(8270, 8278), 8285: "T"})
    assert read_in_tree_notation(sample, _clusters(), REF) is sample


@pytest.mark.parametrize(
    "sample",
    [
        _profile(_deleted(8270, 8278), full=False),  # 8279-8289 not shown
        _profile({}, {57: "C"}, shows_insertions=False),  # input cannot show insertions
        _profile(_deleted(8270, 8278), shows_insertions=False),  # nor the absence of one
    ],
    ids=["position-not-shown", "insertions-not-shown", "no-insertion-not-shown"],
)
def test_a_cluster_not_fully_shown_keeps_its_reading(sample: AlleleProfile) -> None:
    assert read_in_tree_notation(sample, _clusters(), REF) is sample


def _with_unshown_anchor(full: bool) -> AlleleProfile:
    """57.1C with position 57 itself not shown: not covered, or (``full``) unobserved."""
    profile = _profile({p: REF[p - 1] for p in range(50, 70) if p != 57}, {57: "C"}, full=full)
    return profile.copy_with(unobserved_positions={57}) if full else profile


@pytest.mark.parametrize("full", [False, True], ids=["not-covered", "unobserved"])
def test_an_unshown_anchor_keeps_its_reading_even_with_bases_inserted_after_it(
    full: bool,
) -> None:
    sample = _with_unshown_anchor(full)
    assert sample.inserted_bases(57) == "C"
    assert read_in_tree_notation(sample, _clusters(), REF) is sample


def test_an_unknown_inserted_base_keeps_its_reading() -> None:
    """rCRS 3107 is N, so 3107d with an N inserted after 3106 spells the same as a tree
    combination there (3110T); an inserted N is still not shown, and is not read as it."""
    assert REF[3106] == "N"
    sample = _profile({3107: DELETED, 3110: "T"}, {3106: "N"})
    clusters = tree_clusters([{(3110, "T")}, {(3109, ".1T")}], REF)
    assert read_in_tree_notation(sample, clusters, REF) is sample


def test_an_ambiguous_or_unobserved_position_keeps_its_reading() -> None:
    sample = _profile(_deleted(8270, 8278))
    unobserved = sample.copy_with(unobserved_positions={8284})
    assert read_in_tree_notation(unobserved, _clusters(), REF) is unobserved
    mixed = _profile({**_deleted(8270, 8277)})
    mixed.add_observation(AlleleObservation(8278, "C", {"C": 0.5, DELETED: 0.5}))
    assert read_in_tree_notation(mixed, _clusters(), REF) is mixed


def test_a_called_position_with_a_minor_allele_is_read_as_its_call() -> None:
    """One read in thirty misreads 8278: the scorer reads it deleted, and so is it here."""
    sample = _profile({**_deleted(8270, 8277)})
    sample.add_observation(AlleleObservation(8278, "C", {DELETED: 29 / 30, "A": 1 / 30}))
    read = read_in_tree_notation(sample, _clusters(), REF)
    assert _shown(read, 8270, 8289) == {
        8270: "T",
        **{p: REF[p - 1] for p in range(8271, 8279)},
        **_deleted(8281, 8289),
    }


def test_a_sequence_two_tree_combinations_give_is_left_as_read() -> None:
    # 57.1C as its own node: the sequence of R0a's 58C + 60.1T is now written two ways
    clusters = tree_clusters([*TREE, {(57, ".1C")}], REF)
    sample = _profile({}, {57: "C"})
    assert read_in_tree_notation(sample, clusters, REF) is sample
    as_r0a = _profile({58: "C"}, {60: "T"})
    assert read_in_tree_notation(as_r0a, clusters, REF) is as_r0a


@pytest.mark.parametrize(
    "node",
    [
        {(58, "A"), (58, "G"), (60, ".1T")},  # two alleles at one position
        {(58, "C"), (60, ".1T"), (60, ".3C")},  # inserted bases 1 and 3, none at 2
    ],
    ids=["two-alleles", "insertion-index-gap"],
)
def test_a_node_whose_states_are_not_one_sequence_adds_no_combination(node: set) -> None:
    clusters = tree_clusters([*TREE, node], REF)
    assert {(c.first, c.last): len(c.spellings) for c in clusters} == {(56, 61): 2, (8270, 8289): 2}


def _plain_position(start: int) -> int:
    """A position from ``start`` whose base differs from both neighbours', so a deletion
    there has one placement."""
    return next(p for p in range(start, start + 500) if REF[p - 1] not in (REF[p - 2], REF[p]))


@pytest.mark.parametrize("offset", [3, 4])
def test_a_state_within_reach_of_an_indel_joins_its_cluster(offset: int) -> None:
    """CLUSTER_REACH is 3 (chosen on the round trip of every node, see its comment)."""
    deleted = _plain_position(3000)
    clusters = tree_clusters([{(deleted, DELETED)}, {(deleted + offset, "A")}], REF)
    joined = offset <= 3
    assert [(c.first, c.last) for c in clusters] == [(deleted, deleted + offset * joined)]


def test_clusters_that_meet_at_a_position_are_one() -> None:
    """The first deletion's cluster ends at the state ``CLUSTER_REACH`` after it, where
    the second deletion's cluster, reaching back as far, begins."""
    first = _plain_position(3000)
    meet, second = first + CLUSTER_REACH, first + 2 * CLUSTER_REACH
    nodes = [{(first, DELETED)}, {(meet, "A")}, {(second, DELETED)}]
    assert [(c.first, c.last) for c in tree_clusters(nodes, REF)] == [(first, second)]


def test_inserted_bases_are_read_in_index_order() -> None:
    anchor = next(
        a
        for a in range(3000, 4000)
        if insertion_footprint(a, "AC", REF) != insertion_footprint(a, "CA", REF)
    )
    clusters = tree_clusters([{(anchor, ".2C"), (anchor, ".1A")}], REF)
    assert [(c.first, c.last) for c in clusters] == [insertion_footprint(anchor, "AC", REF)]
    assert Combination((), ((anchor, "AC"),)) in clusters[0].spellings.values()


def test_indels_at_the_start_of_the_genome_move_to_position_1() -> None:
    # rCRS opens GATCACAGG: deleting 2-9 is deleting 1-8; a G inserted after 1, before 1
    assert left_align_deletion(2, 9, REF) == (1, 8)
    assert deletion_footprint(2, 9, REF)[0] == 1
    assert left_align_anchor(1, "G", REF) == 0


def test_t2f_written_as_8270_8278d_is_called_t2f(tmp_path) -> None:
    hsd = write_hsd(tmp_path / "t2f.hsd", [("t2f", _with_t2f_deletion_moved())])
    run = classify([hsd], "rcrs")
    assert run.exit_code == 0, run.stderr
    assert run.by_sample()["t2f"].haplogroup == "T2f"


def _with_t2f_deletion_moved() -> Haplotype:
    """T2f's haplotype with 8270T + 8281-8289d written as 8270-8278d."""
    t2f = haplotype("rcrs", "T2f")
    subs = tuple(s for s in t2f.substitutions if s[0] != 8270)
    dels = tuple(range(8270, 8279))
    assert set(t2f.deletions) == set(range(8281, 8290))
    return Haplotype("T2f", subs, dels, t2f.insertions, ())


def test_a_tree_deletion_across_the_origin_is_one_event_for_its_cluster() -> None:
    """``16568d 16569d 1d 2d`` is one deletion, whose 3'-most placement is 16569 + 1-3
    (TASKS.md H4): its cluster reaches CLUSTER_REACH past 3, to 6. As two runs it
    stopped at 2."""
    deleted = {(p, DELETED) for p in (16568, 16569, 1, 2)}
    clusters = tree_clusters([{*deleted, (3 + CLUSTER_REACH, "T")}], REF)
    assert any(c.first <= 3 + CLUSTER_REACH <= c.last for c in clusters)


def test_a_tree_deletion_across_the_origin_reaches_back_to_its_5_prime_placement() -> None:
    """``16568d 16569d 1d 2d`` may also be written 16566-16569d (GATG): its footprint
    starts at 16566, so a state CLUSTER_REACH before it joins the cluster (TASKS.md H9).
    The 5' piece started at the run's first position, 16568."""
    deleted = {(p, DELETED) for p in (16568, 16569, 1, 2)}
    before = 16566 - CLUSTER_REACH
    clusters = tree_clusters([{*deleted, (before, "T")}], REF)
    assert any(c.first <= before <= c.last for c in clusters)


@pytest.mark.parametrize("deleted", [(1,), (16569,)], ids=["1d", "16569d"])
def test_a_tree_deletion_at_the_origin_has_a_footprint_on_both_sides(deleted: tuple) -> None:
    """16569 and 1 are both G: deleting either may be written at the other, so the
    cluster holds both (TASKS.md H9)."""
    clusters = tree_clusters([{(p, DELETED) for p in deleted}], REF)
    covered = {p for c in clusters for p in range(c.first, c.last + 1)}
    assert {16569, 1} <= covered
