"""A sample's indels are read in the tree's notation where the tree writes the same
sequence another way (TASKS.md A21).

T2f carries 8270T with 8281-8289d; an aligner writes the same molecule as 8270-8278d with
no substitution. R0a+60.1T's 58C with 60.1T is 57.1C. Only a comparison of sequences can
tell them equal.
"""

from __future__ import annotations

import pytest

from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.tree_spellings import Cluster, read_in_tree_notation, tree_clusters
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


def _shown(profile: AlleleProfile, first: int, last: int) -> dict[int, str]:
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
    assert sample.get_allele(8270) == DELETED and sample.get_allele(8281) is None


def test_another_spelling_of_an_insertion_is_read_as_the_tree_writes_it() -> None:
    sample = _profile({}, {57: "C"})
    read = read_in_tree_notation(sample, _clusters(), REF)
    assert read.get_allele(58) == "C"
    assert read.insertions == {60: "T"}
    assert sample.insertions == {57: "C"} and sample.get_allele(58) is None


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
    ],
    ids=["position-not-shown", "insertions-not-shown"],
)
def test_a_cluster_not_fully_shown_keeps_its_reading(sample: AlleleProfile) -> None:
    assert read_in_tree_notation(sample, _clusters(), REF) is sample


def test_an_ambiguous_or_unobserved_position_keeps_its_reading() -> None:
    sample = _profile(_deleted(8270, 8278))
    unobserved = sample.copy_with(unobserved_positions={8284})
    assert read_in_tree_notation(unobserved, _clusters(), REF) is unobserved
    mixed = _profile({**_deleted(8270, 8277)})
    mixed.add_observation(AlleleObservation(8278, "C", {"C": 0.5, DELETED: 0.5}))
    assert read_in_tree_notation(mixed, _clusters(), REF) is mixed


def test_a_sequence_two_tree_combinations_give_is_left_as_read() -> None:
    # 57.1C as its own node: the sequence of R0a's 58C + 60.1T is now written two ways
    clusters = tree_clusters([*TREE, {(57, ".1C")}], REF)
    sample = _profile({}, {57: "C"})
    assert read_in_tree_notation(sample, clusters, REF) is sample


def test_a_node_whose_states_are_not_one_sequence_adds_no_combination() -> None:
    clusters = tree_clusters([*TREE, {(58, "C"), (58, DELETED), (60, ".1T")}], REF)
    assert {(c.first, c.last): len(c.spellings) for c in clusters} == {(56, 61): 2, (8270, 8289): 2}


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
