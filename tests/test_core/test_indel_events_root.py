"""The root's difference limit and the root's support count an insertion or deletion of
several bases once (TASKS.md A34), as the score and the back-off's branches do.

``MAX_ROOT_DIFFERENCES`` (33) was set beside the longest branch of the bundled trees,
counted in states; counted in events a branch is no longer, so the limit refuses nothing
it accepted.
"""

from __future__ import annotations

from evehap.core.backoff import differences_from, root_support
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import DELETED
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.root_damage import root_changes
from evehap.core.roots import rcrs_sequence

NINE_BP = tuple(range(8281, 8290))
DELETION = {(pos, DELETED) for pos in NINE_BP}


def _profile(alleles: dict[int, str]) -> AlleleProfile:
    rcrs = rcrs_sequence()
    profile = AlleleProfile(sample_id="s", source_format="FASTA")
    for pos, allele in alleles.items():
        profile.add_observation(AlleleObservation(pos, rcrs[pos - 1], {allele: 1.0}))
    return profile


def _carries(profile: AlleleProfile):
    return lambda pos, key: profile.get_allele(pos) == key


def test_a_9bp_deletion_the_sample_lacks_is_one_difference() -> None:
    rcrs = rcrs_sequence()
    profile = _profile({73: "G"} | {pos: rcrs[pos - 1] for pos in NINE_BP})
    differences = differences_from(profile, _carries(profile))
    assert differences({(73, "G")} | DELETION) == 1


def test_a_9bp_deletion_the_node_lacks_is_one_difference() -> None:
    profile = _profile({73: "G"} | dict.fromkeys(NINE_BP, DELETED))
    differences = differences_from(profile, _carries(profile))
    assert differences({(73, "G")}) == 1


def test_two_deletions_the_node_lacks_are_two_differences() -> None:
    profile = _profile(dict.fromkeys((*NINE_BP, 106, 107), DELETED))
    differences = differences_from(profile, _carries(profile))
    assert differences(set()) == 2


def test_a_deletion_one_base_short_of_the_node_s_is_no_difference() -> None:
    """Eight of the nine deleted and a base at 8289: the node's deletion, as the back-off
    reads it (``indel_events.event_outcome``)."""
    rcrs = rcrs_sequence()
    profile = _profile(dict.fromkeys(NINE_BP[:8], DELETED) | {8289: rcrs[8288]})
    differences = differences_from(profile, _carries(profile))
    assert differences(DELETION) == 0


def test_a_9bp_deletion_the_sample_lacks_is_one_root_change() -> None:
    """The damage hint reads the differences ``differences_from`` counts: 73G and the
    deletion."""
    rcrs = rcrs_sequence()
    profile = _profile({pos: rcrs[pos - 1] for pos in (73, *NINE_BP)})
    changes = root_changes(profile, _carries(profile), sorted({(73, "G")} | DELETION))
    assert len(changes) == 2


def test_a_kept_9bp_deletion_is_one_of_the_root_s_sites() -> None:
    """A branch below the root keeps 100T and a 9-bp deletion: two sites, both seen in the
    root's state."""
    tree = Phylotree()
    root = PhyloNode(haplogroup="R")
    child = PhyloNode(haplogroup="C", parent=root)
    tree.nodes = {"R": root, "C": child}
    states = {"R": set(), "C": {(100, "T")} | DELETION}
    support = root_support(
        tree,
        {"R": None, "C": "R"},
        "R",
        lambda node: states[node.haplogroup],
        lambda pos, key: False,
        None,
        {"C": frozenset(states["C"])},
    )
    assert support == (2, 2)
