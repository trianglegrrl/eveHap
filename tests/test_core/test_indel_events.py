"""An insertion or deletion of several bases is one event, counted once (TASKS.md A34).

The tree states a deletion as one deleted state for each base (``8281d`` ... ``8289d``),
and a mitoLeaf insertion as one slot for each base (``8289.1C`` ... ``8289.9A``). Each was
scored as its own site: a sample without the 9-bp deletion missed nine sites of a node
that has it, and showed nine sites for a node that reverses it, which outweighed the one
coding mutation placing it in the sister branch (KF540519.1, called B4b1a2g for B4b1a2h on
the mitoLeaf tree; MN848575.1, called A2h for A2af1b on the six misses of 106-111d).

Every expected value here is worked by hand on a hand-written tree with no weights, where
each event weighs ``DEFAULT_WEIGHT`` (5.0): the ten shared substitutions weigh 50.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.branch_evidence import branch_evidence, stable_conflicts
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import DELETED, parse_poly
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from tests.reference_fastas import write_fasta

TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}
#: Ten substitutions every node below shares: a transition at 1000, 2000, ... 10000
SHARED_POSITIONS = tuple(range(1000, 10001, 1000))
NINE_BP = tuple(range(8281, 8290))
#: The 9-bp insertion as mitoLeaf writes it: one slot for each base
NINE_SLOTS = tuple(f"8289.{i}{base}" for i, base in enumerate("CCCCCTCTA", start=1))


def _shared() -> list[str]:
    rcrs = rcrs_sequence()
    return [f"{pos}{TRANSITION[rcrs[pos - 1]]}" for pos in SHARED_POSITIONS]


def _tree() -> Phylotree:
    """root > P (shared, 8281-8289d) > H (14783C), G (the deletion reversed, 16365T);
    root > A (shared, 106-111d, 5460A); root > Q (shared); root > I (shared, nine slots)."""
    tree = Phylotree()
    root = PhyloNode(haplogroup="root")
    tree.root = root
    tree.nodes = {"root": root}

    def add(name: str, parent: PhyloNode, polys: list[str]) -> PhyloNode:
        node = PhyloNode(
            haplogroup=name, parent=parent, defining_mutations=[parse_poly(p) for p in polys]
        )
        parent.children.append(node)
        tree.nodes[name] = node
        for mutation in node.defining_mutations:
            tree.mutations.setdefault(mutation.position, []).append(mutation)
        return node

    with_deletion = add("P", root, [*_shared(), "8281-8289d"])
    add("H", with_deletion, ["14783C"])
    add("G", with_deletion, ["8281-8289d!", "16365T"])
    add("A", root, [*_shared(), "106-111d", "5460A"])
    add("Q", root, _shared())
    add("I", root, [*_shared(), *NINE_SLOTS])
    return tree


def _scorer() -> KulczynskiScorer:
    return KulczynskiScorer(_tree(), reference=rcrs_sequence())


def _sample(
    polys: tuple[str, ...] = (), deleted: tuple[int, ...] = (), inserted: str = ""
) -> AlleleProfile:
    """rCRS with the shared substitutions, ``polys``, the ``deleted`` positions and the
    bases ``inserted`` after 8289."""
    rcrs = rcrs_sequence()
    profile = AlleleProfile("s", "vcf", assumes_full_coverage=True)
    profile.observes_insertions = True
    for poly in (*_shared(), *polys):
        pos, base = int(poly[:-1]), poly[-1]
        profile.add_observation(AlleleObservation(pos, rcrs[pos - 1], {base: 1.0}))
    for pos in deleted:
        profile.add_observation(AlleleObservation(pos, rcrs[pos - 1], {DELETED: 1.0}))
    if inserted:
        profile.add_insertion(8289, inserted)
    return profile


def _expected_weights(scorer: KulczynskiScorer, profile: AlleleProfile, name: str):
    node = scorer.phylotree.nodes[name]
    return scorer._expected_weights(profile, scorer._scored_states(node))


# --- a deletion the sample lacks is one miss ---------------------------------------------


def test_a_missing_9bp_deletion_weighs_as_one_event() -> None:
    """H expects the ten shared, the deletion and 14783C: 12 events, 60."""
    weight_expected, _, _ = _expected_weights(_scorer(), _sample(("14783C",)), "H")
    assert weight_expected == pytest.approx(60.0)


def test_a_missing_9bp_deletion_takes_nothing_from_the_weight_found() -> None:
    _, weight_found, _ = _expected_weights(_scorer(), _sample(("14783C",)), "H")
    assert weight_found == pytest.approx(55.0)


def test_a_9bp_deletion_is_one_evaluated_state() -> None:
    _, _, evaluated = _expected_weights(_scorer(), _sample(("14783C",)), "H")
    assert evaluated == 12


def test_the_score_of_a_node_whose_9bp_deletion_is_missing() -> None:
    """Found 55 of 60 expected; all 55 of the sample's weight explained."""
    scorer = _scorer()
    score = scorer.score(_sample(("14783C",)), scorer.phylotree.nodes["H"])
    assert score == pytest.approx(0.5 * (55 / 60 + 1.0))


def test_a_coding_mutation_outweighs_the_reversal_of_a_9bp_deletion() -> None:
    """KF540519.1: no deletion, 14783C, no 16365T. H misses one event (the deletion);
    G misses one (16365T) and leaves 14783C unexplained."""
    scorer = _scorer()
    profile = _sample(("14783C",))
    nodes = scorer.phylotree.nodes
    assert scorer.score(profile, nodes["H"]) > scorer.score(profile, nodes["G"])


def test_score_all_ranks_the_coding_mutation_first() -> None:
    assert _scorer().score_all(_sample(("14783C",)))[0][0] == "H"


def test_a_missing_6bp_deletion_weighs_as_one_event() -> None:
    """MN848575.1: A expects the ten shared, 106-111d and 5460A: 12 events, 60."""
    weight_expected, _, _ = _expected_weights(_scorer(), _sample(("5460A",)), "A")
    assert weight_expected == pytest.approx(60.0)


# --- a deletion the sample carries is one variant -----------------------------------------


def test_a_9bp_deletion_adds_one_event_to_the_sample_weight() -> None:
    _, weight_sample = _scorer().precompute_sample_info(_sample(deleted=NINE_BP))
    assert weight_sample == pytest.approx(55.0)


def test_the_score_of_a_node_that_leaves_a_9bp_deletion_unexplained() -> None:
    """Q's ten are found; it explains 50 of the sample's 55."""
    scorer = _scorer()
    score = scorer.score(_sample(deleted=NINE_BP), scorer.phylotree.nodes["Q"])
    assert score == pytest.approx(0.5 * (1.0 + 50 / 55))


def test_a_carried_9bp_deletion_scores_its_node_one() -> None:
    scorer = _scorer()
    score = scorer.score(_sample(deleted=NINE_BP), scorer.phylotree.nodes["P"])
    assert score == pytest.approx(1.0)


def test_part_of_a_deletion_is_that_share_of_the_event() -> None:
    """Four of P's nine deleted bases: 4/9 of the event's 5.0 found, of 55 expected. The
    sample's own event, its 4-base deletion, is wholly explained."""
    scorer = _scorer()
    score = scorer.score(_sample(deleted=NINE_BP[:4]), scorer.phylotree.nodes["P"])
    assert score == pytest.approx(0.5 * ((50 + 5 * 4 / 9) / 55 + 1.0))


def test_score_all_gives_the_score_of_a_single_node() -> None:
    """The table ``score_all`` reads counts the event as ``score`` does."""
    scorer = _scorer()
    profile = _sample(deleted=NINE_BP[:4])
    assert dict(scorer.score_all(profile))["P"] == scorer.score(
        profile, scorer.phylotree.nodes["P"]
    )


# --- an insertion written as one slot for each base ---------------------------------------


def test_a_missing_9bp_insertion_weighs_as_one_event() -> None:
    """I expects the ten shared and the insertion: 11 events, 55."""
    weight_expected, _, _ = _expected_weights(_scorer(), _sample(), "I")
    assert weight_expected == pytest.approx(55.0)


def test_a_9bp_insertion_is_one_evaluated_state() -> None:
    _, _, evaluated = _expected_weights(_scorer(), _sample(), "I")
    assert evaluated == 11


def test_a_9bp_insertion_adds_one_event_to_the_sample_weight() -> None:
    _, weight_sample = _scorer().precompute_sample_info(_sample(inserted="CCCCCTCTA"))
    assert weight_sample == pytest.approx(55.0)


def test_a_carried_9bp_insertion_scores_its_node_one() -> None:
    scorer = _scorer()
    score = scorer.score(_sample(inserted="CCCCCTCTA"), scorer.phylotree.nodes["I"])
    assert score == pytest.approx(1.0)


# --- the back-off's counts of a branch ---------------------------------------------------

PARENT = {(73, "G")}
DELETION = {(pos, DELETED) for pos in NINE_BP}
SLOTS = {(8289, f".{i}{base}") for i, base in enumerate("CCCCCTCTA", start=1)}


def test_a_carried_9bp_deletion_is_one_supporting_state() -> None:
    evidence = branch_evidence(PARENT | DELETION, PARENT, lambda pos, key: True)
    assert evidence.support == 1


def test_a_9bp_deletion_seen_absent_is_one_conflict() -> None:
    evidence = branch_evidence(PARENT | DELETION, PARENT, lambda pos, key: False)
    assert evidence.conflict == 1


def test_an_unobserved_9bp_deletion_is_one_unobserved_state() -> None:
    evidence = branch_evidence(PARENT | DELETION, PARENT, lambda pos, key: None)
    assert evidence.unobserved == 1


def test_a_deletion_with_one_base_undeleted_still_supports() -> None:
    """Deleted at 8281-8288, a base at 8289 (an aligner's 8280-8288d beside a substitution
    at 8280): eight of nine bases for the branch, one against, is the node's deletion."""
    evidence = branch_evidence(PARENT | DELETION, PARENT, lambda pos, key: pos != 8289)
    assert (evidence.support, evidence.conflict) == (1, 0)


def test_a_deletion_with_two_bases_undeleted_is_a_conflict() -> None:
    evidence = branch_evidence(PARENT | DELETION, PARENT, lambda pos, key: pos < 8288)
    assert (evidence.support, evidence.conflict) == (0, 1)


def test_another_deletion_over_five_of_the_nine_bases_is_a_conflict() -> None:
    """A 10-base deletion of 8276-8285 deletes five of the node's nine positions and
    leaves four: more than one base against, so not the node's deletion."""
    evidence = branch_evidence(PARENT | DELETION, PARENT, lambda pos, key: pos <= 8285)
    assert (evidence.support, evidence.conflict) == (0, 1)


def test_one_of_a_2bp_deletion_s_bases_undeleted_still_supports() -> None:
    """W5b's 64-65d with a base at 64: one for, one against. The per-base count called
    W5b from it, and so does this."""
    two_bp = {(64, DELETED), (65, DELETED)}
    evidence = branch_evidence(PARENT | two_bp, PARENT, lambda pos, key: pos != 64)
    assert (evidence.support, evidence.conflict) == (1, 0)


def test_one_base_for_and_one_against_is_weak_support() -> None:
    """A partly contradicted event with fewer than three bases for it supports a branch
    only beside other evidence: one base of W5b's 64-65d."""
    two_bp = {(64, DELETED), (65, DELETED)}
    evidence = branch_evidence(PARENT | two_bp, PARENT, lambda pos, key: pos != 64)
    assert (evidence.support, evidence.weak_support) == (1, 1)


def test_a_partly_contradicted_event_alone_does_not_support_a_branch() -> None:
    """8281 and 8282 deleted, a base at 8283, the rest unobserved: two for, one against."""
    seen = {8281: True, 8282: True, 8283: False}
    evidence = branch_evidence(PARENT | DELETION, PARENT, lambda pos, key: seen.get(pos))
    assert not evidence.is_supported


def test_three_bases_for_and_one_against_is_strong_support() -> None:
    seen = {8281: True, 8282: True, 8283: True, 8284: False}
    evidence = branch_evidence(PARENT | DELETION, PARENT, lambda pos, key: seen.get(pos))
    assert (evidence.support, evidence.weak_support) == (1, 0)


def test_an_event_wholly_for_a_branch_is_strong_whatever_its_length() -> None:
    two_bp = {(64, DELETED), (65, DELETED)}
    evidence = branch_evidence(PARENT | two_bp, PARENT, lambda pos, key: True)
    assert (evidence.support, evidence.weak_support) == (1, 0)


def test_one_base_for_and_eight_against_stays_a_conflict() -> None:
    """A contradicted event is against the branch, not unobserved as a weak conflict is."""
    evidence = branch_evidence(PARENT | DELETION, PARENT, lambda pos, key: pos == 8281)
    assert (evidence.conflict, evidence.unobserved) == (1, 0)


def test_one_inserted_base_of_two_counts_beside_other_evidence() -> None:
    """8289.1C of 8289.1C 8289.2C, and the branch's substitution: the substitution places
    the sample, the insertion adds to it."""
    two_slots = {(8289, ".1C"), (8289, ".2C")}
    evidence = branch_evidence(
        PARENT | two_slots | {(16365, "T")}, PARENT, lambda pos, key: key != ".2C"
    )
    assert evidence.is_supported


def test_a_single_base_deletion_seen_absent_is_a_conflict() -> None:
    evidence = branch_evidence(PARENT | {(249, DELETED)}, PARENT, lambda pos, key: False)
    assert (evidence.support, evidence.conflict) == (0, 1)


def test_a_deletion_the_back_off_counts_against_is_a_stable_conflict() -> None:
    """``stable_conflicts`` reads the event as ``branch_evidence`` does: five of nine
    bases deleted is a conflict there, so it is one here, not five supporting states."""
    conflicts = stable_conflicts(
        PARENT | DELETION, PARENT, (lambda pos, key: pos <= 8285, None), {}
    )
    assert conflicts == frozenset({(8281, DELETED)})


def test_a_deletion_with_one_base_undeleted_is_no_stable_conflict() -> None:
    conflicts = stable_conflicts(
        PARENT | DELETION, PARENT, (lambda pos, key: pos != 8289, None), {}
    )
    assert conflicts == frozenset()


def test_the_reversal_of_a_9bp_deletion_is_one_supporting_state() -> None:
    """B4b1a2g's branch: the deletion reversed and 16365T, in a sample with neither."""
    own = PARENT | {(16365, "T")}
    evidence = branch_evidence(own, PARENT | DELETION, lambda pos, key: False)
    assert evidence.support == 1


def test_a_reversed_deletion_does_not_outweigh_a_conflict() -> None:
    """One state for and one against is not a supported branch; nine for were."""
    own = PARENT | {(16365, "T")}
    evidence = branch_evidence(own, PARENT | DELETION, lambda pos, key: False)
    assert not evidence.is_supported


def test_two_deletions_apart_are_two_supporting_states() -> None:
    six_bp = {(pos, DELETED) for pos in range(106, 112)}
    evidence = branch_evidence(PARENT | DELETION | six_bp, PARENT, lambda pos, key: True)
    assert evidence.support == 2


def test_a_carried_9bp_insertion_is_one_supporting_state() -> None:
    evidence = branch_evidence(PARENT | SLOTS, PARENT, lambda pos, key: True)
    assert evidence.support == 1


def test_a_lost_9bp_insertion_is_one_supporting_state() -> None:
    evidence = branch_evidence(PARENT, PARENT | SLOTS, lambda pos, key: False)
    assert evidence.support == 1


# --- from the command line, on a hand-written mitoLeaf tree ------------------------------

#: The top node's differences from rCRS; B adds 16217C and the 9-bp deletion as mitoLeaf
#: writes it; Bh adds 14783C; Bg reverses the deletion and adds 16365T
TOP = "73G 263G 750G 1438G 2706G 4769G 7028T 8860G 11719A 14766T 15326G"
MITOLEAF = {
    "name": "mt-MRCA",
    "HG": TOP,
    "children": [
        {
            "name": "B",
            "HG": "16217C " + " ".join(f"{pos}-" for pos in NINE_BP),
            "children": [
                {"name": "Bh", "HG": "14783C", "children": []},
                {
                    "name": "Bg",
                    "HG": "C8281 C8282 C8283 C8284 C8285 T8286 C8287 T8288 A8289 16365T",
                    "children": [],
                },
            ],
        },
        {"name": "X", "HG": "16223T", "children": []},
    ],
}


def test_the_cli_calls_the_coding_mutation_not_the_reversed_deletion(tmp_path: Path) -> None:
    """rCRS with the top node's eleven substitutions, 16217C and 14783C, and no deletion:
    Bh by its 14783C (it lacks one event, B's deletion), not Bg, whose 16365T it lacks."""
    bases = list(rcrs_sequence())
    for poly in (*TOP.split(), "16217C", "14783C"):
        bases[int(poly[:-1]) - 1] = poly[-1]
    fasta = write_fasta(tmp_path / "one.fasta", ("s1", "".join(bases)))
    tree = tmp_path / "tree.json"
    tree.write_text(json.dumps(MITOLEAF))
    args = ["classify", str(fasta), "--tree", str(tree), "--tree-type", "mitoleaf", "-q"]
    result = CliRunner().invoke(main, [*args, "--output-format", "json"])
    (row,) = json.loads(result.stdout)
    assert row["haplogroup"] == "Bh"
