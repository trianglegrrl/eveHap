"""An either state on a branch, in the count of differences and among the sites that
confirm the root (TASKS.md A43, owner's ruling R-318; the review of the build).

The rule is Dür et al. 2022, section 3.2: at a motif symbol a sample's state costs "the
minimal LLR of all unique symbols contained in the motif symbol". So:

- a state that fits both a node and its parent costs nothing at either and cannot tell
  them apart: no answer on the branch between them, whichever of the two writes the symbol;
- a state outside the symbol costs something at the node: it is a difference from it;
- a change between a symbol and a state it contains can show no sample to be on one side
  of it: it is no site that confirms the root.

Expected values: on the made trees, counted by hand from each branch as written below;
on the pinned tree, from the tree's text and mitoLEAF's motif table.
"""

from __future__ import annotations

import json
import re
from dataclasses import replace
from pathlib import Path

import pytest

from evehap.adapters.fasta import FASTAAdapter
from evehap.core.ancestry import _rsrs_states
from evehap.core.backoff import (
    MAX_ROOT_DIFFERENCES,
    ROOT_TOO_DISTANT,
    differences_from,
    root_tree,
)
from evehap.core.branch_evidence import branch_evidence, damage_like_on_few_reads
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import DAMAGE_FILTERED, AlleleProfile
from evehap.core.reported import ROOT_PARTLY_SHOWN
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import PYTHON, RUST
from evehap.core.scorer_engines import comparing
from evehap.output.result import HaplogroupResult
from evehap.resources import RCRS_FASTA, RSRS_FASTA
from tests.external_data import PINNED_MITOLEAF_TREE
from tests.test_core.test_motif_ambiguity import (
    _call,
    _filler,
    _motif_tokens,
    _profile,
    motifs,
    pinned,
)

__all__ = ["motifs", "pinned"]

TRANSITIONS = {"A": "G", "G": "A", "C": "T", "T": "C"}


def _branch_tree() -> dict:
    """The rCRS has A at 10398, T at 16172 and 16093, C at 16286 and 16114.

    - ``P`` has 10398G and ``Pb`` writes ``10398R`` (A or G) with two firm states;
    - ``F`` has ``16172Y`` (C or T) and ``F1`` writes 16172C with two firm states;
    - ``D+(16286)`` is one symbol whose added state, T, is a C>T change;
    - ``Xa4`` writes ``16114R`` (A or G) after ``16114A``."""
    top = " ".join(f"{pos}{base}" for pos, _, base in _filler())
    back = " ".join(f"{ref}{pos}" for pos, ref, _ in _filler())
    return {
        "name": "mt-MRCA",
        "HG": f"73G 263G 16181M {top}",
        "children": [
            {"name": "H2a2a1", "HG": f"A73 A263 {back}"},
            {
                "name": "X",
                "HG": "750G",
                "children": [
                    {
                        "name": "P",
                        "HG": "1438G 10398G",
                        "children": [{"name": "Pb", "HG": "10398R 11092G 13708A"}],
                    },
                    {
                        "name": "F",
                        "HG": "8790A 16172Y",
                        "children": [{"name": "F1", "HG": "8572A 15930A 16172C"}],
                    },
                    {
                        "name": "D",
                        "HG": "4769G",
                        "children": [{"name": "D+(16286)", "HG": "16286Y"}],
                    },
                    {"name": "X+(16093)", "HG": "16093Y"},
                    {
                        "name": "Xa",
                        "HG": "3010A 16114A",
                        "children": [{"name": "Xa4", "HG": "9540C 16114R"}],
                    },
                ],
            },
        ],
    }


#: What every sample of the branch tree below ``X`` carries, and the motifs of its nodes
_X = ["73G", "263G", "750G", *(f"{pos}{base}" for pos, _, base in _filler())]
_P = [*_X, "1438G", "10398G"]
_F = [*_X, "8790A"]
_D = [*_X, "4769G"]
_XA = [*_X, "3010A"]


@pytest.fixture(scope="module")
def branches(tmp_path_factory) -> Phylotree:
    path = tmp_path_factory.mktemp("a43b") / "branches.json"
    path.write_text(json.dumps(_branch_tree()))
    return Phylotree.load(str(path))


def _evidence(tree: Phylotree, tmp_path: Path, node: str, parent: str, tokens: list[str]):
    """(for, against, unobserved) on the branch from ``parent`` to ``node``."""
    scorer = Classifier(tree, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, tokens)
    own = scorer.expected_states(tree.nodes[node])
    before = scorer.expected_states(tree.nodes[parent])
    evidence = branch_evidence(own, before, lambda pos, key: scorer.carries(profile, pos, key))
    return evidence.support, evidence.conflict, evidence.unobserved


# --- a state that fits both the parent and the node is no answer on the branch


def test_the_parent_s_firm_state_is_no_answer_on_the_branch_to_a_symbol(branches, tmp_path):
    """Pb: 10398G fits P and Pb; 11092G is for the branch; 13708 is the rCRS's, against."""
    assert _evidence(branches, tmp_path, "Pb", "P", [*_P, "11092G"]) == (1, 1, 1)


def test_one_site_for_and_one_against_a_symbol_s_branch_stays_at_the_parent(branches, tmp_path):
    """The D4h1 and D4h1b pattern of the review: the inherited 10398G is no third site."""
    assert _call(branches, tmp_path, [*_P, "11092G"]).haplogroup == "P"


def test_the_whole_branch_of_a_symbol_after_a_firm_state_is_still_called(branches, tmp_path):
    assert _call(branches, tmp_path, [*_P, "11092G", "13708A"]).haplogroup == "Pb"


def test_the_symbol_s_state_is_no_answer_on_the_branch_to_a_firm_state(branches, tmp_path):
    """F1: 16172C fits F's ``16172Y`` and F1; 8572A is for the branch; 15930 against."""
    assert _evidence(branches, tmp_path, "F1", "F", [*_F, "16172C", "8572A"]) == (1, 1, 1)


def test_one_site_for_and_one_against_a_branch_from_a_symbol_stays_at_the_parent(
    branches, tmp_path
):
    """The F1f and F1f1 pattern of the review's challenge."""
    assert _call(branches, tmp_path, [*_F, "16172C", "8572A"]).haplogroup == "F"


def test_the_reference_s_base_is_against_a_firm_state_written_after_a_symbol(branches, tmp_path):
    """F1 expects 16172C: the rCRS's T, which F's Y contains, is not F1's."""
    assert _evidence(branches, tmp_path, "F1", "F", [*_F, "8572A", "15930A"]) == (2, 1, 0)


def test_a_state_of_the_symbol_the_parent_lacks_is_for_the_branch(branches, tmp_path):
    """Xa4: the parent has 16114A and the sample 16114G, which only ``16114R`` fits."""
    assert _evidence(branches, tmp_path, "Xa4", "Xa", [*_XA, "9540C", "16114G"]) == (2, 0, 0)


def test_the_symbol_s_other_state_alone_still_calls_the_node(branches, tmp_path):
    """The L1b1a4 pattern: it must stay called (A43's moved calls)."""
    assert _call(branches, tmp_path, [*_XA, "9540C", "16114G"]).haplogroup == "Xa4"


def test_the_added_state_of_a_one_symbol_node_is_for_its_branch(branches, tmp_path):
    """The parent has the rCRS's T there, which the sample does not show."""
    assert _evidence(branches, tmp_path, "X+(16093)", "X", [*_X, "16093C"]) == (1, 0, 0)


# --- the rCRS's base written beside the parent's state counts for nothing (R-286)


@pytest.mark.parametrize("two", [["10398A", "10398G"], ["10398G", "10398A"]])
def test_the_reference_s_base_beside_the_parent_s_state_is_no_answer(branches, tmp_path, two):
    """``10398A 10398G`` is read as 10398G is (TASKS.md B23, R-286; ``docs/outputs.md``,
    ``HSD_TWO_BASES``): Pb's branch has 11092G for it and 13708 against, as with 10398G."""
    tokens = [*_X, "1438G", *two, "11092G"]
    assert _evidence(branches, tmp_path, "Pb", "P", tokens) == (1, 1, 1)


@pytest.mark.parametrize("two", [["10398A", "10398G"], ["10398G", "10398A"]])
def test_the_reference_s_base_beside_the_parent_s_state_stays_at_the_parent(
    branches, tmp_path, two
):
    assert _call(branches, tmp_path, [*_X, "1438G", *two, "11092G"]).haplogroup == "P"


def test_the_whole_branch_with_both_tokens_is_still_the_child(branches, tmp_path):
    tokens = [*_X, "1438G", "10398A", "10398G", "11092G", "13708A"]
    assert _call(branches, tmp_path, tokens).haplogroup == "Pb"


# --- one damaged read is not a one-symbol node's whole evidence


def _on_reads(profile: AlleleProfile, position: int, depth: int) -> AlleleProfile:
    """``profile`` as the damage filter's, with ``position`` seen on ``depth`` reads, five
    bases from a read's end."""
    seen = replace(profile.observations[position], depth=depth, read_end_distance=5)
    profile.observations[position] = seen
    profile.metadata[DAMAGE_FILTERED] = True
    return profile


def _call_on_reads(tree: Phylotree, tmp_path: Path, depth: int) -> HaplogroupResult:
    profile = _on_reads(_profile(tmp_path, [*_D, "16286T"]), 16286, depth)
    return Classifier(tree, reference=rcrs_sequence()).classify(profile)


def test_one_damage_like_read_is_weak_as_a_change_from_the_reference_s_base(tmp_path):
    """C>T on one read, in input the damage filter ran on (``damage_like_on_few_reads``)."""
    profile = _on_reads(_profile(tmp_path, [*_D, "16286T"]), 16286, 1)
    assert damage_like_on_few_reads(profile)(16286, "C") is True


def test_one_damage_like_read_does_not_call_a_one_symbol_node(branches, tmp_path):
    """The D4j and D4j+(16286) pattern: a branch's only support may not be weak."""
    assert _call_on_reads(branches, tmp_path, 1).haplogroup == "D"


def test_the_same_state_on_two_reads_calls_the_one_symbol_node(branches, tmp_path):
    assert _call_on_reads(branches, tmp_path, 2).haplogroup == "D+(16286)"


# --- a state written beside another in an HSD line (TASKS.md B23)

#: The added state of ``16093Y`` beside the rCRS's base, and beside a state outside the
#: symbol, in both orders: the line shows C in each
TWO_TOKENS = [
    ["16093T", "16093C"],
    ["16093C", "16093T"],
    ["16093A", "16093C"],
    ["16093C", "16093A"],
]


@pytest.mark.parametrize("tokens", TWO_TOKENS)
def test_an_added_state_written_beside_the_reference_s_is_carried(branches, tmp_path, tokens):
    """``16093Y`` is carried, whichever token comes first and whatever the other is."""
    scorer = Classifier(branches, reference=rcrs_sequence())._scorer
    assert scorer.carries(_profile(tmp_path, [*_X, *tokens]), 16093, "Y") is True


@pytest.mark.parametrize("tokens", TWO_TOKENS)
def test_the_one_pass_answer_for_two_tokens_is_the_state_by_state_one(branches, tmp_path, tokens):
    scorer = Classifier(branches, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, [*_X, *tokens])
    place = scorer._states().places[16093, "Y"]
    assert scorer.state_answers(profile).carried[place] is True


@pytest.mark.parametrize("tokens", TWO_TOKENS)
def test_two_tokens_with_the_added_state_call_the_one_symbol_node(branches, tmp_path, tokens):
    assert _call(branches, tmp_path, [*_X, *tokens]).haplogroup == "X+(16093)"


@pytest.mark.parametrize("tokens", TWO_TOKENS)
def test_both_engines_call_two_tokens_at_a_symbol_alike(branches, tmp_path, tokens):
    classifier = Classifier(branches, reference=rcrs_sequence())
    with comparing() as tally:
        classifier.classify(_profile(tmp_path, [*_X, *tokens]))
    assert (tally.engines, tally.differing) == ({RUST, PYTHON}, [])


# --- a state outside the symbol is a difference from the node


def _differences(tree: Phylotree, tmp_path: Path, node: str, tokens: list[str]) -> int:
    scorer = Classifier(tree, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, tokens)
    count = differences_from(profile, lambda pos, key: scorer.carries(profile, pos, key))
    return count(scorer.expected_states(tree.nodes[node]))


def test_a_state_outside_the_symbol_is_one_difference_from_the_node(branches, tmp_path):
    """X has the top node's ``16181M`` (A or C): G is neither."""
    assert _differences(branches, tmp_path, "X", [*_X, "16181G"]) == 1


def test_a_state_the_symbol_adds_is_no_difference_from_the_node(branches, tmp_path):
    assert _differences(branches, tmp_path, "X", [*_X, "16181C"]) == 0


def test_the_reference_s_base_at_the_symbol_is_no_difference_from_the_node(branches, tmp_path):
    assert _differences(branches, tmp_path, "X", _X) == 0


def test_a_state_outside_the_symbol_written_beside_the_reference_s_is_one_difference(
    branches, tmp_path
):
    assert _differences(branches, tmp_path, "X", [*_X, "16181A", "16181G"]) == 1


def test_a_state_the_symbol_adds_written_beside_the_reference_s_is_no_difference(
    branches, tmp_path
):
    assert _differences(branches, tmp_path, "X", [*_X, "16181A", "16181C"]) == 0


@pytest.mark.parametrize("two", [["16181A", "16181d"], ["16181d", "16181A"]])
def test_a_deletion_written_beside_the_reference_s_base_is_one_difference(branches, tmp_path, two):
    """The line's own state is the rCRS's A and the deletion is beside it: a deletion is
    outside ``16181M``, so it is the sample's."""
    assert _differences(branches, tmp_path, "X", [*_X, *two]) == 1


# --- the root: a tree whose top node is the RSRS and writes a symbol


def _rsrs_tokens() -> list[str]:
    return [f"{pos}{base}" for pos, base in sorted(_rsrs_states())]


def _free_positions() -> list[int]:
    """MAX_ROOT_DIFFERENCES positions no state of the rooted tree or the RSRS is at, each
    400 bases or more from the last."""
    used = {pos for pos, _ in _rsrs_states()} | {1048, 3516, 5442, 9000, 11000, 13000}
    found: list[int] = []
    for position in range(1000, 16000):
        near = {position - 1, position, position + 1}
        if not near & used and position != 3107 and (not found or position - found[-1] >= 400):
            found.append(position)
    return found[:MAX_ROOT_DIFFERENCES]


def _transitions() -> list[str]:
    rcrs = rcrs_sequence()
    return [f"{pos}{TRANSITIONS[rcrs[pos - 1]]}" for pos in _free_positions()]


def _rooted_tree() -> dict:
    """The top node is the RSRS with ``16181M``; two branches below it have three firm
    states each (transitions from the rCRS's base at positions the RSRS does not name)."""
    rcrs = rcrs_sequence()
    left = " ".join(f"{pos}{TRANSITIONS[rcrs[pos - 1]]}" for pos in (1048, 3516, 5442))
    right = " ".join(f"{pos}{TRANSITIONS[rcrs[pos - 1]]}" for pos in (9000, 11000, 13000))
    return {
        "name": "mt-MRCA",
        "HG": " ".join([*_rsrs_tokens(), "16181M"]),
        "children": [{"name": "L0", "HG": left}, {"name": "L1", "HG": right}],
    }


@pytest.fixture(scope="module")
def rooted(tmp_path_factory) -> Phylotree:
    path = tmp_path_factory.mktemp("a43r") / "rooted.json"
    path.write_text(json.dumps(_rooted_tree()))
    return Phylotree.load(str(path))


def test_the_made_tree_is_rooted_at_its_rsrs_node(rooted):
    scorer = Classifier(rooted, reference=rcrs_sequence())._scorer
    assert root_tree(rooted, scorer.expected_states).parents["mt-MRCA"] is None


def test_the_free_positions_are_as_many_as_the_limit():
    assert len(_free_positions()) == 33


def test_no_kept_site_of_the_root_is_a_change_from_a_symbol_to_a_state_it_contains(rooted):
    """The branch to the written top node takes ``16181M`` back to the rCRS's A, which M
    contains: no sample can be shown to be on either side of it."""
    scorer = Classifier(rooted, reference=rcrs_sequence())._scorer
    kept = root_tree(rooted, scorer.expected_states).kept
    assert [state for states in kept.values() for state in states if state[0] == 16181] == []


def test_the_root_sequence_is_the_root(rooted, tmp_path):
    assert _call(rooted, tmp_path, _rsrs_tokens()).haplogroup == "mt-MRCA"


def test_the_root_sequence_shows_every_site_that_confirms_the_root(rooted, tmp_path):
    """A complete sequence with the rCRS's base at the symbol shows all there is to show."""
    assert ROOT_PARTLY_SHOWN not in _call(rooted, tmp_path, _rsrs_tokens()).warnings


def test_the_root_sequence_is_a_high_call(rooted, tmp_path):
    assert _call(rooted, tmp_path, _rsrs_tokens()).quality == "high"


def test_the_root_with_as_many_transitions_as_the_limit_is_the_root(rooted, tmp_path):
    tokens = [*_rsrs_tokens(), *_transitions()]
    assert _call(rooted, tmp_path, tokens).haplogroup == "mt-MRCA"


def test_a_state_the_symbol_adds_is_not_one_difference_more(rooted, tmp_path):
    tokens = [*_rsrs_tokens(), *_transitions(), "16181C"]
    assert _call(rooted, tmp_path, tokens).haplogroup == "mt-MRCA"


def test_a_state_outside_the_symbol_is_the_difference_that_puts_the_root_too_far(rooted, tmp_path):
    """33 transitions and 16181G are 34 differences from the root, one over the limit."""
    tokens = [*_rsrs_tokens(), *_transitions(), "16181G"]
    assert ROOT_TOO_DISTANT in _call(rooted, tmp_path, tokens).warnings


# --- the pinned tree


def _pinned_free_positions() -> list[int]:
    """MAX_ROOT_DIFFERENCES positions the pinned tree's text names no poly at or beside,
    each 400 bases or more from the last: read from the file, with no code of eveHap's."""
    text = PINNED_MITOLEAF_TREE.read_text(encoding="utf-8")
    named = {int(digits) for digits in re.findall(r"[ \"]\D?(\d+)(?:\.\d+)?[A-Za-z-]", text)}
    found: list[int] = []
    for position in range(1000, 16000):
        near = {position - 1, position, position + 1}
        if not near & named and position != 3107 and (not found or position - found[-1] >= 400):
            found.append(position)
    return found[:MAX_ROOT_DIFFERENCES]


def _pinned_root(motifs: dict[str, str], more: list[str]) -> list[str]:
    rcrs = rcrs_sequence()
    private = [f"{pos}{TRANSITIONS[rcrs[pos - 1]]}" for pos in _pinned_free_positions()]
    return [*_motif_tokens(motifs["mt-MRCA"]), *private, *more]


def test_d4h1_with_one_site_of_d4h1b_s_branch_stays_d4h1(pinned, motifs, tmp_path):
    """D4h1b is ``10398R 11092G 13708A`` after D4h1's 10398G: with 11092G and without
    13708A the branch has one site for it and one against (the review's example)."""
    tokens = [*_motif_tokens(motifs["D4h1"]), "11092G"]
    assert _call(pinned, tmp_path, tokens).haplogroup == "D4h1"


def test_d4h1b_s_whole_motif_is_d4h1b(pinned, motifs, tmp_path):
    assert _call(pinned, tmp_path, _motif_tokens(motifs["D4h1b"])).haplogroup == "D4h1b"


def test_f1f_with_half_of_f1f1_s_branch_stays_f1f(pinned, motifs, tmp_path):
    """F1f1 writes 16172C after F1f's ``16172Y``, with 8572A, 13708A, 15930A and 16295T:
    16172C fits both, and two of the four sites that tell them apart are shown."""
    tokens = [*_motif_tokens(motifs["F1f"]), "16172C", "8572A", "15930A"]
    assert _call(pinned, tmp_path, tokens).haplogroup == "F1f"


def test_h10_with_16181g_differs_from_h10_at_one_site(pinned, motifs, tmp_path):
    """Every node has the top node's ``16181M`` (A or C)."""
    tokens = [*_motif_tokens(motifs["H10"]), "16181G"]
    assert _differences(pinned, tmp_path, "H10", tokens) == 1


def test_the_pinned_free_positions_are_as_many_as_the_limit(pinned):
    assert len(_pinned_free_positions()) == 33


def test_the_pinned_root_with_as_many_transitions_as_the_limit_is_the_root(
    pinned, motifs, tmp_path
):
    assert _call(pinned, tmp_path, _pinned_root(motifs, [])).haplogroup == "mt-MRCA"


def test_16181g_puts_the_pinned_root_too_far(pinned, motifs, tmp_path):
    """The 34th difference: G is outside ``16181M``."""
    row = _call(pinned, tmp_path, _pinned_root(motifs, ["16181G"]))
    assert ROOT_TOO_DISTANT in row.warnings


def test_the_pinned_root_s_own_motif_is_a_high_call_of_the_root(pinned, motifs, tmp_path):
    row = _call(pinned, tmp_path, _motif_tokens(motifs["mt-MRCA"]))
    assert (row.haplogroup, row.quality) == ("mt-MRCA", "high")


def test_the_pinned_root_s_own_motif_shows_every_site_that_confirms_it(pinned, motifs, tmp_path):
    row = _call(pinned, tmp_path, _motif_tokens(motifs["mt-MRCA"]))
    assert ROOT_PARTLY_SHOWN not in row.warnings


@pytest.fixture(scope="module")
def rsrs_row(pinned) -> HaplogroupResult:
    """The bundled RSRS sequence on the pinned tree, whose top node is the RSRS."""
    profile = FASTAAdapter(str(RCRS_FASTA)).extract_profile(str(RSRS_FASTA))
    return Classifier(pinned, reference=rcrs_sequence()).classify(profile)


def test_the_bundled_rsrs_sequence_is_the_pinned_root(rsrs_row):
    assert rsrs_row.haplogroup == "mt-MRCA"


def test_the_bundled_rsrs_sequence_scores_one_on_the_pinned_tree(rsrs_row):
    assert rsrs_row.confidence == 1.0


def test_the_bundled_rsrs_sequence_is_a_high_call_on_the_pinned_tree(rsrs_row):
    assert rsrs_row.quality == "high"


def test_the_bundled_rsrs_sequence_shows_every_site_that_confirms_the_pinned_root(rsrs_row):
    assert ROOT_PARTLY_SHOWN not in rsrs_row.warnings


# --- the rCRS's base beside the parent's state, on the pinned tree (R-286)

#: The 30 branches of the pinned tree whose parent has a firm state that is not the
#: rCRS's and whose node writes a symbol of that state and the rCRS's base there: (parent,
#: node, position), read from the tree's text
FIRM_THEN_SYMBOL_WITH_THE_REFERENCE = [
    ("L0k1a1", "L0k1a1a", 16187),
    ("L0d1b2a", "L0d1b2a1", 16129),
    ("L0d1b2b1", "L0d1b2b1a", 152),
    ("L1c2a3", "L1c2a3a", 13485),
    ("L1c2b1", "L1c2b1c", 151),
    ("L1c2b1", "L1c2b1c", 16129),
    ("L1c1'2'4'5'6", "L1c5", 195),
    ("L2a1+16189+(16192)", "L2a1g", 195),
    ("L2a1c1a", "L2a1c1a1", 14566),
    ("L3e1b", "L3e1b2", 16327),
    ("L3e1", "L3e1c", 16223),
    ("L3e3b", "L3e3b3", 195),
    ("L3i1", "L3i1a", 16223),
    ("L3h1a", "L3h1a1", 16223),
    ("C1c+195", "C1c6", 195),
    ("M27a2", "M27a2b", 189),
    ("M35a1", "M35a1a", 16093),
    ("D4h1", "D4h1b", 10398),
    ("I1a1a", "I1a1a1", 16391),
    ("W1c", "W1c1", 119),
    ("N21+195", "N21a", 16223),
    ("A1a", "A1a1", 235),
    ("A2a", "A2a2", 16192),
    ("A5b1c", "A5b1c1", 961),
    ("V9a", "V9a2", 204),
    ("H11a2a", "H11a2a1", 16293),
    ("B4a1a1", "B4a1a1s", 16261),
    ("B4a1a5", "B4a1a5a", 146),
    ("B2b", "B2b4", 16189),
    ("U5b2a", "U5b2a1", 16192),
]


def _with_and_without_the_reference(motifs, parent, node, position, taken):
    """Two lines of ``parent``'s motif with the first ``taken`` firm states of ``node``'s
    own branch: the parent's state at ``position`` alone, and the rCRS's base beside it."""
    own = _motif_tokens(motifs[parent])
    more = [token for token in _motif_tokens(motifs[node]) if token not in own]
    reference = f"{position}{rcrs_sequence()[position - 1]}"
    alone = [*own, *more[:taken]]
    return alone, [*alone, reference]


@pytest.fixture(scope="module")
def pinned_classifier(pinned) -> Classifier:
    """One classifier of the pinned tree for the many lines below."""
    return Classifier(pinned, reference=rcrs_sequence())


def _called(classifier: Classifier, tmp_path: Path, tokens: list[str]) -> tuple[str, str]:
    row = classifier.classify(_profile(tmp_path, tokens))
    return row.haplogroup, row.quality


@pytest.mark.parametrize(("parent", "node", "position"), FIRM_THEN_SYMBOL_WITH_THE_REFERENCE)
def test_the_parent_s_state_is_in_its_motif_and_is_not_the_reference_s(
    motifs, parent, node, position
):
    """What makes the branch one of the 30, from mitoLEAF's motif table."""
    states = {t[-1] for t in _motif_tokens(motifs[parent]) if t[:-1] == str(position)}
    assert states and rcrs_sequence()[position - 1] not in states


@pytest.mark.parametrize(("parent", "node", "position"), FIRM_THEN_SYMBOL_WITH_THE_REFERENCE)
@pytest.mark.parametrize("share", [0.0, 0.5, 1.0])
def test_the_reference_s_base_beside_the_parent_s_state_changes_no_call(
    pinned_classifier, motifs, tmp_path, parent, node, position, share
):
    """The rCRS's base beside another token counts for nothing: the line is called, and
    labelled, as the other token alone is, with none, half or all of the branch shown."""
    own = _motif_tokens(motifs[parent])
    branch = [token for token in _motif_tokens(motifs[node]) if token not in own]
    taken = round(share * len(branch))
    alone, both = _with_and_without_the_reference(motifs, parent, node, position, taken)
    assert _called(pinned_classifier, tmp_path, both) == _called(pinned_classifier, tmp_path, alone)


def test_l1c2a3_with_half_of_l1c2a3a_s_branch_and_both_tokens_stays_l1c2a3(
    pinned_classifier, motifs, tmp_path
):
    """L1c2a3a writes ``13485R`` after L1c2a3's 13485G. With 385G, 1048T and 7741C of its
    branch and ``13485A 13485G``, the line is called as with 13485G alone: L1c2a3, medium."""
    tokens = [*_motif_tokens(motifs["L1c2a3"]), "385G", "1048T", "7741C", "13485A"]
    assert _called(pinned_classifier, tmp_path, tokens) == ("L1c2a3", "medium")


@pytest.mark.parametrize(
    ("parent", "node", "more", "reference"),
    [
        ("L0k1a1", "L0k1a1a", ["204C", "8251A"], "16187C"),
        ("L3i1", "L3i1a", ["15758G"], "16223C"),
    ],
)
def test_the_reference_s_base_beside_the_parent_s_state_lifts_no_label(
    pinned_classifier, motifs, tmp_path, parent, node, more, reference
):
    """The node's whole branch with the parent's state is the node, medium (the branch's
    firm sites are capped); the rCRS's base written beside that state leaves it so."""
    tokens = [*_motif_tokens(motifs[parent]), *more, reference]
    assert _called(pinned_classifier, tmp_path, tokens) == (node, "medium")
