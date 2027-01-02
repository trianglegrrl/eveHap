"""An ambiguous symbol in a mitoLeaf motif is "either state" (TASKS.md A43,
``docs/design/motif-ambiguity.md``).

Until A43 a poly such as ``16093Y`` was read as nothing: the state set earlier on the path
stayed, neither state was credited, and a node whose whole branch is one symbol
(``H10+(16093)``) could never be called. The rule: a node's score is the best of those it
would have with each state the symbol contains (Dür et al. 2022, section 3.2).

Expected values: on the made tree, worked by hand from the rule's table; on the fragment
of the published tree and on the pinned tree, from the tree's own text and from mitoLEAF's
motif table (``mitoleaf_motifs.json``), which is not eveHap's reading of anything.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from evehap.adapters.hsd import HSDAdapter
from evehap.core import either
from evehap.core.backoff import branch_recurrence, reference_haplogroups, root_tree
from evehap.core.branch_evidence import branch_evidence
from evehap.core.classifier import Classifier
from evehap.core.derived_weights import weights_sha256
from evehap.core.minor_haplotype import MixedSite, minor_support
from evehap.core.mitoleaf_polys import parse_mitoleaf_poly
from evehap.core.phylotree import Phylotree
from evehap.core.polys import EITHER, UNSCORED_INSERTION, UNSCORED_IUPAC
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import PYTHON, RUST
from evehap.core.scorer_engines import comparing
from evehap.output.result import HaplogroupResult
from tests.external_data import PINNED_MITOLEAF_MOTIFS, PINNED_MITOLEAF_TREE, readable

FRAGMENT = Path(__file__).resolve().parents[1] / "fixtures" / "mitoleaf" / "tree-fragment.json"

#: The derived weights of the pinned tree before A43 (the ``weights_sha256`` of every
#: mitoleaf row of eveHap at 3545be0): the table is not changed
PINNED_WEIGHTS_SHA256 = "9a7af58cd51ef60de9b186d63ce05b7a387a2169546c71c32a627231376c2acc"

#: The nine nodes of the pinned tree whose whole branch is one symbol, each with its
#: parent and the state the symbol adds (read from the tree's text, TASKS.md A43)
ONE_SYMBOL_NODES = [
    ("H10+(16093)", "H10", "16093C"),
    ("A2+(64)", "A2", "64T"),
    ("H2a2+(16235)", "H2a2", "16235G"),
    ("H8+(114)", "H8", "114T"),
    ("K1b1+(16093)", "K1b1", "16093C"),
    ("D4j+(16286)", "D4j", "16286T"),
    ("E1a2+(16261)", "E1a2", "16261T"),
    ("M7b1a1+(16192)", "M7b1a1", "16192T"),
    ("U6a+16189+(103)", "U6a+16189", "103A"),
]

_FILLER_POSITIONS = range(2000, 2020)


def _filler() -> list[tuple[int, str, str]]:
    """Twenty (position, rCRS base, another base): the made tree's top node changes each,
    so that a sample shows the 20 informative sites a call needs."""
    rcrs = rcrs_sequence()
    return [(p, rcrs[p - 1], "A" if rcrs[p - 1] == "G" else "G") for p in _FILLER_POSITIONS]


def _made_tree() -> dict:
    """rCRS has T at 16093, C at 16114 and A at 16181. ``X+(16093)`` is one symbol that
    contains the rCRS's base; ``Xa4`` writes ``16114R`` (A or G) after ``16114A``."""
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
                        "name": "X+(16093)",
                        "HG": "16093Y",
                        "children": [{"name": "X1", "HG": "1438G"}],
                    },
                    {
                        "name": "Xa",
                        "HG": "8790A 16114A",
                        "children": [{"name": "Xa4", "HG": "4769G 16114R"}],
                    },
                ],
            },
        ],
    }


#: What every sample of the made tree below ``X`` carries
_X = ["73G", "263G", "750G", *(f"{pos}{base}" for pos, _, base in _filler())]
_XA4 = [*_X, "8790A", "4769G"]


@pytest.fixture(scope="module")
def made(tmp_path_factory) -> Phylotree:
    path = tmp_path_factory.mktemp("a43") / "made.json"
    path.write_text(json.dumps(_made_tree()))
    return Phylotree.load(str(path))


@pytest.fixture(scope="module")
def fragment() -> Phylotree:
    return Phylotree.load(str(FRAGMENT))


@pytest.fixture(scope="module")
def pinned() -> Phylotree:
    if not readable(PINNED_MITOLEAF_TREE):
        pytest.skip(f"the pinned mitoLeaf tree is not here: {PINNED_MITOLEAF_TREE}")
    return Phylotree.load(str(PINNED_MITOLEAF_TREE))


@pytest.fixture(scope="module")
def motifs() -> dict[str, str]:
    if not readable(PINNED_MITOLEAF_MOTIFS):
        pytest.skip(f"mitoLEAF's motif table is not here: {PINNED_MITOLEAF_MOTIFS}")
    table: dict[str, str] = json.loads(PINNED_MITOLEAF_MOTIFS.read_text())
    return table


def _profile(tmp_path: Path, tokens: list[str]):
    path = tmp_path / "s.hsd"
    path.write_text("\t".join(["s", "1-16569", "?", *tokens]) + "\n")
    return HSDAdapter().extract_profile(str(path))


def _call(tree: Phylotree, tmp_path: Path, tokens: list[str]) -> HaplogroupResult:
    classifier = Classifier(tree, reference=rcrs_sequence())
    return classifier.classify(_profile(tmp_path, tokens))


def _names(mutations) -> list[str]:
    return [m.canonical for m in mutations]


# The notation


@pytest.mark.parametrize(
    ("text", "kind", "derived"),
    [
        ("16093Y", EITHER, "Y"),
        ("16114R", EITHER, "R"),
        ("16182M", EITHER, "M"),
        ("13928V", EITHER, "V"),
        ("965c", EITHER, "c"),
        ("16195t", EITHER, "t"),
        # Not read as either state: a lower-case inserted base, and N, which says nothing
        ("315.1c", UNSCORED_INSERTION, "C"),
        ("16519N", UNSCORED_IUPAC, "N"),
    ],
)
def test_a_symbol_of_several_states_parses_as_either_state(text, kind, derived):
    mutation = parse_mitoleaf_poly(text)
    assert mutation.kind == kind
    assert mutation.derived == derived


@pytest.mark.parametrize(
    ("key", "states"),
    [
        ("R", "AG"),
        ("Y", "CT"),
        ("S", "CG"),
        ("W", "AT"),
        ("K", "GT"),
        ("M", "AC"),
        ("B", "CGT"),
        ("D", "AGT"),
        ("H", "ACT"),
        ("V", "ACG"),
        ("a", "A-"),
        ("c", "C-"),
        ("g", "G-"),
        ("t", "T-"),
    ],
)
def test_each_symbol_contains_the_states_the_iupac_code_gives_it(key, states):
    """The IUPAC codes (Cornish-Bowden 1985); lower case adds the gap (Dür 2022, 2.1)."""
    assert either.members_of(key) == frozenset(states)


@pytest.mark.parametrize("key", ["A", "C", "G", "T", "-", ".1C", "N", "d"])
def test_a_firm_state_and_n_are_not_either_state(key):
    assert either.members_of(key) is None


# The rule's table (docs/design/motif-ambiguity.md), at 16093 (rCRS T) and 16114 (rCRS C)


@pytest.mark.parametrize(
    ("position", "key", "shown", "answer"),
    [
        (16093, "Y", "C", True),  # a state of the symbol that is not the rCRS's
        (16093, "Y", "T", None),  # the rCRS's base, which the symbol contains
        (16093, "Y", "G", None),  # outside the symbol, which contains the rCRS's base
        (16093, "Y", None, None),  # not observed
        (16114, "R", "A", True),
        (16114, "R", "G", True),
        (16114, "R", "C", False),  # the rCRS's base, which the symbol does not contain
        (16114, "R", "T", False),
        (16193, "c", "-", True),  # lower case: the base or a deletion (rCRS C)
        (16193, "c", "C", None),
    ],
)
def test_what_a_sample_answers_for_an_either_state(position, key, shown, answer):
    assert either.carried(shown, position, key) is answer


def test_an_either_state_adds_the_states_that_are_not_the_reference_s():
    assert either.added_states(16114, "R") == ("A", "G")
    assert either.added_states(16093, "Y") == ("C",)


# The made tree


def test_a_symbol_replaces_the_state_set_before_it(made):
    assert "16114R" in _names(made.expected_mutations(made.nodes["Xa4"]))
    assert "16114A" not in _names(made.expected_mutations(made.nodes["Xa4"]))


def test_a_one_symbol_node_is_called_for_a_sample_with_the_added_state(made, tmp_path):
    assert _call(made, tmp_path, [*_X, "16093C"]).haplogroup == "X+(16093)"


def test_a_one_symbol_node_is_not_called_for_a_sample_with_the_reference_s(made, tmp_path):
    assert _call(made, tmp_path, _X).haplogroup == "X"


def test_with_the_reference_s_state_node_and_parent_score_the_same_to_the_bit(made, tmp_path):
    scorer = Classifier(made, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, _X)
    assert scorer.score(profile, made.nodes["X+(16093)"]) == scorer.score(profile, made.nodes["X"])


def test_with_the_added_state_the_node_outscores_its_parent(made, tmp_path):
    scorer = Classifier(made, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, [*_X, "16093C"])
    assert scorer.score(profile, made.nodes["X+(16093)"]) > scorer.score(profile, made.nodes["X"])


def test_a_sample_that_carries_every_state_scores_one(made, tmp_path):
    """Found equals expected and every variant is explained: 0.5 * (1 + 1)."""
    scorer = Classifier(made, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, [*_X, "16093C", "16181C"])
    assert scorer.score(profile, made.nodes["X+(16093)"]) == 1.0


def test_the_added_state_is_found_and_not_private(made, tmp_path):
    row = _call(made, tmp_path, [*_X, "16093C"])
    assert "16093Y" in _names(row.found_mutations)
    assert "16093C" not in _names(row.extra_mutations)


def test_a_state_outside_the_symbol_is_private_and_nothing_is_missing(made, tmp_path):
    row = _call(made, tmp_path, [*_X, "16093C", "1438G", "16181G"])
    assert row.haplogroup == "X1"
    assert "16181G" in _names(row.extra_mutations)
    assert _names(row.missing_mutations) == []


def test_the_symbol_s_other_state_is_carried_after_a_firm_state(made, tmp_path):
    row = _call(made, tmp_path, [*_XA4, "16114G"])
    assert row.haplogroup == "Xa4"
    assert "16114R" in _names(row.found_mutations)
    assert _names(row.missing_mutations) == []


def test_the_state_set_before_the_symbol_is_carried_too(made, tmp_path):
    row = _call(made, tmp_path, [*_XA4, "16114A"])
    assert row.haplogroup == "Xa4"
    assert "16114R" in _names(row.found_mutations)


def test_the_reference_s_base_is_against_a_symbol_that_does_not_contain_it(made, tmp_path):
    """Xa4's branch is 4769G and 16114R (A or G); the sample has 4769G and the rCRS's C."""
    scorer = Classifier(made, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, _XA4)
    own = scorer.expected_states(made.nodes["Xa4"])
    before = scorer.expected_states(made.nodes["Xa"])
    evidence = branch_evidence(own, before, lambda pos, key: scorer.carries(profile, pos, key))
    assert (evidence.support, evidence.conflict, evidence.unobserved) == (1, 1, 0)


def test_a_root_symbol_s_added_state_is_explained_at_every_node(made, tmp_path):
    row = _call(made, tmp_path, [*_X, "16181C"])
    assert "16181M" in _names(row.found_mutations)
    assert "16181C" not in _names(row.extra_mutations)


def test_the_branch_of_a_one_symbol_node_is_unobserved_with_the_reference_s_state(made, tmp_path):
    scorer = Classifier(made, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, _X)
    own = scorer.expected_states(made.nodes["X+(16093)"])
    before = scorer.expected_states(made.nodes["X"])
    evidence = branch_evidence(own, before, lambda pos, key: scorer.carries(profile, pos, key))
    assert (evidence.support, evidence.conflict, evidence.unobserved) == (0, 0, 1)


def test_the_reference_s_own_haplogroup_still_expects_nothing(made):
    scorer = Classifier(made, reference=rcrs_sequence())._scorer
    assert "H2a2a1" in reference_haplogroups(made, scorer.expected_states)


def test_an_either_state_recurs_as_often_as_its_symbol_and_its_added_state(made):
    """``16114A`` is written once and ``16114R`` once: two branches change to A or G."""
    scorer = Classifier(made, reference=rcrs_sequence())._scorer
    parents = root_tree(made, scorer.expected_states).parents
    recurrence = branch_recurrence(made, parents, scorer.expected_states)
    assert recurrence[16114, "R"] == 2
    assert recurrence[16114, "A"] == 1


def test_a_minor_base_the_symbol_contains_is_carried():
    site = MixedSite(16093, ("T", "C"), (0.8, 0.2), 100.0)
    assert minor_support([site], [(16093, "Y")]) == (1, 0)


@pytest.mark.parametrize(
    "tokens",
    [_X, [*_X, "16093C"], [*_X, "16181C"], [*_XA4, "16114G"], _XA4, ["73G", "16093C"]],
)
def test_both_engines_score_either_states_alike(made, tmp_path, tokens):
    classifier = Classifier(made, reference=rcrs_sequence())
    with comparing() as tally:
        classifier.classify(_profile(tmp_path, tokens))
    assert tally.engines == {RUST, PYTHON}
    assert tally.differing == []


@pytest.mark.parametrize(
    "tokens",
    [_X, [*_X, "16093C"], [*_X, "16093G"], [*_XA4, "16114G"], _XA4, [*_X, "16093Y"]],
)
def test_the_one_pass_answers_are_the_state_by_state_ones(made, tmp_path, tokens):
    """``state_answers`` reads the either states in a pass of its own; the back-off asks
    ``carries`` for one state at a time. ``16093Y`` in the sample is a mixed site there."""
    scorer = Classifier(made, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, tokens)
    answers = scorer.state_answers(profile).carried
    either_states = [(pos, key) for pos, key, _ in scorer._ordered_informative() if key in "YRM"]
    assert len(either_states) == 3
    for pos, key in either_states:
        assert answers[scorer._states().places[pos, key]] is scorer.carries(profile, pos, key)


def test_a_sample_s_mixed_site_gives_an_either_state_no_answer(made, tmp_path):
    scorer = Classifier(made, reference=rcrs_sequence())._scorer
    assert scorer.carries(_profile(tmp_path, [*_X, "16093Y"]), 16093, "Y") is None


# The fragment of the published tree (always here)


def test_the_fragment_s_root_symbol_is_in_every_node_s_states_but_the_reference_s(fragment):
    assert "16181M" in _names(fragment.expected_mutations(fragment.nodes["H"]))


def test_rcrs_still_replays_to_no_firm_difference(fragment):
    expected = fragment.expected_mutations(fragment.nodes["H2a2a1"])
    assert [m.canonical for m in expected if m.kind != EITHER] == []


def test_a_lower_case_base_of_the_fragment_is_the_base_or_a_deletion(fragment):
    """B4d3 writes ``16193c``: the rCRS's C, or the position deleted."""
    (state,) = [m for m in fragment.expected_mutations(fragment.nodes["B4d3"]) if "c" in str(m)]
    assert (state.position, state.kind, state.derived) == (16193, EITHER, "c")


def test_the_fragment_s_derived_weights_count_each_poly_as_written(fragment):
    assert fragment.derived_weights is not None
    assert "16181M" in fragment.derived_weights


# The pinned tree and mitoLEAF's own motif table (skipped where they are not)

_AMBIGUOUS = re.compile(r"\d+[RYSWKMBDHVacgt]")


def test_every_node_s_either_states_are_its_motif_s_ambiguous_symbols(pinned, motifs):
    """mitoLEAF's motif table states each node's motif whole; the tree states it branch by
    branch. Replayed with "a symbol replaces the state", the two agree on every node."""
    differing = []
    for name, node in pinned.nodes.items():
        if name == "root":
            continue
        ours = {m.canonical for m in pinned.expected_mutations(node) if m.kind == EITHER}
        theirs = {token for token in motifs[name].split() if _AMBIGUOUS.fullmatch(token)}
        if ours != theirs:
            differing.append(name)
    assert differing == []


def test_the_pinned_tree_has_460_either_polys_and_nine_left_unscored(pinned):
    counts = pinned.poly_counts()
    assert counts[EITHER] == 460
    assert pinned.unscored_poly_count() == 9


def test_the_pinned_tree_s_derived_weights_are_not_changed(pinned):
    assert weights_sha256(pinned.derived_weights) == PINNED_WEIGHTS_SHA256


def _motif_tokens(motif: str) -> list[str]:
    """A motif as an HSD line's tokens: firm states only (``8281-`` as ``8281d``), so the
    sample shows the rCRS's base wherever the motif has a symbol."""
    firm = [t for t in motif.split() if re.fullmatch(r"\d+(?:[ACGT-]|\.\d+[ACGT]+)", t)]
    return [t[:-1] + "d" if t.endswith("-") else t for t in firm]


@pytest.mark.parametrize(("node", "parent", "added"), ONE_SYMBOL_NODES)
def test_each_one_symbol_node_of_the_pinned_tree_can_be_called(
    pinned, motifs, tmp_path, node, parent, added
):
    tokens = [*_motif_tokens(motifs[parent]), added]
    assert _call(pinned, tmp_path, tokens).haplogroup == node


@pytest.mark.parametrize(("node", "parent", "added"), ONE_SYMBOL_NODES)
def test_each_one_symbol_node_s_parent_is_called_without_the_added_state(
    pinned, motifs, tmp_path, node, parent, added
):
    assert _call(pinned, tmp_path, _motif_tokens(motifs[parent])).haplogroup == parent


def test_l1b1a4_with_the_symbol_s_other_state_is_l1b1a4(pinned, motifs, tmp_path):
    """Its branch is ``8790A 16114R`` after 16114A; with 16114G it was L1b1a (A43)."""
    tokens = [*_motif_tokens(motifs["L1b1a4"]), "16114G"]
    assert _call(pinned, tmp_path, tokens).haplogroup == "L1b1a4"


#: The three symbols of the pinned tree that do not contain the rCRS's base (C at each),
#: with the node that writes each after a firm state (read from the tree's text)
SYMBOLS_WITHOUT_THE_REFERENCE = [("L0d1a1", 16266), ("L1b1a4", 16114), ("L1c2b", 16286)]


@pytest.mark.parametrize(("node", "position"), SYMBOLS_WITHOUT_THE_REFERENCE)
def test_the_node_expects_r_where_the_symbol_does_not_contain_the_reference(pinned, node, position):
    assert f"{position}R" in _names(pinned.expected_mutations(pinned.nodes[node]))


@pytest.mark.parametrize(("node", "position"), SYMBOLS_WITHOUT_THE_REFERENCE)
@pytest.mark.parametrize(("shown", "answer"), [("A", True), ("G", True), ("T", False)])
def test_a_sample_s_state_at_a_symbol_without_the_reference(
    pinned, motifs, tmp_path, node, position, shown, answer
):
    """R is A or G (IUPAC): either is carried; T, like the rCRS's C, is against it."""
    scorer = Classifier(pinned, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, [*_motif_tokens(motifs[node]), f"{position}{shown}"])
    assert scorer.carries(profile, position, "R") is answer


@pytest.mark.parametrize(("node", "position"), SYMBOLS_WITHOUT_THE_REFERENCE)
def test_the_reference_s_base_is_against_a_symbol_without_it(
    pinned, motifs, tmp_path, node, position
):
    """The motif's firm states alone leave the rCRS's C at the position."""
    scorer = Classifier(pinned, reference=rcrs_sequence())._scorer
    profile = _profile(tmp_path, _motif_tokens(motifs[node]))
    assert scorer.carries(profile, position, "R") is False
