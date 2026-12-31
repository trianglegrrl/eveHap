"""A sample beside the reference is the reference's own haplogroup (TASKS.md A36).

The reference's haplogroup (H2a2a1, the rCRS) expects nothing, so it can explain none of a
sample's variants and scores at most 0.5 once the sample has one the tree knows. rCRS with
2759C was outranked by L0a1a1, the one node that carries 2759C, 80 mutations away; the
back-off from there found nothing supported, and the row was NA. When the back-off places
nothing, the reference's haplogroup is now tested as any node is and reported if it passes.

Expected calls are the tree's: a sequence one to three substitutions from rCRS, none of
them a state of H2a2a1's own lineage, is H2a2a1 with those as private variants.
"""

from __future__ import annotations

import warnings
from functools import cache

import pytest

from evehap.cli import TREE_TYPES
from evehap.core import backoff
from evehap.core.backoff import ROOT_TOO_DISTANT
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence, rsrs_root_sequence
from evehap.output.result import QC_WARNINGS, HaplogroupResult

BUNDLED = ("rcrs", "rcrs17", "rsrs")
FALLBACK = "REFERENCE_HAPLOGROUP_FALLBACK"
#: Substitutions one unrelated node of every bundled tree carries: 2759C is L0a1a1's;
#: 5563A and 14106C are both L0a1b2's
ONE = {2759: "C"}
TWO = {5563: "A", 14106: "C"}
#: 3555C is L0d1b2b2a*'s on the rcrs tree and in no node of the other two
RCRS_ONLY = {3555: "C"}
#: Positions shown by a sparse sample: 263, 2759, and no site of H2a2a's branch (8860, 15326)
SPARSE = frozenset(range(200, 400)) | frozenset(range(2700, 2900)) | frozenset(range(9000, 9400))
EVEN = frozenset(range(2, 16570, 2))


@cache
def _classifier(tree_type: str) -> Classifier:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    return Classifier(tree, reference=rcrs_sequence(), weights_path=str(config["weights"]))


def _profile(
    changes: dict[int, str],
    shown: frozenset[int] | None = None,
    source_format: str = "FASTA",
    depth: int | None = None,
    sequence: str | None = None,
) -> AlleleProfile:
    """rCRS (or ``sequence``) with ``changes``, at the positions ``shown`` (all if None)."""
    rcrs = rcrs_sequence()
    bases = sequence or rcrs
    profile = AlleleProfile(sample_id="s", source_format=source_format)
    for pos in range(1, len(rcrs) + 1):
        base = changes.get(pos, bases[pos - 1])
        if base == "N" or (shown is not None and pos not in shown):
            continue
        profile.add_observation(
            AlleleObservation(
                position=pos, ref_allele=rcrs[pos - 1], alleles={base: 1.0}, depth=depth
            )
        )
    return profile


def _call(tree_type: str, changes: dict[int, str], **how) -> HaplogroupResult:
    return _classifier(tree_type).classify(_profile(changes, **how))


@pytest.mark.parametrize("tree_type", BUNDLED)
@pytest.mark.parametrize("changes", [ONE, TWO], ids=["2759C", "5563A+14106C"])
def test_rcrs_with_private_variants_of_another_node_is_h2a2a1(tree_type, changes):
    assert _call(tree_type, changes).haplogroup == "H2a2a1"


def test_rcrs_with_3555c_is_h2a2a1_on_the_tree_that_knows_3555c():
    assert _call("rcrs", RCRS_ONLY).haplogroup == "H2a2a1"


def test_a_complete_read_sample_beside_the_reference_is_h2a2a1():
    """30 reads at every position: H2a2a1's 263 is one site, and the branch above it
    (8860, 15326) is observed, so one site is enough for reads too."""
    assert _call("rcrs", TWO, source_format="BAM", depth=30).haplogroup == "H2a2a1"


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_the_fallback_is_marked(tree_type):
    assert FALLBACK in _call(tree_type, TWO).warnings


def test_the_fallback_is_not_a_back_off():
    assert "BACKED_OFF" not in _call("rcrs", TWO).warnings


def test_the_fallback_is_a_called_row():
    assert _call("rcrs", TWO).call_status == "called"


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_the_fallback_scores_a_half(tree_type):
    """The reference fits wherever it was looked at (the share of the node's sites shown,
    near 1) and explains none of the sample's variants the tree knows (0): half."""
    assert _call(tree_type, TWO).confidence == 0.5


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_the_fallback_is_labelled_low(tree_type):
    assert _call(tree_type, TWO).quality == "low"


def test_the_private_variants_are_the_extra_mutations():
    extra = [str(mutation) for mutation in _call("rcrs", TWO).extra_mutations]
    assert extra == ["5563A", "14106C"]


def test_the_reference_haplogroup_expects_nothing_so_nothing_is_missing():
    assert _call("rcrs", TWO).missing_mutations == []


def test_the_fallback_names_the_best_scoring_haplogroup():
    """L0a1b2 is the one node with both 5563A and 14106C whose other mutations are fewest;
    its children L0a1b2a and L0a1b2* add mutations the sample lacks."""
    assert _call("rcrs", TWO).best_haplogroups == ["L0a1b2"]


def test_the_fallback_did_not_back_off_from_anywhere():
    assert _call("rcrs", TWO).backed_off_from is None


def test_the_fallback_counts_the_best_scoring_nodes():
    assert _call("rcrs", TWO).tied_nodes == 1


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_rcrs_itself_is_h2a2a1_as_before(tree_type):
    assert _call(tree_type, {}).haplogroup == "H2a2a1"


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_rcrs_itself_is_not_a_fallback(tree_type):
    assert FALLBACK not in _call(tree_type, {}).warnings


@pytest.mark.parametrize("tree_type", ["rcrs17", "rsrs"])
def test_a_variant_no_node_carries_leaves_h2a2a1_the_best_node_and_unmarked(tree_type):
    """3555C is in neither tree: H2a2a1 ranks first, so the row is an ordinary call."""
    assert _call(tree_type, RCRS_ONLY).warnings == []


def test_the_warning_is_documented():
    assert FALLBACK in QC_WARNINGS


# Controls: no call where the reference's own haplogroup is not shown either


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_half_a_sample_without_h2a2a1s_own_site_stays_a_no_call(tree_type):
    """Every even position: 14106C is shown, 263 (H2a2a1's own site) is not."""
    assert _call(tree_type, TWO, shown=EVEN).haplogroup == "NA"


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_sparse_reads_showing_one_site_of_h2a2a1_stay_a_no_call(tree_type):
    """One read over 800 positions, 263 among them and nothing of the branch above: in
    read input one site below an unobserved branch places nothing (TASKS.md A25)."""
    result = _call(tree_type, ONE, shown=SPARSE, source_format="BAM", depth=1)
    assert result.haplogroup == "NA"


def test_a_sparse_sequence_showing_h2a2a1s_own_site_is_h2a2a1():
    """The same 800 positions as a sequence: one observed own site reports a node in
    sequence input (TASKS.md A1), the reference's haplogroup as any other."""
    assert _call("rcrs", ONE, shown=SPARSE).haplogroup == "H2a2a1"


def test_a_sparse_fallback_is_labelled_low():
    assert _call("rcrs", ONE, shown=SPARSE).quality == "low"


def test_a_sample_too_far_from_the_root_is_not_tested_as_the_reference(monkeypatch):
    """The RSRS with 40 transitions is confirmed at the root and refused as too distant:
    a sequence unlike any lineage of the tree. That refusal stands; the back-off walks
    once and the reference's haplogroup is not tried."""
    rsrs = rsrs_root_sequence()
    swap = {"A": "G", "G": "A", "C": "T", "T": "C"}
    changes = {pos: swap[rsrs[pos - 1]] for pos in range(1000, 5000, 100)}
    walks = []
    walk = backoff._backed_off

    def counted(tree, parents, expected, start, *rest):
        walks.append(start)
        return walk(tree, parents, expected, start, *rest)

    monkeypatch.setattr(backoff, "_backed_off", counted)
    result = _classifier("rsrs").classify(_profile(changes, sequence=rsrs))
    assert (result.warnings, len(walks)) == ([ROOT_TOO_DISTANT], 1)


# Rows that do not change: the walk from the best node places an ancestor (TASKS.md A40)


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_rcrs_with_5459t_still_backs_off_to_l3(tree_type):
    assert _call(tree_type, {5459: "T"}).haplogroup == "L3"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_rcrs_with_73g_still_backs_off_to_h(tree_type):
    assert _call(tree_type, {73: "G"}).haplogroup == "H"


# The reference's haplogroup is read from the tree, not named


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_the_reference_haplogroup_is_the_scored_node_that_expects_nothing(tree_type):
    classifier = _classifier(tree_type)
    rooting = backoff.root_tree(classifier.phylotree, classifier._scorer.expected_states)
    scored = {name for name, _ in classifier._scorer.score_all(_profile({}), top_n=10**6)}
    assert [name for name in rooting.reference if name in scored] == ["H2a2a1"]


def test_a_tree_without_the_reference_haplogroup_has_no_fallback():
    """With no node that expects nothing, the back-off places nothing as before."""
    classifier = _classifier("rcrs")
    scorer = classifier._scorer
    rooting = backoff.root_tree(classifier.phylotree, scorer.expected_states)
    profile = _profile(TWO)
    placement = backoff.place(
        classifier.phylotree,
        rooting.parents,
        scorer.score_all(profile, top_n=10**6),
        scorer.expected_states,
        lambda pos, key: scorer.carries(profile, pos, key),
        kept=rooting.kept,
        recurrence=rooting.recurrence,
        reference=(),
    )
    assert placement.node is None
