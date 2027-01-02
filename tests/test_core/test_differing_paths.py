"""Which profiles are read where they differ, and what that reading rests on (TASKS.md R20).

A profile is read short only if it is mostly the shared reference observations of its
reader: a complete FASTA record of the fast reader, an HSD row of most of the range. Every
other profile is read in full, as before. The short answers start from the tree table's
own answers for the reference (``StateTable.assumed``), which is right only while those
are what the shared observations answer: held here for every bundled tree and for the
mitoLeaf fragment, by the full pass over each shared dictionary.
"""

from __future__ import annotations

import pickle
from pathlib import Path

import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.microarray import MicroarrayAdapter
from evehap.adapters.vcf import VCFAdapter
from evehap.cli import TREE_TYPES
from evehap.core import shared_observations
from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.profile_facts import profile_facts
from evehap.core.scorer import ENGINE_ENV, KulczynskiScorer
from evehap.core.shared_observations import differences, register, shared_for
from evehap.core.state_answers import StateTable, _read_observations, state_answers, state_table
from evehap.inputs import BUNDLED_REFERENCE
from tests.test_core.test_differing_positions import (
    KINDS,
    REF,
    VARIANTS,
    classifier_of,
    fasta_profile,
    hsd_profile,
    mutated,
    one_by_one,
    read,
    scorer_of,
)
from tests.test_scoring_once import _tree

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures"
BUNDLED = tuple(TREE_TYPES)
TREES = (*BUNDLED, "mitoleaf fragment")
BOTH = pytest.mark.parametrize("kind", KINDS)
EACH_TREE = pytest.mark.parametrize("tree", TREES)


@pytest.fixture(autouse=True)
def _fast_reader(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv("EVEHAP_FASTA", raising=False)


def _table(tree: str, reference: str | None = REF) -> StateTable:
    if tree == "mitoleaf fragment":
        loaded = Phylotree.load(str(FIXTURES / "mitoleaf" / "tree-fragment.json"))
    else:
        loaded = _tree(tree)
    return KulczynskiScorer(loaded, reference)._states()


def _shared(kind: str, directory: Path) -> dict[int, AlleleObservation]:
    read(kind, directory)  # the reader makes its shared observations on first use
    found = shared_for(kind)
    assert found is not None
    return dict(found.observations)


def _full_pass(
    table: StateTable, observations: dict[int, AlleleObservation]
) -> tuple[list[bool | None], list[bool]]:
    carried: list[bool | None] = [None] * table.size
    shows = [False] * table.size
    _read_observations(table.sites, observations, carried, shows)
    return carried, shows


# ---------------------------------------------------------------- what the short answers rest on


def test_the_three_bundled_trees_are_held() -> None:
    assert sorted(BUNDLED) == ["rcrs", "rcrs17", "rsrs"]


@BOTH
@EACH_TREE
def test_the_table_s_assumed_answers_are_the_shared_observations_own(
    kind: str, tree: str, tmp_path: Path
) -> None:
    table = _table(tree)
    assert list(table.assumed) == _full_pass(table, _shared(kind, tmp_path))[0]


@BOTH
@EACH_TREE
def test_the_table_s_assumed_reference_states_are_the_shared_observations_own(
    kind: str, tree: str, tmp_path: Path
) -> None:
    table = _table(tree)
    assert list(table.assumed_shows) == _full_pass(table, _shared(kind, tmp_path))[1]


@EACH_TREE
def test_the_table_says_its_assumed_answers_are_the_rcrs_read(tree: str) -> None:
    assert _table(tree).rcrs_read is True


@EACH_TREE
def test_the_assumed_answers_are_for_every_state_but_the_insertions(tree: str) -> None:
    # or the comparisons above would hold for a table that answers nothing
    # nor the either states, which have no answer until a sample is read (TASKS.md A43)
    table = _table(tree)
    assert table.assumed_shows.count(True) == table.firm - len(table.insertions)


@EACH_TREE
def test_the_tables_hold_insertion_states(tree: str) -> None:
    assert len(_table(tree).insertions) >= 2


def test_a_table_without_a_reference_is_not_the_rcrs_read() -> None:
    assert _table("rcrs", None).rcrs_read is False


def test_a_table_for_another_reference_is_not_the_rcrs_read() -> None:
    assert _table("rcrs", mutated((73, "G"))).rcrs_read is False


def test_a_table_with_a_state_where_the_rcrs_has_no_base_is_not_the_rcrs_read() -> None:
    # 3107: the shared observations have none there, and ``assumed`` answers for it
    assert state_table([(73, "G", None), (3107, "C", None)], REF).rcrs_read is False


def test_a_table_with_a_state_past_the_rcrs_is_not_the_rcrs_read() -> None:
    assert state_table([(73, "G", None), (16570, "C", None)], REF + "A").rcrs_read is False


@pytest.mark.parametrize(
    "table",
    [
        state_table([(73, "G", None), (3107, "C", None)], REF),
        state_table([(73, "G", None), (263, "G", None)], None),
        state_table([(73, "G", None), (263, "G", None)], mutated((263, "G"))),
    ],
    ids=["a state at 3107", "no reference", "another reference"],
)
def test_a_table_that_is_not_the_rcrs_read_is_answered_in_full(table: StateTable) -> None:
    profile = fasta_profile(mutated(*VARIANTS))
    apart = differences(profile)
    assert apart is not None
    assert state_answers(table, profile, False, apart) == state_answers(table, profile, False)


@BOTH
def test_the_shared_observations_are_every_base_of_the_rcrs(kind: str, tmp_path: Path) -> None:
    by_hand = {position: base for position, base in enumerate(REF, start=1) if base != "N"}
    read_back = {p: obs.major_allele for p, obs in _shared(kind, tmp_path).items()}
    assert read_back == by_hand


def _changed(kind: str, directory: Path, obs: AlleleObservation | None) -> dict:
    observations = _shared(kind, directory)
    if obs is None:
        del observations[7028]
    else:
        observations[obs.position] = obs
    return observations


@pytest.mark.parametrize(
    "obs",
    [
        AlleleObservation(7028, "C", {"T": 1.0}),
        AlleleObservation(7028, "C", {"C": 1.0}, depth=3),
        AlleleObservation(7028, "C", {"C": 0.6, "T": 0.4}),
        AlleleObservation(7028, "T", {"T": 1.0}),
        AlleleObservation(3107, "N", {"C": 1.0}),
        None,
    ],
    ids=["a variant", "a depth", "two alleles", "another base", "a base at 3107", "a gap"],
)
def test_observations_that_are_not_the_rcrs_read_plainly_are_refused(
    obs: AlleleObservation | None, tmp_path: Path
) -> None:
    with pytest.raises(ValueError, match="not the rCRS's own"):
        register("made by hand", _changed("FASTA", tmp_path, obs))


def test_refused_observations_are_not_registered(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="not the rCRS's own"):
        register("made by hand", _changed("FASTA", tmp_path, None))
    assert shared_for("made by hand") is None


# ---------------------------------------------------------------- profiles that share nothing


def _bam(directory: Path) -> AlleleProfile:
    return BAMAdapter().extract_profile(str(FIXTURES / "ERR1341819.chrM.bam"))


def _vcf(directory: Path) -> AlleleProfile:
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=MT,length=16569>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", "s"]),
        *(
            "\t".join(["MT", str(p), ".", REF[p - 1], b, ".", ".", ".", "GT", "1"])
            for p, b in VARIANTS
        ),
    ]
    path = directory / "s.vcf"
    path.write_text("\n".join(lines) + "\n")
    return VCFAdapter(reference_path=str(BUNDLED_REFERENCE)).extract_profile(str(path))


def _microarray(directory: Path) -> AlleleProfile:
    return MicroarrayAdapter().extract_profile(str(FIXTURES / "arrays" / "yoruba_23andme.txt"))


def _reference_reader(directory: Path) -> AlleleProfile:
    read("FASTA", directory)  # so that the fast reader's observations are registered
    adapter = FASTAAdapter(reference_path=str(BUNDLED_REFERENCE))
    adapter.engine = "reference"
    return adapter._profile("s", mutated(*VARIANTS))


def _fragment(directory: Path) -> AlleleProfile:
    return fasta_profile(mutated(*VARIANTS)[1000:6000])


def _hsd_control_region(directory: Path) -> AlleleProfile:
    return hsd_profile(directory, "16024-16569;1-576", "73G", "263G")


def _hsd_without_a_range(directory: Path) -> AlleleProfile:
    return hsd_profile(directory, "?", "73G", "263G")


def _hsd_two_tokens(directory: Path) -> AlleleProfile:
    """Two tokens at 152 and at 249, states the tree holds (TASKS.md B23)."""
    return hsd_profile(
        directory, "16024-16569;1-576", "73G", "152C", "152A", "249d", "249G", "263G"
    )


def _by_hand(directory: Path) -> AlleleProfile:
    """Every base of the sequence, each observation made here: none is a shared one."""
    read("FASTA", directory)  # so that the fast reader's observations are registered
    profile = AlleleProfile("s", "FASTA")
    for position, base in enumerate(mutated(*VARIANTS), start=1):
        if base != "N":
            profile.add_observation(AlleleObservation(position, REF[position - 1], {base: 1.0}))
    return profile


def _another_format(directory: Path) -> AlleleProfile:
    profile = read("FASTA", directory)
    profile.source_format = "test"
    return profile


IN_FULL = {
    "BAM": _bam,
    "VCF": _vcf,
    "microarray": _microarray,
    "FASTA, the reference reader": _reference_reader,
    "FASTA, a fragment": _fragment,
    "HSD, the control region": _hsd_control_region,
    "HSD, no range": _hsd_without_a_range,
    "HSD, two tokens at a position": _hsd_two_tokens,
    "every observation made by hand": _by_hand,
    "a format with no shared observations": _another_format,
}
EACH_IN_FULL = pytest.mark.parametrize("name", IN_FULL)


@EACH_IN_FULL
def test_a_profile_that_shares_little_is_read_in_full(name: str, tmp_path: Path) -> None:
    assert profile_facts(IN_FULL[name](tmp_path)).apart is None


@pytest.mark.parametrize("name", ["FASTA, the reference reader", "every observation made by hand"])
def test_a_profile_that_shares_nothing_has_a_registered_format(name: str, tmp_path: Path) -> None:
    # it is read in full because it was walked and found its own, not for want of a walk
    assert shared_for(IN_FULL[name](tmp_path).source_format) is not None


@EACH_IN_FULL
def test_a_profile_that_shares_little_has_observations(name: str, tmp_path: Path) -> None:
    # or reading it in full would say nothing
    assert len(IN_FULL[name](tmp_path).observations) >= 2


@EACH_IN_FULL
def test_a_profile_read_in_full_has_get_variants_for_variants(name: str, tmp_path: Path) -> None:
    profile = IN_FULL[name](tmp_path)
    assert list(profile_facts(profile).variants) == profile.get_variants()


@EACH_IN_FULL
def test_a_profile_read_in_full_is_answered_state_by_state(name: str, tmp_path: Path) -> None:
    profile = IN_FULL[name](tmp_path)
    scorer = scorer_of("rcrs")
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert (answers.carried, answers.shows_reference) == one_by_one(scorer, profile)


TWO_TOKENS = ("73G", "152C", "152A", "249d", "249G", "263G")


def test_a_row_with_two_tokens_at_a_position_is_read_short(tmp_path: Path) -> None:
    assert profile_facts(hsd_profile(tmp_path, "1-16569", *TWO_TOKENS)).apart is not None


@pytest.mark.parametrize("tokens", [TWO_TOKENS, TWO_TOKENS[::-1]], ids=["written", "reversed"])
def test_two_tokens_read_short_are_answered_state_by_state(
    tokens: tuple[str, ...], tmp_path: Path
) -> None:
    """The short reading of a whole-range row answers for both states of a position, as
    asking each state of the profile does (TASKS.md B23)."""
    profile = hsd_profile(tmp_path, "1-16569", *tokens)
    scorer = scorer_of("rcrs")
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    assert (answers.carried, answers.shows_reference) == one_by_one(scorer, profile)


def test_two_tokens_read_short_are_both_carried(tmp_path: Path) -> None:
    profile = hsd_profile(tmp_path, "1-16569", *TWO_TOKENS)
    scorer = scorer_of("rcrs")
    answers = scorer.state_answers(profile, profile_facts(profile).apart)
    carried = {
        (pos, key)
        for (pos, key, _), held in zip(scorer._ordered_informative(), answers.carried, strict=True)
        if held and pos in (152, 249)
    }
    # 152A is in no motif of the tree (the weights file has no line for it), so it is no
    # state to answer for
    assert carried == {(152, "C"), (249, "-"), (249, "G")}


def test_two_tokens_read_short_have_get_variants_for_variants(tmp_path: Path) -> None:
    profile = hsd_profile(tmp_path, "1-16569", *TWO_TOKENS)
    assert sorted(profile_facts(profile).variants) == sorted(profile.get_variants())


def test_the_reference_reader_is_chosen_by_the_environment(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv("EVEHAP_FASTA", "reference")
    assert profile_facts(fasta_profile(mutated(*VARIANTS))).apart is None


def test_the_fast_reader_s_profile_of_the_same_record_is_read_short() -> None:
    assert profile_facts(fasta_profile(mutated(*VARIANTS))).apart is not None


def test_the_two_fasta_readers_profiles_get_the_same_call(tmp_path: Path) -> None:
    classifier = classifier_of("rcrs")
    fast = classifier.classify(fasta_profile(mutated(*VARIANTS)))
    assert classifier.classify(_reference_reader(tmp_path)) == fast


def test_a_profile_of_under_half_the_reference_is_not_walked(tmp_path: Path) -> None:
    profile = read("FASTA", tmp_path)
    for position in range(1, 8400):
        profile.observations.pop(position, None)
    assert differences(profile) is None


def test_a_profile_of_over_half_the_reference_is_read_short(tmp_path: Path) -> None:
    profile = read("FASTA", tmp_path)
    for position in range(1, 8200):
        profile.observations.pop(position, None)
    assert differences(profile) is not None


# ---------------------------------------------------------------- nothing is kept


@BOTH
def test_a_scorer_that_has_scored_keeps_what_one_that_has_not_keeps(
    kind: str, tmp_path: Path
) -> None:
    scored = KulczynskiScorer(_tree("rcrs"), REF)
    fresh = KulczynskiScorer(_tree("rcrs"), REF)
    fresh.score_all(_vcf(tmp_path))
    profile = read(kind, tmp_path)
    scored.score_all(profile, answers=scored.sample_answers(profile, None, differences(profile)))
    assert pickle.dumps(scored) == pickle.dumps(fresh)


@BOTH
def test_a_pickled_scorer_holds_no_observation(kind: str, tmp_path: Path) -> None:
    scorer = KulczynskiScorer(_tree("rcrs"), REF)
    profile = read(kind, tmp_path)
    scorer.score_all(profile, answers=scorer.sample_answers(profile, None, differences(profile)))
    assert b"AlleleObservation" not in pickle.dumps(scorer)


@BOTH
def test_a_classifier_sent_to_a_worker_makes_the_same_call(kind: str, tmp_path: Path) -> None:
    # ``--workers`` pickles the classifier before it has classified; one that has
    # classified does not pickle, before R20 or after (its rooting is a read-only mapping)
    profile = read(kind, tmp_path)
    sent = pickle.loads(pickle.dumps(Classifier(_tree("rcrs"), reference=REF)))
    assert sent.classify(profile) == classifier_of("rcrs").classify(profile)


@BOTH
def test_a_profile_keeps_nothing_of_where_it_differs(kind: str, tmp_path: Path) -> None:
    profile = read(kind, tmp_path)
    before = sorted(vars(profile))
    classifier_of("rcrs").classify(profile)
    assert sorted(vars(profile)) == before


def test_the_registry_holds_the_readers_dictionaries_alone(tmp_path: Path) -> None:
    for kind in KINDS:
        classifier_of("rcrs").classify(read(kind, tmp_path))
    held = {name for name in vars(shared_observations) if name.startswith("_") and name[1] != "_"}
    assert held == {"_REGISTERED", "_Shared", "_refuse_unless_plain"}


# ---------------------------------------------------------------- the engines


@BOTH
def test_the_python_engine_makes_the_compiled_engine_s_call(
    kind: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    profile = read(kind, tmp_path)
    monkeypatch.setenv(ENGINE_ENV, "rust")
    compiled = Classifier(_tree("rcrs"), reference=REF).classify(profile)
    monkeypatch.setenv(ENGINE_ENV, "python")
    assert Classifier(_tree("rcrs"), reference=REF).classify(profile) == compiled
