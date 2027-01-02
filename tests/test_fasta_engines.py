"""The fast FASTA reader gives what the reference reader gives (TASKS.md R13).

A call can stay the same while the profile under it changes, so the two readers
(``evehap.adapters.fasta_switch``) are held to each other on the whole ``AlleleProfile``:
every attribute, with the order of its observations, and a refusal by its exception type
and message (``evehap.adapters.fasta_engines``). The reference reader
(``EVEHAP_FASTA=reference``) is the one the fast reader replaced, kept until this is
reviewed.

Here: what the fast reader is for (observations shared between records, made only where a
record differs; the chain not searched for where the anchors already rise), that sharing
cannot leak from one record to the next, a slice of the golden set, and generated records
of every kind (``tests/fasta_records.py``) that together reach every line of the fast
reader. ``scripts/compare_fasta_engines.py`` runs the same comparison on any input and
prints the counts.
"""

from __future__ import annotations

import dataclasses
import gzip
import sys
from collections.abc import Iterator
from pathlib import Path
from typing import Any

import pytest
import yaml

import evehap
from evehap.adapters import fasta_alignment, fasta_engines, fasta_placement, fasta_profile
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_engines import (
    ATTRIBUTES,
    REFUSAL,
    Tally,
    compare,
    compare_call,
    comparing,
    describe,
    differing_attributes,
    unreached,
)
from evehap.adapters.fasta_switch import ENGINE_ENV, FAST, REFERENCE, default_engine
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.resources import RCRS_FASTA
from tests.fasta_records import SHARP_S, Aligned, aligned_by_hand, records

GOLDEN = Path(__file__).parent / "fixtures" / "golden" / "1kg_phase3_chrMT_golden.fasta.gz"
#: The golden set has 129 records (tests/fixtures/golden/README.md)
GOLDEN_RECORDS = 129
#: One record in this many is the fast tier's slice
STEP = 20
CI = Path(__file__).parent.parent / ".github" / "workflows" / "ci.yml"
REF = rcrs_sequence()


def _other(base: str) -> str:
    return "C" if base == "A" else "A"


#: The rCRS with three substitutions, at 100, 2000 and 9000
THREE = "".join(
    _other(base) if position in (100, 2000, 9000) else base
    for position, base in enumerate(REF, start=1)
)
#: The rCRS with a base inserted after 5000: of another length, so it is aligned
INSERTED = REF[:5000] + "A" + REF[5000:]


@pytest.fixture(autouse=True)
def _engine_not_set(monkeypatch: pytest.MonkeyPatch) -> None:
    """Each test here names the reader it needs: CI runs the fast tier once with
    ``EVEHAP_FASTA=reference``, and these tests must not take it from there."""
    monkeypatch.delenv(ENGINE_ENV, raising=False)


def _adapter(engine: str = FAST, force: bool = False) -> FASTAAdapter:
    adapter = FASTAAdapter(str(RCRS_FASTA), force_alignment=force)
    adapter.engine = engine
    return adapter


def _aligned_call(aligned: Aligned) -> fasta_engines.Call:
    def call(adapter: FASTAAdapter) -> AlleleProfile:
        return adapter._extract_variants_from_alignment(
            aligned.aligned_ref,
            aligned.aligned_sample,
            aligned.name,
            aligned.rotation,
            aligned.fragment,
            aligned.unknown,
        )

    return call


def _generated(per_kind: int, slow: bool) -> Tally:
    """The tally of both readers on ``per_kind`` generated records of each kind and on
    the alignments written by hand."""
    tally = Tally()
    plain, forced = _adapter(), _adapter(force=True)
    for record in records(per_kind, slow=slow):
        compare(forced if record.force else plain, record.name, record.sequence, tally)
    for aligned in aligned_by_hand():
        compare_call(plain, aligned.name, _aligned_call(aligned), tally)
    return tally


@pytest.fixture(scope="module")
def generated() -> Tally:
    return _generated(1, slow=False)


# --- the switch -----------------------------------------------------------------------------


def test_the_reader_is_the_fast_one_unless_told_otherwise() -> None:
    assert default_engine() == FAST


def test_the_environment_selects_the_reference_reader(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv(ENGINE_ENV, "reference")
    assert default_engine() == REFERENCE


def test_an_empty_reader_variable_is_as_if_unset(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv(ENGINE_ENV, "")
    assert default_engine() == FAST


def test_a_reader_that_does_not_exist_is_refused(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv(ENGINE_ENV, "rust")
    with pytest.raises(ValueError, match="EVEHAP_FASTA must be fast or reference, not 'rust'"):
        default_engine()


def test_an_adapter_takes_the_reader_named_when_it_is_made(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv(ENGINE_ENV, "reference")
    assert FASTAAdapter(str(RCRS_FASTA)).engine == REFERENCE


@pytest.mark.skipif(not CI.is_file(), reason="needs a source tree")
def test_ci_runs_the_fast_tier_with_the_reference_reader_too() -> None:
    """``docs/design/rust-core.md``, "Two implementations": the fast tier runs on both,
    each in a job of its own (``test`` and ``test-reference``)."""
    jobs = yaml.safe_load(CI.read_text(encoding="utf-8"))["jobs"]
    steps = [*jobs["test"]["steps"], *jobs["test-reference"]["steps"]]
    fast = [step for step in steps if "not slow" in step.get("run", "")]
    assert [step.get("env", {}).get(ENGINE_ENV) for step in fast] == [None, "reference"]


# --- what the fast reader is for ------------------------------------------------------------


def _observations_made(monkeypatch: pytest.MonkeyPatch) -> list[int]:
    """The positions of the observations made from now on."""
    made: list[int] = []
    post_init = AlleleObservation.__post_init__

    def counted(self: AlleleObservation) -> None:
        made.append(self.position)
        post_init(self)

    monkeypatch.setattr(AlleleObservation, "__post_init__", counted)
    return made


def test_two_records_share_the_observation_of_a_reference_base() -> None:
    adapter = _adapter()
    first, second = adapter._profile("a", THREE), adapter._profile("b", INSERTED)
    assert first.observations[5000] is second.observations[5000]


def test_a_record_read_by_position_makes_observations_only_where_it_differs(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    adapter = _adapter()
    adapter._profile("warm", REF)
    made = _observations_made(monkeypatch)
    adapter._profile("s", THREE)
    assert made == [100, 2000, 9000]


def test_an_aligned_record_makes_observations_only_where_it_differs(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    adapter = _adapter()
    adapter._profile("warm", REF)
    made = _observations_made(monkeypatch)
    adapter._profile("s", THREE[:5000] + "A" + THREE[5000:])
    assert made == [100, 2000, 9000]


def test_the_reference_reader_makes_an_observation_for_every_position(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """What the fast reader is held to, and why it is the faster."""
    made = _observations_made(monkeypatch)
    _adapter(REFERENCE)._profile("s", THREE)
    assert len(made) == len(REF) - 1  # all but the placeholder N at 3107


def test_the_chain_is_not_searched_for_where_the_anchors_already_rise(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    searched: list[int] = []
    longest_chain = fasta_alignment._longest_chain

    def counted(anchors: list[tuple[int, int]]) -> list[tuple[int, int]]:
        searched.append(len(anchors))
        return longest_chain(anchors)

    monkeypatch.setattr(fasta_alignment, "_longest_chain", counted)
    _adapter()._profile("s", INSERTED)
    assert searched == []


def test_the_chain_is_searched_for_where_an_anchor_falls_back() -> None:
    """Two stretches of the record in the other order: their anchors do not rise."""
    swapped = REF[:3000] + REF[6000:9000] + REF[3000:6000] + REF[9000:]
    anchors = fasta_alignment._lone_anchors(REF, swapped)
    assert fasta_alignment._chain(anchors) != anchors


def test_a_chain_that_is_searched_for_is_the_longest_chain() -> None:
    swapped = REF[:3000] + REF[6000:9000] + REF[3000:6000] + REF[9000:]
    anchors = fasta_alignment._lone_anchors(REF, swapped)
    assert fasta_alignment._chain(anchors) == fasta_alignment._longest_chain(anchors)


# --- shared observations cannot be changed, and nothing leaks between records ---------------


def _shared_observation() -> AlleleObservation:
    return _adapter()._profile("s", REF).observations[5000]


def test_a_shared_observation_s_field_cannot_be_set() -> None:
    with pytest.raises(dataclasses.FrozenInstanceError):
        _shared_observation().position = 1  # type: ignore[misc]


def test_a_shared_observation_s_alleles_cannot_be_changed() -> None:
    with pytest.raises(TypeError):
        _shared_observation().alleles["G"] = 1.0  # type: ignore[index]


def test_a_shared_observation_already_knows_its_major_allele() -> None:
    """Nothing is written to it when a profile first asks."""
    fasta_profile._shared.cache_clear()
    shared = fasta_profile._shared("FASTA").observations[5000]
    assert "major_allele" in vars(shared)


def test_a_profile_s_observations_are_its_own_dictionary() -> None:
    profile = _adapter()._profile("s", REF)
    assert profile.observations is not fasta_profile._shared("FASTA").observations


def test_emptying_one_profile_leaves_the_next_record_s_as_the_reference_reader_s() -> None:
    adapter = _adapter()
    spoiled = adapter._profile("a", THREE)
    spoiled.observations.clear()
    spoiled.covered_positions.clear()
    after = describe(adapter._profile("b", THREE))
    assert differing_attributes(after, describe(_adapter(REFERENCE)._profile("b", THREE))) == []


def test_adding_to_one_profile_leaves_the_shared_observations_as_they_were() -> None:
    adapter = _adapter()
    profile = adapter._profile("a", THREE)
    profile.add_observation(AlleleObservation(3107, "N", {"A": 1.0}, source="FASTA"))
    assert 3107 not in fasta_profile._shared("FASTA").observations


# --- the pieces, each against the one it replaces -------------------------------------------


@pytest.fixture(scope="module")
def sequences() -> list[str]:
    return [record.sequence for record in records(1, slow=False)]


def test_the_chain_s_anchors_are_those_of_the_reference_reader(sequences: list[str]) -> None:
    differing = [
        number
        for number, sequence in enumerate(sequences)
        if fasta_alignment._lone_anchors(REF, sequence.upper())
        != fasta_alignment._anchors(REF, sequence.upper())
    ]
    assert differing == []


def test_the_chain_is_that_of_the_reference_reader(sequences: list[str]) -> None:
    differing = [
        number
        for number, sequence in enumerate(sequences)
        if fasta_alignment.anchor_chain(REF, sequence, FAST)
        != fasta_alignment.anchor_chain(REF, sequence, REFERENCE)
    ]
    assert differing == []


def test_placement_s_anchors_are_those_of_the_reference_reader(sequences: list[str]) -> None:
    differing = [
        number
        for number, sequence in enumerate(sequences)
        if fasta_placement._found_anchors(sequence, REF) != fasta_placement._anchors(sequence, REF)
    ]
    assert differing == []


def test_the_agreeing_anchors_are_those_of_the_reference_reader(sequences: list[str]) -> None:
    differing = []
    for number, sequence in enumerate(sequences):
        anchors = fasta_placement._anchors(sequence, REF)
        if anchors and fasta_placement._agreeing(
            anchors, len(REF), FAST
        ) != fasta_placement._agreeing(anchors, len(REF), REFERENCE):
            differing.append(number)
    assert differing == []


def test_of_two_starts_as_common_the_first_seen_is_the_one_agreed_with() -> None:
    """``Counter.most_common(1)``: the tie a second reader has to break the same way."""
    anchors = [(0, 500), (20, 520), (40, 3040), (60, 3060)]
    assert fasta_placement._agreeing(anchors, len(REF), FAST) == anchors[:2]


# --- the comparison can fail ----------------------------------------------------------------


def _described() -> dict[str, Any]:
    record = REF[:300] + "R" + REF[301:8270] + REF[8279:9000] + "NNACG" + REF[9000:]
    return describe(_adapter(REFERENCE)._profile("s", record))


def _altered(value: Any) -> Any:
    """``value`` as ``describe`` gives it, changed."""
    if isinstance(value, bool):
        return not value
    if isinstance(value, str):
        return value + "x"
    if value and value[0] == "set":
        return ("set", (*value[1], 99999))
    if value and value[0] == "list":
        return ("list", (*value[1], "x"))
    return (*value, (99999, "x"))


@pytest.mark.parametrize("name", ATTRIBUTES)
def test_a_change_to_any_attribute_is_a_difference(name: str) -> None:
    ours = _described()
    theirs = {**ours, name: _altered(ours[name])}
    assert differing_attributes(ours, theirs) == [name]


def test_observations_in_another_order_are_a_difference() -> None:
    ours = _described()
    theirs = {**ours, "observations": ours["observations"][::-1]}
    assert differing_attributes(ours, theirs) == ["observations"]


def test_a_code_s_alleles_in_another_order_are_a_difference() -> None:
    profile = AlleleProfile("s", "FASTA")
    other = AlleleProfile("s", "FASTA")
    profile.add_observation(AlleleObservation(301, "A", {"A": 0.5, "G": 0.5}))
    other.add_observation(AlleleObservation(301, "A", {"G": 0.5, "A": 0.5}))
    assert differing_attributes(describe(profile), describe(other)) == ["observations"]


def test_a_whole_number_for_a_fraction_is_a_difference() -> None:
    profile = AlleleProfile("s", "FASTA")
    other = AlleleProfile("s", "FASTA")
    profile.add_observation(AlleleObservation(301, "A", {"A": 1.0}))
    other.add_observation(AlleleObservation(301, "A", {"A": 1}))
    assert differing_attributes(describe(profile), describe(other)) == ["observations"]


def test_a_profile_with_an_attribute_the_comparison_does_not_know_is_refused() -> None:
    profile = AlleleProfile("s", "FASTA")
    profile.new_attribute = 1  # type: ignore[attr-defined]
    with pytest.raises(TypeError, match="does not know the profile attribute.*new_attribute"):
        describe(profile)


def test_a_fast_reader_that_reads_a_base_wrongly_is_caught(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    observation = fasta_profile._observation

    def wrong(position: int, ref: str, sample: str, source: str) -> AlleleObservation | None:
        return observation(position, ref, "R" if position == 2000 else sample, source)

    monkeypatch.setattr(fasta_profile, "_observation", wrong)
    tally = Tally()
    compare(_adapter(), "s", THREE, tally)
    assert tally.kinds["heteroplasmic_sites"] == 1


def test_a_fast_reader_that_reads_what_the_other_refuses_is_caught() -> None:
    def call(adapter: FASTAAdapter) -> AlleleProfile:
        if adapter.engine == REFERENCE:
            raise ValueError("refused")
        return AlleleProfile("s", "FASTA")

    tally = Tally()
    compare_call(_adapter(), "s", call, tally)
    assert tally.kinds == {REFUSAL: 1}


def test_a_refusal_in_other_words_is_caught() -> None:
    def call(adapter: FASTAAdapter) -> AlleleProfile:
        raise ValueError(f"refused by {adapter.engine}")

    tally = Tally()
    compare_call(_adapter(), "s", call, tally)
    assert tally.kinds == {REFUSAL: 1}


# --- equal, record by record ----------------------------------------------------------------


def _golden() -> list[str]:
    with gzip.open(GOLDEN, "rt") as handle:
        return [">" + record for record in handle.read().split(">")[1:]]


def _compared(tmp_path: Path, step: int) -> Tally:
    """The tally of classifying every ``step``-th golden record."""
    path = tmp_path / "slice.fasta"
    path.write_text("".join(_golden()[::step]))
    with comparing() as tally:
        rows = evehap.classify(path, tree_type="rcrs")
    assert [row.status for row in rows] == ["ok"] * len(rows)
    return tally


@pytest.fixture(scope="module")
def golden_slice(tmp_path_factory: pytest.TempPathFactory) -> Iterator[Tally]:
    with pytest.MonkeyPatch.context() as patch:
        patch.delenv(ENGINE_ENV, raising=False)  # a module's fixture is made before a test's
        yield _compared(tmp_path_factory.mktemp("golden"), STEP)


def test_every_record_of_the_golden_slice_is_compared(golden_slice: Tally) -> None:
    assert golden_slice.records == len(range(0, GOLDEN_RECORDS, STEP))


def test_the_golden_slice_s_profiles_are_equal(golden_slice: Tally) -> None:
    assert golden_slice.differing == []


def test_the_golden_slice_is_read_by_both_readers(golden_slice: Tally) -> None:
    assert golden_slice.engines == {FAST, REFERENCE}


def test_a_run_s_own_reader_is_the_fast_one(golden_slice: Tally) -> None:
    assert golden_slice.calling == {FAST}


def test_comparing_puts_the_reader_back() -> None:
    before = FASTAAdapter._profile
    with comparing():
        pass
    assert FASTAAdapter._profile is before


def test_the_generated_records_profiles_and_refusals_are_equal(generated: Tally) -> None:
    assert generated.differing == []


def test_every_generated_record_is_read_or_refused_by_both(generated: Tally) -> None:
    assert generated.profiles_equal + generated.refusals_equal == generated.records


def test_some_generated_records_are_refused(generated: Tally) -> None:
    """One that is not mtDNA. A record holding a sharp s was another until B22."""
    assert generated.refusals_equal >= 1


@pytest.mark.skipif(sys.version_info < (3, 12), reason="lines are counted from Python 3.12")
def test_the_generated_records_reach_every_line_of_the_fast_reader(generated: Tally) -> None:
    assert unreached(generated) == []


@pytest.mark.parametrize("force", [False, True])
def test_a_record_with_a_sharp_s_added_has_its_bases_where_they_are(force: bool) -> None:
    """Its upper case is two letters. A reader that upper-cased the record whole and paired
    the columns anyway read every base after it one position on; until B22 the record
    stopped with an internal error instead. It is one character, as any other
    (``tests/test_adapters/test_fasta_case.py``)."""
    record = REF[:7000] + SHARP_S + REF[7000:]
    assert _adapter(FAST, force)._profile("s", record).get_allele(9000) == REF[8999]


def test_the_c_tract_of_a39_is_read_as_the_reference_reader_reads_it() -> None:
    """TASKS.md A39, open: a C inserted after 309 and one after 315 come out as
    ``309.1CT 310C``. R13 moves no call, so that reading stays until A39 changes it."""
    record = REF[:309] + "C" + REF[309:315] + "C" + REF[315:]
    profile = _adapter()._profile("s", record)
    assert (profile.insertions, profile.get_allele(310)) == ({309: "CT"}, "C")


@pytest.mark.slow
def test_the_whole_golden_set_s_profiles_are_equal(tmp_path: Path) -> None:
    tally = _compared(tmp_path, 1)
    assert (tally.records, tally.differing) == (GOLDEN_RECORDS, [])


@pytest.mark.slow
def test_three_generated_records_of_every_kind_are_equal() -> None:
    assert _generated(3, slow=True).differing == []


def _nine_deleted_beside_a_code() -> str:
    """The rCRS without 8272-8280 and with a Y three bases past the join: the tree must
    choose where the deletion sits, so the profile holds a placement for it."""
    rcrs = rcrs_sequence()
    joined = rcrs[:8271] + rcrs[8280:]
    return joined[:8274] + "Y" + joined[8275:]


def test_a_deletion_beside_a_code_keeps_its_placement_in_the_fast_reader() -> None:
    profile = _adapter()._profile("placed", _nine_deleted_beside_a_code())
    assert len(profile.deletion_placements) == 1


def test_a_deletion_beside_a_code_is_placed_alike_by_both_readers() -> None:
    record = _nine_deleted_beside_a_code()
    fast = describe(_adapter()._profile("placed", record))
    assert (
        differing_attributes(fast, describe(_adapter(REFERENCE)._profile("placed", record))) == []
    )
