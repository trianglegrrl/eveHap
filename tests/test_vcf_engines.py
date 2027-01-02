"""The fast VCF reader gives what the reference reader gives (TASKS.md R17).

The fast reader does not visit a sample's cell that says only "reference"; the reference
reader (``EVEHAP_VCF=reference``) visits every cell, and is the one the fast reader
replaced, kept until this is reviewed. The two are held to each other on everything a pass
over the records leaves for a sample (``evehap.adapters.vcf_engines``): every attribute of
the profile, the count of called records, the calls kept by position and the ALTs disputed,
a failed sample by its words and a refused file by its exception.

Here: the switch; what the fast reader is for (the cells it does not visit, counted by
hand); expected values worked out by hand from the VCF specification and A23's rule for the
cells where skipping a visit could move a call; and the hand-made VCFs of
``tests/vcf_cell_cases.py``, which together reach every line of the fast reader.
``scripts/compare_vcf_engines.py`` runs the same comparison on any input and prints the
counts.
"""

from __future__ import annotations

import dataclasses
from pathlib import Path
from typing import Any

import pytest
import yaml

import evehap
from evehap.adapters import vcf_engines
from evehap.adapters.vcf import VCFAdapter
from evehap.adapters.vcf_engines import (
    ERROR,
    REFUSAL,
    Tally,
    comparing,
    describe_state,
    differing_names,
)
from evehap.adapters.vcf_switch import ENGINE_ENV, ENGINES, FAST, REFERENCE, default_engine
from evehap.core.profile import AlleleProfile
from evehap.resources import RCRS_FASTA
from tests.vcf_cell_cases import ONE_OVER_A_PASS, Case, case, cases, other

CI = Path(__file__).parent.parent / ".github" / "workflows" / "ci.yml"
CASES = cases()
#: The cases whose file is refused whole, by both readers alike
REFUSED = ("ref-not-rcrs",)
#: The case of 513 samples: read by both readers once here, not classified
LARGE = "one-over-a-pass"


@pytest.fixture(autouse=True)
def _engine_not_set(monkeypatch: pytest.MonkeyPatch) -> None:
    """Each test here names the reader it needs: CI runs the fast tier once with
    ``EVEHAP_VCF=reference``, and these tests must not take it from there."""
    monkeypatch.delenv(ENGINE_ENV, raising=False)


def _adapter(engine: str = FAST, **options: Any) -> VCFAdapter:
    adapter = VCFAdapter(str(RCRS_FASTA), **options)
    adapter.engine = engine
    return adapter


def _profiles(case_: Case, directory: Path, engine: str = FAST) -> dict[str, AlleleProfile]:
    """Each sample's profile of the case, read with ``engine``."""
    adapter = _adapter(engine, **case_.adapter_options(directory))
    read = adapter.extract_profiles(case_.write(directory))
    return {sample.sample_id: sample.profile for sample in read if sample.profile is not None}


def _compared(case_: Case, directory: Path, engine: str = FAST, path: str | None = None) -> Tally:
    """The tally of both readers on the case, read by an adapter whose own is ``engine``."""
    adapter = _adapter(engine, **case_.adapter_options(directory))
    with comparing() as tally:
        try:
            list(adapter.extract_profiles(path or case_.write(directory)))
        except ValueError:  # a file refused whole: the tally has compared the refusals
            pass
    return tally


@pytest.fixture(scope="module")
def tallies(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Tally]:
    """Every case read by both readers, the fast one the adapter's own."""
    directory = tmp_path_factory.mktemp("cases")
    with pytest.MonkeyPatch.context() as patch:
        patch.delenv(ENGINE_ENV, raising=False)
        return {case_.name: _compared(case_, directory) for case_ in CASES}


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
    with pytest.raises(ValueError, match="EVEHAP_VCF must be fast or reference, not 'rust'"):
        default_engine()


def test_an_adapter_takes_the_reader_named_when_it_is_made(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setenv(ENGINE_ENV, "reference")
    assert VCFAdapter(str(RCRS_FASTA)).engine == REFERENCE


@pytest.mark.skipif(not CI.is_file(), reason="needs a source tree")
def test_ci_runs_the_fast_tier_with_the_reference_reader_too() -> None:
    """``docs/design/rust-core.md``, "Two implementations": the fast tier runs on both,
    each in a job of its own (``test`` and ``test-reference``)."""
    jobs = yaml.safe_load(CI.read_text(encoding="utf-8"))["jobs"]
    steps = [*jobs["test"]["steps"], *jobs["test-reference"]["steps"]]
    fast = [step for step in steps if "not slow" in step.get("run", "")]
    assert [step.get("env", {}).get(ENGINE_ENV) for step in fast] == [None, "reference"]


# --- what the fast reader is for: cells visited, counted by hand ----------------------------


def _visits(case_: Case, directory: Path, engine: str, monkeypatch: pytest.MonkeyPatch) -> int:
    """How many cells the reader ``engine`` visits (``_read_state``) reading the case."""
    visited: list[int] = []
    read_state = VCFAdapter._read_state

    def counted(self: VCFAdapter, record: Any, caller: str, state: Any, *more: Any) -> None:
        visited.append(state.index)
        read_state(self, record, caller, state, *more)

    monkeypatch.setattr(VCFAdapter, "_read_state", counted)
    _profiles(case_, directory, engine)
    return len(visited)


def test_the_reference_reader_visits_every_cell(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Three records of twelve samples."""
    found = _visits(case("every-cell-and-plain-records"), tmp_path, REFERENCE, monkeypatch)
    assert found == 36


def test_the_fast_reader_visits_only_the_cells_that_are_not_a_plain_reference(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The first record has one ``0`` among its twelve cells (``0/0``, ``0|0`` and
    ``0/0/0`` are visited: only ``0`` is plain), the second is all ``0``, and the third
    has ``1`` and ``.``: 11 + 0 + 2."""
    found = _visits(case("every-cell-and-plain-records"), tmp_path, FAST, monkeypatch)
    assert found == 13


def test_a_record_with_another_format_field_is_visited_whole(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Three records of four cells with DP, AD or GQ, all visited, and a fourth of GT
    alone with one ``1``: 12 + 1."""
    assert _visits(case("depth-fields"), tmp_path, FAST, monkeypatch) == 13


def test_a_gvcf_is_visited_whole_from_its_first_block(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Three plain records before the block, with 2, 1 and 1 cells that are not ``0``;
    then the block and the record after it, four cells each: 4 + 8."""
    assert _visits(case("gvcf-from-a-later-record"), tmp_path, FAST, monkeypatch) == 12


def test_with_a_callable_bed_every_cell_is_visited(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A reference cell in the BED is evidence that the sample was called there
    (``vcf_coverage.observes``): two records of four cells."""
    assert _visits(case("callable-bed"), tmp_path, FAST, monkeypatch) == 8


def test_a_filtered_record_s_cells_are_not_visited(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Two of the three records are filtered; the third has one ``1``."""
    assert _visits(case("filtered"), tmp_path, FAST, monkeypatch) == 1


def test_a_file_of_513_samples_is_read_in_two_passes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    passes: list[int] = []
    read_records = VCFAdapter._read_records

    def counted(self: VCFAdapter, vcf: Any, contig: Any, caller: str, states: Any) -> Any:
        passes.append(len(states))
        return read_records(self, vcf, contig, caller, states)

    monkeypatch.setattr(VCFAdapter, "_read_records", counted)
    _profiles(case(LARGE), tmp_path)
    assert passes == [ONE_OVER_A_PASS - 1, 1]


# --- expected values worked out by hand -----------------------------------------------------


@pytest.fixture(params=ENGINES)
def engine(request: pytest.FixtureRequest) -> str:
    return str(request.param)


def test_a_missing_genotype_leaves_the_position_unobserved(tmp_path: Path, engine: str) -> None:
    """``.`` is no call (VCF 4.2, 1.4.2): not the reference."""
    assert 73 in _profiles(case("every-cell"), tmp_path, engine)["s2"].unobserved_positions


def test_a_reference_cell_leaves_the_position_observed(tmp_path: Path, engine: str) -> None:
    assert 73 not in _profiles(case("every-cell"), tmp_path, engine)["s0"].unobserved_positions


def test_a_reference_cell_makes_no_observation(tmp_path: Path, engine: str) -> None:
    assert _profiles(case("every-cell"), tmp_path, engine)["s0"].observations == {}


def test_an_alt_cell_is_the_alt(tmp_path: Path, engine: str) -> None:
    profile = _profiles(case("every-cell"), tmp_path, engine)["s1"]
    assert profile.observations[73].major_allele == other(73)


def test_a_mixture_beside_reference_cells_is_a_mixed_site(tmp_path: Path, engine: str) -> None:
    profile = _profiles(case("every-cell"), tmp_path, engine)["s5"]
    assert list(profile.heteroplasmic_sites) == [73]


@pytest.mark.parametrize(("sample", "called"), [("s0", 3), ("s1", 3), ("s2", 2), ("s11", 1)])
def test_the_called_records_are_counted_with_the_reference_cells(
    tmp_path: Path, engine: str, sample: str, called: int
) -> None:
    """Of three records: s0 has ``0``, ``0``, ``1``; s1 ``1``, ``0``, ``0``; s2 has ``.``
    at the first; s11 ``./.`` at the first and ``.`` at the third."""
    profile = _profiles(case("every-cell-and-plain-records"), tmp_path, engine)[sample]
    assert profile.metadata["vcf_called_records"] == called


def test_a_sample_of_reference_cells_only_is_assumed_reference(tmp_path: Path, engine: str) -> None:
    profile = _profiles(case("no-non-reference-cell"), tmp_path, engine)["s0"]
    assert profile.assumes_full_coverage is True


def test_a_sample_of_reference_cells_only_has_both_records_called(
    tmp_path: Path, engine: str
) -> None:
    profile = _profiles(case("no-non-reference-cell"), tmp_path, engine)["s0"]
    assert profile.metadata["vcf_called_records"] == 2


def test_a_sample_with_no_genotype_anywhere_is_not_assumed_reference(
    tmp_path: Path, engine: str
) -> None:
    profile = _profiles(case("no-genotype-anywhere"), tmp_path, engine)["s0"]
    assert profile.assumes_full_coverage is False


def test_a_filtered_record_leaves_a_reference_cell_unobserved(tmp_path: Path, engine: str) -> None:
    """The caller rejected the site: neither allele is trusted, the reference included."""
    assert 73 in _profiles(case("filtered"), tmp_path, engine)["s0"].unobserved_positions


def test_filtered_records_are_counted(tmp_path: Path, engine: str) -> None:
    profile = _profiles(case("filtered"), tmp_path, engine)["s0"]
    assert profile.metadata["vcf_filtered_records"] == 2


def test_a_filtered_record_included_reads_a_reference_cell_as_reference(
    tmp_path: Path, engine: str
) -> None:
    """s1 has ``1`` at the filtered 73 A>G and ``0`` at its filtered copy: s3 has ``0/1``
    and ``0``; s2 ``.`` and ``0``. Only the first record's cell leaves s2's 73 unobserved,
    so the record was read."""
    profile = _profiles(case("filtered-included"), tmp_path, engine)["s2"]
    assert profile.metadata["vcf_called_records"] == 2


def test_an_alt_one_included_record_refuses_and_its_copy_calls_is_unobserved(
    tmp_path: Path, engine: str
) -> None:
    """A23: s0 has ``0`` at 73 A>G and ``1`` at the same record written again."""
    profile = _profiles(case("filtered-included"), tmp_path, engine)["s0"]
    assert 73 in profile.unobserved_positions


@pytest.mark.parametrize("sample", ["s0", "s1"])
def test_an_alt_one_record_refuses_and_another_calls_is_unobserved(
    tmp_path: Path, engine: str, sample: str
) -> None:
    """A23: 73 A>G and 72 TA>TG are one ALT; s0 has ``0`` then ``1``, s1 ``1`` then ``0``."""
    profile = _profiles(case("disputed-alt"), tmp_path, engine)[sample]
    assert 73 in profile.unobserved_positions


@pytest.mark.parametrize("sample", ["s0", "s1"])
def test_a_disputed_alt_is_not_called(tmp_path: Path, engine: str, sample: str) -> None:
    assert 73 not in _profiles(case("disputed-alt"), tmp_path, engine)[sample].observations


@pytest.mark.parametrize("sample", ["s0", "s1"])
def test_a_disputed_alt_is_counted_as_a_conflict(tmp_path: Path, engine: str, sample: str) -> None:
    profile = _profiles(case("disputed-alt"), tmp_path, engine)[sample]
    assert profile.metadata["vcf_conflicting_positions"] == 1


def test_an_alt_both_records_call_is_called(tmp_path: Path, engine: str) -> None:
    profile = _profiles(case("disputed-alt"), tmp_path, engine)["s2"]
    assert profile.observations[73].major_allele == other(73)


def test_an_alt_both_records_refuse_is_the_reference(tmp_path: Path, engine: str) -> None:
    profile = _profiles(case("disputed-alt"), tmp_path, engine)["s3"]
    assert (profile.observations, profile.unobserved_positions) == ({}, set())


def test_an_alt_called_beside_a_missing_genotype_is_called(tmp_path: Path, engine: str) -> None:
    """s4 has ``1`` and ``.``: the second record's REF spans 72 and 73, both unobserved,
    but no record refuses the ALT."""
    profile = _profiles(case("disputed-alt"), tmp_path, engine)["s4"]
    assert profile.metadata["vcf_conflicting_positions"] == 0


def test_overlapping_records_of_different_alts_are_not_disputed(
    tmp_path: Path, engine: str
) -> None:
    """1000 Genomes chrMT writes 16189C at 16189 T>C or at 16183 ACCCCCT>CCCCCCC: a sample
    with ``1`` at one and ``0`` at the other carries 16189C."""
    profile = _profiles(case("overlapping-records-not-disputed"), tmp_path, engine)["s1"]
    assert profile.observations[16189].major_allele == other(16189)


@pytest.mark.parametrize("sample", ["s0", "s1"])
def test_a_disputed_insertion_is_unknown(tmp_path: Path, engine: str, sample: str) -> None:
    """A23: a C after 315 written at 315 and at 310, one record ``0`` and the other ``1``."""
    profile = _profiles(case("disputed-insertion"), tmp_path, engine)[sample]
    assert (profile.insertions, bool(profile.unknown_insertions)) == ({}, True)


def test_an_insertion_both_records_call_is_known(tmp_path: Path, engine: str) -> None:
    profile = _profiles(case("disputed-insertion"), tmp_path, engine)["s2"]
    assert (set(profile.insertions.values()), profile.unknown_insertions) == ({"C"}, set())


def test_an_insertion_both_records_refuse_is_absent(tmp_path: Path, engine: str) -> None:
    profile = _profiles(case("disputed-insertion"), tmp_path, engine)["s3"]
    assert (profile.insertions, profile.unknown_insertions) == ({}, set())


def test_a_deletion_spans_its_bases_beside_a_reference_cell_inside_it(
    tmp_path: Path, engine: str
) -> None:
    """s0 has the 9-base deletion and ``0`` at 8285 A>C, a record inside it."""
    profile = _profiles(case("deletion-and-a-record-inside-it"), tmp_path, engine)["s0"]
    deleted = [p for p, obs in profile.observations.items() if obs.major_allele == "-"]
    assert sorted(deleted) == list(range(8281, 8290))


def test_every_sample_of_513_has_a_profile(tmp_path: Path, engine: str) -> None:
    assert len(_profiles(case(LARGE), tmp_path, engine)) == ONE_OVER_A_PASS


def test_the_sample_after_a_full_pass_is_as_read_alone(tmp_path: Path) -> None:
    last = f"s{ONE_OVER_A_PASS - 1}"
    together = _profiles(case(LARGE), tmp_path)[last]
    alone = _adapter(REFERENCE, sample_id=last).extract_profile(case(LARGE).write(tmp_path))
    assert vars(together) == vars(alone)


# --- the comparison knows a difference ------------------------------------------------------


def _states(case_: Case, directory: Path) -> list[Any]:
    adapter = _adapter(REFERENCE)
    with vcf_engines._open_vcf(case_.write(directory)) as vcf:
        targets = list(enumerate(vcf.header.samples))
        return adapter._read_profiles(vcf, targets)


@pytest.mark.parametrize("name", ["called", "called_in_bed", "odd_depth"])
def test_a_change_to_what_a_reader_kept_is_a_difference(tmp_path: Path, name: str) -> None:
    state = _states(case("every-cell"), tmp_path)[1]
    before = describe_state(state)
    setattr(state, name, 7)
    assert differing_names(before, describe_state(state)) == [name]


def test_a_change_to_the_profile_is_a_difference(tmp_path: Path) -> None:
    state = _states(case("every-cell"), tmp_path)[1]
    before = describe_state(state)
    state.profile.mark_unobserved(9)
    assert differing_names(before, describe_state(state)) == ["unobserved_positions"]


def test_a_sample_failing_in_one_reader_only_is_a_difference(tmp_path: Path) -> None:
    state = _states(case("every-cell"), tmp_path)[1]
    before = describe_state(state)
    state.error = "broken"
    assert ERROR in differing_names(before, describe_state(state))


def test_a_whole_number_for_a_fraction_is_a_difference() -> None:
    assert differing_names({"called": 1}, {"called": 1.0}) == ["called"]


def test_comparing_puts_the_reader_back() -> None:
    before = VCFAdapter._read_profiles
    with comparing():
        pass
    assert VCFAdapter._read_profiles is before


def test_comparing_puts_back_the_reader_it_found(monkeypatch: pytest.MonkeyPatch) -> None:
    """The reader that was there, not the module's copy of it: a test that patches that
    copy (the one below) would otherwise leave its patch as the adapter's reader for
    every test after it on the worker."""
    before = VCFAdapter._read_profiles
    # put back when the test ends, whatever comparing() leaves
    monkeypatch.setattr(VCFAdapter, "_read_profiles", before)
    monkeypatch.setattr(vcf_engines, "_unwrapped_profiles", lambda self, vcf, targets: [])
    with comparing():
        pass
    assert VCFAdapter._read_profiles is before


def test_a_refusal_in_other_words_is_caught(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    unwrapped = vcf_engines._unwrapped_profiles

    def reworded(self: VCFAdapter, vcf: Any, targets: Any) -> Any:
        try:
            return unwrapped(self, vcf, targets)
        except ValueError as error:
            if self.engine == FAST:
                raise ValueError("no") from error
            raise

    monkeypatch.setattr(vcf_engines, "_unwrapped_profiles", reworded)
    assert _compared(case("ref-not-rcrs"), tmp_path).kinds == {REFUSAL: 1}


# --- every case, read by both readers -------------------------------------------------------


@pytest.mark.parametrize("name", [case_.name for case_ in CASES])
def test_the_two_readers_give_the_same(tallies: dict[str, Tally], name: str) -> None:
    assert tallies[name].differing == []


@pytest.mark.parametrize("name", [case_.name for case_ in CASES if case_.name not in REFUSED])
def test_every_sample_asked_for_is_compared(tallies: dict[str, Tally], name: str) -> None:
    wanted = 1 if "sample_id" in case(name).options else len(case(name).names())
    assert tallies[name].samples == wanted


@pytest.mark.parametrize("name", [case_.name for case_ in CASES if case_.name not in REFUSED])
def test_every_sample_compared_has_an_equal_profile(tallies: dict[str, Tally], name: str) -> None:
    assert tallies[name].profiles_equal == tallies[name].samples


@pytest.mark.parametrize("name", REFUSED)
def test_a_file_refused_is_refused_alike(tallies: dict[str, Tally], name: str) -> None:
    assert (tallies[name].passes, tallies[name].refusals_equal) == (1, 1)


def test_each_case_is_read_by_both_readers(tallies: dict[str, Tally]) -> None:
    assert {frozenset(tally.engines) for tally in tallies.values()} == {frozenset(ENGINES)}


def test_a_run_s_own_reader_is_the_fast_one(tallies: dict[str, Tally]) -> None:
    assert {frozenset(tally.calling) for tally in tallies.values()} == {frozenset({FAST})}


@pytest.mark.parametrize("name", ["every-cell", "disputed-alt", "gvcf-from-a-later-record"])
def test_the_comparison_is_the_same_from_the_reference_reader(tmp_path: Path, name: str) -> None:
    tally = _compared(case(name), tmp_path, REFERENCE)
    assert (tally.differing, tally.calling) == ([], {REFERENCE})


def _failing_at(patch: pytest.MonkeyPatch, position: int) -> None:
    """Make every ALT call at ``position`` fail, as a bug in reading it would."""
    add_alt_call = VCFAdapter._add_alt_call

    def failing(self: VCFAdapter, record: Any, *more: Any) -> None:
        if record.pos == position:
            raise RuntimeError("cannot read this call")
        add_alt_call(self, record, *more)

    patch.setattr(VCFAdapter, "_add_alt_call", failing)


def _unkeyable(patch: pytest.MonkeyPatch) -> None:
    """Make every ALT fail to be keyed (``_alt_note``), as a bug in keying it would."""

    def unkeyable(pos: int, ref: str, alt: str) -> Any:
        raise RuntimeError("cannot key this ALT")

    patch.setattr("evehap.adapters.vcf_records._alt_note", unkeyable)
    patch.setattr("evehap.adapters.vcf_cells._alt_note", unkeyable)


@pytest.fixture(scope="module")
def failing(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Tally]:
    """Both readers on samples made to fail: ``part-way``, every ALT call at 73 of three
    records (s1 ``1``, s7 ``1/1`` and s10 ``1|1``, each with ``0`` at the record after);
    ``unkeyable``, every ALT of two records of two samples."""
    directory = tmp_path_factory.mktemp("failing")
    found = {}
    with pytest.MonkeyPatch.context() as patch:
        patch.delenv(ENGINE_ENV, raising=False)
        _failing_at(patch, 73)
        found["part-way"] = _compared(case("every-cell-and-plain-records"), directory)
    with pytest.MonkeyPatch.context() as patch:
        patch.delenv(ENGINE_ENV, raising=False)
        _unkeyable(patch)
        found["unkeyable"] = _compared(case("no-non-reference-cell"), directory)
    return found


@pytest.mark.parametrize("name", ["part-way", "unkeyable"])
def test_samples_made_to_fail_are_read_alike(failing: dict[str, Tally], name: str) -> None:
    assert failing[name].differing == []


def test_samples_failing_part_way_fail_in_both_readers(failing: dict[str, Tally]) -> None:
    assert failing["part-way"].errors_equal == 3


def test_the_samples_beside_those_failing_part_way_are_read(failing: dict[str, Tally]) -> None:
    assert failing["part-way"].profiles_equal == 9


def test_a_record_whose_alt_cannot_be_keyed_fails_its_samples_in_both_readers(
    failing: dict[str, Tally],
) -> None:
    """The reference reader fails each sample with ``0`` there, where it keys the ALT the
    sample refuses; the fast reader leaves such a record to it."""
    assert failing["unkeyable"].errors_equal == 2


def test_a_fast_reader_that_forgets_the_reference_cells_is_caught(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Without the end-of-pass bookkeeping, the count of called records and the disputed
    ALT's positions are wrong."""
    from evehap.adapters import vcf_cells

    monkeypatch.setattr(vcf_cells.ReferenceCells, "settle", lambda self: None)
    kinds = _compared(case("disputed-alt"), tmp_path).kinds
    assert {"called", "unobserved_positions"} <= set(kinds)


def test_the_cases_reach_every_line_of_the_fast_reader(
    tallies: dict[str, Tally], failing: dict[str, Tally]
) -> None:
    """The cases, and the two sets of samples made to fail: a sample that has failed is
    passed over at the end of the pass, and a record whose ALT cannot be keyed is left to
    the reference reader's way."""
    if not vcf_engines.engine_lines.can_count():
        pytest.skip("lines reached are counted on Python 3.12 or later")
    merged = Tally()
    assert merged.paths is not None
    for tally in [*tallies.values(), *failing.values()]:
        assert tally.paths is not None
        merged.paths.update(tally.paths)
    assert vcf_engines.unreached(merged) == []


def test_the_fast_reader_s_code_is_what_the_lines_are_counted_of() -> None:
    names = {function.__qualname__ for function in vcf_engines._FAST_CODE}
    assert {"VCFAdapter._read_records", "ReferenceCells.settle", "plain_cells"} <= names


@pytest.mark.parametrize("name", ["plain-records-only", "format-fields-only"])
def test_the_cases_alone_do_not_reach_every_line(tmp_path: Path, name: str) -> None:
    """The count of lines is a real one: a set of VCFs with no record of one kind leaves
    lines of the fast reader unreached."""
    if not vcf_engines.engine_lines.can_count():
        pytest.skip("lines reached are counted on Python 3.12 or later")
    one = "no-non-reference-cell" if name == "plain-records-only" else "depth-not-declared"
    assert vcf_engines.unreached(_compared(case(one), tmp_path)) != []


# --- the rows -------------------------------------------------------------------------------


def _rows(path: str, engine: str, monkeypatch: pytest.MonkeyPatch, **options: Any) -> list[dict]:
    """Every field of each row but its provenance, with the reader ``engine``."""
    monkeypatch.setenv(ENGINE_ENV, engine)
    rows = evehap.classify(path, **options)
    return [
        {f.name: getattr(row, f.name) for f in dataclasses.fields(row) if f.name != "provenance"}
        for row in rows
    ]


def _rows_differ(name: str, directory: Path, monkeypatch: pytest.MonkeyPatch) -> bool:
    path = case(name).write(directory)
    options = case(name).adapter_options(directory)
    by_fast = _rows(path, FAST, monkeypatch, **options)
    return repr(_rows(path, REFERENCE, monkeypatch, **options)) != repr(by_fast)


#: The cases classified in the fast tier: each loads the tree twice, about two seconds
QUICK = ("every-cell-and-plain-records", "disputed-alt", "filtered-included")


@pytest.mark.parametrize("name", QUICK)
def test_the_rows_are_the_same_with_either_reader(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, name: str
) -> None:
    assert not _rows_differ(name, tmp_path, monkeypatch)


@pytest.mark.slow
@pytest.mark.parametrize("name", [c.name for c in CASES if c.name not in (LARGE, *QUICK)])
def test_the_rows_of_every_other_case_are_the_same_with_either_reader(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, name: str
) -> None:
    assert not _rows_differ(name, tmp_path, monkeypatch)
