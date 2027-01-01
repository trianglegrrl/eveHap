"""A FASTA record's plan made with less work (TASKS.md R25): which strand, where the
reference starts or the genome is cut, and where the alignment is cut.

The fast reader skips the turned strand's scan where it cannot win, takes the chain's
anchors from the placement's, and finds a run of anchors by its two ends. Each rests on a
fact about the rCRS that is tested here, and the plan and the whole profile are held to the
reference reader's, which makes no such shortcut, on records aimed at each rule's edge.
"""

from __future__ import annotations

import random
from collections.abc import Iterator
from contextlib import contextmanager
from typing import Any

import pytest

from evehap.adapters import fasta, fasta_alignment, fasta_placement
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_alignment import CUT_RUN, GENOME_COPIES, SPLIT_SPACING
from evehap.adapters.fasta_engines import describe
from evehap.adapters.fasta_placement import (
    ANCHOR_LENGTH,
    COMPLETE_GENOME_SLACK,
    INDEL_SLACK,
    MIN_ANCHORS,
    placed,
    reverse_complement,
    stretches_sound,
)
from evehap.adapters.fasta_switch import ENGINE_ENV, FAST, REFERENCE
from evehap.core.letter_case import upper_case
from evehap.core.roots import rcrs_sequence
from evehap.resources import RCRS_FASTA
from tests.fasta_records import SHARP_S

REF = rcrs_sequence()
L = len(REF)
MIDDLE = L // 2


@pytest.fixture(autouse=True)
def _engine_not_set(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv(ENGINE_ENV, raising=False)


def _rotated(start: int, genome: str = REF) -> str:
    """The genome written from the 0-based index ``start``."""
    return genome[start:] + genome[:start]


# --- the facts about the rCRS -------------------------------------------------------------------


def _circular_stretches() -> list[str]:
    circular = REF + REF[: ANCHOR_LENGTH - 1]
    return [circular[start : start + ANCHOR_LENGTH] for start in range(L)]


def test_every_stretch_of_the_rcrs_occurs_once_on_the_circle() -> None:
    assert len(set(_circular_stretches())) == 16569


def test_no_stretch_of_the_rcrs_is_the_reverse_complement_of_one() -> None:
    stretches = set(_circular_stretches())
    assert [s for s in stretches if reverse_complement(s) in stretches] == []


def test_the_rcrs_is_sound_for_the_shortcuts() -> None:
    assert stretches_sound(REF)


def test_every_character_is_turned_as_its_upper_case_is() -> None:
    """A stretch is an anchor by its upper case, and the turned strand is made from the
    record as written: a window and the window turned are one stretch and its reverse
    complement only if turning and raising the case can be done in either order."""
    characters = map(chr, range(0x110000))
    assert [
        character
        for character in characters
        if upper_case(reverse_complement(character)) != reverse_complement(upper_case(character))
    ] == []


def _with_a_repeat() -> str:
    """A reference in which a 40-base stretch occurs twice."""
    return REF[:3000] + REF[500:540] + REF[3000:]


def _with_a_turned_stretch() -> str:
    """A reference that holds the reverse complement of 40 of its own bases."""
    return REF[:3000] + reverse_complement(REF[500:540]) + REF[3000:]


@pytest.mark.parametrize("reference", [_with_a_repeat(), _with_a_turned_stretch()])
def test_another_reference_may_not_be_sound(reference: str) -> None:
    assert not stretches_sound(reference)


@pytest.mark.parametrize("reference", [_with_a_repeat(), _with_a_turned_stretch()])
def test_a_reference_that_is_not_sound_gets_no_shortcut(reference: str) -> None:
    """No anchors are handed on, so the chain is scanned for; the placement is the
    reference reader's."""
    record = reference[2000:9000]
    found = placed(record, reference, FAST)
    assert (found.placement, found.anchors) == (
        placed(record, reference, REFERENCE).placement,
        None,
    )


def test_the_reference_reader_is_handed_no_anchors() -> None:
    assert placed(REF, REF, REFERENCE).anchors is None


def test_a_genome_as_given_hands_its_anchors_on() -> None:
    assert placed(REF, REF, FAST).anchors == [(i, i) for i in range(L - ANCHOR_LENGTH + 1)]


def test_a_cut_genome_hands_no_anchors_on() -> None:
    """Its anchors were found before it was cut, and cut at index 0 it is the same text:
    a genome written from 8285 was read with them against the reference started there."""
    found = placed(_rotated(MIDDLE), REF, FAST)
    assert (found.placement.cut, found.anchors) == (0, None)


# --- the plan and the profile, fast against reference ------------------------------------------


@contextmanager
def _watched(monkeypatch: pytest.MonkeyPatch) -> Iterator[list[Any]]:
    """Records what a reading decides: each placement, and each list of cuts with the
    text it cuts."""
    seen: list[Any] = []
    real_placed, real_cuts = fasta.placed, fasta_alignment.cuts

    def watching_placed(*args: Any, **kwargs: Any) -> Any:
        found = real_placed(*args, **kwargs)
        seen.append(("placement", tuple(found.placement)))
        return found

    def watching_cuts(ref: str, sample: str, *args: Any, **kwargs: Any) -> Any:
        found = real_cuts(ref, sample, *args, **kwargs)
        seen.append(("cuts", REF.find(ref[:60]), sample, tuple(found)))
        return found

    with monkeypatch.context() as patch:
        patch.setattr(fasta, "placed", watching_placed)
        patch.setattr(fasta_alignment, "cuts", watching_cuts)
        yield seen


def _reading(
    monkeypatch: pytest.MonkeyPatch, engine: str, record: str, force: bool = False
) -> tuple[list[Any], tuple[str, Any]]:
    """The record's plan and its profile, every attribute, or its refusal."""
    adapter = FASTAAdapter(str(RCRS_FASTA), force_alignment=force)
    adapter.engine = engine
    with _watched(monkeypatch) as plan:
        try:
            outcome: tuple[str, Any] = ("profile", describe(adapter._profile("s", record)))
        except Exception as error:  # noqa: BLE001 - a refusal is compared, of any type
            outcome = ("refusal", (type(error).__qualname__, str(error)))
    return plan, outcome


def _as_the_reference_reader(monkeypatch: pytest.MonkeyPatch, record: str) -> bool:
    return _reading(monkeypatch, FAST, record) == _reading(monkeypatch, REFERENCE, record)


@pytest.mark.parametrize("start", range(8280, 8301))
def test_a_genome_written_from_beside_the_middle_reads_as_by_the_reference_reader(
    monkeypatch: pytest.MonkeyPatch, start: int
) -> None:
    """1-based starts 8280 to 8300: at 8285 to 8295 the genome is cut at index 0."""
    assert _as_the_reference_reader(monkeypatch, _rotated(start - 1))


def test_a_genome_written_from_8285_is_cut_at_its_first_base(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    plan, _ = _reading(monkeypatch, FAST, _rotated(8284))
    assert plan[0] == ("placement", (_rotated(8284), 8284, (), 0))


def test_a_genome_written_from_8285_has_no_variant(monkeypatch: pytest.MonkeyPatch) -> None:
    """By hand: it is the rCRS, so nothing is inserted (read with the uncut genome's
    anchors it was cut wrongly, and a R9b1b came out H2a2a1 at 0.140)."""
    adapter = FASTAAdapter(str(RCRS_FASTA))
    profile = adapter._profile("s", _rotated(8284))
    assert (dict(profile.insertions), profile.get_allele(8285)) == ({}, REF[8284])


def _pieces(forward: int, turned: int, joint: str = "", turned_first: bool = False) -> str:
    """``forward`` bases of the rCRS as given joined to ``turned`` bases of it turned."""
    given = REF[2000 : 2000 + forward]
    other = reverse_complement(REF[9000 : 9000 + turned])
    return other + joint + given if turned_first else given + joint + other


#: A piece of each strand, the lengths a base apart: as many anchors as given as turned,
#: one more and one fewer, so that the half bound is met exactly, just, and not
HALVES = [
    pytest.param(_pieces(n, n + d, joint, first), id=f"{n}{d:+d}-{joint!r}-{first}")
    for n in (29, 30, 48, 100, 400)
    for d in (-1, 0, 1)
    for joint in ("", "N" * 19, "R")
    for first in (False, True)
]


@pytest.mark.parametrize("record", HALVES)
def test_a_record_half_on_each_strand_reads_as_by_the_reference_reader(
    monkeypatch: pytest.MonkeyPatch, record: str
) -> None:
    assert _as_the_reference_reader(monkeypatch, record)


def _anchors(record: str) -> tuple[int, int, int]:
    """Anchors as given, anchors turned, and windows."""
    given = len(fasta_placement._anchors(record, REF))
    turned = len(fasta_placement._anchors(reverse_complement(record), REF))
    return given, turned, len(record) - ANCHOR_LENGTH + 1


def test_the_halves_hold_a_record_at_the_bound_and_one_on_each_side() -> None:
    """Joined with nothing, 19 windows span the join: half the windows are anchors as
    given only if the turned piece is 19 shorter."""
    sides = set()
    for extra in (-20, -19, -18):
        given, _, windows = _anchors(_pieces(400, 400 + extra))
        sides.add((2 * given > windows) - (2 * given < windows))
    assert sides == {-1, 0, 1}


@pytest.mark.parametrize("extra", [-20, -19, -18])
@pytest.mark.parametrize("first", [False, True])
def test_a_record_at_the_half_bound_reads_as_by_the_reference_reader(
    monkeypatch: pytest.MonkeyPatch, extra: int, first: bool
) -> None:
    assert _as_the_reference_reader(monkeypatch, _pieces(400, 400 + extra, turned_first=first))


def _with_19_bases_turned() -> str:
    """A 500-base reference that holds 19 of its bases (100 to 118) turned, at 300: one
    base short of what would make it unsound, so that every window of a record can be an
    anchor on one strand or the other."""
    rng = random.Random(25)
    text = "".join(rng.choice("ACGT") for _ in range(481))
    return text[:300] + reverse_complement(text[100:119]) + text[300:]


def _every_window_an_anchor(given: int, turned: int) -> str:
    """A record of ``_with_19_bases_turned`` with ``given`` windows that are anchors as
    given and ``turned`` that are anchors turned, and no other window: bases of the
    reference up to the 19, the 19, and then what comes before their turned copy, turned."""
    reference = _with_19_bases_turned()
    return reference[100 - given : 119] + reverse_complement(reference[300 - turned : 300])


def test_the_small_reference_is_sound() -> None:
    assert stretches_sound(_with_19_bases_turned())


@pytest.mark.parametrize(("given", "turned"), [(80, 80), (80, 81), (81, 80), (79, 81)])
def test_a_record_s_windows_can_all_be_anchors_of_one_strand_or_the_other(
    given: int, turned: int
) -> None:
    reference, record = _with_19_bases_turned(), _every_window_an_anchor(given, turned)
    counts = (
        len(fasta_placement._anchors(record, reference)),
        len(fasta_placement._anchors(reverse_complement(record), reference)),
        len(record) - ANCHOR_LENGTH + 1,
    )
    assert counts == (given, turned, given + turned)


@pytest.mark.parametrize(
    ("given", "turned", "warnings"),
    [
        (80, 80, ()),  # exactly half: as many turned, and a tie reads as given
        (81, 80, ()),
        (80, 81, ("REVERSE_COMPLEMENTED",)),  # one window under half, and one more turned
        (79, 81, ("REVERSE_COMPLEMENTED",)),
    ],
)
def test_a_record_one_window_under_half_as_given_may_be_the_turned_strand_s(
    given: int, turned: int, warnings: tuple[str, ...]
) -> None:
    """By hand: the strand with more anchors, and as given if they are as many."""
    reference, record = _with_19_bases_turned(), _every_window_an_anchor(given, turned)
    assert placed(record, reference, FAST).placement.warnings == warnings


def test_a_record_with_a_third_of_its_anchors_as_given_is_turned() -> None:
    """By hand: 100 bases as given (81 anchors) and 200 turned (181): turned has more."""
    record = _pieces(100, 200)
    assert placed(record, REF, FAST).placement.warnings == ("REVERSE_COMPLEMENTED",)


def test_as_many_anchors_on_each_strand_reads_as_given() -> None:
    """By hand: a piece and its own reverse complement, 281 anchors each way."""
    piece = REF[5000:5300]
    record = piece + reverse_complement(piece)
    assert (_anchors(record)[:2], placed(record, REF, FAST).placement.warnings) == ((281, 281), ())


def test_the_strand_with_few_anchors_is_still_judged() -> None:
    """Nine anchors as given are all of a 28-base record's windows, and too few."""
    record = REF[3000:3028]
    assert placed(record, REF, FAST).placement == placed(record, REF, REFERENCE).placement


def _others() -> dict[str, str]:
    tandem = {
        f"a tandem duplication of {n}": REF[:6000] + REF[6000 - n : 6000] + REF[6000:]
        for n in (9, 19, 20, 21, 80, 300)
    }
    fragment = {
        f"a fragment with a tandem duplication of {n}": REF[5100:6000]
        + REF[6000 - n : 6000]
        + REF[6000:6900]
        for n in (20, 21, 300)
    }
    return {
        **tandem,
        **fragment,
        "a genome written twice": REF + REF,
        "a rotated genome written twice": _rotated(4000) * 2,
        "a genome and 900 bases more": REF + REF[:900],
        "a fragment across the origin": REF[16000:] + REF[:576],
        "a fragment across the origin, turned": reverse_complement(REF[16000:] + REF[:576]),
        "a fragment that ends 19 bases short of the origin": REF[15000 : L - 19],
        "a fragment that ends at the origin": REF[15000:],
        "a fragment from the origin": REF[:1500],
        "a genome turned": reverse_complement(REF),
        "a rotated genome turned": reverse_complement(_rotated(12000)),
        "a genome 50 bases short at its end": REF[: L - COMPLETE_GENOME_SLACK],
        "a genome 51 bases short at its end": REF[: L - COMPLETE_GENOME_SLACK - 1],
        "a genome 50 bases short at its start": REF[COMPLETE_GENOME_SLACK:],
        "a genome with 50 bases deleted": REF[:7000] + REF[7000 + INDEL_SLACK :],
        "a genome with 51 bases deleted": REF[:7000] + REF[7051:],
        "a genome with a base inserted and one deleted": REF[:4000]
        + "A"
        + REF[4000:9000]
        + REF[9001:],
        "a genome with a block moved": REF[8000:12000] + REF[3000:8000] + REF[12000:] + REF[:3000],
        "a sharp s in a rotated genome": _rotated(9000)[:3000] + SHARP_S + _rotated(9000)[3000:],
        "a sharp s in a fragment across the origin": REF[16000:] + SHARP_S + REF[:576],
        "U for T, turned": reverse_complement(REF[2000:2600]).replace("T", "U"),
        "lower case, rotated": _rotated(700).lower(),
        "nineteen bases": REF[:19],
        "twenty bases": REF[:20],
        "empty": "",
    }


@pytest.mark.parametrize("name", sorted(_others()))
def test_a_record_reads_as_by_the_reference_reader(
    monkeypatch: pytest.MonkeyPatch, name: str
) -> None:
    assert _as_the_reference_reader(monkeypatch, _others()[name])


@pytest.mark.parametrize("name", ["a genome written twice", "a fragment across the origin"])
def test_a_forced_record_reads_as_by_the_reference_reader(
    monkeypatch: pytest.MonkeyPatch, name: str
) -> None:
    record = _others()[name]
    fast = _reading(monkeypatch, FAST, record, force=True)
    assert fast == _reading(monkeypatch, REFERENCE, record, force=True)


@pytest.mark.slow
@pytest.mark.parametrize("start", range(0, L, 97))
def test_a_genome_written_from_anywhere_reads_as_by_the_reference_reader(
    monkeypatch: pytest.MonkeyPatch, start: int
) -> None:
    assert _as_the_reference_reader(monkeypatch, _rotated(start))


# --- the chain's anchors from the placement's ----------------------------------------------------


def _chains(record: str, rotation: int = 0) -> tuple[Any, Any]:
    """The chain from the placement's anchors, and the reference reader's."""
    reference = _rotated(rotation)
    anchors = fasta_placement._found_anchors(record, REF)
    handed = fasta_alignment.anchor_chain(reference, record, FAST, (anchors, rotation))
    return handed, fasta_alignment.anchor_chain(reference, record, REFERENCE)


@pytest.mark.parametrize("name", sorted(_others()))
def test_the_chain_from_the_placement_s_anchors_is_the_reference_reader_s(name: str) -> None:
    handed, scanned = _chains(_others()[name])
    assert handed == scanned


@pytest.mark.parametrize("rotation", [1, 19, 20, 576, 8284, 16000, 16549, 16550, 16568])
def test_the_chain_against_a_rotated_reference_is_the_reference_reader_s(rotation: int) -> None:
    """Anchors that run over the rotated reference's end are not the chain's."""
    record = _rotated(rotation)[: L - 700]
    handed, scanned = _chains(record, rotation)
    assert handed == scanned


def test_a_stretch_over_the_reference_s_end_is_no_anchor_of_the_chain() -> None:
    """By hand: the rCRS itself has 16,569 placement anchors on the circle and 16,550
    stretches that lie within its text."""
    anchors = [(i, i) for i in range(L)]
    chain = fasta_alignment.anchor_chain(REF, REF, FAST, (anchors, 0))
    assert chain == anchors[: L - ANCHOR_LENGTH + 1]


def test_a_duplication_of_one_stretch_leaves_neither_copy_in_the_chain() -> None:
    """By hand: 20 bases written twice are one stretch at two places of the record, not a
    genome apart, so neither is an anchor; the two lie next to each other among the
    anchors found, at one reference index."""
    record = REF[:6000] + REF[5980:6000] + REF[6000:]
    chain = fasta_alignment.anchor_chain(
        REF, record, FAST, (fasta_placement._found_anchors(record, REF), 0)
    )
    assert [anchor for anchor in chain if anchor[1] == 5980] == []


def test_a_copy_a_genome_away_is_still_an_anchor() -> None:
    record = REF + REF
    chain = fasta_alignment.anchor_chain(
        REF, record, FAST, (fasta_placement._found_anchors(record, REF), 0)
    )
    assert len(chain) == L - ANCHOR_LENGTH + 1


def _one_stretch_twice(apart: int) -> str:
    """One stretch of the rCRS, and the same stretch ``apart`` bases on, with nothing
    between that is an anchor: two anchors next to each other at one reference index."""
    return REF[5000:5020] + "N" * (apart - ANCHOR_LENGTH) + REF[5000:5020]


@pytest.mark.parametrize("apart", [40, L - 51, L - 50, L, L + 50, L + 51, 2 * L])
def test_two_anchors_at_one_reference_index_are_not_taken_as_rising(apart: int) -> None:
    handed, scanned = _chains(_one_stretch_twice(apart))
    assert handed == scanned


def test_a_stretch_twice_a_genome_apart_is_one_anchor_of_the_chain() -> None:
    """By hand: both are anchors (a genome apart), and a chain rises, so it holds one."""
    handed, _ = _chains(_one_stretch_twice(L))
    assert len(handed) == 1


def test_a_stretch_twice_less_than_a_genome_apart_is_no_anchor() -> None:
    handed, _ = _chains(_one_stretch_twice(L - 51))
    assert handed == []


def test_anchors_that_stay_at_one_reference_index_do_not_rise() -> None:
    """The chain is searched for unless each anchor is further on than the last."""
    anchors = [(0, 5000), (L, 5000), (L + 1, 5001)]
    assert fasta_alignment._chain(anchors) == fasta_alignment._longest_chain(anchors)


@pytest.mark.parametrize(
    ("away", "alone"),
    [
        (L + 50, True),
        (L + 51, False),
        (L - 50, True),
        (L - 51, False),
        (2 * L + 50, True),
        (3 * L, False),
    ],
)
def test_a_copy_is_a_genome_s_copy_within_the_slack(away: int, alone: bool) -> None:
    """COMPLETE_GENOME_SLACK is 50, and a record holds at most GENOME_COPIES genomes."""
    assert (GENOME_COPIES, fasta_alignment._alone([100, 100 + away], 100, L)) == (3, alone)


# --- the agreed start ----------------------------------------------------------------------------


def _agreeing(anchors: list[tuple[int, int]]) -> list[tuple[int, int]]:
    return fasta_placement._agreeing(anchors, L, FAST)


def test_anchors_whose_starts_are_the_slack_apart_agree() -> None:
    """INDEL_SLACK is 50. The starts are 500 three times, then 550, 551 and 450: those 50
    after and 50 before the most common agree, the one 51 after does not."""
    anchors = [(0, 500), (20, 520), (40, 540), (60, 610), (80, 631), (100, 550)]
    assert _agreeing(anchors) == [(0, 500), (20, 520), (40, 540), (60, 610), (100, 550)]


def test_starts_on_either_side_of_the_origin_agree() -> None:
    """A start 10 before the origin and one 30 after it are 40 apart on the circle."""
    anchors = [(20, 10), (40, 30), (60, 50), (0, 30)]
    assert _agreeing(anchors) == anchors


def test_a_start_is_counted_round_the_circle() -> None:
    """(record 100, reference 40) and (record 0, reference 16509) put the record's first
    base at the same place, 60 before the origin: two of one start against one of another."""
    anchors = [(100, 40), (300, 9000), (0, L - 60)]
    assert _agreeing(anchors) == [(100, 40), (0, L - 60)]


def test_of_two_starts_as_common_the_one_seen_first_wins_when_it_is_the_later_in_value() -> None:
    anchors = [(0, 9000), (20, 9020), (40, 540), (60, 560)]
    assert _agreeing(anchors) == anchors[:2]


@pytest.mark.parametrize("seed", range(40))
def test_the_agreeing_anchors_of_any_anchors_are_the_reference_reader_s(seed: int) -> None:
    rng = random.Random(seed)
    starts = [
        rng.choice((0, 3, 49, 50, 51, 100, L - 50, L - 51, L - 1, 8000))
        for _ in range(rng.randint(1, 12))
    ]
    anchors = [
        (i, (i + start) % L) for start in starts for i in rng.sample(range(2000), rng.randint(1, 4))
    ]
    assert _agreeing(anchors) == fasta_placement._agreeing(anchors, L, REFERENCE)


# --- the cuts ------------------------------------------------------------------------------------


def _random_chain(rng: random.Random) -> tuple[list[tuple[int, int]], int]:
    """Runs of anchors on one diagonal with gaps, shifts and short runs between them."""
    chain: list[tuple[int, int]] = []
    i, r = rng.randrange(3), rng.randrange(3)
    for _ in range(rng.randint(1, 30)):
        for _ in range(rng.choice((1, 59, 60, 61, 119, 120, 121, 122, 400, 700, 1300))):
            chain.append((i, r))
            i, r = i + 1, r + 1
        i += rng.choice((1, 1, 2, 21, 300))
        r += rng.choice((1, 1, 2, 21, 300))
    return chain, i + rng.choice((0, 10, 400, 499, 500, 501, 520))


@pytest.mark.parametrize("seed", range(300))
def test_a_run_found_by_its_ends_is_the_run_found_anchor_by_anchor(seed: int) -> None:
    chain, length = _random_chain(random.Random(seed))
    assert fasta_alignment._cuts_by_ends(chain, length) == fasta_alignment._cuts_by_lookup(
        chain, length
    )


def test_some_random_chains_have_cuts_and_some_have_none() -> None:
    found = [
        len(fasta_alignment._cuts_by_lookup(*_random_chain(random.Random(s)))) for s in range(300)
    ]
    assert (min(found), max(found) > 5) == (0, True)


def test_a_cut_needs_sixty_anchors_on_each_side() -> None:
    """By hand: CUT_RUN is 121. A run of 1,200 anchors from record index 0 has its first
    cut at the first anchor SPLIT_SPACING from the start, its middle at 500; a run of 120
    has none."""
    run = [(i, i + 7) for i in range(1200)]
    short = [(i, i + 7) for i in range(120)]
    cuts = (fasta_alignment._cuts_by_ends(run, 1219), fasta_alignment._cuts_by_ends(short, 5000))
    assert ((CUT_RUN, SPLIT_SPACING), cuts) == ((121, 500), ([(500, 507)], []))


def test_a_run_broken_sixty_anchors_on_is_no_place_to_cut() -> None:
    """The anchor 60 on is there, but a base further in the reference."""
    chain = [(i, i) for i in range(550)] + [(i, i + 1) for i in range(550, 1400)]
    assert fasta_alignment._cuts_by_ends(chain, 1419) == fasta_alignment._cuts_by_lookup(
        chain, 1419
    )


def test_direct_calls_still_scan_for_the_chain() -> None:
    """``cuts`` without anchors handed to it, as the tests of windows call it."""
    record = REF[:5000] + REF[5001:]
    assert fasta_alignment.cuts(REF, record) == fasta_alignment.cuts(REF, record, REFERENCE)


# --- whether to align ----------------------------------------------------------------------------


def _substituted(count: int) -> str:
    """The rCRS with ``count`` bases substituted, 150 apart."""
    bases = list(REF)
    for index in range(100, 100 + 150 * count, 150):
        bases[index] = "A" if bases[index] != "A" else "C"
    return "".join(bases)


@pytest.mark.parametrize(("count", "aligned"), [(100, False), (101, True)])
@pytest.mark.parametrize("engine", [FAST, REFERENCE])
def test_a_record_of_the_reference_s_length_is_aligned_past_a_hundred_differences(
    engine: str, count: int, aligned: bool
) -> None:
    """NAIVE_DIFF_THRESHOLD is 100: a hundred differences are read position by position."""
    adapter = FASTAAdapter(str(RCRS_FASTA))
    adapter.engine = engine
    record = _substituted(count)
    assert adapter._needs_alignment(REF, record, placed(record, REF, engine).anchors) is aligned


def test_few_anchors_are_not_enough_to_skip_the_turned_strand() -> None:
    """MIN_ANCHORS is 10: nine anchors, every window of the record, are judged."""
    assert (MIN_ANCHORS, len(fasta_placement._found_anchors(REF[3000:3028], REF))) == (10, 9)
