"""A piece of the record as long as its piece of the reference, with few enough mismatches,
has one best alignment, the one with no gap, and is not handed to the aligner (TASKS.md R6).

The bound, by hand, from the scores (match 2, mismatch -1, a gap's first base -10): with no
gap, L bases with m mismatches score 2(L - m) - m = 2L - 3m. Any other alignment of two
L-base pieces has a gap in each, so at most L - 1 aligned pairs and two gap openings: at
most 2(L - 1) - 20 = 2L - 22. No gap is strictly better when 3m < 22: up to 7 mismatches.
"""

from __future__ import annotations

import random

import pytest

from evehap.adapters import fasta_alignment
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_alignment import (
    FREE_ENDS,
    NO_FREE_ENDS,
    UNGAPPED_MAX_MISMATCHES,
    _align_piece,
    align,
)
from evehap.core.roots import rcrs_sequence
from evehap.resources import RCRS_FASTA

BASES = "ACGT"
#: Pieces a case generates for each count of mismatches
PIECES = 40


def _aligner(ends: str = NO_FREE_ENDS):
    return FASTAAdapter(str(RCRS_FASTA))._get_aligner(ends)


def _mutated(rng: random.Random, ref: str, places: list[int]) -> str:
    """``ref`` with another base at each of ``places``."""
    bases = list(ref)
    for i in places:
        bases[i] = rng.choice([b for b in BASES if b != ref[i].upper()])
    return "".join(bases)


def _random_piece(rng: random.Random, mismatches: int) -> tuple[str, str]:
    """A stretch of the rCRS and a copy with ``mismatches`` substitutions anywhere."""
    length = rng.randint(max(mismatches, 1), 400)
    start = rng.randrange(len(rcrs_sequence()) - length)
    ref = rcrs_sequence()[start : start + length]
    return ref, _mutated(rng, ref, rng.sample(range(length), mismatches))


def _repeat_piece(rng: random.Random, mismatches: int) -> tuple[str, str]:
    """A tandem repeat and a copy with ``mismatches`` substitutions side by side: where a
    shifted alignment with gaps comes closest to the one with none."""
    unit = "".join(rng.choice(BASES) for _ in range(rng.randint(1, 6)))
    ref = (unit * 60)[: rng.randint(max(mismatches, 2), 120)]
    first = rng.randrange(len(ref) - mismatches + 1)
    return ref, _mutated(rng, ref, list(range(first, first + mismatches)))


def _shifted_piece(rng: random.Random, mismatches: int) -> tuple[str, str]:
    """A piece whose copy is the piece moved one base along (the alignment with one gap at
    each end matches every other base), cut to the length that leaves ``mismatches``."""
    for _ in range(1000):
        length = rng.randint(mismatches + 1, 60)
        ref = "".join(rng.choice(BASES) for _ in range(length))
        sample = ref[1:] + rng.choice(BASES)
        if sum(a != b for a, b in zip(ref, sample, strict=True)) == mismatches:
            return ref, sample
    return _random_piece(rng, mismatches)


@pytest.mark.parametrize("make", [_random_piece, _repeat_piece, _shifted_piece])
@pytest.mark.parametrize("mismatches", range(UNGAPPED_MAX_MISMATCHES + 1))
def test_the_aligner_gives_no_gap_to_a_piece_within_the_bound(make, mismatches):
    rng = random.Random(f"{make.__name__}-{mismatches}")
    pieces = [make(rng, mismatches) for _ in range(PIECES)]
    gapped = [(r, s) for r, s in pieces if _align_piece(_aligner(), r, s) != (r, s)]
    assert gapped == []


def test_the_bound_is_seven_mismatches():
    assert UNGAPPED_MAX_MISMATCHES == 7


def test_one_mismatch_more_can_take_gaps():
    # 8 mismatches with no gap (score 2*8 - 3*8 = -8); moved one base along, 7 pairs match
    # and one gap opens in each piece (14 - 20 = -6)
    ref, sample = "ACGTACGT", "CGTACGTA"
    assert _align_piece(_aligner(), ref, sample) == ("ACGTACGT-", "-CGTACGTA")


def _refusing(allowed: tuple[str, ...] = ()):
    """An ``aligner_for`` that fails the test when asked for an aligner."""
    asked: list[str] = []

    def aligner_for(ends: str):
        asked.append(ends)
        if ends not in allowed:
            raise AssertionError(f"asked for the aligner ({ends})")
        return _aligner(ends)

    return aligner_for, asked


def test_a_piece_within_the_bound_is_not_aligned():
    ref = rcrs_sequence()[1000:1300]
    sample = _mutated(random.Random(1), ref, [5, 50, 51, 120, 200, 250, 299])
    aligner_for, _ = _refusing()
    assert align(aligner_for, ref, sample, fragment=False) == (ref, sample)


def test_a_piece_keeps_its_case():
    ref = rcrs_sequence()[1000:1300]
    aligner_for, _ = _refusing()
    assert align(aligner_for, ref, ref.lower(), fragment=False) == (ref, ref.lower())


def test_a_piece_with_one_mismatch_more_is_aligned():
    ref = rcrs_sequence()[1000:1300]
    sample = _mutated(random.Random(1), ref, [5, 50, 51, 120, 200, 250, 280, 299])
    aligner_for, asked = _refusing(allowed=(NO_FREE_ENDS,))
    align(aligner_for, ref, sample, fragment=False)
    assert asked == [NO_FREE_ENDS]


def test_a_piece_of_another_length_is_aligned():
    ref = rcrs_sequence()[1000:1300]
    aligner_for, asked = _refusing(allowed=(NO_FREE_ENDS,))
    align(aligner_for, ref, ref[:150] + ref[151:], fragment=False)
    assert asked == [NO_FREE_ENDS]


def test_a_piece_with_a_free_end_is_aligned():
    # A fragment's ends are free: the bound counts two gap openings, and a free end has none
    ref = rcrs_sequence()[1000:1300]
    aligner_for, asked = _refusing(allowed=(FREE_ENDS,))
    align(aligner_for, ref, ref, fragment=True)
    assert asked == [FREE_ENDS]


def test_an_empty_piece_is_left_to_the_aligner_path(monkeypatch):
    calls: list[tuple[str, str]] = []

    def record(aligner: object, ref: str, sample: str) -> tuple[str, str]:
        calls.append((ref, sample))
        return ref, sample

    monkeypatch.setattr(fasta_alignment, "_align_piece", record)
    align(lambda ends: None, "", "", fragment=False)
    assert calls == [("", "")]
