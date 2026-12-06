"""Two sequences of one length with few mismatches are aligned base to base without the
aligner (review Z mutant M1, which survived: the shortcut changes no result).

The shortcut cannot change a result: a gapped alignment of two sequences of length n
needs an insertion and a deletion, so scores at most 2(n - 1) - 21 = 2n - 23 (match 2,
gap open -10, extend -0.5), while the one gapless alignment with at most
MAX_GAPLESS_MISMATCHES (3) mismatches scores at least 2n - 9. It saves the aligner call
for the commonest case, a read differing from the major by substitutions.
"""

from __future__ import annotations

import random

import pytest

from evehap.adapters import region_alleles
from evehap.adapters.region_alleles import MAX_GAPLESS_MISMATCHES, _raw_columns
from evehap.core.roots import rcrs_sequence

SEEDS = 200


def _pair(seed: int) -> tuple[str, str]:
    """A stretch of rCRS and a copy with up to MAX_GAPLESS_MISMATCHES substitutions."""
    rng = random.Random(seed)
    reference = rcrs_sequence()
    length = rng.randrange(1, 40)
    start = rng.randrange(len(reference) - length)
    first = reference[start : start + length]
    second = list(first)
    for _ in range(rng.randrange(MAX_GAPLESS_MISMATCHES + 1)):
        second[rng.randrange(length)] = rng.choice("ACGT")
    return first, "".join(second)


def test_the_shortcut_gives_the_aligners_alignment(monkeypatch: pytest.MonkeyPatch) -> None:
    pairs = [_pair(seed) for seed in range(SEEDS)]
    shortcut = [_raw_columns(a, b) for a, b in pairs]
    monkeypatch.setattr(region_alleles, "MAX_GAPLESS_MISMATCHES", -1)
    assert [_raw_columns(a, b) for a, b in pairs] == shortcut


def test_the_shortcut_does_not_call_the_aligner(monkeypatch: pytest.MonkeyPatch) -> None:
    def no_aligner() -> None:
        raise AssertionError("aligner called")

    monkeypatch.setattr(region_alleles, "_aligner", no_aligner)
    first, second = "ACGTACGTAC", "ACCTACGAAC"
    assert _raw_columns(first, second) == [(i, i) for i in range(len(first))]
