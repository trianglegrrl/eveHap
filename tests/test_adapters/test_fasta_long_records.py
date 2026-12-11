"""A long record with too few anchors is refused without a local alignment.

A record with fewer than MIN_ANCHORS anchors was judged by its best local alignment to
the circular reference, whatever its length: a random 1-Mb record took 168 s, and a
nuclear chromosome given by mistake would have run for hours. A human record with more
than MAX_JUDGED_BASES bases in stretches without an N has dozens of anchors, so such a
record is refused at once. A sparsely N-masked genome (no stretch long enough to hold an
anchor) is still judged and read.
"""

from __future__ import annotations

import random
import time
from typing import Any

import pytest

from evehap.adapters import fasta_placement
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_placement import (
    ANCHOR_LENGTH,
    MAX_JUDGED_BASES,
    MAX_JUDGED_LENGTH,
    place,
)
from evehap.cli import TREE_TYPES
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype

REF = rcrs_sequence()
NOT_MT = "does not look like human mtDNA"
#: Seconds a 1-Mb record may take to be refused (the anchor scan of both strands takes
#: about 2 s; the local alignment it replaced took 168 s)
REFUSAL_SECONDS = 15


def _random(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _judged(monkeypatch: pytest.MonkeyPatch) -> list[int]:
    """Records the lengths judged by local alignment from now on."""
    judged: list[int] = []
    real = fasta_placement._local_score

    def counting(sequence: str, reference: str) -> float:
        judged.append(len(sequence))
        return real(sequence, reference)

    monkeypatch.setattr(fasta_placement, "_local_score", counting)
    return judged


def test_a_megabase_record_without_anchors_is_refused_at_once() -> None:
    record = _random(1_000_000, 5)
    start = time.perf_counter()
    with pytest.raises(ValueError, match=NOT_MT) as error:
        place(record, REF)
    assert time.perf_counter() - start < REFUSAL_SECONDS
    assert "1,000,000 bases" in str(error.value)


def test_records_up_to_the_bound_are_judged_and_longer_ones_are_not(monkeypatch) -> None:
    judged = _judged(monkeypatch)
    for length in (MAX_JUDGED_BASES, MAX_JUDGED_BASES + 1):
        with pytest.raises(ValueError, match=NOT_MT):
            place(_random(length, 9), REF)
    assert judged == [MAX_JUDGED_BASES, MAX_JUDGED_BASES]


def test_only_stretches_that_can_hold_an_anchor_count(monkeypatch) -> None:
    """3,000 random bases with an N after every ANCHOR_LENGTH - 1: no stretch can hold an
    anchor, so the record is judged (and refused by its score) as before."""
    step = ANCHOR_LENGTH - 1
    record = "N".join(_random(3000, 2)[i : i + step] for i in range(0, 3000, step))
    judged = _judged(monkeypatch)
    with pytest.raises(ValueError, match=NOT_MT):
        place(record, REF)
    assert judged == [len(record), len(record)]


def test_a_sparsely_masked_genome_is_still_read() -> None:
    """H1 with half its bases N one by one: no anchor, judged, read as given."""
    rng = random.Random(1)
    genome = "".join(b if rng.random() < 0.5 else "N" for b in haplotype("rcrs", "H1").sequence())
    assert place(genome, REF).warnings == ()


def test_a_long_record_without_anchorable_stretches_is_refused_without_judging(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """An N every 15 bases leaves no stretch that can hold an anchor, so the length cap
    above did not apply and a 1-Mb record was judged for about 3 minutes. A record with
    too few anchors and more than MAX_JUDGED_LENGTH bases other than N is refused at once;
    its Ns do not count (a masked genome padded with Ns is read)."""
    judged: list[int] = []

    def local_score(sequence: str, reference: str) -> float:
        judged.append(0)
        return 0.0

    monkeypatch.setattr(fasta_placement, "_local_score", local_score)
    step = 14
    for count, judged_times in ((MAX_JUDGED_LENGTH, 2), (MAX_JUDGED_LENGTH + 1, 0)):
        bases = _random(count, 4)
        record = "N".join(bases[i : i + step] for i in range(0, len(bases), step))
        assert len(record) > MAX_JUDGED_LENGTH
        judged.clear()
        with pytest.raises(ValueError, match=NOT_MT):
            place(record, REF)
        assert len(judged) == judged_times


def test_a_megabase_record_with_an_n_every_15_bases_is_refused_at_once() -> None:
    bases = _random(1_000_000, 6)
    record = "N".join(bases[i : i + 14] for i in range(0, len(bases), 14))
    start = time.perf_counter()
    with pytest.raises(ValueError, match=NOT_MT):
        place(record, REF)
    assert time.perf_counter() - start < REFUSAL_SECONDS


def test_a_masked_genome_padded_with_ns_is_still_read() -> None:
    """J1c with an N every 15 bases and 10 kb of N on each side: 36.5 kb, but no more
    bases than one genome; the cap counts bases, not Ns."""
    genome = haplotype("rcrs", "J1c").sequence()
    masked = "".join("N" if i % 15 == 14 else b for i, b in enumerate(genome))
    record = "N" * 10_000 + masked + "N" * 10_000
    assert len(record) > MAX_JUDGED_LENGTH
    assert place(record, REF).warnings == ()


# --- Ns padding a record ---


def test_a_record_padded_with_more_ns_than_a_genome_is_refused_fast(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """MAX_JUDGED_LENGTH random bases with an N every 15, and 500 kb of N on each side:
    judged with its end Ns, it took 154 s before being refused.
    Only the record between its end Ns is judged. The local alignment is stood in for, so
    the check is what is handed to it, not how long a machine takes (a wall-clock bound
    failed on a slower machine)."""
    judged: list[str] = []

    def local_score(sequence: str, reference: str) -> float:
        judged.append(sequence)
        return 0.0

    monkeypatch.setattr(fasta_placement, "_local_score", local_score)
    bases = _random(MAX_JUDGED_LENGTH, 4)
    masked = "N".join(bases[i : i + 14] for i in range(0, len(bases), 14))
    with pytest.raises(ValueError, match=NOT_MT):
        place("N" * 500_000 + masked + "N" * 500_000, REF)
    assert [len(sequence) for sequence in judged] == [len(masked), len(masked)]
    assert judged[0] == masked


def test_a_masked_genome_padded_with_more_ns_than_a_genome_is_read_fast(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Read with its end Ns, J1c with an N every 15 and 500 kb of N on each side took
    64 s to align; its end Ns are not aligned. Checked by what is handed to
    the aligner, not by a wall-clock bound (12 s of 15 on the VM)."""
    genome = haplotype("rcrs", "J1c").sequence()
    masked = "".join("N" if i % 15 == 14 else b for i, b in enumerate(genome))
    reference = str(TREE_TYPES["rcrs"]["reference"])
    aligned: list[str] = []
    real = FASTAAdapter._align_sequences

    def recording(self: FASTAAdapter, ref: str, sample: str, *args: Any) -> object:
        aligned.append(sample)
        return real(self, ref, sample, *args)

    monkeypatch.setattr(FASTAAdapter, "_align_sequences", recording)
    profile = FASTAAdapter(reference_path=reference)._profile(
        "s", "N" * 500_000 + masked + "N" * 500_000
    )
    # rCRS's length once its end Ns are off, it is read position by position (F3): its
    # Ns are not differences
    assert aligned == []
    assert profile.get_allele(16069) == "T"  # J1c's 16069T


def test_the_ns_at_a_records_ends_are_not_judged(monkeypatch: pytest.MonkeyPatch) -> None:
    genome = haplotype("rcrs", "J1c").sequence()
    masked = "".join("N" if i % 15 == 14 else b for i, b in enumerate(genome))
    judged = _judged(monkeypatch)
    assert place("N" * 10_000 + masked + "N" * 10_000, REF).warnings == ()
    assert judged == [len(masked), len(masked)]


def test_the_ns_at_a_records_ends_do_not_count_towards_its_length() -> None:
    """J1c with an N every 15 bases and 20 kb of N on each side: 56,568 bases, Ns
    included, more than MAX_UNANCHORED_LENGTH, but the Ns at its ends are not judged,
    so it is read (bdc39d0 refused it)."""
    genome = haplotype("rcrs", "J1c").sequence()
    masked = "".join("N" if i % 15 == 14 else b for i, b in enumerate(genome))
    record = "N" * 20_000 + masked + "N" * 20_000
    assert len(record) > fasta_placement.MAX_UNANCHORED_LENGTH
    assert place(record, REF).warnings == ()
