"""What a FASTA record costs to read (TASKS.md F3, F1, B5).

F3: an N or another ambiguity code is missing, not a difference, when deciding whether
a record of the reference's length needs aligning: a 16,569-bp record with N runs took
the alignment path (2-5 s) instead of the direct comparison.
"""

from __future__ import annotations

import random
import time

import pytest

from evehap.adapters import fasta_placement
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_placement import REVERSE_COMPLEMENTED, place, reverse_complement
from evehap.cli import TREE_TYPES
from evehap.core.roots import rcrs_sequence

REF = rcrs_sequence()
REFERENCE = str(TREE_TYPES["rcrs"]["reference"])
#: Seconds to judge both strands of a genome masked base by base, twice (0.2-0.4 s with
#: parasail on the VM; Biopython's aligner took 11 s)
JUDGING_SECONDS = 3


def _calls(adapter: FASTAAdapter, sequence: str) -> dict[int, dict[str, float]]:
    profile = adapter._profile("s", sequence)
    return {pos: dict(obs.alleles) for pos, obs in profile.observations.items()}


def _aligned(monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """Records each sample handed to the aligner from now on."""
    aligned: list[str] = []
    real = FASTAAdapter._align_sequences

    def recording(self: FASTAAdapter, ref: str, sample: str, *args: object) -> object:
        aligned.append(sample)
        return real(self, ref, sample, *args)

    monkeypatch.setattr(FASTAAdapter, "_align_sequences", recording)
    return aligned


def _masked(code: str, runs: list[tuple[int, int]]) -> str:
    """rCRS with ``code`` over each 0-based [start, end) of ``runs`` and 73G."""
    bases = list(REF)
    for start, end in runs:
        bases[start:end] = code * (end - start)
    bases[72] = "G"
    return "".join(bases)


@pytest.mark.parametrize("code", ["N", "n", "R", "Y"])
def test_a_masked_record_of_the_references_length_is_not_aligned(
    monkeypatch: pytest.MonkeyPatch, code: str
) -> None:
    record = _masked(code, [(1000, 1600), (9000, 9300)])
    adapter = FASTAAdapter(reference_path=REFERENCE)
    aligned = _aligned(monkeypatch)
    calls = _calls(adapter, record)
    assert aligned == []
    assert calls[73] == {"G": 1.0}
    assert calls == _calls(FASTAAdapter(reference_path=REFERENCE, force_alignment=True), record)


def test_a_record_with_more_than_the_threshold_of_real_differences_is_still_aligned(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Only ambiguity codes are missing: a base that differs still counts."""
    bases = list(_masked("N", [(1000, 1600)]))
    for i in range(2000, 2000 + 3 * (FASTAAdapter.NAIVE_DIFF_THRESHOLD + 1), 3):
        bases[i] = {"A": "C", "C": "A", "G": "T", "T": "G"}.get(bases[i], "A")
    aligned = _aligned(monkeypatch)
    FASTAAdapter(reference_path=REFERENCE)._profile("s", "".join(bases))
    assert len(aligned) == 1


# F1: the two local alignments that judge a record's strand (``_judged_reverse``) took
# 1.5-5 s each for a genome masked base by base. parasail's striped Smith-Waterman gives
# the same score (the same scoring, N scoring 0) in a tenth of a second; without it
# (no wheel for the machine) Biopython's aligner gives it, slowly.


def _mutated(rng: random.Random, sequence: str, rate: float, masked: float) -> str:
    out = []
    for base in sequence:
        roll = rng.random()
        if roll < masked:
            out.append("N")
        elif roll < masked + rate:
            out.append(rng.choice("ACGTRYN"))
        elif roll < masked + 1.2 * rate:
            continue  # a deletion
        elif roll < masked + 1.4 * rate:
            out.append(base + rng.choice("ACGT"))  # an insertion
        else:
            out.append(base)
    return "".join(out)


def test_the_local_score_is_biopythons() -> None:
    pytest.importorskip("parasail")
    rng = random.Random(20261209)
    for _ in range(150):
        length = rng.choice([5, 30, 60, 200, 1000])
        start = rng.randrange(len(REF))
        record = _mutated(
            rng, (REF + REF)[start : start + length], rng.choice([0, 0.05, 0.2, 0.6]), 0.1
        )
        if rng.random() < 0.3:
            record = reverse_complement(record)
        if rng.random() < 0.1:
            record = "".join(rng.choice("ACGTN") for _ in range(length))
        circular = REF + REF[: len(record)]
        expected = fasta_placement._biopython_local_score(record, circular)
        assert fasta_placement._local_score(record, REF) == expected, record


def test_a_genome_masked_base_by_base_is_judged_in_a_fraction_of_the_time() -> None:
    """The six half-masked G2a1 records of test_determinism.py took 18.2 s to judge."""
    pytest.importorskip("parasail")
    rng = random.Random(5)
    genome = "".join(base if rng.random() < 0.5 else "N" for base in REF)
    start = time.perf_counter()
    assert place(genome, REF).warnings == ()
    assert place(reverse_complement(genome), REF).warnings == (REVERSE_COMPLEMENTED,)
    assert time.perf_counter() - start < JUDGING_SECONDS
