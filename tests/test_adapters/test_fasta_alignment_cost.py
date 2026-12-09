"""What a FASTA record costs to read (TASKS.md F3, F1, B5).

F3: an N or another ambiguity code is missing, not a difference, when deciding whether
a record of the reference's length needs aligning: a 16,569-bp record with N runs took
the alignment path (2-5 s) instead of the direct comparison.
"""

from __future__ import annotations

import pytest

from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import TREE_TYPES
from evehap.core.roots import rcrs_sequence

REF = rcrs_sequence()
REFERENCE = str(TREE_TYPES["rcrs"]["reference"])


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
