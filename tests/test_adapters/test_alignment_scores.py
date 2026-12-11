"""Alignment scores are named once (TASKS.md I13). The FASTA aligner reads the constants the
indel-region aligner uses; the local alignment that judges a record with few anchors reads
the LOCAL_* constants, in Biopython's aligner and in the arguments given to parasail (a
recording stub here, so this runs where parasail is not installed; the scores parasail
computes are compared with Biopython's in test_fasta_alignment_cost.py)."""

from __future__ import annotations

from collections.abc import Iterator
from types import SimpleNamespace
from typing import Any

import pytest

from evehap.adapters import fasta, fasta_placement
from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import TREE_TYPES

#: Aligner attribute -> the constant it is set from, in the module that sets it
GLOBAL_SCORES = {
    "match_score": "MATCH_SCORE",
    "mismatch_score": "MISMATCH_SCORE",
    "open_gap_score": "OPEN_GAP_SCORE",
    "extend_gap_score": "EXTEND_GAP_SCORE",
}
LOCAL_SCORES = {
    "match_score": "LOCAL_MATCH_SCORE",
    "mismatch_score": "LOCAL_MISMATCH_SCORE",
    "open_gap_score": "LOCAL_OPEN_GAP_SCORE",
    "extend_gap_score": "LOCAL_EXTEND_GAP_SCORE",
}
#: A score no constant has, so that the aligner shows which constant it read
SENTINEL = -7.25


@pytest.fixture
def fresh_local_aligner() -> Iterator[None]:
    fasta_placement._local_aligner.cache_clear()
    yield
    fasta_placement._local_aligner.cache_clear()


@pytest.mark.parametrize("attribute", sorted(GLOBAL_SCORES))
def test_the_fasta_aligner_reads_the_named_scores(
    monkeypatch: pytest.MonkeyPatch, attribute: str
) -> None:
    monkeypatch.setattr(fasta, GLOBAL_SCORES[attribute], SENTINEL, raising=False)
    adapter = FASTAAdapter(reference_path=str(TREE_TYPES["rcrs"]["reference"]))
    assert getattr(adapter._get_aligner(), attribute) == SENTINEL


@pytest.mark.parametrize("attribute", sorted(LOCAL_SCORES))
def test_the_local_aligner_reads_the_named_scores(
    monkeypatch: pytest.MonkeyPatch, fresh_local_aligner: None, attribute: str
) -> None:
    monkeypatch.setattr(fasta_placement, LOCAL_SCORES[attribute], SENTINEL, raising=False)
    assert getattr(fasta_placement._local_aligner(), attribute) == SENTINEL


class _RecordingParasail:
    """Stands in for parasail: records what ``_parasail_local_score`` passes it."""

    def __init__(self) -> None:
        self.matrix_args: tuple[Any, ...] = ()
        self.align_args: tuple[Any, ...] = ()

    def matrix_create(self, alphabet: str, match: int, mismatch: int) -> dict[Any, int]:
        self.matrix_args = (alphabet, match, mismatch)
        return {}

    def sw_striped_sat(
        self, record: str, circular: str, opening: int, extension: int, matrix: object
    ) -> SimpleNamespace:
        self.align_args = (opening, extension)
        return SimpleNamespace(score=0)


@pytest.fixture
def recorded(monkeypatch: pytest.MonkeyPatch) -> _RecordingParasail:
    stub = _RecordingParasail()
    monkeypatch.setattr(fasta_placement, "parasail", stub)
    fasta_placement._parasail_local_score("ACGTN", "ACGTACGT")
    return stub


def test_parasail_gets_the_match_score(recorded: _RecordingParasail) -> None:
    assert recorded.matrix_args[1] == 1


def test_parasail_gets_the_mismatch_score(recorded: _RecordingParasail) -> None:
    assert recorded.matrix_args[2] == -1


def test_parasail_gets_the_gap_opening_as_a_positive_penalty(recorded: _RecordingParasail) -> None:
    assert recorded.align_args[0] == 4


def test_parasail_gets_the_gap_extension_as_a_positive_penalty(
    recorded: _RecordingParasail,
) -> None:
    assert recorded.align_args[1] == 1
