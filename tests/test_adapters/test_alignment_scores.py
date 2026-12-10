"""Alignment scores are named once (TASKS.md I13): the FASTA aligner uses the constants the
indel-region aligner uses, and the local alignment that judges a record with few anchors
uses its own named set, by Biopython and by parasail alike."""

from __future__ import annotations

from collections.abc import Iterator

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
