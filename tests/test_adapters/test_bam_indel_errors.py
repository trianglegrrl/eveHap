"""Indel clusters read from reads with sequencing errors (A21, review Z finding 1).

A sequencing error in one read of thirty leaves a minor allele at a position; the
position is still called by the majority rule, and the sample is read in the tree's
notation from that call, as the scorer reads it. Reads are simulated
(``tests.truth.bam_writer``).
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path

from evehap.adapters.bam import BAMAdapter
from tests.test_adapters.test_bam_indel_alleles import _call, _columns, _node, _tiled
from tests.truth.bam_writer import Column


def _with_error(columns: Sequence[Column], position: int) -> tuple[Column, ...]:
    """The columns with the base at rCRS ``position`` read as another base."""
    other = {"A": "C", "C": "A", "G": "T", "T": "G"}
    return tuple(
        (pos, other[base]) if pos == position and base is not None else (pos, base)
        for pos, base in columns
    )


def test_t2f_with_an_error_read_in_its_cluster_is_called_t2f(tmp_path: Path):
    """BWA writes T2f's 8270T + 8281-8289d as 8270-8278d; one read in thirty misreads 8285."""
    good = _columns(_node("T2f"), True)
    spellings = [good] * 29 + [_with_error(good, 8285)]
    path = _tiled(tmp_path / "t2f.bam", spellings)
    observation = BAMAdapter().extract_profile(path).observations[8285]
    assert len(observation.alleles) == 2 and observation.major_allele == "C"
    assert _call(path) == "T2f"
