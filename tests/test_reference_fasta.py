"""Finding the rCRS in a --reference FASTA (``evehap.reference_fasta``; TASKS.md M6, H10).

A FASTA holds the rCRS alone, among other sequences (a whole-genome FASTA such as GRCh38,
whose chrM is the rCRS), or elongated as CircularMapper writes it (the rCRS and its own
first N bases). Anything else is refused, saying what was looked for.
"""

from __future__ import annotations

import os
from pathlib import Path

import pysam
import pytest

from evehap.reference_fasta import ReferenceRefused, is_rcrs, rcrs_name
from tests.reference_fastas import (
    ELONGATION,
    NOT_RCRS,
    RCRS_HOLDERS,
    altered,
    chromosome,
    elongated,
    write_fasta,
)
from tests.truth.haplotype import rcrs_sequence


@pytest.mark.parametrize("case", RCRS_HOLDERS.values(), ids=RCRS_HOLDERS.keys())
def test_the_rcrs_is_found(tmp_path: Path, case) -> None:
    records, name = case
    assert rcrs_name(str(write_fasta(tmp_path / "r.fa", *records))) == name


@pytest.mark.parametrize("records", NOT_RCRS.values(), ids=NOT_RCRS.keys())
def test_a_fasta_without_the_rcrs_is_refused(tmp_path: Path, records) -> None:
    with pytest.raises(ReferenceRefused):
        rcrs_name(str(write_fasta(tmp_path / "r.fa", *records)))


def _refusal(tmp_path: Path, *records: tuple[str, str]) -> str:
    with pytest.raises(ReferenceRefused) as refused:
        rcrs_name(str(write_fasta(tmp_path / "r.fa", *records)))
    return str(refused.value)


def test_the_refusal_names_the_file(tmp_path: Path) -> None:
    assert str(tmp_path / "r.fa") in _refusal(tmp_path, ("chrM", altered()))


def test_the_refusal_says_what_was_looked_for(tmp_path: Path) -> None:
    assert "looked for a sequence that is the rCRS" in _refusal(tmp_path, ("chr1", chromosome()))


def test_the_refusal_says_where_the_rcrs_part_first_differs(tmp_path: Path) -> None:
    assert "chrM differs from the rCRS at position 1" in _refusal(tmp_path, ("chrM", altered()))


def test_the_refusal_says_the_elongation_is_not_the_rcrs_start(tmp_path: Path) -> None:
    message = _refusal(tmp_path, ("chrM", elongated(altered()[:ELONGATION])))
    assert "chrM is the rCRS followed by 500 bases that are not the rCRS's first 500" in message


def test_the_refusal_gives_the_length_of_another_length(tmp_path: Path) -> None:
    assert "chrM is 16,000 bp" in _refusal(tmp_path, ("chrM", rcrs_sequence()[:16000]))


def test_the_refusal_of_two_unnamed_copies_says_to_name_one(tmp_path: Path) -> None:
    message = _refusal(tmp_path, ("seqA", rcrs_sequence()), ("seqB", rcrs_sequence()))
    assert "keep one, or name it chrM" in message


def test_is_rcrs_takes_an_elongation_up_to_one_base_short_of_a_second_copy() -> None:
    assert is_rcrs(rcrs_sequence() + rcrs_sequence()[:-1])


def test_is_rcrs_refuses_two_whole_copies() -> None:
    assert not is_rcrs(rcrs_sequence() * 2)


def test_no_sequence_of_another_length_is_read(tmp_path: Path) -> None:
    """A whole-genome FASTA's chromosomes are not read: its index says chr1 is beyond the
    end of the file, which fetching chr1 would raise on."""
    reference = write_fasta(tmp_path / "g.fa", ("chrM", rcrs_sequence()))
    length = len(rcrs_sequence())
    Path(f"{reference}.fai").write_text(
        f"chr1\t3000\t1000000\t3000\t3001\nchrM\t{length}\t6\t{length}\t{length + 1}\n"
    )
    assert rcrs_name(str(reference)) == "chrM"


def test_two_unnamed_copies_beside_a_bad_chrm_say_why_chrm_failed(tmp_path: Path) -> None:
    message = _refusal(
        tmp_path, ("chrM", altered()), ("seqA", rcrs_sequence()), ("seqB", rcrs_sequence())
    )
    assert "chrM differs from the rCRS at position 1" in message


@pytest.fixture
def stale(tmp_path: Path) -> Path:
    """A FASTA rewritten (the rCRS, 60 bases a line) after it was indexed as one line of an
    altered sequence: the old index reads the new file wrong."""
    path = write_fasta(tmp_path / "r.fa", ("chrM", altered()))
    pysam.faidx(str(path))
    sequence = rcrs_sequence()
    lines = "\n".join(sequence[i : i + 60] for i in range(0, len(sequence), 60))
    path.write_text(f">chrM\n{lines}\n")
    index = Path(f"{path}.fai")
    os.utime(index, (path.stat().st_mtime - 60, path.stat().st_mtime - 60))
    return path


def test_a_stale_index_is_named_as_the_likely_cause(stale: Path) -> None:
    with pytest.raises(ReferenceRefused) as refused:
        rcrs_name(str(stale))
    assert f"its index {stale}.fai is older than the FASTA and may be stale" in str(refused.value)


def test_a_stale_index_is_to_be_deleted(stale: Path) -> None:
    with pytest.raises(ReferenceRefused) as refused:
        rcrs_name(str(stale))
    assert "delete it (and any .gzi) to have it rebuilt" in str(refused.value)
