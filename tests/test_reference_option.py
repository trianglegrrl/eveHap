"""--reference must be the rCRS (TASKS.md M6).

Every input is read in rCRS coordinates. A FASTA sample is aligned to the reference's first
sequence and a VCF's unlisted positions are read as its bases, so another sequence gave
wrong rows without a word: a sequence with every 50th base changed gave a FASTA sample
331 extra mutations, and a shortened one cut its coverage. A reference whose first
sequence is not the rCRS is refused, exit 2, for classify and info alike.
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.truth.haplotype import haplotype, rcrs_sequence
from tests.truth.writers import write_hsd

#: Every this many bases the altered reference differs from rCRS
CHANGE_EVERY = 50
#: The first sequence of a whole-genome FASTA such as GRCh38, whose chrM comes later: chr1
#: (its first 100 bases, all N)
GRCH38_CHR1_START = "N" * 100


def _fasta(path: Path, *records: tuple[str, str]) -> Path:
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records))
    return path


def _altered() -> str:
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return "".join(
        swap.get(b, "A") if i % CHANGE_EVERY == 0 else b for i, b in enumerate(rcrs_sequence())
    )


@pytest.fixture
def hsd(tmp_path: Path) -> Path:
    return write_hsd(tmp_path / "one.hsd", [("s1", haplotype("rcrs", "T2b"))])


def _classify(hsd: Path, reference: Path) -> object:
    args = ["classify", str(hsd), "-q", "--reference", str(reference)]
    return CliRunner().invoke(main, args)


NOT_RCRS = {
    "altered": lambda: [("chrM", _altered())],
    "shortened": lambda: [("chrM", rcrs_sequence()[:16000])],
    "rcrs-second": lambda: [("chr1", GRCH38_CHR1_START), ("chrM", rcrs_sequence())],
}


@pytest.mark.parametrize("make", NOT_RCRS.values(), ids=NOT_RCRS.keys())
def test_classify_refuses_a_reference_that_is_not_rcrs(hsd: Path, tmp_path: Path, make) -> None:
    reference = _fasta(tmp_path / "other.fa", *make())
    assert _classify(hsd, reference).exit_code == 2


@pytest.mark.parametrize("make", NOT_RCRS.values(), ids=NOT_RCRS.keys())
def test_info_refuses_a_reference_that_is_not_rcrs(hsd: Path, tmp_path: Path, make) -> None:
    reference = _fasta(tmp_path / "other.fa", *make())
    result = CliRunner().invoke(main, ["info", str(hsd), "--reference", str(reference)])
    assert result.exit_code == 2


def test_the_refusal_names_the_file(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chrM", _altered()))
    assert str(reference) in _classify(hsd, reference).stderr


def test_the_refusal_says_where_a_same_length_sequence_first_differs(
    hsd: Path, tmp_path: Path
) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chrM", _altered()))
    assert "differs from the rCRS at position 1" in _classify(hsd, reference).stderr


def test_the_refusal_gives_the_length_of_another_length(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chrM", rcrs_sequence()[:16000]))
    assert "16,000 bp, not 16,569" in _classify(hsd, reference).stderr


def test_the_refusal_says_what_to_pass(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "other.fa", ("chrM", _altered()))
    assert "leave --reference out" in _classify(hsd, reference).stderr


@pytest.mark.parametrize("name", ["chrM", "MT", "rCRS"])
def test_an_rcrs_copy_under_any_name_is_accepted(hsd: Path, tmp_path: Path, name: str) -> None:
    reference = _fasta(tmp_path / "copy.fa", (name, rcrs_sequence()))
    assert _classify(hsd, reference).exit_code == 0


def test_an_rcrs_copy_in_lower_case_is_accepted(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "lower.fa", ("chrM", rcrs_sequence().lower()))
    assert _classify(hsd, reference).exit_code == 0


def test_an_rcrs_copy_followed_by_other_sequences_is_accepted(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "two.fa", ("chrM", rcrs_sequence()), ("other", _altered()))
    assert _classify(hsd, reference).exit_code == 0


def test_info_accepts_an_rcrs_copy(hsd: Path, tmp_path: Path) -> None:
    reference = _fasta(tmp_path / "copy.fa", ("chrM", rcrs_sequence()))
    result = CliRunner().invoke(main, ["info", str(hsd), "--reference", str(reference)])
    assert result.exit_code == 0, result.output
