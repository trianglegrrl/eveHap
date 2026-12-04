"""FASTA fragments, reverse complements and rotated records (TASKS.md B4).

Global alignment recorded the unsequenced ends of a fragment as covered deletions, so
three fragments of one genome came out as three confident rows each with coverage
0.9998. A reverse complement made the aligner raise OverflowError, and a genome starting
elsewhere on the circle got a wrong call. Now only the reference positions a record
aligns to are observed; a reverse complement is read turned (REVERSE_COMPLEMENTED) and a
rotated record is read around the origin (ROTATED); a file whose records are all much
shorter than the genome gets one warning that they look like fragments.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import List, Tuple

import pytest
from click.testing import CliRunner, Result

from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_placement import (
    REVERSE_COMPLEMENTED,
    ROTATED,
    place,
    reverse_complement,
)
from evehap.cli import BUNDLED_REFERENCE, main
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

GENOME = haplotype("rcrs", "J1c2").sequence()
REF = rcrs_sequence()
FRAGMENT_NOTE = "look like fragments"


def _run(path: Path) -> Result:
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    return CliRunner().invoke(main, args)


def _rows(tmp_path: Path, records: List[Tuple[str, str]]) -> Tuple[list, Result]:
    result = _run(write_fasta(tmp_path / "in.fasta", records))
    return json.loads(result.stdout), result


def _profile(tmp_path: Path, sequence: str):
    path = write_fasta(tmp_path / "one.fasta", [("one", sequence)])
    return FASTAAdapter(str(BUNDLED_REFERENCE)).extract_profile(str(path))


# Placement


def test_a_forward_genome_or_fragment_is_read_as_given() -> None:
    assert place(GENOME, REF) == (GENOME, 0, ())
    assert place(GENOME[6000:12000], REF) == (GENOME[6000:12000], 0, ())


def test_a_reverse_complement_is_turned() -> None:
    assert place(reverse_complement(GENOME), REF) == (GENOME, 0, (REVERSE_COMPLEMENTED,))


def test_a_rotated_genome_starts_where_it_starts() -> None:
    rotated = REF[8000:] + REF[:8000]
    assert place(rotated, REF) == (rotated, 8000, (ROTATED,))
    turned = reverse_complement(rotated)
    assert place(turned, REF) == (rotated, 8000, (REVERSE_COMPLEMENTED, ROTATED))


def test_a_record_without_anchors_is_read_as_given() -> None:
    masked = "".join("N" if i % 2 else base for i, base in enumerate(REF))
    assert place(masked, REF) == (masked, 0, ())
    assert place("ACGTACGTACGT", REF) == ("ACGTACGTACGT", 0, ())


# Fragments: only the positions a record aligns to are observed


def test_a_fragment_observes_only_its_own_positions(tmp_path: Path) -> None:
    profile = _profile(tmp_path, GENOME[:8000])
    assert max(profile.covered_positions) <= 8000
    assert profile.coverage_fraction() < 0.5


def test_a_middle_fragment_observes_only_its_own_positions(tmp_path: Path) -> None:
    profile = _profile(tmp_path, REF[6000:12000])
    assert profile.covered_positions == set(range(6001, 12001))


def test_fragments_of_one_genome_are_not_confident_full_coverage_rows(tmp_path: Path) -> None:
    """The review's frag.fasta: 6000 + 6000 + 4569 bp of one genome."""
    pieces = [GENOME[:6000], GENOME[6000:12000], GENOME[12000:]]
    rows, result = _rows(tmp_path, [(f"frag{k}", piece) for k, piece in enumerate(pieces)])
    assert [r["sample_id"] for r in rows] == ["frag0", "frag1", "frag2"]
    for row, piece in zip(rows, pieces, strict=True):
        assert row["coverage_fraction"] == pytest.approx(len(piece) / len(REF), abs=0.002)
        assert "LOW_COVERAGE" in row["warnings"]
    assert result.stderr.count(FRAGMENT_NOTE) == 1


@pytest.mark.parametrize(
    "records",
    [[("one", GENOME[:6000])], [("a", GENOME), ("b", GENOME[:6000])]],
    ids=["single-short-record", "one-full-length"],
)
def test_no_fragment_note_unless_every_record_is_short(
    tmp_path: Path, records: List[Tuple[str, str]]
) -> None:
    _, result = _rows(tmp_path, records)
    assert FRAGMENT_NOTE not in result.stderr


# Reverse complement and rotation, through the CLI


@pytest.mark.parametrize(
    ("sequence", "warnings"),
    [
        (reverse_complement(GENOME), [REVERSE_COMPLEMENTED]),
        (GENOME[8000:] + GENOME[:8000], [ROTATED]),
        (reverse_complement(GENOME[5000:] + GENOME[:5000]), [REVERSE_COMPLEMENTED, ROTATED]),
    ],
    ids=["reverse-complement", "rotated", "both"],
)
def test_turned_and_rotated_genomes_get_the_genomes_call(
    tmp_path: Path, sequence: str, warnings: List[str]
) -> None:
    (forward,), _ = _rows(tmp_path, [("s", GENOME)])
    (row,), result = _rows(tmp_path, [("s", sequence)])
    assert result.exit_code == 0, result.stderr
    assert row["haplogroup"] == forward["haplogroup"] == "J1c2"
    assert [w for w in row["warnings"] if w in (REVERSE_COMPLEMENTED, ROTATED)] == warnings
    assert row["coverage_fraction"] == pytest.approx(forward["coverage_fraction"], abs=0.001)


def test_a_control_region_read_across_the_origin(tmp_path: Path) -> None:
    """16024-16569 then 1-576, as one record: every one of its positions is observed,
    and no other."""
    profile = _profile(tmp_path, REF[16023:] + REF[:576])
    expected = set(range(16024, 16570)) | set(range(1, 577))
    assert profile.covered_positions == expected
    assert not profile.get_variants()
    assert ROTATED in profile.input_warnings
