"""A record short enough to lie wholly in a fragment's end margins says why it has no
data (review-r, B4).

The FRAGMENT_END_MARGIN bases at each end of a fragment are not read, since their
alignment is uncertain. A record of 2 x 40 = 80 bases or fewer has nothing left, and got
a silent NO_DATA row (status ok, exit 0): nothing told the user its bases were dropped.
"""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from evehap.adapters.fasta import FRAGMENT_END_MARGIN, FRAGMENT_ENDS_ONLY
from evehap.cli import main
from evehap.output.result import QC_WARNINGS
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

GENOME = haplotype("rcrs", "J1c2").sequence()


def _warnings(tmp_path: Path, records: list[tuple[str, str]]) -> dict[str, list[str]]:
    path = write_fasta(tmp_path / "short.fasta", records)
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    rows = json.loads(CliRunner().invoke(main, args).stdout)
    return {row["sample_id"]: row["warnings"] for row in rows}


def test_a_record_within_the_end_margins_says_its_ends_are_not_read(tmp_path: Path) -> None:
    both = 2 * FRAGMENT_END_MARGIN
    warnings = _warnings(
        tmp_path, [("s80", GENOME[2000 : 2000 + both]), ("s60", GENOME[3000:3060])]
    )
    assert warnings == {
        "s80": ["NO_DATA", FRAGMENT_ENDS_ONLY],
        "s60": ["NO_DATA", FRAGMENT_ENDS_ONLY],
    }
    assert str(FRAGMENT_END_MARGIN) in QC_WARNINGS[FRAGMENT_ENDS_ONLY]


def test_a_record_of_no_bases_or_longer_than_the_margins_has_no_such_warning(
    tmp_path: Path,
) -> None:
    warnings = _warnings(tmp_path, [("all-n", "N" * 80), ("s200", GENOME[4000:4200])])
    assert FRAGMENT_ENDS_ONLY not in warnings["all-n"] + warnings["s200"]


def test_the_warning_is_true_of_a_longer_record_with_dense_variants(tmp_path: Path) -> None:
    """Dense variants push an end margin past 40 bases (review-t: 162 of 9,840 L-lineage
    windows of 90-100 bases): this 100-base record has bases more than 40 from either
    end, none read. The text no longer says every base is within 40 of an end."""
    record = haplotype("rcrs", "L1c1a1a1b").sequence()[2320:2420]
    assert _warnings(tmp_path, [("s100", record)]) == {"s100": ["NO_DATA", FRAGMENT_ENDS_ONLY]}
    text = QC_WARNINGS[FRAGMENT_ENDS_ONLY]
    assert "within" not in text
    assert "far enough from its ends" in text
