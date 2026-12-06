"""Where an HSD deletion listed beside an ambiguity code is placed: by the tree's states,
as a FASTA's is (``evehap.core.deletion_placement``, review-ff re-review).

The deletion stopped at the code, a listed token: ``248d 249R`` stayed 248d (F's 249d not
found) and ``8272-8280d 8281Y`` stayed 8272-8280d (8281-8289d not found), while the same
sequence from FASTA found both.
"""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main
from tests.truth.haplotype import haplotype
from tests.truth.writers import hsd_tokens


def _classify(tmp_path: Path, node: str, dropped: set[str], added: list[str]) -> dict:
    """``node``'s HSD line without the tokens ``dropped``, with ``added``."""
    tokens = [t for t in hsd_tokens(haplotype("rcrs", node)) if t not in dropped] + added
    path = tmp_path / "s.hsd"
    path.write_text("\t".join(["s", "1-16569", "?", *tokens]) + "\n")
    result = CliRunner().invoke(main, ["classify", str(path), "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    return rows[0]


def _near(mutations: list[str], low: int, high: int) -> list[str]:
    return [m for m in mutations if low <= int("".join(c for c in m[:5] if c.isdigit())) <= high]


def test_248d_249r_finds_f_s_249d(tmp_path: Path) -> None:
    """H20a1 (249d), rCRS 248-249 AA: ``248d 249R`` is 249d with an R at 248."""
    row = _classify(tmp_path, "H20a1", {"249d"}, ["248d", "249R"])
    assert row["haplogroup"] == "H20a1"
    assert _near(row["missing_mutations"] + row["extra_mutations"], 240, 260) == []
    assert "HETEROPLASMY" in row["warnings"]


def test_8272_8280d_8281y_finds_8281_8289d(tmp_path: Path) -> None:
    """A2d1 (8281-8289d): ``8272-8280d 8281Y`` is 8281-8289d with a Y at 8272."""
    dropped = {f"{p}d" for p in range(8281, 8290)}
    row = _classify(tmp_path, "A2d1", dropped, ["8272-8280d", "8281Y"])
    assert row["haplogroup"] == "A2d1"
    assert _near(row["missing_mutations"] + row["extra_mutations"], 8260, 8300) == []


def test_16184d_16185y_reports_nothing_the_data_cannot_place(tmp_path: Path) -> None:
    """rCRS 16184-16188 CCCCC: no tree state prefers a placement, as from FASTA."""
    row = _classify(tmp_path, "H2a2a1", set(), ["16184d", "16185Y"])
    assert row["haplogroup"] == "H2a2a1"
    assert _near(row["missing_mutations"] + row["extra_mutations"], 16180, 16192) == []
    assert "HETEROPLASMY" in row["warnings"]
