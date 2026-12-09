"""Where a FASTA deletion beside an ambiguity code is placed: by the tree's spellings.

When a deletion meets a code holding the repeat's base, it may stop before the code or
cross it: the same sequence either way, so the data cannot choose. Always crossing (3')
put the deletion on a node's own site when the code sat there (M2a2 with 8501-8502
written R read 8502d, its 8502G missing: test_fasta_ambiguity.py); never crossing left 8281-8289d at 8272-8280 when
a Y sat in the repeat. Each placement is compared with the tree's states at the
positions they differ at (a code fits any of its bases): the one that fits best is read;
when several fit equally, those positions are unobserved. The code is reported either way.
"""

from __future__ import annotations

import json
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

REF = rcrs_sequence()


def _classify(tmp_path: Path, sequence: str) -> dict:
    fasta = write_fasta(tmp_path / "s.fasta", [("s", sequence)])
    result = CliRunner().invoke(main, ["classify", str(fasta), "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    return rows[0]


def _edited(node: str, deleted: set[int], codes: dict[int, str]) -> str:
    """``node``'s molecule with ``deleted`` (rCRS positions) removed and a code at each
    position of ``codes``."""
    hap = haplotype("rcrs", node)
    subs = dict(hap.substitutions)
    inserted = dict(hap.insertions)
    gone = set(hap.deletions) | deleted
    parts = []
    for p in range(1, len(REF) + 1):
        if p not in gone:
            parts.append(codes.get(p, subs.get(p, REF[p - 1])))
        parts.append(inserted.get(p, ""))
    return "".join(parts)


def _near(mutations: list[str], low: int, high: int) -> list[str]:
    return [m for m in mutations if low <= int("".join(c for c in m[:5] if c.isdigit())) <= high]


def test_a_code_at_a_node_s_site_after_a_deletion_keeps_the_site(tmp_path: Path) -> None:
    """M2a2 (16223T, rCRS 16222-16223 CC) with 16222 deleted and
    16223 written Y."""
    row = _classify(tmp_path, _edited("M2a2", {16222}, {16223: "Y"}))
    assert row["haplogroup"] == "M2a2"
    assert "16223T" not in row["missing_mutations"]
    assert "16223d" not in row["extra_mutations"]


def test_a_code_at_a_node_s_site_does_not_change_the_call(tmp_path: Path) -> None:
    """B5b1c1* with 13707 deleted and 13708 written R was called B5b1c1."""
    row = _classify(tmp_path, _edited("B5b1c1*", {13707}, {13708: "R"}))
    assert row["haplogroup"] == "B5b1c1*"
    assert "13708d" not in row["extra_mutations"]


def test_a_state_of_another_lineage_does_not_place_the_deletion(tmp_path: Path) -> None:
    """B5a1d*1 (16261T, rCRS 16259-16262 CCCC) with 16260 deleted and 16261
    written Y. The 3'-most placement (16262d, 16261C) fits L0d2b1b*'s states there, so
    choosing among every node's read 16261T missing; only B5a1d*1's branch counts."""
    row = _classify(tmp_path, _edited("B5a1d*1", {16260}, {16261: "Y"}))
    assert row["haplogroup"] == "B5a1d*1"
    assert _near(row["missing_mutations"] + row["extra_mutations"], 16255, 16265) == []
    assert "AMBIGUOUS_BASE" in row["warnings"]
    assert "HETEROPLASMY" not in row["warnings"]


def test_a_y_in_the_9bp_repeat_leaves_8281_8289d_where_the_tree_has_it(tmp_path: Path) -> None:
    """A2d1 (8281-8289d) with Y at 8272: not crossing read 8272-8280d (A2d1 -> A2d)."""
    row = _classify(tmp_path, _edited("A2d1", set(), {8272: "Y"}))
    assert row["haplogroup"] == "A2d1"
    assert _near(row["missing_mutations"] + row["extra_mutations"], 8260, 8300) == []


def test_a_code_before_f_s_249d_leaves_249d_found(tmp_path: Path) -> None:
    """H20a1 (249d) with R at 248 (rCRS 248-249 AA): 249d, the R at 248."""
    row = _classify(tmp_path, _edited("H20a1", set(), {248: "R"}))
    assert row["haplogroup"] == "H20a1"
    assert _near(row["missing_mutations"] + row["extra_mutations"], 240, 260) == []


def test_16184d_with_y_at_16185_reports_nothing_the_data_cannot_place(
    tmp_path: Path,
) -> None:
    """rCRS 16184-16188 is CCCCC: one C deleted and one written Y may be read five ways,
    and no tree spelling prefers one. Read at 3' it reported 16188d as extra."""
    row = _classify(tmp_path, _edited("H2a2a1", {16184}, {16185: "Y"}))
    assert row["haplogroup"] == "H2a2a1"
    assert _near(row["missing_mutations"] + row["extra_mutations"], 16180, 16192) == []
    assert "AMBIGUOUS_BASE" in row["warnings"]
    assert "HETEROPLASMY" not in row["warnings"]
