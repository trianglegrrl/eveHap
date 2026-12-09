"""Damage is read in reference orientation on both strands, against rCRS (TASKS.md A14).

A double-stranded library shows C>T at every alignment's left end and G>A at its right end,
whatever the read's strand. The synthetic BAMs carry 30% / 15% / 8% / 4% / 2% damage at the
first five bases from each end (tests/truth/bam_writer.py).
"""

from __future__ import annotations

from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.damage import (
    VERDICT_ANCIENT,
    VERDICT_INCONCLUSIVE,
    VERDICT_NO_DAMAGE,
    BaseCount,
    DamageFilter,
    DamageStats,
)
from tests.truth.bam_writer import TERMINAL_DAMAGE, write_damaged_bam
from tests.truth.haplotype import all_haplotypes

# Mean depth of the synthetic BAMs: about 6,600 reads of 50 bp, enough for a tight estimate
DEPTH = 20.0
# An L-lineage sample, far from rCRS: hundreds of true C>T / G>A differences in every read
FAR_FROM_RCRS = "L0d1"
# Tolerance on the first-base rate (true 30%): the 95% interval at ~1,600 bases is about +-2%
RATE_TOLERANCE = 0.04


def _bam(tmp_path: Path, name: str, **kwargs) -> str:
    hap = all_haplotypes("rcrs")[kwargs.pop("node", "H2a2a1")]
    return str(write_damaged_bam(tmp_path / f"{name}.bam", hap, depth=DEPTH, **kwargs))


@pytest.fixture(scope="module")
def bams(tmp_path_factory: pytest.TempPathFactory) -> dict:
    d = tmp_path_factory.mktemp("damage")
    return {
        "forward": _bam(d, "forward", reverse_fraction=0.0),
        "reverse": _bam(d, "reverse", reverse_fraction=1.0),
        "no_md": _bam(d, "no_md", md=False),
        "nc_contig": _bam(d, "nc", contig="NC_012920.1"),
        "clean_far": _bam(d, "clean_far", node=FAR_FROM_RCRS, rates=()),
    }


@pytest.mark.parametrize("kind", ["forward", "reverse", "no_md", "nc_contig"])
def test_damage_is_measured_on_both_strands_without_md(bams: dict, kind: str) -> None:
    """All-reverse reads used to measure 0.15% (modern); no MD tag or NC_012920.1, 0%."""
    stats = DamageFilter().estimate_damage(bams[kind])
    assert stats.ct_5prime_rate == pytest.approx(TERMINAL_DAMAGE[0], abs=RATE_TOLERANCE)
    assert stats.ga_3prime_rate == pytest.approx(TERMINAL_DAMAGE[0], abs=RATE_TOLERANCE)
    assert stats.ct_by_position[1].rate == pytest.approx(TERMINAL_DAMAGE[1], abs=RATE_TOLERANCE)
    assert stats.verdict == VERDICT_ANCIENT


def test_true_variants_are_background_not_damage(bams: dict) -> None:
    """The interior rate (true C>T differences from rCRS) is subtracted."""
    stats = DamageFilter().estimate_damage(bams["clean_far"])
    assert stats.ct_interior.changed > 100  # true C>T differences seen in every read
    assert stats.ct_5prime_rate < 0.01
    assert stats.ga_3prime_rate < 0.01
    assert stats.verdict == VERDICT_NO_DAMAGE


def test_few_reads_give_no_verdict(tmp_path: Path) -> None:
    """At 30 reads the interval is too wide: no verdict either way."""
    hap = all_haplotypes("rcrs")["H2a2a1"]
    path = write_damaged_bam(tmp_path / "few.bam", hap, depth=30 * 50 / 16569, rates=())
    stats = DamageFilter().estimate_damage(str(path))
    assert stats.total_reads <= 40
    assert stats.verdict == VERDICT_INCONCLUSIVE


def test_reads_are_sampled_across_the_contig(bams: dict) -> None:
    """``max_reads`` takes every k-th read, not the first ones by coordinate."""
    stats = DamageFilter().estimate_damage(bams["forward"], max_reads=500)
    assert 400 <= stats.total_reads <= 500


@pytest.mark.parametrize("content", [b"not a bam", b">rCRS\nACGT\n"])
def test_unreadable_input_raises(tmp_path: Path, content: bytes) -> None:
    path = tmp_path / "bad.bam"
    path.write_bytes(content)
    with pytest.raises((ValueError, OSError)):
        DamageFilter().estimate_damage(str(path))


def test_missing_file_raises(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        DamageFilter().estimate_damage(str(tmp_path / "absent.bam"))


def test_verdict_rules() -> None:
    """Ancient needs the lower bound of the excess above 3%; no damage the upper below it."""
    interior = BaseCount(10, 10_000)
    assert DamageStats(1, (BaseCount(300, 1000),), (), interior).verdict == VERDICT_ANCIENT
    assert DamageStats(1, (BaseCount(1, 1000),), (), interior).verdict == VERDICT_NO_DAMAGE
    assert DamageStats(1, (BaseCount(3, 49),), (), interior).verdict == VERDICT_INCONCLUSIVE
    assert DamageStats(1, (BaseCount(4, 100),), (), interior).verdict == VERDICT_INCONCLUSIVE


class TestDamageCommand:
    def test_damaged_bam_is_reported_ancient(self, bams: dict) -> None:
        result = CliRunner().invoke(main, ["damage", bams["reverse"]])
        assert result.exit_code == 0, result.output
        assert "ancient" in result.output.lower()

    def test_no_excess_reads_no_terminal_damage_detected(self, bams: dict) -> None:
        """No excess is not evidence of modern DNA: a UDG-treated ancient library shows
        none either (owner decision, 2026-12-03)."""
        result = CliRunner().invoke(main, ["damage", bams["clean_far"]])
        assert result.exit_code == 0, result.output
        assert "Verdict: no terminal damage detected" in result.output
        assert "modern" not in result.output.lower()

    def test_nothing_measured_exits_non_zero(self, tmp_path: Path) -> None:
        path = tmp_path / "garbage.bam"
        path.write_bytes(b"not a bam")
        result = CliRunner().invoke(main, ["damage", str(path)])
        assert result.exit_code == 1
        assert "modern" not in result.output.lower()


class TestShouldFilter:
    """The damage base near the damaged end, on either strand; nothing else."""

    def test_t_at_left_end(self) -> None:
        f = DamageFilter(end_positions=3)
        assert f.should_filter("T", 0, 50)
        assert f.should_filter("T", 2, 50)
        assert not f.should_filter("T", 3, 50)
        assert not f.should_filter("T", 49, 50)

    def test_a_at_right_end(self) -> None:
        f = DamageFilter(end_positions=3)
        assert f.should_filter("A", 49, 50)
        assert f.should_filter("A", 47, 50)
        assert not f.should_filter("A", 46, 50)
        assert not f.should_filter("A", 0, 50)

    def test_other_bases_are_kept(self) -> None:
        f = DamageFilter(end_positions=3)
        assert not any(f.should_filter(b, 0, 50) or f.should_filter(b, 49, 50) for b in "CG")

    def test_each_end_can_be_switched_off(self) -> None:
        assert not DamageFilter(filter_ct_5prime=False).should_filter("T", 0, 50)
        assert not DamageFilter(filter_ga_3prime=False).should_filter("A", 49, 50)
