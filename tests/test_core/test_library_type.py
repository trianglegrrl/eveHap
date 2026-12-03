"""Single-stranded libraries: C>T at both ends of the molecule, no G>A (TASKS.md H6).

A double-stranded library copies the complementary strand at the 3' end, so its 3' damage
reads G>A; a single-stranded library sequences the original strand, so both ends read
C>T. A BAM stores a reverse-strand read reverse-complemented, so there the same C>T reads
as G>A, at both ends of the alignment. The synthetic BAMs carry 30/15/8/4/2% damage from
each end of every molecule (tests/truth/bam_writer.py).
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Sequence

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.damage import VERDICT_ANCIENT, DamageFilter
from evehap.core.library import DOUBLE_STRANDED, SINGLE_STRANDED
from tests.truth.bam_writer import TERMINAL_DAMAGE, write_damaged_bam
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence
from tests.truth.writers import write_indexed_vcf

# Mean depth for the estimate: about 6,600 reads of 50 bp
DEPTH = 20.0
# The 95% interval of the first-base rate at ~1,600 bases is about +-2%
RATE_TOLERANCE = 0.04


def _ss_bam(path: Path, reverse_fraction: float = 0.5, depth: float = DEPTH, **kw) -> str:
    hap = all_haplotypes("rcrs")[kw.pop("node", "H2a2a1")]
    return str(
        write_damaged_bam(
            path,
            hap,
            depth=depth,
            reverse_fraction=reverse_fraction,
            single_stranded=True,
            **kw,
        )
    )


@pytest.fixture(scope="module")
def ss_bams(tmp_path_factory: pytest.TempPathFactory) -> dict:
    d = tmp_path_factory.mktemp("ss")
    return {
        "mixed": _ss_bam(d / "mixed.bam"),
        "forward": _ss_bam(d / "forward.bam", reverse_fraction=0.0),
        "reverse": _ss_bam(d / "reverse.bam", reverse_fraction=1.0),
    }


@pytest.mark.parametrize("kind", ["mixed", "forward", "reverse"])
def test_single_stranded_damage_is_measured_at_both_ends(ss_bams: dict, kind: str) -> None:
    """Read with the double-stranded model, 30% single-stranded damage measured about 15%
    at each end (half the reads have it at the end the model looks at)."""
    stats = DamageFilter(library=SINGLE_STRANDED).estimate_damage(ss_bams[kind])
    assert stats.ct_5prime_rate == pytest.approx(TERMINAL_DAMAGE[0], abs=RATE_TOLERANCE)
    assert stats.ga_3prime_rate == pytest.approx(TERMINAL_DAMAGE[0], abs=RATE_TOLERANCE)
    assert stats.ct_by_position[1].rate == pytest.approx(TERMINAL_DAMAGE[1], abs=RATE_TOLERANCE)
    assert stats.library == SINGLE_STRANDED
    assert stats.verdict == VERDICT_ANCIENT


def test_double_stranded_model_underestimates_single_stranded_damage(ss_bams: dict) -> None:
    """The reason for the option: the default model sees half of it."""
    stats = DamageFilter(library=DOUBLE_STRANDED).estimate_damage(ss_bams["mixed"])
    assert stats.ct_5prime_rate < TERMINAL_DAMAGE[0] - 0.1


class TestSingleStrandedFilter:
    """In stored orientation: T at either end of a forward read, A at either end of a
    reverse read; never the other base."""

    def test_forward_read(self) -> None:
        f = DamageFilter(library=SINGLE_STRANDED, end_positions=3)
        assert f.should_filter("T", 0, 50) and f.should_filter("T", 49, 50)
        assert f.should_filter("T", 47, 50) and not f.should_filter("T", 46, 50)
        assert not f.should_filter("A", 0, 50) and not f.should_filter("A", 49, 50)

    def test_reverse_read(self) -> None:
        f = DamageFilter(library=SINGLE_STRANDED, end_positions=3)
        assert f.should_filter("A", 0, 50, is_reverse=True)
        assert f.should_filter("A", 49, 50, is_reverse=True)
        assert not f.should_filter("T", 0, 50, is_reverse=True)
        assert not f.should_filter("T", 49, 50, is_reverse=True)

    def test_double_stranded_ignores_the_strand(self) -> None:
        f = DamageFilter(end_positions=3)
        for reverse in (False, True):
            assert f.should_filter("T", 0, 50, is_reverse=reverse)
            assert f.should_filter("A", 49, 50, is_reverse=reverse)
            assert not f.should_filter("A", 0, 50, is_reverse=reverse)
            assert not f.should_filter("T", 49, 50, is_reverse=reverse)

    def test_unknown_library_is_refused(self) -> None:
        with pytest.raises(ValueError):
            DamageFilter(library="triple-stranded")


class TestDamageCommand:
    def test_single_stranded_reports_c_to_t_at_both_ends(self, ss_bams: dict) -> None:
        args = ["damage", ss_bams["mixed"], "--library-type", "single-stranded"]
        result = CliRunner().invoke(main, args)
        assert result.exit_code == 0, result.output
        assert "C->T from the 5' end" in result.output
        assert "C->T from the 3' end" in result.output
        assert "G->A" not in result.output
        assert "Library: single-stranded" in result.output
        assert "ancient" in result.output.lower()
        assert "--damage-filter --library-type single-stranded" in result.output

    def test_default_is_double_stranded(self, ss_bams: dict) -> None:
        result = CliRunner().invoke(main, ["damage", ss_bams["mixed"]])
        assert result.exit_code == 0, result.output
        assert "G->A from the 3' end" in result.output
        assert "Library: double-stranded" in result.output


def _spurious(hap: Haplotype, extras: Sequence[str]) -> int:
    ref, subs = rcrs_sequence(), dict(hap.substitutions)
    count = 0
    for extra in extras:
        match = re.match(r"^[A-Z-]?(\d+)([ACGT])$", extra)
        if match:
            pos, alt = int(match.group(1)), match.group(2)
            count += pos in hap.deletions or subs.get(pos, ref[pos - 1]) != alt
    return count


class TestClassify:
    def _run(self, bam: str, *extra: str) -> tuple:
        args = ["classify", bam, "--tree-type", "rcrs", "-q", "--output-format", "json"]
        result = CliRunner().invoke(main, [*args, *extra])
        return result.exit_code, result.output

    def test_single_stranded_filter_removes_the_damage_the_default_keeps(
        self, tmp_path: Path
    ) -> None:
        """5x single-stranded J1c2: the double-stranded filter keeps the 3' C>T of
        forward reads and the 5' G>A (stored) of reverse ones."""
        hap = all_haplotypes("rcrs")["J1c2"]
        bam = str(
            write_damaged_bam(tmp_path / "j.bam", hap, depth=5.0, seed=3, single_stranded=True)
        )
        spurious = {}
        for library in ("double-stranded", "single-stranded"):
            code, out = self._run(bam, "--damage-filter", "--library-type", library)
            assert code == 0, out
            spurious[library] = _spurious(hap, json.loads(out)[0]["extra_mutations"])
        assert spurious["single-stranded"] < spurious["double-stranded"]
        assert spurious["single-stranded"] <= 1

    def test_library_type_needs_the_damage_filter(self, ss_bams: dict) -> None:
        code, out = self._run(ss_bams["mixed"], "--library-type", "single-stranded")
        assert code == 2 and "--library-type" in out and "--damage-filter" in out

    def test_library_type_needs_reads(self, tmp_path: Path) -> None:
        vcf = write_indexed_vcf(tmp_path / "s.vcf.gz", "s", all_haplotypes("rcrs")["H2a2a1"])
        extra = ("--damage-filter", "--library-type", "single-stranded")
        code, out = self._run(str(vcf), *extra)
        assert code == 2 and "BAM" in out
