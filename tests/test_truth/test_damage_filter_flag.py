"""``--damage-filter`` ignores deaminated bases at read ends, and only for reads (TASKS.md A7,
A15).

Damaged BAMs are written with terminal deamination (30/15/8/4/2% from each end,
tests/truth/bam_writer.py) over a truth haplotype, so every C>T or G>A the call reports
beyond the truth is damage.
"""

from __future__ import annotations

import json
import random
import re
from collections.abc import Sequence
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.cli import main
from evehap.core.damage import DamageFilter
from tests.truth.bam_writer import write_damaged_bam
from tests.truth.floors import placements
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence
from tests.truth.tree import load_tree
from tests.truth.writers import write_indexed_vcf

FIXTURES = Path(__file__).parent.parent / "fixtures"
# Low coverage, where one damaged read can decide a site
LOW_DEPTH = 2.0
# Most coverage the filter may cost undamaged 5x data (measured: 0.16%)
COVERAGE_LOSS = 0.01
# Nodes per tree for the slow simulation
SIM_NODES = 40
#: Regression floors, not targets (tests/truth/floors.py): fewest exact calls of SIM_NODES,
#: plain and with the filter, and most mean levels above the truth over ancestor calls.
#: Measured on ac015b1: rcrs 38 and 36, rsrs 39 and 34 exact, every sample called, mean
#: levels 1.0-1.25; after the G9/A1 fixes (one-read damage-like changes discounted
#: only near read ends): rcrs 37 and 36, rsrs 39 and 38, every sample called, 1.0-1.33.
#: With the damage-like cut-off at 20 bases rather than 10 (TASKS.md A31) rsrs filtered is
#: 35 (three more samples back off one level); the rest unchanged. With two states required
#: below an unobserved branch in read input (TASKS.md A25): rcrs 37 and 36, rsrs 36 and 31,
#: every sample called, 1.25-1.75. With no node reported below an ancestor branch the
#: sample is off (TASKS.md A30): rsrs plain 2.25 levels, the rest unchanged.
#: Margin: two exact calls, one call made, half a level.
SIM_MIN_EXACT = {("rcrs", "plain"): 35, ("rcrs", "filtered"): 34}
SIM_MIN_EXACT.update({("rsrs", "plain"): 34, ("rsrs", "filtered"): 29})
SIM_MIN_CALLED = 39
SIM_MAX_LEVELS = 2.75


def _classify_json(inputs: Sequence[Path], tree_type: str, *extra: str) -> list:
    args = ["classify", *map(str, inputs), "--tree-type", tree_type, "-q"]
    result = CliRunner().invoke(main, [*args, "--output-format", "json", *extra])
    assert result.exit_code == 0, result.output
    rows: list = json.loads(result.stdout)
    return rows


def _spurious(hap: Haplotype, extras: Sequence[str]) -> int:
    """Extra mutations the truth haplotype does not carry."""
    ref, subs = rcrs_sequence(), dict(hap.substitutions)
    count = 0
    for extra in extras:
        match = re.match(r"^[A-Z-]?(\d+)([ACGT])$", extra)
        if match:
            pos, alt = int(match.group(1)), match.group(2)
            count += pos in hap.deletions or subs.get(pos, ref[pos - 1]) != alt
    return count


def _is_truth_or_ancestor(tree_type: str, truth: str, call: str) -> bool:
    return call in load_tree(tree_type).phylogenetic_ancestors_or_self(truth)


def test_filter_removes_damage_from_a_damaged_bam(tmp_path: Path) -> None:
    """Before: byte-identical output with and without the flag, damage_filtered false."""
    hap = all_haplotypes("rcrs")["J1c2"]
    bam = write_damaged_bam(tmp_path / "j1c2.bam", hap, depth=LOW_DEPTH, seed=3)
    (plain,) = _classify_json([bam], "rcrs")
    (filtered,) = _classify_json([bam], "rcrs", "--damage-filter")
    assert plain["damage_filtered"] is False
    assert filtered["damage_filtered"] is True
    assert filtered["damage_masked_bases"] > 0
    before = _spurious(hap, plain["extra_mutations"])
    after = _spurious(hap, filtered["extra_mutations"])
    assert before >= 5, before
    assert after <= before // 4, (before, after)
    assert _is_truth_or_ancestor("rcrs", "J1c2", filtered["haplogroup"])


def test_filter_does_not_change_the_call_on_undamaged_reads(tmp_path: Path) -> None:
    """The call is unchanged. Depth and coverage may drop a little: terminal T and A bases
    are dropped at the sample's own T/A sites too, and a site seen only through one of
    them becomes uncovered."""
    hap = all_haplotypes("rcrs")["U5a1"]
    bam = write_damaged_bam(tmp_path / "u5a1.bam", hap, depth=5.0, rates=(), seed=1)
    (plain,) = _classify_json([bam], "rcrs")
    (filtered,) = _classify_json([bam], "rcrs", "--damage-filter")
    keys = ("haplogroup", "confidence", "quality", "warnings")
    assert {k: filtered[k] for k in keys} == {k: plain[k] for k in keys}
    assert plain["coverage_fraction"] - filtered["coverage_fraction"] < COVERAGE_LOSS
    assert filtered["extra_mutations"] == plain["extra_mutations"] == []


@pytest.mark.skipif(not (FIXTURES / "ERR1341839.chrM.bam").exists(), reason="no fixture")
def test_real_ancient_bam_reports_the_filter() -> None:
    """ERR1341839 (30 reads, ancient): the flag reaches the reads and says so."""
    bam = FIXTURES / "ERR1341839.chrM.bam"
    (plain,) = _classify_json([bam], "rsrs")
    (filtered,) = _classify_json([bam], "rsrs", "--damage-filter")
    assert plain["damage_filtered"] is False
    assert plain["damage_masked_bases"] is None
    assert filtered["damage_filtered"] is True
    assert filtered["damage_masked_bases"] > 0
    # The call is L3'4'6 with and without the filter (its deciding 4104A is 42 bases from
    # its read's nearer end, beyond the damage-like cut-off), so it cannot show the
    # filter's effect: compare the variants the filter leaves in the profile instead
    adapter = BAMAdapter()
    variants = len(adapter.extract_profile(str(bam)).get_variants())
    kept = len(adapter.extract_profile(str(bam), damage_filter=DamageFilter()).get_variants())
    assert kept < variants


def test_input_without_reads_is_refused(tmp_path: Path) -> None:
    """A VCF has no read ends to look at: the flag is a usage error, not a silent no-op."""
    vcf = write_indexed_vcf(tmp_path / "s.vcf.gz", "s", all_haplotypes("rcrs")["H2a2a1"])
    args = ["classify", str(vcf), "--tree-type", "rcrs", "-q", "--damage-filter"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 2
    assert "--damage-filter" in result.output
    assert "BAM" in result.output


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_simulated_damaged_samples(tmp_path: Path, tree_type: str) -> None:
    """At 2x the filter leaves no more wrong-branch calls and far fewer spurious C>T/G>A."""
    haps = all_haplotypes(tree_type)
    nodes = sorted(random.Random(f"A7-{tree_type}").sample(sorted(haps), SIM_NODES))
    bams = [
        write_damaged_bam(tmp_path / f"d{i:03d}.bam", haps[n], depth=LOW_DEPTH, seed=i)
        for i, n in enumerate(nodes)
    ]
    rows = {}
    for label, extra in (("plain", ()), ("filtered", ("--damage-filter",))):
        rows[label] = {r["sample_id"]: r for r in _classify_json(bams, tree_type, *extra)}
    truth = {f"d{i:03d}": n for i, n in enumerate(nodes)}

    def wrong(label: str) -> int:
        return sum(
            not _is_truth_or_ancestor(tree_type, truth[s], r["haplogroup"])
            and r["haplogroup"] != "NA"
            for s, r in rows[label].items()
        )

    def spurious(label: str) -> int:
        return sum(_spurious(haps[truth[s]], r["extra_mutations"]) for s, r in rows[label].items())

    assert wrong("filtered") <= wrong("plain")
    for label in ("plain", "filtered"):
        calls = {s: r["haplogroup"] for s, r in rows[label].items()}
        found = placements(tree_type, truth, calls)
        assert found.exact >= SIM_MIN_EXACT[(tree_type, label)], (label, found)
        assert found.called >= SIM_MIN_CALLED, (label, found)
        assert found.mean_levels_above <= SIM_MAX_LEVELS, (label, found)
    assert spurious("filtered") <= spurious("plain") // 4, (spurious("plain"), spurious("filtered"))
