"""HETEROPLASMY needs depth and minor-allele reads; rows count mixed and low-depth sites
(TASKS.md G4, G11).

``HETEROPLASMY`` fired for every simulated sample: a 1:1 split at depth 2, or one stray read
in five, was a heteroplasmic site. ``LOW_DEPTH`` said nothing of how many positions were
shallow.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core.mixed_sites import (
    MIN_HETEROPLASMY_DEPTH,
    MIN_MINOR_ALLELE_READS,
    low_depth_positions,
    mixed_site_counts,
)
from evehap.core.profile import READS_FORMAT, AlleleObservation, AlleleProfile
from evehap.core.reported import LOW_DEPTH, _warnings
from evehap.output.result import AMBIGUOUS_BASE, HETEROPLASMY, QC_WARNINGS, TSV_COLUMNS
from tests.test_adapters.test_bam_consensus import _bam

SITE = 1050


def _reads_profile(reads: dict, called: bool = False) -> AlleleProfile:
    """A read profile with one site of ``reads`` (base -> read count) at SITE: called
    (its major allele scored) or left out as mixed."""
    depth = sum(reads.values())
    obs = AlleleObservation(
        SITE, "G", {b: n / depth for b, n in reads.items()}, depth=depth, source="bam"
    )
    profile = AlleleProfile("s", READS_FORMAT)
    if called:
        profile.add_observation(obs)
    else:
        profile.add_heteroplasmic_site(obs, [SITE])
    return profile


@pytest.mark.parametrize(
    "reads",
    [{"A": 1, "G": 1}, {"A": 2, "G": 1}, {"A": 4, "G": 1}, {"A": 8, "G": 2}, {"A": 6, "G": 3}],
    ids=["1:1 at 2", "2:1 at 3", "4:1 at 5", "2 minor at 10", "3 minor at 9"],
)
def test_a_shallow_or_thin_mixture_is_unresolved_not_heteroplasmy(reads: dict) -> None:
    profile = _reads_profile(reads)
    counts = mixed_site_counts(profile)
    assert counts.mixed == 0
    assert counts.unresolved == 1
    assert HETEROPLASMY not in _warnings(profile)


@pytest.mark.parametrize("reads", [{"A": 7, "G": 3}, {"A": 10, "G": 10}, {"A": 60, "G": 40}])
def test_a_deep_mixture_with_enough_minor_reads_is_heteroplasmy(reads: dict) -> None:
    profile = _reads_profile(reads)
    counts = mixed_site_counts(profile)
    assert counts.mixed == 1
    assert counts.unresolved == 0
    assert HETEROPLASMY in _warnings(profile)


def test_the_thresholds_are_the_documented_ones() -> None:
    assert MIN_HETEROPLASMY_DEPTH == 10
    assert MIN_MINOR_ALLELE_READS == 3
    at_floor = {"A": MIN_HETEROPLASMY_DEPTH - MIN_MINOR_ALLELE_READS, "G": MIN_MINOR_ALLELE_READS}
    assert mixed_site_counts(_reads_profile(at_floor)).mixed == 1
    one_short = {"A": MIN_HETEROPLASMY_DEPTH - 1 - 2, "G": 2}
    assert mixed_site_counts(_reads_profile(one_short)).mixed == 0


def test_a_called_site_with_one_stray_read_is_neither() -> None:
    """9:1 is called A; its 10% minor allele is one read: no heteroplasmy, and nothing
    unresolved (the site was scored)."""
    profile = _reads_profile({"A": 9, "G": 1}, called=True)
    counts = mixed_site_counts(profile)
    assert counts.mixed == 0
    assert counts.unresolved == 0
    assert HETEROPLASMY not in _warnings(profile)


def test_a_called_site_with_a_deep_minor_allele_is_heteroplasmy() -> None:
    profile = _reads_profile({"A": 27, "G": 3}, called=True)
    assert mixed_site_counts(profile).mixed == 1


def test_input_without_reads_counts_every_mixed_site() -> None:
    """A VCF genotype with two alleles, or an ambiguity code: the caller or the sequence
    decided, there are no reads to count."""
    for warning in (HETEROPLASMY, AMBIGUOUS_BASE):
        profile = AlleleProfile("s", "FASTA")
        profile.mixed_site_warning = warning
        obs = AlleleObservation(SITE, "G", {"A": 0.5, "G": 0.5}, source="fasta")
        profile.add_heteroplasmic_site(obs, [SITE])
        assert mixed_site_counts(profile).mixed == 1
        assert warning in _warnings(profile)


def test_low_depth_positions_counts_positions_under_the_threshold() -> None:
    profile = AlleleProfile("s", READS_FORMAT)
    for pos, depth in ((100, 3), (101, LOW_DEPTH - 1), (102, LOW_DEPTH), (103, 50)):
        profile.add_observation(AlleleObservation(pos, "A", {"A": 1.0}, depth=depth))
    assert low_depth_positions(profile) == 2
    assert low_depth_positions(AlleleProfile("s", "FASTA")) is None


def test_the_counts_are_in_every_format(tmp_path: Path) -> None:
    path = _bam(tmp_path / "mixed.bam", "AG")
    json_run = CliRunner().invoke(main, ["classify", path, "--output-format", "json", "-q"])
    assert json_run.exit_code == 0, json_run.output
    row = json.loads(json_run.stdout)[0]
    assert row["mixed_sites"] == 0
    assert row["unresolved_mixed_sites"] == 1
    assert row["low_depth_positions"] == 99  # 100 positions read by 2 reads, 1 unobserved
    tsv_run = CliRunner().invoke(main, ["classify", path, "-q"])
    header, values = (line.split("\t") for line in tsv_run.stdout.splitlines()[:2])
    assert header == list(TSV_COLUMNS)
    fields = dict(zip(header, values, strict=True))
    assert fields["mixed_sites"] == "0"
    assert fields["unresolved_mixed_sites"] == "1"
    assert fields["low_depth_positions"] == "99"


def test_the_message_says_a_called_mixed_site_was_scored() -> None:
    """A 27:3 site is called and scored on its major allele, and counted: the warning
    must not say every counted site was left out."""
    message = QC_WARNINGS[HETEROPLASMY]
    assert "major allele" in message
    assert "not called" in message
    outputs = (Path(__file__).parents[1] / "docs" / "outputs.md").read_text()
    (row,) = [line for line in outputs.splitlines() if line.startswith("| `mixed_sites` |")]
    assert "major allele" in row
