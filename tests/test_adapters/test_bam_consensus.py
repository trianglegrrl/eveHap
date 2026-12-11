"""BAM consensus: a depth floor and a major-allele fraction; ties and mixed sites are not
called (TASKS.md A19).

Before, one read was a call, a 1:1 tie went to the alphabetically first base, and a 2:1
site was called like a 10:0 one. Then a 90% fraction alone discarded any site under 10
reads with a single discordant read (4:1, 8:1); one such read is now tolerated from 4
reads up.
"""

from __future__ import annotations

import json
from collections.abc import Sequence
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

from evehap.adapters.bam import BAMAdapter
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from tests.truth.bam_writer import write_bam
from tests.truth.haplotype import all_haplotypes, haplotype
from tests.truth.writers import write_indexed_vcf

# The site the reads disagree at (rCRS G); the reads cover 1001-1100
SITE = 1050
START = 1000
LENGTH = 100


def _bam(path: Path, site_bases: Sequence[str]) -> str:
    """One 100-bp rCRS read per entry of ``site_bases``, each showing that base at SITE."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chrM", "LN": 16569}]}
    ref = rcrs_sequence()
    with pysam.AlignmentFile(str(path), "wb", header=header) as out:
        for k, base in enumerate(site_bases):
            seq = list(ref[START : START + LENGTH])
            seq[SITE - 1 - START] = base
            read = pysam.AlignedSegment(out.header)
            read.query_name, read.query_sequence = f"r{k}", "".join(seq)
            read.reference_id, read.reference_start = 0, START
            read.mapping_quality, read.cigartuples = 60, [(0, LENGTH)]
            read.query_qualities = pysam.qualitystring_to_array("I" * LENGTH)
            read.flag = 16 if k % 2 else 0
            out.write(read)
    pysam.index(str(path))
    return str(path)


def test_tie_is_not_called(tmp_path: Path) -> None:
    """A 1:1 split used to go to A, the alphabetically first base."""
    profile = BAMAdapter().extract_profile(_bam(tmp_path / "tie.bam", "AG"))
    assert profile.get_allele(SITE) is None
    assert SITE not in profile.covered_positions


def test_mixed_site_below_the_fraction_is_reported_not_scored(tmp_path: Path) -> None:
    """2:1 (67%) is below the 90% major-allele fraction: heteroplasmic, unobserved."""
    profile = BAMAdapter().extract_profile(_bam(tmp_path / "mixed.bam", "AAG"))
    assert profile.get_allele(SITE) is None
    assert SITE in profile.unobserved_positions
    assert profile.heteroplasmic_sites[SITE].alleles == pytest.approx({"A": 2 / 3, "G": 1 / 3})


def test_a_mixed_site_in_the_reads_is_heteroplasmy_not_an_ambiguous_base(tmp_path: Path) -> None:
    """Reads that disagree are a mixture of molecules (HETEROPLASMY); AMBIGUOUS_BASE is
    for an ambiguity code written in a FASTA or HSD sequence."""
    whole = write_bam(tmp_path / "whole.bam", haplotype("rcrs", "H2a2a1"), depth=10)
    path = tmp_path / "mixed.bam"
    with (
        pysam.AlignmentFile(str(whole)) as reads,
        pysam.AlignmentFile(str(path), "wb", template=reads) as out,
    ):
        for k, read in enumerate(reads):
            at = {ref: query for query, ref in read.get_aligned_pairs(matches_only=True)}
            if k % 3 == 0 and SITE - 1 in at:
                assert read.query_sequence is not None
                bases, quals = list(read.query_sequence), read.query_qualities
                bases[at[SITE - 1]] = "A"
                read.query_sequence, read.query_qualities = "".join(bases), quals
            out.write(read)
    pysam.index(str(path))
    result = CliRunner().invoke(main, ["classify", str(path), "--output-format", "json", "-q"])
    assert result.exit_code == 0, result.output
    warnings = json.loads(result.stdout)[0]["warnings"]
    assert "HETEROPLASMY" in warnings
    assert "AMBIGUOUS_BASE" not in warnings


def test_clear_majority_is_called(tmp_path: Path) -> None:
    profile = BAMAdapter().extract_profile(_bam(tmp_path / "major.bam", "A" * 9 + "G"))
    assert profile.get_allele(SITE) == "A"
    observation = profile.get_observation(SITE)
    assert observation is not None
    assert observation.depth == 10


@pytest.mark.parametrize("major", [3, 4, 8])
def test_one_discordant_read_does_not_discard_a_covered_site(tmp_path: Path, major: int) -> None:
    """3:1, 4:1 and 8:1 were heteroplasmic and unobserved below the 90% fraction: one
    error or deaminated read discarded the site at any depth under 10."""
    profile = BAMAdapter().extract_profile(_bam(tmp_path / "stray.bam", "A" * major + "G"))
    assert profile.get_allele(SITE) == "A"
    assert SITE not in profile.heteroplasmic_sites


@pytest.mark.parametrize(
    "bases",
    ["AG", "AAG", "A" * 7 + "GGG", "A" * 6 + "GGGG", "A" * 15 + "G" * 5, "A" * 8 + "GC"],
    ids=["1:1", "2:1", "7:3", "6:4", "15:5", "8:1:1"],
)
def test_a_mixture_is_not_called(tmp_path: Path, bases: str) -> None:
    """More than one discordant read below the fraction, or a 2:1 split, stays a mixed
    site: reported, not scored."""
    profile = BAMAdapter().extract_profile(_bam(tmp_path / "mix.bam", bases))
    assert profile.get_allele(SITE) is None
    assert SITE in profile.heteroplasmic_sites


def test_the_fraction_still_governs_above_one_discordant_read(tmp_path: Path) -> None:
    """18:2 is 90%: called by the fraction."""
    assert (
        BAMAdapter().extract_profile(_bam(tmp_path / "a.bam", "A" * 18 + "GG")).get_allele(SITE)
        == "A"
    )


@pytest.mark.parametrize("bases", ["A" * 9 + "G", "A" * 3 + "G", "A" * 8 + "GG"])
def test_fraction_one_means_every_read_agrees(tmp_path: Path, bases: str) -> None:
    """Owner decision: at 1.0 the one-discordant-read allowance does not apply (9:1 and
    3:1 were called A)."""
    strict = BAMAdapter(min_major_fraction=1.0)
    profile = strict.extract_profile(_bam(tmp_path / "s.bam", bases))
    assert profile.get_allele(SITE) is None
    assert SITE in profile.heteroplasmic_sites
    assert strict.extract_profile(_bam(tmp_path / "u.bam", "A" * 10)).get_allele(SITE) == "A"


def test_the_allowance_applies_below_one(tmp_path: Path) -> None:
    """Between 0.9 and 1.0 one discordant read is still tolerated from 4 reads up
    (4:1 is 80%, below 0.95)."""
    adapter = BAMAdapter(min_major_fraction=0.95)
    assert adapter.extract_profile(_bam(tmp_path / "s.bam", "AAAAG")).get_allele(SITE) == "A"


def test_help_states_the_rule_at_one() -> None:
    result = CliRunner().invoke(main, ["classify", "--help"], terminal_width=200)
    text = " ".join(result.output.split()).lower()
    assert "below 1.0" in text
    assert "1.0 every read must agree" in text


def test_fraction_threshold_is_configurable(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "mixed.bam", "AAG")
    assert BAMAdapter(min_major_fraction=0.6).extract_profile(bam).get_allele(SITE) == "A"


def test_depth_floor(tmp_path: Path) -> None:
    bam = _bam(tmp_path / "one.bam", "A")
    assert BAMAdapter().extract_profile(bam).get_allele(SITE) == "A"
    profile = BAMAdapter(min_depth=2).extract_profile(bam)
    assert profile.get_allele(SITE) is None
    assert not profile.covered_positions


def test_the_rule_is_the_same_with_the_damage_filter(tmp_path: Path) -> None:
    """The read-level path (damage filter) and the fast path build sites the same way."""
    from evehap.core.damage import DamageFilter

    bam = _bam(tmp_path / "mixed.bam", "AAG")
    profile = BAMAdapter().extract_profile(bam, damage_filter=DamageFilter())
    assert profile.get_allele(SITE) is None
    assert SITE in profile.heteroplasmic_sites


@pytest.mark.parametrize("option", [("--min-depth", "4"), ("--min-major-fraction", "0.6")])
def test_cli_options_reach_the_adapter(tmp_path: Path, option: tuple) -> None:
    bam = _bam(tmp_path / "mixed.bam", "AAG")
    args = ["classify", bam, "--tree-type", "rcrs", "-q", "--output-format", "json"]
    default = CliRunner().invoke(main, args)
    changed = CliRunner().invoke(main, [*args, *option])
    assert default.exit_code == changed.exit_code == 0, changed.output
    assert default.stdout != changed.stdout


def test_cli_options_are_refused_without_reads(tmp_path: Path) -> None:
    vcf = write_indexed_vcf(tmp_path / "s.vcf.gz", "s", all_haplotypes("rcrs")["H2a2a1"])
    args = ["classify", str(vcf), "--tree-type", "rcrs", "-q", "--min-depth", "2"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 2
    assert "--min-depth" in result.output
    assert "BAM" in result.output
