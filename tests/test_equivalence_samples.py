"""A sample gets the row it gets alone, whatever came before it (TASKS.md K5).

``tests/test_multi_sample.py`` (B3) compares each sample of a multi-sample file with the
same sample alone, for samples with no mixed site. Here a very different sample comes first:
an L0 sample with a mixed site at every position where it differs from U5b1 (an IUPAC code
in FASTA and HSD, ``0/1`` with allele depths in a VCF, so its minor alleles are classified
as a second haplotype). Nothing of it (mixed sites, the minor summary) may reach the
sample after it, in one file, picked with ``--sample-id``, or in the next input of a run:
a damaged ancient BAM before a modern one under ``--damage-filter``, and a BAM of two
people mixed before a BAM of one.

Every target alone is classified first, before any loud sample in this module, so a leak
through a module global cannot make the baseline wrong in the same way as the row it is
compared with. As modules before this one may have run in the same process, the target
alone is also checked against what is known without eveHap: it is the tree's J1c2, has
no mixed site, and its minor verdict is the one docs/method.md gives its format.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Sequence
from dataclasses import replace
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.truth.bam_writer import write_bam, write_damaged_bam, write_mixed_bam
from tests.truth.haplotype import Haplotype, haplotype, rcrs_sequence
from tests.truth.sample_files import (
    IUPAC_PAIRS,
    Sample,
    write_samples_fasta,
    write_samples_hsd,
    write_samples_vcf_with_depths,
)

TREES = ("rcrs", "rsrs")
#: The sample before; the minor alleles of its mixed sites are U5b1's
LOUD_MAJOR, LOUD_MINOR = "L0d1a", "U5b1"
#: The sample compared
TARGET = "J1c2"
#: A position needs this many mixed sites for the minor summary (docs/method.md)
MIN_MINOR_SITES = 3
#: Reads per position of the BAMs; the mixture's share of the second person (L2a1 in U5a1)
BAM_DEPTH, MIXED_DEPTH, MINOR_SHARE = 20, 40, 0.2
DAMAGE_OPTIONS = ("--damage-filter", "--library-type", "double-stranded")
IUPAC = {frozenset(pair): code for code, pair in IUPAC_PAIRS.items()}

Writer = Callable[[Path, Sequence[Sample]], Path]
WRITERS: dict[str, Writer] = {
    "fasta": write_samples_fasta,
    "hsd": write_samples_hsd,
    "vcf": write_samples_vcf_with_depths,
}
FORMATS = tuple(WRITERS)
#: Each target's minor verdict with no mixed site (docs/method.md, "Mixed sites and a
#: second haplotype", step 1): FASTA and HSD measure no share; a VCF with AD and reads do
VERDICT_ALONE = {
    "fasta": "not_measured",
    "hsd": "not_measured",
    "vcf": "too_few_sites",
    "bam": "too_few_sites",
    "bam_filtered": "too_few_sites",
}


def _substitutions_only(hap: Haplotype) -> Haplotype:
    """``hap`` without indels, so that mixed sites can be added (``Sample``)."""
    return replace(hap, deletions=(), insertions=())


def _loud(tree_type: str) -> Sample:
    """LOUD_MAJOR with a mixed site wherever LOUD_MINOR has another base; in a VCF the
    REF allele is the major one, so only sites where one of the two is rCRS's are mixed."""
    major = _substitutions_only(haplotype(tree_type, LOUD_MAJOR))
    minor = _substitutions_only(haplotype(tree_type, LOUD_MINOR))
    ref = rcrs_sequence()
    major_bases, minor_bases = dict(major.substitutions), dict(minor.substitutions)
    mixed = []
    for pos in sorted(major_bases.keys() | minor_bases.keys()):
        bases = {major_bases.get(pos, ref[pos - 1]), minor_bases.get(pos, ref[pos - 1])}
        if len(bases) == 2 and ref[pos - 1] in bases and bases <= set("ACGT"):
            mixed.append((pos, IUPAC[frozenset(bases)]))
    return Sample("loud", major, mixed=tuple(mixed))


def _target(tree_type: str) -> Sample:
    return Sample("target", haplotype(tree_type, TARGET))


def _run(paths: Sequence[Path], tree_type: str, *extra: str) -> list[dict]:
    args = ["classify", *map(str, paths), "--tree-type", tree_type, "-q"]
    result = CliRunner().invoke(
        main, [*args, "--output-format", "json", *extra], catch_exceptions=False
    )
    assert result.exit_code == 0, result.stderr
    rows: list[dict] = json.loads(result.stdout)
    return rows


def _without_input(row: dict) -> dict:
    return {**row, "input": None}


def _ancient(directory: Path, tree_type: str) -> Path:
    hap = haplotype(tree_type, LOUD_MAJOR)
    return write_damaged_bam(directory / "ancient.bam", hap, BAM_DEPTH, seed=1)


def _mixture(directory: Path, tree_type: str) -> Path:
    major, minor = haplotype(tree_type, "U5a1"), haplotype(tree_type, "L2a1")
    return write_mixed_bam(directory / "mixed.bam", major, minor, MINOR_SHARE, MIXED_DEPTH, seed=1)


def _alone(directory: Path, tree_type: str) -> dict[str, dict]:
    """The target alone, in each format: the baselines."""
    target = _target(tree_type)
    rows = {
        fmt: _run([WRITERS[fmt](directory / f"alone.{fmt}", [target])], tree_type)[0]
        for fmt in FORMATS
    }
    bam = write_bam(directory / "alone" / "target.bam", target.hap, BAM_DEPTH)
    rows["bam"] = _run([bam], tree_type)[0]
    rows["bam_filtered"] = _run([bam], tree_type, *DAMAGE_OPTIONS)[0]
    return rows


def _with_loud(directory: Path, tree_type: str) -> dict[str, dict]:
    """The loud samples' rows and the target's after them, by what was run."""
    loud, target = _loud(tree_type), _target(tree_type)
    rows: dict[str, dict] = {}
    for fmt in FORMATS:
        together = WRITERS[fmt](directory / f"together.{fmt}", [loud, target])
        rows[f"loud/{fmt}"], rows[f"after/{fmt}"] = _run([together], tree_type)
        (rows[f"picked/{fmt}"],) = _run([together], tree_type, "--sample-id", "target")
    # A BAM's sample id is its file's stem: the target BAM is named as the baseline's
    bam = write_bam(directory / "after" / "target.bam", target.hap, BAM_DEPTH)
    ancient = _ancient(directory, tree_type)
    rows["loud/ancient"], rows["after/ancient"] = _run([ancient, bam], tree_type, *DAMAGE_OPTIONS)
    rows["loud/mixed"], rows["after/mixed"] = _run([_mixture(directory, tree_type), bam], tree_type)
    return rows


@pytest.fixture(scope="module")
def runs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, dict[str, dict]]:
    """Every row the module compares, by tree: every baseline on both trees before the
    first loud sample."""
    directories = {tree: tmp_path_factory.mktemp(tree) for tree in TREES}
    for directory in directories.values():
        (directory / "alone").mkdir()
        (directory / "after").mkdir()
    alone = {tree: _alone(directories[tree], tree) for tree in TREES}
    loud = {tree: _with_loud(directories[tree], tree) for tree in TREES}
    return {
        tree: {**{f"alone/{k}": row for k, row in alone[tree].items()}, **loud[tree]}
        for tree in TREES
    }


ALONE = (*FORMATS, "bam", "bam_filtered")


@pytest.mark.slow
@pytest.mark.parametrize("kind", ALONE)
@pytest.mark.parametrize("tree_type", TREES)
def test_the_target_alone_is_called_as_its_node(runs, tree_type: str, kind: str) -> None:
    assert runs[tree_type][f"alone/{kind}"]["haplogroup"] == TARGET


@pytest.mark.slow
@pytest.mark.parametrize("kind", ALONE)
@pytest.mark.parametrize("tree_type", TREES)
def test_the_target_alone_has_no_mixed_site(runs, tree_type: str, kind: str) -> None:
    row = runs[tree_type][f"alone/{kind}"]
    assert (row["mixed_sites"], row["mixed_site_list"]) == (0, [])


@pytest.mark.slow
@pytest.mark.parametrize("kind", ALONE)
@pytest.mark.parametrize("tree_type", TREES)
def test_the_target_alone_has_its_formats_minor_verdict(runs, tree_type: str, kind: str) -> None:
    assert runs[tree_type][f"alone/{kind}"]["minor_verdict"] == VERDICT_ALONE[kind]


@pytest.mark.slow
@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("tree_type", TREES)
def test_the_sample_before_has_mixed_sites(runs, tree_type: str, fmt: str) -> None:
    """So that the tests below have something to leak."""
    assert runs[tree_type][f"loud/{fmt}"]["mixed_sites"] >= MIN_MINOR_SITES


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_sample_before_shows_a_second_haplotype_in_a_vcf(runs, tree_type: str) -> None:
    """Allele depths measure the shares, so the minor summary is made (docs/method.md)."""
    assert runs[tree_type]["loud/vcf"]["minor_verdict"] == "second_haplotype"


@pytest.mark.slow
@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("tree_type", TREES)
def test_a_sample_after_a_very_different_one_gets_its_row_alone(
    runs, tree_type: str, fmt: str
) -> None:
    rows = runs[tree_type]
    assert _without_input(rows[f"after/{fmt}"]) == _without_input(rows[f"alone/{fmt}"])


@pytest.mark.slow
@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("tree_type", TREES)
def test_a_sample_picked_by_sample_id_gets_its_row_alone(runs, tree_type: str, fmt: str) -> None:
    rows = runs[tree_type]
    assert _without_input(rows[f"picked/{fmt}"]) == _without_input(rows[f"alone/{fmt}"])


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_ancient_bam_has_damage_filtered(runs, tree_type: str) -> None:
    """So that the next test has damage to leak."""
    assert runs[tree_type]["loud/ancient"]["damage_masked_bases"] > 0


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_a_bam_after_a_damaged_one_gets_its_row_alone(runs, tree_type: str) -> None:
    rows = runs[tree_type]
    assert _without_input(rows["after/ancient"]) == _without_input(rows["alone/bam_filtered"])


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_mixed_bam_shows_a_second_haplotype(runs, tree_type: str) -> None:
    """So that the next test has a minor summary to leak."""
    assert runs[tree_type]["loud/mixed"]["minor_verdict"] == "second_haplotype"


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_a_bam_after_a_mixed_one_gets_its_row_alone(runs, tree_type: str) -> None:
    rows = runs[tree_type]
    assert _without_input(rows["after/mixed"]) == _without_input(rows["alone/bam"])
