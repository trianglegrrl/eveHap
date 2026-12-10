"""A sample gets the row it gets alone, whatever came before it (TASKS.md K5).

``tests/test_multi_sample.py`` (B3) compares each sample of a multi-sample file with the
same sample alone, for samples with no mixed site. Here a very different sample comes first:
an L0 sample with a mixed site at every position where it differs from U5b1 (an IUPAC code
in FASTA and HSD, ``0/1`` with allele depths in a VCF, so its minor alleles are classified
as a second haplotype). Nothing of it (mixed sites, the minor summary) may reach the
sample after it, in one file, picked with ``--sample-id``, or in the next input of a run:
a damaged ancient BAM before a modern one under ``--damage-filter``, and a BAM of two
people mixed before a BAM of one.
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
    result = CliRunner().invoke(main, [*args, "--output-format", "json", *extra])
    assert result.exit_code == 0, result.stderr
    rows: list[dict] = json.loads(result.stdout)
    return rows


def _without_input(row: dict) -> dict:
    return {**row, "input": None}


def _files(directory: Path, tree_type: str, fmt: str) -> tuple[Path, Path]:
    """The loud sample and the target in one file, and the target alone in another."""
    loud, target = _loud(tree_type), _target(tree_type)
    together = WRITERS[fmt](directory / f"together.{fmt}", [loud, target])
    alone = WRITERS[fmt](directory / f"alone.{fmt}", [target])
    return together, alone


@pytest.mark.slow
@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("tree_type", TREES)
def test_the_sample_before_has_mixed_sites(tmp_path: Path, tree_type: str, fmt: str) -> None:
    """So that the tests below have something to leak."""
    together, _ = _files(tmp_path, tree_type, fmt)
    loud = _run([together], tree_type)[0]
    assert loud["mixed_sites"] >= MIN_MINOR_SITES


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_sample_before_shows_a_second_haplotype_in_a_vcf(
    tmp_path: Path, tree_type: str
) -> None:
    """Allele depths measure the shares, so the minor summary is made (docs/method.md)."""
    together, _ = _files(tmp_path, tree_type, "vcf")
    loud = _run([together], tree_type)[0]
    assert loud["minor_verdict"] == "second_haplotype"


@pytest.mark.slow
@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("tree_type", TREES)
def test_a_sample_after_a_very_different_one_gets_its_row_alone(
    tmp_path: Path, tree_type: str, fmt: str
) -> None:
    together, alone = _files(tmp_path, tree_type, fmt)
    after = _run([together], tree_type)[1]
    (by_itself,) = _run([alone], tree_type)
    assert _without_input(after) == _without_input(by_itself)


@pytest.mark.slow
@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("tree_type", TREES)
def test_a_sample_picked_by_sample_id_gets_its_row_alone(
    tmp_path: Path, tree_type: str, fmt: str
) -> None:
    together, alone = _files(tmp_path, tree_type, fmt)
    (picked,) = _run([together], tree_type, "--sample-id", "target")
    (by_itself,) = _run([alone], tree_type)
    assert _without_input(picked) == _without_input(by_itself)


def _target_bams(directory: Path, tree_type: str) -> tuple[Path, Path]:
    """The target as two BAMs of one name (a BAM's sample id is its file's stem)."""
    hap = haplotype(tree_type, TARGET)
    (directory / "a").mkdir()
    (directory / "b").mkdir()
    first = write_bam(directory / "a" / "target.bam", hap, BAM_DEPTH)
    second = write_bam(directory / "b" / "target.bam", hap, BAM_DEPTH)
    return first, second


def _ancient(directory: Path, tree_type: str) -> Path:
    return write_damaged_bam(
        directory / "ancient.bam", haplotype(tree_type, LOUD_MAJOR), BAM_DEPTH, seed=1
    )


def _mixture(directory: Path, tree_type: str) -> Path:
    major, minor = haplotype(tree_type, "U5a1"), haplotype(tree_type, "L2a1")
    return write_mixed_bam(directory / "mixed.bam", major, minor, MINOR_SHARE, MIXED_DEPTH, seed=1)


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_ancient_bam_has_damage_filtered(tmp_path: Path, tree_type: str) -> None:
    """So that the next test has damage to leak."""
    (row,) = _run([_ancient(tmp_path, tree_type)], tree_type, *DAMAGE_OPTIONS)
    assert row["damage_masked_bases"] > 0


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_a_bam_after_a_damaged_one_gets_its_row_alone(tmp_path: Path, tree_type: str) -> None:
    first, second = _target_bams(tmp_path, tree_type)
    after = _run([_ancient(tmp_path, tree_type), first], tree_type, *DAMAGE_OPTIONS)[1]
    (by_itself,) = _run([second], tree_type, *DAMAGE_OPTIONS)
    assert _without_input(after) == _without_input(by_itself)


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_mixed_bam_shows_a_second_haplotype(tmp_path: Path, tree_type: str) -> None:
    """So that the next test has a minor summary to leak."""
    (row,) = _run([_mixture(tmp_path, tree_type)], tree_type)
    assert row["minor_verdict"] == "second_haplotype"


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_a_bam_after_a_mixed_one_gets_its_row_alone(tmp_path: Path, tree_type: str) -> None:
    first, second = _target_bams(tmp_path, tree_type)
    after = _run([_mixture(tmp_path, tree_type), first], tree_type)[1]
    (by_itself,) = _run([second], tree_type)
    assert _without_input(after) == _without_input(by_itself)
