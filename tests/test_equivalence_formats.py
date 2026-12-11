"""One sample as FASTA, as a VCF with allele depths and as a BAM gets one row (TASKS.md K5).

M5 (``tests/test_invariance.py``) compares FASTA, HSD and a VCF of bare genotypes. This adds
the two inputs that carry read depth: a VCF with ``AD`` and ``DP``, and a BAM of error-free
reads. Each is compared with the FASTA of the same samples, field by field. A field may
differ only where the documentation says the format changes it; ``ALLOWED`` cites the words
for each, and ``test_each_allowed_difference_is_in_its_doc`` checks that they are there.
What the allowed fields hold is then checked on its own, so that "allowed" is not "anything".
"""

from __future__ import annotations

import json
import math
import random
from collections.abc import Callable, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from evehap.cli import main
from tests.truth.bam_writer import _starts, _trim, alignment_columns, write_bam
from tests.truth.haplotype import all_haplotypes, haplotype
from tests.truth.sample_files import (
    MIXED_ALT_READS,
    READ_DEPTH,
    Sample,
    write_samples_fasta,
    write_samples_vcf,
    write_samples_vcf_with_depths,
)
from tests.truth.writers import variant_alleles

ROOT = Path(__file__).resolve().parent.parent
SEED = 20261210
TREES = ("rcrs", "rsrs")
#: Tree nodes drawn per tree
COUNT = 6
#: Reads over each position of a BAM: above the 10 under which a position is low depth,
#: but at the two ends of the linear rCRS, where the tiled reads thin out (``_tiled``)
BAM_DEPTH, READ_LENGTH = 20, 100
#: Reads under which a position is low depth (docs/outputs.md, ``low_depth_positions``)
LOW_DEPTH = 10
#: A heteroplasmy at 16189 (T/C); a BAM carries none (a mixture is ``write_mixed_bam``'s)
HET = Sample("het", haplotype("rcrs", "H1"), mixed=((16189, "Y"),))

#: Each field a format may report otherwise than FASTA, with the doc and the words that say
#: so: not compared (what it holds is checked by the tests below).
ALLOWED: dict[str, dict[str, tuple[str, str]]] = {
    "vcf_ad": {
        "coverage_fraction": (
            "docs/outputs.md",
            "A plain VCF lists variants and never says which positions were sequenced, so its "
            "coverage is empty (JSON `null`).",
        ),
        "mean_depth": (
            "docs/outputs.md",
            "empty for input without read depth. JSON: `mean_depth`.",
        ),
        "low_depth_positions": (
            "docs/outputs.md",
            "| `low_depth_positions` | Observed positions read by fewer than 10 reads;",
        ),
        "minor_verdict": (
            "docs/method.md",
            "Only input that measures allele shares is checked: BAM/CRAM, and a VCF sample with "
            "usable `AD`",
        ),
    },
    "bam": {
        "mean_depth": (
            "docs/outputs.md",
            "empty for input without read depth. JSON: `mean_depth`.",
        ),
        "low_depth_positions": (
            "docs/outputs.md",
            "| `low_depth_positions` | Observed positions read by fewer than 10 reads;",
        ),
        "minor_verdict": (
            "docs/method.md",
            "Only input that measures allele shares is checked: BAM/CRAM, and a VCF sample with "
            "usable `AD`",
        ),
    },
}
FORMATS = tuple(ALLOWED)
#: The warning a mixed site raises, by format (owner, 2026-12-07; docs/outputs.md, Warning
#: codes): an IUPAC code is AMBIGUOUS_BASE, a genotype of two alleles HETEROPLASMY
AS_IN_A_VCF = {"AMBIGUOUS_BASE": "HETEROPLASMY"}


@dataclass(frozen=True)
class Normalised:
    """A field compared after normalising: ``fasta`` turns the FASTA row's value into what
    the format writes, ``both`` keeps of either value only what both formats carry."""

    doc: str
    words: str
    fasta: Callable[[Any], Any] = lambda value: value
    both: Callable[[Any], Any] = lambda value: value


def _as_in_a_vcf(warnings: list[str]) -> list[str]:
    return [AS_IN_A_VCF.get(w, w) for w in warnings]


def _positions_and_alleles(sites: list[dict]) -> list[tuple[int, list[str]]]:
    return [(site["position"], sorted(site["alleles"])) for site in sites]


#: Fields a format writes otherwise than FASTA but that are still compared, normalised;
#: a format not listed is compared on them as they are
NORMALISED: dict[str, dict[str, Normalised]] = {
    "vcf_ad": {
        "warnings": Normalised(
            "DEVIATIONS.md",
            "A genotype of two or more base alleles with neither (`0/1`, `1/2`) is a mixed "
            "site too",
            fasta=_as_in_a_vcf,
        ),
        "mixed_site_list": Normalised(
            "docs/outputs.md",
            "`major`, `minor` and `fractions` are `null` where the input only says which alleles "
            "are present: FASTA, HSD, arrays",
            both=_positions_and_alleles,
        ),
    },
}


def _differs_from_rcrs(hap) -> bool:
    """A sample identical to rCRS has no VCF record, so is NA there (NO_CALLED_RECORDS)."""
    return bool(variant_alleles(hap))


def _samples(tree_type: str) -> list[Sample]:
    haps = all_haplotypes(tree_type)
    names = sorted(
        name for name, hap in haps.items() if hap.is_resolved and _differs_from_rcrs(hap)
    )
    nodes = random.Random(f"{SEED}-{tree_type}").sample(names, COUNT)
    return [Sample(f"s{i}", haps[node]) for i, node in enumerate(nodes)]


def _run(paths: Sequence[Path], tree_type: str) -> list[dict]:
    args = ["classify", *map(str, paths), "--tree-type", tree_type, "-q"]
    result = CliRunner().invoke(main, [*args, "--output-format", "json"], catch_exceptions=False)
    assert result.exit_code == 0, result.stderr
    rows: list[dict] = json.loads(result.stdout)
    return rows


def _rows(tree_type: str, directory: Path) -> dict[str, dict[str, dict]]:
    """Every format's rows by sample id, from one run: the samples and HET as FASTA, as a
    VCF with depths and as a bare VCF; the samples as one BAM each."""
    samples = _samples(tree_type)
    with_het = [*samples, HET]
    paths = {
        "fasta": write_samples_fasta(directory / "s.fasta", with_het),
        "vcf_ad": write_samples_vcf_with_depths(directory / "s_ad.vcf", with_het),
        "vcf": write_samples_vcf(directory / "s.vcf", with_het),
    }
    bams = [
        write_bam(directory / f"{s.sample_id}.bam", s.hap, BAM_DEPTH, READ_LENGTH) for s in samples
    ]
    rows = _run([*paths.values(), *bams], tree_type)
    by_format = {fmt: [r for r in rows if r["input"] == str(path)] for fmt, path in paths.items()}
    by_format["bam"] = [r for r in rows if r["input"] in {str(b) for b in bams}]
    return {fmt: {r["sample_id"]: r for r in found} for fmt, found in by_format.items()}


@pytest.fixture(scope="module")
def rows(tmp_path_factory: pytest.TempPathFactory):
    """Each tree's rows, made once for the module."""
    made: dict[str, dict[str, dict[str, dict]]] = {}

    def of(tree_type: str) -> dict[str, dict[str, dict]]:
        if tree_type not in made:
            made[tree_type] = _rows(tree_type, tmp_path_factory.mktemp(tree_type))
        return made[tree_type]

    return of


class _Allowed:
    def __repr__(self) -> str:
        return "<may differ>"


ALLOWED_TO_DIFFER = _Allowed()


def _comparable(row: dict, fmt: str, is_fasta: bool) -> dict:
    """``row`` without ``input``, its fields that ``fmt`` may change blanked, and those
    NORMALISED for ``fmt`` normalised (``fasta`` too for the FASTA row)."""
    out = {**row, "input": None, **dict.fromkeys(ALLOWED.get(fmt, ()), ALLOWED_TO_DIFFER)}
    for field, normalised in NORMALISED.get(fmt, {}).items():
        value = normalised.fasta(row[field]) if is_fasta else row[field]
        out[field] = normalised.both(value)
    return out


def _differences(fasta: dict[str, dict], other: dict[str, dict], fmt: str) -> list[str]:
    """One line per sample and field where ``other`` differs from the FASTA rows."""
    lines = []
    for sample_id, row in sorted(other.items()):
        expected = _comparable(fasta[sample_id], fmt, is_fasta=True)
        got = _comparable(row, fmt, is_fasta=False)
        lines += [
            f"{sample_id}.{field}: {expected.get(field)!r} != {got.get(field)!r}"
            for field in sorted(expected.keys() | got.keys())
            if expected.get(field) != got.get(field)
        ]
    return lines


@pytest.mark.slow
@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("tree_type", TREES)
def test_one_sample_gets_the_fasta_row(rows, tree_type: str, fmt: str) -> None:
    by_format = rows(tree_type)
    assert _differences(by_format["fasta"], by_format[fmt], fmt) == []


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_every_sample_is_called_in_every_format(rows, tree_type: str) -> None:
    """So the comparison above is of rows that exist: COUNT samples in BAM, and HET too in
    FASTA and VCF."""
    counts = {fmt: len(by_sample) for fmt, by_sample in rows(tree_type).items()}
    assert counts == {"fasta": COUNT + 1, "vcf_ad": COUNT + 1, "vcf": COUNT + 1, "bam": COUNT}


def _field(by_format: dict, field: str) -> dict[str, set]:
    """Each format's values of ``field``, the HET sample left out."""
    return {
        fmt: {repr(row[field]) for sample_id, row in by_sample.items() if sample_id != "het"}
        for fmt, by_sample in by_format.items()
    }


#: Whether each format leaves a field empty, for every sample (docs/outputs.md: a VCF's
#: coverage is not measured; FASTA and a VCF without depths give no mean depth)
ALWAYS_EMPTY = {
    "coverage_fraction": {"fasta": False, "vcf_ad": True, "vcf": True, "bam": False},
    "mean_depth": {"fasta": True, "vcf_ad": False, "vcf": True, "bam": False},
}
EMPTINESS = [(field, fmt) for field, formats in ALWAYS_EMPTY.items() for fmt in formats]


@pytest.mark.slow
@pytest.mark.parametrize(("field", "fmt"), EMPTINESS)
@pytest.mark.parametrize("tree_type", TREES)
def test_a_field_is_always_or_never_empty_in_a_format(
    rows, tree_type: str, field: str, fmt: str
) -> None:
    found = _field(rows(tree_type), field)[fmt]
    if ALWAYS_EMPTY[field][fmt]:
        assert found == {"None"}
    else:
        assert "None" not in found


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_vcf_depth_is_the_depth_written(rows, tree_type: str) -> None:
    """Every record of the VCF has READ_DEPTH reads, so the mean depth is READ_DEPTH."""
    assert _field(rows(tree_type), "mean_depth")["vcf_ad"] == {repr(float(READ_DEPTH))}


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_minor_summary_is_measured_where_allele_shares_are(rows, tree_type: str) -> None:
    """Without mixed sites a measured sample has too few for the summary."""
    values = _field(rows(tree_type), "minor_verdict")
    measured = {fmt: values[fmt] for fmt in ("fasta", "vcf_ad", "bam")}
    assert measured == {
        "fasta": {"'not_measured'"},
        "vcf_ad": {"'too_few_sites'"},
        "bam": {"'too_few_sites'"},
    }


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_a_vcf_without_allele_fractions_is_not_measured(rows, tree_type: str) -> None:
    assert _field(rows(tree_type), "minor_verdict")["vcf"] == {"'not_measured'"}


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_a_mixed_site_with_allele_depths_has_its_shares(rows, tree_type: str) -> None:
    """20 reads of 16189T and 10 of C: shares worked by hand, to four decimals."""
    (site,) = rows(tree_type)["vcf_ad"]["het"]["mixed_site_list"]
    ref_share = round((READ_DEPTH - MIXED_ALT_READS) / READ_DEPTH, 4)
    alt_share = round(MIXED_ALT_READS / READ_DEPTH, 4)
    assert (site["major"], site["minor"], site["fractions"], site["depth"]) == (
        "T",
        "C",
        [ref_share, alt_share],
        READ_DEPTH,
    )


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_a_mixed_site_in_a_fasta_has_no_shares(rows, tree_type: str) -> None:
    (site,) = rows(tree_type)["fasta"]["het"]["mixed_site_list"]
    assert (site["major"], site["minor"], site["fractions"], site["depth"]) == (
        None,
        None,
        None,
        None,
    )


def _words(text: str) -> str:
    return " ".join(text.split())


CITED = {cited for fields in ALLOWED.values() for cited in fields.values()}
CITED |= {(n.doc, n.words) for fields in NORMALISED.values() for n in fields.values()}


@pytest.mark.parametrize(("doc", "words"), sorted(CITED))
def test_each_allowed_difference_is_in_its_doc(doc: str, words: str) -> None:
    assert _words(words) in _words((ROOT / doc).read_text(encoding="utf-8"))


def _tiled(sample: Sample) -> dict[int, int]:
    """The reads over each observed position of ``sample``'s BAM, counted from how
    ``write_bam`` tiles them (a read every READ_LENGTH // BAM_DEPTH columns), not by eveHap:
    rCRS position 3107 is an ``N``, so not observed."""
    columns = alignment_columns(sample.hap)
    reads: dict[int, int] = {}
    for start in _starts(len(columns), READ_LENGTH, BAM_DEPTH):
        for position, base in _trim(columns[start : start + READ_LENGTH]):
            if position is not None and base != "N":
                reads[position] = reads.get(position, 0) + 1
    return reads


def _low_depth(sample: Sample) -> int:
    return sum(1 for reads in _tiled(sample).values() if reads < LOW_DEPTH)


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_low_depth_positions_are_counted_as_the_reads_were_written(rows, tree_type: str) -> None:
    """FASTA has no read depth, so no count; every VCF record has READ_DEPTH reads, so
    none is low; a BAM's are the positions at its two ends that fewer than LOW_DEPTH tiled
    reads cover."""
    by_format, samples = rows(tree_type), _samples(tree_type)
    got = {
        fmt: [by_format[fmt][s.sample_id]["low_depth_positions"] for s in samples]
        for fmt in ("fasta", "vcf_ad", "bam")
    }
    assert got == {
        "fasta": [None] * COUNT,
        "vcf_ad": [0] * COUNT,
        "bam": [_low_depth(s) for s in samples],
    }


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_bam_depth_is_the_mean_of_the_tiled_reads(rows, tree_type: str) -> None:
    """Under BAM_DEPTH (20) only by the thin ends: the mean of ``_tiled`` over the observed
    positions, "to two decimals, rounded down" (docs/outputs.md, ``depth``)."""
    by_format, samples = rows(tree_type), _samples(tree_type)
    got = [by_format["bam"][s.sample_id]["mean_depth"] for s in samples]
    tiled = [_tiled(s) for s in samples]
    assert got == [math.floor(100 * sum(t.values()) / len(t)) / 100 for t in tiled]
