"""Every sample of a multi-sample VCF, HSD or FASTA is classified (TASKS.md B3).

Each sample is its own row, in file order, with its own id, in every output format, and
gets the call a single-sample file of the same haplotype gets. ``--sample-id`` picks one
sample in all three formats; an id the file does not have fails the file, naming both.
A sample that cannot be read, or whose id is duplicated in the file, is not classified:
its row has status error (B6), stderr names the file and the sample and says why, and the
other samples are classified.
"""

from __future__ import annotations

import json
from collections.abc import Callable, Sequence
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

import evehap.adapters.vcf as vcf_module
from evehap.adapters.vcf import VCFAdapter
from evehap.cli import BUNDLED_REFERENCE, main
from tests.truth.haplotype import Haplotype, haplotype
from tests.truth.writers import VcfRecord, variant_alleles, write_fasta, write_hsd, write_vcf

NODES = {"s1": "H1", "s2": "J1c2", "s3": "U5b1", "s4": "L3", "s5": "B4"}
HAPS = {sample: haplotype("rcrs", node) for sample, node in NODES.items()}


def _vcf(path: Path, haps: dict[str, Haplotype], ids: Sequence[str] = ()) -> Path:
    """One record per variant of any sample, GT 1 for the samples carrying it."""
    carried = {sample: set(variant_alleles(hap)) for sample, hap in haps.items()}
    alleles = sorted(set().union(*carried.values()))
    records = [
        VcfRecord(pos, ref, alt, tuple("1" if (pos, ref, alt) in carried[s] else "0" for s in haps))
        for pos, ref, alt in alleles
    ]
    return write_vcf(path, tuple(ids or haps), records)


def _hsd(path: Path, haps: dict[str, Haplotype]) -> Path:
    return write_hsd(path, list(haps.items()))


def _fasta(path: Path, haps: dict[str, Haplotype]) -> Path:
    return write_fasta(path, [(sample, hap.sequence()) for sample, hap in haps.items()])


WRITERS: dict[str, Callable[[Path, dict[str, Haplotype]], Path]] = {
    "vcf": _vcf,
    "hsd": _hsd,
    "fasta": _fasta,
}


def _run(paths: Sequence[Path], *extra: str, output_format: str = "json") -> Result:
    args = ["classify", *map(str, paths), "--tree-type", "rcrs", "-q"]
    return CliRunner().invoke(main, [*args, "--output-format", output_format, *extra])


def _rows(result: Result) -> list:
    rows: list = json.loads(result.stdout)
    return rows


def _calls(result: Result) -> list:
    """(sample id, haplogroup or the row's status if it failed) for each row, in order."""
    return [(r["sample_id"], r["haplogroup"] or r["status"]) for r in _rows(result)]


@pytest.mark.parametrize("fmt", sorted(WRITERS))
def test_every_sample_is_its_own_row_in_file_order(tmp_path: Path, fmt: str) -> None:
    path = WRITERS[fmt](tmp_path / f"multi.{fmt}", HAPS)
    result = _run([path])
    assert result.exit_code == 0, result.stderr
    rows = _rows(result)
    assert [r["sample_id"] for r in rows] == list(HAPS)
    assert [r["haplogroup"] for r in rows] == list(NODES.values())


@pytest.mark.parametrize("fmt", sorted(WRITERS))
def test_each_sample_gets_its_single_sample_call(tmp_path: Path, fmt: str) -> None:
    """The whole row, not only the haplogroup, equals that of a one-sample file (but for
    ``input``, each row's own file)."""
    path = WRITERS[fmt](tmp_path / f"multi.{fmt}", HAPS)
    multi = _rows(_run([path]))
    for row, (sample, hap) in zip(multi, HAPS.items(), strict=True):
        single = WRITERS[fmt](tmp_path / f"{sample}.{fmt}", {sample: hap})
        (alone,) = _rows(_run([single]))
        assert row["input"] == str(path)
        assert alone["input"] == str(single)
        assert {**row, "input": None} == {**alone, "input": None}


@pytest.mark.parametrize("fmt", sorted(WRITERS))
@pytest.mark.parametrize("output_format", ["tsv", "text"])
def test_tsv_and_text_have_every_sample(tmp_path: Path, fmt: str, output_format: str) -> None:
    path = WRITERS[fmt](tmp_path / f"multi.{fmt}", HAPS)
    out = _run([path], output_format=output_format).stdout
    if output_format == "tsv":
        ids = [line.split("\t")[1] for line in out.splitlines()[1:] if line]
    else:
        ids = [line.split(": ")[1] for line in out.splitlines() if line.startswith("Sample: ")]
    assert ids == list(HAPS)


@pytest.mark.parametrize("fmt", sorted(WRITERS))
def test_sample_id_picks_one_sample(tmp_path: Path, fmt: str) -> None:
    path = WRITERS[fmt](tmp_path / f"multi.{fmt}", HAPS)
    rows = _rows(_run([path], "--sample-id", "s3"))
    assert [(r["sample_id"], r["haplogroup"]) for r in rows] == [("s3", "U5b1")]


@pytest.mark.parametrize("fmt", sorted(WRITERS))
def test_unknown_sample_id_fails_the_file_naming_both(tmp_path: Path, fmt: str) -> None:
    path = WRITERS[fmt](tmp_path / f"multi.{fmt}", HAPS)
    result = _run([path], "--sample-id", "nobody")
    assert result.exit_code != 0
    assert "'nobody'" in result.stderr
    assert str(path) in result.stderr
    assert '"sample_id": "s1"' not in result.stdout


@pytest.mark.parametrize("fmt", ["hsd", "fasta"])
def test_duplicate_ids_are_not_classified_and_do_not_overwrite(tmp_path: Path, fmt: str) -> None:
    """The second ``s1`` used to replace the first; now neither is called, and stderr names
    the file and the id. The other samples are classified."""
    path = tmp_path / f"dup.{fmt}"
    haps = [("s1", HAPS["s1"]), ("s2", HAPS["s2"]), ("s1", HAPS["s3"])]
    if fmt == "hsd":
        write_hsd(path, haps)
    else:
        write_fasta(path, [(sample, hap.sequence()) for sample, hap in haps])
    result = _run([path])
    assert _calls(result) == [("s1", "error"), ("s2", "J1c2"), ("s1", "error")]
    assert f"{path}: sample 's1'" in result.stderr
    assert "appears 2 times" in result.stderr


def test_a_sample_that_cannot_be_read_does_not_take_the_others_down(tmp_path: Path) -> None:
    """An HSD line whose range cannot be read fails that sample only, under -q too."""
    path = _hsd(tmp_path / "bad.hsd", {"s1": HAPS["s1"], "s2": HAPS["s2"]})
    lines = path.read_text().splitlines()
    bad = lines[0].split("\t")
    bad[1] = "1-99999"
    path.write_text("\n".join(["\t".join(bad), *lines[1:]]) + "\n")
    result = _run([path])
    assert _calls(result) == [("s1", "error"), ("s2", "J1c2")]
    assert f"{path}: sample 's1'" in result.stderr
    assert "outside 1-16569" in result.stderr


def test_vcf_samples_are_read_in_bounded_batches(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With two samples per pass over the records, five samples take three passes and every
    profile equals the one read alone."""
    path = _vcf(tmp_path / "multi.vcf", HAPS)
    alone = {
        s: VCFAdapter(str(BUNDLED_REFERENCE), sample_id=s).extract_profile(str(path)) for s in HAPS
    }
    monkeypatch.setattr(vcf_module, "SAMPLES_PER_PASS", 2)
    batched = list(VCFAdapter(str(BUNDLED_REFERENCE)).extract_profiles(str(path)))
    assert [read.sample_id for read in batched] == list(HAPS)
    for read in batched:
        assert read.error is None
        assert vars(read.profile) == vars(alone[read.sample_id])


# --sample-id picks one sample of a multi-sample file; a BAM/CRAM or microarray file has
# one sample, and the option was silently ignored for them. It is now a usage error.


@pytest.mark.parametrize("name", ["s.bam", "s.cram", "s.txt", "s.csv"])
def test_sample_id_is_refused_for_single_sample_formats(tmp_path: Path, name: str) -> None:
    single = tmp_path / name
    # a .txt or .csv is a microarray export only when it reads as one (TASKS.md B8)
    single.write_text("rs1\tMT\t73\tG\n" if name.endswith((".txt", ".csv")) else "unread\n")
    multi = _hsd(tmp_path / "multi.hsd", HAPS)
    result = _run([multi, single], "--sample-id", "s1")
    assert result.exit_code == 2
    assert "--sample-id" in result.stderr
    assert str(single) in result.stderr
    assert result.stdout == ""
