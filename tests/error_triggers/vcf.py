"""VCF and gVCF inputs: the errors they cause (TASKS.md M7)."""

from __future__ import annotations

import gzip
from pathlib import Path

from tests.error_triggers.base import VCF_COLUMNS, VCF_HEADER, Trigger, _classify, _vcf, _write


def _vcf_not_vcf(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "broken.vcf", "not a vcf\n"))


def _vcf_no_mtdna(tmp: Path) -> list[str]:
    text = (
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        f"{VCF_COLUMNS}\tS1\nchr1\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    )
    return _classify(_write(tmp / "sample.vcf", text))


def _vcf_contig_length(tmp: Path) -> list[str]:
    text = VCF_HEADER.replace("16569", "16571") + VCF_COLUMNS + "\tS1\n"
    text += "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    return _classify(_write(tmp / "sample.vcf", text))


def _vcf_bad_record(tmp: Path) -> list[str]:
    return _classify(_vcf(tmp, body="chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\nchrM\tx\t.\tA\n"))


def _vcf_sample_not_found(tmp: Path) -> list[str]:
    return _classify(_vcf(tmp), "--sample-id", "NOPE")


def _vcf_no_samples(tmp: Path) -> list[str]:
    columns = VCF_COLUMNS.removesuffix("\tFORMAT")
    text = VCF_HEADER + columns + "\nchrM\t73\t.\tA\tG\t.\tPASS\t.\n"
    return _classify(_write(tmp / "sample.vcf", text))


def _vcf_duplicate_sample(tmp: Path) -> list[str]:
    text = VCF_HEADER + VCF_COLUMNS + "\tS1\tS1\nchrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\t1\n"
    return _classify(_write(tmp / "sample.vcf", text))


def _vcf_gzip_cut(tmp: Path) -> list[str]:
    """A VCF compressed with plain gzip whose last bytes are missing (TASKS.md B26)."""
    data = gzip.compress(Path(_vcf(tmp)).read_bytes())
    path = tmp / "sample.vcf.gz"
    path.write_bytes(data[:-4])
    return _classify(str(path))


def _vcf_gzip_zero_padded(tmp: Path) -> list[str]:
    """A gzip VCF with zero bytes after its data, as a copy in whole blocks leaves: htslib
    reads most of its records and then fails (a file of a few records fails when it is
    opened instead)."""
    body = "".join(
        f"chrM\t{position}\t.\tN\tA\t.\tPASS\t.\tGT\t1\n" for position in range(1, 16001)
    )
    path = tmp / "sample.vcf.gz"
    path.write_bytes(gzip.compress(Path(_vcf(tmp, body=body)).read_bytes()) + bytes(512))
    return _classify(str(path))


def _vcf_bad_end(tmp: Path) -> list[str]:
    head = '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    body = (
        "chrM\t1\t.\tG\t<NON_REF>\t.\tPASS\tEND=50\tGT\t0\n"
        "chrM\t100\t.\tG\t<NON_REF>\t.\tPASS\tEND=60\tGT\t0\n"
    )
    return _classify(_vcf(tmp, body=body, head=head))


def _vcf_ref_not_rcrs(tmp: Path) -> list[str]:
    return _classify(_vcf(tmp, body="chrM\t100\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"))


def _vcf_rsrs_contig(tmp: Path) -> list[str]:
    text = VCF_HEADER.replace("chrM", "RSRS") + VCF_COLUMNS + "\tS1\n"
    text += "RSRS\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    return _classify(_write(tmp / "sample.vcf", text))


VCF_TRIGGERS = [
    Trigger(
        "vcf-not-vcf",
        _vcf_not_vcf,
        1,
        "broken.vcf",
        None,
        "not a VCF or BCF file",
        "bcftools view",
        sites=("adapters/vcf_records.py:_opened", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-gzip-cut",
        _vcf_gzip_cut,
        1,
        "sample.vcf.gz",
        None,
        "the gzip data ends early",
        "gzip -t $TMP/sample.vcf.gz",
        sites=("adapters/vcf_records.py:_open_vcf", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-gzip-zero-padded",
        _vcf_gzip_zero_padded,
        1,
        "sample.vcf.gz",
        None,
        "followed by zero bytes",
        "bgzip > bgzipped.vcf.gz",
        sites=("adapters/vcf_records.py:_open_vcf", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-no-mtdna",
        _vcf_no_mtdna,
        1,
        "sample.vcf",
        None,
        "no mtDNA contig",
        "Call the variants against rCRS",
        sites=("adapters/vcf.py:VCFAdapter._refuse_no_mtdna", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-contig-length",
        _vcf_contig_length,
        1,
        "sample.vcf",
        None,
        "not 16569",
        "lift them over",
        sites=("adapters/vcf_records.py:_check_contig_length", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-bad-record",
        _vcf_bad_record,
        1,
        "sample.vcf",
        "line 6",
        "is not a whole number",
        "bcftools view $TMP/sample.vcf > /dev/null",
        sites=("adapters/vcf_records.py:_opened", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-sample-not-found",
        _vcf_sample_not_found,
        1,
        "sample.vcf",
        "'NOPE'",
        "not found in",
        "; give one of them to --sample-id",
        sites=("adapters/samples.py:select_samples", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-no-samples",
        _vcf_no_samples,
        1,
        "sample.vcf",
        None,
        "in a column after FORMAT",
        "not a sites-only VCF",
        sites=("adapters/samples.py:select_samples", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-duplicate-sample",
        _vcf_duplicate_sample,
        1,
        "sample.vcf",
        "'S1'",
        "more than once",
        "bcftools reheader",
        sites=("adapters/vcf_records.py:_opened", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-bad-end",
        _vcf_bad_end,
        1,
        "sample.vcf",
        "chrM:100",
        "a block must end at or after its POS",
        "correct the END, or make the gVCF again",
        sites=("adapters/vcf_coverage.py:block_end", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-ref-not-rcrs",
        _vcf_ref_not_rcrs,
        1,
        "sample.vcf",
        "chrM:100",
        "but rCRS has G there",
        "Call the variants against rCRS",
        sites=("adapters/vcf.py:VCFAdapter._rcrs_records", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-rsrs-contig",
        _vcf_rsrs_contig,
        1,
        "sample.vcf",
        None,
        "is the RSRS, not rCRS",
        "align against rCRS",
        sites=("adapters/contigs.py:refuse_rsrs", "cli.py:_write_results"),
    ),
]
