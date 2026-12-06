"""The GT check of ``record_fault`` agrees with htslib on every value probed (review-cc):
it refused ``+``, which htslib reads, so a good line was named for a fault on the next
one; and it accepted 2147483647, which htslib refuses, so that record got the generic
message. The probe is built here (short strings over the GT alphabet, numbers around
htslib's bounds, random long numbers) and each value is read by pysam."""

from __future__ import annotations

import itertools
import random
from pathlib import Path

import pysam
import pytest

from evehap.adapters.vcf_text import record_fault

HEADER = (
    "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n"
)
#: Characters a GT is probed with, every string of them up to PROBE_LENGTH long
PROBE_ALPHABET = "01.+-/| x9"
PROBE_LENGTH = 3
#: Bit widths around which numbers are probed (htslib reads into 32 and 64 bits)
PROBE_BITS = range(36)
WIDE_BITS = (62, 63, 64, 65)
RANDOM_NUMBERS = 200
RANDOM_SEED = 20261206
#: Layouts of the FORMAT column: GT alone, first, and after DP
LAYOUTS = {"GT": "{}", "GT:DP": "{}:5", "DP:GT": "5:{}"}
OTHER_SAMPLE = {"GT": "0", "GT:DP": "1:5", "DP:GT": "5:1"}


def _numbers() -> set[str]:
    values: set[str] = set()
    for bits in (*PROBE_BITS, *WIDE_BITS):
        for step in (-2, -1, 0, 1):
            if 2**bits + step >= 0:
                number = 2**bits + step
                values.update({str(number), f"0/{number}", f"+{number}"})
    rng = random.Random(RANDOM_SEED)
    for _ in range(RANDOM_NUMBERS):
        number = rng.randrange(10 ** rng.randrange(1, 25))
        values.update({str(number), f"1|{number}"})
    return values


def _probe() -> list[str]:
    short = (
        "".join(chars)
        for length in range(1, PROBE_LENGTH + 1)
        for chars in itertools.product(PROBE_ALPHABET, repeat=length)
    )
    extra = {"", "١", "1e3", "0x1", "0" * 20 + "1", "/".join("1" * 12), "1\\1"}
    return sorted({*short, *extra, *_numbers()})


def _htslib_reads(path: Path) -> bool:
    try:
        with pysam.VariantFile(str(path)) as vcf:
            for record in vcf:
                _ = [record.samples[name]["GT"] for name in record.samples]
    except (OSError, ValueError):
        return False
    return True


@pytest.mark.parametrize("layout", sorted(LAYOUTS))
def test_the_gt_check_agrees_with_htslib_on_every_probed_value(tmp_path: Path, layout: str) -> None:
    path = tmp_path / "probe.vcf"
    disagree = []
    previous = pysam.set_verbosity(0)
    try:
        for value in _probe():
            sample = LAYOUTS[layout].format(value)
            other = OTHER_SAMPLE[layout]
            path.write_text(
                HEADER + f"chrM\t73\t.\tA\tG\t.\tPASS\t.\t{layout}\t{sample}\t{other}\n"
            )
            refused = record_fault(str(path)) is not None
            if refused == _htslib_reads(path):
                disagree.append(value)
    finally:
        pysam.set_verbosity(previous)
    assert disagree == []


def test_a_plus_genotype_is_not_blamed_for_the_next_line_s_fault(tmp_path: Path) -> None:
    path = tmp_path / "misattr.vcf"
    path.write_text(
        HEADER
        + "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t+\t0\n"
        + "chrM\t263\t.\tA\tG\t.\tPASS\t.\tGT\t2147483647\t0\n"
    )
    assert record_fault(str(path)) == (
        "line 7 (chrM:263): sample 'S1' has GT '2147483647', not a genotype"
    )
