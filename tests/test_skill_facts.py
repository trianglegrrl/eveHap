"""Facts the agent skill (TASKS.md M1) states about inputs are what the code does.

classify.md's "Input formats" table lists the extensions each format is read from: a
file of that format under each listed extension must be read. An extension the table's
notes call refused must be refused.
"""

from __future__ import annotations

import gzip
import re
import shutil
from collections.abc import Callable
from pathlib import Path

import pysam
import pytest

from evehap import exit_codes
from evehap.adapters.alignments import MIN_BASE_QUALITY
from evehap.core.classifier import MIN_INFORMATIVE_SITES
from evehap.core.damage import ANCIENT_EXCESS, DEFAULT_MAX_READS, MIN_TERMINAL_BASES
from evehap.core.damage import MIN_MAPPING_QUALITY as DAMAGE_MAPPING_QUALITY
from evehap.core.library_fit import FIT_FLOOR, MIN_FIT_BASES
from evehap.core.mixed_sites import LOW_DEPTH, MIN_HETEROPLASMY_DEPTH, MIN_MINOR_ALLELE_READS
from evehap.core.reported import (
    BACKED_OFF_MAX_CONFIDENCE,
    COVERAGE_FACTORS,
    HIGH_QUALITY_SCORE,
    LOW_COVERAGE,
    MEDIUM_QUALITY_SCORE,
)
from evehap.core.root_damage import DAMAGE_SHARE
from evehap.errors import InputError
from evehap.formats import GZIPPED_FASTA_SUFFIXES, detect_format
from evehap.inputs import get_adapter
from evehap.output.result import UNKNOWN_COVERAGE_TEXT
from tests.truth.haplotype import haplotype
from tests.truth.writers import haplotype_records, write_vcf

ROOT = Path(__file__).resolve().parent.parent
SKILL_DIR = ROOT / "evehap" / "skill"
CLASSIFY = SKILL_DIR / "commands" / "classify.md"
FIXTURES = ROOT / "tests" / "fixtures"
RCRS = ROOT / "evehap" / "data" / "reference" / "rCRS.fasta"
BAM = FIXTURES / "ERR1341839.chrM.bam"


def format_rows() -> dict[str, list[str]]:
    """Format name -> the cells of its row in classify.md's "Input formats" table."""
    text = CLASSIFY.read_text(encoding="utf-8")
    table = text.split("## Input formats\n", 1)[1].split("\n## ", 1)[0]
    rows = {}
    for line in table.splitlines():
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if line.startswith("|") and cells[0] not in ("Format",) and not cells[0].startswith("-"):
            rows[cells[0]] = cells
    return rows


def listed(cell: str) -> list[str]:
    return re.findall(r"`(\.[^`]+)`", cell)


def refused(notes: str) -> list[str]:
    """Extensions named in a sentence of ``notes`` that says they are refused."""
    sentences = [s for s in re.split(r"(?<=\.)\s", notes) if "refused" in s]
    return [ext for s in sentences for ext in listed(s)]


# ---------------------------------------------------------------- a file per extension


def _bam(path: Path) -> None:
    shutil.copy(BAM, path)
    pysam.index(str(path))


def _cram(path: Path) -> None:
    with pysam.AlignmentFile(str(BAM)) as bam:
        with pysam.AlignmentFile(
            str(path), "wc", template=bam, reference_filename=str(RCRS)
        ) as out:
            for read in bam:
                out.write(read)
    pysam.index(str(path))


def _vcf_gz(path: Path) -> None:
    written = write_vcf(
        path.parent / "made.vcf.gz", ["S1"], haplotype_records(haplotype("rcrs", "H1"))
    )
    shutil.copy(written, path)


def _vcf(path: Path) -> None:
    _vcf_gz(path.parent / "made-for-text.vcf.gz")
    with gzip.open(path.parent / "made-for-text.vcf.gz", "rt") as text:
        path.write_text(text.read())


def _bcf(path: Path) -> None:
    _vcf_gz(path.parent / "made-for-bcf.vcf.gz")
    with pysam.VariantFile(str(path.parent / "made-for-bcf.vcf.gz")) as vcf:
        with pysam.VariantFile(str(path), "wb", header=vcf.header) as out:
            for record in vcf:
                out.write(record)


def _fasta(path: Path) -> None:
    shutil.copy(RCRS, path)


def _gzipped_fasta(path: Path) -> None:
    path.write_bytes(gzip.compress(RCRS.read_bytes()))


def _hsd(path: Path) -> None:
    shutil.copy(FIXTURES / "synthetic_samples.hsd", path)


def _array(path: Path) -> None:
    text = (FIXTURES / "arrays" / "yoruba_23andme.txt").read_text()
    path.write_text(text.replace("\t", ",") if path.suffix == ".csv" else text)


MAKERS: dict[str, Callable[[Path], None]] = {
    ".bam": _bam,
    ".cram": _cram,
    ".vcf": _vcf,
    ".vcf.gz": _vcf_gz,
    ".vcf.bgz": _vcf_gz,
    ".bcf": _bcf,
    ".hsd": _hsd,
    ".txt": _array,
    ".csv": _array,
}


def make(extension: str, directory: Path) -> Path:
    path = directory / f"sample{extension}"
    if extension in MAKERS:
        MAKERS[extension](path)
    elif extension.endswith(".gz"):
        _gzipped_fasta(path)
    else:
        _fasta(path)
    return path


def first_sample_error(path: Path) -> str | None:
    """Why the first sample of ``path`` cannot be read, or None when it is read."""
    fmt = detect_format(str(path))
    if fmt not in ("bam", "vcf", "fasta", "hsd", "microarray"):
        return f"detected as {fmt}"
    try:
        sample = next(iter(get_adapter(fmt).extract_profiles(str(path))))
    except (InputError, ValueError, OSError) as e:
        return str(e)
    error: str | None = sample.error
    return error


EXPECTED_FORMAT = {
    "BAM, CRAM": "bam",
    "VCF": "vcf",
    "FASTA": "fasta",
    "HSD": "hsd",
    "Microarray": "microarray",
}

READ = [(name, ext) for name, cells in format_rows().items() for ext in listed(cells[1])]
REFUSED = [(name, ext) for name, cells in format_rows().items() for ext in refused(cells[2])]


def test_the_table_has_a_row_for_each_format() -> None:
    assert sorted(format_rows()) == sorted(EXPECTED_FORMAT)


@pytest.mark.parametrize("name, extension", READ, ids=[e for _, e in READ])
def test_a_listed_extension_is_read(name: str, extension: str, tmp_path: Path) -> None:
    path = make(extension, tmp_path)
    assert detect_format(str(path)) == EXPECTED_FORMAT[name]
    assert first_sample_error(path) is None


@pytest.mark.parametrize("name, extension", REFUSED, ids=[e for _, e in REFUSED])
def test_an_extension_said_to_be_refused_is_refused(
    name: str, extension: str, tmp_path: Path
) -> None:
    assert first_sample_error(make(extension, tmp_path)) is not None


def test_fasta_lists_every_gzipped_suffix_as_read() -> None:
    """A gzipped or bgzipped FASTA is read (TASKS.md H8): each such suffix is listed,
    so ``test_a_listed_extension_is_read`` reads a file under it."""
    cells = format_rows()["FASTA"]
    assert sorted(set(GZIPPED_FASTA_SUFFIXES) - set(listed(cells[1]))) == []


def test_fasta_refuses_no_gzipped_suffix() -> None:
    cells = format_rows()["FASTA"]
    assert sorted(set(GZIPPED_FASTA_SUFFIXES) & set(refused(cells[2]))) == []


# ---------------------------------------------------------------- depth and coverage of a VCF

DP_VCF = (
    "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    "chrM\t73\t.\tA\tG\t50\tPASS\t.\tGT:DP\t1:4\n"
    "chrM\t263\t.\tA\tG\t50\tPASS\t.\tGT:DP\t1:4\n"
)


def sentences_naming(text: str, word: str) -> list[str]:
    return [s for s in re.split(r"(?<=[.;])\s", " ".join(text.split())) if word in s]


def test_a_vcf_with_dp_has_a_mean_depth(tmp_path: Path) -> None:
    path = tmp_path / "dp.vcf"
    path.write_text(DP_VCF)
    sample = next(iter(get_adapter("vcf").extract_profiles(str(path))))
    assert sample.profile is not None
    assert sample.profile.mean_depth() == 4.0


@pytest.mark.parametrize("doc, word", [("classify.md", "`depth`"), ("info.md", "Mean depth")])
def test_the_docs_give_a_vcf_its_depth(doc: str, word: str) -> None:
    text = (CLASSIFY.parent / doc).read_text(encoding="utf-8")
    about = sentences_naming(text, word)
    assert about
    assert not [s for s in about if "BAM/CRAM only" in s or "for BAM/CRAM" in s]
    assert any("`DP`" in s for s in about)


ALL_SITES_HEADER = (
    "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)


def test_an_all_sites_vcf_has_no_measured_coverage(tmp_path: Path) -> None:
    """Every VCF's coverage is unknown, not only a variant-only one's."""
    rcrs = "".join(RCRS.read_text().splitlines()[1:])
    records = "".join(
        f"chrM\t{p}\t.\t{rcrs[p - 1]}\t.\t50\tPASS\t.\tGT\t0\n" for p in range(1, 16570)
    )
    path = tmp_path / "all.vcf"
    path.write_text(ALL_SITES_HEADER + records)
    sample = next(iter(get_adapter("vcf").extract_profiles(str(path))))
    assert sample.profile is not None
    assert sample.profile.reported_coverage() is None


@pytest.mark.parametrize("doc", ["commands/classify.md", "commands/info.md", "python-api.md"])
def test_the_docs_do_not_limit_unknown_coverage_to_variant_only_vcf(doc: str) -> None:
    text = re.sub(r"`[^`]*`", "", (CLASSIFY.parent.parent / doc).read_text(encoding="utf-8"))
    assert [s for s in sentences_naming(text, "coverage") if "variant-only" in s] == []


@pytest.mark.parametrize(
    "doc",
    [CLASSIFY, SKILL_DIR / "commands" / "info.md", ROOT / "docs" / "outputs.md"],
    ids=lambda p: p.name,
)
def test_the_docs_quote_the_unknown_coverage_label_as_printed(doc: Path) -> None:
    assert UNKNOWN_COVERAGE_TEXT in doc.read_text(encoding="utf-8")


GVCF = (
    "##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
    '##ALT=<ID=NON_REF,Description="Any other allele">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End of the block">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
    "chrM\t1\t.\tG\t<NON_REF>\t.\t.\tEND=8000\tGT:DP\t0/0:30\n"
    "chrM\t8001\t.\tA\t<NON_REF>\t.\t.\tEND=16569\tGT:DP\t0/0:30\n"
)


def test_a_gvcf_of_reference_blocks_is_not_a_vcf_without_called_records(
    tmp_path: Path,
) -> None:
    """The skill advises an all-sites VCF or a gVCF for a sample identical to rCRS
    (NO_CALLED_RECORDS): a gVCF's reference blocks must count as called records."""
    path = tmp_path / "sample.g.vcf"
    path.write_text(GVCF)
    sample = next(iter(get_adapter("vcf").extract_profiles(str(path))))
    assert sample.profile is not None
    assert sample.profile.has_data()
    text = CLASSIFY.read_text(encoding="utf-8")
    assert "gVCF" in text


# ---------------------------------------------------------------- the numbers an agent acts on


def flat(name: str) -> str:
    """A skill file with its line breaks as spaces, so phrases may span lines."""
    return " ".join((SKILL_DIR / name).read_text(encoding="utf-8").split())


def g(value: float) -> str:
    return f"{value:g}"


def pct(share: float) -> str:
    return f"{share * 100:g}%"


def number_phrases() -> list[tuple[str, str, str]]:
    """(id, skill file, phrase built from the code's constants) for each number."""
    (cut1, one), (cut2, f2), (cut3, f3), (_, f4) = COVERAGE_FACTORS
    exit_text = "commands/classify.md"
    phrases = [
        ("MIN_INFORMATIVE_SITES", exit_text, f"fewer than {MIN_INFORMATIVE_SITES} informative"),
        (
            "quality bands",
            exit_text,
            f"`high` at a printed score of {g(HIGH_QUALITY_SCORE)} or more, `medium` at "
            f"{g(MEDIUM_QUALITY_SCORE)} or more",
        ),
        ("capped score", exit_text, f"capped at {g(BACKED_OFF_MAX_CONFIDENCE)}"),
        (
            "COVERAGE_FACTORS",
            exit_text,
            f"scaled by {g(f2)} below {pct(cut1)} coverage, {g(f3)} below {pct(cut2)}, "
            f"{g(f4)} below {pct(cut3)}",
        ),
        ("LOW_COVERAGE", exit_text, f"below {g(LOW_COVERAGE)} brings `LOW_COVERAGE`"),
        ("LOW_DEPTH", exit_text, f"below {LOW_DEPTH} brings `LOW_DEPTH`"),
        (
            "HETEROPLASMY reads",
            exit_text,
            f"at least {MIN_HETEROPLASMY_DEPTH} reads deep with {MIN_MINOR_ALLELE_READS} "
            "minor-allele reads",
        ),
        ("DAMAGE_SHARE", exit_text, f"at least {pct(DAMAGE_SHARE)} of the read sample's"),
        ("SKILL LOW_COVERAGE", "SKILL.md", f"Below {pct(LOW_COVERAGE)} coverage"),
        ("SKILL LOW_DEPTH", "SKILL.md", f"below {LOW_DEPTH}x mean depth"),
        ("SKILL MIN_INFORMATIVE_SITES", "SKILL.md", f"fewer than {MIN_INFORMATIVE_SITES}"),
        ("ANCIENT_EXCESS", "commands/damage.md", f"above {pct(ANCIENT_EXCESS)} with 95%"),
        ("MIN_TERMINAL_BASES", "commands/damage.md", f"enough bases ({MIN_TERMINAL_BASES})"),
        ("MIN_FIT_BASES", "commands/damage.md", f"at least {MIN_FIT_BASES} bases"),
        ("FIT_FLOOR", "commands/damage.md", f"own signal is above {pct(FIT_FLOOR)}"),
        ("damage Q20", "commands/damage.md", f"Q{DAMAGE_MAPPING_QUALITY}"),
        ("classify Q20", exit_text, f"Q{MIN_BASE_QUALITY}"),
        ("DEFAULT_MAX_READS", "commands/damage.md", f"at most {DEFAULT_MAX_READS:,} reads"),
    ]
    assert one == 1.0
    return phrases


@pytest.mark.parametrize(
    "ident, doc, phrase", number_phrases(), ids=[p[0] for p in number_phrases()]
)
def test_a_number_matches_the_code(ident: str, doc: str, phrase: str) -> None:
    assert phrase in flat(doc), f"{doc} should say: {phrase}"


EXIT_CODES = {name: value for name, value in vars(exit_codes).items() if name.startswith("EXIT_")}


@pytest.mark.parametrize("name", sorted(EXIT_CODES))
def test_classify_md_gives_every_exit_code(name: str) -> None:
    text = flat("commands/classify.md").split("Exit codes: ", 1)[1].split(" ## ", 1)[0]
    assert re.search(rf"(?:^|; ){EXIT_CODES[name]} ", text)
