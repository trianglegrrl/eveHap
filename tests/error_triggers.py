"""Every error eveHap prints for a user, and the command line that triggers it (TASKS.md M7).

Each trigger builds its input in a temporary directory and returns the ``evehap`` arguments
that fail. ``tests/test_error_guidance.py`` runs each and checks that the message names the
file, the line or record where one exists, and the option or command that fixes it, and
that the exit code is the one documented. A new error gets a trigger here.
"""

from __future__ import annotations

import gzip
import shutil
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import pysam

from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

FIXTURES = Path(__file__).parent / "fixtures"
BAM = FIXTURES / "ERR1341839.chrM.bam"
RCRS_TREE = Path(__file__).parent.parent / "evehap" / "data" / "phylotree" / "tree-rcrs.xml"

VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chrM,length=16569>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
)
VCF_COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"


@dataclass(frozen=True)
class Trigger:
    """One error: how to cause it, and what its message must name.

    ``file`` is the file the message names; None when the error is about options alone.
    ``record`` is the line, record or sample; None when the error is about the whole file.
    ``fix`` is the option, command or action that fixes it.
    """

    name: str
    build: Callable[[Path], list[str]]
    exit_code: int
    file: str | None
    record: str | None
    fix: str


def _write(path: Path, text: str) -> str:
    path.write_text(text)
    return str(path)


def _hsd(tmp: Path) -> str:
    return str(write_hsd(tmp / "sample.hsd", [("s1", haplotype("rcrs", "H1"))]))


def _vcf(tmp: Path, body: str = "chrM\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n", head: str = "") -> str:
    text = VCF_HEADER + head + VCF_COLUMNS + "\tS1\n" + body
    return _write(tmp / "sample.vcf", text)


def _fasta(tmp: Path) -> str:
    return _write(tmp / "sample.fasta", ">s1\n" + "ACGT" * 100 + "\n")


def _classify(*args: str) -> list[str]:
    return ["classify", "-q", *args]


# --- Command-line options -------------------------------------------------------------


def _top_n_tsv(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--top-n", "3")


def _output_is_input(tmp: Path) -> list[str]:
    hsd = _hsd(tmp)
    return _classify(hsd, "--output", hsd)


def _outputs_same(tmp: Path) -> list[str]:
    out = str(tmp / "out.json")
    return _classify(_hsd(tmp), "--output", out, "--json-output", out)


def _library_type_alone(tmp: Path) -> list[str]:
    return _classify(str(BAM), "--library-type", "single-stranded")


def _damage_filter_on_hsd(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--damage-filter")


def _min_depth_on_hsd(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--min-depth", "3")


def _mitoleaf_without_tree(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--tree-type", "mitoleaf")


def _tree_not_found(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--tree", str(tmp / "missing-tree.xml"))


def _root_without_tree(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--root", "rcrs")


def _root_with_mitoleaf(tmp: Path) -> list[str]:
    tree = _write(tmp / "leaf-tree.json", "{}")
    return _classify(_hsd(tmp), "--tree", tree, "--root", "rcrs")


def _reference_not_found(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--reference", str(tmp / "missing-ref.fasta"))


def _reference_not_rcrs(tmp: Path) -> list[str]:
    reference = _write(tmp / "other-ref.fasta", ">chr1\n" + "ACGT" * 100 + "\n")
    return _classify(_hsd(tmp), "--reference", reference)


def _mitoleaf_with_xml(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--tree-type", "mitoleaf", "--tree", str(RCRS_TREE))


def _rcrs_with_json(tmp: Path) -> list[str]:
    tree = _write(tmp / "leaf-tree.json", "{}")
    return _classify(_hsd(tmp), "--tree-type", "rcrs", "--tree", tree)


def _tree_without_haplogroups(tmp: Path) -> list[str]:
    tree = _write(tmp / "empty-tree.xml", "<phylotree></phylotree>")
    return _classify(_hsd(tmp), "--tree", tree, "--root", "rcrs")


def _tree_not_xml(tmp: Path) -> list[str]:
    tree = _write(tmp / "bad-tree.xml", "not a tree")
    return _classify(_hsd(tmp), "--tree", tree)


def _tree_bad_json(tmp: Path) -> list[str]:
    tree = _write(tmp / "bad-tree.json", "[1, 2]")
    return _classify(_hsd(tmp), "--tree", tree)


def _sample_id_on_bam(tmp: Path) -> list[str]:
    return _classify(str(BAM), "--sample-id", "x")


def _callable_bed_on_hsd(tmp: Path) -> list[str]:
    bed = _write(tmp / "calls.bed", "chrM\t0\t16569\n")
    return _classify(_hsd(tmp), "--callable-bed", bed)


def _callable_bed_bad_line(tmp: Path) -> list[str]:
    bed = _write(tmp / "calls.bed", "chrM\t0\t100\nchrM\tx\n")
    return _classify(_vcf(tmp), "--callable-bed", bed)


def _callable_bed_no_mtdna(tmp: Path) -> list[str]:
    bed = _write(tmp / "calls.bed", "chr1\t0\t100\n")
    return _classify(_vcf(tmp), "--callable-bed", bed)


def _method_traversal(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--method", "traversal")


def _output_dir_missing(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--output", str(tmp / "no-such-dir" / "out.tsv"))


def _output_dash(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--output", "-")


def _directory_input(tmp: Path) -> list[str]:
    folder = tmp / "inputs-dir"
    folder.mkdir()
    return _classify(str(folder))


def _unknown_format(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "notes.txt", "nothing to read here\n"))


def _sam_input(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "reads.sam", "@HD\tVN:1.6\n"))


# --- VCF -------------------------------------------------------------------------------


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


def _vcf_bad_end(tmp: Path) -> list[str]:
    head = '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    body = (
        "chrM\t1\t.\tG\t<NON_REF>\t.\tPASS\tEND=50\tGT\t0\n"
        "chrM\t100\t.\tG\t<NON_REF>\t.\tPASS\tEND=60\tGT\t0\n"
    )
    return _classify(_vcf(tmp, body=body, head=head))


def _vcf_rsrs_contig(tmp: Path) -> list[str]:
    text = VCF_HEADER.replace("chrM", "RSRS") + VCF_COLUMNS + "\tS1\n"
    text += "RSRS\t73\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"
    return _classify(_write(tmp / "sample.vcf", text))


# --- BAM/CRAM ----------------------------------------------------------------------------


def _bam_no_index(tmp: Path) -> list[str]:
    copy = tmp / "reads.bam"
    shutil.copy(BAM, copy)
    return _classify(str(copy))


def _bam_not_bam(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "reads.bam", "not a bam\n"))


def _bam_truncated(tmp: Path) -> list[str]:
    copy = tmp / "reads.bam"
    copy.write_bytes(BAM.read_bytes()[:-28])
    shutil.copy(str(BAM) + ".bai", str(copy) + ".bai")
    return _classify(str(copy))


def _bam_no_mtdna(tmp: Path) -> list[str]:
    path = tmp / "reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        read = pysam.AlignedSegment(bam.header)
        read.query_name, read.query_sequence, read.flag = "r1", "ACGT", 0
        read.reference_id, read.reference_start, read.mapping_quality = 0, 10, 60
        read.cigarstring, read.query_qualities = "4M", pysam.qualitystring_to_array("IIII")
        bam.write(read)
    pysam.index(str(path))
    return _classify(str(path))


def _damage_not_bam(tmp: Path) -> list[str]:
    return ["damage", _write(tmp / "reads.bam", "not a bam\n")]


def _damage_directory(tmp: Path) -> list[str]:
    folder = tmp / "reads-dir"
    folder.mkdir()
    return ["damage", str(folder)]


# --- FASTA -------------------------------------------------------------------------------


def _fasta_empty(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.fasta", "ACGT\n"), "--format", "fasta")


def _fasta_not_utf8(tmp: Path) -> list[str]:
    path = tmp / "sample.fasta"
    path.write_bytes(b">s1\nACGT\nAC\xffGT\n")
    return _classify(str(path))


def _fasta_not_mtdna(tmp: Path) -> list[str]:
    return _classify(_fasta(tmp))


def _fasta_bad_gzip(tmp: Path) -> list[str]:
    path = tmp / "sample.fasta.gz"
    path.write_bytes(gzip.compress(b">s1\n" + b"ACGT" * 1000)[:-10])
    return _classify(str(path))


def _fasta_sample_not_found(tmp: Path) -> list[str]:
    return _classify(_fasta(tmp), "--sample-id", "NOPE")


# --- HSD ---------------------------------------------------------------------------------


def _hsd_bad_range(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t1-x\tH\t263G\n"))


def _hsd_range_outside(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t1-20000\tH\t263G\n"))


def _hsd_lost_dash(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t16024 16569\tH\t263G\n"))


def _hsd_no_range_column(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\n"))


def _hsd_no_samples(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "# only a comment\n"))


def _hsd_duplicate_id(tmp: Path) -> list[str]:
    text = "s1\t1-16569\tH\t263G\ns1\t1-16569\tH\t263G\n"
    return _classify(_write(tmp / "sample.hsd", text))


def _hsd_bad_deletion(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t1-16569\tH\t8289-8281d\n"))


# --- Microarray --------------------------------------------------------------------------


def _array_no_mtdna(tmp: Path) -> list[str]:
    text = "# This data file generated by 23andMe\nrs1\t1\t100\tAA\n"
    return _classify(_write(tmp / "genome.txt", text), "--format", "microarray")


def _array_not_export(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "genome.txt", "a,b\n"), "--format", "microarray")


# --- info ----------------------------------------------------------------------------------


def _info_directory(tmp: Path) -> list[str]:
    folder = tmp / "inputs-dir"
    folder.mkdir()
    return ["info", str(folder)]


def _info_root_on_input(tmp: Path) -> list[str]:
    return ["info", _hsd(tmp), "--root", "rcrs"]


def _info_reference_with_tree(tmp: Path) -> list[str]:
    return ["info", str(RCRS_TREE), "--reference", "rcrs"]


def _info_bad_tree(tmp: Path) -> list[str]:
    return ["info", _write(tmp / "bad-tree.xml", "not a tree")]


def _info_bad_input(tmp: Path) -> list[str]:
    return ["info", _write(tmp / "sample.hsd", "s1\t16024 16569\tH\t263G\n")]


# --- download and install-skill -------------------------------------------------------------


def _download_reference(tmp: Path) -> list[str]:
    return ["download", "--outdir", str(tmp), "--category", "reference"]


def _download_unknown(tmp: Path) -> list[str]:
    return ["download", "--outdir", str(tmp), "--resource", "nope"]


def _skill_symlink(tmp: Path) -> list[str]:
    link = tmp / "skill-link"
    link.symlink_to(tmp)
    return ["install-skill", "--dest", str(link)]


def _skill_not_skill(tmp: Path) -> list[str]:
    folder = tmp / "skill-dir"
    folder.mkdir()
    (folder / "mine.txt").write_text("mine")
    return ["install-skill", "--dest", str(folder)]


#: Options of classify and info, output paths, and inputs that are not files
OPTION_TRIGGERS = [
    Trigger("top-n-tsv", _top_n_tsv, 2, None, None, "--output-format json"),
    Trigger("output-is-input", _output_is_input, 2, "sample.hsd", None, "--output"),
    Trigger("outputs-same", _outputs_same, 2, "out.json", None, "give each its own"),
    Trigger("library-type-alone", _library_type_alone, 2, None, None, "--damage-filter"),
    Trigger("damage-filter-on-hsd", _damage_filter_on_hsd, 2, "sample.hsd", None, "leave --damage"),
    Trigger("min-depth-on-hsd", _min_depth_on_hsd, 2, "sample.hsd", None, "leave --min-depth"),
    Trigger("sample-id-on-bam", _sample_id_on_bam, 2, BAM.name, None, "leave --sample-id out"),
    Trigger(
        "callable-bed-on-hsd", _callable_bed_on_hsd, 2, "sample.hsd", None, "leave --callable-bed"
    ),
    Trigger("callable-bed-bad-line", _callable_bed_bad_line, 2, "calls.bed", "line 2", "BED"),
    Trigger(
        "callable-bed-no-mtdna",
        _callable_bed_no_mtdna,
        2,
        "calls.bed",
        None,
        "leave --callable-bed out",
    ),
    Trigger("method-traversal", _method_traversal, 2, None, None, "kulczynski"),
    Trigger("output-dir-missing", _output_dir_missing, 2, "no-such-dir", None, "mkdir"),
    Trigger("output-dash", _output_dash, 2, None, None, "leave -o out"),
    Trigger("root-without-tree", _root_without_tree, 2, None, None, "leave --root out"),
    Trigger("root-with-mitoleaf", _root_with_mitoleaf, 2, None, None, "leave --root out"),
    Trigger(
        "reference-not-found",
        _reference_not_found,
        3,
        "missing-ref.fasta",
        None,
        "leave --reference out",
    ),
    Trigger(
        "reference-not-rcrs", _reference_not_rcrs, 2, "other-ref.fasta", None, "--reference rcrs"
    ),
    Trigger("directory-input", _directory_input, 1, "inputs-dir", None, "give the files in it"),
    Trigger("unknown-format", _unknown_format, 1, "notes.txt", None, "--format"),
    Trigger("sam-input", _sam_input, 1, "reads.sam", None, "samtools index"),
    Trigger("info-directory", _info_directory, 1, "inputs-dir", None, "give the files in it"),
    Trigger("info-root-on-input", _info_root_on_input, 2, None, None, "leave --root out"),
    Trigger(
        "info-reference-with-tree",
        _info_reference_with_tree,
        2,
        None,
        None,
        "leave --reference out",
    ),
    Trigger("info-bad-input", _info_bad_input, 1, "sample.hsd", "'s1'", "16024-16569"),
    Trigger("damage-directory", _damage_directory, 1, "reads-dir", None, "give the files in it"),
    Trigger("download-reference", _download_reference, 2, None, None, "drop --category"),
    Trigger("download-unknown", _download_unknown, 1, None, None, "--list"),
    Trigger("skill-symlink", _skill_symlink, 1, "skill-link", None, "--dest"),
    Trigger("skill-not-skill", _skill_not_skill, 1, "skill-dir", None, "--dest"),
]

#: Trees: --tree, --tree-type and a tree file that cannot be read
TREE_TRIGGERS = [
    Trigger("mitoleaf-without-tree", _mitoleaf_without_tree, 2, None, None, "evehap download"),
    Trigger("tree-not-found", _tree_not_found, 3, "missing-tree.xml", None, "leave --tree out"),
    Trigger("mitoleaf-with-xml", _mitoleaf_with_xml, 2, "tree-rcrs.xml", None, "--tree-type rcrs"),
    Trigger("rcrs-with-json", _rcrs_with_json, 2, "leaf-tree.json", None, "--tree-type mitoleaf"),
    Trigger(
        "tree-without-haplogroups",
        _tree_without_haplogroups,
        3,
        "empty-tree.xml",
        None,
        "leave --tree out",
    ),
    Trigger("tree-not-xml", _tree_not_xml, 3, "bad-tree.xml", None, "leave --tree out"),
    Trigger("tree-bad-json", _tree_bad_json, 3, "bad-tree.json", None, "evehap download"),
    Trigger("info-bad-tree", _info_bad_tree, 1, "bad-tree.xml", None, "PhyloTree XML"),
]

VCF_TRIGGERS = [
    Trigger("vcf-not-vcf", _vcf_not_vcf, 1, "broken.vcf", None, "bcftools view"),
    Trigger("vcf-no-mtdna", _vcf_no_mtdna, 1, "sample.vcf", None, "Call the variants against rCRS"),
    Trigger("vcf-contig-length", _vcf_contig_length, 1, "sample.vcf", None, "lift"),
    Trigger("vcf-bad-record", _vcf_bad_record, 1, "sample.vcf", "line 6", "bcftools view"),
    Trigger(
        "vcf-sample-not-found", _vcf_sample_not_found, 1, "sample.vcf", "'NOPE'", "--sample-id"
    ),
    Trigger("vcf-no-samples", _vcf_no_samples, 1, "sample.vcf", None, "after FORMAT"),
    Trigger("vcf-duplicate-sample", _vcf_duplicate_sample, 1, "sample.vcf", "'S1'", "rename"),
    Trigger("vcf-bad-end", _vcf_bad_end, 1, "sample.vcf", "chrM:100", "END"),
    Trigger("vcf-rsrs-contig", _vcf_rsrs_contig, 1, "sample.vcf", None, "--tree-type rsrs"),
]

BAM_TRIGGERS = [
    Trigger("bam-no-index", _bam_no_index, 1, "reads.bam", None, "samtools index"),
    Trigger("bam-no-mtdna", _bam_no_mtdna, 1, "reads.bam", None, "align the reads to rCRS"),
    Trigger("bam-not-bam", _bam_not_bam, 1, "reads.bam", None, "samtools quickcheck"),
    Trigger("bam-truncated", _bam_truncated, 1, "reads.bam", None, "samtools quickcheck"),
    Trigger("damage-not-bam", _damage_not_bam, 1, "reads.bam", None, "samtools quickcheck"),
]

FASTA_TRIGGERS = [
    Trigger("fasta-empty", _fasta_empty, 1, "sample.fasta", None, ">"),
    Trigger("fasta-not-utf8", _fasta_not_utf8, 1, "sample.fasta", "line 3", "UTF-8"),
    Trigger("fasta-not-mtdna", _fasta_not_mtdna, 1, "sample.fasta", "'s1'", "human mtDNA"),
    Trigger("fasta-bad-gzip", _fasta_bad_gzip, 1, "sample.fasta.gz", None, "gzip -t"),
    Trigger(
        "fasta-sample-not-found",
        _fasta_sample_not_found,
        1,
        "sample.fasta",
        "'NOPE'",
        "--sample-id",
    ),
]

HSD_TRIGGERS = [
    Trigger("hsd-bad-range", _hsd_bad_range, 1, "sample.hsd", "'s1'", "16024-16569"),
    Trigger("hsd-range-outside", _hsd_range_outside, 1, "sample.hsd", "'s1'", "1-16569"),
    Trigger("hsd-lost-dash", _hsd_lost_dash, 1, "sample.hsd", "'s1'", "16024-16569"),
    Trigger("hsd-no-range-column", _hsd_no_range_column, 1, "sample.hsd", "'s1'", "tab"),
    Trigger("hsd-no-samples", _hsd_no_samples, 1, "sample.hsd", None, "tab"),
    Trigger("hsd-duplicate-id", _hsd_duplicate_id, 1, "sample.hsd", "'s1'", "unique"),
    Trigger("hsd-bad-deletion", _hsd_bad_deletion, 1, "sample.hsd", "'s1'", "8281-8289d"),
]

ARRAY_TRIGGERS = [
    Trigger("array-no-mtdna", _array_no_mtdna, 1, "genome.txt", None, "MT"),
    Trigger("array-not-export", _array_not_export, 1, "genome.txt", None, "--format"),
]

TRIGGERS = (
    OPTION_TRIGGERS
    + TREE_TRIGGERS
    + VCF_TRIGGERS
    + BAM_TRIGGERS
    + FASTA_TRIGGERS
    + HSD_TRIGGERS
    + ARRAY_TRIGGERS
)
