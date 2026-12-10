"""Every error eveHap prints for a user, and the command line that triggers it (TASKS.md M7).

Each trigger builds its input in a temporary directory and returns the ``evehap`` arguments
that fail. ``tests/test_error_guidance.py`` runs each and checks that the message names the
file, the line or record where one exists, what was expected and the option or command
that fixes it, and that the exit code is the one documented. An error that gives no fix
says why in ``no_fix``, so the gaps are listed here. A new error gets a trigger here.
"""

from __future__ import annotations

import gzip
import random
import shutil
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

import pysam

from evehap.core.roots import rcrs_sequence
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
    ``expected`` is the words that say what was expected, or what is wrong.
    ``fix`` is the option, command or action that fixes it; None when the message gives
    none, and then ``no_fix`` says why (a gap the guard makes explicit).
    ``slow`` marks a trigger that takes seconds to fail, kept out of the fast tier.
    ``sites`` are the functions (module:function) where it raises or exits;
    ``tests/test_error_sites.py`` checks that it does, and that every function with an
    error site has a trigger or a reason it has none.
    """

    name: str
    build: Callable[[Path], list[str]]
    exit_code: int
    file: str | None
    record: str | None
    expected: str
    fix: str | None
    no_fix: str | None = None
    slow: bool = False
    sites: tuple[str, ...] = ()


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


def _reference_unreadable(tmp: Path) -> list[str]:
    reference = _write(tmp / "text-ref.fasta", "hello\n")
    return _classify(_hsd(tmp), "--reference", reference)


def _tree_root_unknown(tmp: Path) -> list[str]:
    text = '<phylotree><haplogroup name="A"><details><poly>73G</poly></details></haplogroup>'
    tree = _write(tmp / "small-tree.xml", text + "</phylotree>")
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


def _vcf_ref_not_rcrs(tmp: Path) -> list[str]:
    return _classify(_vcf(tmp, body="chrM\t100\t.\tA\tG\t.\tPASS\t.\tGT\t1\n"))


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


def _one_read_bam(tmp: Path, contig: str, length: int) -> str:
    """An indexed BAM of one read on ``contig`` of ``length`` bases."""
    path = tmp / "reads.bam"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": contig, "LN": length}]}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        read = pysam.AlignedSegment(bam.header)
        read.query_name, read.query_sequence, read.flag = "r1", "ACGT", 0
        read.reference_id, read.reference_start, read.mapping_quality = 0, 10, 60
        read.cigarstring, read.query_qualities = "4M", pysam.qualitystring_to_array("IIII")
        bam.write(read)
    pysam.index(str(path))
    return str(path)


def _bam_no_mtdna(tmp: Path) -> list[str]:
    return _classify(_one_read_bam(tmp, "chr1", 1000))


def _bam_contig_length(tmp: Path) -> list[str]:
    return _classify(_one_read_bam(tmp, "chrM", 16571))


def _damage_no_mtdna(tmp: Path) -> list[str]:
    return ["damage", _one_read_bam(tmp, "chr1", 1000)]


def _bam_stale_index(tmp: Path) -> list[str]:
    copy = tmp / "reads.bam"
    shutil.copy(BAM, copy)
    shutil.copy(FIXTURES / "ERR1341819.chrM.bam.bai", str(copy) + ".bai")
    return _classify(str(copy))


def _bam_garbled_index(tmp: Path) -> list[str]:
    copy = tmp / "reads.bam"
    shutil.copy(BAM, copy)
    Path(str(copy) + ".bai").write_bytes(b"not an index")
    return _classify(str(copy))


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


def _fasta_too_costly(tmp: Path) -> list[str]:
    """Two rCRS genomes end to end with half the bases masked at random: no exact run of
    20 bases to cut the alignment at, and too long to align whole."""
    rng = random.Random(7)
    masked = "".join(b if rng.random() < 0.5 else "N" for b in rcrs_sequence() * 2)
    return _classify(_write(tmp / "sample.fasta", f">s1\n{masked}\n"))


def _fasta_too_long(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.fasta", ">s1\n" + "ACGT" * 2_500_001 + "\n"))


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


def _hsd_unreadable_poly(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.hsd", "s1\t1-16569\tH\t263G\t73XY\t20000A\n"))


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
    Trigger(
        "top-n-tsv",
        _top_n_tsv,
        2,
        None,
        None,
        "lists none",
        "--output-format json",
        sites=("cli.py:classify",),
    ),
    Trigger(
        "output-is-input",
        _output_is_input,
        2,
        "sample.hsd",
        None,
        "would replace the input",
        "Give another file",
        sites=("cli.py:_check_outputs_distinct",),
    ),
    Trigger(
        "outputs-same",
        _outputs_same,
        2,
        "out.json",
        None,
        "the same file",
        "give each its own",
        sites=("cli.py:_check_outputs_distinct",),
    ),
    Trigger(
        "library-type-alone",
        _library_type_alone,
        2,
        None,
        None,
        "sets what --damage-filter drops",
        "give both",
        sites=("cli.py:_read_options",),
    ),
    Trigger(
        "damage-filter-on-hsd",
        _damage_filter_on_hsd,
        2,
        "sample.hsd",
        None,
        "BAM/CRAM input only",
        "leave --damage-filter out",
        sites=("cli.py:_require_reads",),
    ),
    Trigger(
        "min-depth-on-hsd",
        _min_depth_on_hsd,
        2,
        "sample.hsd",
        None,
        "BAM/CRAM input only",
        "leave --min-depth out",
        sites=("cli.py:_require_reads",),
    ),
    Trigger(
        "sample-id-on-bam",
        _sample_id_on_bam,
        2,
        BAM.name,
        None,
        "one sample per file",
        "leave --sample-id out",
        sites=("inputs.py:refuse_sample_id",),
    ),
    Trigger(
        "callable-bed-on-hsd",
        _callable_bed_on_hsd,
        2,
        "sample.hsd",
        None,
        "which positions a VCF's calls cover",
        "leave --callable-bed out",
        sites=("inputs.py:check_callable_bed",),
    ),
    Trigger(
        "callable-bed-bad-line",
        _callable_bed_bad_line,
        2,
        "calls.bed",
        "line 2",
        "(contig, start and end)",
        "leave --callable-bed out",
        sites=("adapters/vcf_coverage.py:_interval", "inputs.py:check_callable_bed"),
    ),
    Trigger(
        "callable-bed-no-mtdna",
        _callable_bed_no_mtdna,
        2,
        "calls.bed",
        None,
        "no interval on the mtDNA",
        "name the mtDNA intervals' contig chrM or MT",
        sites=("adapters/vcf_coverage.py:read_callable_bed", "inputs.py:check_callable_bed"),
    ),
    Trigger(
        "method-traversal",
        _method_traversal,
        2,
        None,
        None,
        "was removed in 1.0.0",
        "kulczynski is the only method",
        sites=("core/classifier.py:check_method", "cli.py:_validate_method"),
    ),
    Trigger(
        "output-dir-missing",
        _output_dir_missing,
        2,
        "no-such-dir",
        None,
        "is not an existing directory",
        "mkdir",
        sites=("output/output_path.py:check_output_path",),
    ),
    Trigger(
        "output-dash",
        _output_dash,
        2,
        None,
        None,
        "a file named -",
        "leave -o out",
        sites=("output/output_path.py:check_output_path",),
    ),
    Trigger(
        "root-without-tree",
        _root_without_tree,
        2,
        None,
        None,
        "the root of a --tree file",
        "leave --root out",
        sites=("cli.py:_check_root",),
    ),
    Trigger(
        "root-with-mitoleaf",
        _root_with_mitoleaf,
        2,
        None,
        None,
        "mitoLeaf is rCRS",
        "leave --root out",
        sites=("cli.py:_check_root",),
    ),
    Trigger(
        "reference-not-found",
        _reference_not_found,
        3,
        "missing-ref.fasta",
        None,
        "not found",
        "leave --reference out",
        sites=("cli.py:_reference_path",),
    ),
    Trigger(
        "reference-not-rcrs",
        _reference_not_rcrs,
        2,
        "other-ref.fasta",
        None,
        "holds no rCRS",
        "--reference rcrs",
        sites=("reference_fasta.py:rcrs_name", "cli.py:_check_reference"),
    ),
    Trigger(
        "reference-unreadable",
        _reference_unreadable,
        3,
        "text-ref.fasta",
        None,
        "error when opening file",
        "leave --reference out",
        sites=("cli.py:_check_reference",),
    ),
    Trigger(
        "directory-input",
        _directory_input,
        1,
        "inputs-dir",
        None,
        "is a directory, not an input file",
        "give the files in it",
        sites=("cli.py:_write_results",),
    ),
    Trigger(
        "unknown-format",
        _unknown_format,
        1,
        "notes.txt",
        None,
        "cannot tell its format",
        "--format",
        sites=("cli.py:_write_results",),
    ),
    Trigger(
        "sam-input",
        _sam_input,
        1,
        "reads.sam",
        None,
        "cannot be indexed",
        "samtools index",
        sites=("inputs.py:get_adapter", "cli.py:_write_results"),
    ),
    Trigger(
        "info-directory",
        _info_directory,
        1,
        "inputs-dir",
        None,
        "is a directory, not an input file",
        "give the files in it",
        sites=("cli.py:info",),
    ),
    Trigger(
        "info-root-on-input",
        _info_root_on_input,
        2,
        None,
        None,
        "the root of a PhyloTree XML tree",
        "leave --root out",
        sites=("cli.py:info",),
    ),
    Trigger(
        "info-reference-with-tree",
        _info_reference_with_tree,
        2,
        None,
        None,
        "a tree is read without one",
        "leave --reference out",
        sites=("cli.py:info",),
    ),
    Trigger(
        "info-bad-input",
        _info_bad_input,
        1,
        "sample.hsd",
        "'s1'",
        "a range that lost its '-'",
        "16024-16569",
        sites=("adapters/hsd.py:_refuse_lost_dash", "cli.py:_first_profile", "cli.py:info"),
    ),
    Trigger(
        "damage-directory",
        _damage_directory,
        1,
        "reads-dir",
        None,
        "is a directory, not an input file",
        "give the files in it",
        sites=("cli.py:damage",),
    ),
    Trigger(
        "download-reference",
        _download_reference,
        2,
        None,
        None,
        "bundled with eveHap",
        "drop --category",
        sites=("downloads.py:_refuse_references",),
    ),
    Trigger(
        "download-unknown",
        _download_unknown,
        1,
        None,
        None,
        "Unknown resources",
        "--list",
        sites=("downloads.py:_chosen_resources",),
    ),
    Trigger(
        "skill-symlink",
        _skill_symlink,
        1,
        "skill-link",
        None,
        "is a symbolic link",
        "--dest",
        sites=("skill_install.py:install_skill",),
    ),
    Trigger(
        "skill-not-skill",
        _skill_not_skill,
        1,
        "skill-dir",
        None,
        "not an eveHap skill",
        "--dest",
        sites=("skill_install.py:_check_target", "skill_install.py:install_skill"),
    ),
]

#: Trees: --tree, --tree-type and a tree file that cannot be read
TREE_TRIGGERS = [
    Trigger(
        "mitoleaf-without-tree",
        _mitoleaf_without_tree,
        2,
        None,
        None,
        "needs --tree PATH",
        "evehap download",
        sites=("cli.py:_tree_path",),
    ),
    Trigger(
        "tree-not-found",
        _tree_not_found,
        3,
        "missing-tree.xml",
        None,
        "Tree file not found",
        "leave --tree out",
        sites=("cli.py:_tree_path",),
    ),
    Trigger(
        "mitoleaf-with-xml",
        _mitoleaf_with_xml,
        2,
        "tree-rcrs.xml",
        None,
        "reads a mitoLeaf JSON tree",
        "--tree-type rcrs",
        sites=("cli.py:_tree_type_for",),
    ),
    Trigger(
        "rcrs-with-json",
        _rcrs_with_json,
        2,
        "leaf-tree.json",
        None,
        "reads a PhyloTree XML tree",
        "--tree-type mitoleaf",
        sites=("cli.py:_tree_type_for",),
    ),
    Trigger(
        "tree-without-haplogroups",
        _tree_without_haplogroups,
        3,
        "empty-tree.xml",
        None,
        "no haplogroup defines a mutation",
        "leave --tree out",
        sites=("core/phylotree.py:Phylotree.require_polys", "cli.py:_load_phylotree"),
    ),
    Trigger(
        "tree-not-xml",
        _tree_not_xml,
        3,
        "bad-tree.xml",
        None,
        "Failed to parse tree XML",
        "leave --tree out",
        sites=("core/phylotree.py:Phylotree.load_xml", "cli.py:_load_phylotree"),
    ),
    Trigger(
        "tree-bad-json",
        _tree_bad_json,
        3,
        "bad-tree.json",
        None,
        "not an object",
        "evehap download",
        sites=("core/mitoleaf_json.py:tree_from_bytes", "cli.py:_load_phylotree"),
    ),
    Trigger(
        "info-bad-tree",
        _info_bad_tree,
        1,
        "bad-tree.xml",
        None,
        "a tree must be a PhyloTree XML file",
        "give a PhyloTree XML or mitoLeaf JSON tree file",
        sites=("core/phylotree.py:Phylotree.load_xml", "cli.py:info"),
    ),
    Trigger(
        "tree-root-unknown",
        _tree_root_unknown,
        3,
        "small-tree.xml",
        None,
        "cannot tell whether the tree is rooted at rCRS or RSRS",
        "pass --root rcrs or --root rsrs",
        sites=("core/roots.py:choose_root", "cli.py:_load_phylotree"),
    ),
]

VCF_TRIGGERS = [
    Trigger(
        "vcf-not-vcf",
        _vcf_not_vcf,
        1,
        "broken.vcf",
        None,
        "not a VCF or BCF file",
        "bcftools view",
        sites=("adapters/vcf.py:_open_vcf", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-no-mtdna",
        _vcf_no_mtdna,
        1,
        "sample.vcf",
        None,
        "no mtDNA contig",
        "Call the variants against rCRS",
        sites=("adapters/vcf.py:VCFAdapter._mtdna_records", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-contig-length",
        _vcf_contig_length,
        1,
        "sample.vcf",
        None,
        "not 16569",
        "lift them over",
        sites=("adapters/vcf.py:_check_contig_length", "cli.py:_write_results"),
    ),
    Trigger(
        "vcf-bad-record",
        _vcf_bad_record,
        1,
        "sample.vcf",
        "line 6",
        "is not a whole number",
        "bcftools view $TMP/sample.vcf > /dev/null",
        sites=("adapters/vcf.py:_open_vcf", "cli.py:_write_results"),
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
        sites=("adapters/vcf.py:_open_vcf", "cli.py:_write_results"),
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
        sites=("adapters/vcf.py:VCFAdapter._read_records", "cli.py:_write_results"),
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

BAM_TRIGGERS = [
    Trigger(
        "bam-no-index",
        _bam_no_index,
        1,
        "reads.bam",
        None,
        "has no index",
        "; index it with",
        sites=("adapters/bam.py:_count_coverage", "cli.py:_write_results"),
    ),
    Trigger(
        "bam-garbled-index",
        _bam_garbled_index,
        1,
        "reads.bam",
        None,
        "its index cannot be read",
        "make the index again with samtools index",
        sites=("adapters/bam.py:_count_coverage", "cli.py:_write_results"),
    ),
    Trigger(
        "bam-stale-index",
        _bam_stale_index,
        1,
        "reads.bam",
        None,
        "damaged or cut short after",
        "make the index again with samtools index",
        sites=(
            "adapters/bam.py:_count_coverage",
            "adapters/alignments.py:_bam_read_errors",
            "cli.py:_write_results",
        ),
    ),
    Trigger(
        "bam-contig-length",
        _bam_contig_length,
        1,
        "reads.bam",
        None,
        "is 16571 bp, not 16569",
        "Realign to rCRS",
        sites=("adapters/alignments.py:check_rcrs_contig", "cli.py:_write_results"),
    ),
    Trigger(
        "damage-no-mtdna",
        _damage_no_mtdna,
        1,
        "reads.bam",
        None,
        "no mtDNA contig",
        "align the reads to rCRS",
        sites=("core/damage.py:count_reads", "cli.py:damage"),
    ),
    Trigger(
        "bam-no-mtdna",
        _bam_no_mtdna,
        1,
        "reads.bam",
        None,
        "no mtDNA contig",
        "align the reads to rCRS",
        sites=("adapters/bam.py:BAMAdapter.extract_profile", "cli.py:_write_results"),
    ),
    Trigger(
        "bam-not-bam",
        _bam_not_bam,
        1,
        "reads.bam",
        None,
        "not a BAM or CRAM alignment file",
        "give a BAM or CRAM file",
        sites=("adapters/alignments.py:_probe", "cli.py:_write_results"),
    ),
    Trigger(
        "bam-truncated",
        _bam_truncated,
        1,
        "reads.bam",
        None,
        "no end-of-file marker",
        "; copy or make the file again",
        sites=("adapters/alignments.py:_probe", "cli.py:_write_results"),
    ),
    Trigger(
        "damage-not-bam",
        _damage_not_bam,
        1,
        "reads.bam",
        None,
        "not a BAM or CRAM alignment file",
        "give a BAM or CRAM file",
        sites=("adapters/alignments.py:_probe", "cli.py:damage"),
    ),
]

FASTA_TRIGGERS = [
    Trigger(
        "fasta-empty",
        _fasta_empty,
        1,
        "sample.fasta",
        None,
        "starts with a '>' line",
        "add a '>' line naming the sample before each sequence",
        sites=("adapters/samples.py:select_samples", "cli.py:_write_results"),
    ),
    Trigger(
        "fasta-not-utf8",
        _fasta_not_utf8,
        1,
        "sample.fasta",
        "line 3",
        "is not UTF-8 text",
        "save the file as plain ASCII or UTF-8 text",
        sites=("cli.py:_write_results",),
    ),
    Trigger(
        "fasta-not-mtdna",
        _fasta_not_mtdna,
        1,
        "sample.fasta",
        "'s1'",
        "does not look like human mtDNA",
        "check that the record is human mtDNA, or give the other sequences as a separate file",
        sites=("adapters/fasta_placement.py:_judged_reverse", "cli.py:_write_results"),
    ),
    Trigger(
        "fasta-too-costly",
        _fasta_too_costly,
        1,
        "sample.fasta",
        "'s1'",
        "too costly to align",
        "give a VCF of the calls instead, or a shorter sequence",
        slow=True,
        sites=("adapters/fasta_alignment.py:_check_pieces", "cli.py:_write_results"),
    ),
    Trigger(
        "fasta-too-long",
        _fasta_too_long,
        1,
        "sample.fasta",
        "'s1'",
        "it is not an mtDNA sequence",
        "give the mtDNA sequence alone",
        sites=("cli.py:_write_results",),
    ),
    Trigger(
        "fasta-bad-gzip",
        _fasta_bad_gzip,
        1,
        "sample.fasta.gz",
        None,
        "ends early",
        "gzip -t",
        sites=("adapters/fasta_reading.py:_records", "cli.py:_write_results"),
    ),
    Trigger(
        "fasta-sample-not-found",
        _fasta_sample_not_found,
        1,
        "sample.fasta",
        "'NOPE'",
        "not found in",
        "; give one of them to --sample-id",
        sites=("adapters/samples.py:select_samples", "cli.py:_write_results"),
    ),
]

HSD_TRIGGERS = [
    Trigger(
        "hsd-bad-range",
        _hsd_bad_range,
        1,
        "sample.hsd",
        "'s1'",
        "is not a position or START-END",
        "16024-16569;1-576",
        sites=("adapters/hsd.py:parse_range", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-range-outside",
        _hsd_range_outside,
        1,
        "sample.hsd",
        "'s1'",
        "is outside 1-16569",
        "give positions within 1-16569",
        sites=("adapters/hsd.py:parse_range", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-lost-dash",
        _hsd_lost_dash,
        1,
        "sample.hsd",
        "'s1'",
        "a range that lost its '-'",
        "write 16024-16569",
        sites=("adapters/hsd.py:_refuse_lost_dash", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-no-range-column",
        _hsd_no_range_column,
        1,
        "sample.hsd",
        "'s1'",
        "no tab-separated range column",
        "separate the id and the range with a tab",
        sites=("adapters/hsd.py:HSDAdapter._profile", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-no-samples",
        _hsd_no_samples,
        1,
        "sample.hsd",
        None,
        "each sample is a line",
        "add a line for each sample",
        sites=("adapters/samples.py:select_samples", "cli.py:_write_results"),
    ),
    Trigger(
        "hsd-duplicate-id",
        _hsd_duplicate_id,
        1,
        "sample.hsd",
        "'s1'",
        "appears 2 times",
        "give each sample its own id",
        sites=("cli.py:_write_results",),
    ),
    Trigger(
        "hsd-unreadable-poly",
        _hsd_unreadable_poly,
        0,
        "sample.hsd",
        "'s1'",
        "skipped HSD polymorphisms that cannot be read or lie outside 1-16569: '73XY', '20000A'",
        "write each as 16519C, 315.1C or 8281-8289d",
        sites=("adapters/hsd.py:parse_polymorphism",),
    ),
    Trigger(
        "hsd-bad-deletion",
        _hsd_bad_deletion,
        1,
        "sample.hsd",
        "'s1'",
        "ends before it starts",
        "8281-8289d",
        sites=("adapters/hsd.py:deleted_positions", "cli.py:_write_results"),
    ),
]

ARRAY_TRIGGERS = [
    Trigger(
        "array-no-mtdna",
        _array_no_mtdna,
        1,
        "genome.txt",
        None,
        "no mtDNA rows",
        "check the export includes the MT rows (some exports leave them out)",
        sites=("adapters/microarray.py:MicroarrayAdapter._read", "cli.py:_write_results"),
    ),
    Trigger(
        "array-not-export",
        _array_not_export,
        1,
        "genome.txt",
        None,
        "not a 23andMe or AncestryDNA export",
        "give the file's own format with --format, or leave --format out",
        sites=("adapters/microarray.py:MicroarrayAdapter._read", "cli.py:_write_results"),
    ),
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
