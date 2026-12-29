"""The errors that options of classify, info, damage, download and install-skill cause,
and output paths and inputs that are not files (TASKS.md M7)."""

from __future__ import annotations

from pathlib import Path

from tests.error_triggers.base import BAM, RCRS_TREE, Trigger, _classify, _hsd, _vcf, _write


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


def _reference_unreadable(tmp: Path) -> list[str]:
    reference = _write(tmp / "text-ref.fasta", "hello\n")
    return _classify(_hsd(tmp), "--reference", reference)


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


def _damage_directory(tmp: Path) -> list[str]:
    folder = tmp / "reads-dir"
    folder.mkdir()
    return ["damage", str(folder)]


def _info_directory(tmp: Path) -> list[str]:
    folder = tmp / "inputs-dir"
    folder.mkdir()
    return ["info", str(folder)]


def _info_root_on_input(tmp: Path) -> list[str]:
    return ["info", _hsd(tmp), "--root", "rcrs"]


def _info_reference_with_tree(tmp: Path) -> list[str]:
    return ["info", str(RCRS_TREE), "--reference", "rcrs"]


def _info_bad_input(tmp: Path) -> list[str]:
    return ["info", _write(tmp / "sample.hsd", "s1\t16024 16569\tH\t263G\n")]


def _download_reference(tmp: Path) -> list[str]:
    return ["download", "--outdir", str(tmp), "--category", "reference"]


def _include_filtered_on_hsd(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--include-filtered")


def _download_list_force(tmp: Path) -> list[str]:
    return ["download", "--outdir", str(tmp), "--list", "--force"]


def _download_sha256_alone(tmp: Path) -> list[str]:
    return ["download", "--outdir", str(tmp), "--sha256", "0" * 64]


def _download_version_with_resource(tmp: Path) -> list[str]:
    args = ["--tree-version", "latest", "--resource", "mitoleaf-tree"]
    return ["download", "--outdir", str(tmp), *args]


def _download_bad_version(tmp: Path) -> list[str]:
    return ["download", "--outdir", str(tmp), "--tree-version", "v1"]


def _download_bad_sha256(tmp: Path) -> list[str]:
    args = ["--url", "https://example.org/tree.xml", "--sha256", "abc"]
    return ["download", "--outdir", str(tmp), *args]


def _download_http_url(tmp: Path) -> list[str]:
    return ["download", "--outdir", str(tmp), "--url", "http://example.org/tree.xml"]


def _download_url_without_a_name(tmp: Path) -> list[str]:
    return ["download", "--outdir", str(tmp), "--url", "https://example.org/download"]


def _download_unknown(tmp: Path) -> list[str]:
    return ["download", "--outdir", str(tmp), "--resource", "nope"]


def _skill_symlink(tmp: Path) -> list[str]:
    link = tmp / "skill-link"
    link.symlink_to(tmp)
    return ["install-skill", "--dest", str(link)]


def _skill_under_file(tmp: Path) -> list[str]:
    plain = _write(tmp / "plain-file", "not a directory\n")
    return ["install-skill", "--dest", str(Path(plain) / "sub")]


def _output_loop(tmp: Path) -> list[str]:
    loop = tmp / "loop"
    loop.symlink_to(loop)
    return _classify(_hsd(tmp), "--output", str(loop))


def _json_output_loop(tmp: Path) -> list[str]:
    loop = tmp / "loop.json"
    loop.symlink_to(loop)
    return _classify(_hsd(tmp), "--json-output", str(loop))


def _skill_not_skill(tmp: Path) -> list[str]:
    folder = tmp / "skill-dir"
    folder.mkdir()
    (folder / "mine.txt").write_text("mine")
    return ["install-skill", "--dest", str(folder)]


OPTION_TRIGGERS = [
    Trigger(
        "skill-under-file",
        _skill_under_file,
        1,
        "plain-file",
        None,
        "is not a directory",
        "choose another --dest",
        sites=("skill_install.py:_check_parent",),
    ),
    Trigger(
        "output-loop",
        _output_loop,
        2,
        "loop",
        None,
        "a loop of symbolic links",
        "give another file, or remove the link",
        sites=("output/output_path.py:_write_target",),
    ),
    Trigger(
        "json-output-loop",
        _json_output_loop,
        2,
        "loop.json",
        "'--json-output'",
        "a loop of symbolic links",
        "give another file, or remove the link",
        sites=("output/output_path.py:_write_target",),
    ),
    Trigger(
        "top-n-tsv",
        _top_n_tsv,
        2,
        None,
        None,
        "lists none",
        "--output-format json",
        sites=("cli.py:_checked_options",),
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
        sites=("run.py:_read_options",),
    ),
    Trigger(
        "damage-filter-on-hsd",
        _damage_filter_on_hsd,
        2,
        "sample.hsd",
        None,
        "BAM/CRAM input only",
        "leave --damage-filter out",
        sites=("run.py:_require_reads",),
    ),
    Trigger(
        "min-depth-on-hsd",
        _min_depth_on_hsd,
        2,
        "sample.hsd",
        None,
        "BAM/CRAM input only",
        "leave --min-depth out",
        sites=("run.py:_require_reads",),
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
        sites=("run.py:_check_root",),
    ),
    Trigger(
        "root-with-mitoleaf",
        _root_with_mitoleaf,
        2,
        None,
        None,
        "mitoLeaf is rCRS",
        "leave --root out",
        sites=("run.py:_check_root",),
    ),
    Trigger(
        "reference-not-found",
        _reference_not_found,
        3,
        "missing-ref.fasta",
        None,
        "not found",
        "leave --reference out",
        sites=("run.py:_reference_path",),
    ),
    Trigger(
        "reference-not-rcrs",
        _reference_not_rcrs,
        2,
        "other-ref.fasta",
        None,
        "holds no rCRS",
        "--reference rcrs",
        sites=("reference_fasta.py:rcrs_name", "run.py:_check_reference", "cli.py:_prepared_run"),
    ),
    Trigger(
        "reference-unreadable",
        _reference_unreadable,
        3,
        "text-ref.fasta",
        None,
        "error when opening file",
        "leave --reference out",
        sites=("run.py:_check_reference",),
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
        sites=("cli.py:_info_tree",),
    ),
    Trigger(
        "info-bad-input",
        _info_bad_input,
        1,
        "sample.hsd",
        "'s1'",
        "a range that lost its '-'",
        "16024-16569",
        sites=(
            "adapters/hsd.py:_refuse_lost_dash",
            "cli.py:_first_profile",
            "cli.py:_info_input",
        ),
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
        "include-filtered-on-hsd",
        _include_filtered_on_hsd,
        2,
        "sample.hsd",
        None,
        "no FILTER column",
        "leave --include-filtered out",
        sites=("inputs.py:refuse_include_filtered",),
    ),
    Trigger(
        "download-list-force",
        _download_list_force,
        2,
        None,
        None,
        "would do nothing",
        "Leave --force out",
        sites=("downloads.py:_refuse_ignored",),
    ),
    Trigger(
        "download-sha256-alone",
        _download_sha256_alone,
        2,
        None,
        None,
        "--sha256 goes with --url",
        "give --url",
        sites=("tree_commands.py:tree_request",),
    ),
    Trigger(
        "download-version-with-resource",
        _download_version_with_resource,
        2,
        None,
        None,
        "would do nothing",
        "Leave --resource out",
        sites=("tree_commands.py:_refuse_beside",),
    ),
    Trigger(
        "download-bad-version",
        _download_bad_version,
        2,
        None,
        None,
        "7 to 40 hex digits",
        "--tree-version takes pinned, latest",
        sites=("tree_fetch.py:checked_version",),
    ),
    Trigger(
        "download-bad-sha256",
        _download_bad_sha256,
        2,
        None,
        None,
        "64 hex digits",
        "--sha256 takes",
        sites=("tree_fetch.py:checked_sha256",),
    ),
    Trigger(
        "download-http-url",
        _download_http_url,
        2,
        None,
        None,
        "https URL",
        "https://HOST/PATH",
        sites=("tree_fetch.py:checked_url",),
    ),
    Trigger(
        "download-url-without-a-name",
        _download_url_without_a_name,
        2,
        None,
        None,
        "does not end in a usable file name",
        "give --name NAME",
        sites=("tree_fetch.py:tree_file_name",),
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
