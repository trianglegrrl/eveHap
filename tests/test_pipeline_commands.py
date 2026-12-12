"""The pipelines' eveHap commands read every input as a path: an input staged
as ``-x.bam`` was read as an option. Each command ends ``-- INPUT``, and the command
built that way runs."""

from __future__ import annotations

import ast
import contextlib
import io
import re
import shlex
import shutil
import subprocess
import sys
from collections.abc import Mapping
from pathlib import Path

import click
import pytest
from click.testing import CliRunner

from evehap.adapters.bam import _sample_id
from evehap.cli import main
from evehap.formats import (
    BAM_SUFFIXES,
    FASTA_SUFFIXES,
    GZIPPED_FASTA_SUFFIXES,
    VCF_SUFFIXES,
    detect_format,
)
from evehap.inputs import SAM_REFUSAL
from tests.test_adapters.test_bam_sample_id import CASE_IDS, SUFFIX_ONLY_IDS, UNCHANGED_IDS

ROOT = Path(__file__).parent.parent
NEXTFLOW = ROOT / "pipelines" / "nextflow" / "main.nf"
SNAKEFILE = ROOT / "pipelines" / "snakemake" / "Snakefile"
GOOD_BAM = Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam"
#: An eveHap command in a pipeline, joined across its backslash-continued lines
COMMAND = re.compile(r"evehap (?:classify|damage)\b(?:[^\n]*\\\\?\n)*[^\n]*")


def _commands(path: Path) -> list[str]:
    text = path.read_text()
    return [" ".join(m.group(0).replace("\\\\\n", " ").split()) for m in COMMAND.finditer(text)]


def test_every_pipeline_command_ends_with_its_input_after_a_double_dash() -> None:
    inputs = {NEXTFLOW: ("${input_arg}", "${shellQuote(bam_file)}"), SNAKEFILE: ("{input:q}",)}
    for path, placeholders in inputs.items():
        commands = _commands(path)
        assert commands, path
        for command in commands:
            before_redirect = re.split(r" [0-9]?>{1,2} ", command)[0]
            assert any(
                before_redirect.endswith(f" -- {placeholder}") for placeholder in placeholders
            ), (path.name, command)


def test_a_path_that_starts_with_a_dash_is_read_as_an_input(tmp_path: Path, monkeypatch) -> None:
    shutil.copy(GOOD_BAM, tmp_path / "-x.bam")
    shutil.copy(f"{GOOD_BAM}.bai", tmp_path / "-x.bam.bai")
    monkeypatch.chdir(tmp_path)
    args = ["classify", "-q", "--output-format", "tsv", "-o", "-x.haplogroup.tsv", "--", "-x.bam"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    rows = (tmp_path / "-x.haplogroup.tsv").read_text().splitlines()
    assert rows[1].split("\t")[:2] == ["-x.bam", "-x"]
    damage = CliRunner().invoke(main, ["damage", "--", "-x.bam"])
    assert damage.exit_code == 0, damage.output


def _summary_field_function() -> str:
    """The Snakefile summary's shell function ``field``, as the shell runs it (Snakemake
    writes ``{{`` and ``}}`` for braces)."""
    text = SNAKEFILE.read_text()
    match = re.search(r"field\(\) \{\{\n.*?\n\s*\}\}\n", text, re.DOTALL)
    assert match, "no field() in the Snakefile"
    return match.group(0).replace("{{", "{").replace("}}", "}")


def _field(tmp_path: Path, name: str) -> subprocess.CompletedProcess:
    table = tmp_path / "all.tsv"
    table.write_text("input\thaplogroup\tstatus\na.bam\tH2a\tok\nb.bam\tL3\tok\n")
    script = f'set -euo pipefail\n{_summary_field_function()}\nfield {name} "$1" | sort\n'
    return subprocess.run(
        ["bash", "-c", script, "bash", str(table)], capture_output=True, text=True, check=False
    )


def test_the_summary_reads_a_column_by_its_header_name(tmp_path: Path) -> None:
    run = _field(tmp_path, "haplogroup")
    assert run.returncode == 0, run.stderr
    assert run.stdout.split() == ["H2a", "L3"]


def test_the_summary_says_which_column_is_missing(tmp_path: Path) -> None:
    run = _field(tmp_path, "quality")
    assert run.returncode != 0
    assert "no column named quality" in run.stderr
    assert "illegal field" not in run.stderr


README_FILES = (
    ROOT / "README.md",
    *sorted((ROOT / "docs").glob("*.md")),
    ROOT / "pipelines" / "README.md",
)
CONFIG = ROOT / "pipelines" / "snakemake" / "config.yaml"
MITOLEAF_FIXTURE = Path(__file__).parent / "fixtures" / "mitoleaf" / "tree-fragment.json"
BUNDLED_RCRS = ROOT / "evehap" / "data" / "reference" / "rCRS.fasta"
#: A documented pipeline run: ``nextflow run`` or ``snakemake``, continuations joined
PIPELINE_RUN = re.compile(r"^(?:nextflow run|snakemake) .*$", re.M)


def _documented_runs() -> list[str]:
    runs = []
    for path in README_FILES:
        for block in re.findall(r"```bash\n(.*?)```", path.read_text(), re.S):
            runs += PIPELINE_RUN.findall(block.replace("\\\n", " "))
    return sorted({" ".join(run.split(" #")[0].split()) for run in runs})


def _pipeline_params(run: str) -> dict[str, str]:
    """The pipeline parameters a run sets: Nextflow's ``--name value``, Snakemake's
    ``--config name=value ...``."""
    words = shlex.split(run)
    if words[0] == "nextflow":
        return {w[2:]: v for w, v in zip(words, words[1:], strict=False) if w.startswith("--")}
    config = words[words.index("--config") + 1 :] if "--config" in words else []
    return dict(w.split("=", 1) for w in config if "=" in w and not w.startswith("-"))


def _accepted_tree_types(run: str) -> tuple[list[str], str]:
    """The tree types the run's pipeline accepts, and its default."""
    if run.startswith("nextflow"):
        text = NEXTFLOW.read_text()
        accepted = re.search(r"params\.tree_type in \[(.*?)\]", text)
        default = re.search(r"params\.tree_type = '(\w+)'", text)
    else:
        accepted = re.search(r"TREE_TYPE not in \((.*?)\)", SNAKEFILE.read_text())
        default = re.search(r'^tree_type: "(\w+)"', CONFIG.read_text(), re.M)
    assert accepted, run
    assert default, run
    return re.findall(r"['\"](\w+)['\"]", accepted.group(1)), default.group(1)


def _local(path: str) -> str:
    """A downloaded file a run names, replaced by a fixture."""
    if path.endswith("mitoleaf_tree.json"):
        return str(MITOLEAF_FIXTURE)
    return str(BUNDLED_RCRS) if path.endswith("rCRS.fasta") else path


def _config_defaults() -> dict[str, object]:
    """config.yaml's top-level ``key: value`` settings (no YAML parser is a dependency):
    null, true and false as Python's, a quoted or bare string as it is."""
    words = {"null": None, "true": True, "false": False}
    settings: dict[str, object] = {}
    for line in CONFIG.read_text().splitlines():
        match = re.match(r'^(\w+):\s*("[^"]*"|\S+)', line)
        if match:
            value = match.group(2)
            settings[match.group(1)] = words.get(value, value.strip('"'))
    return settings


#: Where the Snakefile's input suffixes and sample_id_of end, and its collection begins
SNAKEFILE_COLLECTION = "\nFILES_BY_ID = {}\n"


def _snakefile_input_definitions() -> str:
    """The Snakefile's input suffix lists and ``sample_id_of``: from ``# Discover input
    files`` to its collection of ``input_dir``."""
    text = SNAKEFILE.read_text()
    return text[text.index("# Discover input files") : text.index(SNAKEFILE_COLLECTION)]


def _snakefile_inputs(input_dir: Path, outdir: Path | None = None) -> tuple[dict[str, object], str]:
    """The Snakefile's names after it collects ``input_dir`` (its ``SAMPLES`` among them),
    and what it printed to stderr: its own lines from ``configfile`` to the check that
    some input was found."""
    text = SNAKEFILE.read_text()
    settings = text[text.index('configfile: "config.yaml"\n') : text.index("# Validate parameters")]
    collection = text[text.index(SNAKEFILE_COLLECTION) : text.index("\nif not SAMPLES:")]
    config = {**_config_defaults(), "input_dir": str(input_dir)}
    if outdir is not None:
        config["outdir"] = str(outdir)
    namespace: dict[str, object] = {"config": config, "Path": Path, "sys": sys}
    code = settings.split("\n", 1)[1] + _snakefile_input_definitions() + collection
    stderr = io.StringIO()
    with contextlib.redirect_stderr(stderr):
        exec(code, namespace)  # noqa: S102 - the repository's own file
    return namespace, stderr.getvalue()


def _snakemake_args(params: Mapping[str, object], input_path: str = str(GOOD_BAM)) -> list[str]:
    """The classify options the Snakefile builds for ``params`` and ``input_path``: its own
    configuration lines and ``get_evehap_opts``, run with config.yaml's values and
    ``params``."""
    text = SNAKEFILE.read_text()
    settings = text[text.index('configfile: "config.yaml"\n') : text.index("# Validate parameters")]
    settings = settings.split("\n", 1)[1]
    function = re.search(r"^def get_evehap_opts\(.*?\n(?=\S)", text, re.M | re.S)
    assert function, "no get_evehap_opts in the Snakefile"
    config = {**_config_defaults(), **params}
    namespace: dict[str, object] = {"config": config, "shlex": shlex, "Path": Path}
    code = settings + _snakefile_input_definitions() + function.group(0)
    exec(code, namespace)  # noqa: S102 - the repository's own file
    build = namespace["get_evehap_opts"]
    assert callable(build)
    return shlex.split(build(input_path))


def _nextflow_args(params: dict[str, str]) -> list[str]:
    """The classify options main.nf builds for ``params``, as its script block writes
    them (checked by ``test_the_pipelines_pass_the_options_they_build``)."""
    accepted, default = _accepted_tree_types("nextflow")
    args = ["--tree-type", params.get("tree_type", default)]
    for name in ("tree", "reference"):
        if name in params:
            args += [f"--{name}", params[name]]
    return [*args, "--method", params.get("method", "auto"), "-q"]


def test_the_pipelines_pass_the_options_they_build() -> None:
    """main.nf's classify process writes ``--tree-type`` and the tree and reference
    options into its command, and the Snakefile's classify rule writes the options
    ``get_evehap_opts`` builds."""
    script = NEXTFLOW.read_text()
    process = script[
        script.index("process EVEHAP_CLASSIFY") : script.index("process EVEHAP_DAMAGE")
    ]
    definitions = {
        "tree_type_opt": '"--tree-type ${shellQuote(params.tree_type)}"',
        "tree_opt": 'params.tree ? "--tree ${shellQuote(params.tree)}" : ""',
        "ref_opt": 'params.reference ? "--reference ${shellQuote(params.reference)}" : ""',
    }
    command = process[process.rindex('"""\n    evehap classify') :]
    for name, definition in definitions.items():
        assert f"def {name} = {definition}" in process, name
        assert f"${{{name}}}" in command, name
    snakefile = SNAKEFILE.read_text()
    rule = snakefile[snakefile.index("rule classify:") : snakefile.index("rule damage:")]
    assert "opts = lambda wildcards: get_evehap_opts(SAMPLES[wildcards.sample])" in rule
    assert "evehap classify {params.opts}" in rule


@pytest.mark.parametrize("run", _documented_runs())
def test_a_documented_pipeline_run_builds_an_evehap_command_that_runs(run: str) -> None:
    """Each documented Nextflow or Snakemake run passes the pipeline's own tree-type
    check, and the classify command the pipeline builds from its parameters runs; a
    downloaded file is replaced by a fixture."""
    params = _pipeline_params(run)
    accepted, default = _accepted_tree_types(run)
    tree_type = params.get("tree_type", default)
    assert tree_type in accepted, (run, accepted)
    if tree_type == "mitoleaf":  # not bundled: the run must name its tree file
        assert "tree" in params, run
    build = _nextflow_args if run.startswith("nextflow") else _snakemake_args
    args = ["classify", *(_local(arg) for arg in build(params))]
    result = CliRunner().invoke(main, [*args, "--", str(GOOD_BAM)])
    assert result.exit_code == 0, (run, args, result.output)


@pytest.mark.parametrize("run", ["nextflow", "snakemake"])
def test_each_pipeline_accepts_every_tree_type_classify_does(run: str) -> None:
    """A tree added to classify reaches the pipelines too (rcrs17, TASKS.md E6)."""
    from evehap.cli import classify as classify_command

    option = next(p for p in classify_command.params if p.name == "tree_type")
    assert isinstance(option.type, click.Choice)
    assert sorted(_accepted_tree_types(run)[0]) == sorted(option.type.choices)


def _nextflow_classify_process() -> str:
    script = NEXTFLOW.read_text()
    return script[script.index("process EVEHAP_CLASSIFY") : script.index("process EVEHAP_DAMAGE")]


#: Names in every suffix evehap's own lists name, lower and upper case, and two names whose
#: format only their content tells
SUFFIX_NAMES = sorted(
    f"sample{suffix}"
    for base in (
        *BAM_SUFFIXES,
        *VCF_SUFFIXES,
        *FASTA_SUFFIXES,
        *GZIPPED_FASTA_SUFFIXES,
        ".hsd",
        ".txt",
        ".csv",
    )
    for suffix in (base, base.upper())
)


def _nextflow_suffixes(function: str) -> list[str]:
    """The suffix list a main.nf function returns (a Groovy list of quoted strings)."""
    match = re.search(rf"def {function}\(\) \{{\s*(\[.*?\])\s*\}}", NEXTFLOW.read_text(), re.S)
    assert match, function
    suffixes = ast.literal_eval(match.group(1))
    assert isinstance(suffixes, list), function
    return [str(suffix) for suffix in suffixes]


def _nextflow_withholds(option: str, name: str) -> bool:
    """Whether main.nf leaves ``option`` out for an input named ``name``: it gates the
    option on ``!namedWith(input_file, LIST())``, which compares the name in lower case
    with the suffixes LIST returns."""
    gate = rf"def {option}_opt = params\.\w+ && !namedWith\(input_file, (\w+)\(\)\)"
    match = re.search(gate, NEXTFLOW.read_text())
    assert match, option
    return name.lower().endswith(tuple(_nextflow_suffixes(match.group(1))))


@pytest.mark.parametrize("name", SUFFIX_NAMES)
def test_nextflow_withholds_the_damage_filter_only_from_formats_without_reads(name: str) -> None:
    """--damage-filter is withheld only from a name evehap reads as a VCF, FASTA or HSD;
    any other name gets it, and classify refuses it loudly if it is wrong (TASKS.md M6)."""
    certain = detect_format(name) in ("vcf", "fasta", "hsd")
    assert _nextflow_withholds("damage", name) is certain


@pytest.mark.parametrize("name", SUFFIX_NAMES)
def test_nextflow_withholds_the_sample_id_only_from_bam_and_cram(name: str) -> None:
    """--sample-id is withheld only from a name evehap reads as BAM or CRAM; a .txt may be
    a VCF, HSD or FASTA, found by its content (TASKS.md M6)."""
    assert _nextflow_withholds("sample", name) is (detect_format(name) == "bam")


def test_nextflow_reads_evehap_s_own_suffixes() -> None:
    """main.nf's suffix lists are evehap/formats.py's, so the two cannot drift."""
    lists = {f: sorted(_nextflow_suffixes(f)) for f in ("readsSuffixes", "noReadsSuffixes")}
    expected = {
        "readsSuffixes": sorted(BAM_SUFFIXES),
        "noReadsSuffixes": sorted(
            (*VCF_SUFFIXES, *FASTA_SUFFIXES, *GZIPPED_FASTA_SUFFIXES, ".hsd")
        ),
    }
    assert lists == expected


@pytest.mark.parametrize("name", SUFFIX_NAMES)
def test_snakemake_withholds_the_damage_filter_only_from_formats_without_reads(name: str) -> None:
    """classify refuses --damage-filter for an input without reads: it is withheld from a
    name evehap reads as a VCF, FASTA or HSD, in any case. Any other name gets it, and
    classify refuses it loudly if it is wrong (TASKS.md M6)."""
    withheld = detect_format(name) in ("vcf", "fasta", "hsd")
    assert ("--damage-filter" not in _snakemake_args({"damage_filter": True}, name)) is withheld


def test_snakemake_reads_evehap_s_own_suffixes() -> None:
    """The Snakefile's suffix lists are evehap/formats.py's (it runs in Snakemake's Python,
    which may not import evehap), so the two cannot drift."""
    namespace: dict[str, object] = {"Path": Path}
    exec(_snakefile_input_definitions(), namespace)  # noqa: S102 - the repository's own file
    names = ("BAM_SUFFIXES", "VCF_SUFFIXES", "FASTA_SUFFIXES", "GZIPPED_FASTA_SUFFIXES")
    values = {name: namespace[name] for name in (*names, "INPUT_SUFFIXES")}
    lists = {name: sorted(value) for name, value in values.items() if isinstance(value, tuple)}
    expected = {
        "BAM_SUFFIXES": sorted(BAM_SUFFIXES),
        "VCF_SUFFIXES": sorted(VCF_SUFFIXES),
        "FASTA_SUFFIXES": sorted(FASTA_SUFFIXES),
        "GZIPPED_FASTA_SUFFIXES": sorted(GZIPPED_FASTA_SUFFIXES),
        "INPUT_SUFFIXES": sorted(
            (*BAM_SUFFIXES, *VCF_SUFFIXES, *FASTA_SUFFIXES, *GZIPPED_FASTA_SUFFIXES, ".hsd")
        ),
    }
    assert lists == expected


#: A format evehap tells by a file's name alone, so the Snakefile collects the file
NAMED_FORMATS = ("bam", "vcf", "fasta", "hsd")


@pytest.mark.parametrize("name", [*SUFFIX_NAMES, "sample.sam", "sample.xyz"])
def test_snakemake_collects_every_name_evehap_reads_in_any_case(tmp_path: Path, name: str) -> None:
    """A .txt or .csv microarray export is told only by its content, and an input directory
    often holds READMEs and sample sheets: neither is collected (TASKS.md L14)."""
    (tmp_path / name).touch()
    namespace, _ = _snakefile_inputs(tmp_path)
    collected = namespace["SAMPLES"] == {"sample": str(tmp_path / name)}
    assert collected is (detect_format(name) in NAMED_FORMATS)


@pytest.mark.parametrize("name", [n for n in SUFFIX_NAMES if detect_format(n) in NAMED_FORMATS])
def test_snakemake_s_sample_id_is_the_name_without_its_suffix_in_any_case(name: str) -> None:
    namespace: dict[str, object] = {"Path": Path}
    exec(_snakefile_input_definitions(), namespace)  # noqa: S102 - the repository's own file
    sample_id_of = namespace["sample_id_of"]
    assert callable(sample_id_of)
    assert sample_id_of(Path(name.replace("sample", "sample.chrM", 1))) == "sample"


@pytest.mark.parametrize(
    ("name", "sample_id"),
    [
        ("a.vcf.gz", "a"),
        ("A.FA.GZ", "A"),
        ("b.chrMT.Vcf.Bgz", "b"),
        ("X.CHRM.BAM", "X"),
        ("y.mt.fa", "y"),
        ("a.chrM.vcf.gz", "a"),
        ("a.MT.bam", "a"),
        ("ERR1.chrM.bam", "ERR1"),
        ("c.chrMT.hsd", "c"),
    ],
)
def test_snakemake_strips_the_longest_suffix(name: str, sample_id: str) -> None:
    namespace: dict[str, object] = {"Path": Path}
    exec(_snakefile_input_definitions(), namespace)  # noqa: S102 - the repository's own file
    sample_id_of = namespace["sample_id_of"]
    assert callable(sample_id_of)
    assert sample_id_of(Path(name)) == sample_id


def test_snakemake_refuses_two_inputs_with_one_sample_id_across_suffixes(tmp_path: Path) -> None:
    for name in ("a.fa", "a.fasta.gz"):
        (tmp_path / name).touch()
    with pytest.raises(SystemExit) as refused:
        _snakefile_inputs(tmp_path)
    assert refused.value.code == 1


#: An input directory: inputs, their indexes, a hidden file, and two files not inputs
LEFT_OUT_DIR = {
    "inputs": ("a.bam", "B.VCF.GZ", "c.fa", "d.cram", "e.bcf", "f.fa.gz", "g.hsd"),
    "companions": (
        "a.bam.bai",
        "a.bai",
        "B.VCF.GZ.TBI",
        "c.fa.fai",
        "d.cram.crai",
        "e.bcf.csi",
        "f.fa.gz.gzi",
        ".hidden",
        "._a.bam",
        ".hidden.vcf",
        "a.bam.md5",
        "B.VCF.GZ.sha256",
        "c.fa.sha1",
        "c.dict",
        "c.fa.MD5",
    ),
    "left out": ("README.txt", "unknown.xyz"),
}


def _left_out_report(tmp_path: Path) -> str:
    for names in LEFT_OUT_DIR.values():
        for name in names:
            (tmp_path / name).touch()
    return _snakefile_inputs(tmp_path)[1]


@pytest.mark.parametrize("name", LEFT_OUT_DIR["left out"])
def test_snakemake_reports_a_file_it_left_out(tmp_path: Path, name: str) -> None:
    assert _left_out_report(tmp_path).count(name) == 1


@pytest.mark.parametrize("name", LEFT_OUT_DIR["companions"] + LEFT_OUT_DIR["inputs"])
def test_snakemake_does_not_report_an_index_a_hidden_file_or_an_input(
    tmp_path: Path, name: str
) -> None:
    report = _left_out_report(tmp_path)
    assert not re.search(rf"(^|\s){re.escape(name)}(\s|,|$)", report, re.M)


def test_snakemake_s_left_out_report_is_a_warning(tmp_path: Path) -> None:
    assert _left_out_report(tmp_path).startswith("WARNING")


def test_snakemake_reports_nothing_when_it_leaves_nothing_out(tmp_path: Path) -> None:
    for name in ("a.bam", "a.bam.bai"):
        (tmp_path / name).touch()
    assert _snakefile_inputs(tmp_path)[1] == ""


@pytest.mark.parametrize("name", ["._a.bam", ".hidden.vcf"])
def test_snakemake_does_not_collect_a_hidden_file_with_an_input_suffix(
    tmp_path: Path, name: str
) -> None:
    """A macOS AppleDouble file (._a.bam) is not a BAM: its job would fail."""
    (tmp_path / name).touch()
    assert _snakefile_inputs(tmp_path)[0]["SAMPLES"] == {}


def test_snakemake_does_not_collect_a_directory_with_an_input_suffix(tmp_path: Path) -> None:
    (tmp_path / "x.bam").mkdir()
    assert _snakefile_inputs(tmp_path)[0]["SAMPLES"] == {}


def test_snakemake_does_not_report_a_directory(tmp_path: Path) -> None:
    (tmp_path / "x.bam").mkdir()
    assert _snakefile_inputs(tmp_path)[1] == ""


def _snakefile_top_level_outputs() -> list[str]:
    """The names the Snakefile's rules write directly in outdir, for sample ``a``: each
    ``f"{OUTDIR}/..."`` path of its rules, evaluated with its own names."""
    literals = re.findall(r'f"\{OUTDIR\}/[^"/]+"', SNAKEFILE.read_text())
    assert literals, "no outputs in outdir"
    namespace: dict[str, object] = {"Path": Path, "OUTDIR": "out"}
    exec(_snakefile_input_definitions(), namespace)  # noqa: S102 - the repository's own file
    paths = {str(eval(literal, namespace)) for literal in literals}  # noqa: S307 - our file
    return sorted(path.removeprefix("out/").replace("{sample}", "a") for path in paths)


@pytest.mark.parametrize("name", _snakefile_top_level_outputs())
def test_snakemake_does_not_report_its_own_outputs_when_outdir_is_input_dir(
    tmp_path: Path, name: str
) -> None:
    for each in ("a.bam", name):
        (tmp_path / each).touch()
    assert _snakefile_inputs(tmp_path, outdir=tmp_path)[1] == ""


def test_snakemake_reports_an_output_name_in_input_dir_that_is_not_outdir(tmp_path: Path) -> None:
    """Only this run's outdir holds its outputs: elsewhere such a name is any other file."""
    (tmp_path / "all_haplogroups.tsv").touch()
    report = _snakefile_inputs(tmp_path, outdir=tmp_path / "results")[1]
    assert "  all_haplogroups.tsv" in report


def test_snakemake_says_how_to_convert_a_sam_file(tmp_path: Path) -> None:
    """evehap refuses SAM with how to make a BAM of it; the warning says the same."""
    (tmp_path / "reads.sam").touch()
    assert SAM_REFUSAL in _snakefile_inputs(tmp_path)[1]


#: A BAM or CRAM named with a contig suffix, in the case evehap spells it and in others
#: (tests/test_adapters/test_bam_sample_id.py works out each id by hand)
SHARED_ID_NAMES = [name for name, _ in [*UNCHANGED_IDS, *CASE_IDS, *SUFFIX_ONLY_IDS]]

#: Inputs whose sample id evehap takes from their content, not their name: each pipeline still
#: names its output files after the name less its longest input suffix and a contig suffix, in
#: any case (worked by hand)
NAMED_IDS = [
    ("a.fa.gz", "a"),
    ("A.FA.GZ", "A"),
    ("a.fna", "a"),
    ("A.FNA", "A"),
    ("x.vcf.bgz", "x"),
    ("X.VCF.BGZ", "X"),
    ("s.hsd", "s"),
    ("S.HSD", "S"),
    ("z.bcf", "z"),
    ("Z.Fas.Gz", "Z"),
    ("q.fsa", "q"),
    ("r.vcf.gz", "r"),
    ("b.chrMT.vcf.gz", "b"),
    ("c.MITO.fasta.gz", "c"),
    ("y.mt.fa", "y"),
]


def _nextflow_sample_id(name: str) -> str:
    """main.nf's ``sampleIdOf`` for a file named ``name``, as read here: the longest suffix of
    its ``readsSuffixes`` and ``noReadsSuffixes`` the name ends with in any case comes off,
    then its contig ``replaceAll`` pattern (a Java pattern, read the same by ``re``).
    ``test_pipelines.py`` runs the function itself in Nextflow."""
    body = re.search(r"def sampleIdOf\(file\) \{(.*?)\n\}", NEXTFLOW.read_text(), re.S)
    assert body is not None
    assert "readsSuffixes() + noReadsSuffixes()" in body.group(1)
    suffixes = sorted(
        _nextflow_suffixes("readsSuffixes") + _nextflow_suffixes("noReadsSuffixes"),
        key=len,
        reverse=True,
    )
    suffix = next((s for s in suffixes if name.lower().endswith(s)), "")
    # main.nf strips the suffix only from a longer name: .bam alone stays .bam
    assert "suffix && name.size() > suffix.size()" in body.group(1)
    if len(name) > len(suffix):
        name = name[: len(name) - len(suffix)]
    (pattern,) = re.findall(r"\.replaceAll\(/(.*?)/, ''\)", body.group(1))
    # Java's (?i) folds ASCII letters only, unless UNICODE_CASE is set; re's folds Unicode
    return re.sub(pattern, "", name, flags=re.ASCII)


def _snakemake_sample_id(name: str) -> str:
    namespace: dict[str, object] = {"Path": Path}
    exec(_snakefile_input_definitions(), namespace)  # noqa: S102 - the repository's own file
    sample_id_of = namespace["sample_id_of"]
    assert callable(sample_id_of)
    return str(sample_id_of(Path(name)))


@pytest.mark.parametrize("name", SHARED_ID_NAMES)
def test_snakemake_names_a_bam_as_evehap_does(name: str) -> None:
    """The output file Snakemake names and the row's sample_id agree (TASKS.md L15)."""
    assert _snakemake_sample_id(name) == _sample_id(Path(name))


@pytest.mark.parametrize("name", SHARED_ID_NAMES)
def test_nextflow_names_a_bam_as_evehap_does(name: str) -> None:
    """The output file Nextflow names and the row's sample_id agree (TASKS.md L15)."""
    assert _nextflow_sample_id(name) == _sample_id(Path(name))


@pytest.mark.parametrize(("name", "sample_id"), NAMED_IDS)
def test_snakemake_strips_every_input_suffix_from_the_id(name: str, sample_id: str) -> None:
    assert _snakemake_sample_id(name) == sample_id


@pytest.mark.parametrize(("name", "sample_id"), NAMED_IDS)
def test_nextflow_strips_every_input_suffix_from_the_id(name: str, sample_id: str) -> None:
    """Nextflow stripped only .bam, .cram, .vcf.gz, .vcf, .fasta and .fa, in lower case, so
    a.fa.gz wrote a.fa.gz.haplogroup.tsv (TASKS.md L15)."""
    assert _nextflow_sample_id(name) == sample_id


@pytest.mark.parametrize(("name", "sample_id"), SUFFIX_ONLY_IDS)
def test_snakemake_keeps_a_name_that_is_only_a_contig_suffix(name: str, sample_id: str) -> None:
    assert _snakemake_sample_id(name) == sample_id


@pytest.mark.parametrize(("name", "sample_id"), SUFFIX_ONLY_IDS)
def test_nextflow_keeps_a_name_that_is_only_a_contig_suffix(name: str, sample_id: str) -> None:
    assert _nextflow_sample_id(name) == sample_id


def _nextflow_runs_damage(name: str) -> bool:
    """Whether main.nf's damage step takes an input named ``name``: the workflow filters
    ``bam_ch`` on ``namedWith(file, LIST())``, which compares the name in lower case with
    the suffixes LIST returns."""
    text = NEXTFLOW.read_text()
    filtered = text[text.index("input_ch\n        .filter") : text.index(".set { bam_ch }")]
    match = re.search(r"namedWith\(file, (\w+)\(\)\)", filtered)
    assert match
    return name.lower().endswith(tuple(_nextflow_suffixes(match.group(1))))


@pytest.mark.parametrize("name", SUFFIX_NAMES)
def test_nextflow_runs_the_damage_step_on_bam_and_cram_in_any_case(name: str) -> None:
    """``file.extension == 'bam'`` passed over X.BAM without a word (L15's review)."""
    assert _nextflow_runs_damage(name) is (detect_format(name) == "bam")


def _nextflow_damage_process_runs(name: str) -> bool:
    """Whether EVEHAP_DAMAGE's ``when:`` lets an input named ``name`` run: it must gate on
    ``namedWith(bam_file, LIST())``, as the workflow's filter does."""
    text = NEXTFLOW.read_text()
    process = text[text.index("process EVEHAP_DAMAGE") : text.index("process MERGE_RESULTS")]
    when = process[process.index("when:") : process.index("script:")]
    match = re.search(r"namedWith\(bam_file, (\w+)\(\)\)", when)
    assert match
    return name.lower().endswith(tuple(_nextflow_suffixes(match.group(1))))


@pytest.mark.parametrize("name", SUFFIX_NAMES)
def test_nextflow_s_damage_process_runs_on_bam_and_cram_in_any_case(name: str) -> None:
    """Its ``when: bam_file.extension == 'bam'`` dropped X.BAM after the filter let it
    through, without a word (found running CI's mixed batch, L15's review)."""
    assert _nextflow_damage_process_runs(name) is (detect_format(name) == "bam")
