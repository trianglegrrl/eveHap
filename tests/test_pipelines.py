"""The Snakemake and Nextflow pipelines (TASKS.md L10).

Snakemake is run for real when it is installed (CI's ``pipelines`` job installs it);
Nextflow needs Java and is run by that job only, so its script is checked by reading.
"""

from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

import pytest

import evehap

ROOT = Path(__file__).resolve().parent.parent
SMK_DIR = ROOT / "pipelines" / "snakemake"
NEXTFLOW = ROOT / "pipelines" / "nextflow"
FIXTURES = Path(__file__).parent / "fixtures"
GOOD_BAM = FIXTURES / "ERR1341839.chrM.bam"

needs_pipelines = pytest.mark.skipif(not SMK_DIR.is_dir(), reason="pipelines are in a source tree")
needs_snakemake = pytest.mark.skipif(shutil.which("snakemake") is None, reason="no snakemake")


def _snakemake(*args: str, cwd: Path = SMK_DIR) -> subprocess.CompletedProcess:
    return subprocess.run(
        ["snakemake", *args], cwd=cwd, capture_output=True, text=True, check=False, timeout=300
    )


def _samples(tmp_path: Path, *names: str) -> Path:
    samples = tmp_path / "samples"
    samples.mkdir()
    for name in names:
        shutil.copy(GOOD_BAM, samples / name)
        shutil.copy(f"{GOOD_BAM}.bai", samples / f"{name}.bai")
    return samples


@needs_pipelines
def test_the_conda_environment_and_the_nextflow_config_pin_this_release() -> None:
    env = (SMK_DIR / "envs" / "evehap.yaml").read_text()
    assert f"bioconda::evehap={evehap.__version__}" in env
    config = (NEXTFLOW / "nextflow.config").read_text()
    assert re.search(rf"^\s*evehap_version\s*=\s*'{re.escape(evehap.__version__)}'", config, re.M)


def _nextflow_classify_process() -> str:
    script = (NEXTFLOW / "main.nf").read_text()
    return script[script.index("process EVEHAP_CLASSIFY") : script.index("process EVEHAP_DAMAGE")]


@needs_pipelines
def test_nextflow_classifies_each_sample_once() -> None:
    assert _nextflow_classify_process().count("evehap classify") == 1


@needs_pipelines
def test_nextflow_asks_that_run_for_json_only_with_the_json_parameter() -> None:
    process = _nextflow_classify_process()
    assert 'def json_opt = params.json ? "--json-output ${json_out}" : ""' in process


@needs_pipelines
def test_nextflow_puts_the_json_option_in_its_one_classify_command() -> None:
    process = _nextflow_classify_process()
    command = process[process.index("evehap classify") : process.index("-- ${input_arg}")]
    assert "${json_opt}" in command


@needs_pipelines
def test_nextflow_stages_the_index_and_refuses_a_sample_id_clash() -> None:
    script = (NEXTFLOW / "main.nf").read_text()
    assert "path(index_files)" in script
    for suffix in (".bai", ".crai", ".tbi"):
        assert suffix in script
    assert "More than one input has the same sample id" in script


@needs_pipelines
def test_nextflow_docker_profiles_take_the_image_from_a_parameter() -> None:
    config = (NEXTFLOW / "nextflow.config").read_text()
    assert config.count("process.container = params.container") == 2
    assert "conda.enabled = true" in config


def _classify_jobs(dry_run_stdout: str) -> int:
    """How many classify jobs a dry run plans: one ``rule classify:`` line each."""
    return len(re.findall(r"^rule classify:$", dry_run_stdout, re.M))


@needs_snakemake
@pytest.mark.parametrize("json_flag", ["false", "true"])
def test_snakemake_classifies_each_sample_once(tmp_path: Path, json_flag: str) -> None:
    samples = _samples(tmp_path, "a.chrM.bam", "b.bam")
    config = ["--config", f"input_dir={samples}", f"outdir={tmp_path / 'out'}", f"json={json_flag}"]
    dry = _snakemake("--dry-run", "--cores", "1", *config)
    assert (dry.returncode, _classify_jobs(dry.stdout)) == (0, 2), dry.stdout + dry.stderr


@needs_snakemake
def test_snakemake_json_is_the_rows_a_json_run_writes(tmp_path: Path) -> None:
    samples = _samples(tmp_path, "a.chrM.bam")
    out = tmp_path / "out"
    run = _snakemake(
        "--cores", "1", "--config", f"input_dir={samples}", f"outdir={out}", "json=true"
    )
    assert run.returncode == 0, run.stderr
    alone = subprocess.run(
        ["evehap", "classify", "-q", "--output-format", "json", "--", str(samples / "a.chrM.bam")],
        capture_output=True,
        text=True,
        check=True,
    )
    assert (out / "a.haplogroup.json").read_text() == alone.stdout


@needs_snakemake
def test_snakemake_writes_no_json_unless_asked(tmp_path: Path) -> None:
    samples = _samples(tmp_path, "a.chrM.bam", "b.bam")
    out = tmp_path / "out"
    config = ["--config", f"input_dir={samples}", f"outdir={out}"]
    run = _snakemake("--cores", "2", *config)
    assert run.returncode == 0, run.stderr
    rows = (out / "all_haplogroups.tsv").read_text().splitlines()
    assert [row.split("\t")[1] for row in rows[1:]] == ["a", "b"]  # the .chrM is not in the id
    assert not list(out.glob("*.json"))


@needs_snakemake
def test_snakemake_refuses_two_inputs_with_one_sample_id(tmp_path: Path) -> None:
    samples = _samples(tmp_path, "a.chrM.bam")
    shutil.copy(ROOT / "evehap" / "data" / "reference" / "rCRS.fasta", samples / "a.fasta")
    run = _snakemake("--dry-run", "--cores", "1", "--config", f"input_dir={samples}")
    assert run.returncode == 1
    assert "same sample id" in run.stderr
    assert "a.fasta" in run.stderr


@needs_snakemake
def test_snakemake_classifies_an_upper_case_bam_and_an_hsd_and_names_a_readme(
    tmp_path: Path,
) -> None:
    """Inputs are collected by evehap's suffixes in any case; a file left out is named
    (TASKS.md L14)."""
    samples = _samples(tmp_path, "X.BAM")
    shutil.copy(FIXTURES / "synthetic_samples.hsd", samples / "s.hsd")
    (samples / "README.txt").write_text("not an input\n")
    run = _snakemake("--dry-run", "--cores", "1", "--config", f"input_dir={samples}")
    assert run.returncode == 0, run.stderr
    assert _classify_jobs(run.stdout) == 2
    assert "  README.txt\n" in run.stderr


@needs_snakemake
def test_the_slurm_profile_parses_on_this_snakemake(tmp_path: Path) -> None:
    pytest.importorskip("snakemake_executor_plugin_slurm")
    samples = _samples(tmp_path, "a.bam")
    run = _snakemake(
        "--profile",
        "profiles/slurm",
        "--software-deployment-method",
        "env-modules",
        "--dry-run",
        "--config",
        f"input_dir={samples}",
        f"outdir={tmp_path / 'out'}",
    )
    assert run.returncode == 0, run.stderr


@needs_snakemake
def test_snakemake_sample_wildcard_is_only_a_discovered_id(tmp_path: Path) -> None:
    samples = _samples(tmp_path, "a.damage.bam", "b.bam")
    out = tmp_path / "out"
    config = ["--config", f"input_dir={samples}", f"outdir={out}"]
    asked = _snakemake("--dry-run", "--cores", "1", f"{out}/damage/a.damage.damage.txt", *config)
    assert asked.returncode == 0, asked.stderr
    assert "rule damage" in asked.stdout
    unknown = _snakemake("--dry-run", "--cores", "1", f"{out}/zzz.haplogroup.tsv", *config)
    assert unknown.returncode != 0
    output = unknown.stdout + unknown.stderr
    assert "KeyError" not in output
    assert "MissingRuleException" in output


#: What both pipelines say when tree_type is mitoleaf and no tree is given
MITOLEAF_NEEDS_TREE = "tree_type mitoleaf needs a tree"


@needs_pipelines
def test_nextflow_refuses_mitoleaf_without_a_tree_before_running() -> None:
    script = (NEXTFLOW / "main.nf").read_text()
    check = re.search(
        r"if \(params\.tree_type == 'mitoleaf' && !params\.tree\) \{(.*?)\n\}", script, re.S
    )
    assert check, "no up-front check of --tree_type mitoleaf without --tree"
    assert "error" in check.group(1)
    assert MITOLEAF_NEEDS_TREE in check.group(1)
    assert script.index(check.group(0)) < script.index("process EVEHAP_CLASSIFY")


@needs_pipelines
def test_snakemake_refuses_mitoleaf_without_a_tree_before_running() -> None:
    script = (SMK_DIR / "Snakefile").read_text()
    check = re.search(
        r'if TREE_TYPE == "mitoleaf" and not TREE:\n(.*?)\n    sys\.exit\(1\)', script, re.S
    )
    assert check, "no up-front check of tree_type mitoleaf without tree"
    assert MITOLEAF_NEEDS_TREE in check.group(1)
    assert script.index(check.group(0)) < script.index("rule all")


@needs_snakemake
def test_snakemake_says_mitoleaf_needs_a_tree(tmp_path: Path) -> None:
    samples = _samples(tmp_path, "a.bam")
    run = _snakemake("-n", "--cores", "1", "--config", f"input_dir={samples}", "tree_type=mitoleaf")
    assert run.returncode != 0
    assert MITOLEAF_NEEDS_TREE in run.stdout + run.stderr


@needs_snakemake
def test_snakemake_damage_filter_runs_a_batch_of_reads_and_sequences(tmp_path: Path) -> None:
    """With damage_filter: true, a FASTA beside a BAM is classified without
    --damage-filter, which classify refuses for it (TASKS.md M6)."""
    samples = _samples(tmp_path, "a.bam")
    shutil.copy(ROOT / "evehap" / "data" / "reference" / "rCRS.fasta", samples / "b.fasta")
    out = tmp_path / "out"
    config = ["--config", f"input_dir={samples}", f"outdir={out}", "damage_filter=true"]
    run = _snakemake("--cores", "1", *config)
    assert run.returncode == 0, run.stderr


needs_nextflow = pytest.mark.skipif(shutil.which("nextflow") is None, reason="no nextflow")

#: main.nf's functions that make a sample id, run by Nextflow on the names in ids.txt
SAMPLE_ID_FUNCTIONS = ("sampleIdOf", "readsSuffixes", "noReadsSuffixes")


def _main_nf_functions(work: Path, functions: tuple[str, ...], printer: str) -> str:
    """What ``printer`` prints when Nextflow runs it in ``work`` after main.nf's own
    ``functions``, copied from main.nf."""
    script = (NEXTFLOW / "main.nf").read_text()
    found = [re.search(rf"^def {name}\(.*?^\}}\n", script, re.S | re.M) for name in functions]
    assert all(found)
    (work / "run.nf").write_text("".join(match.group(0) for match in found if match) + printer)
    run = subprocess.run(
        ["nextflow", "-q", "run", "run.nf"],
        cwd=work,
        capture_output=True,
        text=True,
        check=False,
        timeout=300,
    )
    assert run.returncode == 0, run.stderr
    return run.stdout


@pytest.fixture(scope="module")
def nextflow_sample_ids(tmp_path_factory: pytest.TempPathFactory) -> dict[str, str]:
    """Each shared name's sample id, as main.nf's own ``sampleIdOf`` gives it in Nextflow."""
    from tests.test_pipeline_commands import NAMED_IDS, SHARED_ID_NAMES

    names = [*SHARED_ID_NAMES, *(name for name, _ in NAMED_IDS)]
    work = tmp_path_factory.mktemp("nf-ids")
    (work / "ids.txt").write_text("\n".join(names) + "\n")
    printer = 'new File("ids.txt").eachLine { println "${it}\\t${sampleIdOf(new File(it))}" }\n'
    stdout = _main_nf_functions(work, SAMPLE_ID_FUNCTIONS, printer)
    return dict(line.split("\t") for line in stdout.splitlines() if "\t" in line)


def _expected_sample_ids() -> list[tuple[str, str]]:
    from evehap.adapters.bam import _sample_id
    from tests.test_pipeline_commands import NAMED_IDS, SHARED_ID_NAMES

    return [*((name, _sample_id(Path(name))) for name in SHARED_ID_NAMES), *NAMED_IDS]


@needs_nextflow
@pytest.mark.slow
@pytest.mark.parametrize(("name", "sample_id"), _expected_sample_ids())
def test_nextflow_s_own_sample_id_is_evehap_s(
    nextflow_sample_ids: dict[str, str], name: str, sample_id: str
) -> None:
    """main.nf's ``sampleIdOf`` run in Nextflow, not read: a BAM or CRAM is named as evehap
    names it, and every other input after its name less its input suffix (TASKS.md L15)."""
    assert nextflow_sample_ids[name] == sample_id


#: An input and the index beside it that Nextflow must stage, worked by hand: evehap looks
#: for the input's name with .bai, .csi or .crai added, or a BAM's name less .bam with .bai
#: (bam.py INDEX_SUFFIXES); an upper-case name was staged with no index before L15's review.
#: Every name differs in more than case, for a file system that ignores case
STAGED_INDEXES = [
    ("x.bam", "x.bam.bai"),
    ("U.BAM", "U.BAM.bai"),
    ("B.BAM", "B.bai"),
    ("y.cram", "y.cram.crai"),
    ("V.CRAM", "V.CRAM.crai"),
    ("a.vcf.gz", "a.vcf.gz.tbi"),
    ("W.VCF.GZ", "W.VCF.GZ.tbi"),
]


@pytest.fixture(scope="module")
def nextflow_indexes(tmp_path_factory: pytest.TempPathFactory) -> dict[str, list[str]]:
    """The files main.nf's own ``indexFiles`` stages beside each input of STAGED_INDEXES."""
    work = tmp_path_factory.mktemp("nf-index")
    inputs = work / "inputs"
    inputs.mkdir()
    for name, index in STAGED_INDEXES:
        (inputs / name).touch()
        (inputs / index).touch()
    names = ", ".join(f"'{name}'" for name, _ in STAGED_INDEXES)
    printer = (
        f"[{names}].each {{ n -> "
        'println "${n}\\t${indexFiles(file("inputs/" + n)).collect { it.name }.join(",")}" }\n'
    )
    stdout = _main_nf_functions(work, ("indexFiles", "namedWith"), printer)
    rows = (line.split("\t") for line in stdout.splitlines() if "\t" in line)
    return {name: staged.split(",") if staged else [] for name, staged in rows}


@needs_nextflow
@pytest.mark.slow
@pytest.mark.parametrize(("name", "index"), STAGED_INDEXES)
def test_nextflow_stages_the_index_beside_an_input_in_any_case(
    nextflow_indexes: dict[str, list[str]], name: str, index: str
) -> None:
    assert nextflow_indexes[name] == [index]
