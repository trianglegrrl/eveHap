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


@needs_pipelines
def test_nextflow_classifies_once_unless_json_is_asked_for() -> None:
    script = (NEXTFLOW / "main.nf").read_text()
    process = script[
        script.index("process EVEHAP_CLASSIFY") : script.index("process EVEHAP_DAMAGE")
    ]
    assert "params.json ?" in process
    # the TSV run is unconditional, the JSON run is inside the conditional
    assert process.index("--output-format tsv") > process.index("def json_cmd")
    assert process.count("--output-format json") == 1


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


@needs_snakemake
def test_snakemake_runs_once_per_sample_and_json_is_opt_in(tmp_path: Path) -> None:
    samples = _samples(tmp_path, "a.chrM.bam", "b.bam")
    out = tmp_path / "out"
    config = ["--config", f"input_dir={samples}", f"outdir={out}"]
    dry = _snakemake("--dry-run", "--cores", "1", *config)
    assert dry.returncode == 0, dry.stderr
    assert "classify_json" not in dry.stdout
    dry_json = _snakemake("--dry-run", "--cores", "1", *config, "json=true")
    assert dry_json.returncode == 0, dry_json.stderr
    assert "classify_json" in dry_json.stdout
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
