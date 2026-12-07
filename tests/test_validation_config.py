"""validation/config.yaml names its data sets by paths relative to the repository.

The paths were fixed ones in one user's home directory; now a relative one is
read against the repository's root, as the configuration's ``evehap.tree`` is, and an
absolute one is kept.
"""

import subprocess
import sys
from pathlib import Path

import pytest

from tests.external_data import EVEHAP_ROOT, EXTERNAL_DATA_DIR
from validation.run_validation import DATASET_PATH_KEYS, load_config, with_resolved_paths

CONFIG = EVEHAP_ROOT / "validation" / "config.yaml"


def test_a_relative_dataset_path_is_read_against_the_repository() -> None:
    config = {"datasets": {"x": {"vcf": "../data/a.vcf.gz", "ground_truth": None, "n": 3}}}
    resolved = with_resolved_paths(config)
    assert resolved["datasets"]["x"] == {
        "vcf": str(EVEHAP_ROOT / "../data/a.vcf.gz"),
        "ground_truth": None,
        "n": 3,
    }
    assert config["datasets"]["x"]["vcf"] == "../data/a.vcf.gz"


def test_an_absolute_dataset_path_is_kept(tmp_path: Path) -> None:
    config = {"datasets": {"x": {"bam_dir": str(tmp_path)}}}
    assert with_resolved_paths(config) == config


def test_the_shipped_configuration_reads_data_beside_the_repository() -> None:
    pytest.importorskip("yaml")
    datasets = load_config(CONFIG)["datasets"]
    found = [Path(d[k]) for d in datasets.values() for k in DATASET_PATH_KEYS if d.get(k)]
    beside = [p for p in found if p.resolve().is_relative_to(EXTERNAL_DATA_DIR.resolve())]
    assert len(beside) == 6
    # gnomAD's is a placeholder to fill in
    assert sorted(set(found) - set(beside)) == [Path("/path/to/gnomad.chrM.vcf.gz")]


def test_the_matrix_validation_prints_its_help() -> None:
    """``run_matrix_validation --help`` exits 0: a ``Path`` imported again inside
    ``main`` made every earlier use of it there raise UnboundLocalError."""
    pytest.importorskip("pysam")
    result = subprocess.run(
        [sys.executable, "-m", "validation.run_matrix_validation", "--help"],
        cwd=EVEHAP_ROOT,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert result.returncode == 0, result.stderr
    assert "--bam-dir-rsrs" in result.stdout


def test_the_matrix_validation_offers_no_pipeline_of_missing_scripts() -> None:
    """``--run-full-analysis`` ran four scripts that are not in the repository, each
    failing without a word, and made a ``docs`` directory beside the repository."""
    pytest.importorskip("pysam")
    result = subprocess.run(
        [sys.executable, "-m", "validation.run_matrix_validation", "--help"],
        cwd=EVEHAP_ROOT,
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert result.returncode == 0, result.stderr
    assert "--run-full-analysis" not in result.stdout
