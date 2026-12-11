"""Session fixtures: truth inputs are generated once and each (tree, format) batch is
classified with one CLI run, shared by the regression tests and the defect tests."""

from __future__ import annotations

from pathlib import Path

import pytest

from tests.truth.bam_writer import write_bam
from tests.truth.cli import CallRow, classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.selection import FORMATS, regression_nodes
from tests.truth.writers import write_fasta, write_indexed_vcf

BAM_DEPTH = 10


def _write_inputs(directory: Path, tree_type: str) -> dict[str, dict[str, Path]]:
    """Per format, sample id -> file. Sample ids are ``n000``... so file names stay simple."""
    haps = all_haplotypes(tree_type)
    files: dict[str, dict[str, Path]] = {fmt: {} for fmt in FORMATS}
    for i, node in enumerate(regression_nodes(tree_type)):
        sample_id = f"n{i:03d}"
        hap = haps[node]
        files["vcf"][sample_id] = write_indexed_vcf(
            directory / f"{sample_id}.vcf.gz", sample_id, hap
        )
        files["fasta"][sample_id] = write_fasta(
            directory / f"{sample_id}.fasta", [(sample_id, hap.sequence())]
        )
        files["bam"][sample_id] = write_bam(directory / f"{sample_id}.bam", hap, depth=BAM_DEPTH)
    return files


@pytest.fixture(scope="session")
def regression_calls(tmp_path_factory: pytest.TempPathFactory):
    """``calls(tree_type, fmt)`` -> {node: CallRow}, computed lazily and cached."""
    cache: dict[tuple[str, str], dict[str, CallRow | None]] = {}
    inputs: dict[str, dict[str, dict[str, Path]]] = {}

    def calls(tree_type: str, fmt: str) -> dict[str, CallRow | None]:
        if tree_type not in inputs:
            directory = tmp_path_factory.mktemp(f"truth-{tree_type}")
            inputs[tree_type] = _write_inputs(directory, tree_type)
        key = (tree_type, fmt)
        if key not in cache:
            by_id = inputs[tree_type][fmt]
            run = classify(list(by_id.values()), tree_type)
            assert run.exit_code == 0, run.stderr
            rows = run.by_sample()
            nodes = dict(zip(by_id, regression_nodes(tree_type), strict=True))
            cache[key] = {nodes[sid]: rows.get(sid) for sid in by_id}
        return cache[key]

    return calls
