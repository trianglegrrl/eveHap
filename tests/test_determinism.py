"""The same input gives byte-identical output in every run (TASKS.md G6, G13).

Python salts string hashes per process (PYTHONHASHSEED), so iterating a set of
(position, state) pairs visits them in a different order in each run. A float sum taken in
that order can differ in its last bit, and a score of 1.0 can come out as
0.9999999999999999: a different JSON value, and across a quality threshold a different
label. Each run here is a separate process with its own hash seed.
"""

from __future__ import annotations

import os
import random
import subprocess
import sys
from pathlib import Path

import pytest

from tests.truth.bam_writer import write_bam
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta, write_hsd, write_indexed_vcf

HASH_SEEDS = ("1", "2", "3", "4")
#: A node and a share of its FASTA left unmasked that gave seed-dependent output: the
#: reviewer's s01385 (G2a1, 50% shown) printed 0.7000 "medium" under some seeds and
#: 0.7000 "low" under others
MASKED_NODE, SHOWN = "G2a1", 0.5
MASK_SEEDS = range(6)
#: Positions of a consumer-array export: every 40th position
ARRAY_STEP = 40


def _masked(sequence: str, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(base if rng.random() < SHOWN else "N" for base in sequence)


def _write_array(path: Path, sequence: str) -> Path:
    lines = ["# rsid\tchromosome\tposition\tgenotype"]
    lines += [f"rs{pos}\tMT\t{pos}\t{sequence[pos - 1]}" for pos in range(1, 16570, ARRAY_STEP)]
    path.write_text("\n".join(lines) + "\n")
    return path


def _inputs(tmp_path: Path, tree_type: str) -> list:
    hap = haplotype(tree_type, MASKED_NODE)
    masked = [(f"m{seed}", _masked(hap.sequence(), seed)) for seed in MASK_SEEDS]
    return [
        write_fasta(tmp_path / "masked.fasta", masked),
        write_indexed_vcf(tmp_path / "s.vcf.gz", "vcf", hap),
        write_hsd(tmp_path / "s.hsd", [("hsd", hap)], "16024-16569;1-576"),
        write_bam(tmp_path / "s.bam", hap, depth=2),
        _write_array(tmp_path / "s.txt", hap.sequence()),
    ]


def _classify_json(inputs: list, tree_type: str, seed: str) -> str:
    code = "from evehap.cli import main; main()"
    args = [sys.executable, "-c", code, "classify", *map(str, inputs)]
    args += ["--tree-type", tree_type, "-q", "--output-format", "json"]
    env = {**os.environ, "PYTHONHASHSEED": seed}
    run = subprocess.run(args, capture_output=True, text=True, check=False, env=env)
    assert run.returncode == 0, run.stderr
    return run.stdout


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_json_output_is_byte_identical_under_every_hash_seed(tmp_path, tree_type):
    inputs = _inputs(tmp_path, tree_type)
    outputs = {seed: _classify_json(inputs, tree_type, seed) for seed in HASH_SEEDS}
    first = outputs[HASH_SEEDS[0]]
    differing = [seed for seed, out in outputs.items() if out != first]
    if differing:
        pytest.fail(f"JSON under PYTHONHASHSEED={differing} differs from seed {HASH_SEEDS[0]}")
