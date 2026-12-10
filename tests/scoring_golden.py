"""The rows of ``tests/fixtures/scoring_golden.json`` and how they are made (TASKS.md F2).

``tests/test_scoring_cache.py`` checks that eveHap still writes these rows. To record them,
run this file with the eveHap to record on ``PYTHONPATH``, as a ``git archive`` copy of the
base commit, never the branch under test:

    mkdir -p /tmp/base && git archive BASE | tar -x -C /tmp/base
    PYTHONPATH=/tmp/base python tests/scoring_golden.py tests/fixtures/scoring_golden.json

Run as a file, it imports ``evehap`` and ``tests.truth`` from ``PYTHONPATH`` and reads the
inputs beside it. Record again only on a commit whose CHANGELOG lists the calls it moves under
``### Results change``, at that commit's base, and update the sha256 and size in
``tests/fixtures/README.md``.
"""

from __future__ import annotations

import json
import sys
import tempfile
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main
from tests.truth.bam_writer import write_mixed_bam
from tests.truth.haplotype import all_haplotypes

FIXTURES = Path(__file__).resolve().parent / "fixtures"
TREES = ("rcrs", "rsrs", "rcrs17")
#: One sample of each kind of input, by kind: its file and the --sample-id it needs (None
#: for a BAM, which holds one sample and refuses the option). Europe01 shows only the control
#: region and carries an insertion; HG00543 backs off on rcrs and not on rsrs.
SAMPLES = {
    "hsd": (FIXTURES / "synthetic_samples.hsd", "Europe01"),
    "fasta": (FIXTURES / "golden" / "1kg_phase3_chrMT_golden.fasta.gz", "HG00543"),
    "bam": (FIXTURES / "ERR1341839.chrM.bam", None),
}
#: The key of the simulated mixed BAM's row, on rcrs only
MIXED = "rcrs/mixed"


def keys() -> list[str]:
    """The fixture rows' keys, ``tree/kind``."""
    return [f"{tree}/{kind}" for tree in TREES for kind in SAMPLES]


def row(path: Path, tree: str, sample_id: str | None = None) -> dict:
    """The one JSON row eveHap writes for ``path`` on ``tree``, ``input`` and ``provenance``
    removed."""
    extra = [] if sample_id is None else ["--sample-id", sample_id]
    args = ["classify", str(path), "-q", "--output-format", "json", "--tree-type", tree, *extra]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    (written,) = json.loads(result.stdout)
    return {k: v for k, v in written.items() if k not in {"input", "provenance"}}


def fixture_row(key: str) -> dict:
    """The row for a key of ``keys()``."""
    tree, kind = key.split("/")
    path, sample_id = SAMPLES[kind]
    return row(path, tree, sample_id)


def mixed_row(directory: Path) -> dict:
    """The row of a U5a1 BAM with 15% of its reads from L2a1 (seed 1), written in
    ``directory``, on rcrs."""
    haps = all_haplotypes("rcrs")
    path = directory / "mixed.bam"
    write_mixed_bam(path, haps["U5a1"], haps["L2a1"], 0.15, depth=20, read_length=50, seed=1)
    return row(path, "rcrs")


def record(out: Path) -> None:
    """Write every row, by key, to ``out``."""
    rows = {key: fixture_row(key) for key in keys()}
    with tempfile.TemporaryDirectory() as tmp:
        rows[MIXED] = mixed_row(Path(tmp))
    out.write_text(json.dumps(rows, indent=1, sort_keys=True) + "\n")


if __name__ == "__main__":
    record(Path(sys.argv[1]))
