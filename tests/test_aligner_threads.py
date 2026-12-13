"""The aligners, and numpy under them, load only when needed and with one thread
(TASKS.md L18).

Biopython's aligner and parasail import numpy, whose OpenBLAS started a thread per core as
it loaded: on popmix-fast 44 threads and about 3 s of CPU in every ``evehap`` process, BAM
and VCF runs too, which compete with the run on a node that gives a job one CPU. eveHap does
no linear algebra, and one alignment uses one thread.

Each run here is a separate process with a finder on ``sys.meta_path`` that records, for
each watched module, OMP_NUM_THREADS when it was first asked for, so the tests hold where
parasail is not installed.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from collections.abc import Callable
from pathlib import Path
from types import ModuleType

import pytest

from evehap.adapters import aligner_threads, fasta_placement
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_indexed_vcf

FIXTURES = Path(__file__).parent / "fixtures"
BAM = FIXTURES / "ERR1341839.chrM.bam"
#: Starts the child's last line, the JSON of what it recorded
RECORD = "asked for: "

#: Runs its arguments in a child process, then prints RECORD and, for each watched module
#: asked for, OMP_NUM_THREADS at its first request
RECORDING_CHILD = f"""
import json, os, sys

WATCHED = ("parasail", "numpy", "Bio")
asked = {{}}

class Recorder:
    def find_spec(self, name, path=None, target=None):
        top = name.split(".")[0]
        if top in WATCHED and top not in asked:
            asked[top] = os.environ.get("OMP_NUM_THREADS")
        return None

sys.meta_path.insert(0, Recorder())
try:
    exec(sys.argv[1])
except SystemExit as stop:
    if stop.code:
        raise
print({RECORD!r} + json.dumps(asked))
"""


def _asked(code: str, *args: str) -> dict[str, str | None]:
    """What the child asked for, with OMP_NUM_THREADS at the time; run without one set."""
    env = {k: v for k, v in os.environ.items() if k != "OMP_NUM_THREADS"}
    run = subprocess.run(
        [sys.executable, "-c", RECORDING_CHILD, code, *args],
        capture_output=True,
        text=True,
        timeout=300,
        env=env,
    )
    assert run.returncode == 0, run.stderr
    line = run.stdout.strip().splitlines()[-1]
    recorded: dict[str, str | None] = json.loads(line.removeprefix(RECORD))
    return recorded


CLASSIFY = "sys.argv = ['evehap', *sys.argv[2:]]; from evehap.cli import main; main()"
ONE = aligner_threads.ALIGNER_THREADS


def _classify(tmp_path: Path, path: Path) -> dict[str, str | None]:
    return _asked(CLASSIFY, "classify", str(path), "-o", str(tmp_path / "out.tsv"))


def _vcf(tmp_path: Path) -> Path:
    return write_indexed_vcf(tmp_path / "s.vcf.gz", "s", haplotype("rsrs", "H2a2a1"))


def test_importing_the_cli_loads_no_aligner_and_no_numpy() -> None:
    assert _asked("import evehap.cli") == {}


def test_a_bam_run_does_not_import_parasail(tmp_path: Path) -> None:
    assert "parasail" not in _classify(tmp_path, BAM)


def test_a_bam_run_loads_numpy_only_with_one_thread(tmp_path: Path) -> None:
    assert _classify(tmp_path, BAM).get("numpy", ONE) == ONE


def test_a_vcf_run_loads_no_aligner_and_no_numpy(tmp_path: Path) -> None:
    assert _classify(tmp_path, _vcf(tmp_path)) == {}


ALIGN = (
    "from evehap.adapters import fasta_placement as f;"
    " f._local_score('ACGTACGTAC', 'TTACGTACGTACGG')"
)


def test_aligning_a_record_asks_for_parasail_with_one_thread() -> None:
    assert _asked(ALIGN)["parasail"] == ONE


def test_biopythons_aligner_loads_numpy_with_one_thread() -> None:
    code = "from evehap.adapters.aligner_threads import pairwise_aligner; pairwise_aligner()"
    assert _asked(code)["numpy"] == ONE


@pytest.fixture
def fresh(monkeypatch: pytest.MonkeyPatch) -> None:
    """parasail not yet loaded, and no OMP_NUM_THREADS of the user's."""
    monkeypatch.setattr(fasta_placement, "parasail", fasta_placement.NOT_LOADED)
    monkeypatch.delenv("OMP_NUM_THREADS", raising=False)


def _recording_import(seen: dict[str, str | None]) -> Callable[[str], ModuleType]:
    def import_module(name: str) -> ModuleType:
        seen[name] = os.environ.get("OMP_NUM_THREADS")
        return ModuleType(name)

    return import_module


def test_parasail_is_imported_with_one_openmp_thread(
    fresh: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: dict[str, str | None] = {}
    monkeypatch.setattr(fasta_placement, "import_module", _recording_import(seen))
    fasta_placement.parasail_module()
    assert seen == {"parasail": "1"}


def test_the_thread_setting_is_taken_away_after_the_import(
    fresh: None, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(fasta_placement, "import_module", _recording_import({}))
    fasta_placement.parasail_module()
    assert "OMP_NUM_THREADS" not in os.environ


def test_a_users_thread_setting_is_kept(fresh: None, monkeypatch: pytest.MonkeyPatch) -> None:
    seen: dict[str, str | None] = {}
    monkeypatch.setenv("OMP_NUM_THREADS", "8")
    monkeypatch.setattr(fasta_placement, "import_module", _recording_import(seen))
    fasta_placement.parasail_module()
    assert seen == {"parasail": "8"}


def test_parasail_is_imported_once(fresh: None, monkeypatch: pytest.MonkeyPatch) -> None:
    seen: dict[str, str | None] = {}
    calls: list[str] = []
    record = _recording_import(seen)

    def counting(name: str) -> ModuleType:
        calls.append(name)
        module: ModuleType = record(name)
        return module

    monkeypatch.setattr(fasta_placement, "import_module", counting)
    fasta_placement.parasail_module()
    fasta_placement.parasail_module()
    assert calls == ["parasail"]


@pytest.mark.parametrize("error", [ImportError, OSError])
def test_without_a_working_parasail_biopython_aligns(
    fresh: None, monkeypatch: pytest.MonkeyPatch, error: type[Exception]
) -> None:
    def failing(name: str) -> ModuleType:
        raise error(name)

    monkeypatch.setattr(fasta_placement, "import_module", failing)
    assert fasta_placement.parasail_module() is None
