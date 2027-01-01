"""Inputs and runs shared by the tests of ``--workers`` on a FASTA and on several files
(TASKS.md R27)."""

from __future__ import annotations

import gzip
import random
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any, NamedTuple

import pytest

from evehap import inputs, workers
from evehap.adapters.fasta_placement import reverse_complement
from evehap.core.roots import rcrs_sequence
from evehap.inputs import Run
from tests.test_workers import RUN, _classifier, _InProcess

RCRS = rcrs_sequence()
FIXTURES = Path(__file__).parent / "fixtures"
#: Substitutions of H2a2a1's way down from the root and some others, 0-based index and base
SUBSTITUTIONS = ((72, "G"), (262, "G"), (749, "G"), (1437, "G"), (4768, "G"), (8859, "G"))
#: Records of the mixed FASTA: unequal in cost, so that units do not finish in order
MIXED = 70
#: Records of the plain FASTA: each the rCRS with one substitution
PLAIN = 40
#: No ``--sample-id``, no ``--include-filtered``, no BAM option, no BED (``evehap.run``)
ADAPTER_ARGS: tuple = (None, False, None, None)


def _varied(number: int) -> str:
    """The rCRS with the substitutions ``number``'s bits pick; every seventh with a base
    inserted, so that it is aligned."""
    bases = list(RCRS)
    for bit, (index, base) in enumerate(SUBSTITUTIONS):
        if number >> bit & 1:
            bases[index] = base
    sequence = "".join(bases)
    return sequence[:5000] + "A" + sequence[5000:] if number % 7 == 0 else sequence


def _record(number: int) -> tuple[str, bytes]:
    """The id and the sequence of one record of the mixed FASTA."""
    sequence = _varied(number)
    special = {
        10: "".join(random.Random(10).choice("ACGT") for _ in range(400)),  # not mtDNA
        30: sequence[100:600],  # a fragment
        40: reverse_complement(sequence),
        60: (sequence[700:] + sequence[:700]).lower(),  # written from 701
    }
    text = special.get(number, sequence).encode()
    if number == 50:
        text = text[:300] + b"\xff" + text[300:]  # a byte that is not text
    name = "twice" if number in (20, 21) else f"r{number:02d}"
    return name, text


def write_fasta(path: Path, records: Sequence[tuple[str, bytes]], compress: bool = False) -> str:
    lines = b"".join(b">" + name.encode() + b" words\n" + text + b"\n" for name, text in records)
    path.write_bytes(gzip.compress(lines) if compress else lines)
    return str(path)


def mixed_records() -> list[tuple[str, bytes]]:
    return [_record(number) for number in range(MIXED)]


def plain_records(prefix: str = "p") -> list[tuple[str, bytes]]:
    return [
        (f"{prefix}{number:02d}", (RCRS[:number] + "N" + RCRS[number + 1 :]).encode())
        for number in range(PLAIN)
    ]


class Ran(NamedTuple):
    """What one run of the command wrote and said."""

    tsv: bytes
    json: bytes
    stderr: str
    code: int


def run_command(files: Sequence[str], out: Path, *options: str) -> Ran:
    """``evehap classify`` as a user runs it, in its own process: the pool is a real one.
    Where the output went is taken out of stderr."""
    out.mkdir(exist_ok=True)
    command = [sys.executable, "-c", RUN, *[o for o in options if o == "--debug"], "classify"]
    command += [o for o in options if o != "--debug"]
    command += ["-o", str(out / "calls.tsv"), "--json-output", str(out / "calls.json"), *files]
    done = subprocess.run(command, capture_output=True, text=True, check=False)
    written = [(out / name).read_bytes() if (out / name).exists() else b"" for name in FILES]
    return Ran(written[0], written[1], done.stderr.replace(str(out), "OUT"), done.returncode)


FILES = ("calls.tsv", "calls.json")


def without_frames(stderr: str) -> str:
    """``--debug`` stderr without the frames of its tracebacks: an error raised while
    the parent reads has other frames under workers than in one process, and the same
    last line."""
    kept = [
        line
        for line in stderr.splitlines()
        if not line.startswith(("  File ", "    ", "  + ", "  | ")) or line.startswith("  Error")
    ]
    return "\n".join(kept)


class Pools:
    """Pools that run each unit here, handed out one after another as the run asks for
    a pool: the second is the one made after the first broke."""

    def __init__(self, *pools: _InProcess) -> None:
        self.todo = list(pools)
        self.made: list[_InProcess] = []

    def __call__(self, *args: Any) -> _InProcess:
        self.made.append(self.todo.pop(0) if self.todo else _InProcess())
        return self.made[-1]

    @property
    def units(self) -> int:
        return sum(pool.submitted for pool in self.made)


def classified(
    files: Sequence[str],
    count: int,
    monkeypatch: pytest.MonkeyPatch,
    pools: Pools | None = None,
    adapter_args: tuple = ADAPTER_ARGS,
    quiet: bool = False,
    dmg_filter: Any = None,
) -> Run:
    """``classify_inputs`` on ``files`` with ``count`` workers, its units run in this
    process by ``pools``."""
    classifier = _classifier()
    if count > 1:
        monkeypatch.setattr(workers, "_pool", pools or Pools())
        monkeypatch.setattr(workers, "frozen_classifier", lambda classifier: b"")
        monkeypatch.setitem(workers._STATE, "classifier", classifier)
        monkeypatch.setitem(workers._STATE, "quiet", quiet)
        monkeypatch.delitem(workers._STATE, "fasta", raising=False)
    return inputs.classify_inputs(files, "auto", adapter_args, classifier, dmg_filter, quiet, count)
