"""A BAM whose header is damaged, and an OSError that is not damage.

A BAM cut inside its header but given an end-of-file marker made pysam print
``Exception ignored in: ... AlignmentFile.__dealloc__`` and a traceback on stderr before
the plain message, in ``classify``, ``info`` and ``damage``. And an OSError the caller
raises while a BAM is open (an output pipe closing) must pass through as it is, not be
reported as a damaged BAM."""

from __future__ import annotations

import errno
import os
import subprocess
import sys
from pathlib import Path

import pytest

from evehap.adapters.alignments import open_alignments

GOOD_BAM = Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam"
#: The empty BGZF block that ends a BAM (SAM specification, 4.1.2)
BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
#: Bytes of the good BAM kept: inside its header
HEADER_BYTES_KEPT = 1000


def _cut_header_bam(tmp_path: Path) -> Path:
    path = tmp_path / "cut-header.bam"
    path.write_bytes(GOOD_BAM.read_bytes()[:HEADER_BYTES_KEPT] + BGZF_EOF)
    return path


@pytest.mark.parametrize("command", [["classify", "-q"], ["info"], ["damage"]])
def test_a_bam_with_a_damaged_header_prints_no_traceback(
    tmp_path: Path, command: list[str]
) -> None:
    path = _cut_header_bam(tmp_path)
    env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1"}
    run = subprocess.run(
        [sys.executable, "-m", "evehap.cli", *command, str(path)],
        capture_output=True,
        text=True,
        env=env,
        check=False,
    )
    assert run.returncode == 1, run.stderr
    assert "Traceback" not in run.stderr
    assert "Exception ignored" not in run.stderr
    assert "OSError" not in run.stderr
    assert "Closing failed" not in run.stderr
    assert "header is damaged or truncated" in run.stderr + run.stdout


def test_an_oserror_the_caller_raises_while_a_bam_is_open_passes_through() -> None:
    with pytest.raises(BrokenPipeError) as raised:
        with open_alignments(str(GOOD_BAM)) as bam:
            next(bam.fetch(until_eof=True))
            raise BrokenPipeError(errno.EPIPE, "Broken pipe")
    assert raised.value.errno == errno.EPIPE
    assert "damaged" not in str(raised.value)
