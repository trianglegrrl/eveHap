"""An input that is not a regular file (a named pipe here) is refused at once, with a row
error and exit 1, instead of hanging while a reader waits for a writer that never
comes. eveHap does not read standard input."""

from __future__ import annotations

import json
import os
import threading
from collections.abc import Iterator
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main

#: Seconds after which the test keeps opening the pipe's writing end and closing it, so
#: that a reader blocked on it (each time it is opened) gets end-of-file and the test
#: ends instead of hanging
UNBLOCK_AFTER = 5.0
UNBLOCK_EVERY = 0.2

pytestmark = pytest.mark.skipif(not hasattr(os, "mkfifo"), reason="no named pipes")


def _unblock(fifo: Path, stop: threading.Event) -> None:
    if stop.wait(UNBLOCK_AFTER):
        return
    while not stop.wait(UNBLOCK_EVERY):
        try:
            os.close(os.open(fifo, os.O_WRONLY | os.O_NONBLOCK))
        except OSError:  # no reader: nothing blocked on it
            pass


@pytest.fixture
def fifo(tmp_path: Path, request: pytest.FixtureRequest) -> Iterator[Path]:
    path = tmp_path / f"pipe{request.param}"
    os.mkfifo(path)
    stop = threading.Event()
    threading.Thread(target=_unblock, args=(path, stop), daemon=True).start()
    yield path
    stop.set()


@pytest.mark.parametrize("fifo", [".hsd", ".bam", ".vcf", ".fasta"], indirect=True)
def test_classify_refuses_a_named_pipe(fifo: Path) -> None:
    args = ["classify", str(fifo), "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 1, result.output
    (row,) = json.loads(result.stdout)
    assert (
        row["error"]
        == f"{fifo}: not a regular file (a pipe, socket or device); save the data to a file and give that"
    )


@pytest.mark.parametrize("fifo", [".hsd"], indirect=True)
def test_info_refuses_a_named_pipe(fifo: Path) -> None:
    result = CliRunner().invoke(main, ["info", str(fifo)])
    assert result.exit_code == 1, result.output
    assert (
        f"{fifo}: not a regular file (a pipe, socket or device); save the data to a file and give that"
        in result.stderr
    )


@pytest.mark.parametrize("fifo", [".bam"], indirect=True)
def test_damage_refuses_a_named_pipe_saying_what_it_is(fifo: Path) -> None:
    """Damage said "BAM file not found" for a file that exists."""
    result = CliRunner().invoke(main, ["damage", str(fifo)])
    assert result.exit_code == 1, result.output
    assert (
        f"{fifo}: not a regular file (a pipe, socket or device); save the data to a file and give that"
        in result.stderr
    )
    assert "not found" not in result.stderr


def test_damage_refuses_a_directory_saying_what_it_is(tmp_path: Path) -> None:
    directory = tmp_path / "dir.bam"
    directory.mkdir()
    result = CliRunner().invoke(main, ["damage", str(directory)])
    assert result.exit_code == 1, result.output
    assert f"{directory}: is a directory, not an input file" in result.stderr
    assert "not found" not in result.stderr
