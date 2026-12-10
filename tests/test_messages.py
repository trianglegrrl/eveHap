"""``evehap.messages.say`` prints a stderr line without click, byte for byte as
``click.echo(line, err=True)`` did (TASKS.md I1)."""

from __future__ import annotations

import os
import subprocess
import sys

import pytest

#: A progress line with the one non-ASCII character eveHap prints, and a plain one
LINES = ["  → H1 (score: 0.9000, quality: high)", "Processing: a.bam"]


def _stderr(printer: str, encoding: str) -> bytes:
    code = (
        "import sys\n"
        f"lines = {LINES!r}\n"
        "if sys.argv[1] == 'click':\n"
        "    import click\n"
        "    for line in lines: click.echo(line, err=True)\n"
        "else:\n"
        "    from evehap.messages import say\n"
        "    for line in lines: say(line)\n"
    )
    env = {**os.environ, "PYTHONIOENCODING": encoding}
    done = subprocess.run(
        [sys.executable, "-c", code, printer], capture_output=True, env=env, check=True
    )
    return done.stderr


@pytest.mark.parametrize("encoding", ["utf-8", "ascii", "latin-1"])
def test_say_writes_what_click_echo_wrote(encoding: str) -> None:
    assert _stderr("say", encoding) == _stderr("click", encoding)
