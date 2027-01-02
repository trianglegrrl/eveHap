"""A run of the command that cannot end until the test lets it (TASKS.md R29, R30).

A test that signals a run has to know the run is still going when the signal arrives. A
run long enough "for seconds" is a race: on a loaded machine the run ended first, once.
Here the run is held instead: its stderr is a pipe, it says several times more than a
pipe holds, and the test stops reading once the first row is said. The parent then waits
in its write, with rows still to give, until the test reads the rest
(``Popen.communicate``) or ends it.
"""

from __future__ import annotations

from pathlib import Path

#: The most a pipe holds before a write to it waits: 64 KiB on Linux and on macOS
PIPE_HOLDS = 65536
#: Rows of the held HSD file. Each says about 250 bytes on stderr, a warning and its call
HELD_ROWS = 2000
#: A polymorphism no reader takes: every row warns of it, by the file's whole path
UNREAD = "unread"
#: What says on stderr that a row has been given
ROW_SAID = "→"


def write_held_hsd(path: Path) -> str:
    """An HSD file of ``HELD_ROWS`` rows, each of haplogroup H's variants and one
    polymorphism that is skipped with a warning. Made up: no one's genotypes."""
    variants = ["73G", "263G", "750G", "1438G", "4769G", "8860G", "15326G"]
    skipped = [f"{UNREAD}{number}" for number in range(12)]
    rows = ["SampleID\tRange\tHaplogroup\tPolymorphisms"]
    rows += [
        "\t".join([f"held{number:05d}", "1-16569", "?", *variants, *skipped])
        for number in range(HELD_ROWS)
    ]
    path.write_text("\n".join(rows) + "\n")
    return str(path)
