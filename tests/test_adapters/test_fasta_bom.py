"""A FASTA that starts with a UTF-8 byte order mark is read (TASKS.md H8 review).

Editors on Windows save one; its first header was read as "﻿>s1", not a header,
so the file had no samples, plain or gzipped.
"""

from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from evehap.adapters.fasta_reading import FastaRecord, _records
from evehap.formats import detect_format

BOM = "﻿".encode()
TEXT = b">s1\nACGT\n>s2\nGGCC\n"


@pytest.mark.parametrize("compress", [False, True], ids=["plain", "gzipped"])
def test_a_fasta_starting_with_a_bom_is_read(tmp_path: Path, compress: bool) -> None:
    data = BOM + TEXT
    path = tmp_path / "s.fasta"
    path.write_bytes(gzip.compress(data) if compress else data)
    assert list(_records(str(path))) == [
        FastaRecord("s1", "ACGT", None),
        FastaRecord("s2", "GGCC", None),
    ]


def test_a_bom_fasta_under_another_name_is_told_by_content(tmp_path: Path) -> None:
    path = tmp_path / "s.txt"
    path.write_bytes(BOM + TEXT)
    assert detect_format(str(path)) == "fasta"
