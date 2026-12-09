"""Which temporary files ``evehap download`` removes as left by a killed download:
only names it creates itself (``.<file>.<uuid hex>.part``) or older versions created (the
metadata's ``.<file>.meta.<uuid hex>.part``, the single ``.<file>.part``),
and only regular files. A user's ``.F.counterpart`` or ``.F.my-notes-part`` in the
output directory was deleted. A local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import os
import time
import uuid
from pathlib import Path

from evehap import downloads
from tests.test_download_bodies import serve  # noqa: F401  (a fixture)
from tests.test_download_failures import CSV, _download

#: A uuid4's hex, as eveHap names a temporary file
HEX = uuid.UUID(int=0x0123456789ABCDEF0123456789ABCDEF).hex

#: Names eveHap creates for mitoleaf_representatives.csv: removed once stale
OURS = [
    f".mitoleaf_representatives.csv.{HEX}.part",
    f".mitoleaf_representatives.csv.meta.{HEX}.part",
    ".mitoleaf_representatives.csv.part",
]

#: Names a user may give their own files: never removed, however old
LOOK_ALIKES = [
    ".mitoleaf_representatives.csv.counterpart",
    ".mitoleaf_representatives.csv.my-notes-part",
    ".mitoleaf_representatives.csv.abc.part",
    ".mitoleaf_representatives.csv.0123abcd.part",
    f".mitoleaf_representatives.csv.{HEX}0.part",
    f".mitoleaf_representatives.csv.{HEX}.part.bak",
    f".mitoleaf_representatives.csv.notes.{HEX}.part",
]


def _age(path: Path) -> None:
    long_ago = time.time() - downloads.STALE_PART_SECONDS - 1
    os.utime(path, (long_ago, long_ago), follow_symlinks=False)


def test_only_stale_files_named_as_evehap_names_them_are_removed(
    serve, tmp_path: Path  # noqa: F811
) -> None:
    for name in OURS + LOOK_ALIKES:
        (tmp_path / name).write_bytes(b"keep me")
        _age(tmp_path / name)
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 0, result.output
    left = sorted(p.name for p in tmp_path.iterdir())
    assert left == sorted(LOOK_ALIKES + ["mitoleaf_representatives.csv"])


def test_a_symlink_or_directory_with_our_name_is_left(serve, tmp_path: Path) -> None:  # noqa: F811
    target = tmp_path / "target.txt"
    target.write_bytes(b"keep me")
    link = tmp_path / f".mitoleaf_representatives.csv.{HEX}.part"
    link.symlink_to(target)
    folder = tmp_path / f".mitoleaf_representatives.csv.meta.{HEX}.part"
    folder.mkdir()
    for path in (target, link, folder):
        _age(path)
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    result = _download(tmp_path, "mitoleaf-representatives")
    assert result.exit_code == 0, result.output
    assert link.is_symlink()
    assert folder.is_dir()
    assert target.read_bytes() == b"keep me"
