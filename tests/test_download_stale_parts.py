"""Which temporary files ``evehap download`` removes as left by a killed download
(review-aa): only names it creates itself (``.<file>.<uuid hex>.part``, the metadata's
``.<file>.meta.<uuid hex>.part``, and the single ``.<file>.part`` of older versions),
and only regular files. A user's ``.F.counterpart`` or ``.F.my-notes-part`` in the
output directory was deleted. A local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import os
import time
import uuid
from pathlib import Path

from evehap import downloads
from tests.test_download_bodies import serve  # noqa: F401  (a fixture)
from tests.test_download_failures import FASTA, _download

#: A uuid4's hex, as eveHap names a temporary file
HEX = uuid.UUID(int=0x0123456789ABCDEF0123456789ABCDEF).hex

#: Names eveHap creates for rCRS.fasta: removed once stale
OURS = [
    f".rCRS.fasta.{HEX}.part",
    f".rCRS.fasta.meta.{HEX}.part",
    ".rCRS.fasta.part",
]

#: Names a user may give their own files: never removed, however old
LOOK_ALIKES = [
    ".rCRS.fasta.counterpart",
    ".rCRS.fasta.my-notes-part",
    ".rCRS.fasta.abc.part",
    ".rCRS.fasta.0123abcd.part",
    f".rCRS.fasta.{HEX}0.part",
    f".rCRS.fasta.{HEX}.part.bak",
    f".rCRS.fasta.notes.{HEX}.part",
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
    serve({"rCRS.fasta": (200, FASTA, None)})
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 0, result.output
    left = sorted(p.name for p in tmp_path.iterdir())
    assert left == sorted(LOOK_ALIKES + [".rCRS.fasta.meta", "rCRS.fasta"])


def test_a_symlink_or_directory_with_our_name_is_left(serve, tmp_path: Path) -> None:  # noqa: F811
    target = tmp_path / "target.txt"
    target.write_bytes(b"keep me")
    link = tmp_path / f".rCRS.fasta.{HEX}.part"
    link.symlink_to(target)
    folder = tmp_path / f".rCRS.fasta.meta.{HEX}.part"
    folder.mkdir()
    for path in (target, link, folder):
        _age(path)
    serve({"rCRS.fasta": (200, FASTA, None)})
    result = _download(tmp_path, "rcrs")
    assert result.exit_code == 0, result.output
    assert link.is_symlink() and folder.is_dir()
    assert target.read_bytes() == b"keep me"
