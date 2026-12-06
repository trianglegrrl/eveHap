"""The metadata ``evehap download`` keeps beside each file it saved (ETag, Last-Modified,
Content-Length, when): written whole or not at all, read back for ``--check-updates``
(moved out of ``evehap.downloads``, review-cc).
"""

import json
import os
import uuid
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import click


def meta_path(dest: Path) -> Path:
    """Where the metadata of ``dest`` is kept."""
    return dest.parent / f".{dest.name}.meta"


def save_metadata(dest: Path, metadata: dict) -> None:
    """Save download metadata alongside the file."""
    from datetime import datetime

    saved = {**metadata, "downloaded_at": datetime.now().isoformat()}
    meta = meta_path(dest)
    part = meta.with_name(f"{meta.name}.{uuid.uuid4().hex}.part")
    try:  # whole or not at all, as the file it describes (review-y)
        with open(part, "x", encoding="utf-8") as f:
            json.dump(saved, f, indent=2)
        os.replace(part, meta)
    finally:
        part.unlink(missing_ok=True)


def record_metadata(name: str, dest: Path, metadata: dict) -> None:
    """Save the metadata of ``dest``, just replaced; if that fails, the download still
    succeeded (review-w: it was reported as failed with the new file in place), so say
    so and remove the old metadata, which describes the file replaced."""
    try:
        save_metadata(dest, metadata)
    except KeyboardInterrupt:
        drop_metadata(dest)
        raise InterruptedAfterSaving from None
    except OSError as e:
        reason = e.strerror or str(e) or type(e).__name__
        click.echo(
            f"  ! {name}: downloaded, but its metadata could not be saved ({reason}); "
            "--check-updates will report it as needing an update",
            err=True,
        )
        drop_metadata(dest)


def drop_metadata(dest: Path) -> None:
    """Remove the metadata of ``dest``, which describes the file just replaced; if that
    fails, the caller's message already stands."""
    try:
        meta_path(dest).unlink(missing_ok=True)
    except OSError:
        pass


class InterruptedAfterSaving(KeyboardInterrupt):
    """Ctrl-C after a download's new file was moved into place, while its metadata was
    saved: the old file is gone, unlike a Ctrl-C earlier (review-y)."""


def load_metadata(dest: Path) -> Dict[str, Any]:
    """Load saved metadata for a file: empty if there is none or it cannot be read."""
    return read_metadata(dest)[0]


def read_metadata(dest: Path) -> Tuple[Dict[str, Any], Optional[str]]:
    """The saved metadata of ``dest`` (empty if there is none), and why it could not be
    read, if it could not: then it is empty too (review-y: a file cut short raised)."""
    meta_file = meta_path(dest)
    if not meta_file.exists():
        return {}, None
    try:
        with open(meta_file, encoding="utf-8") as f:
            data = json.load(f)
    except OSError as e:
        return {}, e.strerror or type(e).__name__
    except (ValueError, RecursionError):  # JSONDecodeError and UnicodeDecodeError are
        return {}, "it is not JSON"
    if not isinstance(data, dict):
        return {}, "it is not a JSON object"
    return data, None
