"""What ``evehap download`` says when it fails (review-y): a refused tree names its fault
as ``--tree`` would, and a JSON body nested too deeply to read is refused, not a
traceback. A local HTTP server only (127.0.0.1)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from tests.test_download_bodies import serve  # noqa: F401  (a fixture)
from tests.test_download_failures import _download

#: A tree whose first child has no name
UNNAMED_CHILD = json.dumps({"name": "mt-MRCA", "children": [{"HG": "263G"}]}).encode()
#: Deeper than Python's JSON reader can go
TOO_DEEP = b"[" * 100_000


def test_a_refused_tree_names_its_fault(serve, tmp_path: Path) -> None:  # noqa: F811
    serve({"mitoleaf_tree.json": (200, UNNAMED_CHILD, None)})
    result = _download(tmp_path, "mitoleaf-tree")
    assert result.exit_code == 1, result.output
    assert "node children[0] has no 'name'" in result.stderr
    assert not (tmp_path / "mitoleaf_tree.json").exists()


@pytest.mark.parametrize(
    ("resource", "filename"),
    [("mitoleaf-tree", "mitoleaf_tree.json"), ("mitoleaf-motifs", "mitoleaf_motifs.json")],
)
def test_a_json_body_nested_too_deeply_is_refused(
    serve, tmp_path: Path, resource: str, filename: str  # noqa: F811
) -> None:
    serve({filename: (200, TOO_DEEP, None)})
    result = _download(tmp_path, resource)
    assert not isinstance(result.exception, RecursionError)
    assert result.exit_code == 1, result.output
    assert "not the expected format" in result.stderr
    assert not (tmp_path / filename).exists()
