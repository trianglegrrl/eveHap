"""What a downloaded body must be, by resource: the format checks ``evehap download``
runs on a body before it replaces a file (moved out of ``evehap.downloads``, review-cc).
"""

import json
from pathlib import Path
from typing import Any, Callable, Dict, Optional, Tuple

from evehap.core.mitoleaf_json import tree_from_bytes


class DownloadFailed(Exception):
    """A download that arrived but is not the resource: cut short, empty, or another
    format (an HTML error page served with 200)."""


def _text(content: bytes) -> str:
    """``content`` as text, past a UTF-8 BOM (review-w: a FASTA with one was refused)."""
    return content.decode("utf-8-sig", errors="replace")


def _is_fasta(content: bytes) -> bool:
    """A '>' header line first, then at least one line of sequence."""
    lines = _text(content).splitlines()
    return (
        bool(lines)
        and lines[0].startswith(">")
        and any(line.strip() and not line.startswith(">") for line in lines[1:])
    )


def _json(content: bytes) -> Any:
    """``content`` parsed as JSON (``json.loads`` reads a UTF-8 BOM too); None if it is
    not JSON, which no resource is either."""
    try:
        return json.loads(content)
    except ValueError:  # JSONDecodeError and UnicodeDecodeError both are
        return None
    except RecursionError:  # nested deeper than Python's reader goes (review-y)
        return None


def _is_json(content: bytes) -> bool:
    """Parses as a JSON object or list: no resource is a bare value (review-w)."""
    return isinstance(_json(content), (dict, list))


def _is_tree_json(content: bytes) -> bool:
    """A mitoLeaf tree, as ``--tree`` reads one (``tree_from_bytes``)."""
    return _tree_json_fault(content) is None


def _tree_json_fault(content: bytes) -> Optional[str]:
    """What ``--tree`` would say is wrong with ``content`` as a mitoLeaf tree; None if
    nothing is (review-y: a refused download did not say)."""
    try:
        tree_from_bytes(content)
    except ValueError as e:
        return str(e)
    return None


def _is_motifs_json(content: bytes) -> bool:
    """An object naming at least one haplogroup, each with its motif as text."""
    data = _json(content)
    return isinstance(data, dict) and bool(data) and all(isinstance(v, str) for v in data.values())


def _is_csv(content: bytes) -> bool:
    """UTF-8 text without NUL (review-aa: gzip bytes passed) whose first line has a
    comma and is not markup."""
    try:
        text = content.decode("utf-8-sig")
    except UnicodeDecodeError:
        return False
    first = text.lstrip().partition("\n")[0]
    return "\x00" not in text and "," in first and not first.startswith("<")


#: What a resource's body must be, by its file's suffix: the check and the description
#: the refusal gives. No resource is gzipped, so no gzip magic is checked.
FORMAT_CHECKS: Dict[str, Tuple[Callable[[bytes], bool], str]] = {
    ".fasta": (_is_fasta, "a FASTA file (a '>' line, then sequence)"),
    ".json": (_is_json, "a JSON file"),
    ".csv": (_is_csv, "a CSV file (a header line with commas)"),
}

#: What a resource's body must be, by its file name, where the suffix says too little:
#: checked instead of FORMAT_CHECKS (shapes of the files mitoLeaf serves)
RESOURCE_CHECKS: Dict[str, Tuple[Callable[[bytes], bool], str]] = {
    "mitoleaf_tree.json": (_is_tree_json, "a mitoLeaf tree (a JSON object: named nodes)"),
    "mitoleaf_motifs.json": (
        _is_motifs_json,
        "mitoLeaf motifs (a JSON object giving each haplogroup's motif as text)",
    ),
}


#: What is wrong with a refused body, by its file name, where more can be said than
#: RESOURCE_CHECKS' description: the fault ``--tree`` names
FAULT_DETAILS: Dict[str, Callable[[bytes], Optional[str]]] = {
    "mitoleaf_tree.json": _tree_json_fault,
}


def check_body(filename: str, content: bytes, declared: Optional[int]) -> None:
    """Raise DownloadFailed if ``content`` is shorter than the ``declared`` length,
    empty, or not the format FORMAT_CHECKS gives for ``filename``."""
    if declared is not None and len(content) < declared:
        raise DownloadFailed(f"the server sent {len(content)} of the {declared} bytes it announced")
    if not content:
        raise DownloadFailed("the server returned an empty file")
    check = RESOURCE_CHECKS.get(filename) or FORMAT_CHECKS.get(Path(filename).suffix)
    if check is not None and not check[0](content):
        detail = FAULT_DETAILS.get(filename, lambda _: None)(content)
        raise DownloadFailed(
            "the server returned something that is not the expected format: "
            f"{filename} must be {check[1]}" + ("" if detail is None else f": {detail}")
        )
