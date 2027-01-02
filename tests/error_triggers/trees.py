"""The errors that --tree, --tree-type and a tree file that cannot be read cause
(TASKS.md M7), and a weights file given for a tree (H12)."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
from pathlib import Path

import pytest

from tests.error_triggers.base import RCRS_TREE, Trigger, _classify, _hsd, _write


def _mitoleaf_without_tree(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--tree-type", "mitoleaf")


def _mitoleaf_not_the_pinned_tree(tmp: Path) -> list[str]:
    store = Path(os.environ["EVEHAP_DATA_DIR"])
    _write(store / "mitoleaf_tree.json", '{"name": "another tree", "children": []}')
    return _classify(_hsd(tmp), "--tree-type", "mitoleaf")


def _tree_empty(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--tree", "")


def _tree_unreadable(tmp: Path) -> list[str]:
    if os.geteuid() == 0:
        pytest.skip("root reads a file whatever its mode")
    tree = tmp / "locked-tree.xml"
    shutil.copy(RCRS_TREE, tree)
    tree.chmod(0)
    return _classify(_hsd(tmp), "--tree", str(tree), "--root", "rcrs")


def _tree_not_found(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--tree", str(tmp / "missing-tree.xml"))


def _mitoleaf_with_xml(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--tree-type", "mitoleaf", "--tree", str(RCRS_TREE))


def _rcrs_with_json(tmp: Path) -> list[str]:
    tree = _write(tmp / "leaf-tree.json", "{}")
    return _classify(_hsd(tmp), "--tree-type", "rcrs", "--tree", tree)


def _tree_without_haplogroups(tmp: Path) -> list[str]:
    tree = _write(tmp / "empty-tree.xml", "<phylotree></phylotree>")
    return _classify(_hsd(tmp), "--tree", tree, "--root", "rcrs")


def _tree_not_xml(tmp: Path) -> list[str]:
    tree = _write(tmp / "bad-tree.xml", "not a tree")
    return _classify(_hsd(tmp), "--tree", tree)


def _tree_bad_json(tmp: Path) -> list[str]:
    tree = _write(tmp / "bad-tree.json", "[1, 2]")
    return _classify(_hsd(tmp), "--tree", tree)


def _tree_root_unknown(tmp: Path) -> list[str]:
    text = '<phylotree><haplogroup name="A"><details><poly>73G</poly></details></haplogroup>'
    tree = _write(tmp / "small-tree.xml", text + "</phylotree>")
    return _classify(_hsd(tmp), "--tree", tree)


MADE = Path(__file__).resolve().parent.parent / "fixtures" / "own_weights"
MADE_TREE = MADE / "tree.xml"
WEIGHTS_FIX = "give the tree's own weights file with --weights, or --weights none"


def _with_weights(tmp: Path, name: str, content: str | bytes | None) -> list[str]:
    """The hand-written tree classified with a weights file of ``content`` (None: no file)."""
    weights = tmp / name
    if content is not None:
        weights.write_bytes(content if isinstance(content, bytes) else content.encode())
    return _classify(
        _hsd(tmp), "--tree", str(MADE_TREE), "--root", "rcrs", "--weights", str(weights)
    )


def _weights_without_tree(tmp: Path) -> list[str]:
    return _classify(_hsd(tmp), "--weights", str(MADE / "weights.txt"))


def _weights_missing(tmp: Path) -> list[str]:
    return _with_weights(tmp, "missing-weights.txt", None)


def _weights_not_text(tmp: Path) -> list[str]:
    return _with_weights(tmp, "binary-weights.txt", b"73G\t5.0\n\xff\xfe\n")


def _weights_bad_line(tmp: Path) -> list[str]:
    return _with_weights(tmp, "bad-weights.txt", "73G\t5.0\n263G\t-1\n")


def _weights_twice(tmp: Path) -> list[str]:
    return _with_weights(tmp, "twice-weights.txt", "73G\t5.0\n73G\t6.0\n")


def _weights_of_another_tree(tmp: Path) -> list[str]:
    return _with_weights(tmp, "other-weights.txt", "3A\t2.0\n5C\t3.0\n")


def _recorded_weights_changed(tmp: Path) -> list[str]:
    """A tree as ``evehap download`` saves one from an archive, its weights file edited
    since."""
    tree = tmp / "stored-tree.xml"
    shutil.copy(MADE_TREE, tree)
    _write(tmp / "stored-tree.weights.txt", "73G\t5.0\n")
    manifest = {
        "file": tree.name,
        "sha256": hashlib.sha256(tree.read_bytes()).hexdigest(),
        "weights_file": "stored-tree.weights.txt",
        "weights_sha256": "0" * 64,
    }
    _write(tmp / "stored-tree.xml.manifest.json", json.dumps(manifest))
    return _classify(_hsd(tmp), "--tree", str(tree), "--root", "rcrs")


def _info_bad_tree(tmp: Path) -> list[str]:
    return ["info", _write(tmp / "bad-tree.xml", "not a tree")]


TREE_TRIGGERS = [
    Trigger(
        "weights-without-tree",
        _weights_without_tree,
        2,
        None,
        None,
        "--weights gives the weights of a --tree file",
        "give --tree, or leave --weights out",
        sites=("run.py:_check_weights",),
    ),
    Trigger(
        "weights-missing",
        _weights_missing,
        3,
        "missing-weights.txt",
        None,
        "no such file",
        WEIGHTS_FIX,
        sites=("tree_weights.py:_text", "tree_weights.py:_checked_file"),
    ),
    Trigger(
        "weights-not-text",
        _weights_not_text,
        3,
        "binary-weights.txt",
        None,
        "not UTF-8 text",
        WEIGHTS_FIX,
        sites=("tree_weights.py:checked_text", "tree_weights.py:_checked_file"),
    ),
    Trigger(
        "weights-bad-line",
        _weights_bad_line,
        3,
        "bad-weights.txt",
        "line 2",
        "a weight is a number from 1 to 10",
        WEIGHTS_FIX,
        sites=("tree_weights.py:_line_weight", "tree_weights.py:_checked_file"),
    ),
    Trigger(
        "weights-twice",
        _weights_twice,
        3,
        "twice-weights.txt",
        "line 2",
        "73G has another weight on line 1",
        WEIGHTS_FIX,
        sites=("tree_weights.py:weights_of_text", "tree_weights.py:_checked_file"),
    ),
    Trigger(
        "weights-of-another-tree",
        _weights_of_another_tree,
        3,
        "other-weights.txt",
        None,
        "names no mutation of the tree",
        WEIGHTS_FIX,
        sites=("tree_weights.py:check_fit", "cli.py:_exit_reference_data"),
    ),
    Trigger(
        "recorded-weights-changed",
        _recorded_weights_changed,
        3,
        "stored-tree.weights.txt",
        None,
        "is not the weights file downloaded with",
        "run the evehap download command again with --force",
        sites=("tree_weights.py:recorded_weights", "cli.py:_exit_reference_data"),
    ),
    Trigger(
        "tree-unreadable",
        _tree_unreadable,
        3,
        "locked-tree.xml",
        None,
        "cannot be read: Permission denied",
        "give another --tree, or leave --tree out",
        sites=("run.py:_provenance",),
    ),
    Trigger(
        "mitoleaf-without-tree",
        _mitoleaf_without_tree,
        3,
        None,
        None,
        "no mitoLeaf tree in the data directory",
        "evehap download",
        sites=("tree_store.py:_pinned_tree", "cli.py:_exit_reference_data"),
    ),
    Trigger(
        "mitoleaf-not-the-pinned-tree",
        _mitoleaf_not_the_pinned_tree,
        3,
        "mitoleaf_tree.json",
        None,
        "is not the pinned mitoLeaf tree",
        "evehap download --resource mitoleaf-tree --force",
        sites=("tree_store.py:_require_pinned", "cli.py:_exit_reference_data"),
    ),
    Trigger(
        "tree-empty",
        _tree_empty,
        2,
        None,
        None,
        "--tree is empty",
        "leave --tree out",
        sites=("run.py:check_options",),
    ),
    Trigger(
        "tree-not-found",
        _tree_not_found,
        3,
        "missing-tree.xml",
        None,
        "Tree file not found",
        "leave --tree out",
        sites=("run.py:_tree_path", "cli.py:_exit_reference_data"),
    ),
    Trigger(
        "mitoleaf-with-xml",
        _mitoleaf_with_xml,
        2,
        "tree-rcrs.xml",
        None,
        "reads a mitoLeaf JSON tree",
        "--tree-type rcrs",
        sites=("run.py:_tree_type_for",),
    ),
    Trigger(
        "rcrs-with-json",
        _rcrs_with_json,
        2,
        "leaf-tree.json",
        None,
        "reads a PhyloTree XML tree",
        "--tree-type mitoleaf",
        sites=("run.py:_tree_type_for",),
    ),
    Trigger(
        "tree-without-haplogroups",
        _tree_without_haplogroups,
        3,
        "empty-tree.xml",
        None,
        "no haplogroup defines a mutation",
        "leave --tree out",
        sites=("core/phylotree.py:Phylotree.require_polys", "run.py:_load_phylotree"),
    ),
    Trigger(
        "tree-not-xml",
        _tree_not_xml,
        3,
        "bad-tree.xml",
        None,
        "Failed to parse tree XML",
        "leave --tree out",
        sites=("core/phylotree.py:_xml_root", "run.py:_load_phylotree"),
    ),
    Trigger(
        "tree-bad-json",
        _tree_bad_json,
        3,
        "bad-tree.json",
        None,
        "not an object",
        "evehap download",
        sites=("core/mitoleaf_json.py:tree_from_bytes", "run.py:_load_phylotree"),
    ),
    Trigger(
        "info-bad-tree",
        _info_bad_tree,
        1,
        "bad-tree.xml",
        None,
        "a tree must be a PhyloTree XML file",
        "JSON file; check the file, or give another tree",
        sites=("core/phylotree.py:_xml_root", "cli.py:_info_tree"),
    ),
    Trigger(
        "tree-root-unknown",
        _tree_root_unknown,
        3,
        "small-tree.xml",
        None,
        "cannot tell whether the tree is rooted at rCRS or RSRS",
        "pass --root rcrs or --root rsrs",
        sites=("core/roots.py:choose_root", "run.py:_load_phylotree"),
    ),
]
