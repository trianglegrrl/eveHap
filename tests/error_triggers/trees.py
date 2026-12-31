"""The errors that --tree, --tree-type and a tree file that cannot be read cause
(TASKS.md M7)."""

from __future__ import annotations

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


def _info_bad_tree(tmp: Path) -> list[str]:
    return ["info", _write(tmp / "bad-tree.xml", "not a tree")]


TREE_TRIGGERS = [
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
