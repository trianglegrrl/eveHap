"""A downloaded tree is found without its path (TASKS.md H11): ``evehap download`` without
``--outdir`` writes to the data directory, ``classify --tree-type mitoleaf`` without
``--tree`` reads the pinned tree there, and ``--tree NAME`` reads the file of that name
there. Nothing is picked silently: only the pinned tree is found by type, an existing
path always wins, and stderr says which file was found.

The trees are hand-written or the 56-node public mitoLeaf fragment; no network.
"""

from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap import data_dir as data_dir_module
from evehap import download_pins, tree_store
from evehap.cli import main
from evehap.data_dir import DATA_DIR_ENV, NoDataDirectory, data_dir
from tests.test_download_bodies import serve  # noqa: F401 (a fixture)
from tests.test_download_failures import CSV
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta

FRAGMENT = Path(__file__).resolve().parent / "fixtures" / "mitoleaf" / "tree-fragment.json"
PINNED_NAME = "mitoleaf_tree.json"
OTHER_NAME = "mitoleaf_tree.0a1b2c3d4e5f.json"


@pytest.fixture
def store(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """An empty data directory, named by EVEHAP_DATA_DIR."""
    directory = tmp_path / "store"
    directory.mkdir()
    monkeypatch.setenv(DATA_DIR_ENV, str(directory))
    return directory


@pytest.fixture
def pinned(monkeypatch: pytest.MonkeyPatch) -> None:
    """The 56-node fragment stands in for the pinned tree: its sha256 is the pin."""
    digest = hashlib.sha256(FRAGMENT.read_bytes()).hexdigest()
    monkeypatch.setattr(tree_store, "MITOLEAF_TREE_SHA256", digest)
    monkeypatch.setitem(download_pins.DOWNLOAD_RESOURCES["mitoleaf-tree"], "sha256", digest)


@pytest.fixture
def fasta(tmp_path: Path) -> Path:
    return write_fasta(tmp_path / "hv.fasta", [("s", haplotype("rcrs", "HV").sequence())])


def _classify(fasta: Path, *args: str) -> Result:
    return CliRunner().invoke(main, ["classify", str(fasta), "--output-format", "json", *args])


def _no_home(monkeypatch: pytest.MonkeyPatch) -> None:
    """No variable and no home directory, as in a container."""

    def no_home(cls: type) -> Path:
        raise RuntimeError("Could not determine home directory.")

    monkeypatch.delenv(DATA_DIR_ENV, raising=False)
    monkeypatch.delenv("XDG_DATA_HOME", raising=False)
    monkeypatch.setattr(data_dir_module.sys, "platform", "linux")
    monkeypatch.setattr(data_dir_module.Path, "home", classmethod(no_home))


def test_the_environment_variable_names_the_data_directory(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setenv(DATA_DIR_ENV, str(tmp_path / "here"))
    assert data_dir() == tmp_path / "here"


def test_xdg_data_home_is_used_without_the_variable(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.delenv(DATA_DIR_ENV, raising=False)
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "xdg"))
    assert data_dir() == tmp_path / "xdg" / "evehap"


def test_the_home_directory_is_the_last_resort(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.delenv(DATA_DIR_ENV, raising=False)
    monkeypatch.delenv("XDG_DATA_HOME", raising=False)
    monkeypatch.setattr(data_dir_module.sys, "platform", "linux")
    monkeypatch.setattr(data_dir_module.Path, "home", classmethod(lambda cls: tmp_path))
    assert data_dir() == tmp_path / ".local" / "share" / "evehap"


def test_no_home_directory_is_an_error_naming_the_variable(monkeypatch) -> None:
    _no_home(monkeypatch)
    with pytest.raises(NoDataDirectory, match=DATA_DIR_ENV):
        data_dir()


def test_download_without_outdir_writes_to_the_data_directory(
    serve, store: Path  # noqa: F811
) -> None:
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    args = ["download", "--resource", "mitoleaf-representatives"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    assert (store / "mitoleaf_representatives.csv").read_bytes() == CSV


def test_outdir_still_names_the_directory(serve, store: Path, tmp_path: Path) -> None:  # noqa: F811
    serve({"mitoleaf_representatives.csv": (200, CSV, None)})
    out = tmp_path / "out"
    args = ["download", "--outdir", str(out), "--resource", "mitoleaf-representatives"]
    CliRunner().invoke(main, args)
    assert (out / "mitoleaf_representatives.csv").read_bytes() == CSV
    assert list(store.iterdir()) == []


def test_download_without_a_data_directory_exits_2_naming_outdir(monkeypatch) -> None:
    _no_home(monkeypatch)
    result = CliRunner().invoke(main, ["download", "--resource", "mitoleaf-representatives"])
    assert result.exit_code == 2, result.output
    assert "--outdir" in result.output


def test_the_mitoleaf_tree_is_found_by_type(store: Path, fasta: Path, pinned: None) -> None:
    shutil.copy(FRAGMENT, store / PINNED_NAME)
    result = _classify(fasta, "--tree-type", "mitoleaf")
    assert result.exit_code == 0, result.output
    assert json.loads(result.stdout)[0]["haplogroup"] == "HV"


def test_the_rows_are_those_of_the_same_run_given_the_path(
    store: Path, fasta: Path, pinned: None
) -> None:
    shutil.copy(FRAGMENT, store / PINNED_NAME)
    by_name = _classify(fasta, "--tree-type", "mitoleaf")
    by_path = _classify(fasta, "--tree-type", "mitoleaf", "--tree", str(store / PINNED_NAME))
    assert by_name.stdout == by_path.stdout


def test_stderr_says_which_file_was_found(store: Path, fasta: Path, pinned: None) -> None:
    shutil.copy(FRAGMENT, store / PINNED_NAME)
    result = _classify(fasta, "--tree-type", "mitoleaf")
    assert f"found in the data directory: {store / PINNED_NAME}" in result.stderr


def test_a_missing_mitoleaf_tree_exits_3_naming_the_download_command(
    store: Path, fasta: Path
) -> None:
    result = _classify(fasta, "--tree-type", "mitoleaf")
    assert result.exit_code == 3, result.output
    assert "evehap download --resource mitoleaf-tree" in result.stderr
    assert str(store) in result.stderr


def test_another_version_is_listed_and_never_picked(store: Path, fasta: Path) -> None:
    shutil.copy(FRAGMENT, store / OTHER_NAME)
    result = _classify(fasta, "--tree-type", "mitoleaf")
    assert result.exit_code == 3, result.output
    assert f"--tree {OTHER_NAME}" in result.stderr


def test_other_versions_beside_the_pinned_one_are_said_and_not_used(
    store: Path, fasta: Path, pinned: None
) -> None:
    shutil.copy(FRAGMENT, store / PINNED_NAME)
    shutil.copy(FRAGMENT, store / OTHER_NAME)
    result = _classify(fasta, "--tree-type", "mitoleaf")
    assert json.loads(result.stdout)[0]["tree"] == str(store / PINNED_NAME)
    assert OTHER_NAME in result.stderr


def test_a_tree_is_found_by_its_file_name(store: Path, fasta: Path) -> None:
    shutil.copy(FRAGMENT, store / OTHER_NAME)
    result = _classify(fasta, "--tree", OTHER_NAME)
    assert result.exit_code == 0, result.output
    assert json.loads(result.stdout)[0]["tree"] == str(store / OTHER_NAME)
    assert f"found in the data directory: {store / OTHER_NAME}" in result.stderr


def test_an_existing_path_wins_over_the_data_directory(
    store: Path, fasta: Path, tmp_path: Path, monkeypatch
) -> None:
    shutil.copy(FRAGMENT, store / OTHER_NAME)
    work = tmp_path / "work"
    work.mkdir()
    shutil.copy(FRAGMENT, work / OTHER_NAME)
    monkeypatch.chdir(work)
    result = _classify(fasta, "--tree", OTHER_NAME)
    assert json.loads(result.stdout)[0]["tree"] == OTHER_NAME
    assert "found in the data directory" not in result.stderr


def test_a_name_with_a_directory_part_is_not_looked_up(store: Path, fasta: Path) -> None:
    (store / "sub").mkdir()
    shutil.copy(FRAGMENT, store / "sub" / OTHER_NAME)
    result = _classify(fasta, "--tree", f"sub/{OTHER_NAME}")
    assert result.exit_code == 3, result.output
    assert "Tree file not found" in result.stderr


def test_a_name_not_in_the_data_directory_says_where_it_looked(store: Path, fasta: Path) -> None:
    result = _classify(fasta, "--tree", "nothing.json")
    assert result.exit_code == 3, result.output
    assert f"nor in the data directory {store}" in result.stderr


def test_quiet_does_not_say_which_file_was_found(store: Path, fasta: Path) -> None:
    shutil.copy(FRAGMENT, store / OTHER_NAME)
    result = _classify(fasta, "-q", "--tree", OTHER_NAME)
    assert "found in the data directory" not in result.stderr


def test_without_a_data_directory_by_type_exits_3_naming_the_variable(
    monkeypatch, fasta: Path
) -> None:
    _no_home(monkeypatch)
    result = _classify(fasta, "--tree-type", "mitoleaf")
    assert result.exit_code == 3, result.output
    assert DATA_DIR_ENV in result.stderr
    assert "--tree PATH" in result.stderr


def test_list_names_the_trees_in_the_data_directory(store: Path) -> None:
    shutil.copy(FRAGMENT, store / OTHER_NAME)
    result = CliRunner().invoke(main, ["download", "--list"])
    assert result.exit_code == 0, result.output
    assert f"Trees in {store}" in result.output
    assert OTHER_NAME in result.output


def test_list_says_a_tree_without_a_manifest_is_of_unknown_source(store: Path) -> None:
    shutil.copy(FRAGMENT, store / OTHER_NAME)
    result = CliRunner().invoke(main, ["download", "--list"])
    assert "source not recorded" in result.output


def test_list_of_an_empty_directory_says_there_are_no_trees(store: Path) -> None:
    result = CliRunner().invoke(main, ["download", "--list"])
    assert "no downloaded tree" in result.output


def test_a_file_of_the_pinned_name_that_is_not_the_pinned_tree_exits_3(
    store: Path, fasta: Path
) -> None:
    """Without --tree nothing says which tree is meant but the pin: a file of that name
    with another sha256 called an H1a1 sample H, quality high, exit 0."""
    shutil.copy(FRAGMENT, store / PINNED_NAME)
    result = _classify(fasta, "--tree-type", "mitoleaf")
    assert result.exit_code == 3, result.output
    assert result.stdout == ""
    assert "is not the pinned mitoLeaf tree" in result.stderr
    assert "evehap download --resource mitoleaf-tree --force" in result.stderr


def test_the_same_file_given_as_a_path_is_read_with_a_warning(store: Path, fasta: Path) -> None:
    shutil.copy(FRAGMENT, store / PINNED_NAME)
    result = _classify(fasta, "--tree-type", "mitoleaf", "--tree", str(store / PINNED_NAME))
    assert result.exit_code == 0, result.output
    assert "is not the pinned mitoLeaf tree" in result.stderr


@pytest.mark.parametrize("extra", [(), ("--tree-type", "mitoleaf"), ("--tree-type", "rcrs")])
def test_an_empty_tree_is_a_usage_error(fasta: Path, extra: tuple[str, ...]) -> None:
    result = _classify(fasta, "--tree", "", *extra)
    assert result.exit_code == 2, result.output
    assert "--tree" in result.output
    assert "KeyError" not in result.output


def test_a_changed_tree_s_warning_is_one_line_whatever_the_manifest_holds(
    store: Path, fasta: Path
) -> None:
    shutil.copy(FRAGMENT, store / OTHER_NAME)
    hostile = "0" * 64 + "\n\tError: forged line"
    manifest = {"sha256": hostile, "source": "url", "url": "https://example.org/x"}
    (store / f"{OTHER_NAME}.manifest.json").write_text(json.dumps(manifest))
    result = _classify(fasta, "-q", "--tree", OTHER_NAME)
    warning = [line for line in result.stderr.splitlines() if "changed since" in line]
    assert len(warning) == 1
    assert "Error: forged line" in warning[0]
