"""``evehap download --url .../package.zip`` keeps the ``weights.txt`` that lies beside the
tree in the archive, and ``classify --tree`` scores the tree with it (TASKS.md H12,
``docs/design/tree-own-weights.md``).

The package is the hand-written tree and weights of ``tests/fixtures/own_weights``, whose
README works out that the sample ``between`` is ``P1`` with the tree's weights and ``P2``
with every mutation weighing the same.
"""

# ruff: noqa: F811
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from tests.test_download_url import Site, _download, _zip, site  # noqa: F401

MADE = Path(__file__).resolve().parent / "fixtures" / "own_weights"
TREE, WEIGHTS, SAMPLES = (MADE / n for n in ("tree.xml", "weights.txt", "samples.hsd"))
WEIGHTS_SHA256 = hashlib.sha256(WEIGHTS.read_bytes()).hexdigest()


def _package(**more: bytes) -> bytes:
    return _zip({"tree.xml": TREE.read_bytes(), "weights.txt": WEIGHTS.read_bytes(), **more})


@pytest.fixture
def stored(site: Site, tmp_path: Path) -> Path:
    """The package downloaded to a directory: the tree's path there."""
    site.replies["made.zip"] = (200, _package(), None)
    result = _download(tmp_path / "data", "--url", site.url("made.zip"))
    assert result.exit_code == 0, result.output
    return tmp_path / "data" / "made.xml"


def _manifest(tree: Path) -> dict:
    manifest: dict = json.loads(tree.with_name(tree.name + ".manifest.json").read_text())
    return manifest


def _classify(tree: str | Path, *args: str) -> Result:
    command = ["classify", str(SAMPLES), "--output-format", "json", "-q"]
    return CliRunner().invoke(main, [*command, "--tree", str(tree), "--root", "rcrs", *args])


def _between(result: Result) -> dict:
    assert result.exit_code == 0, result.output
    rows: list[dict] = json.loads(result.stdout)
    return next(row for row in rows if row["sample_id"] == "between")


# --- download -------------------------------------------------------------------------------


def test_the_weights_beside_the_tree_are_saved_under_the_tree_s_name(stored: Path) -> None:
    assert (stored.parent / "made.weights.txt").read_bytes() == WEIGHTS.read_bytes()


def test_the_manifest_records_the_weights_file(stored: Path) -> None:
    assert _manifest(stored)["weights_file"] == "made.weights.txt"


def test_the_manifest_records_the_weights_sha256(stored: Path) -> None:
    assert _manifest(stored)["weights_sha256"] == WEIGHTS_SHA256


def test_the_manifest_records_the_weights_member(stored: Path) -> None:
    assert _manifest(stored)["weights_member"] == "weights.txt"


def test_download_says_the_weights_were_saved(site: Site, tmp_path: Path) -> None:
    site.replies["made.zip"] = (200, _package(), None)
    result = _download(tmp_path, "--url", site.url("made.zip"))
    assert f"weights sha256 {WEIGHTS_SHA256}" in result.output


def test_an_archive_without_weights_saves_none(site: Site, tmp_path: Path) -> None:
    site.replies["bare.zip"] = (200, _zip({"tree.xml": TREE.read_bytes()}), None)
    _download(tmp_path, "--url", site.url("bare.zip"))
    written = sorted(p.name for p in tmp_path.iterdir())
    assert written == ["bare.xml", "bare.xml.manifest.json"]


def test_an_archive_without_weights_records_none(site: Site, tmp_path: Path) -> None:
    site.replies["bare.zip"] = (200, _zip({"tree.xml": TREE.read_bytes()}), None)
    _download(tmp_path, "--url", site.url("bare.zip"))
    assert "weights_file" not in _manifest(tmp_path / "bare.xml")


def test_weights_in_another_directory_of_the_archive_are_not_the_tree_s(
    site: Site, tmp_path: Path
) -> None:
    members = {"a/tree.xml": TREE.read_bytes(), "b/weights.txt": WEIGHTS.read_bytes()}
    site.replies["apart.zip"] = (200, _zip(members), None)
    _download(tmp_path, "--url", site.url("apart.zip"))
    assert not (tmp_path / "apart.weights.txt").exists()


def test_weights_beside_the_tree_in_a_directory_of_the_archive_are_saved(
    site: Site, tmp_path: Path
) -> None:
    members = {"pack/tree.xml": TREE.read_bytes(), "pack/weights.txt": WEIGHTS.read_bytes()}
    site.replies["deep.zip"] = (200, _zip(members), None)
    _download(tmp_path, "--url", site.url("deep.zip"))
    assert _manifest(tmp_path / "deep.xml")["weights_member"] == "pack/weights.txt"


def test_weights_that_fail_the_check_fail_the_download(site: Site, tmp_path: Path) -> None:
    members = {"tree.xml": TREE.read_bytes(), "weights.txt": b"73G\t-5\n"}
    site.replies["bad.zip"] = (200, _zip(members), None)
    result = _download(tmp_path, "--url", site.url("bad.zip"))
    assert (result.exit_code, "weights.txt" in result.output, "line 1" in result.output) == (
        1,
        True,
        True,
    )


def test_weights_that_fail_the_check_save_nothing(site: Site, tmp_path: Path) -> None:
    members = {"tree.xml": TREE.read_bytes(), "weights.txt": b"73G\t-5\n"}
    site.replies["bad.zip"] = (200, _zip(members), None)
    _download(tmp_path, "--url", site.url("bad.zip"))
    assert list(tmp_path.iterdir()) == []


def test_a_package_whose_weights_were_removed_is_not_reported_as_there(
    site: Site, stored: Path
) -> None:
    (stored.parent / "made.weights.txt").unlink()
    result = _download(stored.parent, "--url", site.url("made.zip"))
    assert (result.exit_code, "--force" in result.output) == (1, True)


def test_force_fetches_the_removed_weights_again(site: Site, stored: Path) -> None:
    (stored.parent / "made.weights.txt").unlink()
    _download(stored.parent, "--url", site.url("made.zip"), "--force")
    assert (stored.parent / "made.weights.txt").read_bytes() == WEIGHTS.read_bytes()


def test_a_file_of_the_weights_name_is_not_overwritten(site: Site, tmp_path: Path) -> None:
    site.replies["made.zip"] = (200, _package(), None)
    (tmp_path / "made.weights.txt").write_text("mine\n")
    _download(tmp_path, "--url", site.url("made.zip"))
    assert (tmp_path / "made.weights.txt").read_text() == "mine\n"


def test_a_package_kept_whole_is_not_downloaded_again(site: Site, stored: Path) -> None:
    asked = len(site.asked)
    _download(stored.parent, "--url", site.url("made.zip"))
    assert len(site.asked) == asked


# --- classify -------------------------------------------------------------------------------


def test_the_tree_is_scored_with_the_weights_its_manifest_records(stored: Path) -> None:
    assert _between(_classify(stored))["haplogroup"] == "P1"


def test_the_rows_record_the_recorded_weights_sha256(stored: Path) -> None:
    assert _between(_classify(stored))["provenance"]["weights_sha256"] == WEIGHTS_SHA256


def test_the_rows_options_name_the_weights_file_read(stored: Path) -> None:
    options = _between(_classify(stored))["provenance"]["options"].split(";")
    assert f"weights={stored.parent / 'made.weights.txt'}" in options


def test_a_tree_found_by_name_is_scored_with_its_recorded_weights(
    stored: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("EVEHAP_DATA_DIR", str(stored.parent))
    monkeypatch.chdir(stored.parent.parent)
    assert _between(_classify("made.xml"))["haplogroup"] == "P1"


def test_weights_none_comes_before_the_recorded_weights(stored: Path) -> None:
    assert _between(_classify(stored, "--weights", "none"))["haplogroup"] == "P2"


def test_a_weights_file_given_comes_before_the_recorded_weights(
    stored: Path, tmp_path: Path
) -> None:
    flat = tmp_path / "flat.txt"
    flat.write_text(WEIGHTS.read_text().replace("10.0", "5.0").replace("1.0", "5.0"))
    assert _between(_classify(stored, "--weights", str(flat)))["haplogroup"] == "P2"


def test_recorded_weights_that_have_changed_exit_3(stored: Path) -> None:
    weights = stored.parent / "made.weights.txt"
    weights.write_text(weights.read_text().replace("10.0", "5.0"))
    result = _classify(stored)
    assert (result.exit_code, "is not the weights file downloaded with" in result.stderr) == (
        3,
        True,
    )


def test_recorded_weights_that_have_changed_write_no_row(stored: Path) -> None:
    weights = stored.parent / "made.weights.txt"
    weights.write_text(weights.read_text().replace("10.0", "5.0"))
    assert _classify(stored).stdout == ""


def test_recorded_weights_that_are_gone_exit_3(stored: Path) -> None:
    (stored.parent / "made.weights.txt").unlink()
    result = _classify(stored)
    assert (result.exit_code, "made.weights.txt" in result.stderr) == (3, True)


def test_a_manifest_cannot_name_a_weights_file_elsewhere(stored: Path, tmp_path: Path) -> None:
    """The weights file is the one named after the tree, whatever the manifest says."""
    flat = tmp_path / "flat.txt"
    flat.write_text(WEIGHTS.read_text().replace("10.0", "5.0").replace("1.0", "5.0"))
    manifest = stored.with_name(stored.name + ".manifest.json")
    edited = {
        **json.loads(manifest.read_text()),
        "weights_file": str(flat),
        "weights_sha256": hashlib.sha256(flat.read_bytes()).hexdigest(),
    }
    manifest.write_text(json.dumps(edited))
    assert _classify(stored).exit_code == 3


def test_the_recorded_weights_are_said_unless_quiet(stored: Path) -> None:
    command = ["classify", str(SAMPLES), "--tree", str(stored), "--root", "rcrs"]
    result = CliRunner().invoke(main, command)
    weights = stored.parent / "made.weights.txt"
    assert f"(a custom tree, with the weights downloaded with it, {weights})" in result.stderr
