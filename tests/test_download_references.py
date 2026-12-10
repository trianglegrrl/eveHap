"""The reference sequences are bundled, so ``evehap download`` fetches none: asking for
them is a usage error that says where they are, not a guess (TASKS.md E2, decided by the
owner 2026-12-09)."""

from __future__ import annotations

import pytest
from click.testing import CliRunner, Result

from evehap import downloads
from evehap.cli import main
from evehap.inputs import BUNDLED_REFERENCE, BUNDLED_RSRS


def _run(tmp_path, *args: str) -> Result:
    return CliRunner().invoke(main, ["download", "--outdir", str(tmp_path), *args])


def test_only_the_mitoleaf_files_and_the_build_17_rcrs_tree_are_downloadable() -> None:
    """No reference sequence (TASKS.md E2); the Build 17 rCRS tree is E6's."""
    assert sorted(downloads.DOWNLOAD_RESOURCES) == [
        "mitoleaf-motifs",
        "mitoleaf-representatives",
        "mitoleaf-tree",
        "phylotree17-rcrs-tree",
        "phylotree17-rcrs-weights",
    ]


@pytest.mark.parametrize(
    "args",
    [
        ("--category", "reference"),
        ("--resource", "rcrs"),
        ("--resource", "rsrs"),
        ("--resource", "mitoleaf-tree", "--resource", "rcrs"),
        ("--category", "reference", "--check-updates"),
    ],
    ids=["category", "rcrs", "rsrs", "with-another", "check-updates"],
)
def test_asking_for_a_reference_is_a_usage_error(tmp_path, args: tuple[str, ...]) -> None:
    assert _run(tmp_path, *args).exit_code == 2


@pytest.mark.parametrize("args", [("--category", "reference"), ("--resource", "rsrs")])
def test_the_refusal_says_where_the_bundled_references_are(tmp_path, args: tuple[str, ...]) -> None:
    result = _run(tmp_path, *args)
    assert "the reference sequences are bundled with eveHap, not downloaded" in result.stderr
    assert str(BUNDLED_REFERENCE) in result.stderr
    assert str(BUNDLED_RSRS) in result.stderr


def test_the_refusal_downloads_nothing(tmp_path) -> None:
    outdir = tmp_path / "out"
    _run(outdir, "--resource", "rcrs")
    assert not outdir.exists()


def test_list_says_the_references_are_bundled(tmp_path) -> None:
    result = _run(tmp_path, "--list")
    assert result.exit_code == 0, result.output
    assert f"[reference] bundled with eveHap, not downloaded: {BUNDLED_REFERENCE}" in result.stdout


def test_version_s_example_uses_no_downloaded_reference() -> None:
    output = CliRunner().invoke(main, ["version"]).output
    assert "evehap_data/rCRS.fasta" not in output


def test_download_help_names_no_downloaded_reference() -> None:
    output = CliRunner().invoke(main, ["download", "--help"]).output
    assert "rCRS.fasta" not in output
