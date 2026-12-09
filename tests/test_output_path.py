"""``classify -o`` into a directory that does not exist, or onto a directory.

``open(output, "w")`` ran after every sample was classified and ended in an uncaught
FileNotFoundError traceback. The path is now checked when the option is parsed, before
any work, and a write that still fails is a click error naming the path.
"""

import os
from pathlib import Path

import click
import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.output.output_path import write_output

RCRS_FASTA = str(Path(__file__).parent.parent / "evehap" / "data" / "reference" / "rCRS.fasta")
USAGE_ERROR = 2


def _classify(output: Path) -> "click.testing.Result":
    return CliRunner().invoke(
        main, ["classify", RCRS_FASTA, "--tree-type", "rcrs", "-q", "-o", str(output)]
    )


def _no_work(*args: object, **kwargs: object) -> None:
    raise AssertionError("the classifier was loaded before the output path was checked")


@pytest.mark.parametrize("where", ["missing-directory", "a-directory"])
def test_a_bad_output_path_is_refused_before_any_work(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, where: str
) -> None:
    output = tmp_path / "missing" / "out.tsv" if where == "missing-directory" else tmp_path
    monkeypatch.setattr("evehap.cli._load_classifier", _no_work)
    result = _classify(output)
    assert result.exit_code == USAGE_ERROR, result.output
    assert isinstance(result.exception, SystemExit)
    assert "Traceback" not in result.output
    error_lines = [line for line in result.output.splitlines() if line.startswith("Error")]
    assert len(error_lines) == 1
    assert str(output) in error_lines[0]


def test_a_good_output_path_is_written(tmp_path: Path) -> None:
    output = tmp_path / "out.tsv"
    result = _classify(output)
    assert result.exit_code == 0, result.output
    assert "H2a2a1" in output.read_text()


AS_ROOT = hasattr(os, "geteuid") and os.geteuid() == 0
READ_ONLY_DIRECTORY = 0o500
READ_ONLY_FILE = 0o444


@pytest.mark.skipif(AS_ROOT, reason="root writes whatever the permissions say")
@pytest.mark.parametrize("where", ["read-only-directory", "read-only-file"])
def test_an_unwritable_output_path_is_refused_before_any_work(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, where: str
) -> None:
    """A path that cannot be written was found only after every sample was classified:
    it is a usage error before any work, like a missing directory."""
    if where == "read-only-directory":
        directory = tmp_path / "ro"
        directory.mkdir()
        directory.chmod(READ_ONLY_DIRECTORY)
        output = directory / "out.tsv"
    else:
        output = tmp_path / "ro.tsv"
        output.write_text("kept")
        output.chmod(READ_ONLY_FILE)
    monkeypatch.setattr("evehap.cli._load_classifier", _no_work)
    try:
        result = _classify(output)
    finally:
        output.parent.chmod(0o700)
    assert result.exit_code == USAGE_ERROR, result.output
    error_lines = [line for line in result.output.splitlines() if line.startswith("Error")]
    assert len(error_lines) == 1
    assert str(output) in error_lines[0]
    assert "not writable" in error_lines[0]


def test_a_write_that_fails_later_is_a_click_error_naming_the_path(tmp_path: Path) -> None:
    """The directory can vanish between the check and the write. The file was never
    opened for the user to see, so the message says it could not be written."""
    output = tmp_path / "gone" / "out.tsv"
    with pytest.raises(click.ClickException) as err:
        write_output(str(output), "text")
    message = err.value.format_message()
    assert str(output) in message
    assert message.startswith("Could not write")
    assert "Could not open" not in message


@pytest.mark.skipif(AS_ROOT, reason="root writes whatever the permissions say")
@pytest.mark.parametrize("target", ["read-only-directory", "missing-directory"])
def test_a_dangling_symlink_is_checked_where_it_points(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, target: str
) -> None:
    """A symlink to a file not yet created passed the check (its own directory is
    writable) and failed after the work: the write goes where it points."""
    directory = tmp_path / "ro"
    if target == "read-only-directory":
        directory.mkdir()
        directory.chmod(READ_ONLY_DIRECTORY)
    output = tmp_path / "link.tsv"
    output.symlink_to(directory / "out.tsv")
    monkeypatch.setattr("evehap.cli._load_classifier", _no_work)
    try:
        result = _classify(output)
    finally:
        if directory.exists():
            directory.chmod(0o700)
    assert result.exit_code == USAGE_ERROR, result.output
    error_lines = [line for line in result.output.splitlines() if line.startswith("Error")]
    assert len(error_lines) == 1
    assert str(output) in error_lines[0]


def test_a_symlink_to_a_writable_place_is_written(tmp_path: Path) -> None:
    output = tmp_path / "link.tsv"
    output.symlink_to(tmp_path / "out.tsv")
    result = _classify(output)
    assert result.exit_code == 0, result.output
    assert "H2a2a1" in (tmp_path / "out.tsv").read_text()


def test_a_symlink_loop_is_a_usage_error(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Resolving a symlink loop raised a RuntimeError traceback (Python 3.12;
    3.13 raises OSError). Whatever is raised, the user gets one error line, exit 2."""
    (tmp_path / "a").symlink_to(tmp_path / "b")
    (tmp_path / "b").symlink_to(tmp_path / "a")
    monkeypatch.setattr("evehap.cli._load_classifier", _no_work)
    result = _classify(tmp_path / "a")
    assert result.exit_code == USAGE_ERROR, result.output
    assert isinstance(result.exception, SystemExit)
    error_lines = [line for line in result.output.splitlines() if line.startswith("Error")]
    assert len(error_lines) == 1
    assert str(tmp_path / "a") in error_lines[0]


def test_a_symlink_loop_resolved_as_python_3_13_does_is_a_usage_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Python 3.13+ does not raise: resolve() returns the loop's link itself."""
    (tmp_path / "a").symlink_to(tmp_path / "b")
    (tmp_path / "b").symlink_to(tmp_path / "a")
    monkeypatch.setattr(Path, "resolve", lambda self, strict=False: self.absolute())
    monkeypatch.setattr("evehap.cli._load_classifier", _no_work)
    result = _classify(tmp_path / "a")
    assert result.exit_code == USAGE_ERROR, result.output
    assert "loop of symbolic links" in result.output


@pytest.mark.parametrize("output_format", ["tsv", "json", "text"])
def test_a_file_written_with_o_ends_with_exactly_one_newline(
    tmp_path: Path, output_format: str
) -> None:
    """A file written with -o had no final newline, though stdout has one;
    ``wc -l`` undercounted it and ``cat a b`` joined two files' lines."""
    output = tmp_path / f"out.{output_format}"
    args = ["classify", RCRS_FASTA, RCRS_FASTA, "-q", "--output-format", output_format]
    result = CliRunner().invoke(main, [*args, "-o", str(output)])
    assert result.exit_code == 0, result.output
    text = output.read_text()
    assert text.endswith("\n")
    assert not text.endswith("\n\n")


@pytest.mark.parametrize("output_format", ["tsv", "json", "text"])
def test_stdout_and_a_file_written_with_o_are_byte_identical(
    tmp_path: Path, output_format: str
) -> None:
    """Text on stdout ended with a blank line the -o file did not have."""
    output = tmp_path / f"out.{output_format}"
    args = ["classify", RCRS_FASTA, RCRS_FASTA, "-q", "--output-format", output_format]
    to_file = CliRunner().invoke(main, [*args, "-o", str(output)])
    to_stdout = CliRunner().invoke(main, args)
    assert to_file.exit_code == to_stdout.exit_code == 0, to_stdout.output
    assert to_stdout.stdout_bytes == output.read_bytes()


# TASKS.md B7: the file was opened with "w" and written in place, so a failure or Ctrl-C
# mid-write left a truncated file in place of the old one, and an existing file was
# replaced without a word. It is now written beside the target and moved into place.


def test_a_failed_write_leaves_the_old_file_and_no_temporary(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    output = tmp_path / "out.tsv"
    output.write_text("old results\n")

    def refuse(src: str, dst: str) -> None:
        raise OSError(28, "No space left on device")

    monkeypatch.setattr("evehap.output.output_path.os.replace", refuse)
    with pytest.raises(click.ClickException, match="No space left"):
        write_output(str(output), "new results")
    assert output.read_text() == "old results\n"
    assert sorted(p.name for p in tmp_path.iterdir()) == ["out.tsv"]


def test_a_replaced_file_keeps_its_permissions(tmp_path: Path) -> None:
    output = tmp_path / "out.tsv"
    output.write_text("old")
    output.chmod(0o640)
    write_output(str(output), "new")
    assert output.read_text() == "new\n"
    assert output.stat().st_mode & 0o777 == 0o640


def test_a_new_file_gets_the_usual_permissions(tmp_path: Path) -> None:
    umask = os.umask(0o022)
    try:
        write_output(str(tmp_path / "out.tsv"), "new")
    finally:
        os.umask(umask)
    assert (tmp_path / "out.tsv").stat().st_mode & 0o777 == 0o644


def test_a_symlink_is_kept_and_its_target_replaced(tmp_path: Path) -> None:
    target = tmp_path / "out.tsv"
    target.write_text("old")
    link = tmp_path / "link.tsv"
    link.symlink_to(target)
    write_output(str(link), "new")
    assert link.is_symlink()
    assert target.read_text() == "new\n"


def test_replacing_a_file_is_said(tmp_path: Path) -> None:
    output = tmp_path / "out.tsv"
    output.write_text("old")
    args = ["classify", RCRS_FASTA, "--tree-type", "rcrs", "-o", str(output)]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    assert f"Replaced the existing file {output}" in result.stderr
    fresh = CliRunner().invoke(main, [*args[:-1], str(tmp_path / "new.tsv")])
    assert "Replaced" not in fresh.stderr


@pytest.mark.skipif(AS_ROOT, reason="root writes whatever the permissions say")
def test_a_writable_file_in_a_read_only_directory_is_refused_before_any_work(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The new file is written beside the old one, so the directory must be writable."""
    directory = tmp_path / "ro"
    directory.mkdir()
    output = directory / "out.tsv"
    output.write_text("kept")
    directory.chmod(READ_ONLY_DIRECTORY)
    monkeypatch.setattr("evehap.cli._load_classifier", _no_work)
    try:
        result = _classify(output)
    finally:
        directory.chmod(0o700)
    assert result.exit_code == USAGE_ERROR, result.output
    assert "not writable" in result.stderr
    assert output.read_text() == "kept"


def test_the_temporary_file_is_synced_before_it_replaces_the_target(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Without an fsync a crash after the rename can leave an empty file in place of
    both the old and the new results (review of B7)."""
    calls: list[str] = []
    real_fsync, real_replace = os.fsync, os.replace

    def fsync(fd: int) -> None:
        calls.append("fsync")
        real_fsync(fd)

    def replace(src: str, dst: str) -> None:
        calls.append("replace")
        real_replace(src, dst)

    monkeypatch.setattr("evehap.output.output_path.os.fsync", fsync)
    monkeypatch.setattr("evehap.output.output_path.os.replace", replace)
    write_output(str(tmp_path / "out.tsv"), "new")
    assert calls[:2] == ["fsync", "replace"]
