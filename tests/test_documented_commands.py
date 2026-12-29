"""Every ``evehap`` command in README.md and docs/, and every one ``evehap version`` suggests, runs
(TASKS.md D1). Placeholder inputs are replaced by fixtures; a command that needs the
network or downloaded files is parsed only, so its options and arguments are still
checked."""

from __future__ import annotations

import hashlib
import os
import re
import shlex
import shutil
from collections.abc import Iterator
from pathlib import Path

import click
import pytest
from click.testing import CliRunner

from evehap import download_pins, tree_store
from evehap.cli import main
from tests.truth.haplotype import haplotype
from tests.truth.writers import haplotype_records, write_vcf

ROOT = Path(__file__).parent.parent
README = ROOT / "README.md"
#: The README and the reference pages it links to (TASKS.md D7)
DOCS = (README, *sorted((ROOT / "docs").glob("*.md")))
FIXTURES = Path(__file__).parent / "fixtures"
BAMS = (FIXTURES / "ERR1341839.chrM.bam", FIXTURES / "ERR1341819.chrM.bam")
#: A command naming one of these needs the network or a download, or writes to the home
#: directory: parsed, not run (a classify command naming the mitoLeaf tree is run with
#: fixtures, ``_run_downloaded``)
PARSE_ONLY = ("download", "evehap_data", "install-skill")
#: Placeholder names of trees a reader has downloaded, found by name in the data directory
#: (TASKS.md H11): a classify command naming one is parsed, not run
NAMED_TREES = ("--tree NAME", "mitoleaf_tree.0a1b2c3d4e5f.json", "tree-1.0.xml", "tree.xml")
#: The classify command that reads the pinned mitoLeaf tree from the data directory
BY_TYPE = "--tree-type mitoleaf"
#: A synopsis line, not a command
SYNOPSIS = "[OPTIONS]"
CODE_BLOCK = re.compile(r"```bash\n(.*?)```", re.S)


def _commands(text: str) -> Iterator[str]:
    """The ``evehap`` command lines of ``text``'s bash blocks, continuations joined."""
    for block in CODE_BLOCK.findall(text):
        for line in block.replace("\\\n", " ").splitlines():
            command = line.strip().removeprefix("$ ")
            if command.startswith("evehap ") and SYNOPSIS not in command:
                yield command.split(" #")[0].strip()


def _parse(args: list[str]) -> None:
    """Parse ``args`` as click would, without running the command."""
    with main.make_context("evehap", list(args), resilient_parsing=False) as ctx:
        command = main.get_command(ctx, args[0])
        assert command is not None, f"no command {args[0]!r}"
        command.make_context(args[0], args[1:], parent=ctx).close()


def _substitute(args: list[str], tmp: Path) -> list[str]:
    """Placeholder files replaced by fixtures in ``tmp``."""
    vcf = write_vcf(tmp / "samples.vcf.gz", ["HG00096"], haplotype_records(haplotype("rcrs", "H1")))
    named = {"sample.bam": str(BAMS[0]), "ancient.bam": str(BAMS[0]), "samples.vcf.gz": str(vcf)}
    named["population.vcf.gz"] = str(vcf)
    named["results.tsv"] = str(tmp / "results.tsv")
    named["results.json"] = str(tmp / "results.json")
    out: list[str] = []
    for arg in args:
        out += [str(b) for b in BAMS] if arg == "*.bam" else [named.get(arg, arg)]
    return out


def _check(command: str, tmp: Path) -> None:
    if command.startswith("evehap classify") and "mitoleaf_tree.json" in command:
        _run_downloaded(command, tmp)
        return
    if command.startswith("evehap classify") and BY_TYPE in command and "--tree " not in command:
        _run_by_type(command, tmp)
        return
    args = _substitute(shlex.split(command)[1:], tmp)
    if any(word in command for word in (*PARSE_ONLY, *NAMED_TREES)):
        try:
            _parse(args)
        except click.UsageError as e:
            pytest.fail(f"{command}: {e.format_message()}")
        return
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, f"{command}: exit {result.exit_code}\n{result.output}"


README_COMMANDS = sorted({command for page in DOCS for command in _commands(page.read_text())})


@pytest.mark.parametrize("command", README_COMMANDS)
def test_a_readme_command_runs(
    command: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A path such as tests/fixtures/... is relative to the repository root."""
    monkeypatch.chdir(ROOT)
    _check(command, tmp_path)


@pytest.mark.parametrize("page", ["README.md", "cli.md"])
def test_the_pages_with_commands_have_some(page: str) -> None:
    path = README if page == "README.md" else ROOT / "docs" / page
    assert list(_commands(path.read_text()))


def test_the_commands_version_suggests_run(tmp_path: Path) -> None:
    output = CliRunner().invoke(main, ["version"]).output
    suggested = [line.strip() for line in output.splitlines() if line.strip().startswith("evehap ")]
    assert suggested
    for command in suggested:
        _check(command, tmp_path)


PIPELINES_README = ROOT / "pipelines" / "README.md"
PIPELINE_COMMANDS = sorted(set(_commands(PIPELINES_README.read_text())))
#: Downloaded files the pipelines README names besides PARSE_ONLY's
PIPELINE_DOWNLOADS = "./data/"


@pytest.mark.parametrize("command", PIPELINE_COMMANDS)
def test_a_pipelines_readme_command_runs(command: str, tmp_path: Path) -> None:
    """Bundled-resource commands run; a classify command naming the downloaded
    mitoLeaf tree runs with fixtures in its place; any other command naming downloaded
    files is parsed only."""
    if command.startswith("evehap classify") and "mitoleaf_tree.json" in command:
        _run_downloaded(command, tmp_path)
        return
    vcf = write_vcf(
        tmp_path / "large.vcf.gz", ["SAMPLE001"], haplotype_records(haplotype("rcrs", "H1"))
    )
    args = _substitute(shlex.split(command)[1:], tmp_path)
    args = [str(vcf) if arg == "large.vcf.gz" else arg for arg in args]
    if PIPELINE_DOWNLOADS in command or any(word in command for word in PARSE_ONLY):
        try:
            _parse(args)
        except click.UsageError as e:
            pytest.fail(f"{command}: {e.format_message()}")
        return
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, f"{command}: exit {result.exit_code}\n{result.output}"


def _help_commands(command: str) -> list[str]:
    """The ``evehap`` example lines in the help of ``command``, an option-only line
    after one taken as its continuation (click rewraps the rendered help, so the
    command's own text is read)."""
    examples: list[str] = []
    documented = main.get_command(click.Context(main), command)
    assert documented is not None, command
    for line in (documented.help or "").splitlines():
        line = line.strip()
        if line.startswith("evehap "):
            examples.append(line)
        elif examples and line.startswith("--") and examples[-1].count(" --") % 2 == 1:
            examples[-1] += " " + line
    return sorted(set(examples))


@pytest.mark.parametrize("command", ["classify", "download"])
def test_the_examples_in_help_parse(command: str, tmp_path: Path) -> None:
    """Every example in a command's own help is a valid command line (parsed only: the
    files they name do not exist)."""
    examples = _help_commands(command)
    assert examples
    for example in examples:
        try:
            _parse(_substitute(shlex.split(example)[1:], tmp_path))
        except click.UsageError as e:
            pytest.fail(f"{example}: {e.format_message()}")


MITOLEAF_FIXTURE = FIXTURES / "mitoleaf" / "tree-fragment.json"
BUNDLED_RCRS = ROOT / "evehap" / "data" / "reference" / "rCRS.fasta"


def _run_downloaded(command: str, tmp: Path) -> None:
    """Run a classify ``command`` that names the downloaded mitoLeaf tree, with the
    mitoLeaf fixture for the tree and the bundled rCRS for the reference: it must exit 0.
    It names ``--tree-type mitoleaf`` too, as the pipelines must (a .json tree is read as
    mitoleaf without --tree-type, but not with --tree-type rcrs)."""
    assert "--tree-type mitoleaf" in command, command
    args = _substitute(shlex.split(command)[1:], tmp)
    local = {"mitoleaf_tree.json": str(MITOLEAF_FIXTURE), "rCRS.fasta": str(BUNDLED_RCRS)}
    args = [local.get(Path(arg).name, arg) for arg in args]
    assert args[0] == "classify", command
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, f"{command}: exit {result.exit_code}\n{result.output}"


def _run_by_type(command: str, tmp: Path) -> None:
    """Run a classify ``command`` that reads the mitoLeaf tree by type, with the mitoLeaf
    fixture as the pinned tree in the test's own data directory: it must exit 0."""
    store = Path(os.environ["EVEHAP_DATA_DIR"])
    shutil.copy(MITOLEAF_FIXTURE, store / "mitoleaf_tree.json")
    digest = hashlib.sha256(MITOLEAF_FIXTURE.read_bytes()).hexdigest()
    with pytest.MonkeyPatch.context() as patch:  # the fixture stands in for the pinned tree
        patch.setattr(tree_store, "MITOLEAF_TREE_SHA256", digest)
        patch.setitem(download_pins.DOWNLOAD_RESOURCES["mitoleaf-tree"], "sha256", digest)
        result = CliRunner().invoke(main, _substitute(shlex.split(command)[1:], tmp))
    assert result.exit_code == 0, f"{command}: exit {result.exit_code}\n{result.output}"


def test_the_classify_commands_version_suggests_run_with_a_downloaded_tree(
    tmp_path: Path,
) -> None:
    output = CliRunner().invoke(main, ["version"]).output
    suggested = [line.strip() for line in output.splitlines() if "mitoleaf_tree.json" in line]
    assert suggested
    for command in suggested:
        _run_downloaded(command, tmp_path)


def test_the_classify_example_in_download_help_runs(tmp_path: Path) -> None:
    examples = [c for c in _help_commands("download") if c.startswith("evehap classify")]
    assert examples
    for example in examples:
        _check(example, tmp_path)


@pytest.mark.parametrize("files", [("mitoleaf_tree.json", "rCRS.fasta"), ("mitoleaf_tree.json",)])
def test_the_command_download_prints_runs(
    files: tuple[str, ...], tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    from evehap.downloads import _print_summary

    for name in files:
        (tmp_path / name).write_text("")
    _print_summary(tmp_path)
    printed = capsys.readouterr().out
    commands = [line.strip() for line in printed.splitlines() if "evehap classify" in line]
    assert len(commands) == 1, printed
    _run_downloaded(commands[0], tmp_path)


@pytest.mark.parametrize("command", ["classify", "download"])
def test_each_example_in_help_is_printed_on_its_own_line(command: str) -> None:
    """click rewraps a help paragraph unless it is marked with \\b: an example must not
    be run together with its comment or the next example."""
    printed = CliRunner().invoke(main, [command, "--help"], terminal_width=200).output
    lines = {line.strip() for line in printed.splitlines()}
    for example in _help_commands(command):
        assert example in lines, f"{example!r} is not on a line of its own"
