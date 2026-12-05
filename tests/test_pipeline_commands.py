"""The pipelines' eveHap commands read every input as a path (review-w): an input staged
as ``-x.bam`` was read as an option. Each command ends ``-- INPUT``, and the command
built that way runs."""

from __future__ import annotations

import re
import shutil
from pathlib import Path

from click.testing import CliRunner

from evehap.cli import main

ROOT = Path(__file__).parent.parent
NEXTFLOW = ROOT / "pipelines" / "nextflow" / "main.nf"
SNAKEFILE = ROOT / "pipelines" / "snakemake" / "Snakefile"
GOOD_BAM = Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam"
#: An eveHap command in a pipeline, joined across its backslash-continued lines
COMMAND = re.compile(r"evehap (?:classify|damage)\b(?:[^\n]*\\\\?\n)*[^\n]*")


def _commands(path: Path) -> list[str]:
    text = path.read_text()
    return [" ".join(m.group(0).replace("\\\\\n", " ").split()) for m in COMMAND.finditer(text)]


def test_every_pipeline_command_ends_with_its_input_after_a_double_dash() -> None:
    inputs = {NEXTFLOW: ("${input_arg}", "${shellQuote(bam_file)}"), SNAKEFILE: ("{input:q}",)}
    for path, placeholders in inputs.items():
        commands = _commands(path)
        assert commands, path
        for command in commands:
            before_redirect = re.split(r" [0-9]?>{1,2} ", command)[0]
            assert any(
                before_redirect.endswith(f" -- {placeholder}") for placeholder in placeholders
            ), (path.name, command)


def test_a_path_that_starts_with_a_dash_is_read_as_an_input(tmp_path: Path, monkeypatch) -> None:
    shutil.copy(GOOD_BAM, tmp_path / "-x.bam")
    shutil.copy(f"{GOOD_BAM}.bai", tmp_path / "-x.bam.bai")
    monkeypatch.chdir(tmp_path)
    args = ["classify", "-q", "--output-format", "tsv", "-o", "-x.haplogroup.tsv", "--", "-x.bam"]
    result = CliRunner().invoke(main, args)
    assert result.exit_code == 0, result.output
    rows = (tmp_path / "-x.haplogroup.tsv").read_text().splitlines()
    assert rows[1].split("\t")[:2] == ["-x.bam", "-x"]
    damage = CliRunner().invoke(main, ["damage", "--", "-x.bam"])
    assert damage.exit_code == 0, damage.output
