"""``classify --json-output FILE`` writes the rows as JSON beside the main output (TASKS.md H7).

The pipelines classified each sample twice to get a TSV and a JSON file. One run now writes
both, and each file must be byte for byte what a run of that format alone writes.
"""

from __future__ import annotations

import json
import os
import unicodedata
from pathlib import Path
from typing import IO, Any

import click
import pytest
from click.testing import CliRunner, Result

from evehap import cli, run
from evehap.cli import main
from evehap.core.classifier import Classifier
from evehap.exit_codes import EXIT_INPUT_FAILED, EXIT_INTERRUPTED
from evehap.output import output_path
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_fasta, write_hsd, write_indexed_vcf

FIXTURES = Path(__file__).parent / "fixtures"
BAM = FIXTURES / "ERR1341839.chrM.bam"
ARRAY = FIXTURES / "arrays" / "yoruba_23andme.txt"
RCRS_FASTA = Path(__file__).parents[1] / "evehap" / "data" / "reference" / "rCRS.fasta"


def _invoke(*args: str) -> Result:
    return CliRunner().invoke(main, ["classify", "-q", *args])


def _vcf(tmp_path: Path) -> list[Path]:
    return [write_indexed_vcf(tmp_path / "s.vcf.gz", "v1", haplotype("rcrs", "J1c2"))]


def _fasta(tmp_path: Path) -> list[Path]:
    records = [
        ("f1", haplotype("rcrs", "U5b1").sequence()),
        ("f2", haplotype("rcrs", "H1").sequence()),
    ]
    return [write_fasta(tmp_path / "s.fasta", records)]


def _hsd(tmp_path: Path) -> list[Path]:
    return [
        write_hsd(
            tmp_path / "s.hsd", [("h1", haplotype("rcrs", "L3")), ("h2", haplotype("rcrs", "T2b"))]
        )
    ]


def _mixed(tmp_path: Path) -> list[Path]:
    return [BAM, *_vcf(tmp_path), *_hsd(tmp_path), RCRS_FASTA, ARRAY]


INPUTS = {
    "bam": lambda tmp_path: [BAM],
    "vcf": _vcf,
    "fasta": _fasta,
    "hsd": _hsd,
    "microarray": lambda tmp_path: [ARRAY],
    "mixed": _mixed,
}


def _written(path: Path, result: Result) -> str:
    assert result.exit_code == 0, result.output
    return path.read_text()


@pytest.mark.slow  # three runs of up to five inputs, about 5 s each
@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
@pytest.mark.parametrize("kind", sorted(INPUTS))
def test_one_run_writes_what_two_runs_write(tmp_path: Path, tree_type: str, kind: str) -> None:
    inputs = [str(p) for p in INPUTS[kind](tmp_path)]
    common = ["--tree-type", tree_type, *inputs]
    tsv_alone = _written(tmp_path / "a.tsv", _invoke(*common, "-o", str(tmp_path / "a.tsv")))
    json_alone = _written(
        tmp_path / "a.json",
        _invoke(*common, "--output-format", "json", "-o", str(tmp_path / "a.json")),
    )
    both = _invoke(
        *common, "-o", str(tmp_path / "b.tsv"), "--json-output", str(tmp_path / "b.json")
    )
    assert (_written(tmp_path / "b.tsv", both), _written(tmp_path / "b.json", both)) == (
        tsv_alone,
        json_alone,
    )


@pytest.mark.parametrize("output_format", ["tsv", "text", "json"])
def test_stdout_is_unchanged_by_a_json_file_beside_it(tmp_path: Path, output_format: str) -> None:
    common = ["--output-format", output_format, *map(str, _hsd(tmp_path))]
    alone = _invoke(*common)
    both = _invoke(*common, "--json-output", str(tmp_path / "b.json"))
    assert both.stdout == alone.stdout


def test_the_json_file_beside_stdout_is_what_a_json_run_writes(tmp_path: Path) -> None:
    inputs = [str(p) for p in _hsd(tmp_path)]
    alone = _invoke(*inputs, "--output-format", "json", "-o", str(tmp_path / "a.json"))
    both = _invoke(*inputs, "--json-output", str(tmp_path / "b.json"))
    assert _written(tmp_path / "b.json", both) == _written(tmp_path / "a.json", alone)


def test_top_n_is_accepted_with_a_json_file_and_sets_its_alternatives(tmp_path: Path) -> None:
    inputs = [str(p) for p in _hsd(tmp_path)]
    result = _invoke(*inputs, "--top-n", "7", "--json-output", str(tmp_path / "b.json"))
    rows = json.loads(_written(tmp_path / "b.json", result))
    assert [len(r["alternative_haplogroups"]) for r in rows] == [7, 7]


def test_top_n_leaves_the_tsv_beside_the_json_file_as_it_was(tmp_path: Path) -> None:
    inputs = [str(p) for p in _hsd(tmp_path)]
    alone = _invoke(*inputs)
    both = _invoke(*inputs, "--top-n", "7", "--json-output", str(tmp_path / "b.json"))
    assert both.stdout == alone.stdout


def test_top_n_without_any_json_still_says_how_to_ask_for_it(tmp_path: Path) -> None:
    result = _invoke(*map(str, _hsd(tmp_path)), "--top-n", "3")
    assert "--json-output" in result.stderr


def test_the_same_file_for_both_outputs_is_refused(tmp_path: Path) -> None:
    out = str(tmp_path / "out")
    result = _invoke(*map(str, _hsd(tmp_path)), "-o", out, "--json-output", out)
    assert result.exit_code == 2


def test_the_same_file_by_another_name_is_refused(tmp_path: Path) -> None:
    out = tmp_path / "out"
    (tmp_path / "link").symlink_to(out)
    args = [*map(str, _hsd(tmp_path)), "-o", str(out), "--json-output", str(tmp_path / "link")]
    assert _invoke(*args).exit_code == 2


def test_a_json_file_that_is_an_input_is_refused_and_the_input_kept(tmp_path: Path) -> None:
    (hsd,) = _hsd(tmp_path)
    before = hsd.read_bytes()
    result = _invoke(str(hsd), "--json-output", str(hsd))
    assert (result.exit_code, hsd.read_bytes()) == (2, before)


def _folds_case(directory: Path) -> bool:
    """Whether the file system of ``directory`` finds a file under its name in another case."""
    probe = directory / "case-probe"
    probe.write_text("")
    try:
        return (directory / "CASE-PROBE").exists()
    finally:
        probe.unlink()


@pytest.fixture
def folding_tmp(tmp_path: Path) -> Path:
    if not _folds_case(tmp_path):
        pytest.skip("this file system tells names apart by case")
    return tmp_path


def test_an_input_named_in_another_case_is_refused_and_kept(folding_tmp: Path) -> None:
    hsd = write_hsd(folding_tmp / "in.hsd", [("h1", haplotype("rcrs", "L3"))])
    before = hsd.read_bytes()
    result = _invoke(str(hsd), "--json-output", str(folding_tmp / "IN.HSD"))
    assert (result.exit_code, hsd.read_bytes()) == (2, before)


def test_two_new_outputs_named_in_other_cases_are_refused(folding_tmp: Path) -> None:
    args = ["-o", str(folding_tmp / "Out.tsv"), "--json-output", str(folding_tmp / "out.tsv")]
    assert _invoke(*map(str, _hsd(folding_tmp)), *args).exit_code == 2


def test_two_new_outputs_differing_in_case_are_written_where_case_counts(tmp_path: Path) -> None:
    if _folds_case(tmp_path):
        pytest.skip("this file system folds case")
    args = ["-o", str(tmp_path / "Out.tsv"), "--json-output", str(tmp_path / "out.tsv")]
    assert _invoke(*map(str, _hsd(tmp_path)), *args).exit_code == 0


def test_a_hard_link_to_an_input_is_refused_and_the_input_kept(tmp_path: Path) -> None:
    (hsd,) = _hsd(tmp_path)
    before = hsd.read_bytes()
    (tmp_path / "link.json").hardlink_to(hsd)
    result = _invoke(str(hsd), "--json-output", str(tmp_path / "link.json"))
    assert (result.exit_code, hsd.read_bytes()) == (2, before)


def test_a_hard_link_to_the_o_file_is_refused(tmp_path: Path) -> None:
    out = tmp_path / "out.tsv"
    out.write_text("old\n")
    (tmp_path / "link.json").hardlink_to(out)
    args = ["-o", str(out), "--json-output", str(tmp_path / "link.json")]
    assert _invoke(*map(str, _hsd(tmp_path)), *args).exit_code == 2


def test_a_json_file_in_a_missing_directory_is_refused(tmp_path: Path) -> None:
    result = _invoke(*map(str, _hsd(tmp_path)), "--json-output", str(tmp_path / "no" / "b.json"))
    assert result.exit_code == 2


def test_writing_the_json_file_is_said(tmp_path: Path) -> None:
    path = tmp_path / "b.json"
    result = CliRunner().invoke(
        main, ["classify", *map(str, _hsd(tmp_path)), "--json-output", str(path)]
    )
    assert f"Results written to: {path}" in result.stderr


def test_a_failed_row_is_in_both_files_and_exits_1(tmp_path: Path) -> None:
    broken = tmp_path / "broken.vcf"
    broken.write_text("garbage\n")
    inputs = [*map(str, _hsd(tmp_path)), str(broken)]
    result = _invoke(
        *inputs, "-o", str(tmp_path / "b.tsv"), "--json-output", str(tmp_path / "b.json")
    )
    rows = json.loads((tmp_path / "b.json").read_text())
    tsv_rows = (tmp_path / "b.tsv").read_text().splitlines()[1:]
    assert (result.exit_code, len(rows), len(tsv_rows)) == (EXIT_INPUT_FAILED, 3, 3)


def _interrupt_on_call(monkeypatch: pytest.MonkeyPatch, n: int) -> None:
    classify = Classifier.classify
    calls = {"count": 0}

    def interrupted(self: Classifier, *args: Any, **kwargs: Any) -> Any:
        calls["count"] += 1
        if calls["count"] == n:
            raise KeyboardInterrupt
        return classify(self, *args, **kwargs)

    monkeypatch.setattr(Classifier, "classify", interrupted)


def test_an_interrupted_run_writes_the_finished_rows_to_both(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    inputs = [
        str(write_hsd(tmp_path / f"in{k}.hsd", [(f"s{k}", haplotype("rcrs", n))]))
        for k, n in enumerate(["H1", "J1c2", "U5b1"])
    ]
    _interrupt_on_call(monkeypatch, 3)
    result = _invoke(
        *inputs, "-o", str(tmp_path / "b.tsv"), "--json-output", str(tmp_path / "b.json")
    )
    json_ids = [r["sample_id"] for r in json.loads((tmp_path / "b.json").read_text())]
    tsv_ids = [line.split("\t")[1] for line in (tmp_path / "b.tsv").read_text().splitlines()[1:]]
    assert (result.exit_code, tsv_ids, json_ids) == (EXIT_INTERRUPTED, ["s0", "s1"], ["s0", "s1"])


#: One name in the two Unicode normal forms: NFC writes é as one code point, NFD as e and an
#: accent. APFS reads them as one file; ext4 as two
NFC_NAME, NFD_NAME = unicodedata.normalize("NFC", "café.tsv"), unicodedata.normalize(
    "NFD", "café.tsv"
)


def _aliases_normal_forms(directory: Path) -> bool:
    """Whether the file system of ``directory`` finds the NFC name under the NFD one."""
    probe = directory / NFC_NAME
    probe.write_text("")
    try:
        return (directory / NFD_NAME).exists()
    finally:
        probe.unlink()


def test_two_new_outputs_named_in_two_normal_forms_are_refused(tmp_path: Path) -> None:
    if not _aliases_normal_forms(tmp_path):
        pytest.skip("this file system tells the Unicode normal forms apart")
    args = ["-o", str(tmp_path / NFC_NAME), "--json-output", str(tmp_path / NFD_NAME)]
    assert _invoke(*map(str, _hsd(tmp_path)), *args).exit_code == 2


def test_comparing_two_new_names_leaves_no_file_behind(tmp_path: Path) -> None:
    output_path.same_file(str(tmp_path / "a.tsv"), str(tmp_path / "b.json"))
    assert list(tmp_path.iterdir()) == []


def test_two_new_names_differing_in_more_than_case_are_two_files(tmp_path: Path) -> None:
    assert not output_path.same_file(str(tmp_path / "a.tsv"), str(tmp_path / "b.json"))


def test_an_o_file_that_is_an_input_is_refused_and_the_input_kept(tmp_path: Path) -> None:
    (hsd,) = _hsd(tmp_path)
    before = hsd.read_bytes()
    result = _invoke(str(hsd), "-o", str(hsd))
    assert (result.exit_code, hsd.read_bytes()) == (2, before)


def test_an_o_file_that_is_an_input_is_said_to_be_one(tmp_path: Path) -> None:
    (hsd,) = _hsd(tmp_path)
    result = _invoke(str(hsd), "-o", str(hsd))
    assert f"--output {hsd} is an input" in result.stderr


def test_an_o_file_that_is_an_input_in_another_case_is_refused(folding_tmp: Path) -> None:
    hsd = write_hsd(folding_tmp / "in.hsd", [("h1", haplotype("rcrs", "L3"))])
    before = hsd.read_bytes()
    result = _invoke(str(hsd), "-o", str(folding_tmp / "IN.HSD"))
    assert (result.exit_code, hsd.read_bytes()) == (2, before)


@pytest.mark.parametrize("option", ["-o", "--json-output"])
def test_a_dash_is_refused_and_no_file_named_dash_written(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, option: str
) -> None:
    (hsd,) = _hsd(tmp_path)
    monkeypatch.chdir(tmp_path)
    result = _invoke(str(hsd), option, "-")
    assert (result.exit_code, (tmp_path / "-").exists()) == (2, False)


@pytest.mark.parametrize(
    "option, hint",
    [
        (
            "-o",
            "--output - would be a file named -; to write the rows to standard output, leave -o out",
        ),
        (
            "--json-output",
            "--json-output - would be a file named -; for JSON on standard output, use --output-format json without -o",
        ),
    ],
)
def test_a_dash_says_how_to_write_standard_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, option: str, hint: str
) -> None:
    monkeypatch.chdir(tmp_path)  # a "-" written by mistake lands here
    result = _invoke(*map(str, _hsd(tmp_path)), option, "-")
    assert hint in " ".join(result.stderr.split())


@pytest.mark.skipif(os.geteuid() == 0, reason="root reads any file")
@pytest.mark.parametrize("option", ["-o", "--json-output"])
def test_a_writable_file_that_cannot_be_read_is_written(tmp_path: Path, option: str) -> None:
    out = tmp_path / "write-only"
    out.write_text("")
    out.chmod(0o200)
    assert _invoke(*map(str, _hsd(tmp_path)), option, str(out)).exit_code == 0


def test_the_json_file_is_written_before_stdout(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A reader that stops early (| head) must not cost the JSON file."""
    echo = click.echo

    def closed_stdout(
        message: Any = None,
        file: IO[Any] | None = None,
        nl: bool = True,
        err: bool = False,
        color: bool | None = None,
    ) -> None:
        if not err:
            raise BrokenPipeError
        echo(message, file, nl, err, color)

    monkeypatch.setattr(click, "echo", closed_stdout)
    _invoke(*map(str, _hsd(tmp_path)), "--json-output", str(tmp_path / "b.json"))
    assert [r["sample_id"] for r in json.loads((tmp_path / "b.json").read_text())] == ["h1", "h2"]


def test_json_in_both_outputs_is_the_same_rows(tmp_path: Path) -> None:
    args = ["--output-format", "json", "-o", str(tmp_path / "a.json")]
    result = _invoke(*map(str, _hsd(tmp_path)), *args, "--json-output", str(tmp_path / "b.json"))
    assert _written(tmp_path / "b.json", result) == _written(tmp_path / "a.json", result)


def test_an_interrupt_before_the_tree_loads_writes_no_rows_to_both(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def interrupted(*args: Any, **kwargs: Any) -> Any:
        raise KeyboardInterrupt

    monkeypatch.setattr(run, "_load_classifier", interrupted)
    args = ["-o", str(tmp_path / "b.tsv"), "--json-output", str(tmp_path / "b.json")]
    result = _invoke(*map(str, _hsd(tmp_path)), *args)
    written = ((tmp_path / "b.tsv").read_text().count("\n"), (tmp_path / "b.json").read_text())
    assert (result.exit_code, written) == (EXIT_INTERRUPTED, (1, "[]\n"))


def test_an_na_row_is_what_two_runs_write(tmp_path: Path) -> None:
    fasta = str(write_fasta(tmp_path / "n.fasta", [("blank", "N" * 16569)]))
    tsv_alone = _written(tmp_path / "a.tsv", _invoke(fasta, "-o", str(tmp_path / "a.tsv")))
    json_alone = _invoke(fasta, "--output-format", "json").stdout
    both = _invoke(fasta, "-o", str(tmp_path / "b.tsv"), "--json-output", str(tmp_path / "b.json"))
    written = (_written(tmp_path / "b.tsv", both), _written(tmp_path / "b.json", both))
    assert written == (tsv_alone, json_alone)


def test_the_na_row_is_an_na_call(tmp_path: Path) -> None:
    fasta = str(write_fasta(tmp_path / "n.fasta", [("blank", "N" * 16569)]))
    result = _invoke(
        fasta, "-o", str(tmp_path / "b.tsv"), "--json-output", str(tmp_path / "b.json")
    )
    (row,) = json.loads(_written(tmp_path / "b.json", result))
    assert row["haplogroup"] == "NA"


def _refuse_os_open(monkeypatch: pytest.MonkeyPatch) -> None:
    def refused(*args: Any, **kwargs: Any) -> int:
        raise PermissionError(13, "Permission denied")

    monkeypatch.setattr(output_path.os, "open", refused)


def test_a_probe_that_cannot_be_made_is_a_usage_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    (hsd,) = _hsd(tmp_path)
    _refuse_os_open(monkeypatch)
    result = _invoke(str(hsd), "-o", str(tmp_path / "a.tsv"), "--json-output", str(tmp_path / "b"))
    assert result.exit_code == 2


def test_a_probe_that_cannot_be_made_names_the_directory(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    (hsd,) = _hsd(tmp_path)
    _refuse_os_open(monkeypatch)
    result = _invoke(str(hsd), "-o", str(tmp_path / "a.tsv"), "--json-output", str(tmp_path / "b"))
    assert str(tmp_path) in result.stderr


def test_with_two_files_the_main_output_is_written_first(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    written: list[str] = []
    write = cli.write_output

    def recorded(path: str, text: str) -> bool:
        written.append(Path(path).name)
        return write(path, text)

    monkeypatch.setattr(cli, "write_output", recorded)
    _invoke(
        *map(str, _hsd(tmp_path)),
        "-o",
        str(tmp_path / "a.tsv"),
        "--json-output",
        str(tmp_path / "b.json"),
    )
    assert written == ["a.tsv", "b.json"]


def _samefile_raises(monkeypatch: pytest.MonkeyPatch) -> None:
    """A file removed between the existence check and the comparison."""

    def vanished(*args: Any) -> bool:
        raise FileNotFoundError(2, "No such file or directory")

    monkeypatch.setattr(output_path.os.path, "samefile", vanished)


def test_a_file_gone_before_it_is_compared_is_compared_by_name(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    out = tmp_path / "out.tsv"
    out.write_text("")
    _samefile_raises(monkeypatch)
    assert output_path.same_file(str(out), str(out)) is True


def test_a_file_gone_before_it_is_compared_is_not_another(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    (tmp_path / "a.tsv").write_text("")
    (tmp_path / "b.json").write_text("")
    _samefile_raises(monkeypatch)
    assert output_path.same_file(str(tmp_path / "a.tsv"), str(tmp_path / "b.json")) is False
