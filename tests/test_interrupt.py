"""An interrupted ``classify`` keeps the rows it has finished (TASKS.md B6).

Ctrl-C used to exit 130 having written nothing: every classified row was lost and the
``-o`` file was not created. Now the rows finished before the interrupt are written, to
stdout or ``-o``, as valid TSV, JSON or text; stderr says how many inputs were not
finished; the exit code is 130.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner, Result

from evehap.cli import main
from evehap.core.classifier import Classifier
from evehap.exit_codes import EXIT_INTERRUPTED
from tests.truth.haplotype import haplotype
from tests.truth.writers import write_hsd

BAM = Path(__file__).parent / "fixtures" / "ERR1341839.chrM.bam"

NODES = ["H1", "J1c2", "U5b1", "L3"]


def _inputs(tmp_path: Path) -> list[Path]:
    """One single-sample HSD file per node."""
    return [
        write_hsd(tmp_path / f"in{k}.hsd", [(f"s{k}", haplotype("rcrs", node))])
        for k, node in enumerate(NODES)
    ]


def _interrupt_on_call(monkeypatch: pytest.MonkeyPatch, n: int) -> None:
    """Classifier.classify raises KeyboardInterrupt on its ``n``-th call (1-based)."""
    classify = Classifier.classify
    calls = {"count": 0}

    def interrupted(self: Classifier, *args: Any, **kwargs: Any) -> Any:
        calls["count"] += 1
        if calls["count"] == n:
            raise KeyboardInterrupt
        return classify(self, *args, **kwargs)

    monkeypatch.setattr(Classifier, "classify", interrupted)


def _run(paths: list[Path], *extra: str) -> Result:
    args = ["classify", *map(str, paths), "--tree-type", "rcrs", "-q", *extra]
    return CliRunner().invoke(main, args)


def test_the_finished_rows_are_written_as_json(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    paths = _inputs(tmp_path)
    _interrupt_on_call(monkeypatch, 3)
    result = _run(paths, "--output-format", "json")
    assert result.exit_code == EXIT_INTERRUPTED
    rows = json.loads(result.stdout)
    assert [(r["sample_id"], r["haplogroup"]) for r in rows] == [("s0", "H1"), ("s1", "J1c2")]
    assert "2 of 4 inputs not finished" in result.stderr
    assert str(paths[2]) in result.stderr


def test_the_finished_rows_are_written_as_tsv_and_text(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    paths = _inputs(tmp_path)
    _interrupt_on_call(monkeypatch, 2)
    tsv = _run(paths, "--output-format", "tsv")
    assert tsv.exit_code == EXIT_INTERRUPTED
    lines = tsv.stdout.splitlines()
    assert lines[0].startswith("input\tsample_id\t")
    assert len(lines) == 2
    assert lines[1].split("\t")[1:3] == ["s0", "H1"]
    _interrupt_on_call(monkeypatch, 2)
    text = _run(paths, "--output-format", "text")
    assert text.exit_code == EXIT_INTERRUPTED
    assert text.stdout.count("Sample: ") == 1


def test_the_finished_rows_are_written_to_the_output_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    out = tmp_path / "out.json"
    _interrupt_on_call(monkeypatch, 4)
    result = _run(_inputs(tmp_path), "-o", str(out), "--output-format", "json")
    assert result.exit_code == EXIT_INTERRUPTED
    assert [r["sample_id"] for r in json.loads(out.read_text())] == ["s0", "s1", "s2"]
    assert "1 of 4 inputs not finished" in result.stderr


def test_the_finished_samples_of_the_interrupted_file_are_kept(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    multi = write_hsd(
        tmp_path / "multi.hsd", [(f"m{k}", haplotype("rcrs", n)) for k, n in enumerate(NODES)]
    )
    _interrupt_on_call(monkeypatch, 3)
    result = _run([multi], "--output-format", "json")
    assert result.exit_code == EXIT_INTERRUPTED
    assert [r["sample_id"] for r in json.loads(result.stdout)] == ["m0", "m1"]
    assert "1 of 1 inputs not finished" in result.stderr


def test_an_interrupt_before_any_row_writes_an_empty_result(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _interrupt_on_call(monkeypatch, 1)
    result = _run(_inputs(tmp_path), "--output-format", "json")
    assert result.exit_code == EXIT_INTERRUPTED
    assert json.loads(result.stdout) == []
    assert "4 of 4 inputs not finished" in result.stderr


def test_an_interrupt_while_the_tree_loads_exits_130(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Ctrl-C while the tree loaded gave click's "Aborted!" and exit 1."""

    def interrupted(*args: Any, **kwargs: Any) -> Any:
        raise KeyboardInterrupt

    monkeypatch.setattr("evehap.run._load_phylotree", interrupted)
    result = _run(_inputs(tmp_path), "--output-format", "json")
    assert result.exit_code == EXIT_INTERRUPTED
    assert json.loads(result.stdout) == []
    assert "Interrupted while reading the tree: 4 of 4 inputs not finished" in result.stderr


# Review of B6: Ctrl-C in ``info`` or ``damage`` was click's "Aborted!", exit 1; it now
# exits 130 as ``classify`` and ``download`` do.


def _interrupt(*args: object, **kwargs: object) -> None:
    raise KeyboardInterrupt


@pytest.mark.parametrize(
    ("command", "where"),
    [("info", "evehap.cli.get_adapter"), ("damage", "evehap.cli.measure_libraries")],
)
def test_ctrl_c_in_info_and_damage_exits_130(
    monkeypatch: pytest.MonkeyPatch, command: str, where: str
) -> None:
    monkeypatch.setattr(where, _interrupt)
    result = CliRunner().invoke(main, [command, str(BAM)])
    assert result.exit_code == EXIT_INTERRUPTED, result.output
    assert "Interrupted" in result.stderr
    assert "Aborted" not in result.stderr
