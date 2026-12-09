"""A sample that fails, for any reason, gets its own row and the file goes on (TASKS.md B3).

A sample whose reading or classification raises gets a failed row naming the file, the
sample and the exception; the samples after it are still read and classified. An
exception that is not a known bad-input error (ValueError) is a bug: its row says
"unexpected error <Type>" so it is not mistaken for a bad input, and the run exits 1.
KeyboardInterrupt still stops the run.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner, Result

from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.hsd import HSDAdapter
from evehap.adapters.vcf import VCFAdapter
from evehap.cli import main
from evehap.core.classifier import Classifier
from evehap.errors import InputError
from evehap.exit_codes import EXIT_INPUT_FAILED, EXIT_INTERRUPTED
from tests.test_multi_sample import WRITERS
from tests.truth.haplotype import haplotype

NODES = {"s1": "H1", "s2": "J1c2", "s3": "U5b1"}
HAPS = {sample: haplotype("rcrs", node) for sample, node in NODES.items()}
BROKEN = "s2"


def _run(path: Path) -> Result:
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    return CliRunner().invoke(main, args)


def _breaking(original: Callable[..., Any], sample_of: Callable[..., str], error: BaseException):
    """``original``, raising ``error`` when called for sample BROKEN."""

    def wrapper(*args: Any, **kwargs: Any) -> Any:
        if sample_of(*args, **kwargs) == BROKEN:
            raise error
        return original(*args, **kwargs)

    return wrapper


#: Per format, the per-sample reading method to break and how to tell its sample
BREAK_POINTS: dict[str, tuple] = {
    "fasta": (FASTAAdapter, "_profile", lambda self, sample_id, seq: sample_id),
    "hsd": (HSDAdapter, "_profile", lambda self, sample_id, data: sample_id),
    "vcf": (
        VCFAdapter,
        "_read_sample",
        lambda self, record, sample, caller, profile, *rest: (profile.sample_id),
    ),
}


def _break_reading(monkeypatch: pytest.MonkeyPatch, fmt: str, error: BaseException) -> None:
    cls, name, sample_of = BREAK_POINTS[fmt]
    monkeypatch.setattr(cls, name, _breaking(getattr(cls, name), sample_of, error))


@pytest.mark.parametrize("fmt", sorted(WRITERS))
def test_an_unexpected_error_fails_that_sample_only(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fmt: str
) -> None:
    path = WRITERS[fmt](tmp_path / f"multi.{fmt}", HAPS)
    _break_reading(monkeypatch, fmt, OverflowError("too many"))
    result = _run(path)
    rows = json.loads(result.stdout)
    assert [r["sample_id"] for r in rows] == list(HAPS)
    assert [r["status"] for r in rows] == ["ok", "error", "ok"]
    assert [rows[0]["haplogroup"], rows[2]["haplogroup"]] == ["H1", "U5b1"]
    error = rows[1]["error"]
    assert "unexpected error OverflowError: too many" in error
    assert str(path) in error
    assert repr(BROKEN) in error
    assert result.exit_code == EXIT_INPUT_FAILED


def test_an_unexpected_error_finishing_a_vcf_sample_fails_that_sample_only(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A VCF sample's calls are merged after every record is read (``_finish``); an
    error there that is not a bad input still fails that sample only."""
    path = WRITERS["vcf"](tmp_path / "multi.vcf", HAPS)
    finish = _breaking(
        VCFAdapter._finish, lambda self, state, *rest: state.profile.sample_id, KeyError("x")
    )
    monkeypatch.setattr(VCFAdapter, "_finish", finish)
    rows = json.loads(_run(path).stdout)
    assert [r["status"] for r in rows] == ["ok", "error", "ok"]
    assert "unexpected error KeyError" in rows[1]["error"]


@pytest.mark.parametrize("fmt", sorted(WRITERS))
def test_a_bad_input_error_is_not_called_unexpected(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fmt: str
) -> None:
    path = WRITERS[fmt](tmp_path / f"multi.{fmt}", HAPS)
    # a reader's refusal is an InputError; a plain ValueError is a bug (TASKS.md B10)
    _break_reading(monkeypatch, fmt, InputError("bad line"))
    rows = json.loads(_run(path).stdout)
    assert [r["status"] for r in rows] == ["ok", "error", "ok"]
    assert "bad line" in rows[1]["error"]
    assert "unexpected" not in rows[1]["error"]


@pytest.mark.parametrize("fmt", sorted(WRITERS))
def test_a_classifier_error_fails_that_sample_only(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fmt: str
) -> None:
    path = WRITERS[fmt](tmp_path / f"multi.{fmt}", HAPS)
    classify = Classifier.classify
    monkeypatch.setattr(
        Classifier,
        "classify",
        _breaking(classify, lambda self, profile, *a, **k: profile.sample_id, KeyError("x")),
    )
    result = _run(path)
    rows = json.loads(result.stdout)
    assert [r["status"] for r in rows] == ["ok", "error", "ok"]
    assert "unexpected error KeyError" in rows[1]["error"]
    assert result.exit_code == EXIT_INPUT_FAILED


@pytest.mark.parametrize("fmt", sorted(WRITERS))
def test_an_interrupt_while_reading_a_sample_still_stops_the_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, fmt: str
) -> None:
    path = WRITERS[fmt](tmp_path / f"multi.{fmt}", HAPS)
    _break_reading(monkeypatch, fmt, KeyboardInterrupt())
    assert _run(path).exit_code == EXIT_INTERRUPTED


def test_a_reverse_complemented_record_does_not_stop_the_file(tmp_path: Path) -> None:
    """The middle record is the reverse complement of a
    genome. It used to raise OverflowError from the aligner, ending the file there with
    one row under the file's path instead of rows for the middle and last records."""
    complement = str.maketrans("ACGT", "TGCA")
    sequences = {s: hap.sequence() for s, hap in HAPS.items()}
    sequences[BROKEN] = sequences[BROKEN].translate(complement)[::-1]
    path = tmp_path / "rc_mid.fasta"
    path.write_text("".join(f">{s}\n{seq}\n" for s, seq in sequences.items()))
    rows = json.loads(_run(path).stdout)
    assert [r["sample_id"] for r in rows] == list(HAPS)
    assert [rows[0]["haplogroup"], rows[2]["haplogroup"]] == ["H1", "U5b1"]
