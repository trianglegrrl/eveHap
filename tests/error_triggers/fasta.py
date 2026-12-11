"""FASTA inputs: the errors they cause (TASKS.md M7)."""

from __future__ import annotations

import gzip
import random
from pathlib import Path

from evehap.core.roots import rcrs_sequence
from tests.error_triggers.base import Trigger, _classify, _fasta, _write


def _fasta_empty(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.fasta", "ACGT\n"), "--format", "fasta")


def _fasta_not_utf8(tmp: Path) -> list[str]:
    path = tmp / "sample.fasta"
    path.write_bytes(b">s1\nACGT\nAC\xffGT\n")
    return _classify(str(path))


def _fasta_not_mtdna(tmp: Path) -> list[str]:
    return _classify(_fasta(tmp))


def _fasta_too_costly(tmp: Path) -> list[str]:
    """Two rCRS genomes end to end with half the bases masked at random: no exact run of
    20 bases to cut the alignment at, and too long to align whole."""
    rng = random.Random(7)
    masked = "".join(b if rng.random() < 0.5 else "N" for b in rcrs_sequence() * 2)
    return _classify(_write(tmp / "sample.fasta", f">s1\n{masked}\n"))


def _fasta_not_mtdna_long(tmp: Path) -> list[str]:
    """40,000 random bases: longer than any mtDNA record, with no stretch of the reference."""
    rng = random.Random(7)
    record = "".join(rng.choice("ACGT") for _ in range(40_000))
    return _classify(_write(tmp / "sample.fasta", f">s1\n{record}\n"))


def _fasta_too_long(tmp: Path) -> list[str]:
    return _classify(_write(tmp / "sample.fasta", ">s1\n" + "ACGT" * 2_500_001 + "\n"))


def _fasta_bad_gzip(tmp: Path) -> list[str]:
    path = tmp / "sample.fasta.gz"
    path.write_bytes(gzip.compress(b">s1\n" + b"ACGT" * 1000)[:-10])
    return _classify(str(path))


def _fasta_sample_not_found(tmp: Path) -> list[str]:
    return _classify(_fasta(tmp), "--sample-id", "NOPE")


FASTA_TRIGGERS = [
    Trigger(
        "fasta-empty",
        _fasta_empty,
        1,
        "sample.fasta",
        None,
        "starts with a '>' line",
        "add a '>' line naming the sample before each sequence",
        sites=("adapters/samples.py:select_samples", "cli.py:_write_results"),
    ),
    Trigger(
        "fasta-not-utf8",
        _fasta_not_utf8,
        1,
        "sample.fasta",
        "line 3",
        "is not UTF-8 text",
        "is not UTF-8 text; check the file is not damaged, or save it as plain ASCII or UTF-8 text",
        sites=("cli.py:_write_results",),
    ),
    Trigger(
        "fasta-not-mtdna",
        _fasta_not_mtdna,
        1,
        "sample.fasta",
        "'s1'",
        "does not look like human mtDNA",
        "check that the record is human mtDNA, and leave it out if it is not",
        sites=("adapters/fasta_placement.py:_judged_reverse", "cli.py:_write_results"),
    ),
    Trigger(
        "fasta-not-mtdna-long",
        _fasta_not_mtdna_long,
        1,
        "sample.fasta",
        "'s1'",
        "it is longer than any mtDNA record",
        "check that the record is human mtDNA",
        sites=("adapters/fasta_placement.py:_check_unanchored_length",),
    ),
    Trigger(
        "fasta-too-costly",
        _fasta_too_costly,
        1,
        "sample.fasta",
        "'s1'",
        "too costly to align",
        "give a VCF of the calls instead, or a shorter sequence",
        slow=True,
        sites=("adapters/fasta_alignment.py:_check_pieces", "cli.py:_write_results"),
    ),
    Trigger(
        "fasta-too-long",
        _fasta_too_long,
        1,
        "sample.fasta",
        "'s1'",
        "it is not an mtDNA sequence",
        "give the mtDNA sequence alone",
        sites=("cli.py:_write_results",),
    ),
    Trigger(
        "fasta-bad-gzip",
        _fasta_bad_gzip,
        1,
        "sample.fasta.gz",
        None,
        "ends early",
        "gzip -t",
        sites=("adapters/fasta_reading.py:_records", "cli.py:_write_results"),
    ),
    Trigger(
        "fasta-sample-not-found",
        _fasta_sample_not_found,
        1,
        "sample.fasta",
        "'NOPE'",
        "not found in",
        "; give one of them to --sample-id",
        sites=("adapters/samples.py:select_samples", "cli.py:_write_results"),
    ),
]
