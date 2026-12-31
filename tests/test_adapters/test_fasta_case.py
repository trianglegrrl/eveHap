"""A letter whose upper case is not one letter (the sharp s is ``SS``) in a FASTA record
(TASKS.md B22).

The reader upper-cased a record whole, which made it longer, and then used positions of the
longer text in the record itself: every cut of the alignment after the letter was a base
off, and whether the record was read, read wrongly or stopped with an internal error fell
to where the cuts lay. Such a letter is now what any other letter outside ASCII already is,
one character that is no base: the yardstick is the same record with an e acute in its
place, and the record aligned whole, without cuts.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import pytest
from click.testing import CliRunner

from evehap.adapters import fasta_alignment
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.fasta_engines import describe
from evehap.adapters.fasta_switch import ENGINE_ENV, FAST, REFERENCE
from evehap.cli import main
from evehap.core.letter_case import upper_case
from evehap.core.roots import rcrs_sequence
from evehap.resources import RCRS_FASTA
from tests.fasta_records import E_ACUTE, SHARP_S, records

REF = rcrs_sequence()
#: U+0149, whose upper case holds an N, and the ligature U+FB05, whose upper case is ST
N_APOSTROPHE = "\u0149"
LONG_ST = "\ufb05"
LONGER = (SHARP_S, N_APOSTROPHE, LONG_ST)
#: Every character whose upper case is not one character: 102 in Unicode 15 and 16
EVERY_LONGER = [chr(i) for i in range(sys.maxunicode + 1) if len(chr(i).upper()) != 1]
#: Cuts at least this many record bases apart; None is the record aligned whole
SPACINGS = (1000, 500, 250, None)


@pytest.fixture(autouse=True)
def _engine_not_set(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.delenv(ENGINE_ENV, raising=False)


# --- the upper case itself ------------------------------------------------------------------


def test_there_are_letters_whose_upper_case_is_longer() -> None:
    assert len(EVERY_LONGER) >= 100


@pytest.mark.parametrize("character", EVERY_LONGER, ids=[f"U+{ord(c):04X}" for c in EVERY_LONGER])
def test_a_letter_whose_upper_case_is_longer_stays_itself(character: str) -> None:
    assert upper_case("ac" + character + "gt") == "AC" + character + "GT"


def test_an_ascii_record_is_upper_cased() -> None:
    assert upper_case("acgtnRy-.") == "ACGTNRY-."


def test_a_letter_whose_upper_case_is_one_letter_is_upper_cased() -> None:
    assert upper_case("a" + E_ACUTE + "c") == "A\u00c9C"


def test_such_a_letter_beside_a_longer_one_is_upper_cased() -> None:
    assert upper_case(E_ACUTE + SHARP_S + "a") == "\u00c9" + SHARP_S + "A"


# --- a record ---------------------------------------------------------------------------------


def _reading(
    monkeypatch: pytest.MonkeyPatch,
    sequence: str,
    force: bool,
    spacing: int | None = 1000,
    engine: str = FAST,
) -> tuple[str, Any]:
    """The record's profile, every attribute, or its refusal, read with cuts ``spacing``
    apart."""
    adapter = FASTAAdapter(str(RCRS_FASTA), force_alignment=force)
    adapter.engine = engine
    with monkeypatch.context() as patch:
        if spacing is None:
            patch.setattr(fasta_alignment, "cuts", lambda ref, sample, engine=FAST: [])
        else:
            patch.setattr(fasta_alignment, "SPLIT_SPACING", spacing)
        try:
            return "profile", describe(adapter._profile("s", sequence))
        except Exception as error:  # noqa: BLE001 - a refusal is compared, of any type
            return "refusal", (type(error).__qualname__, str(error))


def _sharp_s_records(per_kind: int) -> list[Any]:
    return [record for record in records(per_kind) if SHARP_S in record.sequence]


SHARP = _sharp_s_records(2)
MANY_SHARP = _sharp_s_records(12)


def test_the_generated_records_with_a_sharp_s_are_of_seven_kinds() -> None:
    assert len({record.kind for record in MANY_SHARP}) == 7


def _cases(made: list[Any], spacings: tuple[int | None, ...]) -> list[Any]:
    return [
        pytest.param(
            record, character, spacing, id=f"{record.name}-U+{ord(character):04X}-{spacing}"
        )
        for record in made
        for character in LONGER
        for spacing in spacings
    ]


def _as_its_e_acute_sibling(
    monkeypatch: pytest.MonkeyPatch, record: Any, character: str, spacing: int | None
) -> bool:
    ours = _reading(monkeypatch, record.sequence.replace(SHARP_S, character), record.force, spacing)
    sibling = record.sequence.replace(SHARP_S, E_ACUTE)
    return ours == _reading(monkeypatch, sibling, record.force, None)


@pytest.mark.parametrize(("record", "character", "spacing"), _cases(SHARP[::2], (1000, None)))
def test_a_record_reads_as_with_an_e_acute_in_the_letter_s_place(
    monkeypatch: pytest.MonkeyPatch, record: Any, character: str, spacing: int | None
) -> None:
    """At every spacing of the cuts and aligned whole: the sibling is read whole."""
    assert _as_its_e_acute_sibling(monkeypatch, record, character, spacing)


@pytest.mark.slow
@pytest.mark.parametrize(("record", "character", "spacing"), _cases(MANY_SHARP, SPACINGS))
def test_every_record_reads_as_with_an_e_acute_in_the_letter_s_place(
    monkeypatch: pytest.MonkeyPatch, record: Any, character: str, spacing: int | None
) -> None:
    assert _as_its_e_acute_sibling(monkeypatch, record, character, spacing)


@pytest.mark.parametrize("record", SHARP, ids=[record.name for record in SHARP])
def test_the_reference_reader_reads_the_record_as_the_fast_one(
    monkeypatch: pytest.MonkeyPatch, record: Any
) -> None:
    by_reference = _reading(monkeypatch, record.sequence, record.force, engine=REFERENCE)
    assert by_reference == _reading(monkeypatch, record.sequence, record.force)


@pytest.mark.parametrize("record", SHARP, ids=[record.name for record in SHARP])
def test_the_e_acute_sibling_is_read_and_not_refused(
    monkeypatch: pytest.MonkeyPatch, record: Any
) -> None:
    """What the yardstick is: a profile, for each of the seven kinds."""
    sibling = record.sequence.replace(SHARP_S, E_ACUTE)
    assert _reading(monkeypatch, sibling, record.force)[0] == "profile"


@pytest.mark.parametrize("character", LONGER, ids=[f"U+{ord(c):04X}" for c in LONGER])
def test_a_letter_added_to_the_rcrs_is_one_inserted_character(
    monkeypatch: pytest.MonkeyPatch, character: str
) -> None:
    """By hand: the rCRS with one character more after 7000 has every base where the rCRS
    has it, so nothing after the letter is read a position on (no insertion but there)."""
    profile = FASTAAdapter(str(RCRS_FASTA))._profile("s", REF[:7000] + character + REF[7000:])
    assert set(profile.insertions) <= {7000}


@pytest.mark.parametrize("character", LONGER, ids=[f"U+{ord(c):04X}" for c in LONGER])
def test_a_letter_in_a_base_s_place_is_no_ambiguity_code(character: str) -> None:
    """The sharp s was read as the code S (C or G) twice, a mixed site."""
    record = REF[:3000] + REF[3001:5000] + character + REF[5001:]
    assert list(FASTAAdapter(str(RCRS_FASTA))._profile("s", record).heteroplasmic_sites) == []


# --- from the command line ---------------------------------------------------------------------


def _classified(tmp_path: Path, spacing: int, monkeypatch: pytest.MonkeyPatch) -> tuple[str, str]:
    """The command's messages and its table for four records with such a letter."""
    made = {record.kind: record for record in SHARP}
    fasta = tmp_path / "letters.fasta"
    lines = []
    for number, record in enumerate(made.values()):
        for character in LONGER:
            lines.append(f">r{number}_{ord(character):04X}")
            lines.append(record.sequence.replace(SHARP_S, character))
    fasta.write_text("\n".join(lines) + "\n", encoding="utf-8")
    out = tmp_path / f"calls.{spacing}.tsv"
    monkeypatch.setattr(fasta_alignment, "SPLIT_SPACING", spacing)
    result = CliRunner().invoke(
        main, ["classify", str(fasta), "--tree-type", "rcrs", "-o", str(out)]
    )
    return result.output, out.read_text(encoding="utf-8")


def test_no_record_with_such_a_letter_is_an_internal_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert "a bug in eveHap" not in _classified(tmp_path, 1000, monkeypatch)[0]


@pytest.mark.slow
def test_the_command_s_table_is_the_same_with_closer_cuts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    table = _classified(tmp_path, 1000, monkeypatch)[1]
    assert _classified(tmp_path, 250, monkeypatch)[1].replace(".250.", ".1000.") == table
