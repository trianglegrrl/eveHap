"""An HSD line's skipped polymorphisms are named in a note on stderr (TASKS.md M7); the row
keeps HSD_SKIPPED_POLYS and its call."""

from __future__ import annotations

from pathlib import Path

from evehap.adapters.hsd import SKIPPED_WARNING, HSDAdapter


def _sample(tmp_path: Path, polys: str):
    path = tmp_path / "sample.hsd"
    path.write_text(f"s1\t1-16569\tH\t263G\t{polys}\n")
    return next(HSDAdapter().extract_profiles(str(path)))


def test_the_note_names_each_skipped_polymorphism(tmp_path: Path) -> None:
    sample = _sample(tmp_path, "73XY\t20000A")
    assert "1-16569: '73XY', '20000A'; write each as" in sample.notes[0]


def test_the_note_names_five_and_counts_the_rest(tmp_path: Path) -> None:
    sample = _sample(tmp_path, "\t".join(f"{n}XY" for n in range(100, 107)))
    assert "'104XY' and 2 more;" in sample.notes[0]


def test_the_row_still_carries_the_warning(tmp_path: Path) -> None:
    sample = _sample(tmp_path, "73XY")
    assert SKIPPED_WARNING in sample.profile.input_warnings


def test_a_line_with_nothing_skipped_has_no_note(tmp_path: Path) -> None:
    assert _sample(tmp_path, "73G").notes == ()


def test_the_note_quotes_an_id_with_a_quote_in_it(tmp_path: Path) -> None:
    path = tmp_path / "sample.hsd"
    path.write_text("it's\t1-16569\tH\t73XY\n")
    sample = next(HSDAdapter().extract_profiles(str(path)))
    assert 'sample "it\'s": skipped' in sample.notes[0]
