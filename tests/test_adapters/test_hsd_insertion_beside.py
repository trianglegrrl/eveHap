"""An HSD insertion is moved 3' along the rCRS up to, and not past, the first position the
line lists as not the rCRS base (TASKS.md B23 gap 10; ``docs/design/hsd-notation.md``).

The sample is not the rCRS at such a position, so the repeat the insertion could slide
along ends there. The rCRS has A at 5747-5752, AC five times at 515-524 and C at
16190-16193 (NC_012920). ``spelled`` writes the sequence a line stands for, so each
expected placement is checked to be the sequence as written.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from evehap.adapters.hsd import HSDAdapter
from tests.empop_notation_forms import spelled


def _insertions(tmp_path: Path, polys: str) -> dict[int, str]:
    path = tmp_path / "sample.hsd"
    path.write_text(f"s1\t1-16569\tH\t{polys}\n", encoding="utf-8")
    profile = next(HSDAdapter().extract_profiles(str(path))).profile
    assert profile is not None
    return profile.insertions


#: (the line, the insertion as stored: anchor and bases)
STOPPED = [
    ("5748.1A 5750G", (5749, "A")),
    ("16191.1C 16192T", (16191, "C")),
    ("516.1AC 520G", (519, "CA")),
    # the deletion is itself moved to the 3' end of the run of A, 5752 (TASKS.md A24), and
    # the insertion stops before it
    ("5748.1A 5750d", (5751, "A")),
    ("5748.1A 5750N", (5749, "A")),
    ("5748.1A 5750R", (5749, "A")),
    ("5748.1A 5750G!", (5749, "A")),
]


@pytest.mark.parametrize(("polys", "stored"), STOPPED)
def test_an_insertion_stops_before_a_listed_position(
    tmp_path: Path, polys: str, stored: tuple[int, str]
) -> None:
    assert _insertions(tmp_path, polys) == {stored[0]: stored[1]}


@pytest.mark.parametrize(
    ("written", "stored"),
    [
        ("5748.1A 5750G", "5749.1A 5750G"),
        ("16191.1C 16192T", "16191.1C 16192T"),
        ("516.1A 516.2C 520G", "519.1C 519.2A 520G"),
    ],
)
def test_the_stored_insertion_is_the_sequence_as_written(written: str, stored: str) -> None:
    assert spelled(written) == spelled(stored)


@pytest.mark.parametrize(
    ("polys", "stored"),
    [
        # nothing listed in the run: the 3'-most anchor, as before
        ("5748.1A", (5752, "A")),
        # the rCRS base listed (A at 5750) says the run goes on
        ("5748.1A 5750A", (5752, "A")),
        # a position listed 5' of the insertion, or 3' of the run, stops nothing
        ("5747G 5748.1A", (5752, "A")),
        ("5748.1A 5753G", (5752, "A")),
        ("516.1AC", (524, "AC")),
    ],
)
def test_an_insertion_with_nothing_listed_in_its_way_goes_to_the_end_of_the_run(
    tmp_path: Path, polys: str, stored: tuple[int, str]
) -> None:
    assert _insertions(tmp_path, polys) == {stored[0]: stored[1]}
