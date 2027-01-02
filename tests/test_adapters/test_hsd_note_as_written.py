"""The note of a skipped token quotes the token as the line writes it, not as the reader
was given it after the notation's rules (TASKS.md B23).

The rules hand the reader `5752.2N` for `5752.2a` (an inserted base in lower case is
unknown) and `5752.2A` under --notation phylotree. Refused there (no `5752.1`), the token
the user has to find in the file is the one written.
"""

from __future__ import annotations

import pytest

from tests.empop_notation_forms import SKIPPED, motif
from tests.hsd_lines import Ran, run_lines

REASON = "the insertion is not numbered from 1"
#: key: (options, the tokens written, each token the note must quote)
LINES = {
    "lower": ((), "5752.2a", ["5752.2a"]),
    "one of two lower": ((), "5752.2Cc", ["5752.2Cc"]),
    "two": ((), "5752.2a 5752.3c", ["5752.2a", "5752.3c"]),
    "two that are given alike": ((), "5752.2a 5752.2c", ["5752.2a", "5752.2c"]),
    "as empop": (("--notation", "empop"), "5752.2a", ["5752.2a"]),
    "as phylotree": (("--notation", "phylotree"), "5752.2a", ["5752.2a"]),
    "upper, as written": ((), "5752.2A 152c", ["5752.2A"]),
}


@pytest.fixture(scope="module")
def ran(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Ran]:
    return {
        key: run_lines(
            tmp_path_factory.mktemp("written"), {key: f"{motif('H40')} {tokens}"}, *options
        )
        for key, (options, tokens, _) in LINES.items()
    }


@pytest.mark.parametrize("key", LINES)
def test_the_note_quotes_the_token_as_written_with_its_reason(key: str, ran: dict) -> None:
    quoted = ", ".join(f"{token!r} ({REASON})" for token in LINES[key][2])
    assert f"1-16569: {quoted}; write each as" in ran[key].stderr


@pytest.mark.parametrize("key", LINES)
def test_the_token_is_skipped_all_the_same(key: str, ran: dict) -> None:
    assert SKIPPED in ran[key].rows[key]["warnings"]


@pytest.mark.parametrize("key", [key for key in LINES if LINES[key][1].lower() == "5752.2a"])
def test_the_refused_insertion_is_not_read(key: str, ran: dict) -> None:
    """H40a is H40 with 5752.1A, which `5752.2a` read as a first, firm base would be; the
    other lines would be no node's insertion however they were read."""
    assert ran[key].rows[key]["haplogroup"] == "H40"
