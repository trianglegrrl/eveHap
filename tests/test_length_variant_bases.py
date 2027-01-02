"""Whatever a FASTA's length-variant windows are read as, the profile still says the
record's own bases (TASKS.md A39; the review of the build, 2027-01-02).

The model spells a window's bases, and it may put an insertion of its own at the position
before the window, where the reader may already have written one: the record's bases
there were then written over (``301.1G 303.1A`` came out ``301.1C 309d``). A spelling is
now taken only if it gives the window's bases back. Here every profile is rebuilt into a
sequence from its own lists (``sequence_of``, no eveHap code) and compared with the
sequence that was read.
"""

import pytest

from evehap.core.length_variants import WINDOWS, Window
from evehap.core.roots import rcrs_sequence
from tests.empop_notation_forms import spelled
from tests.length_variant_reading import classifier, profile_of, says, sequence_given, sequence_of
from tests.length_variant_sets import BANDELT_TABLE_1, HUBER_JQ703076, HUBER_REALIGNMENTS
from tests.test_length_variant_sets import _rules, single_tokens

#: What is inserted after the position before a window
INSERTED = ("A", "C", "G", "T", "TTC", "CTG", "GA", "AC", "CA", "TG")
#: How many positions from a window's first get the one change
REACH = 9


def before_and_inside(window: Window) -> list[str]:
    """Each of ``INSERTED`` after the position before ``window`` with one change at one of
    its first positions: a deletion, each other base, each base inserted."""
    anchor = window.first - 1
    out = []
    for inserted in INSERTED:
        before = " ".join(f"{anchor}.{copy}{base}" for copy, base in enumerate(inserted, 1))
        for position in range(window.first, window.first + REACH):
            others = [base for base in "ACGT" if base != rcrs_sequence()[position - 1]]
            changes = [f"{position}d"]
            changes += [f"{position}{base}" for base in others]
            changes += [f"{position}.1{base}" for base in "ACGT"]
            out += [f"{before} {change}" for change in changes]
    return out


@pytest.mark.slow
@pytest.mark.parametrize("window", WINDOWS, ids=lambda window: f"{window.first}-{window.last}")
def test_an_insertion_before_a_window_and_a_change_in_it_keep_their_bases(
    window: Window,
) -> None:
    """Before the check, 73 of the 5,245 of these whose reader's profile has the
    insertion before the window lost bases on rcrs, and 72 on rsrs. Each sequence is read
    once and spelled on both trees."""
    lost = []
    for tokens in before_and_inside(window):
        profile = profile_of(tokens)
        lost += [
            (tree, tokens)
            for tree in ("rcrs", "rsrs")
            if sequence_of(classifier(tree).read_length_variants(profile)) != spelled(tokens)
        ]
    assert lost == []


def test_each_window_has_720_of_them() -> None:
    assert {len(before_and_inside(window)) for window in WINDOWS} == {720}


def _published() -> list[str]:
    """Every alignment of the three published sets, as tokens."""
    huber = [tokens for pair in HUBER_REALIGNMENTS for tokens in pair] + [HUBER_JQ703076]
    bandelt = [tokens for _, tokens in BANDELT_TABLE_1]
    rules = [" ".join(single_tokens(tokens)) for pair in _rules() for tokens in pair]
    return huber + bandelt + rules


@pytest.mark.parametrize("tree", ["rcrs", "rsrs"])
def test_the_published_alignments_keep_their_bases(tree: str) -> None:
    """An unread base of Bandelt's (``514N``) aside, and whatever the step leaves unread
    beside it."""
    lost = [
        tokens
        for tokens in _published()
        if not says(
            classifier(tree).read_length_variants(profile_of(tokens)), sequence_given(tokens)
        )
    ]
    assert lost == []
