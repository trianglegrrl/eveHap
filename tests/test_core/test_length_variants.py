"""The spelling of a length-variant window and its guard (``evehap.core.length_variants``;
TASKS.md A38, A39), on windows of the rCRS with rates written here by hand.

The bases of a window are built from its tokens by ``_bases``, which shares no code with
the package. Costs are thousandths: a unit of a repeat 400, a transition no branch has
2000, a transversion or an indel no branch has 2667.
"""

import re

import pytest

from evehap.core.length_variants import (
    MOST_INSERTED,
    WINDOWS,
    Reading,
    Respelling,
    Run,
    TreeRates,
    Window,
    accepted,
    respelled,
    spell,
    steps,
    tree_rates,
    unpublished_indels,
)
from evehap.core.polys import DELETED
from evehap.core.tree_spellings import Combination
from tests.truth.haplotype import rcrs_sequence

RCRS = rcrs_sequence()
WINDOW = {window.first: window for window in WINDOWS}
HVS2 = WINDOW[302]
HVS1 = WINDOW[16175]
T_AND_C = WINDOW[451]
NINE = WINDOW[8268]
AC = WINDOW[512]
#: A tree of 1,000 branches that writes nothing
NO_RATES = TreeRates({}, {}, {}, 1000)
#: The states the bundled tree has in the two C tracts, with round counts
TRACT_RATES = TreeRates(
    {(16189, "C"): 100, (16192, "T"): 30, (16193, "T"): 10, (310, "C"): 10},
    {(16193, 16193): 4},
    {},
    5000,
)
_TOKEN = re.compile(r"(\d+)(?:\.(\d+))?([ACGTNd])")


def _parsed(tokens: str) -> tuple[dict[int, str], dict[int, str]]:
    """(alleles, inserted bases by anchor) of HSD tokens."""
    alleles: dict[int, str] = {}
    copies: dict[int, dict[int, str]] = {}
    for token in tokens.split():
        found = _TOKEN.fullmatch(token)
        assert found is not None, token
        position, copy, base = int(found[1]), found[2], found[3]
        if copy is None:
            alleles[position] = DELETED if base == "d" else base
        else:
            copies.setdefault(position, {})[int(copy)] = base
    inserted = {anchor: "".join(c[i] for i in sorted(c)) for anchor, c in copies.items()}
    return alleles, inserted


def _spelling(tokens: str) -> Combination:
    alleles, inserted = _parsed(tokens)
    return Combination(tuple(sorted(alleles.items())), tuple(sorted(inserted.items())))


def _bases(window: Window, tokens: str) -> str:
    """The sequence over the window of the rCRS with ``tokens``."""
    alleles, inserted = _parsed(tokens)
    parts = []
    for position in range(window.first, window.last + 1):
        allele = alleles.get(position, RCRS[position - 1])
        parts.append(("" if allele == DELETED else allele) + inserted.get(position, ""))
    return "".join(parts)


def _spelled(window: Window, tokens: str, rates: TreeRates = NO_RATES) -> Combination:
    return spell(window, _bases(window, tokens), rates, RCRS)


def _reading(window: Window, tokens: str) -> Reading:
    unread = tuple(p for p, allele in _parsed(tokens)[0].items() if allele == "N")
    read = " ".join(token for token in tokens.split() if not token.endswith("N"))
    return Reading(_bases(window, tokens), _spelling(read), unread)


# --- the cost of an event


def test_an_event_on_111_of_6381_branches_costs_the_third_of_its_log_odds() -> None:
    """(1 - r) / r is 56.49 for r = 111 / 6381; its log10 is 1.752; a third is 0.584."""
    assert TreeRates({}, {}, {}, 6381).cost(111, 2000) == 584


def test_a_rare_event_costs_no_more_than_the_cap() -> None:
    """One branch in a million is 2.0 by the formula; an event no branch has is capped."""
    assert TreeRates({}, {}, {}, 10**9).cost(1, 2667) == 2667


def test_the_events_new_on_each_branch_are_counted() -> None:
    """A root, a child with 5T, its child that adds a deletion of 7-8 and bases after 9, and
    a second child of the root with 5T again: 5T is new on two branches."""
    root: frozenset[tuple[int, str]] = frozenset()
    child = frozenset({(5, "T")})
    grandchild = child | {(7, DELETED), (8, DELETED), (9, ".1A"), (9, ".2C")}
    rates = tree_rates([(root, root), (child, root), (grandchild, child), (child, root)], 20)
    assert (dict(rates.substitutions), dict(rates.deletions), dict(rates.insertions)) == (
        {(5, "T"): 2},
        {(7, 8): 1},
        {(9, "AC"): 1},
    )


def test_the_branches_are_the_nodes() -> None:
    root: frozenset[tuple[int, str]] = frozenset()
    assert tree_rates([(root, root), (frozenset({(5, "T")}), root)], 20).branches == 2


# --- the spelling


def test_a_tract_without_its_t_is_the_transition_and_a_shorter_tract() -> None:
    """303-315 with the T gone is twelve C: 310C and one C fewer at the 3' end (Bandelt and
    Parson 2008, rule 2), not the deleted T an aligner writes."""
    assert _spelled(HVS2, "310d") == _spelling("310C 315d")


def test_two_longer_tracts_are_two_length_changes() -> None:
    """TASKS.md A39: eight C, T, six C."""
    assert _spelled(HVS2, "309.1C 309.2T 310C") == _spelling("309.1C 315.1C")


def test_a_unit_of_the_ac_repeat_is_deleted_at_its_3_prime_end() -> None:
    assert _spelled(AC, "515d 516d") == _spelling("523d 524d")


def test_the_tree_s_substitution_is_written_beside_the_repeat() -> None:
    """``513d 514d`` is GC deleted; with 513A known it is 513A and a unit of the repeat."""
    rates = TreeRates({(513, "A"): 30}, {}, {}, 5000)
    assert _spelled(AC, "513d 514d", rates) == _spelling("513A 523d 524d")


def test_without_the_tree_s_substitution_it_is_still_the_repeat() -> None:
    """513A is a transition: 2.0 and a unit, against two deleted bases at 2.667 each."""
    assert _spelled(AC, "513d 514d") == _spelling("513A 523d 524d")


def test_the_commoner_of_two_known_substitutions_is_written() -> None:
    """A T among the C of 16190-16193 with one C more: 16192T on 30 branches, 16193T on 10."""
    assert _spelled(HVS1, "16189C 16192.1T", TRACT_RATES) == _spelling("16189C 16191.1C 16192T")


def test_a_deletion_the_model_makes_of_units_and_a_base_is_moved_3_prime() -> None:
    """Bandelt's USA.HIS.000204: ``310C 315d 316d 317d``, not ``314d 315d 316d``."""
    assert _spelled(HVS2, "310C 315d 316d 317d") == _spelling("310C 315d 316d 317d")


def test_a_deletion_is_not_moved_over_a_substitution() -> None:
    """SWGDAM example 10: the deleted 16191 stays 5' of 16192T."""
    published = "16189C 16191d 16192T 16193.1C 16193.2C"
    assert _spelled(HVS1, published, TRACT_RATES) == _spelling(published)


def test_the_a_tract_s_length_is_a_transversion() -> None:
    """Bandelt's rule 2: AAAC of 16180-16183 with ten C is 16183C, not an indel pair."""
    assert _spelled(HVS1, "16183d 16189C 16193.1C", TRACT_RATES) == _spelling("16183C 16189C")


# --- a step, and an indel nobody publishes


@pytest.mark.parametrize(
    ("window", "tokens", "count"),
    [
        (NINE, "8277C 8279C 8280C", 3),
        (NINE, " ".join(f"8276.{i}C" for i in range(1, 10)), 9),
        (NINE, " ".join(f"{p}d" for p in range(8281, 8290)), 1),
        (AC, "523d 524d", 1),
        (AC, "521d 522d 523d 524d", 2),
        (HVS2, "315d 316d 317d", 1),
        (HVS2, "309.1C 309.2C 315.1C", 3),
        (HVS2, "309.1C 309.2T", 1),
    ],
)
def test_the_steps_of_a_spelling(window: Window, tokens: str, count: int) -> None:
    assert steps(window, _spelling(tokens)) == count


@pytest.mark.parametrize(
    ("window", "tokens", "count"),
    [
        (HVS2, "310d", 1),
        (HVS2, "315d", 0),
        (HVS2, "309.1C 309.2T 310C", 1),
        (HVS2, "309.1C 315.1C", 0),
        (HVS1, "16189d", 1),
        (HVS1, "16193d", 0),
        (AC, "513d 514d", 1),
        (AC, "523d 524d", 0),
    ],
)
def test_the_indels_nobody_publishes(window: Window, tokens: str, count: int) -> None:
    assert unpublished_indels(window, _spelling(tokens), NO_RATES, RCRS) == count


def test_an_indel_the_tree_writes_is_published() -> None:
    rates = TreeRates({}, {(249, 249): 15}, {}, 5000)
    assert unpublished_indels(WINDOW[246], _spelling("249d"), rates, RCRS) == 0


# --- the guard


def _taken(window: Window, old: str, new: str) -> bool:
    return accepted(window, _spelling(old), _spelling(new), NO_RATES, RCRS)


def test_a_spelling_of_fewer_steps_is_taken() -> None:
    assert _taken(HVS2, "309d 310d 311T", "309d 315d")


def test_a_spelling_of_more_steps_is_not() -> None:
    """NA18613's tract: two substitutions are not three steps."""
    assert not _taken(T_AND_C, "456T 460C", "455.1T 460C 463d")


def test_as_many_steps_are_not_taken_outside_the_two_c_tracts() -> None:
    assert not _taken(T_AND_C, "454C 455C 460C", "454d 455d 460C 463.1C 463.2C")


def test_as_many_steps_are_taken_in_a_c_tract() -> None:
    """Bandelt's rule 2 fixes the T: six C, T, six C is a shorter and a longer tract."""
    assert _taken(HVS2, "309T 310C", "309d 315.1C")


def test_a_spelling_nobody_publishes_is_replaced_by_a_longer_one() -> None:
    """``310d`` is one step and ``310C 315d`` two: the deleted T is what no source writes."""
    assert _taken(HVS2, "310d", "310C 315d")


def test_each_unit_of_a_repeat_is_a_step() -> None:
    """EF660935.1: three substitutions are not nine inserted C and nine deleted bases."""
    nine_c = " ".join(f"8276.{i}C" for i in range(1, 10))
    nine_deleted = " ".join(f"{p}d" for p in range(8281, 8290))
    assert not _taken(NINE, "8277C 8279C 8280C", f"{nine_c} {nine_deleted}")


def test_16189c_is_never_dropped() -> None:
    """Bandelt's CHN.ASN.000303, four steps both ways, in a C tract."""
    assert not _taken(HVS1, "16182C 16183T 16188T 16189C", "16182C 16183d 16184T 16193.1C")


def test_16189c_is_not_dropped_for_a_spelling_nobody_publishes_either() -> None:
    assert not _taken(HVS1, "16188.1T 16189C", "16189d 16190T")


def test_310c_may_go_back_to_the_t() -> None:
    """TASKS.md A39: the reader's 310C beside ``309.1CT`` is the rCRS's own T moved."""
    assert _taken(HVS2, "309.1C 309.2T 310C", "309.1C 315.1C")


def test_310c_may_not_become_a_deleted_base() -> None:
    assert not _taken(HVS2, "309.1T 310C", "310d 311T")


# --- what a reading is read as


def test_a_reading_already_as_spelled_stands() -> None:
    assert respelled(HVS2, _reading(HVS2, "310C 315d"), NO_RATES, RCRS) is None


def test_a_reading_is_respelled() -> None:
    assert respelled(HVS2, _reading(HVS2, "310d"), NO_RATES, RCRS) == Respelling(
        _spelling("310C 315d"), ()
    )


def test_the_longest_insertion_of_the_trees_is_spelled() -> None:
    """Two units of the nine-base repeat after 8289, written 5' by an aligner."""
    unit = "CCCCCTCTA"
    aligned = " ".join(f"8271.{i}{base}" for i, base in enumerate(unit * 2, start=1))
    published = " ".join(f"8289.{i}{base}" for i, base in enumerate(unit * 2, start=1))
    assert respelled(NINE, _reading(NINE, aligned), NO_RATES, RCRS) == Respelling(
        _spelling(published), ()
    )


def test_a_longer_insertion_is_left_as_the_reader_wrote_it() -> None:
    """Twenty T after 60 and a deleted 56, nineteen bases longer: no length variant."""
    inserted = " ".join(f"60.{i}T" for i in range(1, MOST_INSERTED + 3))
    assert respelled(WINDOW[53], _reading(WINDOW[53], f"56d {inserted}"), NO_RATES, RCRS) is None


def test_a_deletion_at_the_window_s_edge_is_left() -> None:
    """It may go on outside the window."""
    window = Window(302, 318, (Run(303, 309, "C"), Run(311, 315, "C")))
    assert respelled(window, _reading(window, "302d 310d"), NO_RATES, RCRS) is None


def test_bases_inserted_after_the_last_position_are_left() -> None:
    assert respelled(HVS2, _reading(HVS2, "310d 318.1A"), NO_RATES, RCRS) is None


# --- an unread base


def test_a_tract_with_an_unread_base_carries_16189c() -> None:
    """TASKS.md A38, JQ044839.1: ``CCCCCCCNC`` for 16184-16193. Whatever the N is, the
    tract has no T at 16189; where the shorter tract's deletion and the N lie differs by
    reading (``16193d``, or ``16191d 16192T`` if the N is a T), so 16191-16193 are unread."""
    reading = _reading(HVS1, "16189d 16192N")
    assert respelled(HVS1, reading, TRACT_RATES, RCRS) == Respelling(
        _spelling("16189C"), (16191, 16192, 16193)
    )


def test_an_unread_base_beside_a_reading_that_stands_changes_nothing() -> None:
    assert respelled(HVS1, _reading(HVS1, "16189C 16178N"), TRACT_RATES, RCRS) is None


def test_an_unread_base_away_from_the_change_stays_the_one_unread() -> None:
    """The N at 16178 is not the tract's: the tract is spelled and 16178 alone is unread."""
    reading = _reading(HVS1, "16178N 16189d")
    assert respelled(HVS1, reading, TRACT_RATES, RCRS) == Respelling(
        _spelling("16189C 16193d"), (16178,)
    )
