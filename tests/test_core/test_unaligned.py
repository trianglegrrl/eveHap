"""The search for the tree's spelling of a sample's bases in a window
(``evehap.core.unaligned``; TASKS.md B23, R-306), on trees small enough to work by hand.

The reference is ``CAAAG`` (positions 1 to 5). A sample that deletes the C reads ``AAAG``.
A node with ``1A 4d`` spells the same four bases: A for the C, and one A fewer in the run.
"""

from evehap.core.polys import DELETED, parse_poly
from evehap.core.tree_spellings import Combination
from evehap.core.unaligned import INSERTED, Respelling, TreeSpellings, respelling, windows

REFERENCE = "CAAAG"
WINDOW = (1, 5)
#: The sample: position 1 deleted
SAMPLE = Combination(((1, DELETED),), ())
ONE_NODE = [[(1, "A"), (4, DELETED)]]
#: A second node that spells the same bases with the deletion at another A of the run
TWO_NODES = [*ONE_NODE, [(1, "A"), (2, DELETED)]]
#: What is compared where nothing is found, so that an assertion holds one expectation
NOTHING = Respelling((), (), ())


def _tree(nodes: list, hotspots: tuple[str, ...] = (), unscored: tuple[str, ...] = ()):
    return TreeSpellings(nodes, nodes, hotspots, [parse_poly(poly) for poly in unscored])


def test_the_one_spelling_of_the_tree_is_found() -> None:
    assert respelling(SAMPLE, WINDOW, _tree(ONE_NODE), REFERENCE) == Respelling(
        read=((1, DELETED),),
        tree=((1, "A"), (4, DELETED)),
        unmatched=((1, "A"), (4, DELETED)),
    )


def test_two_spellings_with_as_few_differences_name_none() -> None:
    assert respelling(SAMPLE, WINDOW, _tree(TWO_NODES), REFERENCE) is None


def test_a_tree_without_a_spelling_names_none() -> None:
    assert respelling(SAMPLE, WINDOW, _tree([[(5, "T")]]), REFERENCE) is None


def test_a_node_is_taken_whole() -> None:
    """The node's ``5T`` is in the window and the sample has a G there: not its bases."""
    tree = _tree([[(1, "A"), (4, DELETED), (5, "T")]])
    assert respelling(SAMPLE, WINDOW, tree, REFERENCE) is None


def test_a_spelling_that_gives_up_a_state_the_sample_has_names_none() -> None:
    """The sample has a node's ``1A`` and deletes the G: ``AAAA``. Another node's ``1d 5A``
    gives the same bases without ``1A``, which the sample gives the tree."""
    sample = Combination(((1, "A"), (5, DELETED)), ())
    tree = _tree([[(1, "A")], [(1, DELETED), (5, "A")]])
    assert respelling(sample, WINDOW, tree, REFERENCE) is None


def test_that_spelling_is_found_for_a_sample_without_the_state() -> None:
    """The same two bases changed, with no state of the tree among them: ``1G 5d`` is
    ``GAAA``, and no node spells that; ``1d 5A`` spells ``AAAA`` for a sample that has
    ``1A`` from no node."""
    sample = Combination(((1, "A"), (5, DELETED)), ())
    found = respelling(sample, WINDOW, _tree([[(1, DELETED), (5, "A")]]), REFERENCE)
    assert (found or NOTHING).tree == ((1, DELETED), (5, "A"))


def test_a_substitution_of_the_samples_own_stays() -> None:
    """``5C`` is no state of the tree: it is the sample's, beside either spelling."""
    sample = Combination(((1, DELETED), (5, "C")), ())
    found = respelling(sample, WINDOW, _tree(ONE_NODE), REFERENCE)
    assert (found or NOTHING).read == ((1, DELETED),)


def test_a_hotspot_is_no_unmatched_state() -> None:
    """``1A`` a hotspot and ``4d`` a node's: only 4d is unmatched."""
    found = respelling(SAMPLE, WINDOW, _tree([[(4, DELETED)]], ("1A",)), REFERENCE)
    assert (found or NOTHING).unmatched == ((4, DELETED),)


def test_a_deletion_and_an_insertion_that_make_one_indel_are_no_spelling() -> None:
    """The sample inserts an A after 4: ``CAAAAG``. A node's ``2d 4.1AA`` gives the same
    bases, and nobody writes one inserted A so."""
    tree = _tree([[(2, DELETED), (4, ".1AA")]])
    assert respelling(Combination((), ((4, "A"),)), WINDOW, tree, REFERENCE) is None


def test_the_tree_knows_a_state_of_a_node() -> None:
    assert _tree(ONE_NODE).knows((4, DELETED))


def test_the_tree_does_not_know_a_deletion_no_node_has() -> None:
    assert not _tree(ONE_NODE).knows((1, DELETED))


def test_the_tree_knows_a_hotspot() -> None:
    """A hotspot is read against the rCRS: Haplogrep's ``315.1C``."""
    assert _tree([], ("315.1C",)).knows((315, INSERTED + "C"))


def test_the_tree_knows_an_insertion_whose_length_it_does_not_say() -> None:
    """``4.XA``: any number of A after 4, as PhyloTree's ``965.XC``."""
    assert _tree([], unscored=("4.XA",)).knows((4, INSERTED + "AA"))


def test_an_insertion_of_other_bases_there_is_not_known() -> None:
    assert not _tree([], unscored=("4.XA",)).knows((4, INSERTED + "AC"))


def test_the_tree_knows_any_state_at_a_position_it_writes_without_one() -> None:
    assert _tree([], unscored=("4",)).knows((4, INSERTED + "C"))


def test_a_window_is_the_reach_either_side() -> None:
    assert windows([100], 16569, reach=12) == [(88, 112)]


def test_a_run_of_positions_has_one_window() -> None:
    assert windows([514, 513], 16569, reach=12) == [(501, 526)]


def test_windows_apart_stay_two() -> None:
    assert windows([100, 200], 16569, reach=12) == [(88, 112), (188, 212)]


def test_a_window_is_cut_at_the_ends() -> None:
    assert windows([3, 16560], 16569, reach=12) == [(1, 15), (16548, 16569)]
