"""Whether a node lies below an ancestor whose branch the sample is off (TASKS.md A30),
and whether a stable state of the sample's speaks for the node all the same (TASKS.md A42).
Moved out of ``evehap.core.backoff``, which re-exports ``_below_contradicted_branch``.
"""

from collections.abc import Callable, Mapping

from evehap.core.branch_evidence import StateKey, keeps_change


def _below_contradicted_branch(
    parents: Mapping[str, str | None],
    name: str,
    states: set[StateKey],
    conflicts_of: Callable[[str], frozenset[StateKey]],
) -> bool:
    """Whether the sample is off the branch of an ancestor of ``name`` (whose expected
    states are ``states``): the ancestor's ``stable_conflicts`` include a change ``name``
    keeps (``keeps_change``). A change a later branch undoes says nothing against
    ``name``: its samples show the later state. The root has no parent branch: its branch
    is its difference from rCRS, which an rCRS sample contradicts at every state, so it is
    not asked."""
    ancestor = parents[name]
    while ancestor is not None and parents[ancestor] is not None:
        if any(keeps_change(states, change) for change in conflicts_of(ancestor)):
            return True
        ancestor = parents[ancestor]
    return False


def _unsupported_below_contradicted_branch(
    parents: Mapping[str, str | None],
    name: str,
    states: set[StateKey],
    conflicts_of: Callable[[str], frozenset[StateKey]],
    stable_support_of: Callable[[str], int],
) -> bool:
    """Whether the sample is off the branch of an ancestor of ``name``
    (``_below_contradicted_branch``) and shows no stable state for any branch below that
    ancestor, ``name``'s own or one between the two (``stable_support_of``:
    ``evehap.core.branch_evidence.stable_support`` of a node's branch). Then all that
    speaks for ``name`` below the branch the sample is off is at states the tree changes
    on many branches (182T below H3 without 6776C: TASKS.md A42)."""
    below = stable_support_of(name)
    ancestor = parents[name]
    while ancestor is not None and parents[ancestor] is not None:
        off = any(keeps_change(states, change) for change in conflicts_of(ancestor))
        if off and below == 0:
            return True
        below += stable_support_of(ancestor)
        ancestor = parents[ancestor]
    return False
