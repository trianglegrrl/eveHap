"""Whether a node lies below an ancestor whose branch the sample is off (TASKS.md A30),
and whether what speaks for the node is a commoner change of the tree than what speaks
against that ancestor (TASKS.md A42).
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


def _commoner_below_contradicted_branch(
    parents: Mapping[str, str | None],
    name: str,
    states: set[StateKey],
    conflicts_of: Callable[[str], frozenset[StateKey]],
    support_of: Callable[[str], frozenset[StateKey]],
    recurrence: Mapping[StateKey, int],
) -> bool:
    """Whether the sample is off the branch of an ancestor of ``name``
    (``_below_contradicted_branch``) and every state it shows for a branch below that
    ancestor, ``name``'s own or one between the two (``support_of``:
    ``evehap.core.branch_evidence.strong_support`` of a node's branch), is one the tree
    changes to on more branches (``recurrence``) than the least recurrent of the
    ancestor's states it is off at. The rarest site for is compared with the rarest site
    against; on as many branches, the answer is no. Then all that speaks for ``name``
    below the branch the sample is off is a commoner change than what speaks against
    (182T, on 10 branches of the RSRS tree, below H3 without 6776C, on 3: TASKS.md A42)."""
    held = [recurrence.get(change, 0) for change in support_of(name)]
    ancestor = parents[name]
    while ancestor is not None and parents[ancestor] is not None:
        against = [
            recurrence.get(change, 0)
            for change in conflicts_of(ancestor)
            if keeps_change(states, change)
        ]
        if against and (not held or min(held) > min(against)):
            return True
        held += [recurrence.get(change, 0) for change in support_of(ancestor)]
        ancestor = parents[ancestor]
    return False
