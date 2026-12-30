"""The candidate depth rules (``depth_rules``) patched over eveHap, for measurement only.

``install`` patches ``Classifier`` in the process it is called in; the simulation's workers
call it themselves (``depth_run``). Nothing in ``evehap/`` is changed. The modes:

- ``none``: nothing is patched.
- ``record``: every call is eveHap's own. For each sample, the node and quality every
  candidate would give are recorded from the one scoring pass (``Trace``), with whether
  the sample is complete input (``depth_rules.is_complete``). A candidate's recorded call
  is its walk over the profile eveHap scored: the pass that places a deletion beside an
  ambiguity code, before the scoring, is eveHap's own.
- a candidate's name: that rule decides the call of every complete profile, the
  deletion-placing pass and the minor-haplotype summary included; any other profile stays
  on eveHap's rule.

The port of the A36 harness (branch ``a36-nocalls``, 3ed2710): the same patch points, with
``Classifier._place`` as it is now (it takes the scorer, and the profile's facts:
TASKS.md R15).
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from types import MappingProxyType
from typing import Any

from evehap.core.backoff import Placement, Rooting
from evehap.core.classifier import Classifier
from evehap.core.profile import AlleleProfile
from evehap.core.profile_facts import ProfileFacts
from evehap.core.reported import unplaced_result
from evehap.output.result import HaplogroupResult
from tests.truth.simulation.depth_rules import (
    RULES,
    Rule,
    Shown,
    place_with,
    profile_is_complete,
)

#: A profile as scored: the ranking, the scorer that made it, the profile's facts if read
Scored = tuple[Sequence[tuple[str, float]], Any, ProfileFacts | None]

MODES = ("none", "record", *RULES)
_PATCHED = ("classify", "_call", "_place")


@dataclass(frozen=True)
class Call:
    """A candidate's call for one sample: the haplogroup (``NA`` for none) and quality."""

    call: str
    quality: str


@dataclass(frozen=True)
class Trace:
    """What every candidate would call one sample, whether or not it is complete.

    Attributes:
        sample_id: The profile's sample id
        complete: ``depth_rules.is_complete`` of the profile as scored
        coverage, depth: What that was decided from
        calls: Candidate name -> its call
    """

    sample_id: str
    complete: bool
    coverage: float
    depth: float | None
    calls: Mapping[str, Call]


class _State:
    """The mode installed in this process, and where the current classification is."""

    mode = "none"
    installed = False
    depth = 0  # nesting of Classifier._call
    top_calls = 0  # _call at depth 1 since Classifier.classify began: 1 is the sample's own
    traces: dict[str, Trace] = {}
    original: dict[str, Any] = {}


def install(mode: str) -> None:
    """Patch ``Classifier`` with ``mode`` in this process. Installing the same mode again
    changes nothing; a different one replaces it.

    Raises:
        ValueError: For a mode not in MODES
    """
    if mode not in MODES:
        raise ValueError(f"unknown mode {mode!r}; expected one of {', '.join(MODES)}")
    if mode == "none":
        uninstall()
        return
    _State.mode = mode
    if _State.installed:
        return
    patches = {"classify": _classify, "_call": _call, "_place": _place}
    for name in _PATCHED:
        _State.original[name] = getattr(Classifier, name)
        setattr(Classifier, name, patches[name])
    _State.installed = True


def uninstall() -> None:
    """Put ``Classifier`` back as it was."""
    for name, original in _State.original.items():
        setattr(Classifier, name, original)
    _State.original = {}
    _State.installed = False
    _State.mode = "none"


def installed_mode() -> str:
    """The mode in force in this process."""
    return _State.mode if _State.installed else "none"


def take_traces() -> dict[str, Trace]:
    """The traces recorded since the last call, by sample id; they are forgotten."""
    taken, _State.traces = _State.traces, {}
    return taken


def _classify(self: Classifier, profile: AlleleProfile) -> HaplogroupResult:
    _State.top_calls = 0
    result: HaplogroupResult = _State.original["classify"](self, profile)
    return result


def _call(self: Classifier, *args: Any, **kwargs: Any) -> Any:
    """``Classifier._call``, counted; what it returns is handed on as it is."""
    _State.depth += 1
    if _State.depth == 1:
        _State.top_calls += 1
    try:
        return _State.original["_call"](self, *args, **kwargs)
    finally:
        _State.depth -= 1


def _place(
    self: Classifier,
    profile: AlleleProfile,
    scores: Sequence[tuple[str, float]],
    rooting: Rooting,
    scorer: Any,
    facts: ProfileFacts | None = None,
) -> HaplogroupResult:
    """``Classifier._place``: eveHap's own row, recorded beside every candidate's
    (``record``), or replaced by the rule's for a complete profile (a candidate's name).
    ``scores`` is the scorer's ranking as the classifier hands it on, whichever engine
    made it, and ``facts`` the profile's, which eveHap's own row and every candidate's
    are built from alike."""
    first: HaplogroupResult = _State.original["_place"](
        self, profile, scores, rooting, scorer, facts
    )
    mode = _State.mode
    complete = profile_is_complete(profile)
    scored = (scores, scorer, facts)
    if mode != "record":
        if not complete:
            return first
        return candidate_rows(self, profile, scored, rooting, [RULES[mode]])[mode]
    if _State.depth == 1 and _State.top_calls == 1:
        rows = candidate_rows(self, profile, scored, rooting, list(RULES.values()))
        _State.traces[profile.sample_id] = Trace(
            sample_id=profile.sample_id,
            complete=complete,
            coverage=profile.coverage_fraction(),
            depth=profile.mean_depth(),
            calls=MappingProxyType(
                {name: Call(row.haplogroup, row.quality) for name, row in rows.items()}
            ),
        )
    return first


def candidate_rows(
    classifier: Classifier,
    profile: AlleleProfile,
    scored: Scored,
    rooting: Rooting,
    rules: Sequence[Rule],
) -> dict[str, HaplogroupResult]:
    """The row each of ``rules`` gives for a scored profile, whether or not it is complete:
    the rule's placement (``depth_rules.place_with``) made a result as eveHap makes its
    own. Rules that place the sample alike share one row."""
    scores, scorer, _ = scored
    shown = Shown.of(classifier, profile, rooting, scorer)
    made: dict[tuple, HaplogroupResult] = {}
    rows = {}
    for rule in rules:
        placement = place_with(rule, shown, scores, profile)
        key = (
            placement.node.haplogroup if placement.node is not None else None,
            placement.reference_fallback,
            placement.stopped_at,
            placement.refusal,
        )
        if key not in made:
            made[key] = _result(classifier, profile, scored, rooting, placement, shown)
        rows[rule.name] = made[key]
    return rows


def _result(
    classifier: Classifier,
    profile: AlleleProfile,
    scored: Scored,
    rooting: Rooting,
    placement: Placement,
    shown: Shown,
) -> HaplogroupResult:
    """The result of a placement, as the rest of ``Classifier._place`` builds it."""
    scores, scorer, facts = scored
    if placement.node is None:
        unplaced = unplaced_result(profile, placement)
        hinted: HaplogroupResult = classifier._with_damage_hint(
            unplaced, profile, placement, shown.observed[0]
        )
        return hinted
    placed: HaplogroupResult = classifier._placed(
        profile, (scores, scorer), rooting, placement, placement.node, shown.observed, facts
    )
    return placed
