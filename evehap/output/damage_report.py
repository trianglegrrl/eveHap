"""The ``evehap damage`` report, as text and as JSON (TASKS.md A14, H6).

The rates are those of the library model the user chose (``--library-type``); the
library fit (``evehap.core.library_fit``) is reported beside them and decides only the
suggested ``classify`` options, never the model measured.
"""

from typing import Any, Dict, List, Optional, Tuple

from evehap.core.damage import BaseCount, DamageStats
from evehap.core.library import SINGLE_STRANDED
from evehap.core.library_fit import CANNOT_TELL, FIT_FLOOR, MIN_FIT_BASES, LibraryFit

# What each damage verdict tells the user (evehap.core.damage.DamageStats.verdict)
DAMAGE_VERDICT_TEXT = {
    "ancient": "damage patterns suggest ANCIENT DNA",
    "no damage": "no terminal damage detected (a UDG-treated ancient library shows none either)",
    "inconclusive": "too few reads, or rates too uncertain, to decide",
}

# The substitutions only each library type makes, in stored orientation
_SIGNAL_TEXT = {
    "double-stranded": "G->A at a forward read's right end, C->T at a reverse read's left end",
    "single-stranded": "C->T at a forward read's right end, G->A at a reverse read's left end",
}


def suggested_options(
    stats: Dict[str, DamageStats], fit: LibraryFit, library_type: str
) -> Optional[List[str]]:
    """``classify`` options to suggest: the damage filter for the fitted library (the
    measured one if the fit cannot tell), or None if that library's verdict is not
    ancient."""
    library = library_type if fit.verdict == CANNOT_TELL else fit.verdict
    if not stats[library].is_ancient:
        return None
    extra = ["--library-type", SINGLE_STRANDED] if library == SINGLE_STRANDED else []
    return ["--damage-filter", *extra]


def text_lines(stats: Dict[str, DamageStats], fit: LibraryFit, library_type: str) -> List[str]:
    """The report after the "Analyzing" and "Library" lines."""
    chosen = stats[library_type]
    three = chosen.three_prime_label
    lines = [f"\nReads analyzed: {chosen.total_reads:,}"]
    lines += _rate_lines("C->T from the 5' end", chosen.ct_by_position, chosen.ct_interior)
    lines += _rate_lines(f"{three} from the 3' end", chosen.ga_by_position, chosen.ga_interior)
    lines += [
        f"\nExcess over interior: C->T {chosen.ct_5prime_rate:.2%} (5'), "
        f"{three} {chosen.ga_3prime_rate:.2%} (3')",
        f"Verdict: {DAMAGE_VERDICT_TEXT[chosen.verdict]}",
    ]
    lines += _fit_lines(fit, library_type)
    options = suggested_options(stats, fit, library_type)
    if options:
        lines.append(f"Consider: evehap classify ... {' '.join(options)}")
    return lines


def _rate_lines(label: str, by_position: Tuple[BaseCount, ...], interior: BaseCount) -> List[str]:
    """One line per position from the damaged end: rate, 95% interval, counts."""
    lines = [f"\n{label} (position: rate [95% interval] damaged/total):"]
    for i, count in enumerate(by_position, start=1):
        low, high = count.interval()
        lines.append(
            f"  {i}: {count.rate:6.2%} [{low:.2%}-{high:.2%}] {count.changed}/{count.total}"
        )
    lines.append(f"  interior: {interior.rate:6.2%} {interior.changed}/{interior.total}")
    return lines


def _fit_lines(fit: LibraryFit, library_type: str) -> List[str]:
    verdict = fit.verdict
    head = CANNOT_TELL if verdict == CANNOT_TELL else f"fits {verdict}"
    lines = [f"\nLibrary fit: {head} (substitutions only one library type makes):"]
    for library, signal in fit.signals:
        low, high = signal.excess_interval()
        lines.append(
            f"  {library} only ({_SIGNAL_TEXT[library]}): excess {signal.excess:.2%} "
            f"[{low:.2%}-{high:.2%}], {signal.terminal.changed}/{signal.terminal.total} at "
            f"the end, interior {signal.interior.rate:.2%}"
        )
    if verdict == CANNOT_TELL:
        lines.append(
            f"  A library is named when its own signal is above {FIT_FLOOR:.0%} and the "
            f"other's at or below it, with 95% confidence, each from at least "
            f"{MIN_FIT_BASES} bases."
        )
    elif verdict != library_type:
        lines.append(f"  The rates above use the {library_type} model; see --library-type.")
    return lines


def json_report(
    path: str, stats: Dict[str, DamageStats], fit: LibraryFit, library_type: str
) -> Dict[str, Any]:
    """The report as a JSON-ready dict: both models, the fit, and the suggestion."""
    return {
        "file": path,
        "library_type": library_type,
        "reads_analyzed": stats[library_type].total_reads,
        "verdict": stats[library_type].verdict,
        "models": {library: _model_json(s) for library, s in stats.items()},
        "library_fit": _fit_json(fit),
        "suggested_options": suggested_options(stats, fit, library_type),
    }


def _count_json(count: BaseCount) -> Dict[str, Any]:
    low, high = count.interval()
    return {
        "changed": count.changed,
        "total": count.total,
        "rate": count.rate,
        "interval": [low, high],
    }


def _model_json(stats: DamageStats) -> Dict[str, Any]:
    def end(label: str, rows: Tuple[BaseCount, ...], interior: BaseCount, excess: float):
        return {
            "substitution": label,
            "by_position": [_count_json(c) for c in rows],
            "interior": _count_json(interior),
            "excess": excess,
        }

    return {
        "verdict": stats.verdict,
        "five_prime": end("C->T", stats.ct_by_position, stats.ct_interior, stats.ct_5prime_rate),
        "three_prime": end(
            stats.three_prime_label, stats.ga_by_position, stats.ga_interior, stats.ga_3prime_rate
        ),
    }


def _fit_json(fit: LibraryFit) -> Dict[str, Any]:
    signals = {}
    for library, signal in fit.signals:
        signals[library] = {
            "substitutions": _SIGNAL_TEXT[library],
            "terminal": _count_json(signal.terminal),
            "interior": _count_json(signal.interior),
            "excess": signal.excess,
            "excess_interval": list(signal.excess_interval()),
            "present": signal.is_present,
            "absent": signal.is_absent,
        }
    return {
        "verdict": fit.verdict,
        "min_bases": MIN_FIT_BASES,
        "floor": FIT_FLOOR,
        "signals": signals,
    }
