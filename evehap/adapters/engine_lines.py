"""Which lines of some functions a piece of work reached, for a comparison of two
implementations to show that its inputs reach all of the new one (TASKS.md R17; the FASTA
comparison, ``evehap.adapters.fasta_engines``, has its own copy from R13).

Counted with ``sys.monitoring`` (Python 3.12 or later). Nothing on the calling path imports
this module.
"""

from __future__ import annotations

import contextlib
import inspect
import sys
from collections.abc import Callable, Iterable, Iterator
from types import CodeType
from typing import Any


def can_count() -> bool:
    """Whether this Python can count lines (3.12 or later)."""
    return hasattr(sys, "monitoring")


def _nested(code: CodeType) -> Iterator[CodeType]:
    """``code`` and every code object nested in it (a generator expression's)."""
    yield code
    for constant in code.co_consts:
        if isinstance(constant, CodeType):
            yield from _nested(constant)


def codes_of(functions: Iterable[Callable[..., Any]]) -> dict[CodeType, str]:
    """Each code object of ``functions``, with its ``module:function``."""
    found: dict[CodeType, str] = {}
    for function in functions:
        where = f"{function.__module__.rsplit('.', 1)[-1]}:{function.__qualname__}"
        for code in _nested(function.__code__):
            found[code] = where
    return found


def lines_of(codes: dict[CodeType, str]) -> dict[str, str]:
    """Every line of ``codes`` that can be reached, as ``counting`` names it
    (``module:function:line``), with its source text."""
    lines: dict[str, str] = {}
    for code, where in codes.items():
        source = inspect.getsourcelines(inspect.getmodule(code))[0]  # type: ignore[arg-type]
        for _, _, line in code.co_lines():
            if line is not None and line != code.co_firstlineno:
                lines[f"{where}:{line}"] = source[line - 1].strip()
    return lines


@contextlib.contextmanager
def counting(codes: dict[CodeType, str], name: str) -> Iterator[set[str]]:
    """While open, add to the set given each line of ``codes`` that is reached. Not for
    use from several threads, nor inside another ``counting``.

    Raises:
        RuntimeError: If this Python cannot count lines (3.11)
    """
    if not can_count():
        raise RuntimeError("lines reached are counted on Python 3.12 or later")
    monitoring: Any = getattr(sys, "monitoring")  # noqa: B009 - not in Python 3.11
    tool = monitoring.PROFILER_ID
    reached: set[str] = set()

    def line(code: CodeType, number: int) -> object:
        if number != code.co_firstlineno:
            reached.add(f"{codes[code]}:{number}")
        return monitoring.DISABLE

    monitoring.use_tool_id(tool, name)
    monitoring.register_callback(tool, monitoring.events.LINE, line)
    for code in codes:
        monitoring.set_local_events(tool, code, monitoring.events.LINE)
    monitoring.restart_events()
    try:
        yield reached
    finally:
        for code in codes:
            monitoring.set_local_events(tool, code, 0)
        monitoring.register_callback(tool, monitoring.events.LINE, None)
        monitoring.free_tool_id(tool)
