"""``evehap.classify``: the rows ``evehap classify`` writes for one input, from Python
(TASKS.md I1).

The function and the command read their options into one ``evehap.cli.ClassifyOptions``
and share its steps (``check_options``, ``load_run``, ``evehap.inputs.file_results``), so
their rows cannot differ. The function prints what the command prints under ``-q``:
warnings and errors on stderr, no progress lines.
"""

import contextlib
import io
import os
import sys
from pathlib import Path
from typing import Iterator, List, Optional, Union

import click

from evehap.core.classifier import check_method
from evehap.core.library import LIBRARY_TYPES
from evehap.errors import ReferenceDataError
from evehap.formats import FORMAT_CHOICES
from evehap.inputs import file_results
from evehap.output.result import HaplogroupResult

#: The tree types ``tree_type`` takes, as ``--tree-type``
TREE_TYPE_CHOICES = ("rcrs", "rsrs", "rcrs17", "mitoleaf")
#: The roots ``root`` takes, as ``--root``
ROOT_CHOICES = ("rcrs", "rsrs")


def classify(
    path: Union[str, "os.PathLike[str]"],
    *,
    tree_type: Optional[str] = None,
    input_format: str = "auto",
    tree: Optional[str] = None,
    root: Optional[str] = None,
    damage_filter: bool = False,
    library_type: Optional[str] = None,
    method: str = "auto",
    min_depth: Optional[int] = None,
    min_major_fraction: Optional[float] = None,
    top_n: Optional[int] = None,
    sample_id: Optional[str] = None,
    include_filtered: bool = False,
    callable_bed: Optional[str] = None,
) -> List[HaplogroupResult]:
    """Classify every sample of one input file: the rows ``evehap classify PATH -q``
    writes, in file order, with the same ``tree`` and ``provenance``.

    Each keyword is the ``evehap classify`` option of its name, with its default.
    ``tree_type`` None is the option not given: rcrs, or mitoleaf for a .json ``tree``.
    A sample or file that cannot be read gets a row with status ``error``, as on the
    command line.

    Raises:
        FileNotFoundError: If there is no file at ``path``
        ValueError: For a keyword the command line refuses (exit 2 there)
        evehap.errors.ReferenceDataError: If the tree, its weights or the reference
            cannot be loaded (exit 3 there), with the command's message
    """
    from evehap import cli  # here: evehap.cli imports evehap

    _refuse_bad_keywords(tree_type, input_format, root, library_type, method, min_depth)
    _refuse_bad_numbers(min_major_fraction, top_n)
    input_file = os.fspath(path)
    if not Path(input_file).exists():
        raise FileNotFoundError(f"{input_file}: no such file")
    options = cli.ClassifyOptions(
        tree_type=tree_type,
        input_format=input_format,
        tree=tree,
        root=root,
        damage_filter=damage_filter,
        library_type=library_type,
        min_depth=min_depth,
        min_major_fraction=min_major_fraction,
        method=method,
        top_n=top_n,
        sample_id=sample_id,
        include_filtered=include_filtered,
        callable_bed=callable_bed,
    )
    with _as_api_errors():
        checked = cli.check_options((input_file,), options)
        prepared = cli.load_run(options, checked, quiet=True)
    rows = file_results(
        input_file,
        input_format,
        prepared.adapter_args,
        prepared.classifier,
        prepared.dmg_filter,
        quiet=True,
    )
    return prepared.named(rows)


def _refuse_bad_keywords(
    tree_type: Optional[str],
    input_format: str,
    root: Optional[str],
    library_type: Optional[str],
    method: str,
    min_depth: Optional[int],
) -> None:
    """Refuse a keyword outside the choices or range of its option, as click does on the
    command line.

    Raises:
        ValueError: Naming the first such keyword and what it takes
    """
    check_method(method)
    checks = (
        ("tree_type", tree_type, tree_type in (None, *TREE_TYPE_CHOICES), TREE_TYPE_CHOICES),
        ("input_format", input_format, input_format in FORMAT_CHOICES, FORMAT_CHOICES),
        ("root", root, root in (None, *ROOT_CHOICES), ROOT_CHOICES),
        ("library_type", library_type, library_type in (None, *LIBRARY_TYPES), LIBRARY_TYPES),
        ("min_depth", min_depth, min_depth is None or min_depth >= 1, "an integer of 1 or more"),
    )
    for name, value, ok, takes in checks:
        if not ok:
            shown = ", ".join(takes) if isinstance(takes, tuple) else takes
            raise ValueError(f"{name}={value!r}: {name} takes {shown}")


def _refuse_bad_numbers(min_major_fraction: Optional[float], top_n: Optional[int]) -> None:
    """Refuse ``min_major_fraction`` outside (0.5, 1.0] and ``top_n`` below 1, as the
    options' ranges do.

    Raises:
        ValueError: Naming the keyword and its range
    """
    if min_major_fraction is not None and not 0.5 < min_major_fraction <= 1.0:
        raise ValueError(
            f"min_major_fraction={min_major_fraction!r}: it must be above 0.5 and at most 1.0"
        )
    if top_n is not None and top_n < 1:
        raise ValueError(f"top_n={top_n!r}: it must be 1 or more")


@contextlib.contextmanager
def _as_api_errors() -> Iterator[None]:
    """Raise what the command exits with as exceptions: a usage error (exit 2) as
    ValueError, an exit (3: the tree, its weights or the reference) as
    ReferenceDataError with the message printed for it. What is printed on stderr while
    loading (a tree's warnings) is held until then, and printed if the run goes on."""
    printed = io.StringIO()
    exited = False
    try:
        with contextlib.redirect_stderr(printed):
            yield
    except click.UsageError as e:
        raise ValueError(e.format_message()) from e
    except SystemExit as e:
        exited = True
        message = printed.getvalue().strip() or f"evehap classify would exit {e.code}"
        raise ReferenceDataError(message) from None
    finally:
        if not exited:
            sys.stderr.write(printed.getvalue())
