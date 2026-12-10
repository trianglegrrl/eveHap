"""``evehap.classify``: the rows ``evehap classify`` writes for one input, from Python
(TASKS.md I1).

The function and the command read their options into one ``evehap.run.ClassifyOptions``
and share its steps (``check_options``, ``load_run``, ``evehap.inputs.file_results``), so
their rows cannot differ. The function prints what the command prints under ``-q``:
warnings and errors on stderr, no progress lines.
"""

import os
from pathlib import Path
from typing import Any, Union

from evehap.core.classifier import check_method
from evehap.inputs import file_results
from evehap.output.result import HaplogroupResult
from evehap.run import (
    OPTION_CHOICES,
    OPTION_RANGES,
    ClassifyOptions,
    check_options,
    load_run,
)


def classify(
    path: Union[str, "os.PathLike[str]"],
    *,
    tree_type: str | None = None,
    input_format: str = "auto",
    tree: str | None = None,
    root: str | None = None,
    damage_filter: bool = False,
    library_type: str | None = None,
    method: str = "auto",
    min_depth: int | None = None,
    min_major_fraction: float | None = None,
    top_n: int | None = None,
    sample_id: str | None = None,
    include_filtered: bool = False,
    callable_bed: str | None = None,
) -> list[HaplogroupResult]:
    """Classify every sample of one input file: the rows ``evehap classify PATH -q``
    writes, in file order, with the same ``tree`` and ``provenance``.

    Each keyword is the ``evehap classify`` option of its name, with its default.
    ``tree_type`` None is the option not given: rcrs, or mitoleaf for a .json ``tree``.
    A sample or file that cannot be read gets a row with status ``error``, as on the
    command line.

    Raises:
        FileNotFoundError: If there is no file at ``path``
        PermissionError: If it cannot be read
        ValueError: For a keyword the command line refuses (exit 2 there)
        evehap.errors.ReferenceDataError: If the tree, its weights or the reference
            cannot be loaded (exit 3 there), with the command's message
    """
    check_method(method)
    options = ClassifyOptions(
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
    _refuse_bad_keywords(options)
    return _rows(_checked_path(path), options)


def _rows(input_file: str, options: ClassifyOptions) -> list[HaplogroupResult]:
    """The command's steps: check the options, load the tree, classify every sample."""
    checked = check_options((input_file,), options)
    prepared = load_run(options, checked, quiet=True)
    rows = file_results(
        input_file,
        options.input_format,
        prepared.adapter_args,
        prepared.classifier,
        prepared.dmg_filter,
        quiet=True,
    )
    return prepared.named(rows)


def _checked_path(path: Union[str, "os.PathLike[str]"]) -> str:
    """``path`` as a string, if the command would read it: refused if there is no file
    there or it cannot be read.

    Raises:
        FileNotFoundError: If there is no file at ``input_file``
        PermissionError: If it cannot be read
    """
    input_file = os.fspath(path)
    if not Path(input_file).exists():
        raise FileNotFoundError(f"{input_file}: no such file")
    if not os.access(input_file, os.R_OK):
        raise PermissionError(f"{input_file}: not readable")
    return input_file


def _refuse_bad_keywords(options: ClassifyOptions) -> None:
    """Refuse a keyword outside the choices (``OPTION_CHOICES``) or the type and range
    (``OPTION_RANGES``) of its option, as click does on the command line; None is the
    option not given. The keywords are checked in the order ``ClassifyOptions`` lists them.

    Raises:
        ValueError: Naming the first such keyword and what it takes
    """
    for name, value in options._asdict().items():
        if name not in OPTION_CHOICES and name not in OPTION_RANGES:
            continue
        takes = _what_it_takes(name, value)
        if takes is not None:
            raise ValueError(f"{name}={value!r}: {name} takes {takes}")


def _what_it_takes(name: str, value: Any) -> str | None:
    """What ``name`` takes if ``value`` is not one of them, else None."""
    if value is None:
        return None
    if name in OPTION_CHOICES:
        choices = OPTION_CHOICES[name]
        return None if value in choices else ", ".join(choices)
    allowed = OPTION_RANGES[name]
    above = "above" if allowed.low_open else "at least"
    takes = f"{'an integer' if allowed.integer else 'a number'} {above} {allowed.low}"
    takes += f" and at most {allowed.high}" if allowed.high is not None else ""
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return takes
    if allowed.integer and not isinstance(value, int):
        return takes
    too_low = value <= allowed.low if allowed.low_open else value < allowed.low
    too_high = allowed.high is not None and value > allowed.high
    return takes if too_low or too_high else None
