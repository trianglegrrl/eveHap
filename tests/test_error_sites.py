"""A guard against a new error that does not say what to do (TASKS.md M7).

Every place eveHap raises an error meant for the user, or exits with one, is counted
here by module. A new one fails this test: give it a trigger in
``tests/error_triggers.py`` (``tests/test_error_guidance.py`` then checks that it names
the file, the record and the fix), and raise the count below. A count that falls is
lowered the same way.
"""

from __future__ import annotations

import ast
from collections import Counter
from pathlib import Path

PACKAGE = Path(__file__).parent.parent / "evehap"

#: The exceptions whose message reaches the user as an error line or a row's error
USER_ERRORS = frozenset(
    {
        "InputError",
        "TreeError",
        "UsageError",
        "BadParameter",
        "ClickException",
        "InstallRefused",
        "ReferenceRefused",
        "RootNotInferredError",
        "RootSequenceError",
        "DuplicateHaplogroupError",
    }
)

#: Functions that build one of USER_ERRORS for a ``raise`` to throw
ERROR_BUILDERS = frozenset(
    {"no_mtdna_contig", "_mismatch", "_ref_refusal", "_record_error", "_read_failure"}
)

#: Error sites per module, as inventoried for M7 (2026-12-10)
SITES = {
    "adapters/alignments.py": 14,
    "adapters/bam.py": 6,
    "adapters/contigs.py": 1,
    "adapters/fasta.py": 3,
    "adapters/fasta_alignment.py": 1,
    "adapters/fasta_placement.py": 4,
    "adapters/fasta_reading.py": 2,
    "adapters/hsd.py": 10,
    "adapters/microarray.py": 3,
    "adapters/samples.py": 2,
    "adapters/vcf.py": 13,
    "adapters/vcf_coverage.py": 10,
    "cli.py": 32,
    "core/damage.py": 2,
    "core/expected.py": 1,
    "core/mitoleaf_json.py": 5,
    "core/names.py": 1,
    "core/phylotree.py": 6,
    "core/roots.py": 5,
    "debug.py": 3,
    "downloads.py": 6,
    "inputs.py": 5,
    "output/output_path.py": 8,
    "reference_fasta.py": 2,
    "skill_install.py": 9,
}


def _is_site(node: ast.AST) -> bool:
    """Whether ``node`` raises a user error or calls ``sys.exit``."""
    if isinstance(node, ast.Raise) and isinstance(node.exc, ast.Call):
        func = node.exc.func
        name = func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", None)
        return name in USER_ERRORS or name in ERROR_BUILDERS
    if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
        owner = node.func.value
        return node.func.attr == "exit" and isinstance(owner, ast.Name) and owner.id == "sys"
    return False


def _sites() -> Counter:
    counts: Counter = Counter()
    for path in sorted(PACKAGE.rglob("*.py")):
        module = path.relative_to(PACKAGE).as_posix()
        counts[module] += sum(1 for node in ast.walk(ast.parse(path.read_text())) if _is_site(node))
    return +counts


def test_every_error_site_is_inventoried() -> None:
    assert _sites() == SITES


def test_the_guard_sees_a_raise_of_an_input_error() -> None:
    assert _is_site(ast.parse("raise InputError('x')").body[0])


def test_the_guard_sees_a_sys_exit() -> None:
    assert _is_site(ast.parse("sys.exit(1)").body[0].value)  # type: ignore[attr-defined]
