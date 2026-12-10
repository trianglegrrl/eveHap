"""Size and immutability limits on ``evehap/`` (TASKS.md I4).

A module is at most 800 lines, a function at most 50 (its ``def`` line to its last line,
docstring included, decorators not), and a dataclass is frozen. Each exception is named
below with its reason; the lists should only shrink.
"""

import ast
from collections.abc import Iterator
from pathlib import Path

PACKAGE = Path(__file__).parent.parent / "evehap"
MAX_FILE_LINES = 800
MAX_FUNCTION_LINES = 50

# module: reason
LONG_FILES: dict[str, str] = {
    "adapters/bam_indels.py": "I4: to split",
    "adapters/vcf.py": "I4: to split",
    "core/backoff.py": "I4: to split",
    "cli.py": "I4: to split",
}

# module:function: reason
LONG_FUNCTIONS: dict[str, str] = {
    "adapters/alignments.py:open_alignments": "I4: to split",
    "adapters/bam.py:extract_profile": "I4: to split",
    "adapters/bam.py:_add_sites": "I4: to split",
    "adapters/bam_indels.py:indel_regions": "I4: to split",
    "adapters/fasta.py:_extract_variants_naive": "I4: to split",
    "adapters/hsd.py:_read_polymorphisms": "I4: to split",
    "adapters/hsd.py:_hsd_entries": "I4: to split",
    "adapters/vcf.py:_read_records": "I4: to split",
    "adapters/vcf.py:_finish": "I4: to split",
    "adapters/vcf.py:_read_sample": "I4: to split",
    "adapters/vcf.py:_mtdna_records": "I4: to split",
    "api.py:classify": "I4: to split",
    "cli.py:classify": "I4: to split",
    "cli.py:info": "I4: to split",
    "cli.py:version": "I4: to split",
    "core/backoff.py:place": "I4: to split",
    "core/classifier.py:_place": "I4: to split",
    "core/mitoleaf_polys.py:parse_mitoleaf_poly": "I4: to split",
    "core/phylotree.py:load_xml": "I4: to split",
    "core/reported.py:placed_result": "I4: to split",
    "downloads.py:_download_one": "I4: to split",
}

# module:class: reason
MUTABLE_DATACLASSES: dict[str, str] = {
    "adapters/bam_indels.py:IndelCounts": "I4: to freeze",
    "adapters/region_alleles.py:_Reading": "I4: to freeze",
    "adapters/vcf.py:_SampleState": "I4: to freeze",
    "adapters/vcf.py:_Alts": "I4: to freeze",
    "core/phylotree.py:PhyloNode": "I4: to freeze",
    "output/result.py:HaplogroupResult": "I4: to freeze",
}


def _modules() -> Iterator[tuple[str, str]]:
    for path in sorted(PACKAGE.rglob("*.py")):
        yield path.relative_to(PACKAGE).as_posix(), path.read_text(encoding="utf-8")


MODULES = dict(_modules())
TREES = {name: ast.parse(source) for name, source in MODULES.items()}


def _long_files() -> set[str]:
    return {name for name, source in MODULES.items() if len(source.splitlines()) > MAX_FILE_LINES}


def _long_functions() -> set[str]:
    found = set()
    for name, tree in TREES.items():
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                assert node.end_lineno is not None
                if node.end_lineno - node.lineno + 1 > MAX_FUNCTION_LINES:
                    found.add(f"{name}:{node.name}")
    return found


def _is_frozen_dataclass(decorator: ast.expr) -> bool | None:
    """True for ``@dataclass(frozen=True)``, False for another ``@dataclass``, None for a
    decorator that is not ``dataclass``."""
    func = decorator.func if isinstance(decorator, ast.Call) else decorator
    name = func.attr if isinstance(func, ast.Attribute) else getattr(func, "id", None)
    if name != "dataclass":
        return None
    keywords = decorator.keywords if isinstance(decorator, ast.Call) else []
    return any(
        k.arg == "frozen" and isinstance(k.value, ast.Constant) and k.value.value is True
        for k in keywords
    )


def _mutable_dataclasses() -> set[str]:
    found = set()
    for name, tree in TREES.items():
        for node in ast.walk(tree):
            if isinstance(node, ast.ClassDef):
                if any(_is_frozen_dataclass(d) is False for d in node.decorator_list):
                    found.add(f"{name}:{node.name}")
    return found


def test_no_module_is_over_800_lines_but_the_named_ones() -> None:
    assert _long_files() == set(LONG_FILES)


def test_no_function_is_over_50_lines_but_the_named_ones() -> None:
    assert _long_functions() == set(LONG_FUNCTIONS)


def test_every_dataclass_is_frozen_but_the_named_ones() -> None:
    assert _mutable_dataclasses() == set(MUTABLE_DATACLASSES)


def test_the_measure_counts_a_function_from_its_def_line() -> None:
    source = "@decorator\ndef f():\n" + "    x = 1\n" * 50
    node = ast.parse(source).body[0]
    assert isinstance(node, ast.FunctionDef)
    assert node.end_lineno is not None
    assert node.end_lineno - node.lineno + 1 == 51


def test_a_dataclass_without_frozen_is_found_mutable() -> None:
    decorator = ast.parse("@dataclass\nclass A: pass").body[0]
    assert isinstance(decorator, ast.ClassDef)
    assert _is_frozen_dataclass(decorator.decorator_list[0]) is False


def test_a_frozen_dataclass_is_found_frozen() -> None:
    decorator = ast.parse("@dataclass(frozen=True, slots=True)\nclass A: pass").body[0]
    assert isinstance(decorator, ast.ClassDef)
    assert _is_frozen_dataclass(decorator.decorator_list[0]) is True
