"""Dead and stubbed code is gone (TASKS.md I2): each name below had no caller in
evehap/, tests of its own aside, validation/, scripts/ or pipelines/."""

from __future__ import annotations

import importlib
import inspect

import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.core.damage import DamageFilter
from evehap.core.phylotree import Phylotree
from evehap.core.polys import Mutation
from evehap.output.result import HaplogroupResult

#: (module, name) no longer defined
REMOVED_NAMES = [
    ("evehap.adapters", "FASTQAdapter"),
    ("evehap.output", "QCReport"),
]
#: Modules deleted whole
REMOVED_MODULES = ["evehap.adapters.fastq", "evehap.output.report"]
#: (callable, parameter) no longer accepted
REMOVED_PARAMETERS = [
    (BAMAdapter, "filter_read_ends"),
    (BAMAdapter, "read_end_length"),
    (DamageFilter, "min_damage_rate"),
    (Mutation, "weight"),
    (HaplogroupResult, "damage_stats"),
]


@pytest.mark.parametrize(("module", "name"), REMOVED_NAMES)
def test_the_name_is_gone(module: str, name: str) -> None:
    assert not hasattr(importlib.import_module(module), name)


@pytest.mark.parametrize("module", REMOVED_MODULES)
def test_the_module_is_gone(module: str) -> None:
    with pytest.raises(ModuleNotFoundError):
        importlib.import_module(module)


@pytest.mark.parametrize(("owner", "parameter"), REMOVED_PARAMETERS)
def test_the_parameter_is_gone(owner: type, parameter: str) -> None:
    assert parameter not in inspect.signature(owner).parameters


def test_phylotree_has_no_hotspot_positions() -> None:
    assert not hasattr(Phylotree(), "hotspots")


def test_phylotree_has_no_is_hotspot() -> None:
    assert not hasattr(Phylotree, "is_hotspot")
