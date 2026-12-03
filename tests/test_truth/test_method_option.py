"""`--method traversal` is removed for 1.0.0 (TASKS.md A5): Kulczynski scoring is the only
method, and asking for traversal says so."""

from __future__ import annotations

import pytest

from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from tests.truth.cli import classify
from tests.truth.haplotype import all_haplotypes
from tests.truth.writers import write_indexed_vcf


@pytest.fixture(scope="module")
def j1c2_vcf(tmp_path_factory):
    path = tmp_path_factory.mktemp("method") / "s.vcf.gz"
    return write_indexed_vcf(path, "s", all_haplotypes("rcrs")["J1c2"])


def test_method_traversal_is_a_usage_error_naming_the_removal(j1c2_vcf):
    run = classify([j1c2_vcf], "rcrs", ["--method", "traversal"])
    assert run.exit_code == 2
    assert run.rows == ()
    assert "removed in 1.0.0" in run.stderr
    assert "kulczynski" in run.stderr


def test_unknown_method_is_a_usage_error(j1c2_vcf):
    assert classify([j1c2_vcf], "rcrs", ["--method", "bogus"]).exit_code == 2


@pytest.mark.parametrize("method", ["kulczynski", "auto"])
def test_kulczynski_and_auto_are_the_default(j1c2_vcf, method):
    default = classify([j1c2_vcf], "rcrs")
    chosen = classify([j1c2_vcf], "rcrs", ["--method", method])
    assert chosen.rows == default.rows
    assert [(row.haplogroup, row.method) for row in chosen.rows] == [("J1c2", "kulczynski")]


def test_classifier_refuses_traversal():
    with pytest.raises(ValueError, match="removed in 1.0.0"):
        Classifier(Phylotree(), method="traversal")
