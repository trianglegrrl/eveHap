"""Which warning a profile with no data gets: NO_CALLED_RECORDS when its coverage is not
measured (a variant-only input cannot tell a sample with no call from one equal to rCRS),
NO_DATA when it is. The profile's format string does not decide it."""

import pytest

from evehap.core.classifier import Classifier
from evehap.core.phylotree import Mutation, PhyloNode, Phylotree
from evehap.core.profile import AlleleProfile


@pytest.fixture
def classifier() -> Classifier:
    """A classifier over a root with one child."""
    tree = Phylotree()
    root = PhyloNode(haplogroup="root")
    child = PhyloNode(
        haplogroup="L",
        parent=root,
        defining_mutations=[Mutation(position=73, ancestral="A", derived="G")],
    )
    root.children.append(child)
    tree.root = root
    tree.nodes = {"root": root, "L": child}
    return Classifier(tree)


def _empty_profile(source_format: str, coverage_is_measured: bool) -> AlleleProfile:
    profile = AlleleProfile(sample_id="s", source_format=source_format)
    profile.coverage_is_measured = coverage_is_measured
    return profile


@pytest.mark.parametrize("source_format", ["vcf", "VCF", "custom"])
def test_unmeasured_coverage_with_no_data_gives_no_called_records(
    classifier: Classifier, source_format: str
) -> None:
    result = classifier.classify(_empty_profile(source_format, coverage_is_measured=False))
    assert "NO_CALLED_RECORDS" in result.warnings


@pytest.mark.parametrize("source_format", ["VCF", "FASTA", "custom"])
def test_measured_coverage_with_no_data_gives_no_data(
    classifier: Classifier, source_format: str
) -> None:
    result = classifier.classify(_empty_profile(source_format, coverage_is_measured=True))
    assert "NO_DATA" in result.warnings
