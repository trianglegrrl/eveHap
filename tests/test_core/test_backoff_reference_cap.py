"""The reference's haplogroup is not reported for a sample far from it (TASKS.md A36).

The fallback of ``tests/test_core/test_backoff_reference.py`` had no limit: rCRS carrying
only the HVS-I variants of an L0 node (8 to 14 of them) was H2a2a1, where 1.3.2 gave no
call. A sample whose row would list more than REFERENCE_FALLBACK_MAX_PRIVATE (3)
``extra_mutations`` against the reference's haplogroup is left without a call, as before
A36.

Expected calls are the tree's. 4104G, 7146G, 9818T and 15136T are four of the mutations on
L0b's path from the root and of no node on H2a2a1's; every variant here is checked against
the tree by ``test_the_variants_are_the_trees``.
The HVS-I motifs are the states of L0d and of L0b at 16024 and above; a sequence that
carries one is not the reference's haplogroup, 8 and 10 mutations away, and nothing else
of it is known, so no call (as 1.3.2 gave).
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import main
from evehap.core import backoff
from evehap.core.roots import rcrs_sequence
from tests.test_core.test_backoff_reference import BUNDLED, FALLBACK, TWO, _call, _classifier

#: Four mutations of L0b's path (rCRS allele to L0b's), none on H2a2a1's
FOUR = {4104: "G", 7146: "G", 9818: "T", 15136: "T"}
THREE = {pos: base for pos, base in FOUR.items() if pos != 15136}
#: Substitutions at positions no node of the rcrs tree changes (rCRS has A and G there)
UNKNOWN_ONE = {3000: "C"}
UNKNOWN_TWO = {3000: "C", 6003: "C"}
#: The states at 16024 and above of two L0 nodes of the rcrs tree
L0D_HVS1 = {
    16129: "A",
    16187: "T",
    16189: "C",
    16223: "T",
    16230: "G",
    16243: "C",
    16278: "T",
    16311: "C",
}
L0B_HVS1 = {
    16051: "G",
    16129: "A",
    16148: "T",
    16164: "G",
    16172: "C",
    16189: "C",
    16223: "T",
    16230: "G",
    16278: "T",
    16311: "C",
}
SAMPLES = {"three": THREE, "four": FOUR, "l0d": L0D_HVS1, "l0b": L0B_HVS1}


def _states(haplogroup: str) -> set[tuple[int, str]]:
    classifier = _classifier("rcrs")
    node = classifier.phylotree.nodes[haplogroup]
    return set(classifier._scorer.expected_states(node))


def test_the_limit_is_three() -> None:
    assert backoff.REFERENCE_FALLBACK_MAX_PRIVATE == 3


@pytest.mark.parametrize(
    ("haplogroup", "changes"),
    [("L0b", FOUR), ("L0d", L0D_HVS1), ("L0b", L0B_HVS1)],
    ids=["four", "l0d-hvs1", "l0b-hvs1"],
)
def test_the_variants_are_the_trees(haplogroup: str, changes: dict[int, str]) -> None:
    assert set(changes.items()) <= _states(haplogroup)


@pytest.mark.parametrize(
    ("haplogroup", "motif"), [("L0d", L0D_HVS1), ("L0b", L0B_HVS1)], ids=["L0d", "L0b"]
)
def test_the_motif_is_all_of_the_nodes_hvs1(haplogroup: str, motif: dict[int, str]) -> None:
    hvs1 = {(pos, state) for pos, state in _states(haplogroup) if pos >= 16024}
    assert hvs1 == set(motif.items())


@pytest.mark.parametrize("changes", [UNKNOWN_TWO, FOUR], ids=["unknown", "four"])
def test_no_node_of_h2a2a1s_path_carries_the_variants(changes: dict[int, str]) -> None:
    assert not set(changes.items()) & _states("H2a2a1")


def test_the_unknown_variants_are_in_no_node() -> None:
    classifier = _classifier("rcrs")
    informative = {pos for pos, _ in classifier._scorer._informative_states()}
    assert not informative & set(UNKNOWN_TWO)


# The boundary, on the list the row prints


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_three_private_variants_are_still_the_reference_haplogroup(tree_type: str) -> None:
    assert _call(tree_type, THREE).haplogroup == "H2a2a1"


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_three_private_variants_are_marked_a_fallback(tree_type: str) -> None:
    assert FALLBACK in _call(tree_type, THREE).warnings


def test_three_private_variants_are_three_listed() -> None:
    extra = [str(mutation) for mutation in _call("rcrs", THREE).extra_mutations]
    assert extra == ["4104G", "7146G", "9818T"]


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_four_private_variants_are_no_call(tree_type: str) -> None:
    assert _call(tree_type, FOUR).haplogroup == "NA"


@pytest.mark.parametrize("tree_type", BUNDLED)
def test_four_private_variants_are_warned_as_before_a36(tree_type: str) -> None:
    assert _call(tree_type, FOUR).warnings == ["NO_SUPPORTED_NODE"]


def test_four_private_variants_are_a_no_call_row() -> None:
    assert _call("rcrs", FOUR).call_status == "no_call"


def test_four_private_variants_list_no_mutations() -> None:
    assert _call("rcrs", FOUR).extra_mutations == []


# Every listed variant counts, whether the tree knows it or not


def test_two_of_the_tree_and_one_unknown_are_three() -> None:
    assert _call("rcrs", {**TWO, **UNKNOWN_ONE}).haplogroup == "H2a2a1"


def test_two_of_the_tree_and_one_unknown_list_three() -> None:
    assert len(_call("rcrs", {**TWO, **UNKNOWN_ONE}).extra_mutations) == 3


def test_two_of_the_tree_and_two_unknown_are_no_call() -> None:
    assert _call("rcrs", {**TWO, **UNKNOWN_TWO}).haplogroup == "NA"


# An HVS-I motif on the reference


@pytest.mark.parametrize("motif", [L0D_HVS1, L0B_HVS1], ids=["L0d", "L0b"])
def test_an_l0_hvs1_motif_on_the_reference_is_no_call(motif: dict[int, str]) -> None:
    assert _call("rcrs", motif).haplogroup == "NA"


@pytest.mark.parametrize("motif", [L0D_HVS1, L0B_HVS1], ids=["L0d", "L0b"])
def test_an_l0_hvs1_motif_is_not_a_fallback(motif: dict[int, str]) -> None:
    assert FALLBACK not in _call("rcrs", motif).warnings


# From the command line: a FASTA filled with rCRS, and a variant-only VCF


def _sequence(changes: dict[int, str]) -> str:
    bases = list(rcrs_sequence())
    for pos, base in changes.items():
        bases[pos - 1] = base
    return "".join(bases)


def _fasta(path: Path) -> Path:
    path.write_text("".join(f">{name}\n{_sequence(c)}\n" for name, c in SAMPLES.items()))
    return path


def _vcf(path: Path) -> Path:
    """One column per sample, variant records only, no --callable-bed."""
    rcrs = rcrs_sequence()
    lines = [
        "##fileformat=VCFv4.2",
        "##contig=<ID=MT,length=16569>",
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"])
        + "\t"
        + "\t".join(SAMPLES),
    ]
    sites = sorted({(pos, base) for changes in SAMPLES.values() for pos, base in changes.items()})
    for pos, base in sites:
        genotypes = ["1" if changes.get(pos) == base else "0" for changes in SAMPLES.values()]
        fields = ["MT", str(pos), ".", rcrs[pos - 1], base, "99", "PASS", ".", "GT", *genotypes]
        lines.append("\t".join(fields))
    path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture(scope="module", params=["fasta", "vcf"])
def rows(request: pytest.FixtureRequest, tmp_path_factory: pytest.TempPathFactory) -> dict:
    """Each sample's JSON row from ``evehap classify`` on the format's file."""
    directory = tmp_path_factory.mktemp(request.param)
    write = {"fasta": _fasta, "vcf": _vcf}[request.param]
    sample = write(directory / f"samples.{request.param}")
    result = CliRunner().invoke(main, ["classify", str(sample), "-q", "--output-format", "json"])
    return {row["sample_id"]: row for row in json.loads(result.stdout)}


@pytest.mark.slow
def test_the_file_with_three_listed_is_the_reference_haplogroup(rows: dict) -> None:
    assert rows["three"]["haplogroup"] == "H2a2a1"


@pytest.mark.slow
def test_the_file_with_three_lists_three(rows: dict) -> None:
    assert rows["three"]["extra_mutations"] == ["4104G", "7146G", "9818T"]


@pytest.mark.slow
def test_the_file_with_three_is_a_fallback(rows: dict) -> None:
    assert FALLBACK in rows["three"]["warnings"]


@pytest.mark.slow
@pytest.mark.parametrize("sample", ["four", "l0d", "l0b"])
def test_the_file_with_more_is_no_call(rows: dict, sample: str) -> None:
    assert rows[sample]["haplogroup"] == "NA"


@pytest.mark.slow
@pytest.mark.parametrize("sample", ["four", "l0d", "l0b"])
def test_the_file_with_more_is_not_a_fallback(rows: dict, sample: str) -> None:
    assert FALLBACK not in rows[sample]["warnings"]
