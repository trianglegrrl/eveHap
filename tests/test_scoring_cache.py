"""Scoring's caches change no call and no score (TASKS.md F2).

``tests/fixtures/scoring_golden.json`` holds 25 rows as eveHap c8eab22 (before the caches)
wrote them, ``input`` and ``provenance`` removed: the four HSD samples, three golden FASTA
records and the fixture BAM ERR1341839 on each bundled tree, and a U5a1 BAM with 15% of its
reads from L2a1 (``tests/truth``, seed 1) on rcrs. JSON keeps the alternatives' scores to the
last bit, so every field must come out the same.
"""

from __future__ import annotations

import dataclasses
import json
import warnings
from functools import cache
from pathlib import Path

import pytest
from click.testing import CliRunner

import evehap.core.profile as profile_module
import evehap.core.scorer as scorer_module
from evehap.cli import TREE_TYPES, main
from evehap.core.phylotree import PhyloNode, Phylotree
from evehap.core.polys import split_insertion_key
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.core.scorer import KulczynskiScorer
from tests.truth.bam_writer import write_mixed_bam
from tests.truth.haplotype import all_haplotypes, haplotype

#: What ``KulczynskiScorer.precompute_sample_info`` returns
SampleInfo = tuple[set[tuple[int, str]], float]

FIXTURES = Path(__file__).parent / "fixtures"
GOLDEN = json.loads((FIXTURES / "scoring_golden.json").read_text())
GOLDEN_FASTA = FIXTURES / "golden" / "1kg_phase3_chrMT_golden.fasta.gz"
#: The input of each kind of fixture row
INPUTS = {
    "hsd": FIXTURES / "synthetic_samples.hsd",
    "fasta": GOLDEN_FASTA,
    "bam": FIXTURES / "ERR1341839.chrM.bam",
}


def _row(path: Path, tree: str, *extra: str) -> dict:
    args = ["classify", str(path), "-q", "--output-format", "json", "--tree-type", tree, *extra]
    rows = json.loads(CliRunner().invoke(main, args, catch_exceptions=False).stdout)
    (row,) = rows
    return {k: v for k, v in row.items() if k not in {"input", "provenance"}}


FIXTURE_KEYS = sorted(key for key in GOLDEN if not key.endswith("/mixed"))


@pytest.mark.slow
@pytest.mark.parametrize("key", FIXTURE_KEYS)
def test_a_fixture_rows_every_field_is_unchanged(key: str) -> None:
    tree, kind, sample = key.split("/")
    # The BAM holds one sample, and --sample-id is refused for BAM input
    extra = () if kind == "bam" else ("--sample-id", sample)
    assert _row(INPUTS[kind], tree, *extra) == GOLDEN[key]


@pytest.mark.slow
def test_a_mixed_bams_every_field_is_unchanged(tmp_path: Path) -> None:
    haps = all_haplotypes("rcrs")
    path = tmp_path / "mixed.bam"
    write_mixed_bam(path, haps["U5a1"], haps["L2a1"], 0.15, depth=20, read_length=50, seed=1)
    assert _row(path, "rcrs") == GOLDEN["rcrs/bam/mixed"]


def test_an_observation_finds_its_major_allele_once(monkeypatch: pytest.MonkeyPatch) -> None:
    """Scoring asks each observation for its major allele about 280 times a sample; the
    alleles cannot change, so the answer is found once (the tie is broken by sorting)."""
    obs = AlleleObservation(position=73, ref_allele="A", alleles={"G": 0.5, "A": 0.5})
    sorts: list[object] = []

    def counting_sorted(*args: object, **kwargs: object) -> list:
        sorts.append(args)
        return sorted(*args, **kwargs)  # type: ignore[call-overload]

    monkeypatch.setattr(profile_module, "sorted", counting_sorted, raising=False)
    for _ in range(3):
        _ = obs.major_allele  # found, and cached
    assert len(sorts) == 1


def test_a_cached_major_allele_breaks_a_tie_alphabetically() -> None:
    obs = AlleleObservation(position=73, ref_allele="A", alleles={"G": 0.5, "A": 0.5})
    _ = obs.major_allele  # found, and cached
    assert obs.major_allele == "A"


def test_a_replaced_observation_finds_its_own_major_allele() -> None:
    obs = AlleleObservation(position=73, ref_allele="A", alleles={"G": 0.9, "A": 0.1})
    _ = obs.major_allele  # found, and cached
    assert dataclasses.replace(obs, alleles={"T": 1.0}).major_allele == "T"


def test_a_cached_major_allele_leaves_equality_to_the_fields() -> None:
    obs = AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0})
    _ = obs.major_allele  # found, and cached
    assert obs == AlleleObservation(position=73, ref_allele="A", alleles={"G": 1.0})


@cache
def _rcrs_tree() -> Phylotree:
    config = TREE_TYPES["rcrs"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Phylotree.load(str(config["tree"]), str(config["weights"]))


def _f1b_scored_once() -> tuple[KulczynskiScorer, AlleleProfile, PhyloNode, SampleInfo]:
    """A scorer that has scored F1b once, a variant-only profile of F1b, the node, and the
    profile's sample information (worked out once a sample, not once a node)."""
    tree = _rcrs_tree()
    scorer = KulczynskiScorer(tree, rcrs_sequence(), str(TREE_TYPES["rcrs"]["weights"]))
    rcrs = rcrs_sequence()
    profile = AlleleProfile(sample_id="s", source_format="VCF", assumes_full_coverage=True)
    for pos, base in haplotype("rcrs", "F1b").substitutions:
        profile.add_observation(
            AlleleObservation(position=pos, ref_allele=rcrs[pos - 1], alleles={base: 1.0})
        )
    node = tree.nodes["F1b"]
    sample_info = scorer.precompute_sample_info(profile)
    scorer.score(profile, node, sample_info)
    return scorer, profile, node, sample_info


def test_a_node_s_weights_are_looked_up_once_per_scorer(monkeypatch: pytest.MonkeyPatch) -> None:
    """A node's expected states and their weights depend only on the tree and the weights
    file, which a scorer keeps, so scoring a second sample looks none of them up again."""
    scorer, profile, node, sample_info = _f1b_scored_once()
    lookups: list[tuple[int, str]] = []
    weight = scorer._get_mutation_weight

    def counting_weight(position: int, derived: str) -> float:
        lookups.append((position, derived))
        return weight(position, derived)

    monkeypatch.setattr(scorer, "_get_mutation_weight", counting_weight)
    scorer.score(profile, node, sample_info)
    assert lookups == []


def test_a_node_s_insertion_keys_are_read_once_per_scorer(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    scorer, profile, node, sample_info = _f1b_scored_once()
    reads: list[str] = []

    def counting_split(state_key: str) -> object:
        reads.append(state_key)
        return split_insertion_key(state_key)

    monkeypatch.setattr(scorer_module, "split_insertion_key", counting_split)
    scorer.score(profile, node, sample_info)
    assert reads == []


def test_the_path_lengths_are_walked_once_per_scorer(monkeypatch: pytest.MonkeyPatch) -> None:
    """Ties are ordered by path length (G15); a node's depends only on the tree."""
    scorer, profile, _, _ = _f1b_scored_once()
    scorer.score_all(profile)
    walks: list[str] = []
    path_length = scorer_module._path_length

    def counting_path_length(node: PhyloNode) -> int:
        walks.append(node.haplogroup)
        return path_length(node)

    monkeypatch.setattr(scorer_module, "_path_length", counting_path_length)
    scorer.score_all(profile)
    assert walks == []
