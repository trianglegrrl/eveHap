"""Insertions and deletions of several bases as one event, on the bundled trees (TASKS.md
A34): a node's own sequence still scores 1.0, and a deletion read one base short of the
tree's is still the node's.
"""

from __future__ import annotations

import json
import warnings
from dataclasses import replace
from functools import cache
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.cli import TREE_TYPES, main
from evehap.core.classifier import Classifier
from evehap.core.indel_events import event_parts
from evehap.core.phylotree import Phylotree
from evehap.core.polys import DELETED, Insertion, state_of
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from tests.reference_fastas import write_fasta
from tests.truth.haplotype import Haplotype, haplotype
from tests.truth.writers import write_hsd


@cache
def _classifier(tree_type: str) -> Classifier:
    config = TREE_TYPES[tree_type]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        tree = Phylotree.load(str(config["tree"]), str(config["weights"]))
    return Classifier(tree, reference=rcrs_sequence(), weights_path=str(config["weights"]))


def _profile(hap: Haplotype, undeleted: int | None = None) -> AlleleProfile:
    """The haplotype's variants on a wholly observed genome; ``undeleted`` is a deleted
    position shown with rCRS's base."""
    rcrs = rcrs_sequence()
    profile = AlleleProfile(sample_id="s", source_format="VCF", assumes_full_coverage=True)
    profile.observes_insertions = True
    alleles = dict(hap.substitutions) | dict.fromkeys(hap.deletions, DELETED)
    if undeleted is not None:
        del alleles[undeleted]
    for pos, allele in alleles.items():
        profile.add_observation(AlleleObservation(pos, rcrs[pos - 1], {allele: 1.0}))
    for anchor, bases in hap.insertions:
        profile.add_insertion(anchor, bases)
    return profile


def _own_score(tree_type: str, node: str) -> float:
    scorer = _classifier(tree_type)._scorer
    return scorer.score(_profile(haplotype(tree_type, node)), scorer.phylotree.nodes[node])


def test_l5a1_scores_one_from_its_own_sequence() -> None:
    """L5a1 has 455.1T (weight 6.9) and 455.2T (10.0): one insertion of two bases, whose
    weight in the node and in the sample is the same mean."""
    assert _own_score("rcrs", "L5a1") == pytest.approx(1.0, abs=1e-12)


def _carrying(states: set[tuple[int, str]]) -> AlleleProfile:
    """A wholly observed sample that carries exactly ``states``."""
    rcrs = rcrs_sequence()
    profile = AlleleProfile(sample_id="s", source_format="VCF", assumes_full_coverage=True)
    profile.observes_insertions = True
    inserted: dict[int, dict[int, str]] = {}
    for pos, key in states:
        state = state_of(pos, key)
        if isinstance(state, Insertion):
            inserted.setdefault(pos, {})[state.index] = state.bases
        else:
            profile.add_observation(AlleleObservation(pos, rcrs[pos - 1], {key: 1.0}))
    for anchor, slots in inserted.items():
        profile.insertions[anchor] = "".join(slots[index] for index in sorted(slots))
    return profile


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs", "rcrs17"])
def test_every_node_with_a_multi_base_indel_scores_one_from_its_own_states(
    tree_type: str,
) -> None:
    """584 nodes on rcrs, 464 on rsrs and rcrs17 (those with several insertion slots at
    an anchor among them), each against a sample that carries its expected states."""
    scorer = _classifier(tree_type)._scorer
    short = []
    for name, node in scorer.phylotree.nodes.items():
        states = scorer.expected_states(node)
        parts = event_parts(sorted(states))
        if all(part == whole for part, whole, _ in parts):
            continue
        if scorer.score(_carrying(states), node) < 1.0 - 1e-12:
            short.append(name)
    assert short == []


def test_w5b_with_one_of_its_two_deleted_bases_shown_is_w5b() -> None:
    """W5b has 64-65d; with a base at 64 the per-base count called W5b, and so does the
    count by event."""
    profile = _profile(haplotype("rcrs", "W5b"), undeleted=64)
    assert _classifier("rcrs").classify(profile).haplogroup == "W5b"


def test_b4_5_with_one_deleted_base_shown_is_b4_5() -> None:
    profile = _profile(haplotype("rcrs", "B4'5"), undeleted=8285)
    assert _classifier("rcrs").classify(profile).haplogroup == "B4'5"


def test_a_fasta_of_b4_5_with_a_substitution_at_8280_is_b4_5(tmp_path: Path) -> None:
    """B4'5's sequence with G for the A at 8280, the base before the deleted copy of the
    9-bp repeat: the aligner writes 8280-8288d and 8289G, eight of the tree's nine deleted
    positions."""
    bases = list(haplotype("rcrs", "B4'5").sequence())
    assert bases[8279] == "A"
    bases[8279] = "G"
    fasta = write_fasta(tmp_path / "one.fasta", ("s1", "".join(bases)))
    args = ["classify", str(fasta), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    (row,) = json.loads(CliRunner().invoke(main, args).stdout)
    assert row["haplogroup"] == "B4'5"


def _cli_call(path: Path, tree_type: str) -> str:
    args = ["classify", str(path), "--tree-type", tree_type, "-q", "--output-format", "json"]
    (row,) = json.loads(CliRunner().invoke(main, args).stdout)
    call: str = row["haplogroup"]
    return call


def test_one_inserted_c_of_two_is_not_l1b1a16_star(tmp_path: Path) -> None:
    """``L1b1a16*`` is L1b1a16 with 8289.1C 8289.2C and nothing else. One C inserted is one
    base for the insertion and one against: not enough to place the sample on its own."""
    bases = haplotype("rcrs", "L1b1a16").sequence()
    fasta = write_fasta(tmp_path / "one.fasta", ("s1", bases[:8289] + "C" + bases[8289:]))
    assert _cli_call(fasta, "rcrs") == "L1b1a16"


def test_one_deleted_base_then_a_base_then_n_is_not_h27e(tmp_path: Path) -> None:
    """H27e is H27 with the 9-bp deletion and nothing else. H27 with 8281 deleted, the base
    at 8282 read and N from 8283 to 8289: one base for the deletion, one against."""
    bases = haplotype("rsrs", "H27").sequence()
    fasta = write_fasta(
        tmp_path / "one.fasta", ("s1", bases[:8280] + bases[8281] + "N" * 7 + bases[8289:])
    )
    assert _cli_call(fasta, "rsrs") == "H27"


@pytest.mark.parametrize(
    ("coverage", "deleted"),
    [("1-8282;8290-16569", (8281,)), ("1-8283;8290-16569", (8281, 8282))],
)
def test_an_hsd_showing_part_of_the_deletion_and_a_base_is_not_h27e(
    tmp_path: Path, coverage: str, deleted: tuple[int, ...]
) -> None:
    """One or two of the nine positions deleted, the next shown undeleted, the rest outside
    the range."""
    hap = replace(haplotype("rsrs", "H27"), deletions=deleted)
    hsd = write_hsd(tmp_path / "one.hsd", [("s1", hap)], coverage_range=coverage)
    assert _cli_call(hsd, "rsrs") == "H27"


def test_w5b_with_the_other_deleted_base_shown_is_w5b() -> None:
    profile = _profile(haplotype("rcrs", "W5b"), undeleted=65)
    assert _classifier("rcrs").classify(profile).haplogroup == "W5b"


@pytest.mark.parametrize("undeleted", [8281, 8289])
def test_b4_5_with_an_end_base_of_the_deletion_shown_is_b4_5(undeleted: int) -> None:
    profile = _profile(haplotype("rcrs", "B4'5"), undeleted=undeleted)
    assert _classifier("rcrs").classify(profile).haplogroup == "B4'5"
