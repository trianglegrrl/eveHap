"""A range deletion (``8281-8289d``) deletes every position in its range, in the tree and in
HSD input, and compares equal to the same deletion written one position at a time."""

from pathlib import Path

from evehap.adapters.hsd import HSDAdapter
from evehap.core.classifier import KulczynskiScorer
from evehap.core.phylotree import Phylotree
from evehap.core.polys import parse_poly
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence

RANGE = tuple(range(8281, 8290))


def _tree(tmp_path: Path, polys: str, grandchild: str = "") -> Phylotree:
    inner = (
        f'<haplogroup name="Back"><details>{grandchild}</details></haplogroup>'
        if grandchild
        else ""
    )
    path = tmp_path / "tree.xml"
    path.write_text(
        '<phylotree><haplogroup name="H2a2a1"><haplogroup name="B">'
        f"<details><poly>16189C</poly>{polys}</details>{inner}"
        "</haplogroup></haplogroup></phylotree>"
    )
    return Phylotree.load(str(path), root_sequence=rcrs_sequence())


def _deleted(tree: Phylotree, name: str) -> tuple:
    expected = tree.expected_mutations(tree.nodes[name])
    return tuple(m.position for m in expected if m.derived == "-")


def test_range_deletion_expects_every_position(tmp_path):
    tree = _tree(tmp_path, "<poly>8281-8289d</poly>")
    assert _deleted(tree, "B") == RANGE


def test_range_and_single_position_deletions_expect_the_same(tmp_path):
    ranged = _tree(tmp_path, "<poly>8281-8289d</poly>")
    singles = _tree(tmp_path, "".join(f"<poly>{p}d</poly>" for p in RANGE))
    assert {(m.position, m.state_key) for m in ranged.expected_mutations(ranged.nodes["B"])} == {
        (m.position, m.state_key) for m in singles.expected_mutations(singles.nodes["B"])
    }


def test_range_back_deletion_restores_every_position(tmp_path):
    tree = _tree(tmp_path, "<poly>8281-8289d</poly>", grandchild="<poly>8281-8289d!</poly>")
    assert _deleted(tree, "Back") == ()


def _profile(deleted: tuple) -> AlleleProfile:
    """16189C, the given positions deleted, the rest of the range observed as rCRS."""
    reference = rcrs_sequence()
    profile = AlleleProfile("s", "FASTA")
    profile.add_observation(AlleleObservation(16189, "T", {"C": 1.0}))
    for position in RANGE:
        base = reference[position - 1]
        allele = "-" if position in deleted else base
        profile.add_observation(AlleleObservation(position, base, {allele: 1.0}))
    return profile


def test_range_deletion_matches_only_when_every_position_is_deleted():
    mutation = parse_poly("8281-8289d")
    assert mutation.matches(_profile(RANGE)) is True
    assert mutation.matches(_profile(RANGE[:1])) is False
    assert mutation.matches(AlleleProfile("s", "BAM")) is None


def test_sample_with_the_deletion_scores_the_range_node_above_its_parent(tmp_path):
    tree = _tree(tmp_path, "<poly>8281-8289d</poly>")
    scorer = KulczynskiScorer(tree, reference=rcrs_sequence())
    with_deletion, first_only = _profile(RANGE), _profile(RANGE[:1])
    assert scorer.score(with_deletion, tree.nodes["B"]) == 1.0
    assert scorer.score(first_only, tree.nodes["B"]) < scorer.score(with_deletion, tree.nodes["B"])


def test_hsd_range_deletion_deletes_every_position(tmp_path):
    path = tmp_path / "s.hsd"
    path.write_text("s\t1-16569\t?\t8281-8289d\n")
    profile = HSDAdapter().extract_profile(str(path))
    assert tuple(sorted(p for p, o in profile.observations.items() if o.major_allele == "-")) == (
        RANGE
    )
