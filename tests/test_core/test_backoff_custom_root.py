"""A custom tree with no node equal to the RSRS is rooted at its top node, and says so
(TASKS.md A1; the ``--root`` override is E8).

The back-off walks towards the RSRS-equal node (mt-MRCA). A tree without one, such as an
exported subtree, is rooted where the file puts its top, so "ancestor" follows the file's
own rooting; the result carries ROOT_ASSUMED.
"""

from __future__ import annotations

import warnings
from pathlib import Path

from evehap.core.classifier import Classifier
from evehap.core.phylotree import Phylotree
from evehap.core.profile import AlleleObservation, AlleleProfile
from evehap.core.roots import rcrs_sequence
from evehap.output.result import QC_WARNINGS

#: X1's own branch: transitions at 30 positions, enough informative sites to call
X1_POSITIONS = range(1000, 1030)
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}


def _tree(path: Path) -> Phylotree:
    rcrs = rcrs_sequence()
    polys = "".join(f"<poly>{p}{TRANSITION[rcrs[p - 1]]}</poly>" for p in X1_POSITIONS)
    path.write_text(
        '<?xml version="1.0" encoding="UTF-8"?><phylotree>'
        '<haplogroup name="H2a2a1"><details></details>'
        f'<haplogroup name="X1"><details>{polys}</details></haplogroup>'
        '<haplogroup name="X2"><details><poly>3010A</poly></details></haplogroup>'
        "</haplogroup></phylotree>"
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return Phylotree.load(str(path), root_sequence=rcrs)


def _x1_sample() -> AlleleProfile:
    profile = AlleleProfile(sample_id="s", source_format="FASTA")
    rcrs = rcrs_sequence()
    for pos in X1_POSITIONS:
        derived = TRANSITION[rcrs[pos - 1]]
        profile.add_observation(
            AlleleObservation(position=pos, ref_allele=rcrs[pos - 1], alleles={derived: 1.0})
        )
    return profile


def test_a_tree_without_an_rsrs_node_says_its_root_was_assumed(tmp_path):
    classifier = Classifier(_tree(tmp_path / "t.xml"), reference=rcrs_sequence())
    result = classifier.classify(_x1_sample())
    assert result.haplogroup == "X1"
    assert "ROOT_ASSUMED" in result.warnings
    assert "ROOT_ASSUMED" in QC_WARNINGS
