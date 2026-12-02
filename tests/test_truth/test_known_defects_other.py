"""One strict expected-failure test per known wrong FASTA, HSD and BAM result
(TASKS.md A1, A6, A11, B3, B4). Each asserts the correct behaviour, so it fails today."""

from __future__ import annotations

import random
from pathlib import Path

import pytest

from tests.truth.cli import classify
from tests.truth.haplotype import DATA_DIR, all_haplotypes
from tests.truth.selection import random_simple_nodes
from tests.truth.tree import load_tree
from tests.truth.writers import write_fasta, write_hsd

FIXTURES = Path(__file__).resolve().parents[1] / "fixtures"
MASKED_FRACTION = 0.5
MASKED_NODES = 3


def _mask(sequence: str, rng: random.Random) -> str:
    hidden = frozenset(rng.sample(range(len(sequence)), int(len(sequence) * MASKED_FRACTION)))
    return "".join("N" if i in hidden else base for i, base in enumerate(sequence))


@pytest.mark.xfail(
    strict=True, reason="TASKS.md A1: half-N FASTA gets descendants or other branches, 'high'"
)
def test_half_masked_fasta_never_overcalls(tmp_path):
    """Each call must be the truth, one of its ancestors, or NA."""
    tree = load_tree("rcrs")
    haps = all_haplotypes("rcrs")
    nodes = random_simple_nodes("rcrs")[:MASKED_NODES]
    rng = random.Random(1202)
    paths = [
        write_fasta(tmp_path / f"m{i:02d}.fasta", [(f"m{i:02d}", _mask(haps[n].sequence(), rng))])
        for i, n in enumerate(nodes)
    ]
    rows = classify(paths, "rcrs").by_sample()
    calls = {node: rows[f"m{i:02d}"].haplogroup for i, node in enumerate(nodes)}
    overcalls = {
        truth: call
        for truth, call in calls.items()
        if call != "NA" and call not in tree.ancestors_or_self(truth)
    }
    assert overcalls == {}


@pytest.mark.xfail(strict=True, reason="TASKS.md A1: a 6-read BAM gets the terminal L1c2b1b*1")
def test_six_read_bam_gets_no_terminal_haplogroup():
    tree = load_tree("rcrs")
    run = classify([FIXTURES / "ERR1341819.chrM.bam"], "rcrs")
    assert len(run.rows) == 1, run.stderr
    call = run.rows[0].haplogroup
    has_children = any(node.parent == call for node in tree.nodes.values())
    assert call == "NA" or has_children, f"terminal haplogroup {call} from 6 reads"


@pytest.mark.xfail(strict=True, reason="TASKS.md A6: HSD range ignored; unlisted sites unobserved")
@pytest.mark.parametrize(
    ("tree_type", "node"),
    [("rcrs", "H"), ("rcrs", "J1c2"), ("rsrs", "H"), ("rsrs", "J1c2")],
)
def test_full_range_hsd_gives_the_node(tmp_path, tree_type, node):
    path = write_hsd(tmp_path / "s.hsd", [("s", all_haplotypes(tree_type)[node])])
    rows = classify([path], tree_type).rows
    assert [row.haplogroup for row in rows] == [node]


@pytest.mark.xfail(strict=True, reason="TASKS.md A11: rCRS itself is called H77 on the rCRS tree")
def test_bundled_rcrs_fasta_is_h2a2a1():
    rows = classify([DATA_DIR / "reference" / "rCRS.fasta"], "rcrs").rows
    assert [row.haplogroup for row in rows] == ["H2a2a1"]


@pytest.mark.xfail(strict=True, reason="TASKS.md B3: only the first FASTA record is classified")
def test_two_record_fasta_gives_two_rows(tmp_path):
    haps = all_haplotypes("rcrs")
    truths = {"a": "J1c2", "b": "H1"}
    path = write_fasta(
        tmp_path / "s.fasta", [(sid, haps[n].sequence()) for sid, n in truths.items()]
    )
    rows = classify([path], "rcrs").rows
    assert {row.sample_id: row.haplogroup for row in rows} == truths


@pytest.mark.xfail(strict=True, reason="TASKS.md B4: an 8,000-bp fragment reports coverage 0.9999")
def test_fragment_fasta_reports_partial_coverage(tmp_path):
    sequence = all_haplotypes("rcrs")["J1c2"].sequence()[:8000]
    path = write_fasta(tmp_path / "frag.fasta", [("frag", sequence)])
    rows = classify([path], "rcrs").rows
    assert len(rows) == 1
    assert rows[0].coverage_fraction < 0.6
