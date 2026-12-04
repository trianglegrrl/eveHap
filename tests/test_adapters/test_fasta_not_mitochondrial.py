"""A FASTA record that is not human mtDNA is refused, not classified (review-p, B4).

Random DNA of 16.5 kb was called H2a2a2 with coverage 0.9999 and status ok: its
alignment to rCRS is mostly mismatches, read as thousands of substitutions. A record
whose 20-base stretches almost never occur in the reference, on either strand, gets a
failed row saying it does not look like human mtDNA.
"""

from __future__ import annotations

import json
import random
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.fasta_placement import place, reverse_complement
from evehap.cli import main
from evehap.core.roots import rcrs_sequence
from tests.truth.haplotype import haplotype
from tests.truth.selection import regression_nodes
from tests.truth.writers import write_fasta

REF = rcrs_sequence()
NOT_MT = "does not look like human mtDNA"


def _random(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


def _diverged(fraction: float, seed: int) -> str:
    """rCRS with ``fraction`` of its positions substituted."""
    rng = random.Random(seed)
    bases = list(REF)
    for i in rng.sample(range(len(bases)), int(len(bases) * fraction)):
        bases[i] = rng.choice([b for b in "ACGT" if b != bases[i]])
    return "".join(bases)


NOT_MITOCHONDRIAL = {
    "random-16k": _random(16569, 1),
    "random-1k": _random(1000, 2),
    "random-150": _random(150, 3),
    "random-500": _random(500, 6),
    "reversed-rcrs": REF[::-1],
    "complemented-rcrs": REF.translate(str.maketrans("ACGT", "TGCA")),
    "shuffled-rcrs": "".join(random.Random(7).sample(REF, len(REF))),
    "rcrs-40pct-substituted": _diverged(0.40, 4),
    "ACGT-repeat-500": "ACGT" * 125,
    "AT-repeat-500": "AT" * 250,
    "CA-repeat-500": "CA" * 250,
    "poly-A-500": "A" * 500,
}


@pytest.mark.parametrize("name", list(NOT_MITOCHONDRIAL))
def test_a_record_that_is_not_mtdna_is_refused(name: str) -> None:
    with pytest.raises(ValueError, match=NOT_MT):
        place(NOT_MITOCHONDRIAL[name], REF)


def test_a_refused_record_gets_a_failed_row_and_the_others_their_calls(tmp_path: Path) -> None:
    genome = haplotype("rcrs", "J1c2").sequence()
    records = [("before", genome), ("junk", NOT_MITOCHONDRIAL["random-16k"]), ("after", genome)]
    path = write_fasta(tmp_path / "in.fasta", records)
    args = ["classify", str(path), "--tree-type", "rcrs", "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args)
    rows = {row["sample_id"]: row for row in json.loads(result.stdout)}
    assert result.exit_code == 1
    assert rows["junk"]["status"] == "error"
    assert NOT_MT in rows["junk"]["error"]
    assert rows["before"]["haplogroup"] == rows["after"]["haplogroup"] == "J1c2"


@pytest.mark.parametrize("tree_type", ["rcrs", "rsrs"])
def test_no_bundled_test_genome_is_refused(tree_type: str) -> None:
    """The regression genomes include L0 and the RSRS root's neighbours, the most
    divergent from rCRS; each is read on either strand."""
    for node in regression_nodes(tree_type):
        genome = haplotype(tree_type, node).sequence()
        place(genome, REF)
        place(reverse_complement(genome), REF)


@pytest.mark.parametrize(
    "record",
    [
        haplotype("rcrs", "L0").sequence()[16024:16049],
        "".join("N" if i % 2 else base for i, base in enumerate(REF)),
        "N" * 16569,
        _diverged(0.20, 5),
    ],
    ids=["25-bp-L0-fragment", "masked", "all-N", "rcrs-20pct-substituted"],
)
def test_a_record_too_short_masked_or_still_anchored_is_not_refused(record: str) -> None:
    place(record, REF)
