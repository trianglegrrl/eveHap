"""FASTAs that do and do not hold the rCRS, for the --reference tests."""

from __future__ import annotations

import random
from pathlib import Path

from tests.truth.haplotype import rcrs_sequence

#: Every this many bases the altered sequence differs from rCRS
CHANGE_EVERY = 50
#: CircularMapper's usual elongation
ELONGATION = 500


def write_fasta(path: Path, *records: tuple[str, str]) -> Path:
    path.write_text("".join(f">{name}\n{sequence}\n" for name, sequence in records))
    return path


def altered() -> str:
    """rCRS with every CHANGE_EVERY-th base changed, the first included."""
    swap = {"A": "C", "C": "G", "G": "T", "T": "A"}
    return "".join(
        swap.get(b, "A") if i % CHANGE_EVERY == 0 else b for i, b in enumerate(rcrs_sequence())
    )


def chromosome(length: int = 3000) -> str:
    """A stand-in for a nuclear chromosome: random bases."""
    rng = random.Random(length)
    return "".join(rng.choice("ACGT") for _ in range(length))


def elongated(extra: str = "") -> str:
    """CircularMapper's elongated rCRS: the rCRS and ``extra`` (its first 500 bases)."""
    return rcrs_sequence() + (extra or rcrs_sequence()[:ELONGATION])


#: Name of the case: (its records, the name of the rCRS sequence found)
RCRS_HOLDERS = {
    "chrM": ([("chrM", rcrs_sequence())], "chrM"),
    "MT": ([("MT", rcrs_sequence())], "MT"),
    "any-name-alone": ([("my_reference", rcrs_sequence())], "my_reference"),
    "lower-case": ([("chrM", rcrs_sequence().lower())], "chrM"),
    "followed-by-another": ([("chrM", rcrs_sequence()), ("other", altered())], "chrM"),
    "genome-like": ([("chr1", chromosome()), ("chrM", rcrs_sequence())], "chrM"),
    "named-among-copies": ([("seqA", rcrs_sequence()), ("MT", rcrs_sequence())], "MT"),
    "unnamed-beside-a-bad-chrM": ([("chrM", altered()), ("NC_rcrs", rcrs_sequence())], "NC_rcrs"),
    "elongated": ([("chrM", elongated())], "chrM"),
    "elongated-by-1": ([("chrM", rcrs_sequence() + rcrs_sequence()[:1])], "chrM"),
    "elongated-in-a-genome": ([("chr1", chromosome()), ("chrM", elongated())], "chrM"),
}

#: Name of the case: its records, none of them the rCRS (or two unnamed copies)
NOT_RCRS = {
    "altered": [("chrM", altered())],
    "shortened": [("chrM", rcrs_sequence()[:16000])],
    "elongated-by-other-bases": [("chrM", elongated(altered()[:ELONGATION]))],
    "elongated-not-rcrs": [("chrM", altered() + rcrs_sequence()[:ELONGATION])],
    "elongated-twice": [("chrM", rcrs_sequence() * 2 + "A")],
    "no-rcrs-among-several": [("chr1", chromosome()), ("chrX", chromosome(4000))],
    "two-unnamed": [("seqA", rcrs_sequence()), ("seqB", rcrs_sequence())],
}
