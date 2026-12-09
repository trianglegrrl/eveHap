"""The damaged-BAM writer deaminates each molecule in its own orientation, then stores it as an
aligner does (reverse-strand reads reverse-complemented).

The strand tests of the damage estimate (tests/test_core/test_damage_estimate.py) read these
BAMs; if the writer applied damage in reference orientation, those tests would assume the
model they are meant to check.
"""

from __future__ import annotations

import random
from pathlib import Path

import pysam

from tests.truth.bam_writer import damage_molecule, reverse_complement, write_damaged_bam
from tests.truth.haplotype import all_haplotypes, rcrs_sequence

# Every C at the first base, nothing further in: the damaged bases are easy to find
FIRST_BASE_ONLY = (1.0,)


def test_molecule_damage_is_c_to_t_at_5prime_and_g_to_a_at_3prime() -> None:
    rng = random.Random(0)
    assert damage_molecule("CAAAAG", FIRST_BASE_ONLY, rng) == "TAAAAA"
    assert damage_molecule("GAAAAC", FIRST_BASE_ONLY, rng) == "GAAAAC"


def _molecules(path: Path) -> list:
    """(molecule 5'->3', reference under it 5'->3') for every read of a BAM."""
    ref = rcrs_sequence()
    out = []
    with pysam.AlignmentFile(str(path)) as bam:
        for read in bam:
            under = ref[read.reference_start : read.reference_end]
            seq = read.query_sequence or ""
            if read.is_reverse:
                seq, under = reverse_complement(seq), reverse_complement(under)
            out.append((seq, under))
    return out


def test_reverse_reads_carry_damage_at_their_own_molecule_ends(tmp_path: Path) -> None:
    """Read back in molecule orientation, a reverse read shows C>T at its 5' end and G>A at
    its 3' end, as a forward read does, and never the other way round."""
    hap = all_haplotypes("rcrs")["H2a2a1"]  # rCRS-like: the reference is the sample here
    path = write_damaged_bam(
        tmp_path / "rev.bam", hap, depth=2.0, rates=FIRST_BASE_ONLY, reverse_fraction=1.0
    )
    molecules = [(m, r) for m, r in _molecules(path) if len(m) == len(r)]
    assert len(molecules) > 300
    first_c = [m[0] for m, r in molecules if r[0] == "C"]
    last_g = [m[-1] for m, r in molecules if r[-1] == "G"]
    assert first_c
    assert set(first_c) == {"T"}
    assert last_g
    assert set(last_g) == {"A"}
    # The other substitutions are never at those ends
    assert all(m[0] != "A" for m, r in molecules if r[0] == "G")
    assert all(m[-1] != "T" for m, r in molecules if r[-1] == "C")


def test_single_stranded_molecules_carry_c_to_t_at_both_ends(tmp_path: Path) -> None:
    """A single-stranded library: C>T at the 3' end too, never G>A (TASKS.md H6)."""
    rng = random.Random(0)
    assert damage_molecule("CAAAAC", FIRST_BASE_ONLY, rng, single_stranded=True) == "TAAAAT"
    assert damage_molecule("GAAAAG", FIRST_BASE_ONLY, rng, single_stranded=True) == "GAAAAG"
    hap = all_haplotypes("rcrs")["H2a2a1"]
    path = write_damaged_bam(
        tmp_path / "ss.bam", hap, depth=2.0, rates=FIRST_BASE_ONLY, single_stranded=True
    )
    molecules = [(m, r) for m, r in _molecules(path) if len(m) == len(r)]
    assert {m[0] for m, r in molecules if r[0] == "C"} == {"T"}
    assert {m[-1] for m, r in molecules if r[-1] == "C"} == {"T"}
    assert all(m[-1] == "G" for m, r in molecules if r[-1] == "G")
