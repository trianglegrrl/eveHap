"""Write one simulated sample's input file with the truth writers."""

from __future__ import annotations

import dataclasses
from pathlib import Path

from tests.truth import bam_writer, writers
from tests.truth.haplotype import Haplotype, all_haplotypes
from tests.truth.simulation.grid import bam_cell, input_format
from tests.truth.simulation.samples import observed_positions, rng_for, sample_haplotype, sister

#: Depth and read length of the complete BAM cells
COMPLETE_BAM_DEPTH = 30
COMPLETE_BAM_READ_LENGTH = 150
_SUFFIX = {"fasta": ".fa", "vcf": ".vcf.gz", "hsd": ".hsd", "bam": ".bam"}


def sample_id(index: int) -> str:
    """A file-safe id (node names carry ``'``, ``*``, ``+`` and brackets); it is also the
    sample id eveHap reports, as a BAM's file stem."""
    return f"s{index:04d}"


def ranges_text(positions: frozenset[int]) -> str:
    """HSD range notation (``1-5;9;12-20``) for a set of positions."""
    ordered = sorted(positions)
    parts, i = [], 0
    while i < len(ordered):
        j = i
        while j + 1 < len(ordered) and ordered[j + 1] == ordered[j] + 1:
            j += 1
        parts.append(f"{ordered[i]}-{ordered[j]}" if j > i else f"{ordered[i]}")
        i = j + 1
    return ";".join(parts)


def _observed_only(hap: Haplotype, observed: frozenset[int]) -> Haplotype:
    return dataclasses.replace(
        hap,
        substitutions=tuple((p, b) for p, b in hap.substitutions if p in observed),
        deletions=tuple(p for p in hap.deletions if p in observed),
        insertions=tuple((p, b) for p, b in hap.insertions if p in observed),
    )


def write_input(
    directory: Path, sid: str, tree_type: str, cell: str, node: str
) -> tuple[Path, Haplotype]:
    """Write ``cell``'s input for ``node`` as ``directory/sid.<ext>``; returns the file and
    the haplotype it was written from."""
    hap, _ = sample_haplotype(tree_type, cell, node)
    fmt = input_format(cell)
    path = directory / f"{sid}{_SUFFIX[fmt]}"
    if fmt == "fasta":
        writers.write_fasta(path, [(sid, hap.sequence())])
    elif fmt == "vcf":
        writers.write_indexed_vcf(path, sid, hap)
    elif fmt == "hsd" and cell.startswith("c_"):
        observed = observed_positions(tree_type, cell, node)
        writers.write_hsd(path, [(sid, _observed_only(hap, observed))], ranges_text(observed))
    elif fmt == "hsd":
        writers.write_hsd(path, [(sid, hap)])
    elif cell.startswith("d_"):
        params = bam_cell(cell)
        seed = rng_for(tree_type, params.seed_cell, node).randrange(1 << 30)
        if params.minor_fraction:
            bam_writer.write_mixed_bam(
                path,
                hap,
                all_haplotypes(tree_type)[sister(tree_type, node)],
                params.minor_fraction,
                depth=params.depth,
                read_length=params.read_length,
                seed=seed,
            )
            return path, hap
        bam_writer.write_damaged_bam(
            path,
            hap,
            depth=params.depth,
            read_length=params.read_length,
            rates=params.damage_rates,
            error_rate=params.error_rate,
            seed=seed,
        )
    else:
        seed = rng_for(tree_type, cell, node).randrange(1 << 30)
        bam_writer.write_damaged_bam(
            path,
            hap,
            depth=COMPLETE_BAM_DEPTH,
            read_length=COMPLETE_BAM_READ_LENGTH,
            rates=(),
            seed=seed,
        )
    return path, hap
