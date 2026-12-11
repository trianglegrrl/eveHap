"""The same sample reads alike from BAM and FASTA across each indel region (A21).

FASTA input aligns the whole sample to rCRS, moves each deletion 3' across bases the
sample shows as rCRS's, and stores each insertion at its 3'-most placement in rCRS
(``evehap.adapters.deletions``, ``AlleleProfile.add_insertion``). The BAM reader reads a
region's sequence the same way (``evehap.adapters.region_alleles``), so the profiles are
equal at every position and anchor of the region, whichever placements the reads' CIGARs
give the indels. Each indel cluster of a tree node is checked on its own, in a sample that
is rCRS elsewhere. Reads are simulated (``tests.truth.bam_writer``), half of them with each
indel where the tree writes it and half where BWA does.
"""

from __future__ import annotations

import os
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from functools import cache
from pathlib import Path

import pysam
import pytest

from evehap.adapters.bam import BAMAdapter
from evehap.adapters.fasta import FASTAAdapter
from evehap.cli import TREE_TYPES
from evehap.core.indels import deletion_footprint, deletion_runs, insertion_footprint
from evehap.core.profile import AlleleProfile
from tests.truth.bam_writer import (
    _header,
    _trim,
    _write_read,
    alignment_columns,
    left_aligned_columns,
    window_start,
)
from tests.truth.haplotype import Haplotype, all_haplotypes, rcrs_sequence

# Positions checked either side of an indel's footprint
MARGIN = 20
# Reads per placement, each reaching FLANK and a few more positions past the cluster
READS = 5
FLANK = 60


@dataclass(frozen=True)
class IndelCluster:
    """A node's variants within MARGIN of its indels' footprints, chained."""

    first: int
    last: int
    haplotype: Haplotype


def indel_clusters(hap: Haplotype) -> list[IndelCluster]:
    ref = rcrs_sequence()
    spans = [deletion_footprint(a, b, ref) for a, b in deletion_runs(hap.deletions)]
    spans += [insertion_footprint(a, bases, ref) for a, bases in hap.insertions]
    windows: list[tuple[int, int]] = []
    for low, high in sorted(spans):
        low, high = max(low - MARGIN, 1), min(high + MARGIN, len(ref))
        if windows and low <= windows[-1][1]:
            windows[-1] = (windows[-1][0], max(high, windows[-1][1]))
        else:
            windows.append((low, high))
    return [
        IndelCluster(
            low,
            high,
            Haplotype(
                hap.node,
                tuple(s for s in hap.substitutions if low <= s[0] <= high),
                tuple(d for d in hap.deletions if low <= d <= high),
                tuple(i for i in hap.insertions if low <= i[0] <= high),
                (),
            ),
        )
        for low, high in windows
    ]


@cache
def every_cluster() -> tuple[IndelCluster, ...]:
    """Each distinct cluster of the resolved nodes of both trees, named by a node."""
    found: dict[tuple, IndelCluster] = {}
    for tree_type in ("rcrs", "rsrs"):
        for _, hap in sorted(all_haplotypes(tree_type).items()):
            for cluster in indel_clusters(hap) if hap.is_resolved else []:
                local = cluster.haplotype
                key = (cluster.first, local.substitutions, local.deletions, local.insertions)
                found.setdefault(key, cluster)
    return tuple(found.values())


def _bam(path: Path, cluster: IndelCluster) -> str:
    columns = alignment_columns(cluster.haplotype)
    left = left_aligned_columns(columns)
    windows = []
    for k, placed in enumerate([columns, left] * READS):
        positions = [pos for pos, _ in placed]
        start = positions.index(max(cluster.first - FLANK - 3 * k, 1))
        stop = positions.index(min(cluster.last + FLANK + 3 * k, len(rcrs_sequence())))
        windows.append(_trim(placed[start:stop]))
    with pysam.AlignmentFile(str(path), "wb", header=_header()) as out:
        for k, window in enumerate(sorted(windows, key=window_start)):
            _write_read(out, k, window, bool(k % 2))
    pysam.index(str(path))
    return str(path)


def _shown(profile: AlleleProfile, first: int, last: int) -> list[tuple]:
    return [
        (p, profile.get_allele(p), profile.inserted_bases(p), p in profile.unobserved_positions)
        for p in range(first, last + 1)
    ]


def differences(cluster: IndelCluster, directory: str) -> list[tuple[tuple, tuple]]:
    """(FASTA, BAM) at each position of the cluster where they differ."""
    reference = str(TREE_TYPES["rcrs"]["reference"])
    fasta = FASTAAdapter(reference_path=reference)._profile("s", cluster.haplotype.sequence())
    bam = BAMAdapter().extract_profile(_bam(Path(directory) / "s.bam", cluster))
    first, last = cluster.first, cluster.last
    pairs = zip(_shown(fasta, first, last), _shown(bam, first, last), strict=True)
    return [(f, b) for f, b in pairs if f != b]


def _named(node: str) -> IndelCluster:
    return next(c for c in every_cluster() if c.haplotype.node == node)


# Clusters read differently before the BAM reader placed indels as FASTA does: an
# insertion in a run a substitution lengthens (A5b's 960.1C + 961C), and indels close
# enough that FASTA reads them as one gap with substitutions (A2af1b2, M39)
@pytest.mark.parametrize(
    "node", ["A2af1b2", "A5b", "L1c2b1c", "M39", "M7a2a2*", "R11", "R11a*", "R8b2"]
)
def test_a_cluster_reads_alike_from_bam_and_fasta(node: str, tmp_path: Path) -> None:
    assert differences(_named(node), str(tmp_path)) == []


# Samples once read differently from BAM and FASTA: a run lengthened by a substitution
SAMPLES = {
    "16189C + 16193.1C": Haplotype("s", ((16189, "C"),), (), ((16193, "C"),), ()),
    "310C + 309.1C": Haplotype("s", ((310, "C"),), (), ((309, "C"),), ()),
}


@pytest.mark.parametrize("name", sorted(SAMPLES))
def test_a_sample_reads_alike_from_bam_and_fasta(name: str, tmp_path: Path) -> None:
    (cluster,) = indel_clusters(SAMPLES[name])
    assert differences(cluster, str(tmp_path)) == []


def _differs(cluster: IndelCluster) -> tuple[str, list]:
    with tempfile.TemporaryDirectory() as directory:
        return cluster.haplotype.node, differences(cluster, directory)


@pytest.mark.integration
def test_every_tree_cluster_reads_alike_from_bam_and_fasta() -> None:
    """128 distinct clusters in the two trees (about 4 CPU-minutes)."""
    with ProcessPoolExecutor(os.cpu_count()) as pool:
        results = list(pool.map(_differs, every_cluster(), chunksize=2))
    assert [(node, diff) for node, diff in results if diff] == []
