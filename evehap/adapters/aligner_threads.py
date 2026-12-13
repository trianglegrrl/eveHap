"""Load the aligners, and numpy under them, with one thread (TASKS.md L18).

Biopython's aligner and parasail import numpy, whose OpenBLAS starts a thread per core as it
loads: 44 on popmix-fast, about 3 s of CPU in 0.15 s, in every process that loads it. eveHap
does no linear algebra and one alignment uses one thread, so the aligners are imported only
when a FASTA is aligned, and then with OMP_NUM_THREADS at ALIGNER_THREADS. Neither touches a
BAM or VCF run.
"""

import os
from collections.abc import Iterator
from contextlib import contextmanager
from typing import Any

#: Threads for OpenBLAS (and OpenMP) while an aligner loads
ALIGNER_THREADS = "1"


@contextmanager
def one_thread() -> Iterator[None]:
    """Set OMP_NUM_THREADS to ALIGNER_THREADS unless the user set it, and put the
    environment back as it was. OpenBLAS reads it when numpy first loads."""
    users = os.environ.get("OMP_NUM_THREADS")
    os.environ.setdefault("OMP_NUM_THREADS", ALIGNER_THREADS)
    try:
        yield
    finally:
        if users is None:
            del os.environ["OMP_NUM_THREADS"]


def pairwise_aligner() -> Any:
    """A new Biopython ``PairwiseAligner``, imported with one thread (``one_thread``)."""
    with one_thread():
        from Bio.Align import PairwiseAligner

    return PairwiseAligner()
