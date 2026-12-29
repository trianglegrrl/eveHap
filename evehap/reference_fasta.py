"""Finding the rCRS in a reference FASTA (TASKS.md M6, H10).

Every input is read in rCRS coordinates, so a reference FASTA (the bundled one, or the
``reference_path`` of ``FASTAAdapter``; ``--reference`` was removed in 2.0) must hold the
rCRS. It may hold it alone, among other sequences (a whole-genome FASTA such as GRCh38, whose chrM is the
rCRS), or elongated as CircularMapper writes it: the rCRS followed by its own first N
bases. Only sequences that could be the rCRS are read, found by their lengths in the
FASTA's index, so a whole-genome FASTA's chromosomes are never read.
"""

import os

import pysam

from evehap.adapters.contigs import MTDNA_CONTIGS, mtdna_candidates
from evehap.adapters.htslib_quiet import htslib_silenced
from evehap.core.profile import MTDNA_LENGTH
from evehap.core.roots import rcrs_sequence
from evehap.errors import EveHapError

#: Longest sequence read as the rCRS: CircularMapper's elongation adds fewer bases than
#: the genome has
LONGEST_RCRS = 2 * MTDNA_LENGTH - 1
#: What a FASTA must hold, for messages
EXPECTED = (
    f"a sequence that is the rCRS (NC_012920.1, {MTDNA_LENGTH:,} bp), or the rCRS followed "
    f"by its own first N bases (CircularMapper's elongated reference, N below {MTDNA_LENGTH:,})"
)


class ReferenceRefused(EveHapError):
    """The FASTA holds no rCRS, or more than one with no mtDNA name to choose by."""


def is_rcrs(sequence: str) -> bool:
    """Whether ``sequence`` (any case) is the rCRS, or the rCRS elongated by its own first
    bases (CircularMapper)."""
    rcrs = rcrs_sequence()
    upper = sequence.upper()
    extra = len(upper) - MTDNA_LENGTH
    if not 0 <= extra < MTDNA_LENGTH:
        return False
    return upper[:MTDNA_LENGTH] == rcrs and upper[MTDNA_LENGTH:] == rcrs[:extra]


def rcrs_name(path: str) -> str:
    """The name of the sequence of the FASTA at ``path`` that is the rCRS (``is_rcrs``):
    the one under an mtDNA name (chrM, MT, rCRS, ...; ``mtdna_candidates``), else the only
    one under any name.

    Raises:
        ReferenceRefused: If no sequence is the rCRS, or two or more are and none has an
            mtDNA name
        OSError, ValueError, IndexError: If pysam cannot open or index the FASTA
    """
    with htslib_silenced(), pysam.FastaFile(path) as fasta:
        lengths: dict[str, int] = dict(zip(fasta.references, fasta.lengths, strict=True))
        if not lengths:
            raise IndexError("the FASTA holds no sequence")
        possible = [n for n, length in lengths.items() if MTDNA_LENGTH <= length <= LONGEST_RCRS]
        sequences = {name: str(fasta.fetch(name)) for name in possible}
    equal = [name for name in possible if is_rcrs(sequences[name])]
    named = mtdna_candidates(lengths, by_length=False)
    chosen = [name for name in named if name in equal]
    if chosen:
        return chosen[0]
    if len(equal) == 1:
        return equal[0]
    stale = _stale_index_hint(path)
    if equal:
        reasons = "".join(
            f"; {_reason(name, lengths[name], sequences.get(name))}" for name in named
        )
        raise ReferenceRefused(
            f"{path} holds {len(equal)} sequences that are the rCRS ({', '.join(equal)}) and "
            f"none under an mtDNA name ({', '.join(MTDNA_CONTIGS)}){reasons}, so which one is "
            f"meant cannot be told: keep one, or name it chrM{stale}"
        )
    raise ReferenceRefused(f"{path} holds no rCRS: {_why_not(lengths, named, sequences)}{stale}")


def _stale_index_hint(path: str) -> str:
    """A note that the FASTA's index is older than the FASTA, which then reads it wrong;
    empty when it is not (or either cannot be seen)."""
    index = f"{path}.fai"
    try:
        older = os.path.getmtime(index) < os.path.getmtime(path)
    except OSError:
        return ""
    if not older:
        return ""
    return (
        f". Note: its index {index} is older than the FASTA and may be stale: delete it "
        "(and any .gzi) to have it rebuilt"
    )


def _why_not(lengths: dict[str, int], named: list[str], sequences: dict[str, str]) -> str:
    """Why the sequences under an mtDNA name (else the first one) are not the rCRS."""
    shown = named or list(lengths)[:1]
    reasons = [_reason(name, lengths[name], sequences.get(name)) for name in shown]
    return f"looked for {EXPECTED}; " + "; ".join(reasons)


def _reason(name: str, length: int, sequence: str | None) -> str:
    """Why the sequence ``name`` is not the rCRS."""
    if sequence is None:
        return f"{name} is {length:,} bp"
    rcrs = rcrs_sequence()
    upper = sequence.upper()
    if upper[:MTDNA_LENGTH] != rcrs:
        first = next(
            i for i, (a, b) in enumerate(zip(upper[:MTDNA_LENGTH], rcrs, strict=True)) if a != b
        )
        return f"{name} differs from the rCRS at position {first + 1:,}"
    extra = len(upper) - MTDNA_LENGTH
    return (
        f"{name} is the rCRS followed by {extra:,} bases that are not the rCRS's first "
        f"{extra:,}"
    )
