"""Which contig of a BAM, CRAM or VCF header is the mtDNA (TASKS.md B9).

The BAM reader, the VCF reader and ``evehap damage`` each had their own list of names:
the VCF's accepted ``rCRS``, the others did not, and none found a contig named anything
else. They share this one resolver: a known name, or else the only contig of rCRS's
length.
"""

from typing import List, Mapping, Optional

from evehap.core.profile import MTDNA_LENGTH
from evehap.errors import InputError

#: mtDNA contig names, in the order tried
MTDNA_CONTIGS = ("chrM", "MT", "chrMT", "M", "NC_012920.1", "NC_012920", "rCRS")
#: Contig names quoted in an error message
CONTIGS_SHOWN = 10


def mtdna_candidates(
    lengths: Mapping[str, Optional[int]], preferred: Optional[str] = None
) -> List[str]:
    """The header's contigs that may be the mtDNA, in the order to try them.

    ``preferred`` first, then the known names (MTDNA_CONTIGS) in the header. If none is
    there, the only contig of rCRS's length (16,569 bp), whatever its name; two or more
    of that length cannot be told apart, and none is returned.

    Args:
        lengths: Each contig of the header and its length (None if not declared)
        preferred: A contig name to try first
    """
    names = dict.fromkeys(([preferred] if preferred else []) + list(MTDNA_CONTIGS))
    known = [name for name in names if name in lengths]
    if known:
        return known
    of_rcrs_length = [name for name, length in lengths.items() if length == MTDNA_LENGTH]
    return of_rcrs_length if len(of_rcrs_length) == 1 else []


def no_mtdna_contig(path: str, contigs: List[str]) -> InputError:
    """The error for a header with no mtDNA contig, naming the file and its contigs."""
    shown = contigs[:CONTIGS_SHOWN]
    more = ", ..." if len(contigs) > CONTIGS_SHOWN else ""
    return InputError(
        f"{path}: no mtDNA contig: none of its contigs ({', '.join(shown)}{more}) is named "
        f"{', '.join(MTDNA_CONTIGS)}, and not exactly one is {MTDNA_LENGTH:,} bp long"
    )
