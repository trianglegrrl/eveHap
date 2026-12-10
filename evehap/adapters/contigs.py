"""Which contig of a BAM, CRAM or VCF header is the mtDNA (TASKS.md B9).

The BAM reader, the VCF reader and ``evehap damage`` each had their own list of names:
the VCF's accepted ``rCRS``, the others did not, and none found a contig named anything
else. They share this one resolver: a known name, or else the only contig of rCRS's
length.
"""

from collections.abc import Iterable, Mapping
from typing import Optional

from evehap.core.profile import MTDNA_LENGTH
from evehap.errors import InputError

#: mtDNA contig names, in the order tried
MTDNA_CONTIGS = ("chrM", "MT", "chrMT", "M", "NC_012920.1", "NC_012920", "rCRS")
#: The known names in lower case, to match a name in any case
KNOWN_LOWER = frozenset(name.lower() for name in MTDNA_CONTIGS)
#: rCRS's accession: a contig name holding it (any case) is the mtDNA
RCRS_ACCESSION = "nc_012920"
#: A contig of this name (any case) holds RSRS coordinates, refused
RSRS_NAME = "rsrs"
#: Fewest bases an elongated rCRS (CircularMapper's) repeats past 16569: a contig only a
#: few bases longer is another sequence, such as hg19's chrM (the Yoruba sequence, 16,571
#: bp, ``alignments.check_rcrs_contig``)
MIN_ELONGATION = 10
#: Contig names quoted in an error message
CONTIGS_SHOWN = 10


def mtdna_candidates(
    lengths: Mapping[str, Optional[int]], preferred: Optional[str] = None, by_length: bool = True
) -> list[str]:
    """The header's contigs that may be the mtDNA, in the order to try them.

    ``preferred`` first, then the known names (MTDNA_CONTIGS) in the header, then any
    other name that is one of them in another case or holds the accession NC_012920
    (``is_mtdna_name``). If none is
    there and ``by_length``, the only contig of rCRS's length (16,569 bp) or of an
    elongated rCRS's (``elongation``), whatever its name; two or more cannot be told
    apart, and none is returned. A
    contig named RSRS is never one: it is the same length as rCRS with other bases
    (``refuse_rsrs``). The length fallback is for BAM and CRAM, whose contig is then
    checked by its M5; a VCF header has no checksum, so a VCF passes ``by_length=False``.

    Args:
        lengths: Each contig of the header and its length (None if not declared)
        preferred: A contig name to try first
        by_length: Whether to fall back on the only contig of rCRS's length
    """
    exact = dict.fromkeys(([preferred] if preferred else []) + list(MTDNA_CONTIGS))
    named = [name for name in exact if name in lengths]
    named += [name for name in lengths if is_mtdna_name(name) and name not in named]
    known = [name for name in named if not _is_rsrs(name)]
    if known or not by_length:
        return known
    of_rcrs_length = [
        name
        for name, length in lengths.items()
        if length is not None and elongation(length) >= 0 and not _is_rsrs(name)
    ]
    return of_rcrs_length if len(of_rcrs_length) == 1 else []


def elongation(length: int) -> int:
    """How many of rCRS's first bases a contig of ``length`` repeats past 16569: 0 for
    rCRS itself, N for CircularMapper's elongated rCRS (16,569 + N bp, with
    MIN_ELONGATION <= N < 16,569); -1 for any other length."""
    extra = length - MTDNA_LENGTH
    return extra if extra == 0 or MIN_ELONGATION <= extra < MTDNA_LENGTH else -1


def refuse_rsrs(path: str, contigs: Iterable[str]) -> None:
    """Refuse a file with a contig named RSRS (any case) and no rCRS contig to read
    instead: its coordinates are the RSRS's, which differs from rCRS at about 52
    positions, and an unlisted position would be read as rCRS's base.

    Raises:
        InputError: Naming the file and the contig
    """
    names = list(contigs)
    rsrs = [name for name in names if _is_rsrs(name)]
    if rsrs and not mtdna_candidates(dict.fromkeys(names), by_length=False):
        raise InputError(
            f"{path}: the mtDNA contig {rsrs[0]!r} is the RSRS, not rCRS (NC_012920): "
            "eveHap reads rCRS coordinates only. Call or align against rCRS (chrM of hg38, "
            "MT of GRCh37) and classify again; --tree-type rsrs chooses the tree, not the "
            "input's reference."
        )


def is_mtdna_name(name: str) -> bool:
    """Whether ``name`` names the rCRS mtDNA: one of MTDNA_CONTIGS in any case (chrm,
    mt), or a name holding the accession NC_012920 (gi|251831106|ref|NC_012920.1|)."""
    lowered = name.lower()
    return lowered in KNOWN_LOWER or RCRS_ACCESSION in lowered


def _is_rsrs(name: str) -> bool:
    """Whether a contig is named RSRS, in any case."""
    return name.lower() == RSRS_NAME


def no_mtdna_contig(path: str, contigs: list[str]) -> InputError:
    """The error for a header with no mtDNA contig, naming the file and its contigs."""
    shown = contigs[:CONTIGS_SHOWN]
    more = ", ..." if len(contigs) > CONTIGS_SHOWN else ""
    return InputError(
        f"{path}: no mtDNA contig: none of its contigs ({', '.join(shown)}{more}) is named "
        f"{', '.join(MTDNA_CONTIGS)}, and not exactly one is {MTDNA_LENGTH:,} bp long or "
        f"CircularMapper's elongated rCRS ({MTDNA_LENGTH + MIN_ELONGATION:,} to "
        f"{2 * MTDNA_LENGTH - 1:,} bp); align the reads to rCRS (chrM of hg38, MT of GRCh37)"
    )
