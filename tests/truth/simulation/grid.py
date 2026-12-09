"""The simulation's cells: one input format and one kind of degradation each.

- ``a_*``: complete, error-free input in each format (FASTA, VCF, HSD, 30x BAM).
- ``b*``: a VCF (one cell a 30x BAM) of the node with one to three substitutions it does not
  carry: a tree state from another lineage (``other``), a hotspot (``hot``), a C>T or G>A
  (``ct``), or a mix.
- ``c_*``: breadth, as HSD lines whose range lists what was observed: a random 50, 10 or 2% of
  positions, HVS-I, HVS-I+II, the coding region, or a chip-like set of 2,500-4,000 positions.
- ``d_*``: BAM by kind, depth and read length: ``clean``; base error 0.5% (``e05``) or 2%
  (``e2``); double-stranded damage starting at 10 or 30% (``dmg10``, ``dmg30``) and the same
  BAM read with ``--damage-filter`` (``df``); depth 0.1 to 5x; reads of 150 or 50 bases.
"""

from __future__ import annotations

from dataclasses import dataclass

A_CELLS = ("a_fasta", "a_vcf", "a_hsd", "a_bam30")
B_CELLS = ("b1_other", "b1_hot", "b1_ct", "b2_mix", "b3_mix", "b3_hot", "b1_ct_bam30")
C_CELLS = ("c_n50", "c_n10", "c_n2", "c_hvs1", "c_hvs12", "c_coding", "c_array")
D_KINDS = ("clean", "e05", "e2", "dmg10", "dmg10df", "dmg30", "dmg30df")
D_DEPTHS = ("0.1", "0.5", "1", "2", "5")
D_READ_LENGTHS = (150, 50)
D_CELLS = tuple(
    f"d_{kind}_{depth}x_{length}"
    for length in D_READ_LENGTHS
    for depth in D_DEPTHS
    for kind in D_KINDS
)
ALL_CELLS = A_CELLS + B_CELLS + C_CELLS + D_CELLS

#: Base error per BAM read base
ERROR_RATES = {"e05": 0.005, "e2": 0.02}
#: Double-stranded terminal deamination: rate at the i-th base from a molecule end
DAMAGE_RATES = {
    "dmg10": tuple(0.10 * 0.7**i for i in range(10)),
    "dmg30": tuple(0.30 * 0.7**i for i in range(10)),
}


@dataclass(frozen=True)
class BamCell:
    kind: str
    depth: float
    read_length: int
    error_rate: float
    damage_rates: tuple[float, ...]
    damage_filter: bool
    #: The cell whose seed writes the BAM: a ``df`` cell reads its damage level's BAM
    seed_cell: str


def bam_cell(cell: str) -> BamCell:
    """The parameters of a ``d_*`` cell."""
    _, kind, depth, length = cell.split("_")
    level = kind.removesuffix("df")
    return BamCell(
        kind=kind,
        depth=float(depth.removesuffix("x")),
        read_length=int(length),
        error_rate=ERROR_RATES.get(kind, 0.0),
        damage_rates=DAMAGE_RATES.get(level, ()),
        damage_filter=kind.endswith("df"),
        seed_cell=cell.replace("df_", "_"),
    )


def input_format(cell: str) -> str:
    """The format a cell's input is written in."""
    if cell in ("a_bam30", "b1_ct_bam30") or cell.startswith("d_"):
        return "bam"
    if cell == "a_fasta":
        return "fasta"
    if cell == "a_hsd" or cell.startswith("c_"):
        return "hsd"
    return "vcf"


def is_bam(cell: str) -> bool:
    return input_format(cell) == "bam"


def group(cell: str) -> str:
    """The row a cell is summed into in the results table (``d`` cells into two: by depth
    and by kind)."""
    if cell.startswith("a_"):
        return "a " + cell[2:]
    if cell.startswith("b"):
        return "b (perturbed)"
    if cell.startswith("c_"):
        return "c " + cell[2:]
    _, kind, depth, _ = cell.split("_")
    return f"d {depth:>4s}"


def groups(cell: str) -> tuple[str, ...]:
    """Every row of the results table a cell counts in."""
    rows = ["ALL", group(cell)]
    if cell.startswith("d_"):
        rows.append("d " + cell.split("_")[1])
    if is_bam(cell):
        rows.append("BAM all")
    return tuple(rows)
