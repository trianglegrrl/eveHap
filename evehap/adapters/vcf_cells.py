"""The cells of a VCF record that say only "reference", which the fast reader does not
visit (TASKS.md R17).

In a multi-sample VCF nearly every cell is ``0``: the sample does not carry the record's
ALT (99.0% of the 9.9 million cells of the 1000 Genomes phase 3 chrMT file). The reference
reader visits each one (``VCFAdapter._read_state``) to do two things: count the record as
called for the sample, and keep the record's ALTs as refused, so that another record
calling the same ALT disagrees with it (TASKS.md A23, ``_Alts.disputed``). Both follow from
which cells were ``0``, so they are worked out here once a sample when the records are
read (``ReferenceCells.settle``), and only the other cells are visited.

A cell is left unvisited only where nothing else can be read from it: its text is ``0``
(one allele, the reference: not ``0/0``, ``0|0`` or ``.``), in a record whose FORMAT is
``GT`` alone, so that no depth, allele depth or caller's fraction is there to read, and
whose REF is bases, so that the reference call is a call. Every other cell is visited as
before, and so is every cell of any other record, of a gVCF from its first block, and of a
run with a callable-regions BED, where a reference cell is evidence of its own
(``vcf_coverage``). The text is htslib's writing of the record it parsed (``str(record)``),
so it says what pysam says of the genotype: pysam gives no array of a record's genotypes.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import Any, NamedTuple, Protocol

from evehap.adapters.vcf_calls import is_base_allele
from evehap.adapters.vcf_records import AltKey, _alt_note, _Alts
from evehap.adapters.vcf_text import VCF_FIXED_COLUMNS

#: The FORMAT of a record whose reference cells need no visit
PLAIN_FORMAT = "GT"
#: The cell that is not visited: one allele, the reference
REFERENCE_CELL = "0"
#: Where FORMAT is among a record's columns
FORMAT_COLUMN = VCF_FIXED_COLUMNS - 1


class _State(Protocol):
    """What is used here of a sample's state (``evehap.adapters.vcf._SampleState``)."""

    index: int
    error: str | None
    called: int
    alts: _Alts


class PlainRecord(NamedTuple):
    """A record whose reference cells need no visit."""

    #: Each sample's cell as the record writes it, in header order
    cells: list[str]
    #: ``_alt_note`` of each ALT that says anything: its key and the positions it is
    #: written at
    notes: tuple[tuple[AltKey, frozenset[int]], ...]


def plain_cells(record: Any, samples: int) -> PlainRecord | None:
    """``record``'s cells and ALTs if a ``0`` among the cells needs no visit: its FORMAT
    is ``GT`` alone, its REF is bases and its ALTs can be keyed; else None, and every cell
    is visited (where the reference reader fails each sample it cannot key an ALT for)."""
    ref = record.ref
    if ref is None or not is_base_allele(ref):
        return None
    columns = str(record).rstrip("\n").split("\t")
    if len(columns) != VCF_FIXED_COLUMNS + samples or columns[FORMAT_COLUMN] != PLAIN_FORMAT:
        return None
    try:
        notes = [_alt_note(record.pos, ref, alt) for alt in record.alts or ()]
    except Exception:  # noqa: BLE001 - whatever it is, the visit to each cell reports it
        return None
    return PlainRecord(columns[VCF_FIXED_COLUMNS:], tuple(note for note in notes if note[0]))


class ReferenceCells:
    """The reference cells not visited in one pass over the records, and what visiting
    them would have done for each sample."""

    def __init__(self, states: Sequence[Any], samples: int) -> None:
        """
        Args:
            states: The samples of the pass
            samples: How many samples the file has
        """
        self._states: dict[int, _State] = {state.index: state for state in states}
        self._samples = samples
        #: Records whose reference cells were not visited
        self._records = 0
        #: For each ALT of those records, the records it is in (order among the mtDNA
        #: records) and the positions each writes it at
        self._by_alt: dict[AltKey, list[tuple[int, frozenset[int]]]] = {}
        #: For each sample (index in the header), those of the records it was visited at
        self._visited: dict[int, set[int]] = {index: set() for index in self._states}

    def to_visit(self, order: int, record: Any) -> Sequence[Any]:
        """The states of the samples whose cell of ``record`` (``order``: its place among
        the mtDNA records) has to be visited: all of them, unless the record is one whose
        reference cells need no visit (``plain_cells``)."""
        plain = plain_cells(record, self._samples)
        if plain is None:
            return list(self._states.values())
        self._records += 1
        for key, positions in plain.notes:
            self._by_alt.setdefault(key, []).append((order, positions))
        cells = plain.cells
        found = [index for index in self._visited if cells[index] != REFERENCE_CELL]
        for index in found:
            self._visited[index].add(order)
        return [self._states[index] for index in found]

    def settle(self) -> None:
        """Do for each sample what the visits not made would have done: count each such
        record as called, and refuse its ALTs. Only an ALT the sample also calls is
        added to the refused: no other can be disputed (``_Alts.disputed``)."""
        for index, state in self._states.items():
            if state.error is not None:
                continue
            visited = self._visited[index]
            state.called += self._records - len(visited)
            for key in state.alts.called & self._by_alt.keys():
                for order, positions in self._by_alt[key]:
                    if order not in visited:
                        state.alts.add(False, key, positions)
