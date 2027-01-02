"""A sample beside the reference, from files (TASKS.md A36): the same call from a FASTA,
an HSD and a VCF, through ``evehap.classify`` as the command line runs it.

Each file is built here from the bundled rCRS and hand-chosen substitutions that one
unrelated node of the tree carries (2759C: L0a1a1; 5563A with 14106C: L0a1b2; 3555C:
L0d1b2b2a* on the rcrs tree only). The expected call is the tree's: rCRS's own haplogroup,
H2a2a1, with the substitutions as private variants.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import evehap
from evehap.core.roots import rcrs_sequence
from evehap.output.result import HaplogroupResult

FALLBACK = "REFERENCE_HAPLOGROUP_FALLBACK"
SAMPLES: dict[str, tuple[tuple[int, str], ...]] = {
    "one": ((2759, "C"),),
    "two": ((5563, "A"), (14106, "C")),
    "rcrs_tree_only": ((3555, "C"),),
}
FORMATS = ("fasta", "hsd", "vcf")
#: (format, tree) pairs read: every format on the default tree, FASTA on the other two
RUNS = [(fmt, "rcrs") for fmt in FORMATS] + [("fasta", "rcrs17"), ("fasta", "rsrs")]


def _sequence(changes: tuple[tuple[int, str], ...], blank: bool = False) -> str:
    bases = list(rcrs_sequence())
    for position, base in changes:
        assert bases[position - 1] != base
        bases[position - 1] = base
    return "N" * len(bases) if blank else "".join(bases)


def _write(directory: Path, fmt: str) -> Path:
    """The samples, with rCRS itself (FASTA and HSD) and an all-N record (FASTA)."""
    path = directory / f"beside_reference.{fmt}"
    if fmt == "fasta":
        records = {name: _sequence(changes) for name, changes in SAMPLES.items()}
        records |= {"rcrs": _sequence(()), "blank": _sequence((), blank=True)}
        path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records.items()))
    elif fmt == "hsd":
        lines = ["SampleID\tRange\tHaplogroup\tPolymorphisms"]
        for name, changes in {**SAMPLES, "rcrs": ()}.items():
            lines.append("\t".join([name, "1-16569", "?", *(f"{p}{b}" for p, b in changes)]))
        path.write_text("\n".join(lines) + "\n")
    else:
        rcrs = rcrs_sequence()
        names = list(SAMPLES)
        lines = [
            "##fileformat=VCFv4.2",
            "##contig=<ID=MT,length=16569>",
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names),
        ]
        for position, base in sorted({site for changes in SAMPLES.values() for site in changes}):
            calls = ["1" if (position, base) in SAMPLES[name] else "0" for name in names]
            ref = rcrs[position - 1]
            lines.append(f"MT\t{position}\t.\t{ref}\t{base}\t100\tPASS\t.\tGT\t" + "\t".join(calls))
        path.write_text("\n".join(lines) + "\n")
    return path


@pytest.fixture(scope="module")
def rows(tmp_path_factory) -> dict[tuple[str, str], dict[str, HaplogroupResult]]:
    directory = tmp_path_factory.mktemp("beside_reference")
    paths = {fmt: _write(directory, fmt) for fmt in FORMATS}
    return {
        (fmt, tree): {row.sample_id: row for row in evehap.classify(paths[fmt], tree_type=tree)}
        for fmt, tree in RUNS
    }


@pytest.mark.parametrize(("fmt", "tree"), RUNS)
@pytest.mark.parametrize("sample", ["one", "two"])
def test_a_sample_beside_the_reference_is_h2a2a1(rows, fmt, tree, sample):
    assert rows[fmt, tree][sample].haplogroup == "H2a2a1"


@pytest.mark.parametrize("fmt", FORMATS)
def test_rcrs_with_3555c_is_h2a2a1_on_the_rcrs_tree(rows, fmt):
    assert rows[fmt, "rcrs"]["rcrs_tree_only"].haplogroup == "H2a2a1"


@pytest.mark.parametrize(("fmt", "tree"), RUNS)
def test_the_row_is_marked_as_a_fallback(rows, fmt, tree):
    assert FALLBACK in rows[fmt, tree]["two"].warnings


@pytest.mark.parametrize(("fmt", "tree"), RUNS)
def test_the_row_scores_a_half(rows, fmt, tree):
    assert rows[fmt, tree]["two"].confidence == 0.5


@pytest.mark.parametrize("fmt", FORMATS)
def test_the_row_lists_the_private_variants(rows, fmt):
    extra = [str(mutation) for mutation in rows[fmt, "rcrs"]["two"].extra_mutations]
    assert extra == ["5563A", "14106C"]


def test_the_tsv_row_carries_the_warning(rows):
    assert FALLBACK in rows["fasta", "rcrs"]["two"].to_tsv_row()


@pytest.mark.parametrize(("fmt", "tree"), [run for run in RUNS if run[0] != "vcf"])
def test_rcrs_itself_is_an_ordinary_h2a2a1(rows, fmt, tree):
    """Ordinary in its call and score. As a FASTA record it is also told that its coding
    region is the reference's, which an HSD line is not (TASKS.md A41)."""
    row = rows[fmt, tree]["rcrs"]
    noted = ["CODING_REGION_IS_REFERENCE"] if fmt == "fasta" else []
    assert (row.haplogroup, row.confidence, row.warnings) == ("H2a2a1", 1.0, noted)


@pytest.mark.parametrize("tree", ["rcrs", "rcrs17", "rsrs"])
def test_a_record_with_no_base_still_has_no_call(rows, tree):
    assert rows["fasta", tree]["blank"].haplogroup == "NA"
