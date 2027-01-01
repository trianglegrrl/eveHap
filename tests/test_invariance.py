"""The output does not change with what should not change it (TASKS.md M5).

A sample's row is the same whatever the order of the samples in its file, the order of the
files on the command line, the names of the files and samples, and how many workers share
the work; and one sample written as FASTA, VCF and HSD gets the same row, but for what a
format cannot carry. Rows are compared by sample identity; only ``input`` (the path as
typed) and ``sample_id`` name the input, and nothing else may differ.

What each format cannot carry, so is not compared across formats:

- VCF: which positions were observed. It lists variants only, so ``coverage_fraction`` is
  null; a FASTA's ``N`` or an HSD range has no VCF spelling short of a gVCF.
- HSD: read depth and base quality (as FASTA); it carries the observed range.
- FASTA: depth and quality; the observed range is its non-``N`` bases.
- The warning a mixed site raises is named per format (owner, 2026-12-07): AMBIGUOUS_BASE
  for an IUPAC code in FASTA and HSD, HETEROPLASMY for a VCF ``0/1``.

``evehap classify`` has no worker option: it classifies its inputs one after another. The
parallelism users have is the pipelines' (Snakemake, Nextflow), one ``classify`` per input
with the rows concatenated, and threads sharing a ``Classifier`` from Python; both are
checked here.

Nodes are drawn with a fixed seed from each tree's resolved haplotypes (indels included);
hand-built samples add a heteroplasmy, a call that backs off, a position not observed (a VCF
``.`` GT) and an ``NA``.
"""

from __future__ import annotations

import json
import random
from collections.abc import Callable, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path

import pytest
from click.testing import CliRunner

from evehap.adapters.hsd import HSDAdapter
from evehap.cli import main
from evehap.core.profile import AlleleProfile
from evehap.run import _load_classifier, _reference_path
from tests.truth.haplotype import Haplotype, all_haplotypes, haplotype
from tests.truth.sample_files import (
    Sample,
    hsd_line,
    write_samples_fasta,
    write_samples_hsd,
    write_samples_vcf,
)
from tests.truth.writers import hsd_tokens

SEED = 20261209
TREES = ("rcrs", "rsrs")
#: Samples per multi-sample file
COUNT = 3
#: Samples classified by threads, and the threads
THREADED_COUNT, WORKERS = 8, 4
#: Samples written in every format; more than COUNT, as the rows hold every alternative's
#: score in full, which a sum taken in another order can change in its last digit
FORMAT_COUNT = 10
#: The control region (1-based, inclusive)
CONTROL_SPANS = ((16024, 16569), (1, 576))

Samples = Sequence[Sample]

WRITERS: dict[str, Callable[[Path, Samples], Path]] = {
    "fasta": write_samples_fasta,
    "hsd": write_samples_hsd,
    "vcf": write_samples_vcf,
}
FORMATS = tuple(sorted(WRITERS))


def _without(hap: Haplotype, position: int) -> Haplotype:
    subs = tuple((pos, alt) for pos, alt in hap.substitutions if pos != position)
    return replace(hap, substitutions=subs)


def _hand_built() -> dict[str, Sample]:
    """Samples that are no node's sequence, in rCRS coordinates (so on either tree): a
    heteroplasmic site (an IUPAC code, a VCF ``0/1``), a call that backs off (B2e without
    6119T, one of its branch's two sites, to B2; J1c without 185A, one of three, backed
    off to J1 until complete input was tested by count, TASKS.md A42), one position not
    observed (an ``N``, a gap in the HSD range,
    a VCF ``.``), and an ``NA`` (one site in 16050-16100 observed)."""
    j1c2 = haplotype("rcrs", "J1c2")
    return {
        "het": Sample("h_het", haplotype("rcrs", "H1"), mixed=((16189, "Y"),)),
        "back_off": Sample("h_back_off", _without(haplotype("rcrs", "B2e"), 6119)),
        "hidden_site": Sample("h_hidden_site", j1c2, hidden=(16069,)),
        "na": Sample("h_na", replace(j1c2, substitutions=((16069, "T"),)), spans=((16050, 16100),)),
    }


#: The call status each hand-built sample gets, on either tree
HAND_BUILT_STATUS = {
    "het": "called",
    "back_off": "resolved_to_ancestor",
    "hidden_site": "called",
    "na": "no_call",
}
#: The hand-built samples each format can carry (a VCF has no observed range)
HAND_BUILT = {
    "fasta": ("het", "back_off", "hidden_site", "na"),
    "hsd": ("het", "back_off", "hidden_site", "na"),
    "vcf": ("het", "back_off", "hidden_site"),
}


def _nodes(tree_type: str, count: int, salt: str = "") -> tuple[str, ...]:
    haps = all_haplotypes(tree_type)
    names = sorted(name for name, hap in haps.items() if hap.is_resolved)
    return tuple(random.Random(f"{SEED}-{tree_type}-{salt}").sample(names, count))


def _samples(tree_type: str, count: int = COUNT, salt: str = "") -> list[Sample]:
    haps = all_haplotypes(tree_type)
    return [Sample(f"s{i}", haps[node]) for i, node in enumerate(_nodes(tree_type, count, salt))]


def _with_hand_built(samples: Samples, fmt: str) -> list[Sample]:
    built = _hand_built()
    return [*samples, *(built[name] for name in HAND_BUILT[fmt])]


def _shuffled(items: Sequence, salt: str) -> list:
    """``items`` in a seeded order other than the one given."""
    rng = random.Random(f"{SEED}-{salt}")
    order = list(items)
    while len(set(items)) > 1 and order == list(items):
        rng.shuffle(order)
    return order


def _run(paths: Sequence[Path], tree_type: str) -> list[dict]:
    args = ["classify", *map(str, paths), "--tree-type", tree_type, "-q"]
    result = CliRunner().invoke(main, [*args, "--output-format", "json"], catch_exceptions=False)
    assert result.exit_code == 0, result.stderr
    rows: list[dict] = json.loads(result.stdout)
    return rows


def _by_sample(rows: Sequence[dict], names: dict[str, str] | None = None) -> dict[str, dict]:
    """Each row by its sample id (taken back through ``names``, given id -> original),
    without ``input``."""
    names = names or {}
    out: dict[str, dict] = {}
    for row in rows:
        sample_id = names.get(row["sample_id"], row["sample_id"])
        assert sample_id not in out, f"sample id {sample_id!r} has two rows"
        out[sample_id] = {**row, "input": None, "sample_id": sample_id}
    return out


def _of(rows: Sequence[dict], path: Path) -> list[dict]:
    return [row for row in rows if row["input"] == str(path)]


class _Missing:
    def __repr__(self) -> str:
        return "<no such field>"


MISSING = _Missing()


def _differences(expected: dict[str, dict], got: dict[str, dict]) -> list[str]:
    """One line per sample and field that differ (a field missing from one row included),
    for a readable failure."""
    assert sorted(expected) == sorted(got)
    return [
        f"{sample_id}.{field}: {expected[sample_id].get(field, MISSING)!r} "
        f"!= {got[sample_id].get(field, MISSING)!r}"
        for sample_id in sorted(expected)
        for field in sorted(expected[sample_id].keys() | got[sample_id].keys())
        if expected[sample_id].get(field, MISSING) != got[sample_id].get(field, MISSING)
    ]


@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("tree_type", TREES)
def test_sample_order_in_a_file_changes_no_row(tmp_path: Path, tree_type: str, fmt: str) -> None:
    """The same samples in another order, in one run: every sample's row is the same."""
    samples = _with_hand_built(_samples(tree_type), fmt)
    first = WRITERS[fmt](tmp_path / f"ordered.{fmt}", samples)
    second = WRITERS[fmt](tmp_path / f"shuffled.{fmt}", _shuffled(samples, "order"))
    rows = _run([first, second], tree_type)
    ordered = _by_sample(_of(rows, first))
    built = _hand_built()
    statuses = {name: ordered[built[name].sample_id]["call_status"] for name in HAND_BUILT[fmt]}
    assert statuses == {name: HAND_BUILT_STATUS[name] for name in HAND_BUILT[fmt]}
    assert _differences(ordered, _by_sample(_of(rows, second))) == []


@pytest.mark.parametrize("fmt", FORMATS)
@pytest.mark.parametrize("tree_type", TREES)
def test_file_and_sample_names_change_no_row(tmp_path: Path, tree_type: str, fmt: str) -> None:
    """The same file under another name, its samples under other ids: only ``input`` and
    ``sample_id`` change."""
    samples = _samples(tree_type)
    renamed = {s.sample_id: f"Other.name_{i}-x{9 - i}" for i, s in enumerate(samples)}
    first = WRITERS[fmt](tmp_path / f"a.{fmt}", samples)
    (tmp_path / "a dir").mkdir()
    second = WRITERS[fmt](
        tmp_path / "a dir" / f"zz copy #2.{fmt}",
        [replace(s, sample_id=renamed[s.sample_id]) for s in samples],
    )
    rows = _run([first, second], tree_type)
    back = {new: old for old, new in renamed.items()}
    assert [row["sample_id"] for row in _of(rows, second)] == list(renamed.values())
    assert _differences(_by_sample(_of(rows, first)), _by_sample(_of(rows, second), back)) == []


def _every_format(directory: Path, tree_type: str) -> list[Path]:
    """One multi-sample file per format, each with its own samples."""
    return [WRITERS[fmt](directory / f"in.{fmt}", _samples(tree_type, salt=fmt)) for fmt in FORMATS]


def _by_input(rows: Sequence[dict]) -> dict[tuple[str, str], dict]:
    return {(row["input"], row["sample_id"]): row for row in rows}


@pytest.mark.parametrize("tree_type", TREES)
def test_input_order_on_the_command_line_changes_no_row(tmp_path: Path, tree_type: str) -> None:
    """The files in another order: the same rows, each file's in file order."""
    paths = _every_format(tmp_path, tree_type)
    rows = _run(paths, tree_type)
    reordered = _shuffled(paths, "inputs")
    again = _run(reordered, tree_type)
    assert [row["input"] for row in again] == [
        str(path) for path in reordered for row in rows if row["input"] == str(path)
    ]
    assert _by_input(again) == _by_input(rows)


@pytest.mark.parametrize("tree_type", TREES)
def test_one_run_per_input_gives_the_rows_of_one_run(tmp_path: Path, tree_type: str) -> None:
    """What a pipeline with a worker per input does: one ``classify`` per file, the rows
    concatenated, gives the rows of one ``classify`` over every file."""
    paths = _every_format(tmp_path, tree_type)
    merged = [row for path in paths for row in _run([path], tree_type)]
    assert merged == _run(paths, tree_type)


@pytest.mark.parametrize("tree_type", TREES)
def test_threads_sharing_a_classifier_give_the_rows_of_one(tmp_path: Path, tree_type: str) -> None:
    """``Classifier.classify`` from several threads at once, as from one. The threads
    start on a fresh classifier, its caches cold, so they build them together; another
    fresh classifier gives the serial rows. A smoke test: a race may not show in one run.
    The deterministic guard is ``_ReadMidway`` in tests/test_core/test_scorer_order.py."""
    path = write_samples_hsd(tmp_path / "s.hsd", _samples(tree_type, THREADED_COUNT, "threads"))
    profiles: list[AlleleProfile] = []
    for sample in HSDAdapter().extract_profiles(str(path)):
        assert sample.profile is not None, sample.error
        profiles.append(sample.profile)
    reference = _reference_path(tree_type)
    shared_classifier = _load_classifier(None, tree_type, reference, "kulczynski", True)
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        shared = [r.to_dict() for r in pool.map(shared_classifier.classify, profiles)]
    classifier = _load_classifier(None, tree_type, reference, "kulczynski", True)
    alone = [classifier.classify(profile).to_dict() for profile in profiles]
    assert shared == alone


#: Fields a VCF cannot carry (see the module docstring)
NOT_IN_VCF = ("coverage_fraction",)
#: A mixed site's warning by format: AMBIGUOUS_BASE for an IUPAC code in FASTA or HSD,
#: HETEROPLASMY for a VCF genotype of two alleles (owner's decision, 2026-12-07)
AS_IN_A_VCF = {"AMBIGUOUS_BASE": "HETEROPLASMY"}


def _as_in_a_vcf(row: dict) -> dict:
    """``row`` without NOT_IN_VCF, its warnings named as a VCF names them."""
    warnings = [AS_IN_A_VCF.get(w, w) for w in row["warnings"]]
    return {**row, **dict.fromkeys(NOT_IN_VCF), "warnings": warnings}


@pytest.mark.parametrize("tree_type", TREES)
def test_one_sample_in_every_format_gets_one_row(tmp_path: Path, tree_type: str) -> None:
    """Each sample written as FASTA, VCF and HSD: the same row in all three, but for
    ``coverage_fraction``, which a VCF does not carry. A heteroplasmy (an IUPAC code, a
    bare VCF ``0/1``) is a mixed site in all three, warned of by each format's name
    (AS_IN_A_VCF)."""
    samples = _with_hand_built(_samples(tree_type, FORMAT_COUNT, "formats"), "vcf")
    paths = {fmt: WRITERS[fmt](tmp_path / f"s.{fmt}", samples) for fmt in FORMATS}
    rows = _run(list(paths.values()), tree_type)
    by_format = {fmt: _by_sample(_of(rows, path)) for fmt, path in paths.items()}
    vcf_free = {
        fmt: {s: _as_in_a_vcf(row) for s, row in by_sample.items()}
        for fmt, by_sample in by_format.items()
    }
    assert _differences(by_format["fasta"], by_format["hsd"]) == []
    assert _differences(vcf_free["fasta"], vcf_free["vcf"]) == []
    assert all(row["coverage_fraction"] is None for row in by_format["vcf"].values())


def _control_region(hap: Haplotype) -> Haplotype:
    """``hap``'s substitutions in CONTROL_SPANS alone."""
    shown = {pos for first, last in CONTROL_SPANS for pos in range(first, last + 1)}
    subs = tuple((pos, alt) for pos, alt in hap.substitutions if pos in shown)
    return replace(hap, substitutions=subs)


@pytest.mark.parametrize("tree_type", TREES)
def test_a_partial_sample_as_fasta_and_hsd_gets_one_row(tmp_path: Path, tree_type: str) -> None:
    """The control region alone, as an HSD range and as a FASTA masked with ``N``, and an
    ``NA`` sample: the same row, coverage included. (A VCF cannot say which positions were
    observed.)"""
    haps = all_haplotypes(tree_type)
    names = sorted(
        name
        for name, hap in haps.items()
        if hap.is_resolved and not hap.deletions and not hap.insertions
    )
    nodes = random.Random(f"{SEED}-{tree_type}-partial").sample(names, COUNT)
    samples = [
        Sample(f"p{i}", _control_region(haps[node]), spans=CONTROL_SPANS)
        for i, node in enumerate(nodes)
    ]
    samples.append(_hand_built()["na"])
    hsd = write_samples_hsd(tmp_path / "p.hsd", samples)
    fasta = write_samples_fasta(tmp_path / "p.fasta", samples)
    rows = _run([fasta, hsd], tree_type)
    assert _differences(_by_sample(_of(rows, fasta)), _by_sample(_of(rows, hsd))) == []


def _shuffled_hsd(path: Path, samples: Samples) -> Path:
    """An HSD file of ``samples`` with each line's polymorphisms in a seeded order."""
    lines = [hsd_line(s, _shuffled(hsd_tokens(s.hap), s.sample_id)) for s in samples]
    path.write_text("\n".join(lines) + "\n")
    return path


def _same_rows_in_any_poly_order(directory: Path, tree_type: str, samples: Samples) -> None:
    ordered = write_samples_hsd(directory / "ordered.hsd", samples)
    shuffled = _shuffled_hsd(directory / "shuffled.hsd", samples)
    rows = _run([ordered, shuffled], tree_type)
    assert _differences(_by_sample(_of(rows, ordered)), _by_sample(_of(rows, shuffled))) == []


#: A node whose alternatives' scores came out a digit apart when its HSD line was read in
#: another order: the sample weight was summed in the order the adapter listed the sites
ORDER_SENSITIVE = ("rcrs", "F1b")


def test_polymorphism_order_on_an_hsd_line_changes_no_score(tmp_path: Path) -> None:
    tree_type, node = ORDER_SENSITIVE
    hap = haplotype(tree_type, node)
    _same_rows_in_any_poly_order(tmp_path, tree_type, [Sample("s0", hap)])


@pytest.mark.parametrize("tree_type", TREES)
def test_polymorphism_order_on_an_hsd_line_changes_no_row(tmp_path: Path, tree_type: str) -> None:
    """An HSD line's polymorphisms in another order: the same row, every alternative's
    score to the last digit included."""
    samples = _samples(tree_type, FORMAT_COUNT, "formats")
    _same_rows_in_any_poly_order(tmp_path, tree_type, samples)
