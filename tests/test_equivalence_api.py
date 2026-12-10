"""The command line and the Python API give one row (TASKS.md K5).

``ENTRY_POINTS`` holds each public Python path that classifies a file: today the one
docs/python-api.md shows (load the tree with its weights, read the file with an adapter,
``Classifier.classify``). I1 adds ``evehap.classify(path, tree_type=...)``; it goes in
ENTRY_POINTS as one more entry, and every test here runs it.

Each row from Python must equal the ``classify --output-format json`` row of the same sample,
both through JSON, but for the fields the command line adds for its run, ``CLI_ONLY``:
``input`` (the file as given on the command line), ``tree`` and ``provenance`` (what the run
was made with; docs/outputs.md, "Counts and provenance"). A ``Classifier`` knows neither its
file nor its run, so the documented path leaves them null.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from functools import cache
from pathlib import Path

import pysam
import pytest
from click.testing import CliRunner

import evehap
from evehap import Classifier, Phylotree
from evehap.adapters.bam import BAMAdapter
from evehap.adapters.fasta import FASTAAdapter
from evehap.adapters.hsd import HSDAdapter
from evehap.adapters.vcf import VCFAdapter
from evehap.cli import main
from tests.truth.haplotype import haplotype
from tests.truth.sample_files import Sample, write_samples_fasta, write_samples_vcf

TREES = ("rcrs", "rsrs")
FIXTURES = Path(__file__).resolve().parent / "fixtures"
DATA = Path(evehap.__file__).parent / "data"
REFERENCE = DATA / "reference" / "rCRS.fasta"
#: Fields the command line sets for its run, which a Classifier does not know
CLI_ONLY = ("input", "tree", "provenance")
#: Samples written as FASTA and VCF: a call, one that backs off, and a heteroplasmy
SAMPLES = (
    Sample("u5b1", haplotype("rcrs", "U5b1")),
    Sample("j1c2", haplotype("rcrs", "J1c2")),
    Sample("het", haplotype("rcrs", "H1"), mixed=((16189, "Y"),)),
)


@cache
def _classifier(tree_type: str) -> Classifier:
    """The classifier docs/python-api.md builds: the bundled tree with its own weights and
    the bundled rCRS."""
    tree_file = DATA / "phylotree" / f"tree-{tree_type}.xml"
    weights_file = DATA / "phylotree" / f"weights-{tree_type}.txt"
    phylotree = Phylotree.load(str(tree_file), str(weights_file))
    with pysam.FastaFile(str(REFERENCE)) as fasta:
        reference = fasta.fetch(fasta.references[0])
    return Classifier(phylotree, reference=reference, weights_path=str(weights_file))


def _profiles(path: Path) -> list:
    """Each sample's profile, read by the adapter for the file's format."""
    name = path.name
    if name.endswith(".bam"):
        return [BAMAdapter(reference_path=str(REFERENCE)).extract_profile(str(path))]
    if name.endswith(".hsd"):
        return [sample.profile for sample in HSDAdapter().extract_profiles(str(path))]
    adapter: VCFAdapter | FASTAAdapter
    if name.endswith(".vcf"):
        adapter = VCFAdapter(reference_path=str(REFERENCE))
    else:
        adapter = FASTAAdapter(reference_path=str(REFERENCE))
    return [sample.profile for sample in adapter.extract_profiles(str(path))]


def _documented(path: Path, tree_type: str) -> list[dict]:
    """docs/python-api.md's path: an adapter's profiles, classified one by one."""
    classifier = _classifier(tree_type)
    return [classifier.classify(profile).to_dict() for profile in _profiles(path)]


#: Every public Python path that classifies a file, by name; I1's evehap.classify goes here
ENTRY_POINTS: dict[str, Callable[[Path, str], list[dict]]] = {"documented": _documented}


def _inputs(directory: Path) -> dict[str, Path]:
    return {
        "bam": FIXTURES / "ERR1341839.chrM.bam",
        "hsd": FIXTURES / "synthetic_samples.hsd",
        "fasta": write_samples_fasta(directory / "s.fasta", SAMPLES),
        "vcf": write_samples_vcf(directory / "s.vcf", SAMPLES),
    }


def _cli(path: Path, tree_type: str) -> list[dict]:
    args = ["classify", str(path), "--tree-type", tree_type, "-q", "--output-format", "json"]
    result = CliRunner().invoke(main, args, catch_exceptions=False)
    assert result.exit_code == 0, result.stderr
    rows: list[dict] = json.loads(result.stdout)
    return rows


def _without_run(rows: list[dict]) -> list[dict]:
    """``rows`` through JSON (tuples as lists), without CLI_ONLY."""
    as_json = json.loads(json.dumps(rows))
    return [{key: value for key, value in row.items() if key not in CLI_ONLY} for row in as_json]


@pytest.mark.slow
@pytest.mark.parametrize("entry", sorted(ENTRY_POINTS))
@pytest.mark.parametrize("fmt", ["bam", "hsd", "fasta", "vcf"])
@pytest.mark.parametrize("tree_type", TREES)
def test_python_gives_the_rows_of_the_command_line(
    tmp_path: Path, tree_type: str, fmt: str, entry: str
) -> None:
    path = _inputs(tmp_path)[fmt]
    from_python = ENTRY_POINTS[entry](path, tree_type)
    assert _without_run(from_python) == _without_run(_cli(path, tree_type))


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_documented_path_leaves_the_run_fields_null(tmp_path: Path, tree_type: str) -> None:
    """What CLI_ONLY leaves out is not compared because the documented path does not have
    it, not because it differs."""
    (row,) = _documented(FIXTURES / "ERR1341839.chrM.bam", tree_type)
    assert {key: row[key] for key in CLI_ONLY} == dict.fromkeys(CLI_ONLY)
