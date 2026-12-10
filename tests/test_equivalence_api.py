"""The command line and the Python API give one row (TASKS.md K5).

``ENTRY_POINTS`` holds each public Python path that classifies a file, both in
docs/python-api.md: ``evehap.classify(path, tree_type=...)`` (I1), and the lower-level path
(load the tree with its weights, read the file with an adapter, ``Classifier.classify``).

Each row from Python must equal the ``classify --output-format json`` row of the same sample,
both through JSON. ``evehap.classify`` fills every field as the command line does, ``input``,
``tree`` and ``provenance`` included. The lower-level path is exempt from those three,
``CLI_ONLY`` (the file as given, and what the run was made with; docs/outputs.md, "Counts and
provenance"): a ``Classifier`` knows neither its file nor its run, so it leaves them null.
I1's ``tests/test_api.py`` compares the TSV and JSON text of the two; this compares rows on
four formats and both trees.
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


def _lower_level(path: Path, tree_type: str) -> list[dict]:
    """docs/python-api.md's lower-level path: an adapter's profiles, classified one by one."""
    classifier = _classifier(tree_type)
    return [classifier.classify(profile).to_dict() for profile in _profiles(path)]


def _evehap_classify(path: Path, tree_type: str) -> list[dict]:
    """``evehap.classify`` (I1), given the path as the command line is."""
    return [row.to_dict() for row in evehap.classify(str(path), tree_type=tree_type)]


#: Every public Python path that classifies a file, by name
ENTRY_POINTS: dict[str, Callable[[Path, str], list[dict]]] = {
    "evehap.classify": _evehap_classify,
    "lower-level": _lower_level,
}
#: The entry points exempt from CLI_ONLY
WITHOUT_RUN_FIELDS = frozenset({"lower-level"})


@pytest.fixture(scope="module")
def inputs(tmp_path_factory: pytest.TempPathFactory) -> dict[str, Path]:
    """Each format's input, written once for the module."""
    directory = tmp_path_factory.mktemp("inputs")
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


@pytest.fixture(scope="module")
def cli_rows(inputs: dict[str, Path]) -> Callable[[str, str], list[dict]]:
    """The command line's rows of a format's input on a tree, each run once for the module,
    as every entry point is compared with them."""
    made: dict[tuple[str, str], list[dict]] = {}

    def of(tree_type: str, fmt: str) -> list[dict]:
        if (tree_type, fmt) not in made:
            made[tree_type, fmt] = _cli(inputs[fmt], tree_type)
        return made[tree_type, fmt]

    return of


def _comparable(rows: list[dict], entry: str) -> list[dict]:
    """``rows`` through JSON (tuples as lists), without CLI_ONLY if ``entry`` is exempt."""
    as_json: list[dict] = json.loads(json.dumps(rows))
    if entry not in WITHOUT_RUN_FIELDS:
        return as_json
    return [{key: value for key, value in row.items() if key not in CLI_ONLY} for row in as_json]


@pytest.mark.slow
@pytest.mark.parametrize("entry", sorted(ENTRY_POINTS))
@pytest.mark.parametrize("fmt", ["bam", "hsd", "fasta", "vcf"])
@pytest.mark.parametrize("tree_type", TREES)
def test_python_gives_the_rows_of_the_command_line(
    inputs, cli_rows, tree_type: str, fmt: str, entry: str
) -> None:
    from_python = ENTRY_POINTS[entry](inputs[fmt], tree_type)
    assert _comparable(from_python, entry) == _comparable(cli_rows(tree_type, fmt), entry)


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_evehap_classify_fills_the_run_fields_as_the_command_line(cli_rows, tree_type: str) -> None:
    (row,) = _evehap_classify(FIXTURES / "ERR1341839.chrM.bam", tree_type)
    (cli_row,) = cli_rows(tree_type, "bam")
    assert {key: row[key] for key in CLI_ONLY} == {key: cli_row[key] for key in CLI_ONLY}


@pytest.mark.slow
@pytest.mark.parametrize("tree_type", TREES)
def test_the_lower_level_path_leaves_the_run_fields_null(tmp_path: Path, tree_type: str) -> None:
    """What CLI_ONLY leaves out is not compared because the lower-level path does not have
    it, not because it differs."""
    (row,) = _lower_level(FIXTURES / "ERR1341839.chrM.bam", tree_type)
    assert {key: row[key] for key in CLI_ONLY} == dict.fromkeys(CLI_ONLY)
