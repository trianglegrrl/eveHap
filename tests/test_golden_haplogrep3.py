"""Golden tests against Haplogrep 3 (TASKS.md M4): a bundled subset of the 1000 Genomes phase 3
chrMT FASTA, classified offline on both bundled trees and compared with Haplogrep 3.3.2's calls
for the same records on the same trees and weights (C3).

This is concordance, not accuracy. Every disagreement must be listed in ``explained.tsv`` with
the eveHap call, and each listed one names the entry of ``DEVIATIONS.md`` that explains it, or
a TASKS.md item. A new disagreement, a listed one whose call changed, and a listed one that now
agrees all fail, in one report that says what to do for each. The floor of exact agreements is
the records less the listed rows, and never below EXACT_FLOOR. The fixture is built by
``scripts/build_golden_set.py``; see ``tests/fixtures/golden/README.md``.

Classifying the 129 records takes about 30 s per tree, so those tests are marked slow.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import re
from collections.abc import Mapping
from functools import cache
from pathlib import Path

import pytest

from evehap.core.names import lookup_key
from tests.truth.cli import classify

ROOT = Path(__file__).resolve().parent.parent
GOLDEN = ROOT / "tests" / "fixtures" / "golden"
FASTA = GOLDEN / "1kg_phase3_chrMT_golden.fasta.gz"
TREES = ("rcrs", "rsrs", "rcrs17")
#: The trees whose Haplogrep 3 calls are a subset of the committed C3 results; rcrs17's were
#: made for this set alone, by Haplogrep 3.3.2 on phylotree-rcrs@17.3 (TASKS.md E6), and are
#: checked against the sha256 MANIFEST.tsv records
C3_TREES = ("rcrs", "rsrs")
#: The public file the records come from, as the C3 validation README records it
SOURCE_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/supporting/MT/"
    "chrMT_sequences_2534.20160505.fasta.gz"
)
SOURCE_SHA256 = "43751e522a83b79de11347669d35a6f9ea52abdb8da17dfc66e4e3614dad3f39"
RECORDS = 129
#: The floor of exact agreements with Haplogrep 3 is RECORDS less the rows of explained.tsv
#: for the tree. This bound, the count at the last change that moved calls (TASKS.md A42:
#: 7, 4 and 5 records that backed off from Haplogrep 3's call for a site against its branch
#: now have it, and 4, 3 and 3 that were held back below a contradicted ancestor; 108, 74
#: and 114 after A34; 110, 70 and 116 when the set was built; one more rsrs record by A44,
#: HG03640), stops that list from growing
#: unseen:
#: a new explained disagreement needs it lowered too. The set is weighted towards
#: disagreements (see the README), so these are not the C3 rates.
EXACT_FLOOR = {"rcrs": 119, "rsrs": 82, "rcrs17": 122}
DEVIATION_ID = re.compile(r"^### (D\d+)\. ", re.MULTILINE)


@cache
def _manifest() -> dict[str, str]:
    lines = (GOLDEN / "MANIFEST.tsv").read_text(encoding="utf-8").splitlines()
    return dict(line.split("\t", 1) for line in lines)


@cache
def _haplogrep(tree: str) -> dict[str, str]:
    with (GOLDEN / f"haplogrep3.{tree}.txt").open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return {row["SampleID"]: lookup_key(row["Haplogroup"]) for row in rows}


def _index_explained(rows: list[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
    """The rows by (tree, sample id); a repeated pair fails."""
    indexed: dict[tuple[str, str], dict[str, str]] = {}
    for row in rows:
        key = (row["tree"], row["sample_id"])
        assert key not in indexed, f"explained.tsv lists {key[0]} {key[1]} twice"
        indexed[key] = row
    return indexed


@cache
def _explained() -> dict[tuple[str, str], dict[str, str]]:
    with (GOLDEN / "explained.tsv").open(encoding="utf-8", newline="") as handle:
        return _index_explained(list(csv.DictReader(handle, delimiter="\t")))


def _record_ids() -> list[str]:
    with gzip.open(FASTA, "rt", encoding="ascii") as handle:
        return [line[1:].strip() for line in handle if line.startswith(">")]


def test_the_fixture_is_the_one_the_manifest_records() -> None:
    manifest = _manifest()
    assert manifest["source_url"] == SOURCE_URL
    assert manifest["source_sha256"] == SOURCE_SHA256
    digest = hashlib.sha256(FASTA.read_bytes()).hexdigest()
    assert manifest[f"{FASTA.name}_sha256"] == digest
    assert int(manifest["records"]) == RECORDS == len(_record_ids())


def test_the_source_is_the_one_c3_validated() -> None:
    readme = ROOT / "validation" / "results" / "1kg-phase3" / "README.md"
    text = readme.read_text(encoding="utf-8")
    assert SOURCE_URL in text and SOURCE_SHA256 in text


@pytest.mark.parametrize("tree", TREES)
def test_every_record_has_a_haplogrep3_call_on_each_tree(tree: str) -> None:
    assert sorted(_haplogrep(tree)) == sorted(_record_ids())


@pytest.mark.parametrize("tree", C3_TREES)
def test_the_haplogrep3_calls_are_the_committed_c3_ones(tree: str) -> None:
    results = ROOT / "validation" / "results" / "1kg-phase3" / f"haplogrep3.fasta.{tree}.txt"
    committed = set(results.read_text(encoding="utf-8").splitlines())
    golden = (GOLDEN / f"haplogrep3.{tree}.txt").read_text(encoding="utf-8").splitlines()
    assert set(golden) <= committed


def test_the_rcrs17_calls_are_the_ones_the_manifest_records() -> None:
    path = GOLDEN / "haplogrep3.rcrs17.txt"
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert _manifest()["haplogrep3.rcrs17.txt_sha256"] == digest


def test_every_explanation_names_a_deviation_or_a_task() -> None:
    deviations = set(DEVIATION_ID.findall((ROOT / "DEVIATIONS.md").read_text(encoding="utf-8")))
    tasks = (ROOT / "TASKS.md").read_text(encoding="utf-8")
    for (tree, sample), row in _explained().items():
        assert row["haplogrep3"] == _haplogrep(tree)[sample], (tree, sample)
        reason = row["explained_by"]
        if reason.startswith("D"):
            assert reason in deviations, (tree, sample, reason)
        else:
            assert re.fullmatch(r"TASKS [A-Z]\d+", reason), (tree, sample, reason)
            assert f"**{reason.split()[1]}**" in tasks, (tree, sample, reason)


def _listed(tree: str) -> dict[str, dict[str, str]]:
    return {sample: row for (t, sample), row in _explained().items() if t == tree}


def _floor(tree: str) -> int:
    return RECORDS - len(_listed(tree))


@pytest.mark.parametrize("tree", TREES)
def test_the_explained_list_has_not_grown_past_the_floor(tree: str) -> None:
    assert _floor(tree) >= EXACT_FLOOR[tree], (
        f"explained.tsv lists {len(_listed(tree))} {tree} disagreements, more than the "
        f"{RECORDS - EXACT_FLOOR[tree]} that EXACT_FLOOR allows; if each new one is explained, "
        f"set EXACT_FLOOR[{tree!r}] to {_floor(tree)}"
    )


def _mismatch_report(
    tree: str,
    calls: dict[str, str],
    expected: dict[str, str],
    listed: Mapping[str, Mapping[str, str]],
) -> str:
    """Every way ``calls`` departs from ``expected`` and the explained list, with what to do;
    empty when there is none."""
    new, changed, agree = [], [], []
    for sample, call in sorted(calls.items()):
        row = listed.get(sample)
        if call == expected[sample]:
            if row is not None:
                agree.append(f"{sample}: now agrees ({call})")
        elif row is None:
            new.append(f"{sample}: Haplogrep 3 {expected[sample]}, eveHap {call}")
        elif row["evehap"] != call:
            changed.append(f"{sample}: listed eveHap {row['evehap']}, now {call}")
    parts = [
        (
            new,
            "new disagreements: fix the bug, or explain each in DEVIATIONS.md and add it "
            "to explained.tsv (and lower EXACT_FLOOR)",
        ),
        (
            changed,
            "explained disagreements whose eveHap call changed: check the new call, "
            "then update its explained.tsv row",
        ),
        (agree, "listed disagreements that now agree: take them off explained.tsv"),
    ]
    return "\n".join(
        f"{tree}: {action}:\n  " + "\n  ".join(lines) for lines, action in parts if lines
    )


@pytest.mark.slow
@pytest.mark.parametrize("tree", TREES)
def test_calls_agree_with_haplogrep3_or_are_explained(tree: str) -> None:
    run = classify([FASTA], tree)
    assert run.exit_code == 0, run.stderr
    calls = {row.sample_id: row.haplogroup for row in run.rows}
    expected = _haplogrep(tree)
    assert sorted(calls) == sorted(expected)
    report = _mismatch_report(tree, calls, expected, _listed(tree))
    assert report == "", report
    exact = sum(calls[s] == expected[s] for s in calls)
    assert exact >= max(_floor(tree), EXACT_FLOOR[tree])


def test_every_listed_sample_is_in_the_set() -> None:
    stale = sorted(key for key in _explained() if key[1] not in set(_record_ids()))
    assert stale == [], f"stale explained.tsv rows (sample not in the golden set): {stale}"


def test_one_failure_reports_every_kind_of_mismatch_with_its_action() -> None:
    expected = {"a": "H1", "b": "H2", "c": "H3", "d": "H4"}
    calls = {"a": "H", "b": "H", "c": "H3", "d": "H4"}
    listed = {"b": {"evehap": "H2a"}, "c": {"evehap": "H"}}
    report = _mismatch_report("rcrs", calls, expected, listed)
    assert "a: Haplogrep 3 H1, eveHap H" in report
    assert "b: listed eveHap H2a, now H" in report
    assert "c: now agrees (H3)" in report
    assert report.count("explained.tsv") >= 3


def test_no_mismatch_gives_no_report() -> None:
    expected = {"a": "H1", "b": "H2"}
    assert _mismatch_report("rcrs", {"a": "H1", "b": "H"}, expected, {"b": {"evehap": "H"}}) == ""


def test_a_repeated_explained_row_is_refused() -> None:
    rows = [{"tree": "rcrs", "sample_id": "a"}, {"tree": "rcrs", "sample_id": "a"}]
    with pytest.raises(AssertionError, match="explained.tsv lists rcrs a twice"):
        _index_explained(rows)
    assert set(_index_explained(rows[:1])) == {("rcrs", "a")}
