"""The evidence for DEVIATIONS.md D5, read from committed files: Haplogrep 3.3.2 on the RSRS
tree with its back mutations rewritten in same-letter form
(``validation/results/1kg-phase3/rsrs-same-letter``) agrees with eveHap on 63 of the 139 rsrs
disagreements of the committed run (62 of the 239 before TASKS.md A42 moved 102 calls, 68 of
the 211 of C3, before TASKS.md A34 moved 40),
and on every golden-set row that ``explained.tsv`` puts down to D5."""

from __future__ import annotations

import csv
import json
from functools import cache
from pathlib import Path

from evehap.core.names import lookup_key

ROOT = Path(__file__).resolve().parent.parent
RESULTS = ROOT / "validation" / "results" / "1kg-phase3"
RERUN = RESULTS / "rsrs-same-letter"
EXPLAINED = ROOT / "tests" / "fixtures" / "golden" / "explained.tsv"


def _calls(path: Path) -> dict[str, str]:
    with path.open(encoding="utf-8", newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return {row["SampleID"]: lookup_key(row["Haplogroup"]) for row in rows}


@cache
def _evehap() -> dict[str, str]:
    rows = json.loads((RESULTS / "fasta.rsrs.json").read_text(encoding="utf-8"))["samples"]
    return {row["sample_id"]: row["haplogroup"] for row in rows}


@cache
def _stock() -> dict[str, str]:
    return _calls(RESULTS / "haplogrep3.fasta.rsrs.txt")


@cache
def _same_letter() -> dict[str, str]:
    return _calls(RERUN / "haplogrep3.fasta.rsrs-same-letter.txt")


def test_the_rerun_covers_every_sample() -> None:
    assert sorted(_same_letter()) == sorted(_stock()) == sorted(_evehap())
    assert len(_evehap()) == 2534


def test_the_rerun_agrees_on_63_of_the_139_disagreements() -> None:
    evehap, stock, same = _evehap(), _stock(), _same_letter()
    disagreements = {s for s in evehap if stock[s] != evehap[s]}
    agreements = set(evehap) - disagreements
    assert len(disagreements) == 139
    assert sum(same[s] == evehap[s] for s in disagreements) == 63
    assert sum(same[s] != evehap[s] for s in agreements) == 13


def test_haplogrep3_calls_h3am_only_with_the_bundled_tree() -> None:
    assert sum(call == "H3am" for call in _stock().values()) == 9
    assert sum(call == "H3am" for call in _same_letter().values()) == 0


def test_every_golden_row_put_down_to_d5_agrees_on_the_rewritten_tree() -> None:
    with EXPLAINED.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    d5 = [row for row in rows if row["explained_by"] == "D5"]
    assert d5 and all(row["tree"] == "rsrs" for row in d5)
    assert [r["sample_id"] for r in d5 if _same_letter()[r["sample_id"]] != r["evehap"]] == []


def _not_found() -> dict[str, tuple[int, int]]:
    """Poly -> (calls listing it not found on the bundled tree, on the rewritten one)."""
    with (RERUN / "not-found.rsrs.tsv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))[1:]
    return {poly: (int(stock), int(same)) for poly, stock, same in rows}


def test_the_readme_not_found_counts_are_the_table_s() -> None:
    """README: 182T 2,263 -> 3 and 15301A 1,245 -> 4."""
    readme = (RERUN / "README.md").read_text(encoding="utf-8")
    assert "`182T` is listed as not found for 2,263 calls" in readme
    assert "and 3 on the\nrewritten one; `15301A` for 1,245 and 4" in readme
    not_found = _not_found()
    assert not_found["182T"] == (2263, 3)
    assert not_found["15301A"] == (1245, 4)


def test_the_readme_names_this_test_file() -> None:
    readme = (RERUN / "README.md").read_text(encoding="utf-8")
    assert f"`tests/{Path(__file__).name}`" in readme
