"""No individual AADR withdrew in a ``.p1`` release appears in the repository (TASKS.md M8).

AADR v66.p1 withdrew the 161 present-day genomes of Jacobs et al. 2019 (and the 27
populations made only of them) that v62.0 and v66.0 held; their data must not be used.
``validation/aadr_withdrawn_v66p1.json`` lists them as SHA-256 hashes only, so the
repository does not name what it guards against. The AADR validation reads v66.p1, and its
selection script refuses any other release and drops a withdrawn row.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import re
import shutil
import subprocess
import sys
from pathlib import Path
from types import ModuleType

import pytest

from validation import aadr_withdrawn
from validation.aadr_withdrawn import (
    PATH_LISTING,
    WithdrawnReleaseError,
    check_release,
    withdrawn_hashes,
    withdrawn_in_repository,
    withdrawn_names_in,
)

ROOT = Path(__file__).resolve().parent.parent
AADR = ROOT / "validation" / "results" / "aadr"
FAKE = "Pop_Example.DG"
FAKE_HASHES = frozenset({hashlib.sha256(FAKE.encode()).hexdigest()})


def tracked_files() -> list[Path]:
    if shutil.which("git") is None or not (ROOT / ".git").exists():
        pytest.skip("not a git checkout")
    listing = subprocess.run(
        ["git", "ls-files", "-z"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    return [ROOT / name for name in listing.split("\0") if name and (ROOT / name).is_file()]


def text_of(path: Path) -> str | None:
    try:
        return path.read_text(encoding="utf-8")
    except (UnicodeDecodeError, OSError):
        return None


def load_select() -> ModuleType:
    spec = importlib.util.spec_from_file_location("aadr_select", AADR / "aadr_select.py")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_the_hash_list_is_complete() -> None:
    assert len(withdrawn_hashes()) == 376


def test_a_listed_name_is_found() -> None:
    assert withdrawn_names_in(f"S1 M {FAKE}\nS2:{FAKE} F x\n", FAKE_HASHES) == {FAKE}


def test_a_listed_name_ending_a_sentence_is_found() -> None:
    assert withdrawn_names_in(f"the sample was {FAKE}.", FAKE_HASHES) == {FAKE}


def test_an_unlisted_name_is_not_found() -> None:
    assert withdrawn_names_in("I32297 LesCloseaux13 H10d", FAKE_HASHES) == set()


def test_a_listed_name_with_a_file_suffix_is_found() -> None:
    assert withdrawn_names_in(f"reads/{FAKE}.bam", FAKE_HASHES) == {FAKE}


def test_a_listed_name_before_an_underscore_suffix_is_found() -> None:
    hashes = frozenset({hashlib.sha256(b"Kx99").hexdigest()})
    assert withdrawn_names_in("reads/Kx99_mt.fa", hashes) == {"Kx99"}


def test_a_listed_name_in_a_tracked_path_is_found(tmp_path: Path) -> None:
    if shutil.which("git") is None:
        pytest.skip("git not available")
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    (tmp_path / f"{FAKE}.bam").write_text("nothing to see\n", encoding="utf-8")
    subprocess.run(["git", "add", "."], cwd=tmp_path, check=True)
    assert withdrawn_in_repository(tmp_path, FAKE_HASHES) == {PATH_LISTING: [FAKE]}


def test_no_tracked_file_or_path_names_a_withdrawn_individual() -> None:
    tracked_files()  # skips outside a git checkout
    assert withdrawn_in_repository(ROOT, withdrawn_hashes()) == {}


def test_the_aadr_validation_read_v66p1() -> None:
    with (AADR / "MANIFEST.tsv").open(encoding="utf-8") as handle:
        files = [row["file"] for row in csv.DictReader(handle, delimiter="\t")]
    assert [Path(f).name for f in files] == ["v66.p1_1240K.aadr.PUB.anno"]


def test_no_tracked_file_points_at_a_release_with_the_withdrawn_genomes() -> None:
    """This file names them to test the refusal; no other file does."""
    path = re.compile(r"v6[26]\.0_1240[kK]")
    found = [
        str(p.relative_to(ROOT))
        for p in tracked_files()
        if p != Path(__file__).resolve() and path.search(text_of(p) or "")
    ]
    assert found == []


@pytest.mark.parametrize(
    "name",
    ["v62.0_1240k_public.anno", "v66.0_1240K.aadr.PUB.anno", "v54.1.p1_1240K_public.anno"],
)
def test_a_release_that_kept_the_withdrawn_genomes_is_refused(name: str) -> None:
    with pytest.raises(WithdrawnReleaseError, match="v66.p1"):
        check_release(Path(name))


@pytest.mark.parametrize("name", ["v66.p1_1240K.aadr.PUB.anno", "v67.p2_1240K.aadr.PUB.anno"])
def test_a_patched_release_from_v66_on_is_accepted(name: str) -> None:
    check_release(Path(name))


def write_anno(path: Path, individuals: list[str]) -> None:
    header = [f"col{i}" for i in range(46)]
    rows = []
    for individual in individuals:
        row = ["" for _ in header]
        row[0], row[2] = f"{individual}.AG", individual
        rows.append(row)
    with path.open("w", encoding="utf-8", newline="") as handle:
        csv.writer(handle, delimiter="\t").writerows([header, *rows])


def test_selection_drops_a_withdrawn_individual(tmp_path: Path) -> None:
    anno = tmp_path / "v66.p1_1240K.aadr.PUB.anno"
    write_anno(anno, ["Kept1", "Pop_Example"])
    hashes = frozenset({hashlib.sha256(b"Pop_Example").hexdigest()})
    rows = load_select().annotation_rows(anno, hashes)
    assert [r[2] for r in rows] == ["Kept1"]


def test_selection_refuses_a_release_with_the_withdrawn_genomes(tmp_path: Path) -> None:
    anno = tmp_path / "v66.0_1240K.aadr.PUB.anno"
    write_anno(anno, ["Kept1"])
    with pytest.raises(WithdrawnReleaseError):
        load_select().annotation_rows(anno, FAKE_HASHES)


def test_selection_uses_the_committed_list_by_default() -> None:
    assert load_select().annotation_rows.__defaults__ == (aadr_withdrawn.withdrawn_hashes(),)


def test_selection_outside_a_checkout_says_it_needs_the_repository(tmp_path: Path) -> None:
    script = tmp_path / "aadr_select.py"
    shutil.copy(AADR / "aadr_select.py", script)
    ran = subprocess.run(
        [sys.executable, "-I", str(script), "a.anno", str(tmp_path), "1", "1"],
        capture_output=True,
        text=True,
    )
    assert ran.returncode == 2
    assert "needs the eveHap repository" in ran.stderr
    assert "Traceback" not in ran.stderr
