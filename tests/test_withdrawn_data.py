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
import json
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


@pytest.mark.parametrize("text", ["Kx99-trimmed.bam", "lib-Kx99.bam", "Kx99(a).bam", "(Kx99)"])
def test_a_listed_name_beside_a_hyphen_or_parenthesis_is_found(text: str) -> None:
    hashes = frozenset({hashlib.sha256(b"Kx99").hexdigest()})
    assert withdrawn_names_in(text, hashes) == {"Kx99"}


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
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["dataset"] == "aadr"]
    assert rows != []
    assert {Path(row["file"]).name.split("_", 1)[0] for row in rows} == {"v66.p1"}


#: A path into a release that holds the withdrawn genomes (v62.0_..., v66.0/, v66.0.anno,
#: v62.0-HO); "v62.0 and v66.0" in prose is not one
RELEASE_PATH = re.compile(r"\bv(62|66)\.0[_/.\-]")


@pytest.mark.parametrize(
    "text",
    ["aadr/v66.0/x.anno", "v62.0_1240k_public.anno", "v66.0.anno", "data/v62.0-HO.geno"],
)
def test_a_path_into_a_release_with_the_withdrawn_genomes_is_found(text: str) -> None:
    assert RELEASE_PATH.search(text) is not None


@pytest.mark.parametrize("text", ["v62.0 and v66.0 hold them.", "xv66.0_y", "v66.p1_1240K"])
def test_prose_and_other_releases_are_not_paths_into_them(text: str) -> None:
    assert RELEASE_PATH.search(text) is None


#: tests/durations.json records every test id, this file's parametrized ones among them
DURATIONS = ROOT / "tests" / "durations.json"
OWN_IDS = f"tests/{Path(__file__).name}::"


def without_own_ids(text: str) -> str:
    """The lines of a durations file but those recording one of this file's tests."""
    return "\n".join(line for line in text.splitlines() if OWN_IDS not in line)


def scanned_text(path: Path) -> str:
    """The text to search; in the durations file, without this file's own test ids."""
    text = text_of(path) or ""
    return without_own_ids(text) if path == DURATIONS else text


def test_this_file_s_own_ids_are_left_out_of_a_durations_file() -> None:
    line = f'"{OWN_IDS}test_x[v66.0/a.anno]": 0.1'
    assert without_own_ids(line) == ""


def test_another_file_s_id_in_a_durations_file_is_kept() -> None:
    line = '"tests/test_other.py::test_x[v66.0/a.anno]": 0.1'
    assert without_own_ids(line) == line


def test_no_tracked_file_points_at_a_release_with_the_withdrawn_genomes() -> None:
    """This file names them to test the refusal; no other file does."""
    found = [
        str(p.relative_to(ROOT))
        for p in tracked_files()
        if p != Path(__file__).resolve() and RELEASE_PATH.search(scanned_text(p))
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
    """``-S`` as well as ``-I``: since maturin builds the package (TASKS.md R11) an editable
    install puts the whole checkout on the path of its venv, where setuptools put the
    package alone, so there ``-I`` no longer keeps the repository out. The script needs
    only the standard library."""
    script = tmp_path / "aadr_select.py"
    shutil.copy(AADR / "aadr_select.py", script)
    ran = subprocess.run(
        [sys.executable, "-I", "-S", str(script), "a.anno", str(tmp_path), "1", "1"],
        capture_output=True,
        text=True,
    )
    assert ran.returncode == 2
    assert "needs the eveHap repository" in ran.stderr
    assert "Traceback" not in ran.stderr


def write_table(path: Path, header: list[str], rows: list[list[str]]) -> Path:
    path.write_text("\n".join("\t".join(r) for r in [header, *rows]) + "\n", encoding="utf-8")
    return path


def synthetic_releases(tmp_path: Path) -> tuple[Path, Path]:
    """An old release with three Jacobs genomes (two make up PopJ), and the patched one."""
    header = ["Genetic ID", "Group ID", "Publication abbreviation"]
    kept = [["K1.AG", "PopM", "OtherNature2020"]]
    jacobs = [
        ["J1.DG", "PopJ", "JacobsCell2019"],
        ["J2.DG", "PopJ", "JacobsCell2019"],
        ["J3.DG", "PopM", "JacobsCell2019"],
    ]
    old = write_table(tmp_path / "old.anno", header, [*kept, *jacobs])
    return old, write_table(tmp_path / "patched.anno", header, kept)


def test_withdrawn_names_of_a_synthetic_release(tmp_path: Path) -> None:
    old, patched = synthetic_releases(tmp_path)
    names = {"J1.DG", "J1", "J2.DG", "J2", "J3.DG", "J3", "PopJ"}
    assert aadr_withdrawn.withdrawn_names(old, patched, expected=3) == (3, 1, names)


def test_withdrawn_names_refuses_an_unexpected_count(tmp_path: Path) -> None:
    old, patched = synthetic_releases(tmp_path)
    with pytest.raises(ValueError, match="161"):
        aadr_withdrawn.withdrawn_names(old, patched)


def test_the_expected_count_is_the_committed_lists() -> None:
    document = json.loads(aadr_withdrawn.LIST_PATH.read_text(encoding="utf-8"))
    assert document["individuals"] == aadr_withdrawn.EXPECTED_INDIVIDUALS


def test_a_later_unpatched_release_is_refused_and_the_message_says_why() -> None:
    with pytest.raises(
        WithdrawnReleaseError, match="a later unpatched release has not been checked"
    ):
        check_release(Path("v67.0_1240K.aadr.PUB.anno"))


def test_selection_without_arguments_prints_its_usage() -> None:
    ran = subprocess.run(
        [sys.executable, "-I", str(AADR / "aadr_select.py")], capture_output=True, text=True
    )
    assert ran.returncode == 2
    assert "usage: python3 -I validation/results/aadr/aadr_select.py ANNO" in ran.stderr
    assert "Traceback" not in ran.stderr
