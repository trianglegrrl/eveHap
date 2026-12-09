"""``python -m validation.run_validation`` runs the installed ``evehap classify``.

It scores each row against an expected haplogroup on the tree the CLI used, and writes one
JSON file recording the eveHap version, the source commit, the tree's and the weights'
sha256, the expected file's sha256 and every command it ran.
"""

import hashlib
import json
import subprocess
from pathlib import Path

import pytest

from evehap import __version__
from evehap.cli import TREE_TYPES
from tests.external_data import EVEHAP_ROOT
from tests.subtrees import write_subtree
from tests.validation_source import IN_GIT_CHECKOUT, PLACEHOLDER_COMMIT, commit_outside_git
from validation import run_validation
from validation.run_validation import main

pytestmark = pytest.mark.usefixtures(commit_outside_git.__name__)

HSD = EVEHAP_ROOT / "tests" / "fixtures" / "synthetic_samples.hsd"
EXTRA_LINE = "Extra01\t1-16569\t?\t73G\t263G\n"


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def hsd(tmp_path: Path) -> Path:
    path = tmp_path / "samples.hsd"
    path.write_text(HSD.read_text() + EXTRA_LINE)
    return path


@pytest.fixture
def expected(tmp_path: Path) -> Path:
    """Calls on the rcrs tree: Africa01, Africa02, Asia01 HV+73; Europe01 R0."""
    path = tmp_path / "expected.tsv"
    path.write_text(
        "SampleID\tHaplogroup\n"
        "Africa01\tHV+73\n"  # exact
        "Africa02\tHV\n"  # the call HV+73 is below HV: descendant
        '"Asia01"\t"HV2"\n'  # the call HV+73 is above HV2: ancestor (quoted, as Haplogrep 3 writes)
        "Europe01\tU\n"  # R0 and U are on different branches of R: other
        "Extra01\tNoSuchNode\n"  # expected not in tree
        "Missing01\tH\n"  # no row for it
    )
    return path


def _run(args: list[str], output: Path) -> dict:
    assert main(args) == 0
    results: dict = json.loads(output.read_text())
    return results


def test_each_row_is_scored_on_the_tree(hsd: Path, expected: Path, tmp_path: Path) -> None:
    output = tmp_path / "results.json"
    results = _run(
        [str(hsd), "--expected", str(expected), "--expected-source", "test", "-o", str(output)],
        output,
    )
    outcomes = {s["sample_id"]: s["outcome"] for s in results["samples"]}
    assert outcomes == {
        "Africa01": "exact",
        "Africa02": "descendant",
        "Asia01": "ancestor",
        "Europe01": "other",
        "Extra01": "expected_not_in_tree",
        "Missing01": "no_call",  # no row: it stays in n as no call
    }
    summary = results["summary"]
    assert summary["n"] == 5
    assert summary["expected_not_in_tree"] == 1
    assert summary["outcomes"]["exact"]["count"] == 1
    assert summary["outcomes"]["no_call"]["count"] == 1
    assert results["expected_without_row"] == ["Missing01"]
    assert results["rows_without_expected"] == []


def test_a_file_that_fails_leaves_its_sample_in_n_as_no_call(hsd: Path, tmp_path: Path) -> None:
    """A file-level failure gives a row with no sample id; its expected sample is no call,
    with the file's error, and is not dropped from n."""
    broken = tmp_path / "Broken01.bam"
    broken.write_bytes(b"not a bam")
    expected = tmp_path / "expected.tsv"
    expected.write_text("SampleID\tHaplogroup\nAfrica01\tHV+73\nBroken01\tH\n")
    output = tmp_path / "results.json"
    args = [str(hsd), str(broken), "--expected", str(expected), "--expected-source", "t"]
    results = _run([*args, "-o", str(output)], output)
    samples = {s["sample_id"]: s for s in results["samples"]}
    assert samples["Broken01"]["outcome"] == "no_call"
    assert samples["Broken01"]["status"] == "error"
    assert "Broken01.bam" in samples["Broken01"]["error"]
    assert results["summary"]["n"] == 2
    assert results["summary"]["outcomes"]["exact"]["count"] == 1
    assert [e["input"] for e in results["file_errors"]] == [str(broken)]


def test_the_results_record_what_was_run(hsd: Path, expected: Path, tmp_path: Path) -> None:
    output = tmp_path / "results.json"
    args = [str(hsd), "--expected", str(expected), "--expected-source", "Haplogrep 3.2.2"]
    results = _run([*args, "-o", str(output), "--tree-type", "rsrs"], output)
    run = results["provenance"]
    head = (
        subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=EVEHAP_ROOT,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
        if IN_GIT_CHECKOUT
        else PLACEHOLDER_COMMIT
    )
    assert run["evehap_version"] == __version__
    assert run["source_commit"] == head
    assert run["tree"] == {
        "path": str(TREE_TYPES["rsrs"]["tree"]),
        "sha256": _sha256(Path(TREE_TYPES["rsrs"]["tree"])),
    }
    assert run["weights"]["sha256"] == _sha256(Path(TREE_TYPES["rsrs"]["weights"]))
    assert run["expected"] == {
        "path": str(expected),
        "sha256": _sha256(expected),
        "source": "Haplogrep 3.2.2",
    }
    assert run["arguments"] == [*args, "-o", str(output), "--tree-type", "rsrs"]
    [command] = run["commands"]
    assert command[1:3] == ["classify", str(hsd)]
    assert "--tree-type" in command
    assert "rsrs" in command


def test_inputs_are_shared_among_workers(tmp_path: Path, expected: Path) -> None:
    lines = HSD.read_text().splitlines(keepends=True)
    first, second = tmp_path / "a.hsd", tmp_path / "b.hsd"
    first.write_text("".join(lines[:3]))
    second.write_text(lines[0] + "".join(lines[3:]))
    output = tmp_path / "results.json"
    results = _run(
        [str(first), str(second), "--expected", str(expected), "--expected-source", "t"]
        + ["-o", str(output), "--workers", "2"],
        output,
    )
    assert len(results["provenance"]["commands"]) == 2
    assert sorted(s["sample_id"] for s in results["samples"] if s["status"] != "no_row") == [
        "Africa01",
        "Africa02",
        "Asia01",
        "Europe01",
    ]


def test_options_after_a_double_dash_go_to_classify(
    hsd: Path, expected: Path, tmp_path: Path
) -> None:
    output = tmp_path / "results.json"
    results = _run(
        [str(hsd), "--expected", str(expected), "--expected-source", "t", "-o", str(output)]
        + ["--", "--sample-id", "Asia01"],
        output,
    )
    assert [s["sample_id"] for s in results["samples"] if s["status"] != "no_row"] == ["Asia01"]
    assert results["provenance"]["commands"][0][-2:] == ["--sample-id", "Asia01"]


@pytest.mark.parametrize("option", ["--tree", "--tree-type", "-o", "--output-format"])
def test_options_the_harness_sets_are_refused_after_the_double_dash(
    hsd: Path, expected: Path, tmp_path: Path, option: str
) -> None:
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t"]
    with pytest.raises(SystemExit) as raised:
        main([*args, "-o", str(tmp_path / "r.json"), "--", option, "x"])
    assert raised.value.code == 2


def test_a_sample_expected_twice_is_refused(hsd: Path, tmp_path: Path) -> None:
    expected = tmp_path / "expected.tsv"
    expected.write_text("SampleID\tHaplogroup\nAfrica01\tH\nAfrica01\tU\n")
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t"]
    with pytest.raises(SystemExit, match="Africa01"):
        main([*args, "-o", str(tmp_path / "r.json")])


def test_a_row_that_failed_is_no_call(tmp_path: Path, expected: Path) -> None:
    broken = tmp_path / "broken.hsd"
    broken.write_text("SampleID\tRange\tHaplogroup\tPolymorphisms\nAfrica01\tnot-a-range\t?\t73G\n")
    output = tmp_path / "results.json"
    results = _run(
        [str(broken), "--expected", str(expected), "--expected-source", "t", "-o", str(output)],
        output,
    )
    [sample] = [s for s in results["samples"] if s["sample_id"] == "Africa01"]
    assert sample["status"] == "error"
    assert sample["outcome"] == "no_call"
    assert sample["error"]


@pytest.mark.parametrize(("tree_type", "root"), [("rcrs", "mt-MRCA"), ("rsrs", "mtMRCA")])
def test_the_results_record_where_the_tree_is_rooted_for_scoring(
    hsd: Path, expected: Path, tmp_path: Path, tree_type: str, root: str
) -> None:
    """The rcrs file is rooted at rCRS; scoring reads ancestry from its mt-MRCA node."""
    output = tmp_path / "results.json"
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t", "-o", str(output)]
    results = _run([*args, "--tree-type", tree_type], output)
    assert results["provenance"]["scoring_root"] == root


def test_a_call_above_the_expected_node_on_the_rcrs_spine_is_an_ancestor(
    hsd: Path, tmp_path: Path
) -> None:
    """R0 is above HV+73 in the phylogeny though the rcrs file, rooted at H2a2a1, puts HV
    above R0: Europe01's call R0 against HV+73 is an ancestor, not another lineage."""
    expected = tmp_path / "expected.tsv"
    expected.write_text("SampleID\tHaplogroup\nEurope01\tHV+73\n")
    output = tmp_path / "results.json"
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t", "-o", str(output)]
    [sample] = _run(args, output)["samples"]
    assert sample["haplogroup"] == "R0"
    assert sample["outcome"] == "ancestor"


def test_a_sample_in_two_rows_is_refused(hsd: Path, expected: Path, tmp_path: Path) -> None:
    """The same file given twice made two rows for each sample, each scored: n doubled."""
    args = [str(hsd), str(hsd), "--expected", str(expected), "--expected-source", "t"]
    with pytest.raises(SystemExit, match="Africa01"):
        main([*args, "-o", str(tmp_path / "r.json")])


def test_the_cli_run_is_the_evehap_the_harness_imports(hsd: Path, expected: Path) -> None:
    """``evehap version`` names the package the CLI runs; it is the harness's own."""
    import evehap

    identity = run_validation.cli_identity(run_validation.cli_command())
    assert identity == {
        "version": evehap.__version__,
        "package": str(Path(evehap.__file__).resolve().parent),
    }


def test_a_cli_that_runs_another_evehap_is_refused(
    hsd: Path, expected: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    other = {"version": "0.0.1", "package": str(tmp_path / "elsewhere" / "evehap")}
    monkeypatch.setattr(run_validation, "cli_identity", lambda command: other)
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t"]
    with pytest.raises(SystemExit, match="another eveHap"):
        main([*args, "-o", str(tmp_path / "r.json")])


def test_the_reference_is_hashed(hsd: Path, expected: Path, tmp_path: Path) -> None:
    output = tmp_path / "results.json"
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t", "-o", str(output)]
    bundled = Path(TREE_TYPES["rcrs"]["reference"])
    assert _run(args, output)["provenance"]["reference"] == {
        "path": str(bundled),
        "sha256": _sha256(bundled),
    }
    copy = tmp_path / "ref.fasta"
    copy.write_bytes(bundled.read_bytes())
    results = _run([*args, "--", f"--reference={copy}"], output)
    assert results["provenance"]["reference"] == {"path": str(copy), "sha256": _sha256(copy)}


def test_an_untracked_file_in_the_package_marks_the_source_changed(tmp_path: Path) -> None:
    """A new module under evehap/ changes what runs though git status --untracked-files=no
    shows nothing."""
    repo = tmp_path / "repo"
    (repo / "evehap").mkdir(parents=True)
    (repo / "evehap" / "__init__.py").write_text("")
    for command in (["init", "-q"], ["add", "."], ["commit", "-q", "-m", "x"]):
        subprocess.run(
            ["git", "-c", "user.name=t", "-c", "user.email=t@t", *command], cwd=repo, check=True
        )
    assert run_validation.source_commit(None, repo)["uncommitted_changes"] is False
    (repo / "evehap" / "new.py").write_text("")
    assert run_validation.source_commit(None, repo)["uncommitted_changes"] is True
    (repo / "notes.txt").write_text("")  # outside evehap/ and validation/: not counted
    (repo / "evehap" / "new.py").unlink()
    assert run_validation.source_commit(None, repo)["uncommitted_changes"] is False


def test_a_classify_that_writes_no_output_stops_with_its_stderr(
    hsd: Path, expected: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An uncaught exception exits 1, which the harness accepts as rows written."""
    fake = tmp_path / "evehap"
    fake.write_text("#!/bin/sh\necho 'Traceback: boom' >&2\nexit 1\n")
    fake.chmod(0o755)
    monkeypatch.setattr(run_validation, "cli_command", lambda: str(fake))
    monkeypatch.setattr(run_validation, "_same_evehap", lambda command: {"package": "p"})
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t"]
    with pytest.raises(SystemExit, match="boom"):
        main([*args, "-o", str(tmp_path / "r.json")])


@pytest.mark.parametrize("option", ["-ox.json", "--output=x.json", "--tree-type=rsrs"])
def test_joined_forms_of_the_harness_options_are_refused(
    hsd: Path, expected: Path, tmp_path: Path, option: str
) -> None:
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t"]
    with pytest.raises(SystemExit) as raised:
        main([*args, "-o", str(tmp_path / "r.json"), "--", option])
    assert raised.value.code == 2


def test_a_tree_given_with_its_root_is_loaded_and_classified_from_it(
    hsd: Path, expected: Path, tmp_path: Path
) -> None:
    """A subtree too thin to infer its root from needs --root, in the harness as in classify."""
    tree = write_subtree("rcrs", "P", tmp_path / "sub.xml")
    output = tmp_path / "results.json"
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t", "-o", str(output)]
    results = _run([*args, "--tree", str(tree), "--root", "rcrs"], output)
    assert results["provenance"]["commands"][0][-2:] == ["--root", "rcrs"]


def test_root_after_the_double_dash_is_refused(hsd: Path, expected: Path, tmp_path: Path) -> None:
    args = [str(hsd), "--expected", str(expected), "--expected-source", "t"]
    with pytest.raises(SystemExit) as raised:
        main([*args, "-o", str(tmp_path / "r.json"), "--", "--root", "rcrs"])
    assert raised.value.code == 2
