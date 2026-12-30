"""The GitHub workflows are checked as far as they can be without running them
(TASKS.md L6, L7): every action pinned by commit SHA, read-only default permissions,
no user input pasted into a shell script, and the release workflow's order of work.
``actionlint`` covers the rest and is run by hand (it is not a Python dependency)."""

from __future__ import annotations

import hashlib
import re
import shutil
import subprocess
import tomllib
from pathlib import Path
from typing import Any

import pytest

yaml = pytest.importorskip("yaml")

ROOT = Path(__file__).resolve().parent.parent
WORKFLOWS = ROOT / ".github" / "workflows"
LINTERS = ("ruff check", "black --check", "mypy")
needs_git = pytest.mark.skipif(
    not (ROOT / ".git").exists() or shutil.which("git") is None,
    reason="needs a git checkout and git",
)
PINNED = re.compile(r"^[\w.-]+/[\w./-]+@[0-9a-f]{40}$")
#: GitHub event inputs a user types, which must not be pasted into a ``run`` script
UNTRUSTED = re.compile(
    r"\$\{\{\s*(github\.event\.(inputs|pull_request|head_commit|issue)|inputs)\b"
)

pytestmark = pytest.mark.skipif(
    not WORKFLOWS.is_dir(), reason="workflows exist in a source tree only"
)


def _load(name: str) -> dict[Any, Any]:
    """A workflow; YAML reads its key ``on`` as True, so not every key is a string."""
    workflow: dict[Any, Any] = yaml.safe_load((WORKFLOWS / name).read_text(encoding="utf-8"))
    return workflow


def _steps(workflow: dict[str, Any]) -> list[dict[str, Any]]:
    return [step for job in workflow["jobs"].values() for step in job["steps"]]


#: validation.yml is left out: branch valid14 deletes it
CHECKED = (
    sorted(p.name for p in WORKFLOWS.glob("*.yml") if p.name != "validation.yml")
    if WORKFLOWS.is_dir()
    else []
)


@pytest.fixture(params=CHECKED)
def workflow(request: pytest.FixtureRequest) -> dict[str, Any]:
    return _load(request.param)


def test_every_action_is_pinned_by_commit_sha(workflow: dict[str, Any]) -> None:
    for step in _steps(workflow):
        if "uses" in step:
            assert PINNED.match(step["uses"]), step["uses"]


def test_the_default_token_is_read_only(workflow: dict[str, Any]) -> None:
    assert workflow["permissions"] == {"contents": "read"}


def test_no_user_input_is_pasted_into_a_shell_script(workflow: dict[str, Any]) -> None:
    for step in _steps(workflow):
        assert UNTRUSTED.search(step.get("run", "")) is None, step.get("name")


def test_the_lint_job_installs_the_package_so_mypy_sees_its_dependencies() -> None:
    for name in ("ci.yml", "release.yml"):
        lint = _load(name)["jobs"]["lint"]
        install = " ".join(step.get("run", "") for step in lint["steps"])
        assert re.search(r"pip install [^\n]*-e \"?\.", install), name


def test_the_lint_job_installs_the_test_dependencies_so_mypy_reads_tests_as_they_run() -> None:
    """mypy checks tests/ (K9): without pytest installed it reads pytest as Any, so
    pytest.skip() no longer ends a branch and four tests' narrowing fails in CI alone."""
    for name in ("ci.yml", "release.yml"):
        lint = _load(name)["jobs"]["lint"]
        install = " ".join(step.get("run", "") for step in lint["steps"])
        assert 'pip install -c .github/tool-versions.txt -e ".[dev]"' in install, name


def _lint_commands(name: str) -> dict[str, str]:
    """The lint job's ruff, black and mypy command lines, by tool."""
    commands = {}
    for step in _load(name)["jobs"]["lint"]["steps"]:
        for line in step.get("run", "").splitlines():
            for tool in LINTERS:
                if line == tool or line.startswith(tool + " "):
                    commands[tool] = line
    return commands


def _tracked_python() -> list[str]:
    out = subprocess.run(
        ["git", "ls-files", "*.py"], cwd=ROOT, capture_output=True, text=True, check=True
    ).stdout
    return out.splitlines()


def _lint_paths(tool: str) -> list[str]:
    return _lint_commands("ci.yml")[tool].split()[len(tool.split()) :]


def _pyproject_tool(name: str) -> dict[str, Any]:
    table: dict[str, Any] = tomllib.loads((ROOT / "pyproject.toml").read_text())["tool"][name]
    return table


def _outside(files: list[str], paths: list[str]) -> list[str]:
    roots = [path.rstrip("/") for path in paths]
    return [f for f in files if not any(f == r or f.startswith(r + "/") for r in roots)]


def test_ci_and_release_lint_with_the_same_commands() -> None:
    """TASKS.md K6: one lint, stated the same way in both workflows."""
    assert _lint_commands("ci.yml") == _lint_commands("release.yml")


@pytest.mark.parametrize("tool", ["ruff check", "black --check"])
def test_the_lint_job_runs_each_linter(tool: str) -> None:
    assert tool in _lint_commands("ci.yml")


@needs_git
@pytest.mark.parametrize("tool", ["ruff check", "black --check"])
def test_every_tracked_python_file_is_linted(tool: str) -> None:
    """A new directory of Python cannot escape the linters (TASKS.md K6)."""
    assert _outside(_tracked_python(), _lint_paths(tool)) == []


@pytest.mark.parametrize("tool", ["ruff check", "black --check"])
def test_the_linters_are_given_paths_and_no_flags(tool: str) -> None:
    """A flag such as --exclude among the paths could drop files unseen (TASKS.md K6)."""
    assert [p for p in _lint_paths(tool) if p.startswith("-")] == []


@pytest.mark.parametrize(
    ("tool", "key"),
    [
        ("ruff", "exclude"),
        ("ruff", "extend-exclude"),
        ("black", "exclude"),
        ("black", "extend-exclude"),
        ("black", "force-exclude"),
        ("mypy", "exclude"),
    ],
)
def test_pyproject_excludes_no_files_from_a_linter(tool: str, key: str) -> None:
    """The paths CI names are all that decide what is linted (TASKS.md K6)."""
    assert key not in _pyproject_tool(tool)


def test_the_lint_job_runs_mypy_with_the_settings_in_pyproject() -> None:
    """The paths and options live in pyproject.toml's [tool.mypy] (TASKS.md K6)."""
    assert _lint_commands("ci.yml").get("mypy") == "mypy"


@needs_git
def test_every_tracked_python_file_is_type_checked() -> None:
    """The tests too, since TASKS.md K9."""
    assert _outside(_tracked_python(), _pyproject_tool("mypy")["files"]) == []


def test_agents_md_gives_the_lint_commands_ci_runs() -> None:
    agents = (ROOT / "AGENTS.md").read_text(encoding="utf-8").splitlines()
    for command in _lint_commands("ci.yml").values():
        assert command in agents, command


def _declared_pythons() -> set[str]:
    project = (WORKFLOWS.parent.parent / "pyproject.toml").read_text(encoding="utf-8")
    return set(re.findall(r"Programming Language :: Python :: (3\.\d+)", project))


def test_ci_runs_nothing_on_macos() -> None:
    """macOS is tested for a release only (owner's ruling, 2026-12-29)."""
    assert "macos" not in (WORKFLOWS / "ci.yml").read_text(encoding="utf-8").lower()


def test_release_tests_on_macos() -> None:
    assert "macos" in str(_load("release.yml")["jobs"]["macos"]["runs-on"]).lower()


def test_release_macos_job_runs_on_the_owners_runner() -> None:
    """GitHub's macOS queue cancelled jobs unrun (TASKS.md K10)."""
    assert "self-hosted" in _load("release.yml")["jobs"]["macos"]["runs-on"]


def test_release_macos_job_does_not_use_setup_python() -> None:
    """On a self-hosted Mac it installs with sudo outside the runner's folder."""
    steps = _load("release.yml")["jobs"]["macos"]["steps"]
    assert [s["uses"] for s in steps if "setup-python" in s.get("uses", "")] == []


def test_release_macos_job_uses_only_pythons_uv_manages() -> None:
    env = _load("release.yml")["jobs"]["macos"]["env"]
    assert env["UV_PYTHON_PREFERENCE"] == "only-managed"


def _runs_on(job: dict[str, object]) -> str:
    return str(job.get("runs-on", "")).lower()


def test_no_other_job_in_any_workflow_runs_on_a_mac_or_the_owners_runner() -> None:
    others = [
        (path.name, name)
        for path in sorted(WORKFLOWS.glob("*.y*ml"))
        for name, job in _load(path.name)["jobs"].items()
        if (path.name, name) != ("release.yml", "macos")
        and ("macos" in _runs_on(job) or "self-hosted" in _runs_on(job))
    ]
    assert others == []


def test_release_runs_for_a_version_tag_or_by_hand_only() -> None:
    workflow = _load("release.yml")
    triggers = workflow.get("on", workflow.get(True))
    assert triggers == {"push": {"tags": ["v*"]}, "workflow_dispatch": None}


def test_release_tests_macos_on_every_declared_python_version() -> None:
    matrix = _load("release.yml")["jobs"]["macos"]["strategy"]["matrix"]
    assert set(matrix["python-version"]) == _declared_pythons()


def test_release_macos_reports_every_version() -> None:
    assert _load("release.yml")["jobs"]["macos"]["strategy"]["fail-fast"] is False


def test_release_is_not_built_unless_macos_passes() -> None:
    assert "macos" in _load("release.yml")["jobs"]["build"]["needs"]


def test_release_never_runs_for_a_pull_request() -> None:
    """The macOS job never runs for one. This does not by itself keep a fork off a
    self-hosted runner: that is the repository's fork-approval setting."""
    workflow = _load("release.yml")
    triggers = workflow.get("on", workflow.get(True)) or {}
    assert "pull_request" not in triggers


def test_ci_and_release_test_every_declared_python_version() -> None:
    project = (WORKFLOWS.parent.parent / "pyproject.toml").read_text(encoding="utf-8")
    declared = set(re.findall(r"Programming Language :: Python :: (3\.\d+)", project))
    for name in ("ci.yml", "release.yml"):
        matrix = _load(name)["jobs"]["test"]["strategy"]["matrix"]
        assert set(matrix["python-version"]) == declared, name


def _script(job: dict[str, Any]) -> str:
    return " ".join(step.get("run", "") for step in job["steps"])


def test_ci_and_release_run_the_suite_on_every_core() -> None:
    """Run serially the suite takes over 45 minutes on a GitHub runner; whole, in
    parallel, 17 to 52 minutes (TASKS.md K8)."""
    for name in ("ci.yml", "release.yml"):
        for job in ("test", "suite"):
            assert re.search(r"pytest [^\n]*-n auto", _script(_load(name)["jobs"][job])), name


def test_every_python_version_runs_the_tests_that_are_not_slow() -> None:
    for name in ("ci.yml", "release.yml"):
        assert re.search(r'-m "[^"]*not slow"', _script(_load(name)["jobs"]["test"])), name


#: CI's suite shards (TASKS.md L16): with the 5 test jobs and lint, pipelines and
#: installed, 18 jobs, within the 20 a free account runs at once
SHARDS = 10


def test_the_whole_suite_runs_in_shards_one_job_each() -> None:
    """Every shard of --shards N runs, each as its own job (tests/shards.py)."""
    for name in ("ci.yml", "release.yml"):
        workflow = _load(name)
        suite = workflow["jobs"]["suite"]
        script = _script(suite)
        assert f"--shards {SHARDS} --shard ${{{{ matrix.shard }}}}" in script, name
        assert suite["strategy"]["matrix"]["shard"] == list(range(1, SHARDS + 1)), name
        assert "--splits" not in script, name
        assert '-m "' not in script.replace('-m "not integration and not simulation"', ""), name
        needs = workflow["jobs"]["build"]["needs"]
        assert "suite" in needs, name
        assert "test" in needs, name


def test_every_job_has_a_timeout(workflow: dict[str, Any]) -> None:
    for name, job in workflow["jobs"].items():
        assert "timeout-minutes" in job, name


# --- TASKS.md L7: the release workflow ---


def _release_step(job: str, starts: str) -> dict[str, Any]:
    steps = _load("release.yml")["jobs"][job]["steps"]
    return next(step for step in steps if step.get("name", "").startswith(starts))


def test_release_builds_the_tag_and_publishes_only_from_a_tag_push() -> None:
    release = _load("release.yml")
    assert release[True]["push"]["tags"] == ["v*"]  # YAML reads the key `on` as True
    publish = release["jobs"]["publish"]
    assert "refs/tags/v" in publish["if"]
    assert "github.event_name == 'push'" in publish["if"]
    assert "build" in publish["needs"]


#: The release jobs that upload, each by trusted publishing to its own index
PUBLISHING_JOBS = ("publish", "publish-testpypi")
TESTPYPI_UPLOAD = "https://test.pypi.org/legacy/"


def test_release_publishes_by_trusted_publishing_with_no_token() -> None:
    release = _load("release.yml")
    publish = release["jobs"]["publish"]
    assert publish["permissions"] == {"id-token": "write"}
    assert publish["environment"]["name"] == "pypi"
    for name, job in release["jobs"].items():
        if name not in PUBLISHING_JOBS:
            assert "id-token" not in job.get("permissions", {}), name
    text = (WORKFLOWS / "release.yml").read_text()
    assert "PYPI_API_TOKEN" not in text
    assert "password:" not in text


def test_only_a_final_tag_publishes_to_pypi() -> None:
    publish = _load("release.yml")["jobs"]["publish"]
    assert "needs.build.outputs.final == 'true'" in publish["if"]


def test_a_pre_release_tag_publishes_to_testpypi_alone() -> None:
    """A pre- or dev-release tag (v1.4.0rc1) is a test release: TestPyPI, never PyPI."""
    job = _load("release.yml")["jobs"]["publish-testpypi"]
    assert "github.event_name == 'push'" in job["if"]
    assert "refs/tags/v" in job["if"]
    assert "needs.build.outputs.final == 'false'" in job["if"]
    assert "build" in job["needs"]


def test_testpypi_is_published_by_trusted_publishing_from_its_own_environment() -> None:
    jobs = _load("release.yml")["jobs"]
    job = jobs["publish-testpypi"]
    assert job["permissions"] == {"id-token": "write"}
    assert job["environment"]["name"] == "testpypi"
    upload = next(step for step in job["steps"] if "gh-action-pypi-publish" in step.get("uses", ""))
    assert upload["with"]["repository-url"] == TESTPYPI_UPLOAD


def test_testpypi_and_pypi_upload_with_the_same_pinned_action() -> None:
    jobs = _load("release.yml")["jobs"]

    def action(job: str) -> str:
        steps = jobs[job]["steps"]
        return str(next(s["uses"] for s in steps if "gh-action-pypi-publish" in s.get("uses", "")))

    assert action("publish-testpypi") == action("publish")


def test_pypi_uploads_to_its_default_index() -> None:
    steps = _load("release.yml")["jobs"]["publish"]["steps"]
    upload = next(s for s in steps if "gh-action-pypi-publish" in s.get("uses", ""))
    assert "repository-url" not in upload.get("with", {})


def test_the_testpypi_release_is_installed_back_and_run() -> None:
    """What TestPyPI serves is what users would get: install it in a new venv, from TestPyPI
    with the dependencies from PyPI, and run it."""
    job = _load("release.yml")["jobs"]["check-testpypi"]
    assert "publish-testpypi" in job["needs"]
    assert "id-token" not in job.get("permissions", {})
    script = _script(job)
    assert "--index-url https://test.pypi.org/simple/" in script
    assert '"evehap==$version"' in script
    assert "-m venv" in script
    assert "evehap --version" in script


def test_no_dependency_is_taken_from_testpypi() -> None:
    """Anyone may upload any name to TestPyPI: only eveHap's own wheel comes from it, with
    --no-deps, and the dependencies come from PyPI alone."""
    script = _script(_load("release.yml")["jobs"]["check-testpypi"])
    fetch = next(line for line in script.splitlines() if "pip download" in line)
    assert "--no-deps" in fetch
    assert "--extra-index-url" not in script


def test_the_testpypi_check_installs_the_version_the_tag_names() -> None:
    script = _script(_load("release.yml")["jobs"]["check-testpypi"])
    assert 'version="${TAG#v}"' in script


def test_only_a_final_tag_must_be_on_main() -> None:
    """A test release may come from a work branch; a final release comes from main."""
    step = _release_step("build", "The tag is on main")
    assert "steps.release.outputs.final == 'true'" in step["if"]


def test_the_build_knows_whether_a_tag_is_final_before_it_checks_main() -> None:
    names = [s.get("name", "") for s in _load("release.yml")["jobs"]["build"]["steps"]]
    final = names.index("Is the tag a final release")
    on_main = names.index("The tag is on main")
    assert final < on_main


def test_release_checks_the_tag_against_the_wheel_the_package_and_the_citation() -> None:
    script = _release_step("build", "The tag is the package's version")["run"]
    for source in ("evehap.__version__", "importlib.metadata", "CITATION.cff"):
        assert source in script, source
    assert "exit 1" in script


#: What a run of tests/installed needs: the wheel's own venv, its package read-only,
#: the test file copied out of the checkout, and pytest rooted there with no config
INSTALLED_RUN = (
    "chmod -R a-w",
    "cp tests/installed/test_installed.py",
    "ERR1341839.chrM.bam.bai",
    '--rootdir "$dir" -c /dev/null "$dir"',
)


def _assert_runs_tests_installed(script: str) -> None:
    for part in INSTALLED_RUN:
        assert part in script, part
    # pytest at the version .github/tool-versions.txt pins
    assert re.search(
        r"pip\"? install -q -c \.github/tool-versions\.txt \\?\s*\S*dist/\*\.whl pytest", script
    )
    # python -I: neither the current directory nor PYTHONPATH is on the import path
    assert re.search(r'python"? -I -m pytest', script)
    assert re.search(r"cd \"\$dir\"\n", script)  # outside the checkout before pytest starts


def test_ci_tests_the_installed_wheel_from_outside_the_checkout() -> None:
    """TASKS.md K3: a job builds the wheel, installs it in a new venv, makes it read-only
    and runs tests/installed from a directory outside the checkout; the build waits on it."""
    workflow = _load("ci.yml")
    script = _script(workflow["jobs"]["installed"])
    # the sdist, then the wheel from it, as release.yml builds them
    assert re.search(r"python -m build --outdir", script)
    assert "-m venv" in script
    assert "pip install -e" not in script
    _assert_runs_tests_installed(script)
    assert "installed" in workflow["jobs"]["build"]["needs"]


def test_release_tests_the_installed_wheel_from_outside_the_checkout() -> None:
    script = _release_step("build", "The installed wheel passes tests/installed")["run"]
    _assert_runs_tests_installed(script)


def test_the_normal_run_leaves_tests_installed_out() -> None:
    """tests/installed imports eveHap from site-packages; from the checkout it would fail."""
    ini = (WORKFLOWS.parent.parent / "pytest.ini").read_text(encoding="utf-8")
    assert "--ignore=tests/installed" in ini


def test_release_refuses_a_tag_that_is_not_on_main(tmp_path: Path) -> None:
    """Run the workflow's own step against a throwaway origin: a tag on main passes, a
    tag on a side branch fails."""
    import os
    import subprocess

    script = _release_step("build", "The tag is on main")["run"]

    def git(cwd: Path, *args: str) -> str:
        env = {**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@example.com"}
        env |= {"GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@example.com"}
        done = subprocess.run(
            ["git", *args], cwd=cwd, env=env, capture_output=True, text=True, check=True
        )
        return done.stdout.strip()

    origin = tmp_path / "origin"
    origin.mkdir()
    git(origin, "init", "-q", "-b", "main")
    git(origin, "commit", "-q", "--allow-empty", "-m", "on main")
    git(origin, "checkout", "-q", "-b", "side")
    git(origin, "commit", "-q", "--allow-empty", "-m", "only on side")
    side = git(origin, "rev-parse", "HEAD")
    git(origin, "checkout", "-q", "main")
    main = git(origin, "rev-parse", "HEAD")
    work = tmp_path / "work"
    git(tmp_path, "clone", "-q", str(origin), str(work))

    def run(sha: str) -> subprocess.CompletedProcess:
        env = {**os.environ, "GITHUB_SHA": sha, "GITHUB_REF_NAME": "v9"}
        return subprocess.run(
            ["bash", "-e", "-c", script], cwd=work, env=env, capture_output=True, text=True
        )

    assert run(main).returncode == 0
    refused = run(side)
    assert refused.returncode == 1
    assert "is not on main" in refused.stdout


def test_release_compares_citation_with_the_version_on_every_run(tmp_path: Path) -> None:
    import subprocess

    step = _release_step("build", "CITATION.cff is the package's version")
    assert "if" not in step  # not only on tag refs: a dry run must catch it
    (tmp_path / "evehap").mkdir()

    def run(package: str, citation: str) -> subprocess.CompletedProcess:
        (tmp_path / "evehap" / "__init__.py").write_text(f'"""x"""\n\n__version__ = "{package}"\n')
        (tmp_path / "CITATION.cff").write_text(f'cff-version: 1.2.0\nversion: "{citation}"\n')
        return subprocess.run(
            ["bash", "-e", "-c", step["run"]], cwd=tmp_path, capture_output=True, text=True
        )

    assert run("1.0.0.dev0", "1.0.0.dev0").returncode == 0
    stale = run("1.0.0", "1.0.0.dev0")
    assert stale.returncode == 1
    assert "CITATION.cff says" in stale.stdout


def test_the_pytest_that_runs_tests_installed_is_pinned() -> None:
    pins = (WORKFLOWS.parent / "tool-versions.txt").read_text(encoding="utf-8")
    assert re.search(r"^pytest==\d+\.\d+\.\d+$", pins, re.MULTILINE)


def _pipelines_script() -> str:
    """Every shell line the CI pipelines job runs, joined."""
    steps = _load("ci.yml")["jobs"]["pipelines"]["steps"]
    return "\n".join(step.get("run", "") for step in steps)


@pytest.mark.parametrize(
    "run",
    [r"nextflow\" run .*\\\n.*--damage_filter true", r"snakemake .*damage_filter=true"],
    ids=["nextflow", "snakemake"],
)
def test_ci_runs_each_pipeline_with_the_damage_filter_on_a_mixed_batch(run: str) -> None:
    """With damage_filter set, a FASTA beside BAMs must get no --damage-filter, which
    classify refuses for it (TASKS.md M6); both pipelines failed such a batch in 1.2.0."""
    assert re.search(run, _pipelines_script())


@pytest.mark.parametrize(
    "copy",
    [
        r'cp "?\S+\.bam"? "\$RUNNER_TEMP/mix/\w+\.BAM"',
        r'cp "?\S+\.hsd"? "\$RUNNER_TEMP/mix/\w+\.hsd"',
    ],
    ids=["upper-case BAM", "HSD"],
)
def test_ci_s_snakemake_mixed_batch_holds_an_upper_case_bam_and_an_hsd(copy: str) -> None:
    """Snakemake collects every suffix evehap reads, in any case (TASKS.md L14); before,
    a .BAM or .hsd in input_dir was skipped without a word."""
    script = _pipelines_script()
    before_snakemake = script[: script.rindex("snakemake --cores 2 --config input_dir=")]
    assert re.search(copy, before_snakemake)


# A repository path such as tests/fixtures/x, not inside a longer path
REPO_RELATIVE_PATH = re.compile(r"(?<![\w/.$\"-])(?:tests|evehap|pipelines)/")


def _relative_paths_after_a_cd(script: str) -> list[str]:
    """The lines of one step that name a repository path relative to the checkout after the
    step has changed directory, where that path no longer resolves."""
    lines = script.splitlines()
    first_cd = next((i for i, line in enumerate(lines) if line.lstrip().startswith("cd ")), None)
    if first_cd is None:
        return []
    return [line.strip() for line in lines[first_cd + 1 :] if REPO_RELATIVE_PATH.search(line)]


@pytest.mark.parametrize("workflow", ["ci.yml", "release.yml"])
def test_no_step_names_a_checkout_path_relative_to_a_directory_it_has_left(
    workflow: str,
) -> None:
    """After a cd, tests/fixtures/x names nothing; L14's CI copies failed on this, from
    Nextflow's work directory. Such a path takes $GITHUB_WORKSPACE."""
    jobs = _load(workflow)["jobs"].values()
    scripts = [step.get("run", "") for job in jobs for step in job.get("steps", [])]
    assert [line for script in scripts for line in _relative_paths_after_a_cd(script)] == []


@pytest.mark.parametrize(
    "copy",
    [
        r'cp "?\S+\.bam"? "\$RUNNER_TEMP/mix/\w+\.BAM"',
        r'cp "?\S+\.hsd"? "\$RUNNER_TEMP/mix/\w+\.hsd"',
    ],
    ids=["upper-case BAM", "HSD"],
)
def test_ci_s_nextflow_mixed_batch_holds_an_upper_case_bam_and_an_hsd(copy: str) -> None:
    """Nextflow stages an upper-case BAM's index and estimates its damage (TASKS.md L15):
    the copies come before its run, and its glob takes them."""
    script = _pipelines_script()
    nextflow_mix = script.index('--input "$RUNNER_TEMP/mix/')
    assert re.search(copy, script[:nextflow_mix])


@pytest.mark.parametrize("suffix", ["BAM", "hsd"])
def test_ci_s_nextflow_mixed_batch_glob_takes_the_upper_case_bam_and_the_hsd(suffix: str) -> None:
    match = re.search(r'--input "\$RUNNER_TEMP/mix/\*\.\{([\w,]+)\}"', _pipelines_script())
    assert match
    assert suffix in match.group(1).split(",")


def test_the_pipelines_job_runs_the_pipeline_tests_with_nextflow_on_the_path() -> None:
    """tests/test_pipelines.py runs Nextflow and Snakemake for real where they are
    installed, and skips otherwise: this job installs both (TASKS.md L15)."""
    assert re.search(
        r'PATH="\$RUNNER_TEMP:\$PATH" python -m pytest tests/test_pipelines\.py -m ""',
        _pipelines_script(),
    )


# --- TASKS.md R11: the extension module is built, checked and shipped a wheel a platform ---

#: A step that builds the package from the checkout, and so compiles the crate
BUILDS_THE_CRATE = re.compile(r'"\.\[dev\]"|python -m build|uv build|\bcargo (fmt|clippy|test)\b')
RUST_SETUP = "rustup toolchain install"
#: The macos job's own rustup, which then runs the line above (.github/scripts)
RUSTUP_SCRIPT = WORKFLOWS.parent / "scripts" / "install_rustup.sh"
#: As AGENTS.md gives them
CARGO_CHECKS = (
    "cargo fmt --all --check",
    "cargo clippy --workspace --all-targets --locked -- -D warnings",
    "cargo test --workspace --locked",
)
RUST_WORKFLOWS = ("ci.yml", "release.yml")


def _toolchain_channel() -> str:
    channel: str = tomllib.loads((ROOT / "rust-toolchain.toml").read_text())["toolchain"]["channel"]
    return channel


def _tool_pin(tool: str) -> str:
    pins = (WORKFLOWS.parent / "tool-versions.txt").read_text(encoding="utf-8")
    match = re.search(rf"^{re.escape(tool)}==(\d+\.\d+\.\d+)$", pins, re.M)
    assert match is not None, f"{tool} is not pinned in .github/tool-versions.txt"
    return match.group(1)


def _jobs_that_build_before_rust_is_set_up(name: str) -> list[str]:
    late = []
    for job_name, job in _load(name)["jobs"].items():
        runs = [step.get("run", "") for step in job["steps"]]
        builds = [i for i, run in enumerate(runs) if BUILDS_THE_CRATE.search(run)]
        setups = [i for i, run in enumerate(runs) if RUST_SETUP in run or RUSTUP_SCRIPT.name in run]
        if builds and (not setups or setups[0] > builds[0]):
            late.append(job_name)
    return late


@pytest.mark.parametrize("name", RUST_WORKFLOWS)
def test_every_job_that_builds_the_package_sets_up_rust_first(name: str) -> None:
    """``pip install -e .``, ``python -m build`` and cargo all compile the crate, with the
    compiler ``rust-toolchain.toml`` pins, which ``rustup toolchain install`` fetches."""
    assert _jobs_that_build_before_rust_is_set_up(name) == []


@pytest.mark.parametrize("name", RUST_WORKFLOWS)
def test_some_job_builds_the_package(name: str) -> None:
    """Else the test above passes on a pattern that matches nothing."""
    scripts = [_script(job) for job in _load(name)["jobs"].values()]
    assert len([s for s in scripts if BUILDS_THE_CRATE.search(s)]) >= 5


@pytest.mark.parametrize("name", RUST_WORKFLOWS)
@pytest.mark.parametrize("command", CARGO_CHECKS)
def test_the_rust_job_formats_lints_and_tests_the_crate(name: str, command: str) -> None:
    lines = [line.strip() for line in _script(_load(name)["jobs"]["rust"]).splitlines()]
    assert command in lines


@pytest.mark.parametrize("command", CARGO_CHECKS)
def test_agents_md_gives_the_cargo_commands_ci_runs(command: str) -> None:
    assert command in (ROOT / "AGENTS.md").read_text(encoding="utf-8").splitlines()


@pytest.mark.parametrize("name", RUST_WORKFLOWS)
def test_the_rust_job_reads_the_oldest_compiler_from_cargo_toml(name: str) -> None:
    """``rust-version`` is stated once; the job does not repeat the number."""
    script = _script(_load(name)["jobs"]["rust"])
    assert re.search(r"floor=\$\(sed -n '[^']*rust-version[^']*' Cargo\.toml\)", script)


@pytest.mark.parametrize("name", RUST_WORKFLOWS)
def test_the_rust_job_tests_the_crate_with_the_oldest_compiler(name: str) -> None:
    script = _script(_load(name)["jobs"]["rust"])
    assert 'cargo "+$floor" test --workspace --locked' in script


def test_the_floor_the_rust_job_reads_is_cargo_toml_s(tmp_path: Path) -> None:
    """Run the job's own line against this checkout's Cargo.toml."""
    script = _script(_load("ci.yml")["jobs"]["rust"])
    line = next(line.strip() for line in script.splitlines() if line.strip().startswith("floor="))
    done = subprocess.run(
        ["bash", "-e", "-c", f'{line}\necho "$floor"'], cwd=ROOT, capture_output=True, text=True
    )
    cargo = tomllib.loads((ROOT / "Cargo.toml").read_text(encoding="utf-8"))
    assert done.stdout.strip() == cargo["workspace"]["package"]["rust-version"]


@pytest.mark.parametrize("name", RUST_WORKFLOWS)
def test_nothing_is_built_for_upload_unless_the_crate_passes(name: str) -> None:
    assert "rust" in _load(name)["jobs"]["build"]["needs"]


def test_ci_and_release_check_the_crate_the_same_way() -> None:
    ci = _load("ci.yml")["jobs"]["rust"]["steps"]
    release = _load("release.yml")["jobs"]["rust"]["steps"]
    assert [s.get("run") for s in ci] == [s.get("run") for s in release]


@pytest.mark.parametrize("name", RUST_WORKFLOWS)
def test_the_build_backend_is_pinned_where_python_builds_the_package(name: str) -> None:
    """``python -m build`` installs maturin into an environment of its own; PIP_CONSTRAINT
    holds it to ``.github/tool-versions.txt``, as ``-c`` holds the other tools."""
    lines = [
        line.strip()
        for job in _load(name)["jobs"].values()
        for line in _script(job).splitlines()
        if "python -m build" in line
    ]
    assert lines
    for line in lines:
        assert line.startswith('PIP_CONSTRAINT="$PWD/.github/tool-versions.txt" python -m build')


def test_maturin_is_pinned_with_the_other_tools() -> None:
    assert re.fullmatch(r"1\.\d+\.\d+", _tool_pin("maturin"))


# The Linux wheels


def _wheels_job() -> dict[str, Any]:
    job: dict[str, Any] = _load("release.yml")["jobs"]["wheels"]
    return job


def _maturin_step() -> dict[str, Any]:
    steps = _wheels_job()["steps"]
    return next(step for step in steps if "maturin-action" in step.get("uses", ""))


def test_release_builds_a_linux_wheel_for_x86_64_and_for_aarch64() -> None:
    legs = _wheels_job()["strategy"]["matrix"]["include"]
    assert sorted(leg["target"] for leg in legs) == ["aarch64", "x86_64"]


def test_each_linux_wheel_is_built_on_a_hosted_runner_of_its_own_architecture() -> None:
    """Built natively, so the wheel can be installed and run in the job that built it."""
    legs = {leg["target"]: leg["runner"] for leg in _wheels_job()["strategy"]["matrix"]["include"]}
    assert legs == {"x86_64": "ubuntu-24.04", "aarch64": "ubuntu-24.04-arm"}
    assert _wheels_job()["runs-on"] == "${{ matrix.runner }}"


def test_every_linux_wheel_reports_not_only_the_first_to_fail() -> None:
    assert _wheels_job()["strategy"]["fail-fast"] is False


def test_the_linux_wheels_are_manylinux2014_release_builds() -> None:
    step = _maturin_step()["with"]
    assert step["manylinux"] == "2014"
    assert step["target"] == "${{ matrix.target }}"
    assert step["args"] == "--release --out dist"


def test_the_linux_wheels_are_built_with_the_pinned_compiler() -> None:
    """maturin-action builds in a container with ``stable`` unless told otherwise."""
    assert _maturin_step()["with"]["rust-toolchain"] == _toolchain_channel()


def test_the_linux_wheels_are_built_with_the_pinned_maturin() -> None:
    assert _maturin_step()["with"]["maturin-version"] == f"v{_tool_pin('maturin')}"


def test_each_linux_wheel_s_files_are_checked() -> None:
    assert "python .github/scripts/check_dist.py dist" in _script(_wheels_job())


#: One abi3 wheel serves every Python: it is run on the oldest and the newest declared
def _oldest_and_newest() -> list[str]:
    versions = sorted(_declared_pythons(), key=lambda v: tuple(map(int, v.split("."))))
    return [versions[0], versions[-1]]


def test_each_linux_wheel_is_run_on_the_oldest_and_the_newest_python() -> None:
    steps = _wheels_job()["steps"]
    setup = next(step for step in steps if "setup-python" in step.get("uses", ""))
    assert setup["with"]["python-version"].split() == _oldest_and_newest()
    script = _script(_wheels_job())
    pythons = " ".join(f"python{version}" for version in _oldest_and_newest())
    assert f"for python in {pythons}; do" in script


def _assert_runs_tests_installed_from_a_new_venv(script: str) -> None:
    """As ``_assert_runs_tests_installed``, for a job that makes its venv another way."""
    for part in INSTALLED_RUN:
        assert part in script, part
    assert re.search(
        r"install -q -c \.github/tool-versions\.txt \\?\s*\S*dist/\*\.whl pytest", script
    )
    assert re.search(r'python"? -I -m pytest', script)
    assert re.search(r"cd \"\$dir\"\n", script)
    assert "pip install -e" not in script.split("dist/*.whl pytest")[1]


def test_each_linux_wheel_passes_tests_installed_where_it_was_built() -> None:
    step = _release_step("wheels", "The installed wheel passes tests/installed")
    _assert_runs_tests_installed(step["run"])


def test_each_linux_wheel_is_uploaded_under_its_architecture() -> None:
    steps = _wheels_job()["steps"]
    upload = next(step for step in steps if "upload-artifact" in step.get("uses", ""))
    assert upload["with"] == {"name": "wheels-linux-${{ matrix.target }}", "path": "dist"}


def test_a_linux_wheel_is_uploaded_only_after_it_has_run() -> None:
    names = [step.get("name", step.get("uses", "")) for step in _wheels_job()["steps"]]
    ran = next(i for i, n in enumerate(names) if n.startswith("The installed wheel passes"))
    uploaded = next(i for i, n in enumerate(names) if "upload-artifact" in n)
    assert ran < uploaded


# The Mac wheel, in the one job that may run on the owner's Mac (TASKS.md K10). It is
# published, and it is built on a machine that outlives the job, so the build takes nothing
# from that machine but uv: its own rustup, checked against a pinned sha256, its own cargo
# registry and caches, all under the job's temp folder; and the wheel is built, checked
# and uploaded before a dev dependency is installed or a test runs (TASKS.md R11)


def _macos_job() -> dict[str, Any]:
    job: dict[str, Any] = _load("release.yml")["jobs"]["macos"]
    return job


def _macos_index(starts: str) -> int:
    """Where in the macos job the step is whose name, or action, starts with ``starts``."""
    names = [step.get("name", step.get("uses", "")) for step in _macos_job()["steps"]]
    return next(i for i, name in enumerate(names) if name.startswith(starts))


#: The leg that builds, checks, uploads and then runs the one wheel
ONE_LEG = "matrix.python-version == '3.11'"
JOB_LOCAL = ("CARGO_HOME", "RUSTUP_HOME", "UV_CACHE_DIR", "UV_PYTHON_INSTALL_DIR")


def test_the_leg_that_builds_the_mac_wheel_is_the_oldest_python_s() -> None:
    assert ONE_LEG == f"matrix.python-version == '{_oldest_and_newest()[0]}'"


@pytest.mark.parametrize("variable", JOB_LOCAL)
def test_the_mac_job_keeps_its_toolchain_and_caches_in_the_job_s_temp_folder(
    variable: str,
) -> None:
    """Not ``$HOME/.cargo`` or the user's uv cache, which the last job, or anything else
    run as that user, could have written to."""
    script = _release_step("macos", "Keep the toolchain and caches")["run"]
    block = re.search(r'^\{\n(.*?)^\} >> "\$GITHUB_ENV"$', script, re.S | re.M)
    assert block is not None
    assert re.search(rf'^\s*echo "{variable}=\$RUNNER_TEMP/[\w-]+"$', block.group(1), re.M)


def test_the_mac_job_puts_its_own_cargo_first_on_the_path() -> None:
    script = _release_step("macos", "Keep the toolchain and caches")["run"]
    assert 'echo "$RUNNER_TEMP/cargo/bin" >> "$GITHUB_PATH"' in script
    assert 'echo "CARGO_HOME=$RUNNER_TEMP/cargo"\n' in script


def test_the_mac_job_sets_those_before_anything_else_runs() -> None:
    """Before uv is set up, so that uv's cache and Pythons go there too."""
    steps = _macos_job()["steps"]
    assert "actions/checkout" in steps[0]["uses"]
    assert steps[1]["name"].startswith("Keep the toolchain and caches")


def test_the_mac_job_names_no_folder_in_the_user_s_home() -> None:
    assert "$HOME" not in _script(_macos_job())


def _rustup_step() -> dict[str, Any]:
    return _release_step("macos", "Install rustup")


def _rustup_script() -> list[str]:
    return RUSTUP_SCRIPT.read_text(encoding="utf-8").splitlines()


def _given_to_rustup(name: str) -> str:
    """The value the workflow states for the rustup step, as ``NAME=VALUE`` before the
    command (.github/scripts/clean_env.sh takes those two names and no other)."""
    match = re.search(rf"\b{name}=(\S+)", _rustup_step()["run"])
    assert match is not None, name
    return match.group(1)


def test_the_mac_job_runs_the_rustup_script_in_the_clean_environment() -> None:
    script = _rustup_step()["run"].replace("\\\n", " ")
    assert re.search(
        r"^clean RUSTUP_VERSION=\S+\s+RUSTUP_INIT_SHA256=\S+\s+"
        r"/bin/bash \.github/scripts/install_rustup\.sh$",
        script,
        re.M,
    )


def test_the_mac_job_takes_rustup_from_its_own_release_archive_at_a_stated_version() -> None:
    assert re.fullmatch(r"\d+\.\d+\.\d+", _given_to_rustup("RUSTUP_VERSION"))
    assert (
        'archive="https://static.rust-lang.org/rustup/archive/$RUSTUP_VERSION/'
        'aarch64-apple-darwin/rustup-init"' in _rustup_script()
    )


def test_the_mac_job_checks_rustup_against_a_pinned_sha256_before_running_it() -> None:
    assert re.fullmatch(r"[0-9a-f]{64}", _given_to_rustup("RUSTUP_INIT_SHA256"))
    lines = _rustup_script()
    check = 'echo "$RUSTUP_INIT_SHA256  $RUNNER_TEMP/rustup-init" | shasum -a 256 -c -'
    run = next(i for i, line in enumerate(lines) if line.startswith('"$RUNNER_TEMP/rustup-init"'))
    assert lines.index(check) < run


def _run_rustup_script(tmp_path: Path, downloaded: bytes) -> subprocess.CompletedProcess:
    """Run the script with a curl that writes ``downloaded``, and a rustup-init that only
    says it ran: the real one is whatever the script would execute after its check."""
    fake = tmp_path / "bin"
    fake.mkdir()
    (tmp_path / "served").write_bytes(downloaded)
    (fake / "curl").write_text(
        f'#!/bin/bash\nwhile [ "$1" != "-o" ]; do shift; done\ncp "{tmp_path}/served" "$2"\n'
    )
    (fake / "curl").chmod(0o755)
    env = {
        "PATH": f"{fake}:/usr/bin:/bin",
        "RUNNER_TEMP": str(tmp_path),
        "CARGO_HOME": str(tmp_path / "cargo"),
        "RUSTUP_VERSION": "1.2.3",
        "RUSTUP_INIT_SHA256": hashlib.sha256(b"#!/bin/bash\necho RAN-IT\nexit 9\n").hexdigest(),
    }
    return subprocess.run(
        ["/bin/bash", str(RUSTUP_SCRIPT)], env=env, capture_output=True, text=True
    )


def test_the_script_runs_the_rustup_whose_sha256_is_the_pinned_one(tmp_path: Path) -> None:
    done = _run_rustup_script(tmp_path, b"#!/bin/bash\necho RAN-IT\nexit 9\n")
    assert "RAN-IT" in done.stdout


def test_the_script_stops_at_a_rustup_that_is_not_the_pinned_one(tmp_path: Path) -> None:
    done = _run_rustup_script(tmp_path, b"#!/bin/bash\necho RAN-IT\nexit 0\n")
    assert done.returncode != 0
    assert "RAN-IT" not in done.stdout


def test_the_mac_job_installs_rustup_without_touching_the_user_s_profile() -> None:
    line = (
        '"$RUNNER_TEMP/rustup-init" -y --no-modify-path --profile minimal --default-toolchain none'
    )
    assert line in _rustup_script()


def test_the_mac_job_uses_the_rustup_and_cargo_it_installed_not_the_machine_s() -> None:
    lines = _rustup_script()
    assert 'test "$(command -v rustup)" = "$CARGO_HOME/bin/rustup"' in lines
    assert 'test "$(command -v cargo)" = "$CARGO_HOME/bin/cargo"' in lines


def test_the_mac_job_fetches_the_compiler_the_toolchain_file_pins() -> None:
    assert RUST_SETUP in _rustup_script()


def test_the_rustup_script_stops_at_the_first_failure() -> None:
    assert "set -euo pipefail" in _rustup_script()


def test_no_workflow_pipes_a_download_into_a_shell() -> None:
    for path in sorted(WORKFLOWS.glob("*.y*ml")):
        text = path.read_text(encoding="utf-8")
        assert re.search(r"(curl|wget)[^\n|]*\|\s*(ba|z)?sh\b", text) is None, path.name
        assert "sh.rustup.rs" not in text, path.name


def _build_wheel_step() -> dict[str, Any]:
    return _release_step("macos", "Build the macOS arm64 wheel")


def test_the_mac_wheel_is_built_in_the_macos_job_once() -> None:
    step = _build_wheel_step()
    assert step["if"] == ONE_LEG
    script = step["run"].replace("\\\n", " ")
    assert len(re.findall(r"uv build --wheel [^\n]*--out-dir dist", script)) == 1


def test_no_other_step_of_the_mac_job_builds_a_wheel() -> None:
    builders = [s for s in _macos_job()["steps"] if "uv build" in s.get("run", "")]
    assert builders == [_build_wheel_step()]


BUILD_CONSTRAINTS = WORKFLOWS.parent / "build-constraints.txt"


def _build_requirements() -> dict[str, list[str]]:
    """Each requirement of ``.github/build-constraints.txt`` with its hashes."""
    text = BUILD_CONSTRAINTS.read_text(encoding="utf-8").replace("\\\n", " ")
    lines = [line for line in text.splitlines() if line.strip() and not line.startswith("#")]
    return {line.split()[0]: re.findall(r"--hash=sha256:(\S+)", line) for line in lines}


def test_the_mac_wheel_is_built_with_maturin_pinned_by_hash() -> None:
    """uv refuses a build requirement whose file is not one of the hashes given."""
    script = _build_wheel_step()["run"].replace("\\\n", " ")
    assert re.search(
        r"uv build [^\n]*--build-constraints \.github/build-constraints\.txt --require-hashes",
        script,
    )


def test_the_build_constraints_pin_maturin_alone_at_the_tools_version() -> None:
    """maturin is the build's only requirement (pyproject.toml), and needs nothing itself
    on Python 3.11 or newer."""
    assert list(_build_requirements()) == [f"maturin=={_tool_pin('maturin')}"]


def test_every_build_constraint_states_a_sha256() -> None:
    for requirement, hashes in _build_requirements().items():
        assert hashes, requirement
        assert [h for h in hashes if not re.fullmatch(r"[0-9a-f]{64}", h)] == [], requirement


def test_the_build_requirements_are_what_the_constraints_pin() -> None:
    requires = tomllib.loads((ROOT / "pyproject.toml").read_text())["build-system"]["requires"]
    assert [re.split(r"[<>=!~]", r)[0] for r in requires] == ["maturin"]


#: The steps that install the toolchain and build the wheel that is published
MAC_BUILD_STEPS = ("Install rustup", "Build the macOS arm64 wheel")
CLEAN = 'clean() { /bin/bash .github/scripts/clean_env.sh "$@"; }'


@pytest.mark.parametrize("step", MAC_BUILD_STEPS)
def test_every_command_of_the_mac_build_runs_in_the_clean_environment(step: str) -> None:
    """Not a list of variables to refuse, which misses the next one: the toolchain and the
    build get an environment made for them (.github/scripts/clean_env.sh), with an empty
    home and nothing the runner's own environment or its user's configuration set."""
    lines = _release_step("macos", step)["run"].replace("\\\n", " ").splitlines()
    assert lines[0] == CLEAN
    assert [line for line in lines[1:] if not line.startswith("clean ")] == []


@pytest.mark.parametrize("step", MAC_BUILD_STEPS)
def test_the_clean_environment_is_told_where_the_pinned_action_put_uv(step: str) -> None:
    assert _release_step("macos", step)["env"] == {"UV_BIN": "${{ steps.uv.outputs.uv-path }}"}


def test_the_step_that_installs_uv_is_the_one_asked_where_it_put_it() -> None:
    step = _macos_job()["steps"][_macos_index("astral-sh/setup-uv")]
    assert step["id"] == "uv"


def _cargo_config_step() -> dict[str, Any]:
    return _release_step("macos", "No cargo configuration from outside the checkout")


def test_the_mac_job_looks_for_cargo_configuration_before_cargo_runs() -> None:
    assert _macos_index("No cargo configuration") < _macos_index("Install rustup")


def _run_cargo_config_step(cwd: Path, **env: str) -> subprocess.CompletedProcess:
    script = _cargo_config_step()["run"]
    clean = {"PATH": "/usr/bin:/bin", **env}
    return subprocess.run(
        ["bash", "-e", "-c", script], cwd=cwd, env=clean, capture_output=True, text=True
    )


def _checkout_under(tmp_path: Path) -> Path:
    """A stand-in checkout four folders down, or skip where the machine's own folders
    above the test's already hold a cargo configuration."""
    for parent in [tmp_path, *tmp_path.parents]:
        if any((parent / ".cargo" / name).exists() for name in ("config", "config.toml")):
            pytest.skip(f"{parent} holds a cargo configuration of its own")
    checkout = tmp_path / "runner" / "_work" / "eveHap" / "eveHap"
    checkout.mkdir(parents=True)
    return checkout


def test_a_checkout_with_no_cargo_configuration_above_it_passes(tmp_path: Path) -> None:
    done = _run_cargo_config_step(_checkout_under(tmp_path))
    assert done.returncode == 0, done.stdout + done.stderr


@pytest.mark.parametrize("name", ["config", "config.toml"])
@pytest.mark.parametrize("levels", [0, 1, 4], ids=["checkout", "parent", "runner"])
def test_cargo_configuration_in_or_above_the_checkout_stops_the_job(
    tmp_path: Path, name: str, levels: int
) -> None:
    """cargo reads ``.cargo/config.toml`` from every folder above the one it runs in: a
    file there can replace the registry, the linker or the compiler."""
    checkout = _checkout_under(tmp_path)
    holder = [checkout, *checkout.parents][levels]
    (holder / ".cargo").mkdir()
    (holder / ".cargo" / name).write_text("[build]\nrustc-wrapper = '/tmp/x'\n")
    done = _run_cargo_config_step(checkout)
    assert done.returncode == 1
    assert f"{holder}/.cargo/{name}" in done.stdout


def test_the_repository_tracks_no_cargo_configuration_of_its_own() -> None:
    """Else the step above would stop every release."""
    assert not (ROOT / ".cargo").exists()


def test_the_mac_wheel_is_built_from_cargo_lock_as_it_is() -> None:
    """maturin passes ``--locked`` to cargo: a dependency that Cargo.lock does not name
    fails the build. pyproject.toml asks for the same; the clean environment says it
    again where it matters most (tests/test_clean_env.py)."""
    script = (WORKFLOWS.parent / "scripts" / "clean_env.sh").read_text(encoding="utf-8")
    assert '"MATURIN_PEP517_ARGS=--locked"' in script


def test_the_mac_wheel_is_built_in_an_environment_with_nothing_installed() -> None:
    """uv makes the build's own environment, which holds maturin alone; the venv named
    here only says which Python, and runs the check."""
    script = _build_wheel_step()["run"]
    assert 'uv venv --python ${{ matrix.python-version }} "$RUNNER_TEMP/build"' in script
    assert "pip install" not in script


def test_the_mac_wheel_s_files_are_checked_against_the_checkout() -> None:
    script = _build_wheel_step()["run"]
    assert '"$RUNNER_TEMP/build/bin/python" -I .github/scripts/check_dist.py dist' in script


def test_one_leg_of_the_mac_job_uploads_the_wheel() -> None:
    upload = _macos_job()["steps"][_macos_index("actions/upload-artifact")]
    assert upload["if"] == ONE_LEG
    assert upload["with"] == {"name": "wheels-macos-arm64", "path": "dist"}


def test_the_mac_wheel_is_uploaded_straight_after_it_is_built_and_checked() -> None:
    assert _macos_index("actions/upload-artifact") == _macos_index("Build the macOS arm64") + 1


#: What brings in code that is not the build's: a dev dependency, or a test from the checkout
NOT_THE_BUILD = re.compile(r"\.\[dev\]|pip install|pytest|tests/")


def test_nothing_but_the_build_runs_in_the_mac_job_before_the_wheel_is_uploaded() -> None:
    """A dev dependency or a test could change what is built, or the built file, on a
    machine that keeps its state: the wheel is out of the job's reach before either."""
    before = _macos_job()["steps"][: _macos_index("actions/upload-artifact")]
    assert [s.get("name") for s in before if NOT_THE_BUILD.search(s.get("run", ""))] == []


def test_the_mac_job_does_install_dev_dependencies_and_run_tests_afterwards() -> None:
    """Else the test above passes on a pattern that matches nothing."""
    after = _macos_job()["steps"][_macos_index("actions/upload-artifact") + 1 :]
    assert len([s for s in after if NOT_THE_BUILD.search(s.get("run", ""))]) >= 3


def test_the_mac_wheel_passes_tests_installed_on_every_python_version() -> None:
    """The leg that built the wheel installs that same file read-only under each declared
    Python and runs tests/installed, so the one abi3 wheel that is published is run on all."""
    step = _release_step("macos", "The installed wheel passes tests/installed")
    assert step["if"] == ONE_LEG
    _assert_runs_tests_installed_from_a_new_venv(step["run"])
    versions = sorted(_declared_pythons(), key=lambda v: tuple(map(int, v.split("."))))
    assert f"for version in {' '.join(versions)}; do" in step["run"]
    assert 'uv venv --python "$version" "$run"' in step["run"]


def test_the_mac_job_leaves_nothing_read_only_on_the_owner_s_runner() -> None:
    """The runner's folders outlive the job: a read-only package there could not be
    removed by the next one."""
    steps = _macos_job()["steps"]
    restore = next(step for step in steps if "chmod -R u+w" in step.get("run", ""))
    assert restore["if"] == "always()"
    assert steps.index(restore) > steps.index(
        _release_step("macos", "The installed wheel passes tests/installed")
    )


# What is uploaded


def _build_steps() -> list[dict[str, Any]]:
    steps: list[dict[str, Any]] = _load("release.yml")["jobs"]["build"]["steps"]
    return steps


def test_release_is_not_built_unless_every_wheel_was_built_and_run() -> None:
    needs = _load("release.yml")["jobs"]["build"]["needs"]
    assert "wheels" in needs
    assert "macos" in needs


def test_the_build_job_makes_the_sdist_and_a_wheel_from_it_apart_from_the_upload() -> None:
    """The wheel ``python -m build`` makes from the sdist proves the sdist builds; it is a
    plain ``linux_x86_64`` wheel that PyPI refuses, so it never enters ``dist``."""
    script = _release_step("build", "Build the sdist and wheel")["run"]
    assert "python -m build --outdir check-dist" in script


def test_the_build_job_gathers_every_platform_s_wheel() -> None:
    download = next(s for s in _build_steps() if "download-artifact" in s.get("uses", ""))
    assert download["with"] == {"pattern": "wheels-*", "merge-multiple": True, "path": "dist"}


def test_the_build_job_adds_the_sdist_alone_to_the_wheels() -> None:
    script = _release_step("build", "What is uploaded")["run"]
    assert "cp check-dist/*.tar.gz dist/" in script
    assert "check-dist/*.whl" not in script


def test_the_build_job_checks_exactly_what_is_uploaded_on_every_run() -> None:
    """One sdist and one wheel a platform, all of the package's version, each wheel holding
    the tracked files; not only for a tag, so a dry run catches it."""
    step = _release_step("build", "What is uploaded")
    assert "if" not in step
    assert 'python .github/scripts/check_dist.py dist --release --version "$package"' in step["run"]
    assert "twine check dist/*" in step["run"]


def test_the_version_what_is_uploaded_is_held_to_is_the_package_s() -> None:
    script = _release_step("build", "What is uploaded")["run"]
    assert "package=$(sed -n 's/^__version__ = \"\\(.*\\)\"$/\\1/p' evehap/__init__.py)" in script


def test_what_is_uploaded_is_checked_before_it_is_handed_on() -> None:
    names = [step.get("name", step.get("uses", "")) for step in _build_steps()]
    checked = next(i for i, n in enumerate(names) if n.startswith("What is uploaded"))
    uploaded = next(i for i, n in enumerate(names) if "upload-artifact" in n)
    assert checked < uploaded


@pytest.mark.parametrize("job", PUBLISHING_JOBS)
def test_each_publishing_job_takes_everything_the_build_job_gathered(job: str) -> None:
    upload = next(s for s in _build_steps() if "upload-artifact" in s.get("uses", ""))
    steps = _load("release.yml")["jobs"][job]["steps"]
    download = next(s for s in steps if "download-artifact" in s.get("uses", ""))
    assert upload["with"] == {"name": "dist", "path": "dist"}
    assert download["with"] == {"name": "dist", "path": "dist"}


def test_the_testpypi_release_is_installed_back_on_both_linux_architectures() -> None:
    """A Mac install-back would be a second job on a Mac, which K10 forbids: that one is
    done by hand for each release candidate (TASKS.md R11)."""
    job = _load("release.yml")["jobs"]["check-testpypi"]
    assert job["strategy"]["matrix"]["runner"] == ["ubuntu-24.04", "ubuntu-24.04-arm"]
    assert job["runs-on"] == "${{ matrix.runner }}"


def test_the_testpypi_check_takes_a_wheel_not_the_sdist() -> None:
    script = _script(_load("release.yml")["jobs"]["check-testpypi"])
    assert "--only-binary :all:" in script


def test_the_testpypi_check_imports_the_compiled_module() -> None:
    script = _script(_load("release.yml")["jobs"]["check-testpypi"])
    assert '/tmp/testpypi/bin/python -I -c "import evehap._core' in script


def test_ci_checks_the_files_of_the_wheel_it_installs() -> None:
    script = _script(_load("ci.yml")["jobs"]["installed"])
    assert 'python .github/scripts/check_dist.py "$RUNNER_TEMP/dist"' in script
