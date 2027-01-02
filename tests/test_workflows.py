"""The GitHub workflows are checked as far as they can be without running them
(TASKS.md L6, L7): every action pinned by commit SHA, read-only default permissions,
no user input pasted into a shell script, and the release workflow's order of work.
``actionlint`` covers the rest and is run by hand (it is not a Python dependency)."""

from __future__ import annotations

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


#: CI's suite shards (TASKS.md L16): with the 5 test jobs (4 versions and the reference
#: run), lint, rust, pipelines and installed, 19 jobs, within the 20 a free account runs
#: at once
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


def test_ci_runs_at_most_the_jobs_a_free_account_runs_at_once() -> None:
    """Every job but ``build``, which waits for the others, each entry of a matrix one."""
    jobs = _load("ci.yml")["jobs"]
    entries = 0
    for name, job in jobs.items():
        matrix = job.get("strategy", {}).get("matrix", {})
        entries += 0 if name == "build" else max([len(v) for v in matrix.values()] or [1])
    assert entries == 19


def test_the_reference_run_is_a_job_of_its_own() -> None:
    """Run as a second step of ``test``, the two runs of the fast tier took 20 and about
    26 minutes one after the other and the job ran out of its 45."""
    scripts = [step.get("run", "") for step in _load("ci.yml")["jobs"]["test"]["steps"]]
    assert sum("not slow" in script for script in scripts) == 1


def test_the_reference_run_is_the_fast_tier_on_every_core() -> None:
    script = _script(_load("ci.yml")["jobs"]["test-reference"])
    assert re.search(r'pytest [^\n]*-n auto[^"]*-m "[^"]*not slow"', script.replace("\\\n", " "))


def test_the_reference_run_is_on_one_python_version() -> None:
    matrix = _load("ci.yml")["jobs"]["test-reference"]["strategy"]["matrix"]
    assert matrix["python-version"] == ["3.12"]


def test_the_reference_run_installs_as_the_tests_do() -> None:
    jobs = _load("ci.yml")["jobs"]
    installs = [
        [step["run"] for step in jobs[name]["steps"] if step.get("name") == "Install package"]
        for name in ("test", "test-reference")
    ]
    assert installs[0] == installs[1] != []


def test_the_reference_run_has_time_for_a_slow_runner() -> None:
    """With the Python scorer and the reference readers the fast tier is 110 minutes of
    work, 33 of the job on 4 cores (run 53342604269, 6,607 s; 64 minutes of work without
    them). A runner a fifth slower, on a branch with 34 minutes more of new tests, was
    cancelled at 45 minutes with about 4 left (run 53342613495). Three quarters of the
    work is 509 tests of a second or more with no time in tests/durations.json yet, which
    recording them takes out of the fast tier; until then the job has 60 minutes."""
    assert _load("ci.yml")["jobs"]["test-reference"]["timeout-minutes"] == 60


def test_the_build_waits_for_the_reference_run() -> None:
    assert "test-reference" in _load("ci.yml")["jobs"]["build"]["needs"]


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
