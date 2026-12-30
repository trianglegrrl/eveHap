"""The workflows build, check and ship the extension module, a wheel a platform (TASKS.md
R11), as far as that can be checked without running them; ``tests/test_workflows.py`` has
the rest, and its helpers are used here.

Every job that builds the package sets up the pinned compiler; a ``rust`` job checks the
crate; the Linux wheels are built on hosted runners; the macOS wheel is built in the one
job that may run on the owner's Mac (K10), from tools the job installs itself, in an
environment made for the build, before any test runs; and the build job uploads only what
``.github/scripts/check_dist.py`` accepts.
"""

from __future__ import annotations

import hashlib
import re
import subprocess
import tarfile
import tomllib
from pathlib import Path
from typing import Any

import pytest

from tests.test_workflows import (
    INSTALLED_RUN,
    PUBLISHING_JOBS,
    ROOT,
    WORKFLOWS,
    _assert_runs_tests_installed,
    _declared_pythons,
    _load,
    _release_step,
    _script,
)

pytestmark = pytest.mark.skipif(
    not WORKFLOWS.is_dir(), reason="workflows exist in a source tree only"
)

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
# published, and it is built on a machine that outlives the job, so the build takes no tool
# from that machine: its own uv and its own rustup, each checked against a pinned sha256,
# its own cargo registry and caches, all under the job's temp folder; and the wheel is
# built, checked and uploaded before a dev dependency is installed or a test runs (R11)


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


#: The steps that install uv and the toolchain and build the wheel that is published
MAC_BUILD_STEPS = ("Install uv", "Install rustup", "Build the macOS arm64 wheel")
CLEAN = 'clean() { /bin/bash .github/scripts/clean_env.sh "$@"; }'


@pytest.mark.parametrize("step", MAC_BUILD_STEPS)
def test_every_command_of_the_mac_build_runs_in_the_clean_environment(step: str) -> None:
    """Not a list of variables to refuse, which misses the next one: the toolchain and the
    build get an environment made for them (.github/scripts/clean_env.sh), with an empty
    home and nothing the runner's own environment or its user's configuration set."""
    lines = _release_step("macos", step)["run"].replace("\\\n", " ").splitlines()
    assert lines[0] == CLEAN
    assert [line for line in lines[1:] if not line.startswith("clean ")] == []


#: Where the job's own uv is: unpacked there by .github/scripts/install_uv.sh
JOB_UV = "${{ runner.temp }}/uv/uv"


@pytest.mark.parametrize("step", MAC_BUILD_STEPS)
def test_the_clean_environment_is_told_where_the_job_put_its_own_uv(step: str) -> None:
    """Not the output of an action, which may hand back a copy from the runner's tool
    cache: the path under the job's temp folder that install_uv.sh unpacks into."""
    assert _release_step("macos", step)["env"] == {"UV_BIN": JOB_UV}


def test_the_mac_job_takes_uv_from_no_action() -> None:
    """setup-uv with no version resolves to the latest, and may return what the machine's
    tool cache holds without checking it."""
    assert [s["uses"] for s in _macos_job()["steps"] if "setup-uv" in s.get("uses", "")] == []


def test_the_mac_job_names_no_step_output_for_uv() -> None:
    assert "steps.uv." not in (WORKFLOWS / "release.yml").read_text(encoding="utf-8")


UV_SCRIPT = WORKFLOWS.parent / "scripts" / "install_uv.sh"


def _uv_step() -> dict[str, Any]:
    return _release_step("macos", "Install uv")


def _uv_script() -> list[str]:
    return UV_SCRIPT.read_text(encoding="utf-8").splitlines()


def _given_to_uv(name: str) -> str:
    """The value the workflow states for the uv step, as ``NAME=VALUE`` before the command."""
    match = re.search(rf"\b{name}=(\S+)", _uv_step()["run"])
    assert match is not None, name
    return match.group(1)


def test_the_mac_job_runs_the_uv_script_in_the_clean_environment() -> None:
    script = _uv_step()["run"].replace("\\\n", " ")
    assert re.search(
        r"^clean PINNED_UV_VERSION=\S+\s+PINNED_UV_SHA256=\S+\s+"
        r"/bin/bash \.github/scripts/install_uv\.sh$",
        script,
        re.M,
    )


def test_the_uv_the_mac_job_fetches_is_the_version_pinned_with_the_other_tools() -> None:
    """The workflow states the version beside the sha256 of that version's archive;
    ``.github/tool-versions.txt`` is where a tool's version is bumped."""
    assert _given_to_uv("PINNED_UV_VERSION") == _tool_pin("uv")


def test_the_mac_job_states_a_sha256_for_uv_s_archive() -> None:
    assert re.fullmatch(r"[0-9a-f]{64}", _given_to_uv("PINNED_UV_SHA256"))


def test_the_mac_job_takes_uv_from_its_own_release_archive_at_the_stated_version() -> None:
    lines = _uv_script()
    assert "name=uv-aarch64-apple-darwin" in lines
    assert (
        'archive="https://github.com/astral-sh/uv/releases/download/$PINNED_UV_VERSION/'
        '$name.tar.gz"' in lines
    )


def test_the_uv_script_checks_the_archive_against_the_pinned_sha256_before_unpacking() -> None:
    lines = _uv_script()
    check = 'echo "$PINNED_UV_SHA256  $RUNNER_TEMP/$name.tar.gz" | shasum -a 256 -c -'
    unpack = next(i for i, line in enumerate(lines) if line.startswith("tar "))
    assert lines.index(check) < unpack


def test_the_uv_script_stops_at_the_first_failure() -> None:
    assert "set -euo pipefail" in _uv_script()


def test_the_mac_job_installs_uv_before_the_toolchain_and_the_build() -> None:
    assert _macos_index("Install uv") < _macos_index("Install rustup")


def test_the_later_steps_of_the_mac_job_find_the_job_s_own_uv_first() -> None:
    """The tests that follow the upload call plain ``uv``."""
    script = _release_step("macos", "Keep the toolchain and caches")["run"]
    assert 'echo "$RUNNER_TEMP/uv" >> "$GITHUB_PATH"' in script.splitlines()


#: A stand-in for uv: it only says a version, as ``uv --version`` does
STAND_IN_UV = "#!/bin/bash\necho 'uv 1.2.3 (stand-in 2026-01-01)'\n"


def _uv_archive(tmp_path: Path, uv: str = STAND_IN_UV) -> bytes:
    """An archive laid out as uv's release archive is, holding ``uv`` as the stand-in."""
    folder = tmp_path / "packed" / "uv-aarch64-apple-darwin"
    folder.mkdir(parents=True)
    (folder / "uv").write_text(uv)
    (folder / "uv").chmod(0o755)
    (folder / "uvx").write_text("#!/bin/bash\n")
    packed = tmp_path / "packed.tar.gz"
    with tarfile.open(packed, "w:gz") as archive:
        archive.add(folder, arcname=folder.name)
    return packed.read_bytes()


def _run_uv_script(
    tmp_path: Path, downloaded: bytes, pinned: bytes, version: str = "1.2.3"
) -> subprocess.CompletedProcess:
    """Run the script with a curl that writes ``downloaded``, pinned to ``pinned``'s
    sha256; the path is as clean_env.sh makes it, uv's folder before the system's."""
    fake = tmp_path / "bin"
    fake.mkdir()
    temp = tmp_path / "temp"
    temp.mkdir()
    (tmp_path / "served").write_bytes(downloaded)
    (fake / "curl").write_text(
        f'#!/bin/bash\nwhile [ "$1" != "-o" ]; do shift; done\ncp "{tmp_path}/served" "$2"\n'
    )
    (fake / "curl").chmod(0o755)
    env = {
        "PATH": f"{fake}:{temp}/uv:/usr/bin:/bin",
        "RUNNER_TEMP": str(temp),
        "PINNED_UV_VERSION": version,
        "PINNED_UV_SHA256": hashlib.sha256(pinned).hexdigest(),
    }
    return subprocess.run(["/bin/bash", str(UV_SCRIPT)], env=env, capture_output=True, text=True)


def test_the_script_unpacks_the_uv_whose_archive_has_the_pinned_sha256(tmp_path: Path) -> None:
    archive = _uv_archive(tmp_path)
    done = _run_uv_script(tmp_path, archive, archive)
    assert done.returncode == 0, done.stdout + done.stderr


def test_the_uv_the_script_leaves_is_the_archive_s(tmp_path: Path) -> None:
    archive = _uv_archive(tmp_path)
    _run_uv_script(tmp_path, archive, archive)
    assert (tmp_path / "temp" / "uv" / "uv").read_text() == STAND_IN_UV


def test_the_script_says_which_uv_it_installed(tmp_path: Path) -> None:
    archive = _uv_archive(tmp_path)
    done = _run_uv_script(tmp_path, archive, archive)
    assert "uv 1.2.3 (stand-in 2026-01-01)" in done.stdout


def test_the_script_stops_at_a_uv_archive_that_is_not_the_pinned_one(tmp_path: Path) -> None:
    archive = _uv_archive(tmp_path)
    done = _run_uv_script(tmp_path, archive, archive + b"x")
    assert done.returncode != 0


def test_a_uv_archive_that_is_not_the_pinned_one_is_not_unpacked(tmp_path: Path) -> None:
    archive = _uv_archive(tmp_path)
    _run_uv_script(tmp_path, archive, archive + b"x")
    assert not (tmp_path / "temp" / "uv").exists()


def test_the_script_stops_at_a_uv_of_another_version_than_the_one_stated(tmp_path: Path) -> None:
    """The archive's hash is what is trusted; this catches a version bumped without it."""
    archive = _uv_archive(tmp_path)
    done = _run_uv_script(tmp_path, archive, archive, version="1.2.4")
    assert done.returncode != 0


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


# What the README tells a user about installing: which platforms have a wheel, and what
# pip does on the others


#: How the README names each platform release.yml builds a wheel for
README_NAMES = {
    "manylinux x86_64": "Linux x86-64",
    "manylinux aarch64": "Linux aarch64",
    "macOS arm64": "macOS arm64",
}


def _platforms_release_builds_a_wheel_for() -> set[str]:
    linux = {f"manylinux {leg['target']}" for leg in _wheels_job()["strategy"]["matrix"]["include"]}
    mac = {step["name"].split()[2] + " arm64" for step in [_build_wheel_step()]}
    return linux | mac


def _readme_section(heading: str) -> str:
    """One ``##`` section of the README, on one line."""
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    section = readme.split(f"\n## {heading}\n")[1].split("\n## ")[0]
    return " ".join(section.split())


def test_the_readme_has_a_name_for_every_platform_release_builds_a_wheel_for() -> None:
    """A platform added to release.yml fails here until the README says so."""
    assert set(README_NAMES) == _platforms_release_builds_a_wheel_for()


@pytest.mark.parametrize("platform", sorted(README_NAMES))
def test_the_readme_s_install_section_names_each_platform_with_a_wheel(platform: str) -> None:
    assert README_NAMES[platform] in _readme_section("Install")


@pytest.mark.parametrize("without", ["Intel Mac", "Windows", "musl Linux"])
def test_the_readme_names_the_platforms_where_pip_builds_from_source(without: str) -> None:
    assert without in _readme_section("Install")


@pytest.mark.parametrize("section", ["Install", "Building from source"])
def test_the_readme_states_the_oldest_rust_cargo_toml_allows(section: str) -> None:
    floor = tomllib.loads((ROOT / "Cargo.toml").read_text())["workspace"]["package"]["rust-version"]
    assert f"Rust {floor} or newer" in _readme_section(section)


@pytest.mark.parametrize("section", ["Install", "Building from source"])
def test_the_readme_says_where_rust_comes_from_when_there_is_no_cargo(section: str) -> None:
    """maturin asks for puccinialin as a build requirement when no cargo is on the path,
    and it installs Rust under the user's cache folder (read in maturin 1.17.3's
    ``maturin/__init__.py`` and puccinialin 0.1.15's ``_setup_rust.py``)."""
    assert "puccinialin" in _readme_section(section)


def test_the_changelog_names_every_platform_without_a_wheel() -> None:
    changelog = " ".join((ROOT / "CHANGELOG.md").read_text(encoding="utf-8").split())
    entry = changelog.split("eveHap now holds a compiled module")[1].split("- CI tests on macOS")[0]
    assert "no wheel for an Intel Mac, for Windows or for musl Linux" in entry
