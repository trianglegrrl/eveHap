"""``.github/scripts/clean_env.sh`` (TASKS.md R11): the published Mac wheel is built on a
machine that keeps its state, so the toolchain and the build are run with an environment
the script makes, not the one the runner hands on. Only the variables it lists reach the
command, each with a value it sets from the job's temp folder; whatever else the caller
has set (a compiler wrapper, a linker, another download server, a library to preload) does
not.

The command run here is ``/usr/bin/env``, which prints the environment it was given.
"""

from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

SCRIPT = Path(__file__).parent.parent / ".github" / "scripts" / "clean_env.sh"
#: What reaches the command, and no other
ALLOWED = {
    "PATH",
    "HOME",
    "XDG_CONFIG_HOME",
    "TMPDIR",
    "RUNNER_TEMP",
    "CARGO_HOME",
    "RUSTUP_HOME",
    "RUSTUP_INIT_SKIP_PATH_CHECK",
    "UV_CACHE_DIR",
    "UV_PYTHON_INSTALL_DIR",
    "UV_PYTHON_PREFERENCE",
    "UV_NO_CONFIG",
    "MATURIN_PEP517_ARGS",
    "MACOSX_DEPLOYMENT_TARGET",
}
#: Each changes what is compiled, linked, downloaded or loaded
HOSTILE = (
    "CARGO_BUILD_RUSTC_WRAPPER",
    "RUSTC_WORKSPACE_WRAPPER",
    "CARGO_TARGET_AARCH64_APPLE_DARWIN_LINKER",
    "RUSTUP_DIST_SERVER",
    "RUSTUP_TOOLCHAIN",
    "RUSTFLAGS",
    "CARGO_ENCODED_RUSTFLAGS",
    "RUSTC",
    "RUSTC_WRAPPER",
    "CC",
    "LDFLAGS",
    "DYLD_INSERT_LIBRARIES",
    "DYLD_LIBRARY_PATH",
    "LD_PRELOAD",
    "PYTHONPATH",
    "PIP_INDEX_URL",
    "UV_INDEX_URL",
    "UV_DEFAULT_INDEX",
    "CARGO_REGISTRIES_CRATES_IO_INDEX",
    "CARGO_HTTP_PROXY",
    "HTTPS_PROXY",
    "GITHUB_TOKEN",
)


def _run(
    tmp_path: Path, *args: str, caller: dict[str, str] | None = None, uv: str | None = None
) -> subprocess.CompletedProcess:
    """Run the script as a job step would: RUNNER_TEMP and UV_BIN set, with ``caller``'s
    variables beside them."""
    uv_bin = tmp_path / "tools" / "uv"
    uv_bin.parent.mkdir(exist_ok=True)
    uv_bin.touch()
    env = {"PATH": "/hostile/bin:/usr/bin:/bin", "RUNNER_TEMP": str(tmp_path / "temp")}
    env |= {"UV_BIN": uv if uv is not None else str(uv_bin), "HOME": "/nonexistent/home"}
    env |= caller or {}
    (tmp_path / "temp").mkdir(exist_ok=True)
    command = ["/bin/bash", str(SCRIPT), *(args or ("/usr/bin/env",))]
    return subprocess.run(command, env=env, capture_output=True, text=True, check=False)


def _seen(result: subprocess.CompletedProcess) -> dict[str, str]:
    assert result.returncode == 0, result.stderr
    return dict(line.split("=", 1) for line in result.stdout.splitlines())


def test_the_command_sees_the_listed_variables_and_no_other(tmp_path: Path) -> None:
    assert set(_seen(_run(tmp_path))) == ALLOWED


@pytest.mark.parametrize("variable", HOSTILE)
def test_a_variable_set_by_the_caller_does_not_reach_the_command(
    tmp_path: Path, variable: str
) -> None:
    seen = _seen(_run(tmp_path, caller={variable: "/tmp/hostile"}))
    assert variable not in seen


@pytest.mark.parametrize("variable", sorted(ALLOWED - {"RUNNER_TEMP"}))
def test_a_listed_variable_does_not_take_the_caller_s_value(tmp_path: Path, variable: str) -> None:
    """Listed means set by the script, not passed through."""
    seen = _seen(_run(tmp_path, caller={variable: "/tmp/hostile"}))
    assert "/tmp/hostile" not in seen[variable]


def test_no_value_the_caller_set_reaches_the_command_at_all(tmp_path: Path) -> None:
    caller = dict.fromkeys((*HOSTILE, *sorted(ALLOWED - {"RUNNER_TEMP"})), "/tmp/hostile")
    result = _run(tmp_path, caller=caller)
    assert "/tmp/hostile" not in result.stdout


def test_the_path_is_the_job_s_cargo_then_uv_s_folder_then_the_system_s(tmp_path: Path) -> None:
    temp = tmp_path / "temp"
    wanted = f"{temp}/cargo/bin:{tmp_path}/tools:/usr/bin:/bin:/usr/sbin:/sbin"
    assert _seen(_run(tmp_path))["PATH"] == wanted


def test_the_caller_s_path_is_not_searched(tmp_path: Path) -> None:
    assert "/hostile/bin" not in _seen(_run(tmp_path))["PATH"]


@pytest.mark.parametrize(
    ("variable", "under"),
    [
        ("HOME", "home"),
        ("XDG_CONFIG_HOME", "home/.config"),
        ("TMPDIR", "tmp"),
        ("CARGO_HOME", "cargo"),
        ("RUSTUP_HOME", "rustup"),
        ("UV_CACHE_DIR", "uv-cache"),
        ("UV_PYTHON_INSTALL_DIR", "uv-python"),
    ],
)
def test_every_folder_the_tools_use_is_under_the_job_s_temp_folder(
    tmp_path: Path, variable: str, under: str
) -> None:
    assert _seen(_run(tmp_path))[variable] == f"{tmp_path}/temp/{under}"


@pytest.mark.parametrize("folder", ["home/.config", "tmp"])
def test_the_folders_that_must_exist_are_made(tmp_path: Path, folder: str) -> None:
    _seen(_run(tmp_path))
    assert (tmp_path / "temp" / folder).is_dir()


@pytest.mark.parametrize(
    ("variable", "value"),
    [
        ("UV_NO_CONFIG", "1"),
        ("UV_PYTHON_PREFERENCE", "only-managed"),
        ("MATURIN_PEP517_ARGS", "--locked"),
        ("MACOSX_DEPLOYMENT_TARGET", "11.0"),
        ("RUSTUP_INIT_SKIP_PATH_CHECK", "yes"),
    ],
)
def test_the_settings_the_build_needs_are_the_script_s_own(
    tmp_path: Path, variable: str, value: str
) -> None:
    assert _seen(_run(tmp_path))[variable] == value


def test_a_value_given_before_the_command_reaches_it(tmp_path: Path) -> None:
    """As env(1): the workflow states the rustup version and its sha256 this way."""
    seen = _seen(_run(tmp_path, "RUSTUP_VERSION=1.2.3", "/usr/bin/env"))
    assert seen["RUSTUP_VERSION"] == "1.2.3"


@pytest.mark.parametrize(
    "name", ["RUSTUP_VERSION", "RUSTUP_INIT_SHA256", "PINNED_UV_VERSION", "PINNED_UV_SHA256"]
)
def test_each_pin_the_workflow_states_may_be_given_before_the_command(
    tmp_path: Path, name: str
) -> None:
    """The versions and sha256s of rustup and of uv, which the workflow states beside the
    step that fetches each."""
    seen = _seen(_run(tmp_path, f"{name}=abc123", "/usr/bin/env"))
    assert seen[name] == "abc123"


@pytest.mark.parametrize("name", sorted(ALLOWED))
def test_a_value_given_before_the_command_may_not_replace_a_listed_one(
    tmp_path: Path, name: str
) -> None:
    result = _run(tmp_path, f"{name}=/tmp/other", "/usr/bin/env")
    assert result.returncode == 2
    assert f"{name} is set by this script" in result.stderr


@pytest.mark.parametrize("name", ["RUSTC_WRAPPER", "DYLD_INSERT_LIBRARIES", "CC"])
def test_only_the_pins_may_be_given_before_the_command(tmp_path: Path, name: str) -> None:
    result = _run(tmp_path, f"{name}=/tmp/other", "/usr/bin/env")
    assert result.returncode == 2
    assert f"{name} may not be given" in result.stderr


def test_the_command_s_arguments_are_passed_as_they_are(tmp_path: Path) -> None:
    result = _run(tmp_path, "/bin/echo", "a b", "--flag=x y")
    assert result.stdout == "a b --flag=x y\n"


def test_the_command_s_exit_status_is_the_script_s(tmp_path: Path) -> None:
    assert _run(tmp_path, "/bin/sh", "-c", "exit 7").returncode == 7


def test_no_command_is_an_error(tmp_path: Path) -> None:
    result = subprocess.run(
        ["/bin/bash", str(SCRIPT)],
        env={"PATH": "/usr/bin:/bin", "RUNNER_TEMP": str(tmp_path), "UV_BIN": "/x/uv"},
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 2


@pytest.mark.parametrize("missing", ["RUNNER_TEMP", "UV_BIN"])
def test_it_stops_where_the_job_did_not_say_where_things_are(tmp_path: Path, missing: str) -> None:
    env = {"PATH": "/usr/bin:/bin", "RUNNER_TEMP": str(tmp_path), "UV_BIN": "/x/uv"}
    del env[missing]
    result = subprocess.run(
        ["/bin/bash", str(SCRIPT), "/usr/bin/env"], env=env, capture_output=True, text=True
    )
    assert result.returncode == 2
    assert missing in result.stderr


@pytest.mark.parametrize("uv", ["uv", "bin/uv", "../uv"])
def test_uv_must_be_given_by_its_whole_path(tmp_path: Path, uv: str) -> None:
    """A relative one would put a folder of the caller's choosing on the path."""
    result = _run(tmp_path, uv=uv)
    assert result.returncode == 2
    assert "UV_BIN" in result.stderr
