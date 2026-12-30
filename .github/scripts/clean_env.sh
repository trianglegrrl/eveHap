#!/bin/bash
# Run a command with an environment made here, not the one this script was given
# (TASKS.md R11). release.yml's macos job runs the toolchain install and the build of the
# published wheel through it: the runner is a standing machine, and a variable left in its
# environment (a compiler wrapper, a linker, another download server, a library to
# preload) would otherwise reach rustup, cargo, maturin or uv.
#
# The command sees only the variables set below. Every folder is under the job's temp
# folder, RUNNER_TEMP, which the runner empties; PATH is the job's own cargo, the folder of
# the job's own uv (UV_BIN, its whole path: where install_uv.sh unpacks the release it
# checked) and the system's folders. Nothing is passed through from the caller but
# RUNNER_TEMP itself.
#
# Before the command, NAME=VALUE may be given as with env(1), for the values the workflow
# states beside the step that fetches each tool: RUSTUP_VERSION and RUSTUP_INIT_SHA256,
# PINNED_UV_VERSION and PINNED_UV_SHA256. No other name is taken, and none that is set below.
#
# Usage: RUNNER_TEMP=DIR UV_BIN=/path/to/uv bash clean_env.sh [NAME=VALUE...] COMMAND [ARG...]
# tests/test_clean_env.py runs it.
set -euo pipefail

usage() {
  echo "$1" >&2
  echo "usage: RUNNER_TEMP=DIR UV_BIN=/path/to/uv bash clean_env.sh [NAME=VALUE...] COMMAND [ARG...]" >&2
  exit 2
}

test -n "${RUNNER_TEMP:-}" || usage "RUNNER_TEMP is not set: the job's temp folder"
test -n "${UV_BIN:-}" || usage "UV_BIN is not set: the whole path of the job's own uv"
case "$UV_BIN" in
  /*/uv) ;;
  *) usage "UV_BIN must be the whole path of uv, not '$UV_BIN'" ;;
esac
case "$UV_BIN" in
  *..*) usage "UV_BIN must be the whole path of uv, not '$UV_BIN'" ;;
esac

temp="$RUNNER_TEMP"
clean=(
  "PATH=$temp/cargo/bin:${UV_BIN%/*}:/usr/bin:/bin:/usr/sbin:/sbin"
  "HOME=$temp/home"
  "XDG_CONFIG_HOME=$temp/home/.config"
  "TMPDIR=$temp/tmp"
  "RUNNER_TEMP=$temp"
  "CARGO_HOME=$temp/cargo"
  "RUSTUP_HOME=$temp/rustup"
  # the machine may have a rustup of its own; this one is installed beside it, not over it
  "RUSTUP_INIT_SKIP_PATH_CHECK=yes"
  "UV_CACHE_DIR=$temp/uv-cache"
  "UV_PYTHON_INSTALL_DIR=$temp/uv-python"
  "UV_PYTHON_PREFERENCE=only-managed"
  "UV_NO_CONFIG=1"
  # maturin passes it to cargo: Cargo.lock as it is, or no build
  "MATURIN_PEP517_ARGS=--locked"
  # the wheel's platform tag; maturin's own default for arm64, stated so nothing else sets it
  "MACOSX_DEPLOYMENT_TARGET=11.0"
)

given=()
while test $# -gt 0; do
  case "$1" in
    RUSTUP_VERSION=* | RUSTUP_INIT_SHA256=*) given+=("$1") ;;
    PINNED_UV_VERSION=* | PINNED_UV_SHA256=*) given+=("$1") ;;
    [A-Za-z_]*=*)
      name="${1%%=*}"
      case "$name" in *[!A-Za-z0-9_]*) break ;; esac
      for set_here in "${clean[@]}"; do
        if test "${set_here%%=*}" = "$name"; then
          usage "$name is set by this script and may not be given"
        fi
      done
      usage "$name may not be given: only the pins of rustup and of uv"
      ;;
    *) break ;;
  esac
  shift
done
test $# -gt 0 || usage "no command"

# by its whole path: the caller's PATH is not searched, here or by the command
/bin/mkdir -p "$temp/home/.config" "$temp/tmp"
exec /usr/bin/env -i "${clean[@]}" ${given[@]+"${given[@]}"} "$@"
