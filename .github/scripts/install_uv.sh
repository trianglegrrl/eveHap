#!/bin/bash
# Install uv for release.yml's macos job (TASKS.md R11), which builds the published macOS
# wheel on a machine that outlives the job. Run through clean_env.sh, which puts the folder
# this unpacks into, RUNNER_TEMP/uv, on the path before the system's.
#
# uv is the file from uv's own release archive for the version given, and the archive is
# refused unless its sha256 is the one given (the release publishes it beside the archive,
# as <archive>.sha256). No action installs it: one would resolve "latest" and may hand back
# a copy from the runner's tool cache unchecked. The uv used afterwards is checked to be the
# one just unpacked and to report the version stated.
#
# Needs: PINNED_UV_VERSION, PINNED_UV_SHA256, RUNNER_TEMP.
# tests/test_release_wheels.py runs it with a stand-in download.
set -euo pipefail
: "${PINNED_UV_VERSION:?}" "${PINNED_UV_SHA256:?}" "${RUNNER_TEMP:?}"

name=uv-aarch64-apple-darwin
archive="https://github.com/astral-sh/uv/releases/download/$PINNED_UV_VERSION/$name.tar.gz"
curl --proto '=https' --proto-redir '=https' --tlsv1.2 -fsSL \
  -o "$RUNNER_TEMP/$name.tar.gz" "$archive"
echo "$PINNED_UV_SHA256  $RUNNER_TEMP/$name.tar.gz" | shasum -a 256 -c -
# a folder already there is not this job's: stop, do not unpack over it
mkdir "$RUNNER_TEMP/uv"
tar -xzf "$RUNNER_TEMP/$name.tar.gz" -C "$RUNNER_TEMP/uv" --strip-components 1 "$name/uv"
test "$(command -v uv)" = "$RUNNER_TEMP/uv/uv"
installed=$(uv --version)
echo "$installed"
case "$installed" in
  "uv $PINNED_UV_VERSION" | "uv $PINNED_UV_VERSION "*) ;;
  *) echo "the archive's uv is not version $PINNED_UV_VERSION"; exit 1 ;;
esac
