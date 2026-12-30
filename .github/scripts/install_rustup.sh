#!/bin/bash
# Install rustup, and with it the compiler rust-toolchain.toml pins, for release.yml's macos
# job (TASKS.md R11). Run through clean_env.sh, which sets CARGO_HOME and RUSTUP_HOME under
# the job's temp folder and puts that cargo first on the path.
#
# rustup-init is the file from rustup's release archive for the version given, refused
# unless its sha256 is the one given (static.rust-lang.org publishes it beside the file).
# No installer is piped into a shell, and the rustup and cargo used afterwards are checked
# to be the ones just installed, whatever else the machine has. The compiler's own files
# are checked by rustup against its channel's list, not against a hash stated here.
#
# Needs: RUSTUP_VERSION, RUSTUP_INIT_SHA256, RUNNER_TEMP, CARGO_HOME; run from the checkout.
# tests/test_release_wheels.py runs it with a stand-in download.
set -euo pipefail
: "${RUSTUP_VERSION:?}" "${RUSTUP_INIT_SHA256:?}" "${RUNNER_TEMP:?}" "${CARGO_HOME:?}"

archive="https://static.rust-lang.org/rustup/archive/$RUSTUP_VERSION/aarch64-apple-darwin/rustup-init"
curl --proto '=https' --tlsv1.2 -fsSL -o "$RUNNER_TEMP/rustup-init" "$archive"
echo "$RUSTUP_INIT_SHA256  $RUNNER_TEMP/rustup-init" | shasum -a 256 -c -
chmod +x "$RUNNER_TEMP/rustup-init"
"$RUNNER_TEMP/rustup-init" -y --no-modify-path --profile minimal --default-toolchain none
test "$(command -v rustup)" = "$CARGO_HOME/bin/rustup"
rustup toolchain install
test "$(command -v cargo)" = "$CARGO_HOME/bin/cargo"
cargo --version
