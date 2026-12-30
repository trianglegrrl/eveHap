//! `evehap._core`, the compiled part of eveHap.
//!
//! Packaging only so far (TASKS.md R11): the module says which crate version it was built
//! from, and nothing in eveHap calls it. `docs/design/rust-core.md` has what comes next.

use pyo3::prelude::*;

/// The version of the crate this module was built from, as Cargo spells it
/// (`X.Y.Z-rc.N` where Python writes `X.Y.ZrcN`).
const VERSION: &str = env!("CARGO_PKG_VERSION");

#[pymodule]
mod _core {
    use pyo3::prelude::*;

    /// The version of the crate this module was built from, as Cargo spells it.
    #[pyfunction]
    fn version() -> &'static str {
        super::VERSION
    }
}

#[cfg(test)]
mod tests {
    use super::VERSION;

    #[test]
    fn the_version_is_the_workspace_version() {
        let manifest = include_str!("../../../Cargo.toml");
        let line = format!("version = \"{VERSION}\"");
        assert!(
            manifest.lines().any(|l| l == line),
            "{line} not in Cargo.toml"
        );
    }
}
