//! `evehap._core`, the compiled part of eveHap.
//!
//! The module says which crate version it was built from (TASKS.md R11) and scores a
//! sample against every node of a tree (R12, `scorer.rs`). This file is the boundary with
//! Python: it checks what Python hands over and turns every refusal into a `ValueError` or
//! a `TypeError`, so nothing Python passes can panic. `docs/design/rust-core.md` has the
//! design.

mod scorer;

use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyBytes, PyFloat, PyList, PyString};

/// The version of the crate this module was built from, as Cargo spells it
/// (`X.Y.Z-rc.N` where Python writes `X.Y.ZrcN`).
const VERSION: &str = env!("CARGO_PKG_VERSION");

/// A node as `KulczynskiScorer._tables` gives it: its name, its path length, and each
/// scored state as (place, weight, whether it is the first state of its event).
type NodeTable<'py> = (Bound<'py, PyString>, u64, Vec<(usize, f64, bool)>);

/// What `Scorer.score` returns: the ranked (name, score) pairs, then, as native-endian
/// bytes, every node's score (f64) and evaluated count (u64) in the tables' order, and
/// each ranked node's index and tie group (u64 each) in ranked order.
type Scores<'py> = (
    Bound<'py, PyList>,
    Bound<'py, PyBytes>,
    Bound<'py, PyBytes>,
    Bound<'py, PyBytes>,
    Bound<'py, PyBytes>,
);

fn refused(error: scorer::Error) -> PyErr {
    PyValueError::new_err(error.to_string())
}

/// A sample's answers, `True`, `False` or `None` for each informative state.
fn carried_answers(carried: &Bound<'_, PyList>) -> PyResult<Vec<Option<bool>>> {
    let mut answers = Vec::with_capacity(carried.len());
    for (index, item) in carried.iter().enumerate() {
        if item.is_none() {
            answers.push(None);
        } else if let Ok(answer) = item.cast::<PyBool>() {
            answers.push(Some(answer.is_true()));
        } else {
            return Err(PyTypeError::new_err(format!(
                "carried[{index}] is neither True, False nor None"
            )));
        }
    }
    Ok(answers)
}

/// A sample's weight for each informative state, a float or `None`.
fn sample_weights(in_sample: &Bound<'_, PyList>) -> PyResult<Vec<Option<f64>>> {
    let mut weights = Vec::with_capacity(in_sample.len());
    for (index, item) in in_sample.iter().enumerate() {
        if item.is_none() {
            weights.push(None);
        } else if let Ok(weight) = item.cast::<PyFloat>() {
            weights.push(Some(weight.value()));
        } else {
            return Err(PyTypeError::new_err(format!(
                "in_sample[{index}] is neither a float nor None"
            )));
        }
    }
    Ok(weights)
}

fn u64_bytes(values: impl Iterator<Item = u64>) -> Vec<u8> {
    values.flat_map(u64::to_ne_bytes).collect()
}

/// A tree's nodes as they are scored, built once a process from
/// `KulczynskiScorer._tables()` and never pickled (`evehap/core/native_scorer.py`).
#[pyclass(frozen, module = "evehap._core")]
struct Scorer {
    tables: scorer::Tables,
    /// The tree's own name objects, in the tables' order, to hand back
    names: Vec<Py<PyString>>,
}

#[pymethods]
impl Scorer {
    /// `tables` is `KulczynskiScorer._tables()`, `informative` the number of informative
    /// states their places index, `tie_tolerance` the back-off's `TIE_TOLERANCE`.
    #[new]
    fn new(tables: Vec<NodeTable<'_>>, informative: usize, tie_tolerance: f64) -> PyResult<Self> {
        let mut names = Vec::with_capacity(tables.len());
        let mut nodes = Vec::with_capacity(tables.len());
        for (name, path_length, states) in tables {
            nodes.push(scorer::Node {
                name: name.to_str()?.to_owned(),
                path_length,
                states: states
                    .into_iter()
                    .map(|(place, weight, first)| scorer::State {
                        place,
                        weight,
                        first,
                    })
                    .collect(),
            });
            names.push(name.unbind());
        }
        let tables = scorer::Tables::new(nodes, informative, tie_tolerance).map_err(refused)?;
        Ok(Scorer { tables, names })
    }

    /// Whether some node expects nothing, so `score` needs `reference`.
    #[getter]
    fn expects_nothing(&self) -> bool {
        self.tables.expects_nothing()
    }

    /// The number of nodes.
    fn __len__(&self) -> usize {
        self.tables.len()
    }

    /// Score one sample against every node.
    ///
    /// `carried` and `in_sample` hold the sample's answer and its weight for each
    /// informative state; `weight_sample_all` is its total informative weight;
    /// `reference` is `_reference_evidence`'s answer, needed if a node expects nothing.
    #[pyo3(signature = (carried, in_sample, weight_sample_all, reference=None))]
    fn score<'py>(
        &self,
        py: Python<'py>,
        carried: &Bound<'py, PyList>,
        in_sample: &Bound<'py, PyList>,
        weight_sample_all: f64,
        reference: Option<(f64, u64)>,
    ) -> PyResult<Scores<'py>> {
        let carried = carried_answers(carried)?;
        let in_sample = sample_weights(in_sample)?;
        let sample = scorer::Sample {
            carried: &carried,
            in_sample: &in_sample,
            weight_sample_all,
            reference,
        };
        let scored = self.tables.score(&sample).map_err(refused)?;
        let ranked = PyList::empty(py);
        for &(index, _) in &scored.ranked {
            let (Some(name), Some(&score)) = (self.names.get(index), scored.scores.get(index))
            else {
                return Err(PyValueError::new_err("a ranked node is not in the tables"));
            };
            ranked.append((name.bind(py), score))?;
        }
        let scores: Vec<u8> = scored
            .scores
            .iter()
            .flat_map(|score| score.to_ne_bytes())
            .collect();
        let evaluated = u64_bytes(scored.evaluated.iter().copied());
        let order = u64_bytes(scored.ranked.iter().map(|&(index, _)| index as u64));
        let groups = u64_bytes(scored.ranked.iter().map(|&(_, group)| group));
        Ok((
            ranked,
            PyBytes::new(py, &scores),
            PyBytes::new(py, &evaluated),
            PyBytes::new(py, &order),
            PyBytes::new(py, &groups),
        ))
    }
}

#[pymodule]
mod _core {
    use pyo3::exceptions::PyValueError;
    use pyo3::prelude::*;

    use super::scorer;

    #[pymodule_export]
    use super::Scorer;

    /// The version of the crate this module was built from, as Cargo spells it.
    #[pyfunction]
    fn version() -> &'static str {
        super::VERSION
    }

    /// `score_all`'s order for nodes scored as given: for each (score, evaluated count,
    /// path length, name), best first, (its index in `scored`, its tie group).
    #[pyfunction]
    fn rank(
        scored: Vec<(f64, u64, u64, String)>,
        tie_tolerance: f64,
    ) -> PyResult<Vec<(usize, u64)>> {
        let entries: Vec<scorer::Entry<'_>> = scored
            .iter()
            .map(|(score, evaluated, path_length, name)| scorer::Entry {
                score: *score,
                evaluated: *evaluated,
                path_length: *path_length,
                name,
            })
            .collect();
        scorer::rank(&entries, tie_tolerance).map_err(|e| PyValueError::new_err(e.to_string()))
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
