//! The node scorer (TASKS.md R12, `docs/design/rust-core.md`, "The scorer piece").
//!
//! What `KulczynskiScorer._node_scores` and `score_all` do in `evehap/core/scorer.py`, for
//! every node of a tree at once: each node's Kulczynski score and the number of its
//! expected events the sample evaluated, then the ranking. Nothing here knows Python: the
//! binding is in `lib.rs`.
//!
//! Every score must equal the Python one to the last bit of its f64 ("What equal means").
//! So each sum adds a node's weights one at a time in the order they were given, with a
//! plain `+=`; nothing is fused into a multiply-add, vectorised or reordered; the weights
//! are the ones Python computed; and the division, the 0.5 factor and the clamp are
//! written as `_table_score` writes them.

use std::cmp::Ordering;
use std::fmt;
use std::ops::Range;

/// Why a table or a sample was refused. Each becomes a Python `ValueError`.
#[derive(Debug, PartialEq)]
pub enum Error {
    /// A node's state is placed outside the informative states.
    Place {
        node: String,
        place: usize,
        informative: usize,
    },
    /// A sample's list has not one answer for each informative state.
    Length {
        what: &'static str,
        given: usize,
        informative: usize,
    },
    /// The tree has a node that expects nothing and the sample came without the
    /// reference evidence that scores it.
    NoReferenceEvidence { node: String },
    /// The tie tolerance is not a finite number of at least zero.
    Tolerance(f64),
    /// A score to rank is not a finite number.
    Score { name: String, score: f64 },
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Error::Place {
                node,
                place,
                informative,
            } => write!(
                f,
                "node {node}: a state is at place {place}, and there are {informative} \
                 informative states"
            ),
            Error::Length {
                what,
                given,
                informative,
            } => write!(
                f,
                "{what} has {given} entries, and there are {informative} informative states"
            ),
            Error::NoReferenceEvidence { node } => write!(
                f,
                "node {node} expects nothing and no reference evidence was given to score it"
            ),
            Error::Tolerance(value) => write!(
                f,
                "the tie tolerance must be a finite number of at least 0, got {value}"
            ),
            Error::Score { name, score } => {
                write!(f, "node {name}: the score {score} cannot be ranked")
            }
        }
    }
}

impl std::error::Error for Error {}

/// One expected state of a node as it is scored: its place among the sorted informative
/// states, its weight, and whether it is the first state of its event (TASKS.md A34).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct State {
    pub place: usize,
    pub weight: f64,
    pub first: bool,
}

/// A node as `KulczynskiScorer._tables` gives it: name, path length, states in scoring
/// order.
#[derive(Debug, Clone, PartialEq)]
pub struct Node {
    pub name: String,
    pub path_length: u64,
    pub states: Vec<State>,
}

/// One sample: its answer for every informative state, in their sorted order.
#[derive(Debug, Clone, Copy)]
pub struct Sample<'a> {
    /// Whether the sample carries each state; `None` where it cannot tell.
    pub carried: &'a [Option<bool>],
    /// The weight in the sample of each state it has as a variant.
    pub in_sample: &'a [Option<f64>],
    /// The informative weight of all the sample's variants.
    pub weight_sample_all: f64,
    /// `_reference_evidence`'s answer, for a node that expects nothing: the share of the
    /// covered informative weight seen in the reference state, and the number covered.
    pub reference: Option<(f64, u64)>,
}

/// A node to rank: its score, evaluated count, path length and name.
#[derive(Debug, Clone, Copy)]
pub struct Entry<'a> {
    pub score: f64,
    pub evaluated: u64,
    pub path_length: u64,
    pub name: &'a str,
}

/// A sample's scores.
#[derive(Debug, Clone, PartialEq)]
pub struct Scored {
    /// Every node's score, in the tables' order.
    pub scores: Vec<f64>,
    /// Every node's evaluated count, in the tables' order.
    pub evaluated: Vec<u64>,
    /// The nodes that score above zero, best first: (the node's index, its tie group).
    pub ranked: Vec<(usize, u64)>,
}

/// A tree's nodes as they are scored, held for a process.
#[derive(Debug)]
pub struct Tables {
    names: Vec<String>,
    path_lengths: Vec<u64>,
    /// Where each node's states are in `states`.
    ranges: Vec<Range<usize>>,
    states: Vec<State>,
    informative: usize,
    tie_tolerance: f64,
    /// The first node that expects nothing, if any.
    expects_nothing: Option<usize>,
}

impl Tables {
    /// The tables of `nodes`, over `informative` informative states, ranked with ties
    /// within `tie_tolerance`.
    pub fn new(nodes: Vec<Node>, informative: usize, tie_tolerance: f64) -> Result<Self, Error> {
        check_tolerance(tie_tolerance)?;
        let mut tables = Tables {
            names: Vec::with_capacity(nodes.len()),
            path_lengths: Vec::with_capacity(nodes.len()),
            ranges: Vec::with_capacity(nodes.len()),
            states: Vec::with_capacity(nodes.iter().map(|node| node.states.len()).sum()),
            informative,
            tie_tolerance,
            expects_nothing: None,
        };
        for (index, node) in nodes.into_iter().enumerate() {
            if let Some(state) = node.states.iter().find(|s| s.place >= informative) {
                return Err(Error::Place {
                    node: node.name,
                    place: state.place,
                    informative,
                });
            }
            if node.states.is_empty() && tables.expects_nothing.is_none() {
                tables.expects_nothing = Some(index);
            }
            let start = tables.states.len();
            tables.states.extend(node.states);
            tables.ranges.push(start..tables.states.len());
            tables.names.push(node.name);
            tables.path_lengths.push(node.path_length);
        }
        Ok(tables)
    }

    /// The number of nodes.
    pub fn len(&self) -> usize {
        self.names.len()
    }

    /// Whether some node expects nothing, so a sample must bring its reference evidence.
    pub fn expects_nothing(&self) -> bool {
        self.expects_nothing.is_some()
    }

    /// Every node's score and evaluated count for `sample`, and the scoring nodes ranked.
    pub fn score(&self, sample: &Sample<'_>) -> Result<Scored, Error> {
        self.check(sample)?;
        let mut scores = Vec::with_capacity(self.len());
        let mut evaluated = Vec::with_capacity(self.len());
        for range in &self.ranges {
            let states = self.states.get(range.clone()).unwrap_or(&[]);
            let (score, count) = node_score(states, sample);
            scores.push(score);
            evaluated.push(count);
        }
        let mut scoring = Vec::new();
        let mut entries = Vec::new();
        for (index, (&score, &count)) in scores.iter().zip(&evaluated).enumerate() {
            // As Python's `score > 0`: a score that is not a number does not score
            if score > 0.0 {
                scoring.push(index);
                entries.push(Entry {
                    score,
                    evaluated: count,
                    path_length: self.path_lengths[index],
                    name: &self.names[index],
                });
            }
        }
        let ranked = rank(&entries, self.tie_tolerance)?
            .into_iter()
            .map(|(entry, group)| (scoring[entry], group))
            .collect();
        Ok(Scored {
            scores,
            evaluated,
            ranked,
        })
    }

    fn check(&self, sample: &Sample<'_>) -> Result<(), Error> {
        for (what, given) in [
            ("carried", sample.carried.len()),
            ("in_sample", sample.in_sample.len()),
        ] {
            if given != self.informative {
                return Err(Error::Length {
                    what,
                    given,
                    informative: self.informative,
                });
            }
        }
        match (self.expects_nothing, sample.reference) {
            (Some(index), None) => Err(Error::NoReferenceEvidence {
                node: self.names[index].clone(),
            }),
            _ => Ok(()),
        }
    }
}

/// `KulczynskiScorer._table_score` for one node: its score and evaluated count.
///
/// `sample` has been checked against the tables, so every place is within its lists; a
/// place outside them reads as a state the sample cannot tell.
fn node_score(states: &[State], sample: &Sample<'_>) -> (f64, u64) {
    let haplogroup_weight;
    let mut evaluated: u64 = 0;
    if states.is_empty() {
        let (evidence, covered) = sample.reference.unwrap_or((0.0, 0));
        if evidence == 0.0 {
            return (0.0, covered);
        }
        haplogroup_weight = evidence;
        evaluated = covered;
    } else {
        let mut weight_expected = 0.0_f64;
        let mut weight_found = 0.0_f64;
        // whether the event the state belongs to is already evaluated
        let mut counted = false;
        for state in states {
            if state.first {
                counted = false;
            }
            let Some(carries) = sample.carried.get(state.place).copied().flatten() else {
                continue;
            };
            if !counted {
                evaluated += 1;
                counted = true;
            }
            weight_expected += state.weight;
            if carries {
                weight_found += state.weight;
            }
        }
        if weight_expected == 0.0 {
            return (0.0, evaluated);
        }
        haplogroup_weight = weight_found / weight_expected;
    }
    let sample_weight = if sample.weight_sample_all > 0.0 {
        let mut weight_found_sample = 0.0_f64;
        for state in states {
            if let Some(weight) = sample.in_sample.get(state.place).copied().flatten() {
                weight_found_sample += weight;
            }
        }
        weight_found_sample / sample.weight_sample_all
    } else {
        haplogroup_weight
    };
    (clamp(0.5 * (haplogroup_weight + sample_weight)), evaluated)
}

/// Python's `max(0.0, min(1.0, score))`, for every f64: `min` and `max` give their first
/// argument unless the second is smaller or larger, so a score that is not a number
/// comes out as 1.0 and a negative zero as 0.0.
fn clamp(score: f64) -> f64 {
    let capped = if score < 1.0 { score } else { 1.0 };
    if capped > 0.0 {
        capped
    } else {
        0.0
    }
}

fn check_tolerance(tie_tolerance: f64) -> Result<(), Error> {
    if tie_tolerance.is_finite() && tie_tolerance >= 0.0 {
        Ok(())
    } else {
        Err(Error::Tolerance(tie_tolerance))
    }
}

/// `score_all`'s order for `entries`: (the entry's index, its tie group), best first.
///
/// As Python does it: sorted by score, highest first; grouped as `tie_groups` of
/// `evehap/core/backoff.py` groups them, a group being every score within the tolerance
/// of the group's highest; then ordered by group, more evaluated first, shorter path
/// first, name. Both sorts are stable, as Python's are.
pub fn rank(entries: &[Entry<'_>], tie_tolerance: f64) -> Result<Vec<(usize, u64)>, Error> {
    check_tolerance(tie_tolerance)?;
    if let Some(entry) = entries.iter().find(|entry| !entry.score.is_finite()) {
        return Err(Error::Score {
            name: entry.name.to_string(),
            score: entry.score,
        });
    }
    let mut order: Vec<usize> = (0..entries.len()).collect();
    order.sort_by(|&a, &b| {
        entries[b]
            .score
            .partial_cmp(&entries[a].score)
            .unwrap_or(Ordering::Equal)
    });
    let mut ranked: Vec<(usize, u64)> = Vec::with_capacity(order.len());
    let mut group: u64 = 0;
    let mut top = f64::INFINITY;
    for (position, &index) in order.iter().enumerate() {
        let score = entries[index].score;
        if top - score > tie_tolerance {
            top = score;
            // the first score always starts a group, numbered 0 as in Python
            if position > 0 {
                group += 1;
            }
        }
        ranked.push((index, group));
    }
    ranked.sort_by(|&(a, group_a), &(b, group_b)| {
        let (a, b) = (&entries[a], &entries[b]);
        group_a
            .cmp(&group_b)
            .then(b.evaluated.cmp(&a.evaluated))
            .then(a.path_length.cmp(&b.path_length))
            .then(a.name.cmp(b.name))
    });
    Ok(ranked)
}

#[cfg(test)]
mod tests {
    //! Expected values are worked by hand from the formula in `_table_score`:
    //! score = 0.5 * (found / expected + found in sample / sample weight), over the
    //! states the sample can tell.
    use super::*;

    fn state(place: usize, weight: f64, first: bool) -> State {
        State {
            place,
            weight,
            first,
        }
    }

    fn node(name: &str, path_length: u64, states: Vec<State>) -> Node {
        Node {
            name: name.to_string(),
            path_length,
            states,
        }
    }

    fn sample<'a>(
        carried: &'a [Option<bool>],
        in_sample: &'a [Option<f64>],
        weight_sample_all: f64,
    ) -> Sample<'a> {
        Sample {
            carried,
            in_sample,
            weight_sample_all,
            reference: None,
        }
    }

    fn entry(name: &str, score: f64, evaluated: u64, path_length: u64) -> Entry<'_> {
        Entry {
            score,
            evaluated,
            path_length,
            name,
        }
    }

    /// One node expecting states 0 (weight 2), 1 (weight 6) and 2 (weight 8).
    fn three_states() -> Tables {
        let states = vec![
            state(0, 2.0, true),
            state(1, 6.0, true),
            state(2, 8.0, true),
        ];
        Tables::new(vec![node("A", 2, states)], 3, 1e-9).unwrap()
    }

    #[test]
    fn a_node_scores_half_of_its_found_share_plus_the_sample_s_explained_share() {
        // found 2 + 6 of 16 expected: 0.5; the sample's 8 of its 10: 0.8; mean 0.65
        let carried = [Some(true), Some(true), Some(false)];
        let in_sample = [Some(2.0), Some(6.0), None];
        let scored = three_states()
            .score(&sample(&carried, &in_sample, 10.0))
            .unwrap();
        assert_eq!(scored.scores, vec![0.65]);
    }

    #[test]
    fn a_state_the_sample_cannot_tell_is_left_out_of_the_expected_weight() {
        // state 2 unknown: found 2 of 8 expected: 0.25; the sample's 2 of 4: 0.5; mean 0.375
        let carried = [Some(true), Some(false), None];
        let in_sample = [Some(2.0), None, None];
        let scored = three_states()
            .score(&sample(&carried, &in_sample, 4.0))
            .unwrap();
        assert_eq!(scored.scores, vec![0.375]);
    }

    #[test]
    fn the_evaluated_count_is_the_states_the_sample_can_tell() {
        let carried = [Some(true), Some(false), None];
        let in_sample = [Some(2.0), None, None];
        let scored = three_states()
            .score(&sample(&carried, &in_sample, 4.0))
            .unwrap();
        assert_eq!(scored.evaluated, vec![2]);
    }

    #[test]
    fn the_states_of_one_event_are_evaluated_once() {
        // states 0 and 1 are one event (the second is not a first state), state 2 another
        let states = vec![
            state(0, 3.0, true),
            state(1, 3.0, false),
            state(2, 8.0, true),
        ];
        let tables = Tables::new(vec![node("A", 2, states)], 3, 1e-9).unwrap();
        let carried = [Some(true), Some(true), Some(true)];
        let in_sample = [Some(3.0), Some(3.0), Some(8.0)];
        let scored = tables.score(&sample(&carried, &in_sample, 14.0)).unwrap();
        assert_eq!(scored.evaluated, vec![2]);
    }

    #[test]
    fn an_event_whose_first_state_cannot_be_told_is_still_evaluated_once() {
        let states = vec![state(0, 3.0, true), state(1, 3.0, false)];
        let tables = Tables::new(vec![node("A", 2, states)], 2, 1e-9).unwrap();
        let carried = [None, Some(true)];
        let in_sample = [None, Some(3.0)];
        let scored = tables.score(&sample(&carried, &in_sample, 3.0)).unwrap();
        assert_eq!(scored.evaluated, vec![1]);
    }

    #[test]
    fn a_node_none_of_whose_states_can_be_told_scores_nothing() {
        let carried = [None, None, None];
        let in_sample = [None, None, None];
        let scored = three_states()
            .score(&sample(&carried, &in_sample, 4.0))
            .unwrap();
        assert_eq!(scored.scores, vec![0.0]);
    }

    #[test]
    fn a_node_that_scores_nothing_is_not_ranked() {
        let carried = [None, None, None];
        let in_sample = [None, None, None];
        let scored = three_states()
            .score(&sample(&carried, &in_sample, 4.0))
            .unwrap();
        assert_eq!(scored.ranked, vec![]);
    }

    #[test]
    fn a_sample_with_no_variant_weight_scores_a_node_by_its_found_share_alone() {
        // found 2 of 16 expected: 0.125, and the sample's share is taken as the same
        let carried = [Some(true), Some(false), Some(false)];
        let in_sample = [None, None, None];
        let scored = three_states()
            .score(&sample(&carried, &in_sample, 0.0))
            .unwrap();
        assert_eq!(scored.scores, vec![0.125]);
    }

    #[test]
    fn a_score_above_one_is_clamped_to_one() {
        // found 16 of 16: 1.0; the sample's 16 of 8: 2.0; mean 1.5
        let carried = [Some(true), Some(true), Some(true)];
        let in_sample = [Some(2.0), Some(6.0), Some(8.0)];
        let scored = three_states()
            .score(&sample(&carried, &in_sample, 8.0))
            .unwrap();
        assert_eq!(scored.scores, vec![1.0]);
    }

    #[test]
    fn clamp_is_python_s_max_of_zero_and_min_of_one() {
        // max(0.0, min(1.0, x)) in Python for each: nan gives 1.0, -0.0 gives 0.0
        let given = [f64::NAN, -0.0, -1.0, 0.25, 1.0, 2.0];
        let clamped: Vec<u64> = given.iter().map(|&x| clamp(x).to_bits()).collect();
        let expected: Vec<u64> = [1.0_f64, 0.0, 0.0, 0.25, 1.0, 1.0]
            .iter()
            .map(|x| x.to_bits())
            .collect();
        assert_eq!(clamped, expected);
    }

    #[test]
    fn sums_add_one_weight_at_a_time_in_the_order_given() {
        // (0.1 + 0.2) + 0.3 is 0.6000000000000001 where 0.1 + (0.2 + 0.3) is 0.6. With
        // nothing found the score is half the sample's share, 0.6000000000000001 / 1.0,
        // and halving is exact: 0.30000000000000004, not 0.3
        let states = vec![
            state(0, 0.1, true),
            state(1, 0.2, true),
            state(2, 0.3, true),
        ];
        let tables = Tables::new(vec![node("A", 2, states)], 3, 1e-9).unwrap();
        let carried = [Some(false), Some(false), Some(false)];
        let in_sample = [Some(0.1), Some(0.2), Some(0.3)];
        let scored = tables.score(&sample(&carried, &in_sample, 1.0)).unwrap();
        assert_eq!(
            scored.scores[0].to_bits(),
            0.300_000_000_000_000_04_f64.to_bits()
        );
    }

    fn with_a_node_that_expects_nothing() -> Tables {
        Tables::new(vec![node("rCRS", 9, vec![])], 2, 1e-9).unwrap()
    }

    #[test]
    fn a_node_that_expects_nothing_scores_by_the_reference_evidence() {
        // evidence 0.75, and with no state the sample's share is 0 of 4: mean 0.375
        let carried = [Some(false), Some(false)];
        let in_sample = [None, None];
        let given = Sample {
            reference: Some((0.75, 2)),
            ..sample(&carried, &in_sample, 4.0)
        };
        let scored = with_a_node_that_expects_nothing().score(&given).unwrap();
        assert_eq!(scored.scores, vec![0.375]);
    }

    #[test]
    fn a_node_that_expects_nothing_is_evaluated_on_the_covered_states() {
        let carried = [Some(false), Some(false)];
        let in_sample = [None, None];
        let given = Sample {
            reference: Some((0.75, 2)),
            ..sample(&carried, &in_sample, 4.0)
        };
        let scored = with_a_node_that_expects_nothing().score(&given).unwrap();
        assert_eq!(scored.evaluated, vec![2]);
    }

    #[test]
    fn no_reference_evidence_scores_the_node_that_expects_nothing_at_zero() {
        let carried = [None, None];
        let in_sample = [None, None];
        let given = Sample {
            reference: Some((0.0, 0)),
            ..sample(&carried, &in_sample, 4.0)
        };
        let scored = with_a_node_that_expects_nothing().score(&given).unwrap();
        assert_eq!(scored.scores, vec![0.0]);
    }

    #[test]
    fn a_tree_with_a_node_that_expects_nothing_says_so() {
        assert!(with_a_node_that_expects_nothing().expects_nothing());
    }

    #[test]
    fn a_tree_whose_nodes_all_expect_something_says_so() {
        assert!(!three_states().expects_nothing());
    }

    #[test]
    fn a_sample_without_reference_evidence_is_refused_where_a_node_expects_nothing() {
        let carried = [None, None];
        let in_sample = [None, None];
        let refused = with_a_node_that_expects_nothing().score(&sample(&carried, &in_sample, 4.0));
        assert_eq!(
            refused,
            Err(Error::NoReferenceEvidence {
                node: "rCRS".to_string()
            })
        );
    }

    #[test]
    fn a_state_placed_outside_the_informative_states_is_refused() {
        let refused = Tables::new(vec![node("A", 2, vec![state(3, 1.0, true)])], 3, 1e-9);
        assert_eq!(
            refused.err(),
            Some(Error::Place {
                node: "A".to_string(),
                place: 3,
                informative: 3
            })
        );
    }

    #[test]
    fn a_short_list_of_answers_is_refused() {
        let carried = [Some(true), Some(true)];
        let in_sample = [None, None, None];
        let refused = three_states().score(&sample(&carried, &in_sample, 4.0));
        assert_eq!(
            refused,
            Err(Error::Length {
                what: "carried",
                given: 2,
                informative: 3
            })
        );
    }

    #[test]
    fn a_long_list_of_sample_weights_is_refused() {
        let carried = [Some(true), Some(true), None];
        let in_sample = [None, None, None, None];
        let refused = three_states().score(&sample(&carried, &in_sample, 4.0));
        assert_eq!(
            refused,
            Err(Error::Length {
                what: "in_sample",
                given: 4,
                informative: 3
            })
        );
    }

    #[test]
    fn a_tolerance_that_is_not_a_number_is_refused() {
        let refused = Tables::new(vec![], 0, f64::NAN);
        assert!(matches!(refused, Err(Error::Tolerance(_))));
    }

    #[test]
    fn a_score_that_is_not_finite_is_not_ranked() {
        let refused = rank(&[entry("A", f64::INFINITY, 1, 1)], 1e-9);
        assert_eq!(
            refused,
            Err(Error::Score {
                name: "A".to_string(),
                score: f64::INFINITY
            })
        );
    }

    #[test]
    fn the_higher_score_ranks_first() {
        let ranked = rank(&[entry("A", 0.5, 1, 1), entry("B", 0.75, 1, 1)], 1e-9).unwrap();
        assert_eq!(ranked, vec![(1, 0), (0, 1)]);
    }

    #[test]
    fn scores_within_the_tolerance_go_to_the_node_with_more_evaluated() {
        let ranked = rank(
            &[entry("A", 0.75 + 5e-10, 3, 1), entry("B", 0.75, 5, 1)],
            1e-9,
        )
        .unwrap();
        assert_eq!(ranked, vec![(1, 0), (0, 0)]);
    }

    #[test]
    fn tied_nodes_of_equal_evidence_go_to_the_shorter_path() {
        let ranked = rank(&[entry("A", 0.75, 4, 3), entry("B", 0.75, 4, 2)], 1e-9).unwrap();
        assert_eq!(ranked, vec![(1, 0), (0, 0)]);
    }

    #[test]
    fn tied_nodes_of_equal_evidence_and_path_are_ordered_by_name() {
        let ranked = rank(&[entry("B", 0.75, 4, 2), entry("A", 0.75, 4, 2)], 1e-9).unwrap();
        assert_eq!(ranked, vec![(1, 0), (0, 0)]);
    }

    #[test]
    fn a_group_is_measured_from_its_highest_score_not_chained() {
        // 1.2, 0.6 and 0 tolerances above the base: the third is within the tolerance of
        // the second but not of the first, which heads the group, so it starts the next
        let ranked = rank(
            &[
                entry("A", 0.75 + 1.2e-9, 1, 1),
                entry("B", 0.75 + 0.6e-9, 1, 1),
                entry("C", 0.75, 9, 1),
            ],
            1e-9,
        )
        .unwrap();
        assert_eq!(ranked, vec![(0, 0), (1, 0), (2, 1)]);
    }

    #[test]
    fn names_are_ordered_by_code_point_as_python_orders_strings() {
        // "Z" (U+005A) sorts before "a" (U+0061), and "é" (U+00E9) after both
        let ranked = rank(
            &[
                entry("é", 0.75, 1, 1),
                entry("a", 0.75, 1, 1),
                entry("Z", 0.75, 1, 1),
            ],
            1e-9,
        )
        .unwrap();
        assert_eq!(ranked, vec![(2, 0), (1, 0), (0, 0)]);
    }

    #[test]
    fn a_tree_s_nodes_are_ranked_by_their_own_scores() {
        // A finds 1 of its 2 states (score 0.5 * (0.5 + 0.5)), B both of its (1.0)
        let nodes = vec![
            node("A", 2, vec![state(0, 1.0, true), state(2, 1.0, true)]),
            node("B", 3, vec![state(0, 1.0, true), state(1, 1.0, true)]),
        ];
        let tables = Tables::new(nodes, 3, 1e-9).unwrap();
        let carried = [Some(true), Some(true), Some(false)];
        let in_sample = [Some(1.0), Some(1.0), None];
        let scored = tables.score(&sample(&carried, &in_sample, 2.0)).unwrap();
        assert_eq!(scored.ranked, vec![(1, 0), (0, 1)]);
    }
}
