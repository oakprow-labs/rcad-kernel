//! New vertices (docs/plan.md P5-22).
//!
//! The tolerance is `2^-10` mm and coordinates are whole numbers or multiples
//! of it, so that a test can stand exactly at a limit and one ulp each side.
//! Where the boxes cross is found by a second method, `brute_force`, that
//! uses nothing of `kernel` or `intersect`.

mod lying;
mod near;

use super::merge::{Group, Node, join};
use super::*;
use crate::locate_solid::tests::bodies::stored;
use crate::{EntityRef, Kind};
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Frame, Line, Plane, Vector3};
use nurbs::{KnotVector, NurbsCurve};
use std::collections::{BTreeMap, BTreeSet};
use test_bodies::placements::{Placements, Rng};
use test_bodies::{block, cylinder};
use topology::{IdSource, StableId};

const T: f64 = 1.0 / 1024.0;

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn id(n: u64) -> StableId {
    StableId::new(n).unwrap()
}

// --- joining -----------------------------------------------------------------

/// A vertex of operand `side`.
fn old(side: usize, n: u64, at: Point3) -> Node {
    let mut of = [None; 2];
    of[side] = Some(EntityRef::vertex(id(n)));
    Node {
        at,
        stored: None,
        old: Some(side),
        of,
        reach: vec![(at, None)],
    }
}

/// A point where an edge of the first meets a face of the second.
fn hit(n: u64, at: Point3) -> Node {
    Node {
        at,
        stored: None,
        old: None,
        of: [
            Some(EntityRef::edge(id(n))),
            Some(EntityRef::face(id(n + 100))),
        ],
        reach: vec![(at, None)],
    }
}

fn joined(nodes: &[Node]) -> Vec<Group> {
    join(nodes, tolerance()).unwrap()
}

fn fault(nodes: &[Node]) -> BooleanFault {
    match join(nodes, tolerance()) {
        Err(NewVertexError::Fault(fault)) => fault,
        other => panic!("not a fault: {other:?}"),
    }
}

/// A, B halfway, and C at `(3 k, 4 k)`: `5 k` from A.
fn chain(k: f64) -> [Node; 3] {
    let c = p(3.0 * k, 4.0 * k, 0.0);
    let b = p(c.x / 2.0, c.y / 2.0, 0.0);
    [hit(1, p(0.0, 0.0, 0.0)), hit(2, b), hit(3, c)]
}

#[test]
fn a_chain_joins_only_if_its_ends_are_strictly_within_the_tolerance() {
    // A tolerance of 5 units, so that C is exactly at it for one unit.
    let k = 1.0 / 8192.0;
    let tolerance = Tolerance::new(5.0 * k, 1e-11).unwrap();
    let under = join(&chain(k - k / 1024.0), tolerance).unwrap();
    assert_eq!(under[0].members, [0, 1, 2]);
    for k in [k, k + k / 1024.0] {
        assert!(
            matches!(join(&chain(k), tolerance),
                Err(NewVertexError::Fault(BooleanFault::AmbiguousVertices { vertices }))
                    if vertices.len() == 6),
            "{k}"
        );
    }
}

#[test]
fn the_end_of_a_chain_exactly_at_the_tolerance_is_apart() {
    let line = |far: f64| {
        [
            hit(1, p(0.0, 0.0, 0.0)),
            hit(2, p(far / 2.0, 0.0, 0.0)),
            hit(3, p(far, 0.0, 0.0)),
        ]
    };
    assert_eq!(joined(&line(T.next_down())).len(), 1);
    for far in [T, T.next_up()] {
        assert!(matches!(
            fault(&line(far)),
            BooleanFault::AmbiguousVertices { .. }
        ));
    }
}

#[test]
fn points_join_past_an_unrelated_point_that_sorts_between_them() {
    let nodes = [
        hit(1, p(0.0, 0.0, 0.0)),
        hit(2, p(T / 4.0, 1.0, 0.0)),
        hit(3, p(T / 2.0, 0.0, 0.0)),
    ];
    let found: Vec<Vec<usize>> = joined(&nodes).into_iter().map(|g| g.members).collect();
    assert_eq!(found, [vec![0, 2], vec![1]]);
}

#[test]
fn a_chain_of_points_joins_whichever_of_its_sets_were_made_first() {
    // A and C are near, B and C are near, A and B are apart; C sorts last, so
    // C meets the set of A and then the set of B, two sets that already exist.
    let nodes = [
        old(0, 1, p(0.0, 0.6 * T, 0.0)),
        old(0, 2, p(0.1 * T, -0.6 * T, 0.0)),
        old(0, 3, p(0.2 * T, 0.0, 0.0)),
    ];
    assert_eq!(
        fault(&nodes),
        BooleanFault::AmbiguousVertices {
            vertices: vec![
                EntityRef::vertex(id(1)),
                EntityRef::vertex(id(2)),
                EntityRef::vertex(id(3)),
            ]
        }
    );
}

#[test]
fn a_vertex_does_not_take_the_stored_tolerance_of_an_edge() {
    let mut on_edge = hit(2, p(0.0, 0.0, 0.0));
    on_edge.stored = Some(5.0 * T);
    let nodes = [old(0, 1, p(0.0, 0.0, 0.0)), on_edge];
    assert_eq!(joined(&nodes)[0].tolerance, None);
}

#[test]
fn an_old_position_is_taken_and_the_first_operands_before_the_second() {
    let nodes = [
        hit(1, p(0.0, 0.0, 0.0)),
        old(1, 2, p(T / 4.0, 0.0, 0.0)),
        old(0, 3, p(T / 2.0, 0.0, 0.0)),
    ];
    assert_eq!(joined(&nodes)[0].at, nodes[2].at);
    assert_eq!(joined(&nodes[..2])[0].at, nodes[1].at);
    assert_eq!(joined(&nodes[..2])[0].tolerance, None);
}

#[test]
fn points_without_a_vertex_take_the_least_of_their_positions() {
    let nodes = [hit(1, p(T / 2.0, 0.0, 0.0)), hit(2, p(0.0, 0.0, 0.0))];
    assert_eq!(joined(&nodes)[0].at, nodes[1].at);
}

#[test]
fn the_guard_band_holds_with_the_second_operands_vertex_to_the_left() {
    let at = |far: f64| {
        [
            old(1, 2, p(0.0, 0.0, 0.0)),
            old(0, 1, p(60.0 * T, far, 0.0)),
        ]
    };
    let exact = 80.0 * T;
    for far in [exact.next_down(), exact] {
        assert!(matches!(
            fault(&at(far)),
            BooleanFault::GuardBandViolation { first, second, .. }
                if first == EntityRef::vertex(id(1)) && second == EntityRef::vertex(id(2))
        ));
    }
    assert_eq!(joined(&at(exact.next_up())).len(), 2);
}

#[test]
fn a_guard_band_violation_reports_the_distance() {
    let nodes = [
        old(0, 1, p(0.0, 0.0, 0.0)),
        old(1, 2, p(60.0 * T, 80.0 * T, 0.0)),
    ];
    assert!(matches!(
        fault(&nodes),
        BooleanFault::GuardBandViolation { distance, .. } if distance == 100.0 * T
    ));
}

#[test]
fn the_guard_band_looks_past_a_vertex_that_sorts_between_the_pair() {
    let nodes = [
        old(0, 1, p(0.0, 0.0, 0.0)),
        old(0, 2, p(10.0 * T, 1.0, 0.0)),
        old(1, 3, p(50.0 * T, 0.0, 0.0)),
    ];
    assert!(matches!(
        fault(&nodes),
        BooleanFault::GuardBandViolation { first, second, .. }
            if first == EntityRef::vertex(id(1)) && second == EntityRef::vertex(id(3))
    ));
}

#[test]
fn the_guard_band_holds_exactly_at_its_width_along_x() {
    let at = |far: f64| [old(0, 1, p(0.0, 0.0, 0.0)), old(1, 2, p(far, 0.0, 0.0))];
    let limit = 100.0 * T;
    for far in [limit.next_down(), limit] {
        assert!(
            matches!(fault(&at(far)), BooleanFault::GuardBandViolation { .. }),
            "{far}"
        );
    }
    assert_eq!(joined(&at(limit.next_up())).len(), 2);
}

#[test]
fn a_joined_vertex_brings_both_its_operands_to_the_guard_band() {
    let nodes = [
        old(0, 1, p(0.0, 0.0, 0.0)),
        old(1, 2, p(0.0, 0.0, 0.0)),
        old(0, 3, p(50.0 * T, 0.0, 0.0)),
    ];
    assert!(matches!(
        fault(&nodes),
        BooleanFault::GuardBandViolation { first, second, .. }
            if first == EntityRef::vertex(id(3)) && second == EntityRef::vertex(id(2))
    ));
}

#[test]
fn a_guard_band_violation_names_the_least_entity_of_a_joined_vertex() {
    let nodes = [
        hit(2, p(0.0, 0.0, 0.0)),
        hit(1, p(0.0, 0.0, 0.0)),
        hit(3, p(2.0 * T, 0.0, 0.0)),
    ];
    assert!(matches!(
        fault(&nodes),
        BooleanFault::GuardBandViolation { first, second, .. }
            if first == EntityRef::edge(id(1)) && second == EntityRef::face(id(103))
    ));
}

#[test]
fn an_infinite_guard_band_holds_every_pair_of_the_two_operands() {
    let tolerance = Tolerance::new(1e307, 1e-11).unwrap();
    let nodes = [old(0, 1, p(0.0, 0.0, 0.0)), old(1, 2, p(5e307, 0.0, 0.0))];
    assert!(matches!(
        join(&nodes, tolerance),
        Err(NewVertexError::Fault(BooleanFault::GuardBandViolation { limit, .. }))
            if limit == f64::INFINITY
    ));
}

#[test]
fn vertices_come_out_by_x_then_y_then_z_however_the_nodes_are_stored() {
    let sorted = [
        p(0.0, 0.0, 0.0),
        p(0.0, 0.0, 1.0),
        p(0.0, 1.0, 0.0),
        p(1.0, 0.0, 0.0),
    ];
    for order in [[3, 2, 1, 0], [2, 0, 3, 1], [1, 3, 0, 2]] {
        let nodes = order.map(|i| hit(i as u64 + 1, sorted[i]));
        let found: Vec<Point3> = joined(&nodes).iter().map(|group| group.at).collect();
        assert_eq!(found, sorted, "{order:?}");
    }
}

#[test]
fn an_end_within_the_stored_tolerance_of_its_edge_does_not_loosen_the_vertex() {
    let end = 2.0 * T;
    let needed = |stored: f64| {
        let mut first = old(0, 1, p(0.0, 0.0, 0.0));
        first.reach.push((p(end, 0.0, 0.0), Some(stored)));
        joined(&[first])[0].tolerance
    };
    assert_eq!(needed(end.next_up()), None);
    for stored in [end, end.next_down()] {
        assert_eq!(needed(stored), Some(end.next_up()), "{stored}");
    }
}

#[test]
fn a_fault_names_the_old_vertices_and_not_the_edges_and_faces() {
    let nodes = [
        old(0, 1, p(0.0, 0.0, 0.0)),
        hit(2, p(T / 2.0, 0.0, 0.0)),
        hit(3, p(T, 0.0, 0.0)),
    ];
    assert_eq!(
        fault(&nodes),
        BooleanFault::AmbiguousVertices {
            vertices: vec![EntityRef::vertex(id(1))]
        }
    );
}

#[test]
fn an_end_whose_rounded_length_is_the_growth_limit_is_covered_by_the_limit() {
    let limit = tolerance().max_entity_linear();
    // Strictly closer than the limit, but its length rounds to it.
    let end = p(1.464836425817871e-7, 0.009765624998901377, 0.0);
    let mut first = old(0, 1, p(0.0, 0.0, 0.0));
    first.reach.push((end, None));
    assert_eq!(joined(&[first])[0].tolerance, Some(limit));
}

/// The second operand's vertex `near` from the first's, whose stored tolerance
/// is the limit, with an edge that ends `end` from the first's vertex.
fn loose(end: f64) -> [Node; 2] {
    let limit = tolerance().max_entity_linear();
    let mut second = old(1, 2, p(8.0 * T, 0.0, 0.0));
    second.stored = Some(limit);
    second.reach = vec![(second.at, Some(limit)), (p(end, 0.0, 0.0), None)];
    [old(0, 1, p(0.0, 0.0, 0.0)), second]
}

#[test]
fn a_tolerance_at_the_growth_limit_passes_and_one_over_does_not() {
    let limit = tolerance().max_entity_linear();
    assert_eq!(joined(&loose(0.0))[0].tolerance, Some(limit));
    // The end must be strictly within the vertex's tolerance.
    assert_eq!(joined(&loose(limit.next_down()))[0].tolerance, Some(limit));
    for end in [limit, limit.next_up()] {
        assert_eq!(
            fault(&loose(end)),
            BooleanFault::ToleranceExceeded {
                from: vec![EntityRef::vertex(id(1)), EntityRef::vertex(id(2))]
            },
            "{end}"
        );
    }
}

#[test]
fn an_end_beyond_the_tolerance_loosens_the_vertex_to_just_past_it() {
    let mut first = old(0, 1, p(0.0, 0.0, 0.0));
    first.reach.push((p(3.0 * T, 4.0 * T, 0.0), None));
    let found = joined(&[first])[0].tolerance.unwrap();
    assert_eq!(found, (5.0 * T).next_up());
}

#[test]
fn the_farthest_end_sets_the_tolerance_whichever_end_comes_last() {
    let loosened = |ends: [f64; 2]| {
        let mut first = old(0, 1, p(0.0, 0.0, 0.0));
        first.reach.push((p(ends[0], 0.0, 0.0), None));
        first.reach.push((p(ends[1], 0.0, 0.0), None));
        joined(&[first])[0].tolerance
    };
    let far = (5.0 * T).next_up();
    assert_eq!(loosened([5.0 * T, 3.0 * T]), Some(far));
    assert_eq!(loosened([3.0 * T, 5.0 * T]), Some(far));
}

#[test]
fn points_of_the_two_operands_must_be_over_the_guard_band_apart() {
    let at = |far: f64| {
        [
            old(0, 1, p(0.0, 0.0, 0.0)),
            old(1, 2, p(60.0 * T, far, 0.0)),
        ]
    };
    let exact = 80.0 * T;
    for far in [exact.next_down(), exact] {
        assert!(matches!(
            fault(&at(far)),
            BooleanFault::GuardBandViolation { first, second, limit, .. }
                if first == EntityRef::vertex(id(1))
                    && second == EntityRef::vertex(id(2))
                    && limit == 100.0 * T
        ));
    }
    assert_eq!(joined(&at(exact.next_up())).len(), 2);
}

#[test]
fn a_point_that_is_not_finite_beside_another_is_reported_before_any_fault_is_judged() {
    let limit = tolerance().max_entity_linear();
    for y in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut nodes = loose(limit).to_vec();
        nodes.extend([hit(3, p(1.0, 0.0, 0.0)), hit(4, p(1.0, y, 0.0))]);
        assert_eq!(
            join(&nodes, tolerance()),
            Err(NewVertexError::Geometry(GeometryError::Overflow)),
            "{y}"
        );
    }
}

#[test]
fn a_node_that_is_not_finite_is_an_overflow_though_it_lists_nothing_to_reach() {
    for y in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut lone = hit(1, p(0.0, y, 0.0));
        lone.reach.clear();
        assert_eq!(
            join(&[lone], tolerance()),
            Err(NewVertexError::Geometry(GeometryError::Overflow)),
            "{y}"
        );
    }
}

#[test]
fn a_vertex_covers_the_point_of_a_node_that_lists_nothing_to_reach() {
    let mut wide = hit(1, p(0.0, 0.0, 0.0));
    wide.stored = Some(5.0 * T);
    wide.reach = vec![(wide.at, wide.stored)];
    let mut bare = hit(2, p(3.0 * T, 0.0, 0.0));
    bare.reach.clear();
    let found = joined(&[wide, bare]);
    assert_eq!(found[0].members, [0, 1]);
    assert_eq!(found[0].tolerance, Some((3.0 * T).next_up()));
}

/// The nodes in each of the six orders that they can be stored in.
fn in_every_order(nodes: [Node; 3]) -> Vec<[Node; 3]> {
    [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ]
    .map(|order| order.map(|i| nodes[i].clone()))
    .to_vec()
}

/// What a fault names where no node is a vertex of an operand.
fn every_entity(nodes: &[Node]) -> Vec<EntityRef> {
    let mut found: Vec<EntityRef> = nodes
        .iter()
        .flat_map(|n| n.of.into_iter().flatten())
        .collect();
    found.sort();
    found
}

#[test]
fn a_chain_is_found_whichever_of_its_points_is_stored_first() {
    let line = |end: f64| {
        [
            hit(1, p(0.0, 0.0, 0.0)),
            hit(2, p(end / 2.0, 0.0, 0.0)),
            hit(3, p(end, 0.0, 0.0)),
        ]
    };
    for nodes in in_every_order(line(T.next_down())) {
        let found = joined(&nodes);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].members, [0, 1, 2]);
    }
    for end in [T, T.next_up()] {
        for nodes in in_every_order(line(end)) {
            assert_eq!(
                fault(&nodes),
                BooleanFault::AmbiguousVertices {
                    vertices: every_entity(&nodes)
                },
                "{end}"
            );
        }
    }
}

#[test]
fn a_point_near_two_that_are_apart_is_found_whichever_is_stored_first() {
    // A is within the tolerance of B and of C, which are apart from each other.
    let nodes = [
        hit(1, p(0.0, 0.0, 0.0)),
        hit(2, p(0.1 * T, 0.6 * T, 0.0)),
        hit(3, p(0.2 * T, -0.6 * T, 0.0)),
    ];
    for nodes in in_every_order(nodes) {
        assert_eq!(
            fault(&nodes),
            BooleanFault::AmbiguousVertices {
                vertices: every_entity(&nodes)
            }
        );
    }
}

#[test]
fn points_join_whichever_order_a_far_point_between_them_is_stored_in() {
    let nodes = [
        hit(1, p(0.0, 0.0, 0.0)),
        hit(2, p(5.0, 0.0, 0.0)),
        hit(3, p(T / 2.0, 0.0, 0.0)),
    ];
    for nodes in in_every_order(nodes) {
        let found: Vec<Vec<f64>> = joined(&nodes)
            .iter()
            .map(|group| {
                let mut xs: Vec<f64> = group.members.iter().map(|&i| nodes[i].at.x).collect();
                xs.sort_by(f64::total_cmp);
                xs
            })
            .collect();
        assert_eq!(found, [vec![0.0, T / 2.0], vec![5.0]]);
    }
}

#[test]
fn the_larger_of_two_tolerances_decides_whichever_node_is_first() {
    let mut wide = old(0, 1, p(0.0, 0.0, 0.0));
    wide.stored = Some(5.0 * T);
    wide.reach = vec![(wide.at, wide.stored)];
    for x in [3.0 * T, -3.0 * T] {
        let point = hit(2, p(x, 0.0, 0.0));
        for nodes in [[wide.clone(), point.clone()], [point, wide.clone()]] {
            let found = joined(&nodes);
            assert_eq!(found.len(), 1, "{x}");
            assert_eq!(found[0].tolerance, Some(5.0 * T), "{x}");
        }
    }
}

#[test]
fn the_ends_are_measured_from_the_vertex_and_not_from_a_point_that_joined_it() {
    // From the point at 0.5 T the end is 0.75 T away; from the vertex 1.25 T.
    let mut point = hit(2, p(0.5 * T, 0.0, 0.0));
    point.reach.push((p(1.25 * T, 0.0, 0.0), None));
    let vertex = old(0, 1, p(0.0, 0.0, 0.0));
    for nodes in [[vertex.clone(), point.clone()], [point, vertex]] {
        let found = joined(&nodes);
        assert_eq!(found.len(), 1);
        assert_eq!(found[0].at, p(0.0, 0.0, 0.0));
        assert_eq!(found[0].tolerance, Some((1.25 * T).next_up()));
    }
}

#[test]
fn the_guard_band_is_measured_between_the_vertices_and_not_between_their_first_points() {
    // The vertices are at 0.5 T and 100.5 T: exactly the band apart. The point
    // at 0 that joined the first is 100.5 T from the second.
    let nodes = [
        hit(1, p(0.0, 0.0, 0.0)),
        old(0, 2, p(0.5 * T, 0.0, 0.0)),
        old(1, 3, p(100.5 * T, 0.0, 0.0)),
    ];
    for nodes in in_every_order(nodes) {
        assert!(
            matches!(
                fault(&nodes),
                BooleanFault::GuardBandViolation { second, distance, limit, .. }
                    if second == EntityRef::vertex(id(3))
                        && distance == 100.0 * T
                        && limit == 100.0 * T
            ),
            "{nodes:?}"
        );
    }
}

/// Numbers from a linear congruential generator.
struct Random(u64);

impl Random {
    fn below(&mut self, n: u64) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 33) % n
    }

    fn shuffle<E>(&mut self, items: &mut [E]) {
        for i in (1..items.len()).rev() {
            items.swap(i, self.below(i as u64 + 1) as usize);
        }
    }
}

/// One whole unit of the brute force, in millimetres: an eighth of `T`.
const UNIT: f64 = T / 8.0;
/// The tolerance, the growth limit and the guard band, in units.
const TOL: i64 = 8;
const GROWTH: i64 = 80;
const BAND: i64 = 800;

/// A node on a lattice of whole units, so that its distances are integers.
#[derive(Debug, Clone)]
struct Spec {
    id: u64,
    at: [i64; 3],
    stored: Option<i64>,
    old: Option<usize>,
    on: [bool; 2],
    end: Option<([i64; 3], Option<i64>)>,
}

fn lattice(c: [i64; 3]) -> Point3 {
    p(c[0] as f64 * UNIT, c[1] as f64 * UNIT, c[2] as f64 * UNIT)
}

fn millimetres(units: Option<i64>) -> Option<f64> {
    units.map(|k| k as f64 * UNIT)
}

fn node(spec: &Spec) -> Node {
    let at = lattice(spec.at);
    let entity = |side: usize| match spec.old {
        Some(_) => EntityRef::vertex(id(spec.id)),
        None if side == 0 => EntityRef::edge(id(spec.id)),
        None => EntityRef::face(id(spec.id + 1000)),
    };
    let stored = millimetres(spec.stored);
    let mut reach = vec![(at, stored)];
    reach.extend(
        spec.end
            .map(|(end, stored)| (lattice(end), millimetres(stored))),
    );
    Node {
        at,
        stored,
        old: spec.old,
        of: [0, 1].map(|side| spec.on[side].then(|| entity(side))),
        reach,
    }
}

fn stored_units(random: &mut Random) -> Option<i64> {
    match random.below(10) {
        0..=4 => None,
        5..=7 => Some(TOL + random.below(9) as i64),
        8 => Some(TOL + random.below(33) as i64),
        _ => Some(TOL + random.below(77) as i64),
    }
}

/// Nodes in one cluster of the first operand, or in two clusters about the
/// guard band apart, one for each operand.
fn random_specs(random: &mut Random, two_operands: bool) -> Vec<Spec> {
    let count = 2 + random.below(6);
    let spread = [4, 8, 14][random.below(3) as usize];
    let farthest = [12, 40, 90][random.below(3) as usize];
    let gap = 770 + random.below(60) as i64;
    (1..=count)
        .map(|id| {
            let side = if two_operands {
                random.below(2) as usize
            } else {
                0
            };
            let mut at = [0; 3];
            for c in &mut at {
                *c = random.below(spread + 1) as i64;
            }
            at[0] += side as i64 * gap;
            let old = match random.below(8) {
                0..=2 => Some(side),
                3 if two_operands => Some(1 - side),
                _ => None,
            };
            let mut on = [side == 0, side == 1];
            if let Some(operand) = old {
                on = [operand == 0, operand == 1];
            } else if two_operands && random.below(8) == 0 {
                on = [true, true];
            }
            let end = (random.below(2) == 0).then(|| {
                let mut end = at;
                for c in &mut end {
                    *c += random.below(2 * farthest + 1) as i64 - farthest as i64;
                }
                let stored = (random.below(4) == 0).then(|| TOL + random.below(17) as i64);
                (end, stored)
            });
            Spec {
                id,
                at,
                stored: stored_units(random),
                old,
                on,
                end,
            }
        })
        .collect()
}

fn squared(a: [i64; 3], b: [i64; 3]) -> i64 {
    (0..3).map(|k| (a[k] - b[k]).pow(2)).sum()
}

/// What the nodes of `specs[members]` are named by in a fault.
fn named(specs: &[Spec], members: &[usize]) -> Vec<EntityRef> {
    let of = |vertices_only: bool| {
        let mut found: Vec<EntityRef> = members
            .iter()
            .filter(|&&i| specs[i].old.is_some() || !vertices_only)
            .flat_map(|&i| node(&specs[i]).of.into_iter().flatten())
            .collect();
        found.sort();
        found.dedup();
        found
    };
    let vertices = of(true);
    if vertices.is_empty() {
        of(false)
    } else {
        vertices
    }
}

#[derive(Debug)]
struct Want {
    members: Vec<usize>,
    at: [i64; 3],
    tolerance: Option<f64>,
}

/// The vertices of `specs`, found by looking at every pair and every end with
/// whole numbers, or the fault that comes first.
fn by_every_pair(specs: &[Spec]) -> Result<Vec<Want>, BooleanFault> {
    let count = specs.len();
    let strictly = |spec: &Spec| spec.stored.unwrap_or(0).max(TOL);
    let near = |i: usize, j: usize| {
        let wider = strictly(&specs[i]).max(strictly(&specs[j]));
        squared(specs[i].at, specs[j].at) < wider * wider
    };

    // Each node is put in a chain by the first node that reaches it.
    let mut taken = vec![false; count];
    let mut chains: Vec<Vec<usize>> = Vec::new();
    for first in 0..count {
        if taken[first] {
            continue;
        }
        taken[first] = true;
        let mut members = vec![first];
        let mut next = 0;
        while next < members.len() {
            let i = members[next];
            next += 1;
            for j in (0..count)
                .filter(|&j| !taken[j] && near(i, j))
                .collect::<Vec<_>>()
            {
                taken[j] = true;
                members.push(j);
            }
        }
        members.sort_unstable();
        chains.push(members);
    }
    for members in &chains {
        let apart = members
            .iter()
            .any(|&i| members.iter().any(|&j| i != j && !near(i, j)));
        if apart {
            return Err(BooleanFault::AmbiguousVertices {
                vertices: named(specs, members),
            });
        }
    }

    let mut wants = Vec::new();
    for members in chains {
        let best = |&&i: &&usize| (specs[i].old.unwrap_or(2), specs[i].at);
        let at = specs[*members.iter().min_by_key(best).unwrap()].at;
        let mut tolerance: Option<f64> = None;
        let mut over = false;
        let mut need = |value: f64| tolerance = Some(tolerance.map_or(value, |t| t.max(value)));
        for &i in &members {
            let spec = &specs[i];
            if let (Some(_), Some(stored)) = (spec.old, spec.stored) {
                over |= stored > GROWTH;
                need(stored as f64 * UNIT);
            }
            for (point, stored) in [Some((spec.at, spec.stored)), spec.end]
                .into_iter()
                .flatten()
            {
                let gap = squared(at, point);
                let limit = stored.unwrap_or(0).max(TOL);
                if gap >= limit * limit {
                    over |= gap >= GROWTH * GROWTH;
                    need((gap as f64).sqrt() * UNIT);
                }
            }
        }
        if over {
            return Err(BooleanFault::ToleranceExceeded {
                from: named(specs, &members),
            });
        }
        wants.push(Want {
            members,
            at,
            tolerance,
        });
    }
    wants.sort_by_key(|want| want.at);

    let side_name = |want: &Want, side: usize| {
        want.members
            .iter()
            .filter_map(|&i| node(&specs[i]).of[side])
            .min()
    };
    for (i, a) in wants.iter().enumerate() {
        for b in &wants[i + 1..] {
            let pair = match (
                side_name(a, 0),
                side_name(b, 1),
                side_name(a, 1),
                side_name(b, 0),
            ) {
                (Some(first), Some(second), _, _) | (_, _, Some(second), Some(first)) => {
                    (first, second)
                }
                _ => continue,
            };
            let gap = squared(a.at, b.at);
            if gap <= BAND * BAND {
                return Err(BooleanFault::GuardBandViolation {
                    first: pair.0,
                    second: pair.1,
                    distance: (gap as f64).sqrt() * UNIT,
                    limit: BAND as f64 * UNIT,
                });
            }
        }
    }
    Ok(wants)
}

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-13 * b.abs()
}

/// How `join` and the brute force came out, after checking that they agree.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Outcome {
    Joined,
    Ambiguous,
    Exceeded,
    Band,
}

fn agree(specs: &[Spec]) -> Outcome {
    let nodes: Vec<Node> = specs.iter().map(node).collect();
    let found = join(&nodes, tolerance());
    let want = by_every_pair(specs);
    let same = match (&found, &want) {
        (Ok(found), Ok(want)) => {
            found.len() == want.len()
                && found.iter().zip(want).all(|(found, want)| {
                    found.members == want.members
                        && found.at == lattice(want.at)
                        && match (found.tolerance, want.tolerance) {
                            (None, None) => true,
                            (Some(found), Some(want)) => close(found, want),
                            _ => false,
                        }
                })
        }
        (
            Err(NewVertexError::Fault(BooleanFault::GuardBandViolation {
                first,
                second,
                distance,
                limit,
            })),
            Err(BooleanFault::GuardBandViolation {
                first: want_first,
                second: want_second,
                distance: want_distance,
                limit: want_limit,
            }),
        ) => {
            first == want_first
                && second == want_second
                && limit == want_limit
                && close(*distance, *want_distance)
        }
        (Err(NewVertexError::Fault(found)), Err(want)) => found == want,
        _ => false,
    };
    assert!(same, "{found:?} against {want:?}\nfor {specs:#?}");
    match want {
        Ok(_) => Outcome::Joined,
        Err(BooleanFault::AmbiguousVertices { .. }) => Outcome::Ambiguous,
        Err(BooleanFault::ToleranceExceeded { .. }) => Outcome::Exceeded,
        Err(_) => Outcome::Band,
    }
}

#[test]
fn joining_agrees_with_a_brute_force_on_whole_numbers_whichever_way_the_nodes_are_stored() {
    let mut random = Random(0x2545_F491_4F6C_DD1D);
    let mut seen = [0usize; 4];
    let mut merged = 0;
    for case in 0..20_000 {
        let mut specs = random_specs(&mut random, case % 2 == 1);
        let outcome = agree(&specs);
        seen[outcome as usize] += 1;
        if outcome == Outcome::Joined {
            merged += by_every_pair(&specs)
                .unwrap()
                .iter()
                .filter(|want| want.members.len() > 1)
                .count();
        }
        random.shuffle(&mut specs);
        assert_eq!(agree(&specs), outcome);
    }
    assert!(
        seen.iter().all(|&n| n >= 1000) && merged >= 3000,
        "{seen:?} {merged}"
    );
}

#[test]
fn the_guard_band_skips_two_vertices_of_one_operand() {
    let nodes = [old(0, 1, p(0.0, 0.0, 0.0)), old(0, 2, p(2.0 * T, 0.0, 0.0))];
    assert_eq!(joined(&nodes).len(), 2);
}

#[test]
fn a_curve_runs_along_a_surface_up_to_one_over_the_guard_band() {
    let limit = 0.01_f64;
    for slope in [0.0, limit.next_down(), limit, -limit] {
        assert!(runs_along(slope), "{slope}");
    }
    assert!(!runs_along(limit.next_up()));
}

fn frame_at(origin: Point3) -> Frame {
    let [z, x] = [Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0)];
    Frame::new(origin, z, x, tolerance()).unwrap()
}

/// What `check_lying` says of the edge of `standing` at the height of the top
/// of an 8 mm cube that is a `C`, lying in that top.
fn lying_in_the_top<C: 'static>(standing: &Body, curved: bool) -> Result<(), NewVertexError> {
    let low = frame_at(p(0.0, 0.0, 0.0));
    let cube = block([8.0; 3], &low, tolerance()).unwrap().body;
    let ids = topology::IdSource::new();
    let mut first = Body::new(ids.clone());
    first.copy_from_with_new_ids(&cube).unwrap();
    let mut second = Body::new(ids);
    second.copy_from_with_new_ids(standing).unwrap();
    let shapes = [Shape::new(&first).unwrap(), Shape::new(&second).unwrap()];
    let (&face, _) = shapes[0]
        .faces
        .iter()
        .find(|&(_, &face)| {
            let surface = first.faces().get(face).unwrap().surface();
            let plane = surface.as_any().downcast_ref::<Plane>().unwrap();
            plane.frame().origin().z == 8.0 && plane.frame().z_axis().z.abs() == 1.0
        })
        .unwrap();
    let (&edge, _) = shapes[1]
        .edges
        .iter()
        .find(|&(_, bound)| {
            let curve = second.edges().get(bound.handle).unwrap().curve();
            let domain = curve.domain();
            let start = curve.evaluate(domain.start()).unwrap();
            curve.as_any().is::<C>() && start.z == 8.0
        })
        .unwrap();
    check_lying(&shapes, &[], &[(1, edge, face)], tolerance(), curved)
}

#[test]
fn a_rim_lying_in_a_flat_face_goes_on_only_where_curves_are_looked_for() {
    let base = frame_at(p(4.0, 4.0, 8.0));
    let drum = cylinder(2.0, 4.0, &base, tolerance()).unwrap().body;
    assert_eq!(lying_in_the_top::<Circle>(&drum, true), Ok(()));
    assert!(matches!(
        lying_in_the_top::<Circle>(&drum, false),
        Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
    ));
}

#[test]
fn a_spline_edge_lying_in_a_flat_face_is_refused_where_curves_are_looked_for() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let [from, over, to] = [p(6.0, 2.0, 8.0), p(4.0, 8.0, 8.0), p(2.0, 2.0, 8.0)];
    let bow = NurbsCurve::new(knots, vec![from, over, to], vec![1.0; 3]).unwrap();
    let base = Line::between(to, from, tolerance()).unwrap();
    let curves = vec![ProfileCurve::Line(base), ProfileCurve::Spline(bow)];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let up = Vector3::new(0.0, 0.0, 4.0);
    let made = crate::extrude_solid(&profile, up, tolerance(), topology::IdSource::new()).unwrap();
    assert!(matches!(
        lying_in_the_top::<NurbsCurve>(made.body(), true),
        Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
    ));
}

#[test]
fn an_edge_that_a_point_is_on_without_a_hit_of_its_own_is_cut_there() {
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &boxed([4.0; 3], [12.0; 3]));
    let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
    let edge = *shapes[0].edges.keys().next().unwrap();
    let on = *shapes[1].edges.keys().next().unwrap();
    let hit = Hit {
        side: 0,
        edge,
        face: *shapes[1].faces.keys().next().unwrap(),
        parameter: 0.5,
        at: p(0.0, 0.0, 0.0),
        stored: None,
        on_edge: Some((on, 0.25)),
        corner: None,
    };
    let group = Group {
        members: vec![0],
        at: hit.at,
        tolerance: None,
    };
    let vertex = describe(&shapes, &group, &[&hit], Vec::new()).unwrap();
    let cut: Vec<_> = vertex.edges.iter().map(|e| (e.side, e.parameter)).collect();
    assert_eq!(cut, [(Operand::First, 0.5), (Operand::Second, 0.25)]);
    // Two faces at each edge, and the face hit may be one of them.
    assert!(vertex.faces.len() >= 4);
}

#[test]
fn a_vertex_covers_the_point_at_which_it_cuts_an_edge_without_a_hit_of_its_own() {
    let off = 3.0 * T;
    for (stored, needed) in [
        (None, Some(off.next_up())),
        (Some(off), Some(off.next_up())),
        (Some(off.next_up()), None),
    ] {
        let (a, mut b) = pair(&boxed([0.0; 3], [8.0; 3]), &boxed([4.0; 3], [12.0; 3]));
        let (handle, _) = b.edges().iter().next().unwrap();
        b.set_edge_tolerance(handle, stored).unwrap();
        let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
        let curve = b.edges().get(handle).unwrap().curve();
        let along = curve.tangent(4.0, tolerance()).unwrap();
        let aside = if along.x == 0.0 {
            Vector3::new(1.0, 0.0, 0.0)
        } else {
            Vector3::new(0.0, 1.0, 0.0)
        };
        let beside = Hit {
            side: 0,
            edge: *shapes[0].edges.keys().next().unwrap(),
            face: *shapes[1].faces.keys().next().unwrap(),
            parameter: 0.5,
            at: curve.evaluate(4.0).unwrap() + aside * off,
            stored: None,
            on_edge: Some((b.edges().id(handle).unwrap(), 4.0)),
            corner: None,
        };
        let (all, _) = nodes(&shapes, &[beside]).unwrap();
        let found = join(&all, tolerance()).unwrap();
        let group = found.iter().find(|g| g.members.contains(&0)).unwrap();
        assert_eq!(group.tolerance, needed, "{stored:?}");
    }
}

#[test]
fn an_edge_with_two_hits_at_one_vertex_is_listed_once_at_the_lesser_parameter() {
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &boxed([4.0; 3], [12.0; 3]));
    let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
    let hit = |parameter| Hit {
        side: 0,
        edge: *shapes[0].edges.keys().next().unwrap(),
        face: *shapes[1].faces.keys().next().unwrap(),
        parameter,
        at: p(0.0, 0.0, 0.0),
        stored: None,
        on_edge: None,
        corner: None,
    };
    let group = Group {
        members: vec![0, 1],
        at: p(0.0, 0.0, 0.0),
        tolerance: None,
    };
    for hits in [[hit(0.75), hit(0.5)], [hit(0.5), hit(0.75)]] {
        let hits = [&hits[0], &hits[1]];
        let vertex = describe(&shapes, &group, &hits, Vec::new()).unwrap();
        let cut: Vec<f64> = vertex.edges.iter().map(|e| e.parameter).collect();
        assert_eq!(cut, [0.5]);
    }
}

#[test]
fn an_edge_that_ends_at_an_old_vertex_is_listed_at_that_end_whatever_its_points_say() {
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &boxed([4.0; 3], [12.0; 3]));
    let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
    let (&edge, bound) = shapes[0].edges.first_key_value().unwrap();
    let domain = a.edges().get(bound.handle).unwrap().curve().domain();
    for (end, parameter) in [domain.start(), domain.end()].into_iter().enumerate() {
        let hit = Hit {
            side: 0,
            edge,
            face: *shapes[1].faces.keys().next().unwrap(),
            parameter: 0.5 * (domain.start() + domain.end()),
            at: p(0.0, 0.0, 0.0),
            stored: None,
            on_edge: None,
            corner: None,
        };
        let group = Group {
            members: vec![0, 1],
            at: hit.at,
            tolerance: None,
        };
        let old = vec![(0, bound.ends[end])];
        let vertex = describe(&shapes, &group, &[&hit], old).unwrap();
        let listed = vertex.edges.iter().find(|e| e.edge == bound.handle);
        assert_eq!(listed.unwrap().parameter, parameter);
    }
}

#[test]
fn the_parameter_of_an_edge_is_from_its_own_point_and_not_from_one_on_it() {
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &boxed([4.0; 3], [12.0; 3]));
    let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
    let edge = *shapes[0].edges.keys().next().unwrap();
    let other = *shapes[1].edges.keys().next().unwrap();
    let hit = |side: usize, edge, parameter, on_edge| Hit {
        side,
        edge,
        face: *shapes[1 - side].faces.keys().next().unwrap(),
        parameter,
        at: p(0.0, 0.0, 0.0),
        stored: None,
        on_edge,
        corner: None,
    };
    let own = hit(0, edge, 0.5, None);
    let across = hit(1, other, 0.75, Some((edge, 0.25)));
    let group = Group {
        members: vec![0, 1],
        at: own.at,
        tolerance: None,
    };
    let vertex = describe(&shapes, &group, &[&own, &across], Vec::new()).unwrap();
    let cut: Vec<_> = vertex.edges.iter().map(|e| (e.side, e.parameter)).collect();
    assert_eq!(cut, [(Operand::First, 0.5), (Operand::Second, 0.75)]);
}

#[test]
fn a_point_on_an_edge_of_a_face_is_named_by_that_edge_and_not_the_face() {
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &boxed([4.0; 3], [12.0; 3]));
    let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
    let edge = *shapes[0].edges.keys().next().unwrap();
    let on = *shapes[1].edges.keys().next().unwrap();
    let hit = Hit {
        side: 0,
        edge,
        face: *shapes[1].faces.keys().next().unwrap(),
        parameter: 0.5,
        at: p(0.0, 0.0, 0.0),
        stored: None,
        on_edge: Some((on, 0.25)),
        corner: None,
    };
    let node = hit_node(&shapes, &hit).unwrap();
    assert_eq!(
        node.of,
        [Some(EntityRef::edge(edge)), Some(EntityRef::edge(on))]
    );
}

#[test]
fn the_parameter_of_the_point_of_a_spline_edge_nearest_to_a_point_is_found() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = vec![p(0.0, 0.0, 0.0), p(2.0, 4.0, 0.0), p(4.0, 0.0, 0.0)];
    let parabola = NurbsCurve::new(knots, poles, vec![1.0; 3]).unwrap();
    // At 1/4 the parabola is at (1, 3/2), and the point is straight above it.
    let found = parameter_on(&parabola, p(1.0, 1.5, T / 2.0), tolerance()).unwrap();
    assert!((found - 0.25).abs() < T, "{found}");
}

// --- bodies ------------------------------------------------------------------

fn frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, tolerance()).unwrap()
}

fn upright(origin: [f64; 3]) -> Frame {
    let [x, y, z] = origin;
    frame(
        p(x, y, z),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    )
}

fn boxed(low: [f64; 3], high: [f64; 3]) -> Body {
    let size = [0, 1, 2].map(|k| high[k] - low[k]);
    block(size, &upright(low), tolerance()).unwrap().body
}

fn round(radius: f64, height: f64, place: &Frame) -> Body {
    cylinder(radius, height, place, tolerance()).unwrap().body
}

/// The two bodies as copies on one ID source, so that they share no ID.
fn pair(a: &Body, b: &Body) -> (Body, Body) {
    let ids = IdSource::new();
    let mut first = Body::new(ids.clone());
    first.copy_from_with_new_ids(a).unwrap();
    let mut second = Body::new(ids);
    second.copy_from_with_new_ids(b).unwrap();
    (first, second)
}

fn found(first: &Body, second: &Body) -> Vec<NewVertex> {
    new_vertices(first, second, tolerance()).unwrap()
}

fn refused(first: &Body, second: &Body) -> BooleanFault {
    match new_vertices(first, second, tolerance()) {
        Err(NewVertexError::Fault(fault)) => fault,
        other => panic!("not a fault: {other:?}"),
    }
}

fn key(at: Point3) -> [u64; 3] {
    [at.x, at.y, at.z].map(|c| (c + 0.0).to_bits())
}

fn positions(vertices: &[NewVertex]) -> BTreeSet<[u64; 3]> {
    vertices.iter().map(|v| key(v.position)).collect()
}

/// Where the sides of one box cross the faces of the other, for boxes of which
/// no two faces are on one plane: at most one coordinate of a corner of the
/// overlap is the other box's to give.
fn brute_force(a: ([f64; 3], [f64; 3]), b: ([f64; 3], [f64; 3])) -> BTreeSet<[u64; 3]> {
    let mut crossings = BTreeSet::new();
    for (lines, faces) in [(a, b), (b, a)] {
        for along in 0..3 {
            let (u, v) = ((along + 1) % 3, (along + 2) % 3);
            for (at_u, at_v) in [
                (lines.0, lines.0),
                (lines.0, lines.1),
                (lines.1, lines.0),
                (lines.1, lines.1),
            ] {
                for plane in [faces.0[along], faces.1[along]] {
                    let mut point = [0.0; 3];
                    (point[along], point[u], point[v]) = (plane, at_u[u], at_v[v]);
                    let on_line = lines.0[along] < plane && plane < lines.1[along];
                    let on_face = [u, v]
                        .iter()
                        .all(|&k| faces.0[k] < point[k] && point[k] < faces.1[k]);
                    if on_line && on_face {
                        crossings.insert(key(p(point[0], point[1], point[2])));
                    }
                }
            }
        }
    }
    crossings
}

/// Entities of the two bodies, as `(side, ID)`.
type Sided = BTreeSet<(usize, u64)>;

fn side_of(side: Operand) -> usize {
    usize::from(side == Operand::Second)
}

/// The edges and faces that a vertex lists.
fn on_of(vertex: &NewVertex, bodies: [&Body; 2]) -> (Sided, Sided) {
    let edges = vertex.edges.iter().map(|e| {
        let side = side_of(e.side);
        (side, bodies[side].edges().id(e.edge).unwrap().get())
    });
    let faces = vertex.faces.iter().map(|&(side, face)| {
        let side = side_of(side);
        (side, bodies[side].faces().id(face).unwrap().get())
    });
    (edges.collect(), faces.collect())
}

/// Every edge and face of two boxes that a point is on, from the positions of
/// their corners alone: each lies along the axes, so it fills the box around
/// its corners.
fn on_by_every_edge_and_face(bodies: [&Body; 2], at: Point3) -> (Sided, Sided) {
    let holds = |corners: &[Point3]| {
        let at = [at.x, at.y, at.z];
        (0..3).all(|k| {
            let along = corners.iter().map(|c| [c.x, c.y, c.z][k]);
            along.clone().fold(f64::INFINITY, f64::min) <= at[k]
                && at[k] <= along.fold(f64::NEG_INFINITY, f64::max)
        })
    };
    let (mut edges, mut faces) = (Sided::new(), Sided::new());
    for (side, body) in bodies.into_iter().enumerate() {
        let halfedge = |handle| body.halfedges().get(handle).unwrap();
        let corner = |handle| {
            let origin = halfedge(handle).origin();
            body.vertices().get(origin).unwrap().position()
        };
        for (handle, edge) in body.edges().iter() {
            let ends = [edge.halfedge(), halfedge(edge.halfedge()).twin()].map(corner);
            if holds(&ends) {
                edges.insert((side, body.edges().id(handle).unwrap().get()));
            }
        }
        for (handle, face) in body.faces().iter() {
            let bound = body.loops().get(face.outer_loop()).unwrap().boundary();
            let topology::LoopBoundary::HalfEdges(first) = bound else {
                panic!("a box face with no edges");
            };
            let mut corners = vec![corner(first)];
            let mut next = halfedge(first).next();
            while next != first {
                corners.push(corner(next));
                next = halfedge(next).next();
            }
            if holds(&corners) {
                faces.insert((side, body.faces().id(handle).unwrap().get()));
            }
        }
    }
    (edges, faces)
}

#[test]
fn two_boxes_that_cross_at_a_corner_have_six_new_vertices() {
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &boxed([4.0; 3], [12.0; 3]));
    let vertices = found(&a, &b);
    let written = [
        [8.0, 4.0, 4.0],
        [4.0, 8.0, 4.0],
        [4.0, 4.0, 8.0],
        [8.0, 8.0, 4.0],
        [8.0, 4.0, 8.0],
        [4.0, 8.0, 8.0],
    ];
    let written: BTreeSet<_> = written.iter().map(|&[x, y, z]| key(p(x, y, z))).collect();
    assert_eq!(positions(&vertices), written);
    for vertex in &vertices {
        assert_eq!((vertex.edges.len(), vertex.faces.len()), (1, 3));
        assert!(vertex.old.is_empty());
        assert_eq!(vertex.tolerance, None);
        let on = vertex.edges[0];
        let body = if on.side == Operand::First { &a } else { &b };
        let curve = body.edges().get(on.edge).unwrap().curve();
        assert_eq!(curve.evaluate(on.parameter).unwrap(), vertex.position);
    }
    let order: Vec<_> = vertices.iter().map(|v| key(v.position)).collect();
    assert!(order.is_sorted());
}

/// Each vertex with the IDs of what it is on, whichever operand is which.
fn described(vertices: &[NewVertex], bodies: [&Body; 2]) -> BTreeMap<[u64; 3], Vec<(u64, u64)>> {
    let body = |side: Operand| bodies[usize::from(side == Operand::Second)];
    vertices
        .iter()
        .map(|vertex| {
            let mut on: Vec<(u64, u64)> = vertex
                .edges
                .iter()
                .map(|e| {
                    let id = body(e.side).edges().id(e.edge).unwrap().get();
                    (id, e.parameter.to_bits())
                })
                .chain(
                    vertex
                        .faces
                        .iter()
                        .map(|&(side, face)| (body(side).faces().id(face).unwrap().get(), 0)),
                )
                .collect();
            on.sort_unstable();
            (key(vertex.position), on)
        })
        .collect()
}

#[test]
fn random_boxes_cross_where_the_brute_force_says_and_swapping_changes_nothing() {
    let mut rng = Rng::new(22);
    let mut crossed = 0;
    for _ in 0..200 {
        // Even coordinates for one and odd for the other: no shared plane.
        let mut draw = |odd: u64| {
            let low = [0; 3].map(|_| (2 * rng.below(6) + odd) as f64);
            let high = [0, 1, 2].map(|k| low[k] + (2 * (1 + rng.below(5))) as f64);
            (low, high)
        };
        let (one, other) = (draw(0), draw(1));
        let (a, b) = pair(&boxed(one.0, one.1), &boxed(other.0, other.1));
        let vertices = found(&a, &b);
        assert_eq!(
            positions(&vertices),
            brute_force(one, other),
            "{one:?} {other:?}"
        );
        let swapped = found(&b, &a);
        assert_eq!(
            described(&vertices, [&a, &b]),
            described(&swapped, [&b, &a])
        );
        for vertex in &vertices {
            assert_eq!(
                on_of(vertex, [&a, &b]),
                on_by_every_edge_and_face([&a, &b], vertex.position),
                "{one:?} {other:?}"
            );
            for on in &vertex.edges {
                let body = [&a, &b][side_of(on.side)];
                let curve = body.edges().get(on.edge).unwrap().curve();
                assert_eq!(curve.evaluate(on.parameter).unwrap(), vertex.position);
            }
        }
        crossed += vertices.len();
    }
    assert!(crossed > 300, "{crossed}");
}

#[test]
fn rotated_copies_of_crossing_boxes_still_give_six() {
    let mut places = Placements::new(5, 100.0, tolerance()).unwrap();
    for _ in 0..20 {
        let place = places.general();
        let at = |local: [f64; 3]| {
            place.origin()
                + place.x_axis() * local[0]
                + place.y_axis() * local[1]
                + place.z_axis() * local[2]
        };
        let turned = |low: [f64; 3]| {
            let turned = frame(at(low), place.z_axis(), place.x_axis());
            block([8.0; 3], &turned, tolerance()).unwrap().body
        };
        let (a, b) = pair(&turned([0.0; 3]), &turned([4.0; 3]));
        let vertices = found(&a, &b);
        assert_eq!(vertices.len(), 6);
        for vertex in &vertices {
            assert_eq!((vertex.edges.len(), vertex.faces.len()), (1, 3));
        }
        assert_eq!(positions(&vertices), positions(&found(&b, &a)));
    }
}

#[test]
fn a_cylinder_through_a_box_meets_it_at_its_seam() {
    let block = boxed([0.0; 3], [8.0; 3]);
    let (a, b) = pair(&block, &round(2.0, 12.0, &upright([4.0, 4.0, -2.0])));
    let vertices = found(&a, &b);
    let at: Vec<_> = vertices.iter().map(|v| v.position).collect();
    assert_eq!(at, [p(6.0, 4.0, 0.0), p(6.0, 4.0, 8.0)]);
}

/// A box that stands on a corner, with the corner `gap` over the top of the
/// cube of side 8.
fn on_a_corner(gap: f64) -> (Body, Body) {
    // Three sides of the corner at the frame's origin, each going up.
    let (r2, r3) = (2.0_f64.sqrt(), 3.0_f64.sqrt());
    let x = Vector3::new(2.0, 0.0, r2);
    let z = Vector3::new(-1.0, -r3, r2);
    let place = frame(p(4.0, 4.0, 8.0 + gap), z, x);
    let other = block([2.0; 3], &place, tolerance()).unwrap().body;
    pair(&boxed([0.0; 3], [8.0; 3]), &other)
}

#[test]
fn a_corner_on_a_face_is_a_new_vertex_at_its_old_position() {
    for gap in [0.0, T / 2.0] {
        let (a, b) = on_a_corner(gap);
        let vertices = found(&a, &b);
        assert_eq!(vertices.len(), 1, "{gap}");
        let vertex = &vertices[0];
        assert_eq!(vertex.position, p(4.0, 4.0, 8.0 + gap));
        assert_eq!(vertex.old.len(), 1);
        assert_eq!(vertex.old[0].0, Operand::Second);
        assert_eq!((vertex.edges.len(), vertex.faces.len()), (3, 4));
        assert_eq!(vertex.tolerance, None);
    }
    let (a, b) = on_a_corner(8.0 * T);
    assert!(found(&a, &b).is_empty());
}

#[test]
fn an_edge_in_the_face_that_its_body_stands_on_is_no_refusal() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    for gap in [-T / 2.0, 0.0, T / 2.0] {
        let (a, b) = pair(&cube, &boxed([2.0, 2.0, 8.0 + gap], [4.0, 4.0, 12.0]));
        assert_eq!(new_vertices(&a, &b, tolerance()).unwrap().len(), 4, "{gap}");
    }
    // A bar on the top that sticks out at both ends.
    let (a, b) = pair(&cube, &boxed([-2.0, 3.0, 8.0], [10.0, 5.0, 10.0]));
    for (a, b) in [(&a, &b), (&b, &a)] {
        // Two long edges of the bar across two edges of the top.
        assert_eq!(new_vertices(a, b, tolerance()).unwrap().len(), 4);
    }
}

#[test]
fn an_edge_of_a_box_sunk_flush_is_no_refusal() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    for gap in [-T / 2.0, 0.0, T / 2.0] {
        let (a, b) = pair(&cube, &boxed([2.0, 2.0, 4.0], [4.0, 4.0, 8.0 + gap]));
        assert_eq!(new_vertices(&a, &b, tolerance()).unwrap().len(), 4, "{gap}");
    }
    // A bar that sticks out at both ends: its four long edges through two sides.
    let (a, b) = pair(&cube, &boxed([-2.0, 3.0, 6.0], [10.0, 5.0, 8.0]));
    for (a, b) in [(&a, &b), (&b, &a)] {
        assert_eq!(new_vertices(a, b, tolerance()).unwrap().len(), 8);
    }
}

#[test]
fn an_edge_in_a_face_is_refused() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    // In the face only within what it stores.
    for gap in [-2.0 * T, -1.5 * T, 2.0 * T] {
        let other = boxed([2.0, 2.0, 4.0], [4.0, 4.0, 8.0 + gap]);
        let (a, b) = pair(&cube, &stored(&other, 3.0 * T));
        assert!(
            matches!(refused(&a, &b), BooleanFault::EdgeOnFace { .. }),
            "{gap}"
        );
    }
}

#[test]
fn a_circle_that_touches_a_face_is_a_tangent_contact() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    let along = Vector3::new(1.0, 0.0, 0.0);
    // The seam on top, then to the side, with the lower cap flush with a side
    // of the cube: its rim touches the top on an edge.
    for seam in [Vector3::new(0.0, 0.0, 1.0), Vector3::new(0.0, 1.0, 0.0)] {
        let place = frame(p(0.0, 4.0, 10.0), along, seam);
        let (a, b) = pair(&cube, &round(2.0, 4.0, &place));
        assert!(
            matches!(refused(&a, &b), BooleanFault::TangentContact { .. }),
            "{seam:?}"
        );
    }
    // The seam's own point is the one that touches, with the seam off the top.
    let place = frame(p(-4.0, 4.0, 10.0), along, Vector3::new(0.0, 0.0, -1.0));
    let (a, b) = pair(&cube, &round(2.0, 4.0, &place));
    assert!(matches!(
        refused(&a, &b),
        BooleanFault::TangentContact { .. }
    ));
}

// The seam lies on the top: it stands for the line, and its ends are the
// vertices.
#[test]
fn a_drum_that_rests_on_its_seam_has_new_vertices_at_the_seams_ends() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    let along = Vector3::new(1.0, 0.0, 0.0);
    let place = frame(p(2.0, 4.0, 10.0), along, Vector3::new(0.0, 0.0, -1.0));
    let drum = round(2.0, 4.0, &place);
    for (a, b) in [(&cube, &drum), (&drum, &cube)] {
        let (a, b) = pair(a, b);
        let mut at: Vec<_> = found(&a, &b).iter().map(|v| v.position).collect();
        at.sort_by(|a, b| a.x.total_cmp(&b.x));
        assert_eq!(at.len(), 2);
        for (found, want) in at.into_iter().zip([2.0, 6.0]) {
            assert!((found - p(want, 4.0, 8.0)).length() < T, "{found:?}");
        }
    }
}

#[test]
fn a_circle_that_touches_inside_a_face_is_a_new_vertex() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    let along = Vector3::new(1.0, 0.0, 0.0);
    for seam in [Vector3::new(0.0, 0.0, 1.0), Vector3::new(0.0, 1.0, 0.0)] {
        let place = frame(p(2.0, 4.0, 10.0), along, seam);
        let (a, b) = pair(&cube, &round(2.0, 4.0, &place));
        let vertices = found(&a, &b);
        let at: Vec<_> = vertices.iter().map(|vertex| vertex.position).collect();
        assert_eq!(vertices.len(), 2, "{at:?}");
        for (at, x) in at.into_iter().zip([2.0, 6.0]) {
            assert!((at - p(x, 4.0, 8.0)).length() < T, "{at:?}");
        }
    }
}

#[test]
fn a_crossing_within_the_guard_band_of_a_corner_is_refused() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    let near = 8.0 - 50.0 * T;
    let (a, b) = pair(&cube, &boxed([near, near, 4.0], [12.0, 12.0, 12.0]));
    assert!(matches!(
        refused(&a, &b),
        BooleanFault::GuardBandViolation { .. }
    ));
}

#[test]
fn boxes_exactly_the_guard_band_apart_are_refused_and_one_ulp_over_are_not() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    let beside = |x: f64| pair(&cube, &boxed([x, 0.0, 0.0], [x + 4.0, 8.0, 8.0]));
    let exact = 8.0 + 100.0 * T;
    let (a, b) = beside(exact);
    assert!(matches!(
        refused(&a, &b),
        BooleanFault::GuardBandViolation { .. }
    ));
    let (a, b) = beside(exact.next_up());
    assert!(found(&a, &b).is_empty());
}

#[test]
fn an_edge_in_the_plane_of_a_face_that_it_does_not_reach_is_no_contact() {
    // The box stands in the plane of the cylinder's top, over a corner of the
    // square around it, which the disc does not fill.
    let drum = round(2.0, 4.0, &upright([0.0; 3]));
    let (a, b) = pair(&drum, &boxed([1.75, 1.75, 4.0], [4.0, 4.0, 8.0]));
    assert!(found(&a, &b).is_empty());
}

#[test]
fn an_edge_that_runs_across_a_face_in_its_plane_is_refused() {
    // A bar sunk into the top of the cube that sticks out at both ends: no end
    // of an edge of either is in a face of the other. Its top is in the plane of
    // the cube's only within what it stores.
    let cube = boxed([0.0; 3], [8.0; 3]);
    let bar = boxed([-2.0, 3.0, 6.0], [10.0, 5.0, 8.0 - 2.0 * T]);
    let (a, b) = pair(&cube, &stored(&bar, 3.0 * T));
    for (a, b) in [(&a, &b), (&b, &a)] {
        assert!(matches!(refused(a, b), BooleanFault::EdgeOnFace { .. }));
    }
}

#[test]
fn a_tangent_contact_names_the_entity_of_the_first_operand_first() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    // A rim that rests on the top at one point: there is no line to keep.
    let half = 0.5_f64.sqrt();
    let leaning = Vector3::new(half, 0.0, half);
    let drum = round(
        2.0,
        4.0,
        &frame(
            p(3.0, 4.0, 8.0 + 2.0 * half),
            leaning,
            Vector3::new(0.0, 1.0, 0.0),
        ),
    );
    for (a, b, kinds) in [
        (&cube, &drum, (Kind::Face, Kind::Edge)),
        (&drum, &cube, (Kind::Edge, Kind::Face)),
    ] {
        let (a, b) = pair(a, b);
        let BooleanFault::TangentContact { first, second } = refused(&a, &b) else {
            panic!("not a tangent contact");
        };
        assert_eq!((first.kind, second.kind), kinds);
    }
}

#[test]
fn corners_that_only_a_loose_tolerance_joins_are_one_new_vertex() {
    // The corners are 2 sqrt 3 tolerances apart, and no edge of one body
    // reaches a face of the other.
    let low = 8.0 + 2.0 * T;
    let cube = boxed([0.0; 3], [8.0; 3]);
    let (a, mut b) = pair(&cube, &boxed([low; 3], [16.0; 3]));
    let (corner, _) = b
        .vertices()
        .iter()
        .find(|(_, v)| v.position() == p(low, low, low))
        .unwrap();
    assert!(matches!(
        refused(&a, &b),
        BooleanFault::GuardBandViolation { .. }
    ));
    b.set_vertex_tolerance(corner, Some(8.0 * T)).unwrap();
    let vertices = found(&a, &b);
    assert_eq!(vertices.len(), 1);
    let vertex = &vertices[0];
    assert_eq!(vertex.position, p(8.0, 8.0, 8.0));
    assert_eq!(vertex.tolerance, Some(8.0 * T));
    let sides: Vec<Operand> = vertex.old.iter().map(|&(side, _)| side).collect();
    assert_eq!(sides, [Operand::First, Operand::Second]);
    assert_eq!((vertex.edges.len(), vertex.faces.len()), (6, 6));
}

/// The direction of the edge of [`tilted`] that passes the upright edge of the
/// cube of side 8 at `(8, 8)`.
fn across() -> Vector3 {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    Vector3::new(s, -s, 0.0)
}

/// A box outside the upright edge of the cube of side 8 at `(8, 8)`, with one
/// edge level at `z = 4`, `off` out from it, and the two faces at that edge at
/// 45 degrees to the level; and the middle of that edge.
fn tilted(off: f64) -> (Body, Point3) {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let middle = p(8.0 + off * s, 8.0 + off * s, 4.0);
    let place = frame(middle - across() * 2.0, Vector3::new(0.5, 0.5, s), across());
    let body = block([4.0, 2.0, 2.0], &place, tolerance()).unwrap().body;
    (body, middle)
}

/// Stores `tolerance` on the edge of `body` whose middle is at `middle`.
fn loosen(body: &mut Body, middle: Point3, tolerance: f64) {
    let (handle, _) = body
        .edges()
        .iter()
        .find(|(_, edge)| {
            let curve = edge.curve();
            let domain = curve.domain();
            let at = curve.evaluate(0.5 * (domain.start() + domain.end()));
            (at.unwrap() - middle).length() < T / 1024.0
        })
        .unwrap();
    body.set_edge_tolerance(handle, Some(tolerance)).unwrap();
}

#[test]
fn two_edges_that_cross_make_one_new_vertex_on_both() {
    let (other, _) = tilted(0.0);
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &other);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let vertices = found(a, b);
        assert_eq!(vertices.len(), 1);
        let vertex = &vertices[0];
        assert!((vertex.position - p(8.0, 8.0, 4.0)).length() < T / 1024.0);
        assert_eq!((vertex.edges.len(), vertex.faces.len()), (2, 4));
        assert_eq!(vertex.tolerance, None);
    }
}

/// The polygon with these corners pushed along `by`.
fn extruded(corners: &[Point3], by: Vector3) -> Body {
    let curves = (0..corners.len())
        .map(|i| {
            let next = corners[(i + 1) % corners.len()];
            let side = Line::between(corners[i], next, tolerance());
            ProfileCurve::Line(side.unwrap())
        })
        .collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let made = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

/// The cube of side 8 as an extrusion, whose planes end where its faces do.
fn extruded_cube() -> Body {
    let corners = [
        p(0.0, 0.0, 0.0),
        p(8.0, 0.0, 0.0),
        p(8.0, 8.0, 0.0),
        p(0.0, 8.0, 0.0),
    ];
    extruded(&corners, Vector3::new(0.0, 0.0, 8.0))
}

#[test]
fn a_vertex_is_within_tolerance_of_every_edge_that_it_cuts() {
    // The loose upright edge of the cube finds the faces of the other box. That
    // box's edge, 3 tolerances out, meets no face of the cube, and passes the
    // vertex sqrt 18 tolerances away.
    let (other, _) = tilted(3.0 * T);
    let (mut a, b) = pair(&extruded_cube(), &other);
    loosen(&mut a, p(8.0, 8.0, 4.0), 8.0 * T);
    let vertices = found(&a, &b);
    assert_eq!(vertices.len(), 1);
    let vertex = &vertices[0];
    assert_eq!(vertex.edges.len(), 2);
    for on in &vertex.edges {
        let body = [&a, &b][side_of(on.side)];
        let edge = body.edges().get(on.edge).unwrap();
        let at = edge.curve().evaluate(on.parameter).unwrap();
        let reach = edge
            .tolerance()
            .unwrap_or(T)
            .max(vertex.tolerance.unwrap_or(T));
        assert!((at - vertex.position).length() < reach, "{vertex:?}");
    }
    let needed = vertex.tolerance.unwrap();
    assert!(4.24 * T < needed && needed < 4.25 * T, "{needed}");
}

#[test]
fn two_points_of_an_edge_that_only_a_loose_edge_joins_are_named_by_edges_and_faces() {
    // The cube's upright edge meets the two faces at the loose edge 6
    // tolerances apart, and both points are within its 8.
    let (other, middle) = tilted(3.0 * T);
    let (a, mut b) = pair(&boxed([0.0; 3], [8.0; 3]), &other);
    loosen(&mut b, middle, 8.0 * T);
    let BooleanFault::AmbiguousVertices { vertices } = refused(&a, &b) else {
        panic!("not ambiguous");
    };
    assert!(!vertices.is_empty());
    assert!(vertices.iter().all(|e| e.kind != Kind::Vertex));
}

#[test]
fn an_edge_that_only_its_stored_tolerance_puts_in_a_face_is_refused() {
    // The bottom of the small box is 3 tolerances over the top of the cube.
    let low = 8.0 + 3.0 * T;
    let cube = boxed([0.0; 3], [8.0; 3]);
    let (a, mut b) = pair(&cube, &boxed([2.0, 2.0, low], [4.0, 4.0, 12.0]));
    assert!(found(&a, &b).is_empty());
    loosen(&mut b, p(3.0, 2.0, low), 8.0 * T);
    assert!(matches!(refused(&a, &b), BooleanFault::EdgeOnFace { .. }));
}

#[test]
fn a_vertex_covers_the_ends_of_the_edges_of_both_bodies() {
    // The second box's corner vertex is stored halfway from the ends of its
    // edges to the first's: the vertex takes the first's position, and the
    // ends are then past the 4 tolerances that the second's vertex stores.
    let end = 8.0 + 3.0 * T;
    let stored = 8.0 + 1.5 * T;
    let cube = boxed([0.0; 3], [8.0; 3]);
    let (a, b) = pair(&cube, &boxed([end; 3], [16.0; 3]));
    let mut record = b.record().unwrap();
    let corner = record
        .vertices
        .iter_mut()
        .find(|v| v.position == p(end, end, end))
        .unwrap();
    corner.position = p(stored, stored, stored);
    corner.tolerance = Some(4.0 * T);
    let b = Body::from_record(&record, IdSource::new(), tolerance()).unwrap();
    b.validate_geometry(tolerance()).unwrap();
    let vertices = found(&a, &b);
    assert_eq!(vertices.len(), 1);
    assert_eq!(vertices[0].position, p(8.0, 8.0, 8.0));
    // The ends are sqrt 27 tolerances from the vertex.
    let needed = vertices[0].tolerance.unwrap();
    assert!(5.19 * T < needed && needed < 5.2 * T, "{needed}");
}
