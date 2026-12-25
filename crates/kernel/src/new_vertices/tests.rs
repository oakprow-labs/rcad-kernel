//! Joining the points of new vertices (docs/plan.md P5-22).
//!
//! The tolerance is `2^-10` mm and coordinates are whole numbers or multiples
//! of it, so that a test can stand exactly at a limit and one ulp each side.

use super::merge::{Group, Node, join};
use super::*;
use crate::EntityRef;
use geometry::{GeometryError, Point3};
use numeric::Tolerance;
use topology::StableId;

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
fn a_point_that_is_not_finite_is_reported_before_any_fault_is_judged() {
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
