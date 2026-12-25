//! Joining the points of new vertices (docs/plan.md P5-22).
//!
//! The tolerance is `2^-10` mm and coordinates are whole numbers or multiples
//! of it, so that a test can stand exactly at a limit and one ulp each side.

use super::merge::{Group, Node, join};
use super::*;
use crate::EntityRef;
use geometry::Point3;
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
fn the_guard_band_skips_two_vertices_of_one_operand() {
    let nodes = [old(0, 1, p(0.0, 0.0, 0.0)), old(0, 2, p(2.0 * T, 0.0, 0.0))];
    assert_eq!(joined(&nodes).len(), 2);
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
