//! New vertices (docs/plan.md P5-22).
//!
//! The tolerance is `2^-10` mm and coordinates are whole numbers or multiples
//! of it, so that a test can stand exactly at a limit and one ulp each side.
//! Where the boxes cross is found by a second method, `brute_force`, that
//! uses nothing of `kernel` or `intersect`.

use super::merge::{Group, Node, join};
use super::*;
use crate::EntityRef;
use geometry::{Frame, Vector3};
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

#[test]
fn a_curve_runs_along_a_surface_up_to_one_over_the_guard_band() {
    let limit = 0.01_f64;
    for slope in [0.0, limit.next_down(), limit, -limit] {
        assert!(runs_along(slope), "{slope}");
    }
    assert!(!runs_along(limit.next_up()));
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
fn an_edge_in_a_face_is_refused() {
    let cube = boxed([0.0; 3], [8.0; 3]);
    for gap in [-T / 2.0, 0.0, T / 2.0] {
        let (a, b) = pair(&cube, &boxed([2.0, 2.0, 8.0 + gap], [4.0, 4.0, 12.0]));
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
    // The seam on top, so that the touch is inside each circle; then to the
    // side, so that no ruling lies in the face either.
    for seam in [Vector3::new(0.0, 0.0, 1.0), Vector3::new(0.0, 1.0, 0.0)] {
        let place = frame(p(2.0, 4.0, 10.0), along, seam);
        let (a, b) = pair(&cube, &round(2.0, 4.0, &place));
        assert!(
            matches!(refused(&a, &b), BooleanFault::TangentContact { .. }),
            "{seam:?}"
        );
    }
    // The seam's own point is the one that touches.
    let place = frame(p(2.0, 4.0, 10.0), along, Vector3::new(0.0, 0.0, -1.0));
    let (a, b) = pair(&cube, &round(2.0, 4.0, &place));
    assert!(matches!(
        refused(&a, &b),
        BooleanFault::TangentContact { .. }
    ));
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
