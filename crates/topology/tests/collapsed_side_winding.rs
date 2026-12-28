//! P4-19: the winding check follows the marker of a collapsed side, and the
//! checks of structure pass it by. Written before the code.
//!
//! The marker's start in (u, v) is one more corner of the loop's polygon, just
//! before the start of its halfedge. By hand, with `H = pi / 2` and `m` for a
//! marker's start:
//!
//! | face | corners in loop order |
//! |---|---|
//! | cone | `(0, 0)m (2 pi, 0) (2 pi, 4) (0, 4)` |
//! | cone, rim in two arcs | `(0, 0)m (2 pi, 0) (2 pi, 4) (pi, 4) (0, 4)` |
//! | half a cone | `(0, 0)m (pi, 0) (pi, 4) (0, 4)` |
//! | sphere | `(0, -H)m (2 pi, -H) (2 pi, H)m (0, H)` |
//! | half ball | `(0, -H)m (pi, -H) (pi, H)m (0, H)` |
//! | dome | `(0, 0) (2 pi, 0) (2 pi, H)m (0, H)` |
//!
//! Each is a rectangle run anticlockwise. Without the markers' starts, or with
//! them at the wrong end, the ones with two poles have two distinct corners
//! and so no area, and the others are triangles that wind the same way.

use crate::collapsed_bodies::{
    H, Pcurve, cone, face, flip, flip_all, half_ball, line2, mark, marked, next, path,
    sound_bodies, sphere, tol, twin, unmark_all,
};
use crate::collapsed_side_records::Unrecorded;
use geometry::{
    Circle, Circle2, Ellipse2, ParameterRange, Plane, Point2, Point3, Vector2, Winding,
};
use nurbs::{KnotVector, NurbsCurve2};
use rcad_topology::{
    Body, Corner, EdgeGeometry, Entity, Fault, Handle, IdSource, Loop, ValidationError, Vertex,
};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;
use test_bodies::world;

fn bound(body: &Body, h: H) -> Handle<Loop> {
    body.halfedges().get(h).unwrap().parent_loop().unwrap()
}

fn fault_at(body: &Body, h: H, fault: Fault) -> Result<(), ValidationError> {
    let entity = Entity::Loop(bound(body, h));
    Err(ValidationError { fault, entity })
}

fn flip_sense(body: &mut Body, h: H) {
    let face = face(body, h);
    let sense = body.faces().get(face).unwrap().same_sense();
    body.set_face_sense(face, !sense).unwrap();
}

#[test]
fn a_loop_with_collapsed_sides_winds_the_right_way() {
    for (name, body) in sound_bodies() {
        assert!(!marked(&body).is_empty(), "{name}");
        assert_eq!(body.validate(tol()), Ok(()), "{name}");
    }
}

#[test]
fn flipping_one_face_alone_winds_it_the_wrong_way() {
    for (name, body) in sound_bodies() {
        for h in marked(&body) {
            let mut body = body.duplicate();
            flip_sense(&mut body, h);
            let expected = fault_at(&body, h, Fault::WrongLoopWinding);
            assert_eq!(body.validate(tol()), expected, "{name}");
        }
    }
}

#[test]
fn an_inverted_body_winds_the_right_way() {
    for (name, mut body) in sound_bodies() {
        body.invert().unwrap();
        assert_eq!(body.validate(tol()), Ok(()), "{name}");
        let h = marked(&body)[0];
        flip_sense(&mut body, h);
        let expected = fault_at(&body, h, Fault::WrongLoopWinding);
        assert_eq!(body.validate(tol()), expected, "{name}");
    }
}

#[test]
fn a_face_with_two_poles_has_no_area_without_its_markers() {
    for (name, body) in [("sphere", sphere()), ("half ball", half_ball())] {
        let h = marked(&body)[0];
        let expected = fault_at(&body, h, Fault::DegenerateLoop);
        for change in [unmark_all, flip_all] {
            let mut body = body.duplicate();
            change(&mut body);
            assert_eq!(body.validate(tol()), expected, "{name}");
        }
    }
}

// The polygon is then a triangle, which winds the same way. Only
// `validate_geometry` finds these: see `collapsed_side_ends`.
#[test]
fn a_marker_missing_or_the_wrong_way_round_can_leave_the_winding_right() {
    for (name, body) in sound_bodies() {
        for h in marked(&body) {
            let mut flipped = body.duplicate();
            flip(&mut flipped, h);
            assert_eq!(flipped.validate(tol()), Ok(()), "{name}");
            let mut missing = body.duplicate();
            missing.remove_collapsed_side(h).unwrap();
            assert_eq!(missing.validate(tol()), Ok(()), "{name}");
        }
    }
}

/// The halfedges that start at `vertex`, by the steps the fan check takes.
fn fan(body: &Body, vertex: Handle<Vertex>) -> Vec<H> {
    let first = body.vertices().get(vertex).unwrap().outgoing().unwrap();
    let mut found = vec![first];
    let mut at = next(body, twin(body, first));
    while at != first {
        found.push(at);
        at = next(body, twin(body, at));
    }
    found
}

// Worked out by hand. The checks of structure never read a marker: a cone's
// apex is the start of one halfedge, whose twin leads back to it, so its fan
// has one step.
#[test]
fn counts_and_fans_are_right_with_the_markers_passed_by() {
    let hand = [
        ("cone", [2, 2, 2], 1),
        ("cone, rim in two arcs", [3, 3, 2], 1),
        ("cone in two halves", [3, 4, 3], 2),
        ("sphere", [2, 1, 1], 1),
        ("half ball", [2, 2, 2], 2),
        ("dome", [2, 2, 2], 1),
    ];
    for ((name, mut body), (same, counts, steps)) in sound_bodies().into_iter().zip(hand) {
        assert_eq!(name, same);
        let found = [
            body.vertices().len(),
            body.edges().len(),
            body.faces().len(),
        ];
        assert_eq!(found, counts, "{name}");
        assert_eq!(counts[0] + counts[2], counts[1] + 2, "{name}");
        for h in marked(&body) {
            let point = body.halfedges().get(h).unwrap().origin();
            let around = fan(&body, point);
            assert_eq!(around.len(), steps, "{name}");
            let starting = body.halfedges().iter().filter(|(_, x)| x.origin() == point);
            assert_eq!(starting.count(), steps, "{name}");
        }
        assert_eq!(body.validate_structure(tol()), Ok(()), "{name}");
        unmark_all(&mut body);
        assert_eq!(body.validate_structure(tol()), Ok(()), "{name}");
    }
}

/// `path(a, b)` as a spline.
fn spline(a: [f64; 2], b: [f64; 2]) -> Pcurve {
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let ends = [a, b].map(|[u, v]| Point2::new(u, v)).to_vec();
    Arc::new(NurbsCurve2::new(knots, ends, vec![1.0; 2]).unwrap())
}

#[test]
fn a_loop_is_judged_whether_its_marker_is_a_line_or_a_spline() {
    let (from, to) = ([0.0, 0.0], [TAU, 0.0]);
    for pcurve in [path(from, to), spline(from, to)] {
        let mut body = cone();
        let h = marked(&body)[0];
        mark(&mut body, h, pcurve, false);
        assert_eq!(body.validate(tol()), Ok(()));
        flip_sense(&mut body, h);
        let expected = fault_at(&body, h, Fault::WrongLoopWinding);
        assert_eq!(body.validate(tol()), expected);
    }
}

#[test]
fn a_marker_with_no_start_is_a_fault() {
    let far = ParameterRange::new(0.0, 10.0).unwrap();
    let mut body = cone();
    let h = marked(&body)[0];
    // Overflows at the end of its domain, where the reversed path starts.
    mark(&mut body, h, line2([0.0, 0.0], [1e308, 0.0], far), true);
    let expected = Err(ValidationError {
        fault: Fault::NonFinitePosition,
        entity: Entity::HalfEdge(h),
    });
    assert_eq!(body.validate(tol()), expected);
}

/// The arc of `angle` anticlockwise from `(1, 0)` about the origin, as each
/// type that can be a whole closed edge.
fn arcs(angle: f64) -> [Pcurve; 2] {
    let domain = ParameterRange::new(0.0, angle).unwrap();
    let centre = Point2::new(0.0, 0.0);
    let (start, quarter) = (Vector2::new(1.0, 0.0), Vector2::new(0.0, 1.0));
    [
        Arc::new(Circle2::new(centre, start, Winding::CounterClockwise, domain).unwrap()),
        Arc::new(Ellipse2::new(centre, start, quarter, domain, tol()).unwrap()),
    ]
}

/// Two faces that share one closed edge with the same p-curve, `arc`, on both.
/// A marker closes each loop, along the chord `[end of the arc, start]`. Only
/// the p-curves are at stake; the curve is a stand-in. Returns the halfedge
/// that runs with the arc.
fn arc_and_chord(arc: &Pcurve, chord: impl Fn([f64; 2], [f64; 2]) -> Pcurve) -> (Body, H) {
    let square = ParameterRange::new(-1.0, 1.0).unwrap();
    let surface = Plane::new(world(), square, square, tol()).unwrap();
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(Point3::new(1.0, 0.0, 0.0), Arc::new(surface))
        .unwrap();
    let geometry = EdgeGeometry {
        curve: Arc::new(Circle::new(world(), 1e6, arc.domain(), tol()).unwrap()),
        along: arc.clone(),
        against: arc.clone(),
    };
    let corner = Corner::LoneVertex(lone);
    let with = body.make_edge_face(corner, corner, geometry, None).unwrap();
    let against = twin(&body, with);
    flip_sense(&mut body, against);
    let end = arc.evaluate(arc.domain().end()).unwrap();
    for (h, reversed) in [(with, false), (against, true)] {
        mark(&mut body, h, chord([end.u, end.v], [1.0, 0.0]), reversed);
    }
    (body, with)
}

#[test]
fn a_loop_of_one_arc_and_a_marker_is_judged_by_its_area() {
    for arc in [1.0, PI, 5.0].map(arcs).as_flattened() {
        let (body, with) = arc_and_chord(arc, path);
        assert_eq!(body.validate(tol()), Ok(()));
        for h in [with, twin(&body, with)] {
            let mut body = body.duplicate();
            flip_sense(&mut body, h);
            let expected = fault_at(&body, h, Fault::WrongLoopWinding);
            assert_eq!(body.validate(tol()), expected);
        }
    }
}

// Alone, an arc is taken for a closed edge and winds as it turns. With a
// marker it need not be a full turn. The area between this one and its chord,
// `angle^3 / 12`, is under 1e-28, and the bound on its rounding is over 1e-25.
#[test]
fn a_marked_arc_is_not_taken_for_a_full_turn() {
    for arc in arcs(1e-9) {
        let (mut body, _) = arc_and_chord(&arc, path);
        let fault = body.validate(tol()).unwrap_err().fault;
        assert_eq!(fault, Fault::LoopTooThin);
        unmark_all(&mut body);
        assert_eq!(body.validate(tol()), Ok(()));
    }
}

#[test]
fn a_loop_of_one_arc_is_judged_if_its_marker_is_not_a_line() {
    for arc in arcs(PI) {
        let (body, with) = arc_and_chord(&arc, spline);
        assert_eq!(body.validate(tol()), Ok(()));
        for h in [with, twin(&body, with)] {
            let mut body = body.duplicate();
            flip_sense(&mut body, h);
            let expected = fault_at(&body, h, Fault::WrongLoopWinding);
            assert_eq!(body.validate(tol()), expected);
        }
    }
}

#[test]
fn a_loop_of_one_arc_is_skipped_if_its_marker_has_no_record() {
    for arc in arcs(PI) {
        let (mut body, with) = arc_and_chord(&arc, |_, _| Arc::new(Unrecorded));
        assert_eq!(body.validate(tol()), Ok(()));
        flip_sense(&mut body, with);
        assert_eq!(body.validate(tol()), Ok(()));
    }
}
