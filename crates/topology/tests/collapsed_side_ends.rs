//! P4-19: `validate_geometry` holds the ends of a collapsed side's marker to
//! the p-curves before and after it. Written before the code.
//!
//! The speed along a collapsed side is zero, so a gap in (u, v) scaled at the
//! corner says nothing there. Instead the gap is scaled at every sample of the
//! neighbour's p-curve: moving that p-curve by the gap must move it in space by
//! less than the tolerance everywhere. The same rule finds a marker that is
//! missing, where the surface has no normal at the corner.
//!
//! The faults are `PcurvesApart` at the halfedge that ends at the corner, and
//! `parameter` is where it ends.

use crate::collapsed_bodies::{
    H, cone, cone_scaled, cylinder_without_a_rim, fan, flip, flip_all, line2, mark, marked, path,
    prev, sound_bodies, sphere, teardrop, tol,
};
use geometry::ParameterRange;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve2};
use rcad_topology::{Body, BodyKind, Entity, Fault, GeometricError, Misfit, MisfitKind};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

/// The session's tolerance on the fan, exact in binary.
const S: f64 = 1.0 / 4096.0;

fn session() -> Tolerance {
    Tolerance::new(S, 1e-11).unwrap()
}

fn apart(body: &Body, tolerance: Tolerance) -> Misfit {
    match body.validate_geometry(tolerance) {
        Err(GeometricError::Misfit(found)) if found.kind == MisfitKind::PcurvesApart => found,
        other => panic!("{other:?}"),
    }
}

/// That the fault is at the corner where `h` starts, with this gap.
fn assert_apart(found: Misfit, body: &Body, h: H, distance: f64, parameter: f64) {
    assert_eq!(found.entity, Entity::HalfEdge(prev(body, h)));
    assert!((found.distance - distance).abs() < 1e-9, "{found:?}");
    assert_eq!(found.parameter, parameter);
}

#[test]
fn a_loop_that_follows_its_markers_passes() {
    for (name, mut body) in sound_bodies() {
        assert_eq!(body.validate_geometry(tol()), Ok(()), "{name}");
        body.invert().unwrap();
        // A solid would be refused as inside out (S9).
        body.set_kind(BodyKind::Sheet);
        assert_eq!(body.validate_geometry(tol()), Ok(()), "{name}, inverted");
    }
}

// The gap is a whole turn on a rim of radius 3, `6 pi`. At the apex itself it
// scales to nothing.
#[test]
fn a_marker_the_wrong_way_round_is_a_fault() {
    let mut body = cone();
    let h = marked(&body)[0];
    flip(&mut body, h);
    assert_apart(apart(&body, tol()), &body, h, 6.0 * PI, 0.0);

    for k in 0..2 {
        let mut body = sphere();
        let h = marked(&body)[k];
        flip(&mut body, h);
        let found = apart(&body, tol());
        assert_apart(found, &body, h, TAU, [-FRAC_PI_2, FRAC_PI_2][k]);
    }
    for (name, body) in sound_bodies() {
        for h in marked(&body) {
            let mut body = body.duplicate();
            flip(&mut body, h);
            let entity = Entity::HalfEdge(prev(&body, h));
            assert_eq!(apart(&body, tol()).entity, entity, "{name}");
        }
    }
}

#[test]
fn a_missing_marker_is_a_fault() {
    let mut body = cone();
    let h = marked(&body)[0];
    body.remove_collapsed_side(h).unwrap();
    assert_apart(apart(&body, tol()), &body, h, 6.0 * PI, 0.0);

    for k in 0..2 {
        let mut body = sphere();
        let h = marked(&body)[k];
        body.remove_collapsed_side(h).unwrap();
        let found = apart(&body, tol());
        assert_apart(found, &body, h, TAU, [-FRAC_PI_2, FRAC_PI_2][k]);
    }
    for (_, body) in sound_bodies() {
        for h in marked(&body) {
            for inverted in [false, true] {
                let mut body = body.duplicate();
                body.remove_collapsed_side(h).unwrap();
                if inverted {
                    body.invert().unwrap();
                }
                apart(&body, tol());
            }
        }
    }
}

#[test]
fn a_sphere_with_both_markers_wrong_fails_in_its_structure() {
    let mut body = sphere();
    flip_all(&mut body);
    let Err(GeometricError::Structure(error)) = body.validate_geometry(tol()) else {
        panic!("the loop has no area");
    };
    assert_eq!(error.fault, Fault::DegenerateLoop);
}

// One f64 step from 2 pi is under 1e-9 mm on the rim, even at 0.8 km.
#[test]
fn a_path_that_ends_one_step_from_its_neighbour_passes() {
    for scale in [1.0, 262_144.0] {
        let mut body = cone_scaled(scale);
        let h = marked(&body)[0];
        let short = ParameterRange::new(0.0, TAU.next_down()).unwrap();
        mark(&mut body, h, line2([0.0, 0.0], [1.0, 0.0], short), false);
        assert_eq!(body.validate_geometry(tol()), Ok(()), "{scale}");
        body.invert().unwrap();
        // A solid would be refused as inside out (S9).
        body.set_kind(BodyKind::Sheet);
        assert_eq!(body.validate_geometry(tol()), Ok(()), "{scale}");
    }
}

/// The fan with a marker whose path starts `gap` from where the side before it
/// ends. On the far end of that side, a gap in `u` is as long in space.
fn fan_with_gap(gap: f64) -> (Body, H) {
    let (mut body, up) = fan(1.0, 0.0);
    mark(&mut body, up, path([gap, 0.0], [1.0, 0.0]), false);
    (body, up)
}

fn assert_gap(found: Misfit, body: &Body, h: H, gap: f64) {
    assert_eq!(found.entity, Entity::HalfEdge(prev(body, h)));
    assert_eq!(found.distance, gap);
}

// Strictly under the tolerance passes; the tolerance itself does not. The gap
// is where the path starts, and once inverted where it ends.
#[test]
fn a_gap_at_an_end_of_the_path_is_held_to_the_tolerance() {
    let (body, _) = fan_with_gap(S.next_down());
    assert_eq!(body.validate_geometry(session()), Ok(()));
    let mut inverted = body;
    inverted.invert().unwrap();
    assert_eq!(inverted.validate_geometry(session()), Ok(()));

    for gap in [S, S.next_up()] {
        let (mut body, h) = fan_with_gap(gap);
        assert_gap(apart(&body, session()), &body, h, gap);
        body.invert().unwrap();
        let h = marked(&body)[0];
        assert_gap(apart(&body, session()), &body, h, gap);
    }
}

#[test]
fn a_missing_marker_is_held_to_the_same_tolerance() {
    let (body, _) = fan(S.next_down(), 0.0);
    assert_eq!(body.validate_geometry(session()), Ok(()));
    for width in [S, S.next_up(), 1.0] {
        let (body, up) = fan(width, 0.0);
        assert_gap(apart(&body, session()), &body, up, width);
    }
}

/// `up` starts at the apex, and the side before it ends there.
#[derive(Debug, Clone, Copy)]
enum Loose {
    Vertex,
    Before,
    After,
}

fn loosen(body: &mut Body, up: H, what: Loose) {
    let store = Some(2.0 * S);
    let halfedge = body.halfedges().get(up).unwrap();
    let (apex, after) = (halfedge.origin(), halfedge.edge());
    let before = body.halfedges().get(halfedge.prev()).unwrap().edge();
    match what {
        Loose::Vertex => body.set_vertex_tolerance(apex, store),
        Loose::Before => body.set_edge_tolerance(before, store),
        Loose::After => body.set_edge_tolerance(after, store),
    }
    .unwrap();
}

// The gap is between the marker and one side, so only that side's tolerance
// counts, and the vertex's.
#[test]
fn a_gap_is_allowed_by_the_vertex_or_by_the_edge_beside_it() {
    for (what, start_passes, end_passes) in [
        (Loose::Vertex, true, true),
        (Loose::Before, true, false),
        (Loose::After, false, true),
    ] {
        let (mut body, up) = fan_with_gap(S);
        loosen(&mut body, up, what);
        assert_eq!(
            body.validate_geometry(session()).is_ok(),
            start_passes,
            "{what:?}"
        );
        // Once inverted, the gap is at the end, before the side now after it.
        let (mut body, _) = fan_with_gap(S);
        body.invert().unwrap();
        let up = marked(&body)[0];
        loosen(&mut body, up, what);
        assert_eq!(
            body.validate_geometry(session()).is_ok(),
            end_passes,
            "{what:?}"
        );
    }
}

// With no marker there is one gap, between both sides, so each side has to
// allow it.
#[test]
fn a_missing_marker_is_allowed_only_by_the_vertex_or_both_edges() {
    let passes = |loose: &[Loose]| {
        let (mut body, up) = fan(S, 0.0);
        for &what in loose {
            loosen(&mut body, up, what);
        }
        body.validate_geometry(session()).is_ok()
    };
    assert!(passes(&[Loose::Vertex]));
    assert!(passes(&[Loose::Before, Loose::After]));
    assert!(!passes(&[Loose::Before]));
    assert!(!passes(&[Loose::After]));
}

// The side at `u = 0` stops at `v = S / 2`, where the surface still has a
// normal; the other starts at the apex, where it has none. Either way round
// the loop, the marker is missed.
#[test]
fn a_missing_marker_is_found_from_either_side_of_the_corner() {
    let (mut body, up) = fan(1.0, S / 2.0);
    let found = apart(&body, session());
    assert_eq!(found.entity, Entity::HalfEdge(prev(&body, up)));
    assert!((found.distance - 1.0).abs() < S);
    body.invert().unwrap();
    assert!((apart(&body, session()).distance - 1.0).abs() < S);
}

// The path meets both its neighbours, but it goes along a circle of radius 3.
// The kind of misfit is not the point here.
#[test]
fn a_marker_does_not_hide_a_real_side() {
    let mut body = cylinder_without_a_rim();
    assert_eq!(body.validate(tol()), Ok(()));
    for _ in 0..2 {
        assert!(matches!(
            body.validate_geometry(tol()),
            Err(GeometricError::Misfit(_))
        ));
        body.invert().unwrap();
    }
}

// The loop is one halfedge, so the same p-curve is before the path and after
// it. It reaches `v = 1 / 2`, where a gap of 1 in `u` is 1 / 2 long.
#[test]
fn a_loop_of_one_halfedge_and_a_marker_is_held_to_the_same_rule() {
    let mut body = teardrop();
    assert_eq!(body.validate_geometry(tol()), Ok(()));
    let h = marked(&body)[0];
    assert_eq!(prev(&body, h), h);
    flip(&mut body, h);
    assert_apart(apart(&body, tol()), &body, h, 0.5, 1.0);
    body.remove_collapsed_side(h).unwrap();
    assert_apart(apart(&body, tol()), &body, h, 0.5, 1.0);
}

// The path is 2^-10 above the apex, and the sides end at it.
#[test]
fn a_path_beside_its_neighbours_is_a_fault() {
    let mut body = cone();
    let h = marked(&body)[0];
    let up = 1.0 / 1024.0;
    mark(&mut body, h, path([0.0, up], [TAU, up]), false);
    assert_eq!(body.validate(tol()), Ok(()));
    assert_apart(apart(&body, tol()), &body, h, 1.25 * up, 0.0);
}

#[test]
fn a_marker_of_any_type_has_to_meet_its_neighbours() {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let ends = [0.0, TAU].map(|u| geometry::Point2::new(u, 0.0)).to_vec();
    let spline = Arc::new(NurbsCurve2::new(knots(), ends, vec![1.0; 2]).unwrap());
    let mut body = cone();
    let h = marked(&body)[0];
    mark(&mut body, h, spline.clone(), false);
    assert_eq!(body.validate_geometry(tol()), Ok(()));
    mark(&mut body, h, spline, true);
    assert_apart(apart(&body, tol()), &body, h, 6.0 * PI, 0.0);
}

#[test]
fn a_marker_with_no_end_is_a_fault() {
    let far = ParameterRange::new(0.0, 10.0).unwrap();
    let mut body = cone();
    let h = marked(&body)[0];
    // Overflows at the end of its domain, where the path ends.
    mark(&mut body, h, line2([0.0, 0.0], [1e308, 0.0], far), false);
    let expected = Err(GeometricError::Misfit(Misfit {
        kind: MisfitKind::NotEvaluable,
        entity: Entity::HalfEdge(prev(&body, h)),
        distance: f64::INFINITY,
        parameter: 0.0,
    }));
    assert_eq!(body.validate_geometry(tol()), expected);
}
