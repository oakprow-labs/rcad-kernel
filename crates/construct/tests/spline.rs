//! A spline extruded stays a spline, whatever it looks like: the kind of the
//! surface follows the type of the profile. Oracles: `C(u) + v e` at equal
//! parameters, which is exact for a surface linear in `v`; the arc's point set;
//! and hand-made nets.

use crate::common;

use common::*;
use geometry::Surface;
use nurbs::{KnotVector, MAX_KNOT, NurbsCurve, NurbsError};
use rcad_construct::{ConstructError, extrude_spline};
use std::f64::consts::FRAC_1_SQRT_2;

/// A quarter of the unit circle in the xy plane: a rational quadratic.
fn arc() -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![p(1.0, 0.0, 0.0), p(1.0, 1.0, 0.0), p(0.0, 1.0, 0.0)],
        vec![1.0, FRAC_1_SQRT_2, 1.0],
    )
    .unwrap()
}

/// Three points seen along `z` as (0,0), (1,h), (2,0): `h` is how far the
/// middle one is from the line through the other two.
fn bump(h: f64) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![p(0.0, 0.0, 0.0), p(1.0, h, 5.0), p(2.0, 0.0, 0.0)],
        vec![1.0, 1.0, 1.0],
    )
    .unwrap()
}

#[test]
fn the_net_is_the_curves_points_and_the_same_pushed_by_the_length() {
    let curve = arc();
    let extrusion = extrude_spline(&curve, v(0.0, 0.0, 1.0), 2.0, tolerance()).unwrap();
    let surface = spline(&extrusion);
    assert_eq!((surface.u_degree(), surface.v_degree()), (2, 1));
    assert_eq!(surface.u_knots(), curve.knots());
    assert_eq!(surface.v_knots().as_slice(), &[0.0, 0.0, 2.0, 2.0]);
    // Control point (i, j) is at i * 2 + j: v runs fastest.
    assert_eq!(
        surface.control_points(),
        &[
            p(1.0, 0.0, 0.0),
            p(1.0, 0.0, 2.0),
            p(1.0, 1.0, 0.0),
            p(1.0, 1.0, 2.0),
            p(0.0, 1.0, 0.0),
            p(0.0, 1.0, 2.0),
        ]
    );
    let w = FRAC_1_SQRT_2;
    assert_eq!(surface.weights(), &[1.0, 1.0, w, w, 1.0, 1.0]);
    assert_eq!((extrusion.map.shear, extrusion.map.scale), (0.0, 1.0));
    assert_eq!(extrusion.deviation, 0.0);
}

#[test]
fn every_point_is_the_profile_point_plus_v_times_the_direction() {
    let curve = arc();
    let cases = [
        (v(0.0, 0.0, 1.0), 2.0),
        (v(1.0, 2.0, 3.0), 4.5),
        (v(-3.0, 0.1, 0.2), 0.25),
        (v(0.0, 0.0, -1.0), 7.0),
    ];
    for (direction, length) in cases {
        let e = direction.normalized().unwrap();
        let extrusion = extrude_spline(&curve, direction, length, tolerance()).unwrap();
        let surface = spline(&extrusion);
        for u in spaced(0.0, 1.0, 10) {
            for w in spaced(0.0, length, 5) {
                let expected = pushed(&curve, u, e, w);
                assert_point(
                    surface.point_at(u, w).unwrap(),
                    [expected.x, expected.y, expected.z],
                    16.0 * EPS * (1.0 + length),
                    &format!("({u}, {w})"),
                );
            }
        }
    }
}

#[test]
fn an_arc_pushed_along_z_is_on_the_unit_cylinder_as_a_point_set() {
    let extrusion = extrude_spline(&arc(), v(0.0, 0.0, 1.0), 2.0, tolerance()).unwrap();
    let surface = spline(&extrusion);
    for u in spaced(0.0, 1.0, 20) {
        for w in spaced(0.0, 2.0, 4) {
            let q = surface.point_at(u, w).unwrap();
            assert_near(q.x.hypot(q.y), 1.0, 4.0 * EPS, "radius");
            assert_near(q.z, w, 4.0 * EPS, "height");
        }
    }
}

#[test]
fn the_kind_follows_the_type_so_a_straight_spline_and_a_round_one_stay_splines() {
    let straight = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 4.0, 4.0]).unwrap(),
        vec![p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0)],
        vec![1.0, 1.0],
    )
    .unwrap();
    let extrusion = extrude_spline(&straight, v(0.0, 1.0, 0.0), 3.0, tolerance()).unwrap();
    spline(&extrusion);
    spline(&extrude_spline(&arc(), v(0.0, 0.0, 1.0), 2.0, tolerance()).unwrap());
}

#[test]
fn weights_far_from_one_are_carried_over_unchanged() {
    let scaled = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        arc().control_points().to_vec(),
        vec![300.0, 300.0 * FRAC_1_SQRT_2, 300.0],
    )
    .unwrap();
    let extrusion = extrude_spline(&scaled, v(0.0, 0.0, 1.0), 2.0, tolerance()).unwrap();
    assert_eq!(
        spline(&extrusion).weights(),
        &[
            300.0,
            300.0,
            300.0 * FRAC_1_SQRT_2,
            300.0 * FRAC_1_SQRT_2,
            300.0,
            300.0
        ]
    );
    // Same surface as the unit-weight one, as a point set.
    let unit = extrude_spline(&arc(), v(0.0, 0.0, 1.0), 2.0, tolerance()).unwrap();
    for u in spaced(0.0, 1.0, 8) {
        for w in spaced(0.0, 2.0, 3) {
            assert_point(
                spline(&extrusion).point_at(u, w).unwrap(),
                {
                    let q = spline(&unit).point_at(u, w).unwrap();
                    [q.x, q.y, q.z]
                },
                16.0 * EPS,
                "scaled weights",
            );
        }
    }
}

#[test]
fn an_interior_knot_stays_a_break_of_the_surface_in_u_only() {
    let curve = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        vec![
            p(0.0, 0.0, 0.0),
            p(1.0, 1.0, 0.0),
            p(2.0, 0.0, 1.0),
            p(3.0, 1.0, 1.0),
        ],
        vec![1.0; 4],
    )
    .unwrap();
    let extrusion = extrude_spline(&curve, v(0.0, 0.0, 1.0), 2.0, tolerance()).unwrap();
    let surface = spline(&extrusion);
    assert_eq!(surface.u_breaks(), vec![1.0]);
    assert_eq!(surface.v_breaks(), Vec::<f64>::new());
}

#[test]
fn the_direction_is_a_ruling_so_the_normal_is_unit_and_across_it() {
    for direction in [v(0.0, 0.0, 1.0), v(1.0, 2.0, 3.0)] {
        let e = direction.normalized().unwrap();
        let extrusion = extrude_spline(&arc(), direction, 2.0, tolerance()).unwrap();
        let surface = spline(&extrusion);
        for u in spaced(0.0, 1.0, 10) {
            for w in spaced(0.0, 2.0, 4) {
                let n = surface.normal(u, w).unwrap();
                assert_near(n.length(), 1.0, 4.0 * EPS, "unit normal");
                assert_near(n.dot(e), 0.0, 64.0 * EPS, "across the ruling");
            }
        }
    }
}

#[test]
fn a_direction_that_is_not_unit_length_gives_the_same_bits() {
    let a = extrude_spline(&arc(), v(0.0, 0.0, 1.0), 2.0, tolerance()).unwrap();
    let b = extrude_spline(&arc(), v(0.0, 0.0, 1e3), 2.0, tolerance()).unwrap();
    assert_eq!(a, b);
}

// Boundaries

#[test]
fn the_length_is_decided_with_less_than_as_for_a_plane() {
    let tol = tolerance().linear();
    let e = v(0.0, 0.0, 1.0);
    assert!(extrude_spline(&arc(), e, tol, tolerance()).is_ok());
    assert!(extrude_spline(&arc(), e, next_down(tol), tolerance()).is_err());
    assert!(extrude_spline(&arc(), e, next_up(tol), tolerance()).is_ok());
}

#[test]
fn the_length_may_be_the_largest_knot_and_no_more() {
    let e = v(0.0, 0.0, 1.0);
    let top = extrude_spline(&arc(), e, MAX_KNOT, tolerance()).unwrap();
    assert_eq!(spline(&top).v_domain().end(), MAX_KNOT);
    match extrude_spline(&arc(), e, next_up(MAX_KNOT), tolerance()) {
        Err(ConstructError::Nurbs(NurbsError::KnotOutOfRange { value, .. })) => {
            assert_eq!(value, next_up(MAX_KNOT));
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_curve_seen_along_the_direction_as_a_line_is_refused_with_less_than() {
    // Seen along z the points are (0,0), (1,h), (2,0): h is the width. Every
    // number is exact, so h = 1e-5 is exactly at the linear tolerance.
    let tol = tolerance().linear();
    let e = v(0.0, 0.0, 1.0);
    assert_eq!(
        extrude_spline(&bump(next_down(tol)), e, 3.0, tolerance()),
        Err(ConstructError::DirectionInProfilePlane)
    );
    assert!(extrude_spline(&bump(tol), e, 3.0, tolerance()).is_ok());
    assert!(extrude_spline(&bump(next_up(tol)), e, 3.0, tolerance()).is_ok());
    assert_eq!(
        extrude_spline(&bump(0.0), e, 3.0, tolerance()),
        Err(ConstructError::DirectionInProfilePlane)
    );
}

#[test]
fn a_planar_curve_pushed_within_its_plane_is_refused_and_out_of_it_is_not() {
    // The arc is in the xy plane.
    for in_plane in [
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
        v(1.0, -2.0, 0.0),
        v(-1.0, -1.0, 0.0),
    ] {
        assert_eq!(
            extrude_spline(&arc(), in_plane, 2.0, tolerance()),
            Err(ConstructError::DirectionInProfilePlane),
            "{in_plane:?}"
        );
    }
    assert!(extrude_spline(&arc(), v(0.0, 0.0, 1.0), 2.0, tolerance()).is_ok());
    assert!(extrude_spline(&arc(), v(1.0, 0.0, 0.1), 2.0, tolerance()).is_ok());
}

#[test]
fn a_curve_whose_points_all_lie_along_the_direction_is_refused() {
    let along = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![p(1.0, 2.0, 0.0), p(1.0, 2.0, 1.0), p(1.0, 2.0, 3.0)],
        vec![1.0; 3],
    )
    .unwrap();
    assert_eq!(
        extrude_spline(&along, v(0.0, 0.0, 1.0), 2.0, tolerance()),
        Err(ConstructError::DirectionInProfilePlane)
    );
    assert_eq!(
        extrude_spline(&along, v(0.0, 0.0, -2.0), 2.0, tolerance()),
        Err(ConstructError::DirectionInProfilePlane)
    );
    // Pushed across, a straight curve is an ordinary strip.
    assert!(extrude_spline(&along, v(1.0, 0.0, 0.0), 2.0, tolerance()).is_ok());
}

#[test]
fn a_straight_curve_is_a_strip_and_a_bent_one_in_a_plane_with_the_direction_is_not() {
    let line = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(2.0, 0.0, 0.0)],
        vec![1.0; 3],
    )
    .unwrap();
    // In the plane of the line and e, whichever way e runs across it.
    for e in [
        v(0.0, 1.0, 0.0),
        v(1.0, 1.0, 0.0),
        v(0.0, 0.0, 1.0),
        v(-1.0, 2.0, 3.0),
    ] {
        assert!(extrude_spline(&line, e, 1.0, tolerance()).is_ok(), "{e:?}");
    }
    // Bending the middle by 2e-5 (twice the tolerance) in the plane of e
    // makes it a planar curve in a plane that holds e.
    let bent = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![p(0.0, 0.0, 0.0), p(1.0, 2e-5, 0.0), p(2.0, 0.0, 0.0)],
        vec![1.0; 3],
    )
    .unwrap();
    assert_eq!(
        extrude_spline(&bent, v(0.0, 1.0, 0.0), 1.0, tolerance()),
        Err(ConstructError::DirectionInProfilePlane)
    );
    assert!(extrude_spline(&bent, v(0.0, 0.0, 1.0), 1.0, tolerance()).is_ok());
}

#[test]
fn a_rational_cubic_with_a_knot_passes_the_shape_checks() {
    let curve = NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0]).unwrap(),
        vec![
            p(0.1, 0.2, 0.3),
            p(1.0, 2.0, 0.5),
            p(2.0, 0.3, 0.1),
            p(3.0, 1.0, 0.7),
            p(4.2, 0.4, 1.1),
        ],
        vec![1.0, 2.0, 1.5, 0.7, 1.0],
    )
    .unwrap();
    let extrusion = extrude_spline(&curve, v(1.0, 2.0, 3.0), 2.0, tolerance()).unwrap();
    shape_checks::check_surface(extrusion.surface.as_surface(), 2, 4.0);
}
