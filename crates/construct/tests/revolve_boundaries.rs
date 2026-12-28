//! The edges of what `revolve_spline` accepts, and the order it reports them
//! in: the angle, the distance from the axis, the plane of the profile, the
//! far side of the axis, and `RevolutionMap::apply`'s domain. Each threshold
//! is tried just under, at, and just over, with `<` against `<=` as the spec
//! gives it.
//!
//! The axis is `z` through the origin throughout. A profile in the plane
//! `y = 0` whose farthest control point has `x > 0` has the profile plane's
//! `x` axis along `+x` and `y` along `+y`, so a control point's signed radius
//! is its `x` and its out-of-plane offset its `y`, exactly.
//!
//! Oracles: the thresholds themselves (`1e-5`, written as the same literal the
//! tolerance holds, so that `r * angle` is exact where `r` is a power of two);
//! `next_up`/`next_down` for the neighbours. A value just above `-linear` is
//! `-next_down(linear)`: `next_up` of a negative number goes away from zero.

use crate::common;

use common::*;
use geometry::{Curve, GeometryError, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{AngleMap, KnotVector, NurbsCurve, NurbsError};
use rcad_construct::{ConstructError, Revolution, RevolvedSurface, revolve_spline};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn z() -> Vector3 {
    v(0.0, 0.0, 1.0)
}

fn origin() -> Point3 {
    p(0.0, 0.0, 0.0)
}

fn linear() -> f64 {
    tolerance().linear()
}

/// The clamped polyline of degree 1 through `points`, parameter 0, 1, ...
fn poly(points: &[Point3]) -> NurbsCurve {
    let n = points.len();
    let mut knots = vec![0.0];
    knots.extend((0..n).map(|i| i as f64));
    knots.push((n - 1) as f64);
    NurbsCurve::new(
        KnotVector::new(1, knots).unwrap(),
        points.to_vec(),
        vec![1.0; n],
    )
    .unwrap()
}

/// A quadratic Bezier arc with the given three control points.
fn quad(a: Point3, b: Point3, c: Point3) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![a, b, c],
        vec![1.0; 3],
    )
    .unwrap()
}

/// A segment parallel to the axis at distance `r`: `(r, 0, 0)` to `(r, 0, 1)`.
fn wall(r: f64) -> NurbsCurve {
    poly(&[p(r, 0.0, 0.0), p(r, 0.0, 1.0)])
}

fn rev(curve: &NurbsCurve, angle: f64) -> Result<Revolution, ConstructError> {
    revolve_spline(curve, origin(), z(), angle, tolerance())
}

fn arcs(revolution: &Revolution) -> usize {
    match &revolution.surface {
        RevolvedSurface::Spline(surface) => (surface.u_knots().control_point_count() - 1) / 2,
        other => panic!("expected a spline surface, got {other:?}"),
    }
}

fn geo_err(error: GeometryError) -> ConstructError {
    ConstructError::Geometry(error)
}

// Axis

#[test]
fn an_axis_without_a_direction_is_refused_and_a_length_is_ignored() {
    let curve = wall(1.0);
    for direction in [
        v(0.0, 0.0, 0.0),
        v(f64::NAN, 0.0, 1.0),
        v(0.0, f64::INFINITY, 1.0),
    ] {
        assert_eq!(
            revolve_spline(&curve, origin(), direction, 1.0, tolerance()).unwrap_err(),
            geo_err(GeometryError::InvalidDirection),
            "{direction:?}"
        );
    }
    assert!(revolve_spline(&curve, origin(), v(0.0, 0.0, 7.0), 1.0, tolerance()).is_ok());
}

#[test]
fn an_axis_origin_that_is_not_finite_is_refused() {
    let curve = wall(1.0);
    for point in [
        p(f64::NAN, 0.0, 0.0),
        p(0.0, f64::INFINITY, 0.0),
        p(0.0, 0.0, -f64::INFINITY),
    ] {
        assert_eq!(
            revolve_spline(&curve, point, z(), 1.0, tolerance()).unwrap_err(),
            geo_err(GeometryError::NonFinitePoint),
            "{point:?}"
        );
    }
}

// Angle

#[test]
fn a_full_turn_is_accepted_in_four_arcs_and_one_ulp_more_is_refused() {
    let curve = wall(1.0);
    assert_eq!(arcs(&rev(&curve, TAU).unwrap()), 4);
    assert_eq!(
        rev(&curve, next_up(TAU)).unwrap_err(),
        geo_err(GeometryError::ExceedsFullTurn {
            domain: range(0.0, next_up(TAU))
        })
    );
    // Far past it too.
    assert!(matches!(
        rev(&curve, 7.0).unwrap_err(),
        ConstructError::Geometry(GeometryError::ExceedsFullTurn { .. })
    ));
}

#[test]
fn a_quarter_turn_is_one_arc_and_one_ulp_more_is_two() {
    // An arc is at most a quarter turn: `<=`.
    let curve = wall(1.0);
    assert_eq!(arcs(&rev(&curve, next_down(FRAC_PI_2)).unwrap()), 1);
    assert_eq!(arcs(&rev(&curve, FRAC_PI_2).unwrap()), 1);
    assert_eq!(arcs(&rev(&curve, next_up(FRAC_PI_2)).unwrap()), 2);
    // The same at two and three quarters: 2 arcs up to PI, 3 up to 3 PI / 2.
    assert_eq!(arcs(&rev(&curve, PI).unwrap()), 2);
    assert_eq!(arcs(&rev(&curve, next_up(PI)).unwrap()), 3);
    assert_eq!(arcs(&rev(&curve, 3.0 * FRAC_PI_2).unwrap()), 3);
    assert_eq!(arcs(&rev(&curve, next_up(3.0 * FRAC_PI_2)).unwrap()), 4);
}

#[test]
fn an_angle_that_is_not_a_positive_number_is_refused_with_its_value() {
    let curve = wall(1.0);
    for angle in [
        0.0,
        -0.0,
        -1.0,
        -f64::MIN_POSITIVE,
        f64::NEG_INFINITY,
        f64::INFINITY,
    ] {
        match rev(&curve, angle).unwrap_err() {
            ConstructError::InvalidAngle { angle: carried } => {
                assert_eq!(carried.to_bits(), angle.to_bits(), "{angle:?}");
            }
            other => panic!("{angle:?}: {other:?}"),
        }
    }
    match rev(&curve, f64::NAN).unwrap_err() {
        ConstructError::InvalidAngle { angle } => assert!(angle.is_nan()),
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_sweep_is_accepted_at_the_tolerance_and_refused_just_under() {
    // r_max * angle against the linear tolerance, `<`. With r = 1 or 2 the
    // product is exact, so the value in the error is too.
    let tol = linear();
    assert_eq!(tol, 1e-5);
    let at = rev(&wall(1.0), tol).unwrap();
    assert!(!at.collapsed.v_start && !at.collapsed.v_end);
    assert_eq!(
        rev(&wall(1.0), next_down(tol)).unwrap_err(),
        geo_err(GeometryError::ExtentBelowTolerance {
            extent: next_down(tol)
        })
    );
    assert!(rev(&wall(1.0), next_up(tol)).is_ok());
    // r_max is the largest control point's distance, not the first.
    let curve = poly(&[p(1.0, 0.0, 0.0), p(2.0, 0.0, 1.0)]);
    assert!(rev(&curve, 0.5e-5).is_ok());
    assert_eq!(
        rev(&curve, next_down(0.5e-5)).unwrap_err(),
        geo_err(GeometryError::ExtentBelowTolerance {
            extent: next_down(1e-5)
        })
    );
}

// Distance from the axis

#[test]
fn an_end_closer_than_the_tolerance_is_collapsed_and_one_at_it_is_not() {
    // `<`, as Tolerance::is_zero. The other end is at radius 1.
    let tol = linear();
    for (d, collapsed) in [(next_down(tol), true), (tol, false), (next_up(tol), false)] {
        let start = rev(&poly(&[p(d, 0.0, 0.0), p(1.0, 0.0, 1.0)]), 1.0).unwrap();
        assert_eq!(
            (start.collapsed.v_start, start.collapsed.v_end),
            (collapsed, false),
            "start at {d:e}"
        );
        let end = rev(&poly(&[p(1.0, 0.0, 0.0), p(d, 0.0, 1.0)]), 1.0).unwrap();
        assert_eq!(
            (end.collapsed.v_start, end.collapsed.v_end),
            (false, collapsed),
            "end at {d:e}"
        );
    }
}

#[test]
fn a_collapsed_row_is_not_snapped_onto_the_axis() {
    let d = next_down(linear());
    let revolution = rev(&poly(&[p(d, 0.0, 0.0), p(1.0, 0.0, 1.0)]), 1.0).unwrap();
    let RevolvedSurface::Spline(surface) = &revolution.surface else {
        panic!("{:?}", revolution.surface);
    };
    // Row u = 0, first control point: the profile's, bit for bit.
    assert_eq!(surface.control_points()[0], p(d, 0.0, 0.0));
}

#[test]
fn a_profile_all_closer_than_the_tolerance_is_on_the_axis() {
    let d = next_down(linear());
    assert_eq!(
        rev(&wall(d), 1.0).unwrap_err(),
        ConstructError::ProfileOnAxis
    );
    assert_eq!(
        rev(&poly(&[p(0.0, 0.0, 0.0), p(0.0, 0.0, 1.0)]), 1.0).unwrap_err(),
        ConstructError::ProfileOnAxis
    );
    // One control point at the tolerance is enough: the profile is accepted,
    // with the nearer end collapsed.
    let revolution = rev(&poly(&[p(d, 0.0, 0.0), p(linear(), 0.0, 1.0)]), TAU).unwrap();
    assert_eq!(
        (revolution.collapsed.v_start, revolution.collapsed.v_end),
        (true, false)
    );
    // A middle control point decides as well as an end.
    let revolution = rev(
        &poly(&[p(d, 0.0, 0.0), p(linear(), 0.0, 1.0), p(d, 0.0, 2.0)]),
        TAU,
    )
    .unwrap();
    assert_eq!(
        (revolution.collapsed.v_start, revolution.collapsed.v_end),
        (true, true)
    );
}

#[test]
fn the_tolerance_given_is_the_one_used_for_the_axis() {
    // 5e-4 from the axis is on it for 1e-3, and a profile for 1e-5.
    let coarse = Tolerance::new(1e-3, 1e-3).unwrap();
    let curve = wall(5e-4);
    assert!(rev(&curve, 1.0).is_ok());
    assert_eq!(
        revolve_spline(&curve, origin(), z(), 1.0, coarse).unwrap_err(),
        ConstructError::ProfileOnAxis
    );
}

// The plane of the profile

#[test]
fn an_offset_from_the_plane_is_accepted_under_the_tolerance_and_refused_at_it() {
    // (2, 0, 0) is the farthest, so the plane's x is +x and its y is +y; the
    // second point is off the plane by exactly its y.
    let tol = linear();
    let with = |eta: f64| poly(&[p(2.0, 0.0, 0.0), p(1.0, eta, 1.0)]);
    for eta in [next_down(tol), -next_down(tol), 0.0] {
        assert!(rev(&with(eta), 1.0).is_ok(), "{eta:e}");
    }
    for eta in [tol, -tol, next_up(tol), 1.0] {
        assert_eq!(
            rev(&with(eta), 1.0).unwrap_err(),
            ConstructError::ProfileNotInAxisPlane,
            "{eta:e}"
        );
    }
    // A middle control point counts too.
    let curve = quad(p(2.0, 0.0, 0.0), p(1.0, tol, 1.0), p(2.0, 0.0, 2.0));
    assert_eq!(
        rev(&curve, 1.0).unwrap_err(),
        ConstructError::ProfileNotInAxisPlane
    );
}

#[test]
fn an_offset_under_the_tolerance_is_revolved_as_given() {
    // No projection into the plane: the u = 0 row keeps the offset.
    let eta = next_down(linear());
    let revolution = rev(&poly(&[p(2.0, 0.0, 0.0), p(1.0, eta, 1.0)]), 1.0).unwrap();
    let RevolvedSurface::Spline(surface) = &revolution.surface else {
        panic!("{:?}", revolution.surface);
    };
    assert_eq!(surface.control_points()[1], p(1.0, eta, 1.0));
}

// The far side of the axis

#[test]
fn a_control_point_at_minus_the_tolerance_crosses_and_one_just_above_does_not() {
    // rho = x. `<=`: -linear itself crosses.
    let tol = linear();
    let above = -next_down(tol);
    assert!(above > -tol);
    let with = |rho: f64| poly(&[p(2.0, 0.0, 0.0), p(rho, 0.0, 1.0)]);
    assert_eq!(
        rev(&with(-tol), 1.0).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    assert_eq!(
        rev(&with(next_up(-tol)), 1.0).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    assert_eq!(
        rev(&with(-1.0), 1.0).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    // Just above: accepted, and the end is collapsed (|rho| < linear).
    let revolution = rev(&with(above), 1.0).unwrap();
    assert!(revolution.collapsed.v_end && !revolution.collapsed.v_start);
    assert!(rev(&with(0.0), 1.0).is_ok());
    // The first control point as well.
    let first = poly(&[p(-tol, 0.0, 0.0), p(2.0, 0.0, 1.0)]);
    assert_eq!(
        rev(&first, 1.0).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    assert!(rev(&poly(&[p(above, 0.0, 0.0), p(2.0, 0.0, 1.0)]), 1.0).is_ok());
}

#[test]
fn a_spline_is_judged_by_its_control_points_not_by_its_curve() {
    // The curve's smallest x is 1 (at t = 1/2), but the middle control point
    // is at -linear: refused, as the spec says (the test is conservative).
    let tol = linear();
    let curve = quad(p(2.0, 0.0, 0.0), p(-tol, 0.0, 1.0), p(2.0, 0.0, 2.0));
    let min = (0..=100)
        .map(|i| curve.evaluate(i as f64 / 100.0).unwrap().x)
        .fold(f64::INFINITY, f64::min);
    assert!(min > 0.99, "the curve itself stays on one side: {min}");
    assert_eq!(
        rev(&curve, 1.0).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    let curve = quad(
        p(2.0, 0.0, 0.0),
        p(-next_down(tol), 0.0, 1.0),
        p(2.0, 0.0, 2.0),
    );
    assert!(rev(&curve, 1.0).is_ok());
}

// Error order

#[test]
fn the_axis_is_checked_before_the_angle() {
    let curve = wall(1.0);
    assert_eq!(
        revolve_spline(&curve, origin(), v(0.0, 0.0, 0.0), f64::NAN, tolerance()).unwrap_err(),
        geo_err(GeometryError::InvalidDirection)
    );
    assert_eq!(
        revolve_spline(&curve, p(f64::NAN, 0.0, 0.0), z(), f64::NAN, tolerance()).unwrap_err(),
        geo_err(GeometryError::NonFinitePoint)
    );
    assert_eq!(
        revolve_spline(&curve, origin(), v(0.0, 0.0, 0.0), 7.0, tolerance()).unwrap_err(),
        geo_err(GeometryError::InvalidDirection)
    );
    // Both faults of the axis: the direction is listed first.
    assert_eq!(
        revolve_spline(
            &curve,
            p(f64::NAN, 0.0, 0.0),
            v(0.0, 0.0, 0.0),
            1.0,
            tolerance()
        )
        .unwrap_err(),
        geo_err(GeometryError::InvalidDirection)
    );
}

#[test]
fn the_angle_is_checked_before_the_profile() {
    // On the axis, out of plane, crossing, too thin a sweep, and too large.
    let on_axis = wall(0.0);
    let out_of_plane = poly(&[p(2.0, 0.0, 0.0), p(1.0, 1.0, 1.0)]);
    let crossing = poly(&[p(2.0, 0.0, 0.0), p(-1.0, 0.0, 1.0)]);
    for curve in [&on_axis, &out_of_plane, &crossing] {
        match rev(curve, f64::NAN).unwrap_err() {
            ConstructError::InvalidAngle { angle } => assert!(angle.is_nan()),
            other => panic!("{other:?}"),
        }
        assert_eq!(
            rev(curve, 0.0).unwrap_err(),
            ConstructError::InvalidAngle { angle: 0.0 }
        );
        assert_eq!(
            rev(curve, next_up(TAU)).unwrap_err(),
            geo_err(GeometryError::ExceedsFullTurn {
                domain: range(0.0, next_up(TAU))
            })
        );
    }
}

#[test]
fn a_profile_on_the_axis_is_reported_before_a_sweep_that_is_too_small() {
    // r_max * angle = 1e-5 * 1e-3 is far under the tolerance as well.
    let d = next_down(linear());
    assert_eq!(
        rev(&wall(d), 1e-3).unwrap_err(),
        ConstructError::ProfileOnAxis
    );
    // Out of plane and on the axis cannot hold together, nor crossing and on
    // the axis: |eta| and |rho| are at most the distance from the axis.
}

#[test]
fn leaving_the_plane_is_reported_before_crossing_the_axis() {
    // The second point is 1 mm out of the plane and 1 mm past the axis.
    let curve = poly(&[p(2.0, 0.0, 0.0), p(-1.0, 1.0, 1.0)]);
    assert_eq!(
        rev(&curve, 1.0).unwrap_err(),
        ConstructError::ProfileNotInAxisPlane
    );
    // Without the offset, the crossing is what is found.
    let curve = poly(&[p(2.0, 0.0, 0.0), p(-1.0, 0.0, 1.0)]);
    assert_eq!(
        rev(&curve, 1.0).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
}

#[test]
fn leaving_the_plane_is_reported_before_a_sweep_that_is_too_small() {
    let curve = poly(&[p(2.0, 0.0, 0.0), p(1.0, 1.0, 1.0)]);
    assert_eq!(
        rev(&curve, 1e-8).unwrap_err(),
        ConstructError::ProfileNotInAxisPlane
    );
}

#[test]
fn crossing_the_axis_is_reported_before_a_sweep_that_is_too_small() {
    // r_max = 2, angle = 1e-6: extent 2e-6 is under the tolerance as well.
    let curve = poly(&[p(2.0, 0.0, 0.0), p(-linear(), 0.0, 1.0)]);
    assert_eq!(
        rev(&curve, 1e-6).unwrap_err(),
        ConstructError::ProfileCrossesAxis
    );
    // With the crossing removed it is the extent.
    let curve = poly(&[p(2.0, 0.0, 0.0), p(0.0, 0.0, 1.0)]);
    assert_eq!(
        rev(&curve, 1e-6).unwrap_err(),
        geo_err(GeometryError::ExtentBelowTolerance { extent: 2e-6 })
    );
}

// Building

#[test]
fn a_profile_too_large_to_revolve_gives_overflow() {
    // The corners of a quarter-turn arc lie sqrt(2) times as far out as the
    // profile, past the largest f64.
    let huge = 1.5e308;
    let curve = poly(&[p(huge, 0.0, 0.0), p(huge, 0.0, 1.0)]);
    assert_eq!(
        rev(&curve, FRAC_PI_2).unwrap_err(),
        ConstructError::Nurbs(NurbsError::Overflow)
    );
    // The same profile at a size well inside the range is fine.
    assert!(rev(&poly(&[p(1e300, 0.0, 0.0), p(1e300, 0.0, 1.0)]), FRAC_PI_2).is_ok());
}

// RevolutionMap::apply

#[test]
fn the_map_takes_the_angle_from_zero_to_the_turn_and_not_a_hair_beyond() {
    let curve = poly(&[p(2.0, 0.0, 0.0), p(1.0, 0.0, 1.0)]);
    for turn in [1.0, FRAC_PI_2, PI, TAU] {
        let revolution = rev(&curve, turn).unwrap();
        let map = revolution.map;
        let angles = AngleMap::from_circle(&circle(
            frame(origin(), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
            1.0,
            range(0.0, turn),
        ));
        // Both ends, and any t: the profile's parameter is not checked.
        for t in [0.0, 0.5, 1.0, -3.0, 1e9] {
            assert_eq!(map.apply(t, 0.0), Ok((0.0, t)), "turn {turn}, t {t}");
            let (u, w) = map.apply(t, turn).unwrap();
            assert_eq!(u, angles.parameter_at(turn).unwrap(), "turn {turn}");
            assert_eq!(w, t);
        }
        // The end of the turn is the end of the surface's u domain.
        let surface = revolution.surface.as_surface();
        assert_near(
            map.apply(0.5, turn).unwrap().0,
            surface.u_domain().end(),
            8.0 * EPS,
            "end of u",
        );
        // Outside: one step under zero, one over the turn, NaN, infinities.
        let below = -f64::from_bits(1);
        for angle in [
            below,
            next_up(turn),
            -1.0,
            turn + 1.0,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ] {
            assert_eq!(
                map.apply(0.5, angle),
                Err(geo_err(GeometryError::ParameterOutOfDomain {
                    parameter: angle,
                    domain: range(0.0, turn)
                })),
                "turn {turn}, angle {angle:e}"
            );
        }
        match map.apply(0.5, f64::NAN) {
            Err(ConstructError::Geometry(GeometryError::ParameterOutOfDomain {
                parameter,
                domain,
            })) => {
                assert!(parameter.is_nan());
                assert_eq!(domain, range(0.0, turn));
            }
            other => panic!("{other:?}"),
        }
    }
}

#[test]
fn the_map_lands_on_the_profile_at_angle_zero() {
    let curve = poly(&[p(2.0, 0.0, 0.0), p(1.0, 0.0, 1.0)]);
    let revolution = rev(&curve, 1.0).unwrap();
    let surface = revolution.surface.as_surface();
    for t in [0.0, 0.25, 1.0] {
        let (u, w) = revolution.map.apply(t, 0.0).unwrap();
        let q = surface.evaluate(u, w).unwrap();
        let expected = curve.evaluate(t).unwrap();
        assert_point(q, [expected.x, expected.y, expected.z], 1e-12, "row 0");
    }
}
