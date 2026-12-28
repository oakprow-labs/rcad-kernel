//! Fitted edges: the ellipse that a plane cuts from a cylinder, as the cubic
//! splines that an edge of an earlier boolean would have. They are near the
//! ellipse but not on it, so they leave the wall and come back.

use crate::curve_conic_cylinder::{axis_cylinder, cylinder_of};
use crate::curve_roots::{BINARY, expect_points, point, solve, vector};
use crate::curve_spline_oracle::{judged, samples};
use crate::fixtures::{frame, plane, tol};
use fit::{ApproximationLimits, EndCondition, FitTolerance, approximate_curve};
use geometry::{Plane, Point3, Vector3};
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::CurveSurfaceIntersection::LiesIn;
use std::f64::consts::{PI, TAU};

const RADIUS: f64 = 10.0;
const LINEAR: f64 = 1e-5;

/// The ellipse in the plane `z = y / 2`, by the angle about the axis.
fn on_the_ellipse(angle: f64) -> Point3 {
    let (sin, cos) = angle.sin_cos();
    point([RADIUS * cos, RADIUS * sin, 0.5 * RADIUS * sin])
}

fn velocity(angle: f64) -> Vector3 {
    let (sin, cos) = angle.sin_cos();
    vector([-RADIUS * sin, RADIUS * cos, 0.5 * RADIUS * cos])
}

fn cutting_plane() -> Plane {
    let f = frame([0.0; 3], [0.0, -0.5, 1.0], [1.0, 0.0, 0.0]);
    plane(f, (-50.0, 50.0), (-50.0, 50.0))
}

/// The ellipse as `count` cubics that have its points and its velocities at the
/// knots.
fn through_its_points(count: usize) -> NurbsCurve {
    let step = TAU / count as f64;
    let (mut knots, mut points) = (vec![0.0; 2], Vec::new());
    for at in (0..=count).map(|i| step * i as f64) {
        let arm = velocity(at) * (step / 3.0);
        points.extend([on_the_ellipse(at) - arm, on_the_ellipse(at) + arm]);
        knots.extend([at; 2]);
    }
    knots.extend([TAU; 2]);
    let last = points.len() - 1;
    points[0] = on_the_ellipse(0.0);
    points[last] = points[0];
    let weights = vec![1.0; points.len()];
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, weights).unwrap()
}

/// The ellipse from `start` to `end`, fitted to within a tenth of the tolerance
/// of 2000 of its points.
fn fitted(start: f64, end: f64) -> NurbsCurve {
    let angles: Vec<f64> = (0..=2000)
        .map(|i| start + (end - start) * f64::from(i) / 2000.0)
        .collect();
    let points: Vec<Point3> = angles.iter().map(|&t| on_the_ellipse(t)).collect();
    let limits = ApproximationLimits {
        tolerance: FitTolerance::new(0.1 * LINEAR).unwrap(),
        max_interior_knots: 200,
    };
    let at = |position| EndCondition::Fixed {
        position,
        derivatives: &[],
    };
    let (first, last) = (at(points[0]), at(points[2000]));
    let fit = approximate_curve(3, &angles, &points, first, last, limits);
    fit.unwrap().curve
}

/// Between two knots the cubics are further from the axis than the ellipse, by
/// 60 tolerances.
#[test]
fn sixteen_cubics_through_points_of_the_wall_touch_it_at_each_of_them() {
    let curve = through_its_points(16);
    let wall = cylinder_of(RADIUS);
    let between = curve.point_at(PI / 16.0).unwrap();
    let off = between.x.hypot(between.y) - RADIUS;
    assert!(off.abs() > 10.0 * LINEAR, "{off}");
    let result = solve(&curve, &wall, tol());
    let expected: Vec<_> = (0..16)
        .map(|i| (TAU * f64::from(i) / 16.0, Tangent))
        .collect();
    expect_points(&curve, &wall, &result, tol(), &expected);
    let knots = curve.knots().as_slice();
    assert!(result.points().iter().all(|p| knots.contains(&p.parameter)));
}

#[test]
fn a_fitted_edge_lies_in_its_cylinder_and_in_its_plane() {
    for (start, end) in [(0.0, TAU), (0.3, 2.9)] {
        let curve = fitted(start, end);
        for on in [
            &cylinder_of(RADIUS) as &dyn geometry::Surface,
            &cutting_plane(),
        ] {
            let LiesIn { deviation, .. } = solve(&curve, on, tol()) else {
                panic!("from {start} to {end}");
            };
            assert!(deviation < 0.11 * LINEAR, "{deviation}");
        }
    }
}

/// The plane `y = 3` cuts the ellipse where the sine of the angle is 0.3.
#[test]
fn a_fitted_edge_crosses_another_plane_where_the_ellipse_does() {
    let curve = fitted(0.0, TAU);
    let f = frame([0.0, 3.0, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    let across = plane(f, (-50.0, 50.0), (-50.0, 50.0));
    let result = solve(&curve, &across, tol());
    let first = 0.3f64.asin();
    let points = result.points();
    assert_eq!(points.len(), 2, "{result:?}");
    for (found, angle) in points.iter().zip([first, PI - first]) {
        let apart = (found.point - on_the_ellipse(angle)).length();
        assert!(apart < 0.2 * LINEAR, "{apart}");
        assert_eq!(found.contact, Transversal);
    }
}

/// With the axis moved by `by` along x the wall is that far from the edge at the
/// angle 0, less the error of the fit, and as far on the other side at `PI`.
#[test]
fn a_fitted_edge_beside_its_cylinder_is_judged_by_the_tolerance() {
    let curve = fitted(-2.5, 3.6);
    let mut touches = 0;
    for by in [0.3, 0.8, 0.95, 1.0, 1.05, 1.2, 3.0] {
        let wall = axis_cylinder([-by * LINEAR, 0.0, 0.0], RADIUS);
        let gap = |p: [f64; 3]| (p[0] + by * LINEAR).hypot(p[1]) - RADIUS;
        let heights = samples(&curve, gap).into_iter();
        // `judged` has the binary tolerance.
        let scale = BINARY / LINEAR;
        let heights: Vec<f64> = heights.map(|h| h * scale).collect();
        let expected = judged(&heights, 1e-8 * BINARY).unwrap();
        let result = solve(&curve, &wall, tol());
        match (&expected, &result) {
            (Err(largest), LiesIn { deviation, .. }) => {
                assert!(by < 1.1);
                assert!((largest / scale - deviation).abs() < 1e-4 * LINEAR);
            }
            (Ok(expected), found) if !matches!(found, LiesIn { .. }) => {
                assert!(by > 0.9);
                let expected: Vec<_> = expected.iter().map(|&(contact, _)| contact).collect();
                let found: Vec<_> = found.points().iter().map(|p| p.contact).collect();
                assert_eq!(found, expected, "{by}");
                touches += found.len();
            }
            _ => panic!("{by}: {expected:?}, {result:?}"),
        }
    }
    assert!(touches > 6, "{touches}");
}
