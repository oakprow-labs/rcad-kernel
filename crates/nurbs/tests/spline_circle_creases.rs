//! A circle written as a spline has breaks where its arcs join, and no creases.

use geometry::{Circle, Curve, Frame, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use rcad_nurbs::{NurbsCurve, break_angle, find_creases};
use std::f64::consts::PI;

fn circle(centre: Point3, range: ParameterRange, radius: f64) -> Circle {
    let tol = Tolerance::default();
    let (z, x) = (Vector3::new(1.0, 2.0, 3.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(centre, z, x, tol).unwrap();
    Circle::new(frame, radius, range, tol).unwrap()
}

/// Domains cut into 4, 3, 2 and 1 arcs have 3, 2, 1 and 0 breaks, and
/// no creases at the default angular tolerance. Each control point is rounded
/// to the spacing of its coordinates, so a join's angle is about that over the
/// radius.
#[test]
fn spline_circles_have_breaks_and_no_creases() {
    let tol = Tolerance::default();
    let cases = [
        (ParameterRange::FULL_TURN, 3),
        (ParameterRange::new(0.0, 1.5 * PI).unwrap(), 2),
        (ParameterRange::new(-1.0, 3.0).unwrap(), 2),
        (ParameterRange::new(0.0, PI).unwrap(), 1),
        (ParameterRange::new(0.5, 1.0).unwrap(), 0),
    ];
    let centre = Point3::new(1.0, -2.0, 3.0);
    for radius in [1e-3, 1.0, 2.5, 1e4] {
        for (range, breaks) in &cases {
            let curve = NurbsCurve::from_circle(&circle(centre, *range, radius)).unwrap();
            let joins = curve.breaks();
            assert_eq!(joins.len(), *breaks, "{range:?}");
            let rounding = 8.0 * f64::EPSILON * (radius + 4.0) / radius;
            assert!(rounding < tol.angular());
            for &u in &joins {
                let angle = break_angle(&curve, u, tol).unwrap();
                assert!(angle < rounding, "radius {radius} u {u}: {angle}");
            }
            assert!(find_creases(&curve, tol.angular(), tol).unwrap().is_empty());
            assert_eq!(
                curve.split_at_creases(tol.angular(), tol).unwrap(),
                vec![curve.clone()]
            );
        }
    }
}

/// A limit: a circle of radius 1 mm, 1 km from the origin, has joins
/// that rounding turns by more than the default angular tolerance. A larger
/// crease angle leaves it whole.
#[test]
fn a_small_circle_far_away_needs_a_larger_crease_angle() {
    let tol = Tolerance::default();
    let far = circle(Point3::new(1e6, -1e6, 1e6), ParameterRange::FULL_TURN, 1.0);
    let curve = NurbsCurve::from_circle(&far).unwrap();
    let largest = curve
        .breaks()
        .iter()
        .map(|&u| break_angle(&curve, u, tol).unwrap())
        .fold(0.0, f64::max);
    assert!(largest > tol.angular(), "{largest}");
    assert!(largest < 8.0 * f64::EPSILON * 1.8e6, "{largest}");
    assert!(!find_creases(&curve, tol.angular(), tol).unwrap().is_empty());
    assert!(find_creases(&curve, 1e-6, tol).unwrap().is_empty());
}
