//! What the curve with curve tests share. `solve` also reads every point and
//! stretch of a result back through the curves, and solves the two curves the
//! other way round, so that every case is a test of both.

use crate::curve_roots::{BINARY, level_plane, point, vector};
use crate::fixtures::{frame, range, tol};
use geometry::{Circle, Curve, Cylinder, Ellipse, Line, ParameterRange, Plane, Point3, Surface};
use numeric::Tolerance;
use rcad_intersect::{Contact, CurveCurveIntersection, intersect_curve_curve};
use std::f64::consts::TAU;

pub fn segment(a: [f64; 3], b: [f64; 3]) -> Line {
    Line::between(point(a), point(b), tol()).unwrap()
}

/// A circle in the plane `z = center[2]`, with angle 0 towards `x`.
pub fn circle(center: [f64; 3], x: [f64; 3], radius: f64, domain: (f64, f64)) -> Circle {
    let f = frame(center, [0.0, 0.0, 1.0], x);
    Circle::new(f, radius, range(domain.0, domain.1), tol()).unwrap()
}

/// A whole circle about `(x, y, 0)`, with angle 0 along the x axis.
pub fn round(x: f64, y: f64, radius: f64) -> Circle {
    circle([x, y, 0.0], [1.0, 0.0, 0.0], radius, (0.0, TAU))
}

/// An arc about the origin of `z = 0`, of radius 8.
pub fn arc(start: f64, end: f64) -> Circle {
    circle([0.0; 3], [1.0, 0.0, 0.0], 8.0, (start, end))
}

/// A whole ellipse about the origin of `z = 0`.
pub fn oval(x: [f64; 3], x_radius: f64, y_radius: f64) -> Ellipse {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], x);
    Ellipse::new(f, x_radius, y_radius, ParameterRange::FULL_TURN, tol()).unwrap()
}

pub fn floor() -> Plane {
    level_plane(0.0, 100.0)
}

/// The cylinder of radius 8 about the z axis.
pub fn can() -> Cylinder {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    Cylinder::new(f, 8.0, ParameterRange::FULL_TURN, range(-50.0, 50.0), tol()).unwrap()
}

/// The ellipse of the points of `can` at height `height + slope * x`.
pub fn cut(height: f64, slope: f64) -> Ellipse {
    let f = frame([0.0, 0.0, height], [-slope, 0.0, 1.0], [1.0, 0.0, slope]);
    let long = 8.0 * slope.hypot(1.0);
    Ellipse::new(f, long, 8.0, ParameterRange::FULL_TURN, tol()).unwrap()
}

fn gap(a: Point3, b: Point3) -> f64 {
    let d = vector([a.x - b.x, a.y - b.y, a.z - b.z]);
    d.length()
}

/// The result for `first` and `second`, checked against the curves and against
/// the result for `second` and `first`.
pub fn solve(
    first: &dyn Curve,
    second: &dyn Curve,
    on: &dyn Surface,
    tolerance: Tolerance,
) -> CurveCurveIntersection {
    let result = intersect_curve_curve(first, second, on, tolerance).unwrap();
    read_back(first, second, tolerance, &result);
    let swapped = intersect_curve_curve(second, first, on, tolerance).unwrap();
    read_back(second, first, tolerance, &swapped);
    mirrored(&result, &swapped);
    result
}

fn read_back(
    first: &dyn Curve,
    second: &dyn Curve,
    tolerance: Tolerance,
    result: &CurveCurveIntersection,
) {
    for p in result.points() {
        assert_eq!(first.evaluate(p.parameter_first).unwrap(), p.point, "{p:?}");
        let other = second.evaluate(p.parameter_second).unwrap();
        assert!(gap(p.point, other) < tolerance.linear(), "{p:?}");
    }
    for o in result.overlaps() {
        let at = |curve: &dyn Curve, u: f64| curve.evaluate(u).unwrap();
        let (a, b) = (o.range_first, o.range_second);
        let (near, far) = if o.same_direction {
            (b.start(), b.end())
        } else {
            (b.end(), b.start())
        };
        for (u, v) in [(a.start(), near), (a.end(), far)] {
            assert!(
                gap(at(first, u), at(second, v)) < tolerance.linear(),
                "{o:?}"
            );
        }
        let share = |r: ParameterRange, i: u32, of: u32| {
            (r.start() + r.length() * f64::from(i) / f64::from(of)).min(r.end())
        };
        for i in 0..=16 {
            let on_first = at(first, share(a, i, 16));
            let nearest = (0..=4096)
                .map(|j| gap(on_first, at(second, share(b, j, 4096))))
                .fold(f64::INFINITY, f64::min);
            assert!(
                nearest < tolerance.linear() + b.length() * 16.0 / 4096.0,
                "{o:?}"
            );
        }
    }
}

/// Whether two parameters are one, a whole turn of a closed curve aside.
fn same(a: f64, b: f64, within: f64) -> bool {
    let d = (a - b).rem_euclid(TAU);
    (a - b).abs() < within || d < within || TAU - d < within
}

fn mirrored(result: &CurveCurveIntersection, swapped: &CurveCurveIntersection) {
    let what = format!("{result:?}\n{swapped:?}");
    assert_eq!(result.points().len(), swapped.points().len(), "{what}");
    for p in result.points() {
        let found = swapped.points().iter().any(|q| {
            same(p.parameter_first, q.parameter_second, 1e-9)
                && same(p.parameter_second, q.parameter_first, 1e-9)
                && p.contact == q.contact
        });
        assert!(found, "{what}");
    }
    assert_eq!(result.overlaps().len(), swapped.overlaps().len(), "{what}");
    let ends = |r: ParameterRange| [r.start(), r.end()];
    let close = |a: ParameterRange, b: ParameterRange| {
        ends(a)
            .iter()
            .zip(ends(b))
            .all(|(x, y)| (x - y).abs() < 1e-9)
    };
    for o in result.overlaps() {
        let found = swapped.overlaps().iter().any(|q| {
            close(o.range_first, q.range_second)
                && close(o.range_second, q.range_first)
                && o.same_direction == q.same_direction
        });
        assert!(found, "{what}");
    }
}

/// The points, as `(parameter_first, parameter_second, contact)` in any order.
pub fn expect_points(result: &CurveCurveIntersection, expected: &[(f64, f64, Contact)]) {
    let points = result.points();
    assert_eq!(points.len(), expected.len(), "{result:?} for {expected:?}");
    for (a, b, contact) in expected {
        let found = points.iter().any(|p| {
            same(p.parameter_first, *a, 1e-6)
                && same(p.parameter_second, *b, 1e-6)
                && p.contact == *contact
        });
        assert!(found, "{result:?} for {expected:?}");
    }
    let ascending = points
        .windows(2)
        .all(|w| w[0].parameter_first <= w[1].parameter_first);
    assert!(ascending, "{result:?}");
}

/// One stretch: the ends on the first curve, on the second, and whether the two
/// run the same way.
pub type Stretch = ((f64, f64), (f64, f64), bool);

/// The stretches, in the order of the first curve's parameter.
pub fn expect_overlaps(result: &CurveCurveIntersection, expected: &[Stretch]) {
    let overlaps = result.overlaps();
    assert_eq!(
        overlaps.len(),
        expected.len(),
        "{result:?} for {expected:?}"
    );
    for (o, (a, b, same_direction)) in overlaps.iter().zip(expected) {
        let found = [
            o.range_first.start(),
            o.range_first.end(),
            o.range_second.start(),
            o.range_second.end(),
        ];
        for (x, y) in found.iter().zip([a.0, a.1, b.0, b.1]) {
            assert!((x - y).abs() < 1e-6, "{result:?} for {expected:?}");
        }
        assert_eq!(o.same_direction, *same_direction, "{result:?}");
    }
}

/// Only these points.
pub fn only_points(result: &CurveCurveIntersection, expected: &[(f64, f64, Contact)]) {
    expect_points(result, expected);
    expect_overlaps(result, &[]);
}

/// Only these stretches.
pub fn only_overlaps(result: &CurveCurveIntersection, expected: &[Stretch]) {
    expect_overlaps(result, expected);
    expect_points(result, &[]);
}

pub fn binary() -> Tolerance {
    Tolerance::new(BINARY, 1e-11).unwrap()
}
