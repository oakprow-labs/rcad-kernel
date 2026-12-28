//! Shared by the extrusion tests.
#![allow(dead_code)]

use geometry::{Circle, Curve, Cylinder, Frame, ParameterRange, Plane, Point3, Vector3};
use numeric::Tolerance;
use nurbs::NurbsSurface;
use rcad_construct::{ExtrudedSurface, Extrusion};

pub const EPS: f64 = f64::EPSILON;

pub fn tolerance() -> Tolerance {
    Tolerance::default()
}

pub fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

pub fn frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, tolerance()).unwrap()
}

pub fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

pub fn circle(frame: Frame, radius: f64, domain: ParameterRange) -> Circle {
    Circle::new(frame, radius, domain, tolerance()).unwrap()
}

pub fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

pub fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

#[track_caller]
pub fn plane(extrusion: &Extrusion) -> &Plane {
    match &extrusion.surface {
        ExtrudedSurface::Plane(plane) => plane,
        other => panic!("expected a Plane, got {other:?}"),
    }
}

#[track_caller]
pub fn cylinder(extrusion: &Extrusion) -> &Cylinder {
    match &extrusion.surface {
        ExtrudedSurface::Cylinder(cylinder) => cylinder,
        other => panic!("expected a Cylinder, got {other:?}"),
    }
}

#[track_caller]
pub fn spline(extrusion: &Extrusion) -> &NurbsSurface {
    match &extrusion.surface {
        ExtrudedSurface::Spline(surface) => surface,
        other => panic!("expected a spline surface, got {other:?}"),
    }
}

#[track_caller]
pub fn assert_vector(actual: Vector3, expected: [f64; 3], error: f64, what: &str) {
    for (a, e) in [actual.x, actual.y, actual.z].into_iter().zip(expected) {
        assert!(
            (a - e).abs() <= error,
            "{what}: {actual:?} is not {expected:?} within {error:e}"
        );
    }
}

#[track_caller]
pub fn assert_point(actual: Point3, expected: [f64; 3], error: f64, what: &str) {
    assert_vector(
        Vector3::new(actual.x, actual.y, actual.z),
        expected,
        error,
        what,
    );
}

#[track_caller]
pub fn assert_near(actual: f64, expected: f64, error: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= error,
        "{what}: {actual:e} is not {expected:e} within {error:e}"
    );
}

/// `n + 1` values from `start` to `end`, both included.
pub fn spaced(start: f64, end: f64, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            if i == n {
                end
            } else {
                start + (end - start) * i as f64 / n as f64
            }
        })
        .collect()
}

/// The point at `t` of `profile`, pushed `s` along the unit vector `e`.
pub fn pushed(profile: &dyn Curve, t: f64, e: Vector3, s: f64) -> Point3 {
    profile.evaluate(t).unwrap() + e * s
}

/// `Some(distance)` of `p`, a point of a circle's extrusion along the unit
/// vector `e`, from the circle. Sliding `p` back along `e` onto the circle's
/// plane must land on the circle: `|q - centre| = radius`, `(q - centre).z = 0`.
/// The result is the larger of the two violations.
pub fn off_extruded_circle(point: Point3, circle: &Circle, e: Vector3) -> f64 {
    let z = circle.frame().z_axis();
    let o = circle.frame().origin();
    let height = (point - o).dot(z);
    let q = point - e * (height / e.dot(z));
    let radial = (q - o).length();
    (radial - circle.radius()).abs().max((q - o).dot(z).abs())
}

// ---- helpers for compatible.rs and ruled.rs (P4-10) ----

/// One mm of rounding allowance per 2^-52 of the model's size, times 64.
pub fn rounding(size: f64) -> f64 {
    64.0 * EPS * size
}

pub fn unit_frame_at(height: f64) -> Frame {
    frame(p(0.0, 0.0, height), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0))
}

#[track_caller]
pub fn spline_curve(
    degree: usize,
    knots: Vec<f64>,
    points: Vec<Point3>,
    weights: Vec<f64>,
) -> nurbs::NurbsCurve {
    nurbs::NurbsCurve::new(
        nurbs::KnotVector::new(degree, knots).unwrap(),
        points,
        weights,
    )
    .unwrap()
}

/// Degree 1, knots `[a, a, b, b]`, weights 1.
pub fn line_curve(p0: Point3, p1: Point3, a: f64, b: f64) -> nurbs::NurbsCurve {
    spline_curve(1, vec![a, a, b, b], vec![p0, p1], vec![1.0, 1.0])
}

/// The spline of a circle (or an arc), domain as `NurbsCurve::from_circle`
/// makes it.
pub fn circle_curve(frame: Frame, radius: f64, domain: ParameterRange) -> nurbs::NurbsCurve {
    nurbs::NurbsCurve::from_circle(&circle(frame, radius, domain)).unwrap()
}

/// Non-rational curve of `degree` on `[c, d]` with the given interior knots,
/// each multiplicity 1, and one control point per basis function, all exactly
/// representable (dyadic): point `i` is `size * (t, t^2, (t - 1/2)^3)` with
/// `t = i / 16`.  Control point `i` of a spline with more than 16 points has
/// `t > 1`, which is fine.
pub fn curve_with_knots(
    degree: usize,
    c: f64,
    d: f64,
    interior: &[f64],
    size: f64,
) -> nurbs::NurbsCurve {
    let count = interior.len() + degree + 1;
    let mut knots = vec![c; degree + 1];
    knots.extend_from_slice(interior);
    knots.extend(vec![d; degree + 1]);
    let points = (0..count)
        .map(|i| {
            let t = i as f64 / 16.0;
            p(
                size * t,
                size * t * t,
                size * (t - 0.5) * (t - 0.5) * (t - 0.5),
            )
        })
        .collect();
    spline_curve(degree, knots, points, vec![1.0; count])
}

/// A Bezier curve of `degree` on `[a, b]`: `curve_with_knots` with none inside.
pub fn bezier_curve(degree: usize, a: f64, b: f64, size: f64) -> nurbs::NurbsCurve {
    curve_with_knots(degree, a, b, &[], size)
}

/// The knots strictly inside the domain, with repeats.
pub fn interior_knots(curve: &nurbs::NurbsCurve) -> Vec<f64> {
    let knots = curve.knots().as_slice();
    let degree = curve.degree();
    knots[degree + 1..knots.len() - degree - 1].to_vec()
}

/// The largest absolute coordinate of any control point of any curve.
pub fn size_of(curves: &[&nurbs::NurbsCurve]) -> f64 {
    curves
        .iter()
        .flat_map(|c| c.control_points().iter())
        .flat_map(|q| [q.x.abs(), q.y.abs(), q.z.abs()])
        .fold(0.0, f64::max)
}

/// The largest distance between the input curve's point at `u` and the
/// output's point at `out.map.apply(u)`, over `n + 1` evenly spaced `u`
/// (both ends included).
pub fn shape_gap(
    input: &nurbs::NurbsCurve,
    out: &rcad_construct::CompatibleCurve,
    n: usize,
) -> f64 {
    let domain = input.domain();
    spaced(domain.start(), domain.end(), n)
        .into_iter()
        .map(|u| {
            let before = input.point_at(u).unwrap();
            let after = out.curve.point_at(out.map.apply(u)).unwrap();
            let gap = (before - after).length();
            assert!(gap.is_finite(), "gap at {u}");
            gap
        })
        .fold(0.0, f64::max)
}

/// All orderings of `0..n`, lexicographic.
pub fn permutations(n: usize) -> Vec<Vec<usize>> {
    fn go(rest: &mut Vec<usize>, chosen: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if rest.is_empty() {
            out.push(chosen.clone());
            return;
        }
        for k in 0..rest.len() {
            let x = rest.remove(k);
            chosen.push(x);
            go(rest, chosen, out);
            chosen.pop();
            rest.insert(k, x);
        }
    }
    let mut out = Vec::new();
    go(&mut (0..n).collect(), &mut Vec::new(), &mut out);
    out
}

/// A degree 1 curve with first and last weights as given: two points.
pub fn line_with_end_weights(first: f64, last: f64) -> nurbs::NurbsCurve {
    spline_curve(
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0)],
        vec![first, last],
    )
}

/// A degree 1 curve on `[0, 1]` whose last point is `gap` from its first
/// along x: closed exactly when `gap` is strictly under the linear tolerance.
pub fn loop_with_gap(gap: f64) -> nurbs::NurbsCurve {
    spline_curve(
        1,
        vec![0.0, 0.0, 0.5, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 1.0, 0.0), p(gap, 0.0, 0.0)],
        vec![1.0; 3],
    )
}

pub fn closed_loop() -> nurbs::NurbsCurve {
    loop_with_gap(0.0)
}

/// An open curve: first and last points 1 mm apart.
pub fn open_line() -> nurbs::NurbsCurve {
    line_curve(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), 0.0, 1.0)
}

/// Two lists of floats equal bit for bit.
#[track_caller]
pub fn assert_bits_eq(actual: &[f64], expected: &[f64], what: &str) {
    assert_eq!(actual.len(), expected.len(), "{what}: lengths");
    for (i, (a, e)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.to_bits(), e.to_bits(), "{what}[{i}]: {a:e} vs {e:e}");
    }
}

/// Two control nets equal bit for bit, with their weights.
#[track_caller]
pub fn assert_same_net(a: &nurbs::NurbsCurve, b: &nurbs::NurbsCurve, what: &str) {
    assert_eq!(a.degree(), b.degree(), "{what}: degree");
    assert_bits_eq(a.knots().as_slice(), b.knots().as_slice(), what);
    assert_bits_eq(a.weights(), b.weights(), what);
    let coords = |c: &nurbs::NurbsCurve| -> Vec<f64> {
        c.control_points()
            .iter()
            .flat_map(|q| [q.x, q.y, q.z])
            .collect()
    };
    assert_bits_eq(&coords(a), &coords(b), what);
}

pub mod section_limits;
pub mod sections;
