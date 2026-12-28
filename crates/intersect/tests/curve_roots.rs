//! What the curve and surface tests share: a power-of-two tolerance, so that
//! "exactly the tolerance" is exact in `f64`, a checker for the points of a
//! result that reads them back through the curve and the surface, and the
//! planes the roots are chosen on.

use crate::fixtures::{frame, plane, range, tol};
use geometry::{Curve, Frame, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;
use rcad_intersect::{Contact, CurveSurfaceIntersection, intersect_curve_surface};

/// 2^-10 mm: sums and differences of dyadic coordinates stay exact.
pub const BINARY: f64 = 1.0 / 1024.0;

/// A tolerance of `BINARY` mm.
pub fn binary_tol() -> Tolerance {
    Tolerance::new(BINARY, 1e-11).unwrap()
}

/// The largest `f64` below `x`, for a value just under a threshold.
pub fn below(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

/// `BINARY` less `2^-30`: under the tolerance, and exact when added to a
/// small dyadic number.
pub const JUST_UNDER: f64 = BINARY - 1.0 / 1073741824.0;
/// `BINARY` and `2^-30`.
pub const JUST_OVER: f64 = BINARY + 1.0 / 1073741824.0;

pub fn point(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

pub fn vector(v: [f64; 3]) -> Vector3 {
    Vector3::new(v[0], v[1], v[2])
}

/// The points of `result`, which must be `Points`, against the parameters and
/// contacts that were chosen first. Each point is read back: the curve at its
/// parameter is its point, and the surface at its `uv` is within the
/// tolerance of it.
pub fn expect_points(
    curve: &dyn Curve,
    surface: &dyn Surface,
    result: &CurveSurfaceIntersection,
    tolerance: Tolerance,
    expected: &[(f64, Contact)],
) {
    let CurveSurfaceIntersection::Points(points) = result else {
        panic!("expected {expected:?}, got {result:?}");
    };
    assert_eq!(points.len(), expected.len(), "{points:#?} for {expected:?}");
    for (found, (parameter, contact)) in points.iter().zip(expected) {
        assert!(
            (found.parameter - parameter).abs() < 1e-9,
            "parameter {} for {parameter}: {points:#?}",
            found.parameter
        );
        assert_eq!(found.contact, *contact, "{found:?}");
        assert_eq!(curve.evaluate(found.parameter).unwrap(), found.point);
        let on = surface.evaluate(found.uv.u, found.uv.v).unwrap();
        assert!(on.coincides_with(found.point, tolerance), "{found:?}");
    }
}

/// A plane through `a` and `b` and `a + off`, so that it meets the plane of a
/// curve that `off` is not in along the line `a b`. The patch is 200 mm wide.
pub fn plane_through(a: Point3, b: Point3, off: Vector3) -> Plane {
    let chord = b - a;
    let f = Frame::new(a, chord.cross(off), chord, tol()).unwrap();
    plane(f, (-100.0, 100.0), (-100.0, 100.0))
}

/// The plane `z = height`, as a patch of `size` mm on each side from its origin.
pub fn level_plane(height: f64, size: f64) -> Plane {
    plane(
        frame([0.0, 0.0, height], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (-size, size),
        (-size, size),
    )
}

pub fn domain(start: f64, end: f64) -> geometry::ParameterRange {
    range(start, end)
}

/// `intersect_curve_surface`, which must succeed.
pub fn solve(
    curve: &dyn Curve,
    surface: &dyn Surface,
    tolerance: Tolerance,
) -> CurveSurfaceIntersection {
    intersect_curve_surface(curve, surface, tolerance).unwrap()
}
