//! Behavioural tests for the undefined-normal rule: a normal is undefined
//! where `|S_u x S_v| <= (tol / L) * max|S_u| * max|S_v|`, evaluated without
//! division as `cross_length * size <= tolerance * max_u * max_v`.
//!
//! Every expected value below is derived by hand in the comment beside it.

use numeric::Tolerance;
use rcad_geometry::{
    BoundingBox, Cylinder, Frame, GeometryError, NormalScale, ParameterRange, Plane, Point3,
    Surface, SurfaceDerivatives, Vector3, normal_is_undefined,
};
use std::f64::consts::{PI, TAU};

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

/// `S(u, v) = (u, u*v, 0)` for `u` in `[0, 8]`, `v` in `[0, 1]`.
///
/// `S_u = (1, v, 0)`, `S_v = (0, u, 0)`, so
/// `S_u x S_v = (v*0 - 0*u, 0*0 - 1*0, 1*u - v*0) = (0, 0, u)` and
/// `|S_u x S_v| = u`: the normal degenerates along the edge `u = 0`, where
/// the whole `v` interval collapses to one point.
struct Pinch;

impl Surface for Pinch {
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<
        std::sync::Arc<dyn rcad_geometry::Surface + Send + Sync>,
        rcad_geometry::GeometryError,
    > {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn u_domain(&self) -> ParameterRange {
        range(0.0, 8.0)
    }

    fn v_domain(&self) -> ParameterRange {
        range(0.0, 1.0)
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.u_domain().check(u)?;
        self.v_domain().check(v)?;
        Ok(Point3::new(u, u * v, 0.0))
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        let point = self.evaluate(u, v)?;
        if order > 2 {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: 2,
            });
        }
        SurfaceDerivatives::from_fn(point, order, |i, j| match (i, j) {
            (1, 0) => Vector3::new(1.0, v, 0.0),
            (0, 1) => Vector3::new(0.0, u, 0.0),
            // S_uv = d/dv (1, v, 0) = (0, 1, 0); S_uu = S_vv = 0.
            (1, 1) => Vector3::new(0.0, 1.0, 0.0),
            _ => Vector3::ZERO,
        })
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        self.evaluate(u, v)?;
        if u == 0.0 {
            return Err(GeometryError::UndefinedNormal { u, v });
        }
        // (0, 0, u) / u
        Ok(Vector3::new(0.0, 0.0, 1.0))
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        BoundingBox::from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(8.0, 8.0, 0.0))
    }
}

/// tol = 1, L = 4, max|S_u| = 2, max|S_v| = 8. The rule is
/// `cross * 4 <= 1 * 2 * 8 = 16`, i.e. `cross <= 4`. Every product here is
/// exact in binary floating point: 4 and 16 are powers of two, so scaling by
/// 4 only moves the exponent and `4.0.next_down() * 4` is exactly
/// `16 - 4 ulp`.
const TOL: f64 = 1.0;
const THRESHOLD: f64 = 4.0;

fn pinch_scale() -> NormalScale {
    NormalScale::new(4.0, 2.0, 8.0).unwrap()
}

#[test]
fn normal_is_undefined_exactly_at_threshold() {
    // The comparison is `<=`: cross * size == tol * max_u * max_v counts as
    // undefined.
    assert!(normal_is_undefined(THRESHOLD, &pinch_scale(), TOL));
}

#[test]
fn normal_is_undefined_just_under_threshold() {
    assert!(normal_is_undefined(
        THRESHOLD.next_down(),
        &pinch_scale(),
        TOL
    ));
}

#[test]
fn normal_is_defined_just_over_threshold() {
    assert!(!normal_is_undefined(
        THRESHOLD.next_up(),
        &pinch_scale(),
        TOL
    ));
}

#[test]
fn zero_cross_is_undefined_and_non_finite_cross_counts_as_undefined() {
    let s = pinch_scale();
    assert!(normal_is_undefined(0.0, &s, TOL));
    // Documented: a non-finite cross length gives true.
    assert!(normal_is_undefined(f64::NAN, &s, TOL));
    assert!(normal_is_undefined(f64::INFINITY, &s, TOL));
}

#[test]
fn bad_tolerance_counts_as_undefined() {
    // Documented: a non-finite or non-positive tolerance gives true, even
    // for a cross length far above any sensible threshold.
    let s = pinch_scale();
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(normal_is_undefined(1e6, &s, tolerance), "{tolerance}");
    }
}

// On the pinch, |S_u x S_v| = u, so u = 4 is the threshold. v = 0.5 is
// arbitrary: the cross product does not depend on it (z = 1*u - v*0 = u).
#[test]
fn checked_normal_on_pinch_at_threshold_is_undefined() {
    assert_eq!(
        Pinch.checked_normal(THRESHOLD, 0.5, &pinch_scale(), TOL),
        Err(GeometryError::UndefinedNormal { u: 4.0, v: 0.5 })
    );
}

#[test]
fn checked_normal_on_pinch_just_over_is_defined() {
    let n = Pinch
        .checked_normal(THRESHOLD.next_up(), 0.5, &pinch_scale(), TOL)
        .unwrap();
    assert!((n - Vector3::new(0.0, 0.0, 1.0)).length() <= 1e-12, "{n:?}");
}

#[test]
fn checked_normal_on_pinch_just_under_is_undefined() {
    let u = THRESHOLD.next_down();
    assert_eq!(
        Pinch.checked_normal(u, 0.5, &pinch_scale(), TOL),
        Err(GeometryError::UndefinedNormal { u, v: 0.5 })
    );
}

#[test]
fn checked_normal_fails_where_evaluation_fails() {
    assert!(matches!(
        Pinch.checked_normal(8.0f64.next_up(), 0.5, &pinch_scale(), TOL),
        Err(GeometryError::ParameterOutOfDomain { .. })
    ));
}

// A sphere of radius r has |S_u x S_v| = r^2 sin(v) (v is the polar angle),
// |S_u| <= r and |S_v| = r. With size L = r = 1000 and tol = 1e-5 the rule is
//   r^2 sin v * L <= tol * r * r   <=>   sin v <= tol / L = 1e-5 / 1000 = 1e-8.
// The float threshold is found by stepping from the formula, so the test does
// not depend on how 1e-8 happens to round.
#[test]
fn sphere_like_pole_threshold_is_sin_v_1e_minus_8() {
    let (r, tol, size) = (1000.0_f64, 1e-5_f64, 1000.0_f64);
    let scale = NormalScale::new(size, r, r).unwrap();
    let cross = |sin_v: f64| r * r * sin_v;

    // A decade either side, and a relative 1e-12 either side of 1e-8: far
    // larger than rounding (1e-16), so independent of float luck.
    assert!(normal_is_undefined(cross(1e-10), &scale, tol));
    assert!(normal_is_undefined(
        cross(1e-8 * (1.0 - 1e-12)),
        &scale,
        tol
    ));
    assert!(!normal_is_undefined(
        cross(1e-8 * (1.0 + 1e-12)),
        &scale,
        tol
    ));
    assert!(!normal_is_undefined(cross(1e-6), &scale, tol));
    // 1e-8 itself: cross = 1e6 * 1e-8 = 0.01, and 0.01 * 1000 = 10 =
    // 1e-5 * 1000 * 1000 (all three round to the same value, 0.01 and 10).
    assert!(normal_is_undefined(cross(1e-8), &scale, tol));

    // The exact boundary in floats: the largest cross c with
    // c * size <= (tol * max_u) * max_v, found by stepping from c0.
    let rhs = tol * r * r;
    let mut c = rhs / size;
    while c * size > rhs {
        c = c.next_down();
    }
    while c.next_up() * size <= rhs {
        c = c.next_up();
    }
    assert!(normal_is_undefined(c, &scale, tol), "largest undefined");
    assert!(
        !normal_is_undefined(c.next_up(), &scale, tol),
        "smallest defined"
    );
    // And that boundary is sin v = 1e-8 to within a few ulps of 0.01 / 1e6.
    assert!((c / (r * r) / 1e-8 - 1.0).abs() < 1e-12);
}

// The angle between S_u and S_v is not what the rule measures. Take
// S_u = (a, 0, 0) and S_v = (0, b, 0) with a = b = 1e-3: perpendicular, so
// cos(angle) = S_u.S_v / (|S_u||S_v|) = 0 and the angle is exactly pi/2, yet
// |S_u x S_v| = a*b = 1e-6. With max|S_u| = max|S_v| = 1, L = 1 and
// tol = 1e-3 the threshold is 1e-3 * 1 * 1 / 1 = 1e-3 > 1e-6, so the normal
// is undefined because the tangent vectors are short, not because they are
// parallel.
#[test]
fn angle_between_su_and_sv_is_not_the_rule() {
    let su = Vector3::new(1e-3, 0.0, 0.0);
    let sv = Vector3::new(0.0, 1e-3, 0.0);
    let angle = (su.dot(sv) / (su.length() * sv.length())).acos();
    assert!((angle - PI / 2.0).abs() <= 1e-15, "{angle}");

    let scale = NormalScale::new(1.0, 1.0, 1.0).unwrap();
    assert!(normal_is_undefined(su.cross(sv).length(), &scale, 1e-3));

    // The converse: the same 90 degrees with full-size vectors is defined,
    // 1 * 1 = 1 > 1e-3.
    let su = Vector3::new(1.0, 0.0, 0.0);
    let sv = Vector3::new(0.0, 1.0, 0.0);
    assert!(!normal_is_undefined(su.cross(sv).length(), &scale, 1e-3));
}

// Multiplying size and one maximum by 2^k is exact, and
// cross * (size * 2^k) <= tol * (max_u * 2^k) * max_v is the original
// inequality with both sides scaled by 2^k, so every answer is unchanged,
// including at the boundary.
#[test]
fn scale_invariance_of_the_rule() {
    let crosses = [
        0.0,
        1.0,
        THRESHOLD.next_down(),
        THRESHOLD,
        THRESHOLD.next_up(),
        100.0,
    ];
    for k in -10..=10 {
        let f = 2.0_f64.powi(k);
        let scaled_u = NormalScale::new(4.0 * f, 2.0 * f, 8.0).unwrap();
        let scaled_v = NormalScale::new(4.0 * f, 2.0, 8.0 * f).unwrap();
        for cross in crosses {
            let expected = normal_is_undefined(cross, &pinch_scale(), TOL);
            assert_eq!(
                normal_is_undefined(cross, &scaled_u, TOL),
                expected,
                "k={k} cross={cross} (size and max_u)"
            );
            assert_eq!(
                normal_is_undefined(cross, &scaled_v, TOL),
                expected,
                "k={k} cross={cross} (size and max_v)"
            );
        }
    }
}

#[test]
fn normal_scale_rejects_zero_negative_and_nonfinite() {
    let bad = [0.0, -1.0, f64::NAN, f64::INFINITY, f64::NEG_INFINITY];
    for b in bad {
        assert!(NormalScale::new(b, 1.0, 1.0).is_err(), "size {b}");
        assert!(NormalScale::new(1.0, b, 1.0).is_err(), "max_su {b}");
        assert!(NormalScale::new(1.0, 1.0, b).is_err(), "max_sv {b}");
    }
    // The smallest positive values are accepted: > 0 is strict.
    assert!(NormalScale::new(f64::MIN_POSITIVE, 5e-324, f64::MAX).is_ok());
    assert!(NormalScale::new(1.0, 1.0, 1.0).is_ok());
}

fn cylinder(radius: f64) -> Cylinder {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap();
    Cylinder::new(
        frame,
        radius,
        range(0.0, TAU),
        range(0.0, 5.0),
        Tolerance::default(),
    )
    .unwrap()
}

// Cylinder of radius 3: S_u = 3 (-sin u, cos u, 0) has length 3 everywhere
// and S_v = (0, 0, 1) has length 1, so the maxima are 3 and 1. With size = 1
// and tol = 1 the rule is cross * 1 <= 1 * 3 * 1, a threshold of 3. The
// maxima are an estimate, so the check allows a relative 1e-9.
#[test]
fn from_samples_matches_analytic_maxima_on_cylinder() {
    let c = cylinder(3.0);
    let scale = NormalScale::from_samples(&c, 1.0, range(0.0, TAU), range(0.0, 5.0), 5).unwrap();
    assert!(normal_is_undefined(3.0 * (1.0 - 1e-9), &scale, 1.0));
    assert!(!normal_is_undefined(3.0 * (1.0 + 1e-9), &scale, 1.0));
}

// Pinch: |S_u| = sqrt(1 + v^2) peaks at the end v = 1 with sqrt(2), and
// |S_v| = u peaks at the end u = 8 with 8. A 3 x 3 grid is
// u in {0, 4, 8}, v in {0, 0.5, 1}, so the ends are sampled: the threshold
// with size = 1, tol = 1 is sqrt(2) * 8.
#[test]
fn from_samples_includes_the_ends_of_both_ranges() {
    let scale =
        NormalScale::from_samples(&Pinch, 1.0, range(0.0, 8.0), range(0.0, 1.0), 3).unwrap();
    let threshold = 2.0_f64.sqrt() * 8.0;
    assert!(normal_is_undefined(threshold * (1.0 - 1e-9), &scale, 1.0));
    assert!(!normal_is_undefined(threshold * (1.0 + 1e-9), &scale, 1.0));
}

#[test]
fn from_samples_rejects_a_bad_size() {
    for size in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(
            NormalScale::from_samples(&Pinch, size, range(0.0, 8.0), range(0.0, 1.0), 3).is_err(),
            "{size}"
        );
    }
}

#[test]
fn from_samples_fails_where_the_surface_does() {
    // u range reaches past the pinch's domain [0, 8].
    assert!(matches!(
        NormalScale::from_samples(&Pinch, 1.0, range(0.0, 9.0), range(0.0, 1.0), 3),
        Err(GeometryError::ParameterOutOfDomain { .. })
    ));
}

fn near(a: Vector3, b: Vector3) -> bool {
    (a - b).length() <= 1e-12
}

#[test]
fn smooth_normal_checked_equals_normal_on_plane_and_cylinder() {
    let t = Tolerance::default();
    let frame = Frame::new(
        Point3::new(10.0, -20.0, 30.0),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let plane = Plane::new(frame, range(-4.0, 9.0), range(0.0, 3.0), t).unwrap();
    // Plane axes are unit, so |S_u| = |S_v| = 1 and |S_u x S_v| = 1, far
    // above the threshold 1e-5 * 1 * 1 / 1 = 1e-5.
    let plane_scale = NormalScale::new(1.0, 1.0, 1.0).unwrap();
    for u in [-4.0, 0.0, 2.5, 9.0] {
        for v in [0.0, 1.5, 3.0] {
            let checked = plane.checked_normal(u, v, &plane_scale, 1e-5).unwrap();
            assert!(near(checked, plane.normal(u, v).unwrap()), "({u}, {v})");
        }
    }

    // Cylinder of radius 2: |S_u x S_v| = 2, maxima 2 and 1, size 2:
    // threshold 1e-5 * 2 * 1 / 2 = 1e-5, far below 2.
    let cyl = cylinder(2.0);
    let cyl_scale = NormalScale::new(2.0, 2.0, 1.0).unwrap();
    for i in 0..=8 {
        let u = TAU * f64::from(i) / 8.0;
        for v in [0.0, 2.5, 5.0] {
            let checked = cyl.checked_normal(u, v, &cyl_scale, 1e-5).unwrap();
            assert!(near(checked, cyl.normal(u, v).unwrap()), "({u}, {v})");
        }
    }
}
