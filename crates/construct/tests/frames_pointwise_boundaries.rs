//! The edges of the pointwise frames: error variants and their order, the
//! thresholds with the `<` / `<=` side of each stated, and the degenerate
//! reflection steps.
//!
//! Thresholds are set exactly: the Frenet rule vanishes when
//! `|C''perp| L^2 / 2 <= tol.linear()` (`<=` vanishes, `>` is defined), the
//! fixed direction is refused when the angle to the tangent is `<` the
//! angular tolerance (exactly at it is accepted).

use geometry::{
    BoundingBox, Curve, CurveDerivatives, Frame, GeometryError, Line, ParameterRange, Point3,
    Vector3,
};
use numeric::Tolerance;
use rcad_construct::{FrameError, double_reflection, fixed_direction_frame, frenet_frame};
use std::any::Any;
use std::f64::consts::PI;

fn tol() -> Tolerance {
    Tolerance::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

fn max_diff(a: Vector3, b: Vector3) -> f64 {
    (a.x - b.x)
        .abs()
        .max((a.y - b.y).abs())
        .max((a.z - b.z).abs())
}

/// The segment along x from the origin, of length 10.
fn x_line() -> Line {
    Line::new(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        ParameterRange::new(0.0, 10.0).unwrap(),
        tol(),
    )
    .unwrap()
}

/// `(u, k u^2 / 2, 0)` on `[0, length]`: at 0 the tangent is (1, 0, 0), the
/// second derivative is (0, k, 0), exactly perpendicular to it.
struct Parabola {
    k: f64,
    domain: ParameterRange,
}

impl Parabola {
    fn new(k: f64, length: f64) -> Self {
        Self {
            k,
            domain: ParameterRange::new(0.0, length).unwrap(),
        }
    }
}

impl Curve for Parabola {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        Ok(p(u, 0.5 * self.k * u * u, 0.0))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.domain.check(u)?;
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| match k {
            1 => v(1.0, self.k * u, 0.0),
            2 => v(0.0, self.k, 0.0),
            _ => Vector3::ZERO,
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let e = self.domain.end();
        BoundingBox::from_corners(p(0.0, 0.0, 0.0), p(e, self.k.abs() * e * e, 0.0))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// `(u^2, 0, 0)` on `[0, 1]`: the first derivative vanishes at 0 and the
/// direction comes from the second, which is along the path itself.
struct Cusp {
    domain: ParameterRange,
}

impl Curve for Cusp {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        Ok(p(u * u, 0.0, 0.0))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.domain.check(u)?;
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| match k {
            1 => v(2.0 * u, 0.0, 0.0),
            2 => v(2.0, 0.0, 0.0),
            _ => Vector3::ZERO,
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        BoundingBox::from_corners(p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

fn out_of_domain(error: FrameError, parameter: f64) {
    match error {
        FrameError::Geometry(GeometryError::ParameterOutOfDomain { parameter: got, .. }) => {
            assert_eq!(got.to_bits(), parameter.to_bits());
        }
        other => panic!("expected ParameterOutOfDomain at {parameter}, got {other:?}"),
    }
}

// ---------------------------------------------------------------------------
// The error type
// ---------------------------------------------------------------------------

#[test]
fn a_geometry_error_converts_and_every_variant_displays() {
    let e: FrameError = GeometryError::Overflow.into();
    assert_eq!(e, FrameError::Geometry(GeometryError::Overflow));

    let all = [
        FrameError::Crease {
            parameter: 0.5,
            angle: 1.0,
        },
        FrameError::NoCurvature { parameter: 0.5 },
        FrameError::DirectionAlongTangent { parameter: 0.5 },
        FrameError::TooManySteps { limit: 1 << 18 },
        FrameError::Geometry(GeometryError::ParallelAxes),
    ];
    let mut texts = Vec::new();
    for e in all {
        let copy = e; // Copy
        assert_eq!(copy, e.clone());
        let text = e.to_string();
        assert!(!text.is_empty());
        assert!(!format!("{e:?}").is_empty());
        let _: &dyn std::error::Error = &e;
        texts.push(text);
    }
    texts.sort();
    texts.dedup();
    assert_eq!(texts.len(), 5, "each variant says something different");
}

// ---------------------------------------------------------------------------
// Argument and parameter errors, in order
// ---------------------------------------------------------------------------

#[test]
fn a_fixed_direction_that_is_zero_or_not_finite_is_invalid() {
    let line = x_line();
    for d in [
        Vector3::ZERO,
        v(f64::NAN, 0.0, 1.0),
        v(0.0, f64::INFINITY, 1.0),
        v(0.0, 1.0, f64::NEG_INFINITY),
    ] {
        assert_eq!(
            fixed_direction_frame(&line, 5.0, d, tol()),
            Err(FrameError::Geometry(GeometryError::InvalidDirection)),
            "{d:?}"
        );
    }
}

#[test]
fn the_direction_is_checked_before_the_parameter() {
    let line = x_line();
    assert_eq!(
        fixed_direction_frame(&line, -3.0, Vector3::ZERO, tol()),
        Err(FrameError::Geometry(GeometryError::InvalidDirection))
    );
    assert_eq!(
        fixed_direction_frame(&line, f64::NAN, v(f64::NAN, 0.0, 0.0), tol()),
        Err(FrameError::Geometry(GeometryError::InvalidDirection))
    );
}

#[test]
fn a_parameter_outside_the_domain_is_refused_by_every_frame() {
    let line = x_line();
    let d = v(0.0, 1.0, 0.0);
    for u in [
        -1e-12,
        -f64::MIN_POSITIVE,
        next_up(10.0),
        10.5,
        f64::INFINITY,
    ] {
        out_of_domain(fixed_direction_frame(&line, u, d, tol()).unwrap_err(), u);
        out_of_domain(frenet_frame(&line, u, tol()).unwrap_err(), u);
    }
    // A NaN parameter is outside every domain.
    for e in [
        fixed_direction_frame(&line, f64::NAN, d, tol()).unwrap_err(),
        frenet_frame(&line, f64::NAN, tol()).unwrap_err(),
    ] {
        assert!(matches!(
            e,
            FrameError::Geometry(GeometryError::ParameterOutOfDomain { .. })
        ));
    }
}

#[test]
fn the_ends_of_the_domain_are_inside_it() {
    let line = x_line();
    let d = v(0.0, 1.0, 0.0);
    for u in [0.0, 10.0] {
        let f = fixed_direction_frame(&line, u, d, tol()).unwrap();
        assert_eq!(f.origin(), line.evaluate(u).unwrap());
        assert_eq!(f.z_axis(), v(1.0, 0.0, 0.0));
        assert_eq!(f.x_axis(), v(0.0, 1.0, 0.0));
        assert_eq!(f.y_axis(), v(0.0, 0.0, 1.0), "y = z x x");
    }
}

#[test]
fn the_parameter_is_checked_before_the_curvature() {
    let line = x_line();
    out_of_domain(frenet_frame(&line, 11.0, tol()).unwrap_err(), 11.0);
}

// ---------------------------------------------------------------------------
// The fixed direction along the tangent: the angular threshold
// ---------------------------------------------------------------------------

/// `d` normalised until it is its own normalisation, so that the angle the
/// frame computes is the one computed here, whatever the number of times the
/// frame normalises it.
fn stable(d: Vector3) -> Vector3 {
    let mut d = d;
    for _ in 0..8 {
        let next = d.normalized().unwrap();
        if next == d {
            return d;
        }
        d = next;
    }
    panic!("normalisation did not settle for {d:?}");
}

#[test]
fn the_direction_is_accepted_exactly_at_the_angular_tolerance() {
    // The line runs along x, so T = (1, 0, 0) exactly. d leans off it by about
    // 2^-20 rad. The angle, as the frame computes it from unit vectors, is
    // atan2(|T x d|, T . d); the tolerance is set to that value exactly.
    let line = x_line();
    let t = v(1.0, 0.0, 0.0);
    let d = stable(v(1.0, 2.0f64.powi(-20), 0.0));
    let angle = t.cross(d).length().atan2(t.dot(d));
    assert!(angle > 9e-7 && angle < 1e-6);
    let at = |angular: f64| Tolerance::new(1e-5, angular).unwrap();

    // `<` refuses: exactly at the tolerance is accepted...
    let f = fixed_direction_frame(&line, 5.0, d, at(angle)).unwrap();
    assert!((f.x_axis().dot(t)).abs() < 1e-15);
    // ...one ulp under it (tolerance smaller than the angle) is accepted, and
    // one ulp over it (tolerance larger than the angle) is refused.
    assert!(fixed_direction_frame(&line, 5.0, d, at(next_down(angle))).is_ok());
    assert_eq!(
        fixed_direction_frame(&line, 5.0, d, at(next_up(angle))),
        Err(FrameError::DirectionAlongTangent { parameter: 5.0 })
    );
}

#[test]
fn the_direction_is_refused_just_inside_the_angle_from_the_opposite_tangent() {
    // d leans off -T by about 2^-20: the angle is pi minus a bit, and
    // `|angle - pi| < angular` is the rule, with the same `<`.
    let line = x_line();
    let t = v(1.0, 0.0, 0.0);
    let d = stable(v(-1.0, 2.0f64.powi(-20), 0.0));
    let angle = t.cross(d).length().atan2(t.dot(d));
    let gap = (angle.abs() - PI).abs();
    assert!(gap > 9e-7 && gap < 1e-6, "gap = {gap}");
    let at = |angular: f64| Tolerance::new(1e-5, angular).unwrap();

    assert!(
        fixed_direction_frame(&line, 5.0, d, at(gap)).is_ok(),
        "exactly at the tolerance"
    );
    assert!(fixed_direction_frame(&line, 5.0, d, at(next_down(gap))).is_ok());
    assert_eq!(
        fixed_direction_frame(&line, 5.0, d, at(next_up(gap))),
        Err(FrameError::DirectionAlongTangent { parameter: 5.0 })
    );
}

#[test]
fn a_direction_along_or_against_the_tangent_is_refused() {
    let line = x_line();
    for d in [
        v(1.0, 0.0, 0.0),
        v(-1.0, 0.0, 0.0),
        v(7.0, 0.0, 0.0),
        v(-0.001, 0.0, 0.0),
    ] {
        for u in [0.0, 4.0, 10.0] {
            assert_eq!(
                fixed_direction_frame(&line, u, d, tol()),
                Err(FrameError::DirectionAlongTangent { parameter: u }),
                "{d:?} at {u}"
            );
        }
    }
}

#[test]
fn a_direction_square_to_the_tangent_is_accepted_and_kept() {
    let line = x_line();
    let f = fixed_direction_frame(&line, 3.0, v(0.0, 0.0, 5.0), tol()).unwrap();
    assert_eq!(f.x_axis(), v(0.0, 0.0, 1.0));
}

// ---------------------------------------------------------------------------
// Frenet: where the curvature vanishes
// ---------------------------------------------------------------------------

#[test]
fn a_line_has_no_curvature_anywhere() {
    let line = x_line();
    for u in [0.0, 1e-9, 5.0, next_down(10.0), 10.0] {
        assert_eq!(
            frenet_frame(&line, u, tol()),
            Err(FrameError::NoCurvature { parameter: u }),
            "u = {u}"
        );
    }
}

/// With the domain `[0, 2]`, `L^2 / 2 = 2` and `|C''perp| = k`, all exact, so
/// the rule is `2 k <= linear`. `k = 2^-20`, `linear = 2^-19`: equality.
#[test]
fn the_curvature_vanishes_exactly_at_the_linear_tolerance_and_not_above() {
    let k = 2.0f64.powi(-20);
    let tolerance = Tolerance::new(2.0f64.powi(-19), 1e-11).unwrap();

    // `|C''perp| L^2 / 2 <= linear` vanishes: equality does.
    let at = Parabola::new(k, 2.0);
    assert_eq!(
        frenet_frame(&at, 0.0, tolerance),
        Err(FrameError::NoCurvature { parameter: 0.0 })
    );
    // Under: vanishes.
    let under = Parabola::new(next_down(k), 2.0);
    assert_eq!(
        frenet_frame(&under, 0.0, tolerance),
        Err(FrameError::NoCurvature { parameter: 0.0 })
    );
    // One ulp over: defined.
    let over = Parabola::new(next_up(k), 2.0);
    let f = frenet_frame(&over, 0.0, tolerance).unwrap();
    assert_eq!(f.z_axis(), v(1.0, 0.0, 0.0));
    assert_eq!(f.x_axis(), v(0.0, 1.0, 0.0), "N is the way the path bends");
    assert_eq!(f.y_axis(), v(0.0, 0.0, 1.0), "B = T x N");
    assert_eq!(f.origin(), over.evaluate(0.0).unwrap());
}

#[test]
fn the_size_is_measured_over_the_whole_domain() {
    // The same curvature on a domain four times longer is sixteen times
    // larger by the rule (L^2 / 2 is 32, not 2): defined where the short one
    // vanishes.
    let k = 2.0f64.powi(-20);
    let tolerance = Tolerance::new(2.0f64.powi(-19), 1e-11).unwrap();
    assert!(frenet_frame(&Parabola::new(k, 2.0), 0.0, tolerance).is_err());
    assert!(frenet_frame(&Parabola::new(k, 8.0), 0.0, tolerance).is_ok());
}

#[test]
fn the_curvature_threshold_follows_the_linear_tolerance() {
    // A coarse linear tolerance makes a gentle bend count as straight. An arc
    // of radius 1 over [0, 1] has |C'| L = 1 (so its tangent is still defined
    // for a linear tolerance under 1) and |C''perp| L^2 / 2 = 0.5.
    let arc = geometry::Circle::new(
        Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap(),
        1.0,
        ParameterRange::new(0.0, 1.0).unwrap(),
        tol(),
    )
    .unwrap();
    let coarse = Tolerance::new(0.75, 1e-11).unwrap();
    let fine = Tolerance::new(0.25, 1e-11).unwrap();
    assert_eq!(
        frenet_frame(&arc, 0.5, coarse),
        Err(FrameError::NoCurvature { parameter: 0.5 })
    );
    let f = frenet_frame(&arc, 0.5, fine).unwrap();
    // N points at the centre.
    assert!(max_diff(f.x_axis(), v(-0.5f64.cos(), -0.5f64.sin(), 0.0)) < 2e-15);
}

#[test]
fn where_the_first_derivative_vanishes_the_tangent_comes_from_the_second_and_there_is_no_curvature()
{
    let cusp = Cusp {
        domain: ParameterRange::new(0.0, 1.0).unwrap(),
    };
    assert_eq!(cusp.tangent(0.0, tol()).unwrap(), v(1.0, 0.0, 0.0));
    assert_eq!(
        frenet_frame(&cusp, 0.0, tol()),
        Err(FrameError::NoCurvature { parameter: 0.0 })
    );
    // The fixed direction frame is defined there: the tangent is.
    let f = fixed_direction_frame(&cusp, 0.0, v(0.0, 1.0, 0.0), tol()).unwrap();
    assert_eq!(f.z_axis(), v(1.0, 0.0, 0.0));
}

// ---------------------------------------------------------------------------
// double_reflection: errors and degenerate steps
// ---------------------------------------------------------------------------

fn z_frame() -> Frame {
    Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap()
}

#[test]
fn a_tangent_that_is_zero_or_not_finite_is_invalid() {
    let from = z_frame();
    for t in [
        Vector3::ZERO,
        v(f64::NAN, 0.0, 1.0),
        v(0.0, f64::INFINITY, 1.0),
        v(0.0, 0.0, f64::NEG_INFINITY),
    ] {
        assert_eq!(
            double_reflection(&from, p(1.0, 0.0, 0.0), t, tol()),
            Err(FrameError::Geometry(GeometryError::InvalidDirection)),
            "{t:?}"
        );
    }
}

#[test]
fn a_point_that_is_not_finite_is_refused() {
    let from = z_frame();
    let t = v(0.0, 0.0, 1.0);
    for point in [
        p(f64::NAN, 0.0, 0.0),
        p(0.0, f64::INFINITY, 0.0),
        p(0.0, 0.0, f64::NEG_INFINITY),
    ] {
        assert_eq!(
            double_reflection(&from, point, t, tol()),
            Err(FrameError::Geometry(GeometryError::NonFinitePoint)),
            "{point:?}"
        );
    }
}

#[test]
fn the_tangent_is_checked_before_the_point() {
    let from = z_frame();
    assert_eq!(
        double_reflection(&from, p(f64::NAN, 0.0, 0.0), Vector3::ZERO, tol()),
        Err(FrameError::Geometry(GeometryError::InvalidDirection))
    );
}

#[test]
fn a_step_along_the_tangent_keeps_the_x_axis() {
    // Straight on: the chord is along z, the tangent stays z. Exact rational:
    // r_L = r (v1 . r = 0), t_L = -t, v2 = 2t, r = r_L.
    let from = z_frame();
    let out = double_reflection(&from, p(0.0, 0.0, 3.0), v(0.0, 0.0, 1.0), tol()).unwrap();
    assert_eq!(out.origin(), p(0.0, 0.0, 3.0));
    assert!(max_diff(out.x_axis(), v(1.0, 0.0, 0.0)) < 4e-16);
    assert!(max_diff(out.z_axis(), v(0.0, 0.0, 1.0)) < 4e-16);
}

#[test]
fn a_step_to_the_same_point_turns_the_frame_with_the_tangent() {
    // c1 = 0: the first reflection is skipped. From z = (0,0,1), x = (1,0,0)
    // to tangent (1,0,0): v2 = (1,0,-1), c2 = 2, r = (1,0,0) - 1 (1,0,-1) =
    // (0,0,1); y = z x x = (1,0,0) x (0,0,1) = (0,-1,0). Exact.
    let from = z_frame();
    let out = double_reflection(&from, from.origin(), v(1.0, 0.0, 0.0), tol()).unwrap();
    assert_eq!(out.origin(), from.origin());
    assert!(max_diff(out.z_axis(), v(1.0, 0.0, 0.0)) < 4e-16);
    assert!(
        max_diff(out.x_axis(), v(0.0, 0.0, 1.0)) < 4e-16,
        "{:?}",
        out.x_axis()
    );
    assert!(
        max_diff(out.y_axis(), v(0.0, -1.0, 0.0)) < 4e-16,
        "{:?}",
        out.y_axis()
    );
}

#[test]
fn a_step_to_the_same_point_and_tangent_leaves_the_frame_alone() {
    // c1 = 0 and c2 = 0 (t_L = t, so v2 = 0): both reflections are skipped.
    // Axis-aligned, so that normalising the tangent again changes no bit.
    let from = Frame::new(p(1.0, 2.0, 3.0), v(0.0, 0.0, 1.0), v(0.0, 1.0, 0.0), tol()).unwrap();
    let out = double_reflection(&from, from.origin(), from.z_axis(), tol()).unwrap();
    assert_eq!(out.origin(), from.origin());
    assert_eq!(out, from);
}

#[test]
fn a_step_with_an_unchanged_tangent_only_reflects_the_normal_once() {
    // c2 = 0: the chord (3,4,0) is square to t = (0,0,1), so t_L = t. Exact:
    // r_L = (1,0,0) - (2 * 3 / 25) (3,4,0) = (7/25, -24/25, 0); y = z x x =
    // (24/25, 7/25, 0).
    let from = z_frame();
    let out = double_reflection(&from, p(3.0, 4.0, 0.0), v(0.0, 0.0, 1.0), tol()).unwrap();
    assert!(
        max_diff(out.x_axis(), v(0.28, -0.96, 0.0)) < 4e-16,
        "{:?}",
        out.x_axis()
    );
    assert!(
        max_diff(out.y_axis(), v(0.96, 0.28, 0.0)) < 4e-16,
        "{:?}",
        out.y_axis()
    );
}

#[test]
fn a_step_to_the_opposite_tangent_is_defined() {
    // The tangent reverses over a sideways step: v1 = (0,1,0), c1 = 1, r_L =
    // r, t_L = t, v2 = (0,0,-2), r = r_L (square to v2). x stays (1,0,0) and
    // y = z x x = (0,0,-1) x (1,0,0) = (0,-1,0). No error, no NaN.
    let from = z_frame();
    let out = double_reflection(&from, p(0.0, 1.0, 0.0), v(0.0, 0.0, -1.0), tol()).unwrap();
    assert!(max_diff(out.x_axis(), v(1.0, 0.0, 0.0)) < 4e-16);
    assert!(max_diff(out.y_axis(), v(0.0, -1.0, 0.0)) < 4e-16);
    assert_eq!(out.z_axis(), v(0.0, 0.0, -1.0));
}

#[test]
fn a_tiny_step_is_as_accurate_as_a_large_one() {
    // A chord of 1e-9 mm (c1 = 1e-18) on a unit circle in the xy plane: the
    // reflection formula divides by c1 and must not lose the frame. Both
    // reflecting vectors lie in the plane, so x, the plane's normal, is kept.
    let from = Frame::new(p(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0), tol()).unwrap();
    let h: f64 = 1e-9;
    let (s, c) = h.sin_cos();
    let out = double_reflection(&from, p(c, s, 0.0), v(-s, c, 0.0), tol()).unwrap();
    assert!(
        max_diff(out.x_axis(), v(0.0, 0.0, 1.0)) < 4e-16,
        "{:?}",
        out.x_axis()
    );
    assert!((out.x_axis().length() - 1.0).abs() < 4e-16);
    assert!(out.x_axis().dot(out.z_axis()).abs() < 4e-16);
}

#[test]
fn a_tangent_nearly_equal_to_the_old_one_is_not_an_error() {
    // The second reflecting vector is nearly zero, so it cancels nearly
    // everything: the result must still be a valid frame, never an error.
    let from = z_frame();
    let t = v(1e-8, 0.0, 1.0);
    let out = double_reflection(&from, p(0.0, 1e-3, 1.0), t, tol()).unwrap();
    assert!((out.x_axis().length() - 1.0).abs() < 4e-16);
    assert!(out.x_axis().dot(out.z_axis()).abs() < 1e-15);
}
