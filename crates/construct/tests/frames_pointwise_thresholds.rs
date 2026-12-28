//! Thresholds and the order of checks of the pointwise frames and the
//! double-reflection step: `frenet_frame`, `fixed_direction_frame`,
//! `double_reflection`.
//!
//! Every threshold has a case exactly at it, one just under and one just over.
//! The curvature rule is `<=` (vanishes at the limit, as `Curve::tangent_from`
//! does it); the parallel rule is `Tolerance::is_parallel`, which is `<`.
//! The test curves report derivatives of their own, which need not belong to
//! one function: only what each test names is read.
//!
//! The hand-worked `double_reflection` values come from exact rational
//! arithmetic (Python `fractions`) applied to the three steps of the rule;
//! every number in them is binary-exact, so they are compared with `==`.

use geometry::{
    BoundingBox, Curve, CurveDerivatives, Frame, GeometryError, Line, ParameterRange, Point3,
    Vector3,
};
use numeric::Tolerance;
use rcad_construct::{FrameError, double_reflection, fixed_direction_frame, frenet_frame};
use std::any::Any;
use std::f64::consts::{FRAC_PI_2, PI};

fn next_up(x: f64) -> f64 {
    assert!(x > 0.0 && x.is_finite());
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    assert!(x > 0.0 && x.is_finite());
    f64::from_bits(x.to_bits() - 1)
}

fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn tol(linear: f64, angular: f64) -> Tolerance {
    Tolerance::new(linear, angular).unwrap()
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn comps(a: Vector3) -> [f64; 3] {
    [a.x, a.y, a.z]
}

#[track_caller]
fn assert_axes(frame: &Frame, x: [f64; 3], y: [f64; 3], z: [f64; 3], error: f64) {
    for (name, actual, expected) in [
        ("x", frame.x_axis(), x),
        ("y", frame.y_axis(), y),
        ("z", frame.z_axis(), z),
    ] {
        for (a, e) in comps(actual).into_iter().zip(expected) {
            assert!(
                (a - e).abs() <= error,
                "{name} axis {actual:?} is not {expected:?} within {error:e}"
            );
        }
    }
}

fn parameter_out_of_domain<T: std::fmt::Debug>(result: &Result<T, FrameError>) -> bool {
    matches!(
        result,
        Err(FrameError::Geometry(
            GeometryError::ParameterOutOfDomain { .. }
        ))
    )
}

/// A curve whose position and derivatives are whatever the closures say.
struct Fake {
    domain: ParameterRange,
    point: Box<dyn Fn(f64) -> [f64; 3]>,
    derivative: Box<dyn Fn(f64, usize) -> [f64; 3]>,
}

impl Fake {
    fn new(
        domain: ParameterRange,
        point: impl Fn(f64) -> [f64; 3] + 'static,
        derivative: impl Fn(f64, usize) -> [f64; 3] + 'static,
    ) -> Self {
        Self {
            domain,
            point: Box::new(point),
            derivative: Box::new(derivative),
        }
    }
}

impl Curve for Fake {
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
        let [x, y, z] = (self.point)(u);
        Ok(Point3::new(x, y, z))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.domain.check(u)?;
        let [x, y, z] = (self.point)(u);
        CurveDerivatives::from_fn(Point3::new(x, y, z), order, |k| {
            let [a, b, c] = (self.derivative)(u, k);
            Vector3::new(a, b, c)
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        Err(GeometryError::NonFiniteBoundingBox)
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

/// `C(u) = (u, 0, 0)` on `[0, 2]`, tangent `(1, 0, 0)`, second derivative
/// `second`, every higher one zero. The term of the curvature rule is
/// `|C''perp| * 2^2 / 2 = 2 |C''perp|`.
fn straight_with_second(second: [f64; 3]) -> Fake {
    Fake::new(
        range(0.0, 2.0),
        |u| [u, 0.0, 0.0],
        move |_, k| match k {
            1 => [1.0, 0.0, 0.0],
            2 => second,
            _ => [0.0; 3],
        },
    )
}

// ---------------------------------------------------------------- Frenet

/// `NoCurvature` when `|C''perp| * L^2 / 2 <= tol.linear()`: at the limit and
/// under it there is no frame, just over it there is. L = 2, so the term is
/// exactly `2k`, with `k` and the tolerance powers of two.
#[test]
fn frenet_curvature_rule_is_at_or_below() {
    for exponent in [-10, -20, -30, -40] {
        let linear = 2f64.powi(exponent);
        let k_at = 2f64.powi(exponent - 1);
        for u in [0.0, 0.5, 1.0, 2.0] {
            let at = straight_with_second([0.0, k_at, 0.0]);
            let t = tol(linear, 1e-11);
            assert_eq!(
                frenet_frame(&at, u, t),
                Err(FrameError::NoCurvature { parameter: u }),
                "term == tol.linear() (2^{exponent}) at u {u}: no curvature"
            );
            let under = straight_with_second([0.0, next_down(k_at), 0.0]);
            assert_eq!(
                frenet_frame(&under, u, t),
                Err(FrameError::NoCurvature { parameter: u }),
                "just under (2^{exponent}) at u {u}"
            );
            let over = straight_with_second([0.0, next_up(k_at), 0.0]);
            let frame = frenet_frame(&over, u, t)
                .unwrap_or_else(|e| panic!("just over (2^{exponent}) at u {u}: {e:?}"));
            assert_eq!(frame.origin(), over.evaluate(u).unwrap());
            // x = N = (0, 1, 0), z = T = (1, 0, 0), y = z x x = B = (0, 0, 1).
            assert_axes(
                &frame,
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
                4e-16,
            );
        }
    }
}

/// The sign of `C''perp` sets the side of the normal; its size is what the
/// rule reads.
#[test]
fn frenet_normal_follows_the_sign_of_the_curvature_vector() {
    let t = tol(2f64.powi(-10), 1e-11);
    let k_at = 2f64.powi(-11);
    let negative = straight_with_second([0.0, -k_at, 0.0]);
    assert_eq!(
        frenet_frame(&negative, 1.0, t),
        Err(FrameError::NoCurvature { parameter: 1.0 })
    );
    let negative = straight_with_second([0.0, -next_up(k_at), 0.0]);
    let frame = frenet_frame(&negative, 1.0, t).unwrap();
    // x = (0, -1, 0), z = (1, 0, 0), y = z x x = (0, 0, -1).
    assert_axes(
        &frame,
        [0.0, -1.0, 0.0],
        [0.0, 0.0, -1.0],
        [1.0, 0.0, 0.0],
        4e-16,
    );
}

/// A part of `C''` along the tangent is not curvature and does not count,
/// however large; a part across it counts alone.
#[test]
fn frenet_second_derivative_along_the_tangent_does_not_count() {
    let t = tol(2f64.powi(-10), 1e-11);
    let k_at = 2f64.powi(-11);
    for along in [5.0, -5.0, 1e6, 1e-3] {
        let flat = straight_with_second([along, 0.0, 0.0]);
        assert_eq!(
            frenet_frame(&flat, 1.0, t),
            Err(FrameError::NoCurvature { parameter: 1.0 }),
            "C'' = ({along}, 0, 0) is tangential"
        );
        let at = straight_with_second([along, k_at, 0.0]);
        assert_eq!(
            frenet_frame(&at, 1.0, t),
            Err(FrameError::NoCurvature { parameter: 1.0 }),
            "along {along}, across exactly at the limit"
        );
        let under = straight_with_second([along, next_down(k_at), 0.0]);
        assert_eq!(
            frenet_frame(&under, 1.0, t),
            Err(FrameError::NoCurvature { parameter: 1.0 }),
            "along {along}, across just under"
        );
    }
    // Along the tangent and exactly representable: C''perp is (0, k, 0) to
    // the bit, so just over the limit it is a frame.
    let over = straight_with_second([5.0, next_up(k_at), 0.0]);
    let frame = frenet_frame(&over, 1.0, t).unwrap();
    assert_axes(
        &frame,
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        4e-16,
    );
}

/// A part of `C''` out of the tangent's plane is read from its whole size:
/// `(0, 3k, 4k)` has size `5k` (exact for `k` a power of two).
#[test]
fn frenet_size_is_the_whole_perpendicular_part() {
    // |C''perp| = 5 * 2^-13, so the term is 5 * 2^-12 exactly: the tolerance
    // at the limit.
    let unit = 2f64.powi(-13);
    let curve = straight_with_second([0.0, 3.0 * unit, 4.0 * unit]);
    let term = 5.0 * unit * 2.0;
    assert_eq!(
        frenet_frame(&curve, 1.0, tol(term, 1e-11)),
        Err(FrameError::NoCurvature { parameter: 1.0 })
    );
    assert!(frenet_frame(&curve, 1.0, tol(next_down(term), 1e-11)).is_ok());
    assert_eq!(
        frenet_frame(&curve, 1.0, tol(next_up(term), 1e-11)),
        Err(FrameError::NoCurvature { parameter: 1.0 })
    );
}

/// The domain length enters squared: the same `C''` on a domain of length 4
/// has the term `8k`.
#[test]
fn frenet_curvature_term_scales_with_the_domain_length() {
    let k = 2f64.powi(-11);
    let curve = Fake::new(
        range(0.0, 4.0),
        |u| [u, 0.0, 0.0],
        move |_, order| match order {
            1 => [1.0, 0.0, 0.0],
            2 => [0.0, k, 0.0],
            _ => [0.0; 3],
        },
    );
    // term = k * 16 / 2 = 8k = 2^-8.
    let limit = 2f64.powi(-8);
    assert_eq!(
        frenet_frame(&curve, 2.0, tol(limit, 1e-11)),
        Err(FrameError::NoCurvature { parameter: 2.0 })
    );
    assert!(frenet_frame(&curve, 2.0, tol(next_down(limit), 1e-11)).is_ok());
}

/// A straight path has no curvature anywhere: start, middle and end.
#[test]
fn frenet_on_a_line_has_no_curvature_at_start_middle_and_end() {
    let t = Tolerance::default();
    let line = Line::between(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), t).unwrap();
    for u in [0.0, 2.0, 4.0] {
        assert_eq!(
            frenet_frame(&line, u, t),
            Err(FrameError::NoCurvature { parameter: u }),
            "u {u}"
        );
    }
    let oblique = Line::between(p(1.0, 2.0, 3.0), p(-2.0, 6.0, 15.0), t).unwrap();
    let end = oblique.domain().end();
    for u in [0.0, end / 2.0, end] {
        assert_eq!(
            frenet_frame(&oblique, u, t),
            Err(FrameError::NoCurvature { parameter: u }),
            "oblique, u {u}"
        );
    }
}

/// A planar cubic `(u, u^3, 0)` has its inflection at `u = 0`, where `C'' = 0`
/// exactly: no frame there, the parameter reported, and frames away from it.
#[test]
fn frenet_at_an_inflection_reports_its_parameter() {
    let t = Tolerance::default();
    let cubic = Fake::new(
        range(-1.0, 1.0),
        |u| [u, u * u * u, 0.0],
        |u, k| match k {
            1 => [1.0, 3.0 * u * u, 0.0],
            2 => [0.0, 6.0 * u, 0.0],
            3 => [0.0, 6.0, 0.0],
            _ => [0.0; 3],
        },
    );
    assert_eq!(
        frenet_frame(&cubic, 0.0, t),
        Err(FrameError::NoCurvature { parameter: 0.0 })
    );
    // The normal points to the side C'' does: down for u < 0, up for u > 0.
    let before = frenet_frame(&cubic, -0.5, t).unwrap();
    let after = frenet_frame(&cubic, 0.5, t).unwrap();
    assert!(before.x_axis().y < 0.0 && after.x_axis().y > 0.0);
}

// ----------------------------------------------------- fixed direction

/// Angle between the path's tangent `(1, 0, 0)` and `direction`, from the same
/// formula `Frame::new` uses: unit vectors, `atan2(|a x b|, a . b)`.
fn angle_to_x(direction: Vector3) -> f64 {
    let t = v(1.0, 0.0, 0.0);
    let d = direction.normalized().unwrap();
    t.cross(d).length().atan2(t.dot(d))
}

/// How far an angle is from parallel or antiparallel, as `is_parallel` sees it.
fn distance_from_parallel(angle: f64) -> f64 {
    if angle < FRAC_PI_2 {
        angle.abs()
    } else {
        (angle.abs() - PI).abs()
    }
}

fn straight_x() -> Fake {
    Fake::new(
        range(0.0, 2.0),
        |u| [u, 0.0, 0.0],
        |_, k| if k == 1 { [1.0, 0.0, 0.0] } else { [0.0; 3] },
    )
}

/// `is_parallel` is `<`: with the angular tolerance set to the angle itself
/// the direction is accepted; one ulp above it, the angle is under the
/// tolerance and it is not; one ulp below, it is over and accepted. Near 0
/// and near pi, with angles of about 1e-3 so that the tolerance is resolvable.
#[test]
fn fixed_direction_parallel_rule_is_strictly_under() {
    let path = straight_x();
    let linear = 1e-6;
    for sign in [1.0, -1.0] {
        for offset in [2f64.powi(-10), 2f64.powi(-12), 2f64.powi(-9) * 1.5, 1e-3] {
            let direction = v(sign, offset, 0.0);
            let delta = distance_from_parallel(angle_to_x(direction));
            assert!(
                delta > 1e-5 && delta < 1e-2,
                "premise: resolvable angle {delta:e}"
            );
            let label = format!("sign {sign}, offset {offset:e}, angle {delta:e}");

            let at = tol(linear, delta);
            assert!(!at.is_parallel(delta), "premise: is_parallel is strict");
            let frame = fixed_direction_frame(&path, 1.0, direction, at)
                .unwrap_or_else(|e| panic!("exactly at the tolerance, {label}: {e:?}"));
            assert_eq!(frame.origin(), p(1.0, 0.0, 0.0));
            // x is the direction made square to the tangent: (0, 1, 0).
            assert_axes(
                &frame,
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 0.0],
                4e-16,
            );

            let under = tol(linear, next_up(delta));
            assert_eq!(
                fixed_direction_frame(&path, 1.0, direction, under),
                Err(FrameError::DirectionAlongTangent { parameter: 1.0 }),
                "just under the tolerance, {label}"
            );
            let over = tol(linear, next_down(delta));
            assert!(
                fixed_direction_frame(&path, 1.0, direction, over).is_ok(),
                "just over the tolerance, {label}"
            );
        }
    }
}

/// The parameter in the error is the one asked for, at both ends of the domain.
#[test]
fn fixed_direction_error_names_the_parameter() {
    let path = straight_x();
    let t = Tolerance::default();
    for u in [0.0, 0.75, 2.0] {
        assert_eq!(
            fixed_direction_frame(&path, u, v(1.0, 0.0, 0.0), t),
            Err(FrameError::DirectionAlongTangent { parameter: u })
        );
        assert_eq!(
            fixed_direction_frame(&path, u, v(-3.0, 0.0, 0.0), t),
            Err(FrameError::DirectionAlongTangent { parameter: u })
        );
    }
}

/// Order of the checks: the argument first (a direction that is zero or not
/// finite, even for a parameter outside the domain), then the parameter, then
/// the direction along the tangent.
#[test]
fn fixed_direction_error_order() {
    let path = straight_x();
    let t = Tolerance::default();
    let bad_directions = [
        v(0.0, 0.0, 0.0),
        v(f64::NAN, 0.0, 0.0),
        v(0.0, f64::NAN, 1.0),
        v(f64::INFINITY, 0.0, 0.0),
        v(0.0, 0.0, f64::NEG_INFINITY),
    ];
    for direction in bad_directions {
        for u in [1.0, -1.0, 3.0, f64::NAN] {
            assert_eq!(
                fixed_direction_frame(&path, u, direction, t),
                Err(FrameError::Geometry(GeometryError::InvalidDirection)),
                "direction {direction:?}, u {u}"
            );
        }
    }
    // A good direction, a parameter outside the domain: the parameter's error,
    // even where the direction is along the tangent.
    for direction in [v(0.0, 1.0, 0.0), v(1.0, 0.0, 0.0)] {
        let result = fixed_direction_frame(&path, 3.0, direction, t);
        assert!(
            parameter_out_of_domain(&result),
            "{direction:?}: {result:?}"
        );
    }
    // In the domain, along the tangent.
    assert_eq!(
        fixed_direction_frame(&path, 1.0, v(2.0, 0.0, 0.0), t),
        Err(FrameError::DirectionAlongTangent { parameter: 1.0 })
    );
}

/// The exact ends of the domain are in it; just outside is an error.
#[test]
fn fixed_direction_at_and_just_outside_the_ends_of_the_domain() {
    let path = straight_x();
    let t = Tolerance::default();
    for u in [0.0, 2.0] {
        let frame = fixed_direction_frame(&path, u, v(0.0, 2.0, 0.0), t).unwrap();
        assert_eq!(frame.origin(), p(u, 0.0, 0.0));
        assert_axes(
            &frame,
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 0.0],
            0.0,
        );
    }
    for u in [-f64::MIN_POSITIVE, next_up(2.0)] {
        let result = fixed_direction_frame(&path, u, v(0.0, 1.0, 0.0), t);
        assert!(parameter_out_of_domain(&result), "u {u}: {result:?}");
    }
}

// ---------------------------------------------------- double reflection

fn start_frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, Tolerance::default()).unwrap()
}

/// A zero or non-finite tangent is `InvalidDirection`, and it is checked
/// before the point: a bad tangent with a bad point reports the tangent.
#[test]
fn double_reflection_checks_the_tangent_then_the_point() {
    let t = Tolerance::default();
    let from = start_frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    let invalid = Err(FrameError::Geometry(GeometryError::InvalidDirection));
    let bad_tangents = [
        v(0.0, 0.0, 0.0),
        v(f64::NAN, 0.0, 1.0),
        v(1.0, f64::INFINITY, 0.0),
        v(1.0, 0.0, f64::NEG_INFINITY),
    ];
    for tangent in bad_tangents {
        assert_eq!(
            double_reflection(&from, p(1.0, 0.0, 0.0), tangent, t),
            invalid,
            "{tangent:?}"
        );
        assert_eq!(
            double_reflection(&from, p(f64::NAN, 0.0, 0.0), tangent, t),
            invalid,
            "bad tangent first: {tangent:?}"
        );
    }
    let bad_points = [
        p(f64::NAN, 0.0, 0.0),
        p(0.0, f64::INFINITY, 0.0),
        p(0.0, 0.0, f64::NEG_INFINITY),
    ];
    for point in bad_points {
        assert_eq!(
            double_reflection(&from, point, v(1.0, 0.0, 0.0), t),
            Err(FrameError::Geometry(GeometryError::NonFinitePoint)),
            "{point:?}"
        );
    }
}

/// Zero chord, different tangent: the first reflection is skipped and only the
/// second turns the frame. From z = (1,0,0), x = (0,1,0) to t = (0,1,0):
/// v2 = t - z = (-1,1,0), c2 = 2, x = x - (2/2)(v2 . x) v2 = (1,0,0), so
/// y = z x x = (0,0,-1). Exact rationals, all binary-exact.
#[test]
fn double_reflection_with_a_zero_chord_turns_by_the_second_reflection_only() {
    let t = Tolerance::default();
    let origin = p(0.0, 0.0, 0.0);
    let from = start_frame(origin, v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));
    let next = double_reflection(&from, origin, v(0.0, 1.0, 0.0), t).unwrap();
    assert_eq!(next.origin(), origin);
    assert_axes(
        &next,
        [1.0, 0.0, 0.0],
        [0.0, 0.0, -1.0],
        [0.0, 1.0, 0.0],
        0.0,
    );
    // The tangent need not be unit: it is normalized here.
    let scaled = double_reflection(&from, origin, v(0.0, 8.0, 0.0), t).unwrap();
    assert_eq!(scaled, next);
}

/// Equal tangent and zero chord: both reflections are skipped and the axes come
/// back as they were (the point is the one given).
#[test]
fn double_reflection_with_an_equal_tangent_and_a_zero_chord_keeps_the_axes() {
    let t = Tolerance::default();
    let origin = p(1.0, -2.0, 3.0);
    let from = start_frame(origin, v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    for tangent in [v(0.0, 0.0, 1.0), v(0.0, 0.0, 8.0)] {
        let next = double_reflection(&from, origin, tangent, t).unwrap();
        assert_eq!(next, from, "tangent {tangent:?}");
    }
    // A tilted frame: the same, to rounding of the re-normalization.
    let tilted = start_frame(origin, v(1.0, 2.0, 2.0), v(0.0, 1.0, -1.0));
    let next = double_reflection(&tilted, origin, tilted.z_axis(), t).unwrap();
    assert_eq!(next.origin(), origin);
    for (a, e) in comps(next.x_axis()).into_iter().zip(comps(tilted.x_axis())) {
        assert!((a - e).abs() <= 4e-16);
    }
    for (a, e) in comps(next.z_axis()).into_iter().zip(comps(tilted.z_axis())) {
        assert!((a - e).abs() <= 4e-16);
    }
}

/// A full reversal of the direction of travel, worked by hand.
///
/// From z = (1,0,0), x = (0,1,0) at the origin:
/// - to (2,0,0) with t = (-1,0,0), the chord along the old tangent:
///   r_L = (0,1,0), t_L = (-1,0,0) = t, so c2 = 0 and r = r_L;
///   result x = (0,1,0), z = (-1,0,0), y = (0,0,-1).
/// - to (0,2,0) with t = (-1,0,0), the chord across it (a U turn in the plane):
///   r_L = (0,-1,0), t_L = (1,0,0), v2 = (-2,0,0), v2 . r_L = 0;
///   result x = (0,-1,0), z = (-1,0,0), y = (0,0,1).
/// - to (-2,0,0) with t = (1,0,0): the chord reversed, the tangent kept:
///   r_L = (0,1,0), t_L = (-1,0,0), v2 = (2,0,0), v2 . r_L = 0; the axes are
///   those of the start.
#[test]
fn double_reflection_handles_a_full_reversal() {
    let t = Tolerance::default();
    let from = start_frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0));

    let along = double_reflection(&from, p(2.0, 0.0, 0.0), v(-1.0, 0.0, 0.0), t).unwrap();
    assert_eq!(along.origin(), p(2.0, 0.0, 0.0));
    assert_axes(
        &along,
        [0.0, 1.0, 0.0],
        [0.0, 0.0, -1.0],
        [-1.0, 0.0, 0.0],
        0.0,
    );

    let across = double_reflection(&from, p(0.0, 2.0, 0.0), v(-1.0, 0.0, 0.0), t).unwrap();
    assert_eq!(across.origin(), p(0.0, 2.0, 0.0));
    assert_axes(
        &across,
        [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0],
        [-1.0, 0.0, 0.0],
        0.0,
    );

    let back = double_reflection(&from, p(-2.0, 0.0, 0.0), v(1.0, 0.0, 0.0), t).unwrap();
    assert_eq!(back.origin(), p(-2.0, 0.0, 0.0));
    assert_axes(
        &back,
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        0.0,
    );
}

/// A turn in space, worked by hand: from z = (0,0,1), x = (1,0,0) to (2,0,2)
/// with t = (1,0,0): v1 = (2,0,2), c1 = 8, r_L = (0,0,-1), t_L = (-1,0,0),
/// v2 = (2,0,0), c2 = 4, v2 . r_L = 0, so r = (0,0,-1) and
/// y = z x x = (0,1,0).
#[test]
fn double_reflection_matches_a_hand_worked_turn() {
    let t = Tolerance::default();
    let from = start_frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let next = double_reflection(&from, p(2.0, 0.0, 2.0), v(1.0, 0.0, 0.0), t).unwrap();
    assert_eq!(next.origin(), p(2.0, 0.0, 2.0));
    assert_axes(
        &next,
        [0.0, 0.0, -1.0],
        [0.0, 1.0, 0.0],
        [1.0, 0.0, 0.0],
        0.0,
    );
}

/// On a plane path the normal of the plane stays where it is: the x axis is
/// kept at (0,0,1) bit for bit while the tangent turns in the xy plane.
#[test]
fn double_reflection_keeps_the_plane_normal_on_a_plane_path() {
    let t = Tolerance::default();
    let mut frame = start_frame(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 0.0, 1.0));
    for step in 1..=16 {
        let angle = 0.1 * step as f64;
        frame = double_reflection(
            &frame,
            p(angle.sin(), 1.0 - angle.cos(), 0.0),
            v(angle.cos(), angle.sin(), 0.0),
            t,
        )
        .unwrap();
        assert_eq!(comps(frame.x_axis()), [0.0, 0.0, 1.0], "step {step}");
    }
}

/// Pure function of its inputs: the same call twice is the same frame to the bit.
#[test]
fn double_reflection_is_deterministic() {
    let t = Tolerance::default();
    let from = start_frame(p(0.3, -0.7, 1.1), v(0.2, 0.9, -0.4), v(1.0, 0.1, 0.3));
    let a = double_reflection(&from, p(0.31, -0.69, 1.12), v(0.25, 0.88, -0.41), t).unwrap();
    let b = double_reflection(&from, p(0.31, -0.69, 1.12), v(0.25, 0.88, -0.41), t).unwrap();
    assert_eq!(a, b);
    for (x, y) in comps(a.x_axis()).into_iter().zip(comps(b.x_axis())) {
        assert_eq!(x.to_bits(), y.to_bits());
    }
}
