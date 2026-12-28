//! Frames at one parameter of a path: the double-reflection step, the Frenet
//! frame and the fixed-direction frame. The oracles are the helix, whose
//! rotation-minimising frame has a closed form, planar paths, whose
//! rotation-minimising frame turns with the tangent only, and a few steps
//! worked out in exact rational arithmetic.
//!
//! The frame convention: origin = the path's point, z = the unit tangent,
//! x = the rule's normal, y = z x x.

use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Ellipse, Frame, GeometryError, ParameterRange,
    Point3, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{double_reflection, fixed_direction_frame, frenet_frame};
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

fn angle(a: Vector3, b: Vector3) -> f64 {
    a.cross(b).length().atan2(a.dot(b))
}

fn max_diff(a: Vector3, b: Vector3) -> f64 {
    (a.x - b.x)
        .abs()
        .max((a.y - b.y).abs())
        .max((a.z - b.z).abs())
}

fn bits(f: &Frame) -> [u64; 12] {
    let mut out = [0u64; 12];
    let parts = [f.origin().x, f.origin().y, f.origin().z];
    for (i, c) in parts.into_iter().enumerate() {
        out[i] = c.to_bits();
    }
    for (k, a) in [f.x_axis(), f.y_axis(), f.z_axis()].into_iter().enumerate() {
        out[3 + 3 * k] = a.x.to_bits();
        out[4 + 3 * k] = a.y.to_bits();
        out[5 + 3 * k] = a.z.to_bits();
    }
    out
}

/// The frame is orthonormal and right handed, to rounding.
#[track_caller]
fn assert_orthonormal(f: &Frame) {
    let (x, y, z) = (f.x_axis(), f.y_axis(), f.z_axis());
    for a in [x, y, z] {
        assert!((a.length() - 1.0).abs() < 1e-15, "not unit: {a:?}");
    }
    assert!(x.dot(y).abs() < 1e-15 && y.dot(z).abs() < 1e-15 && z.dot(x).abs() < 1e-15);
    assert!(max_diff(x.cross(y), z) < 1e-15, "not right handed");
}

/// An exact helix `origin + basis * (a cos u, a sin u, c u)`, with closed-form
/// derivatives of every order. `basis` is three orthonormal vectors (the
/// identity for the plain helix).
struct Helix {
    a: f64,
    c: f64,
    origin: Point3,
    basis: [Vector3; 3],
    domain: ParameterRange,
}

impl Helix {
    fn new(a: f64, c: f64, origin: Point3, turns: f64) -> Self {
        Self {
            a,
            c,
            origin,
            basis: [v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0)],
            domain: ParameterRange::new(0.0, turns * 2.0 * PI).unwrap(),
        }
    }

    fn with_basis(mut self, basis: [Vector3; 3]) -> Self {
        self.basis = basis;
        self
    }

    fn end(&self) -> f64 {
        self.domain.end()
    }

    /// sqrt(a^2 + c^2): the speed.
    fn speed(&self) -> f64 {
        self.a.hypot(self.c)
    }

    fn local(&self, u: f64, k: usize) -> Vector3 {
        let (s, co) = u.sin_cos();
        let (a, c) = (self.a, self.c);
        match (k, k % 4) {
            (0, _) => v(a * co, a * s, c * u),
            (1, _) => v(-a * s, a * co, c),
            (_, 1) => v(-a * s, a * co, 0.0),
            (_, 2) => v(-a * co, -a * s, 0.0),
            (_, 3) => v(a * s, -a * co, 0.0),
            _ => v(a * co, a * s, 0.0),
        }
    }

    fn apply(&self, w: Vector3) -> Vector3 {
        self.basis[0] * w.x + self.basis[1] * w.y + self.basis[2] * w.z
    }

    /// The Frenet normal, towards the axis, in the helix's own axes.
    fn normal(&self, u: f64) -> Vector3 {
        self.apply(v(-u.cos(), -u.sin(), 0.0))
    }

    fn unit_tangent(&self, u: f64) -> Vector3 {
        let t = self.local(u, 1);
        self.apply(t * (1.0 / self.speed()))
    }

    /// The Frenet binormal T x N (it turns about the axis).
    fn binormal(&self, u: f64) -> Vector3 {
        self.unit_tangent(u).cross(self.normal(u))
    }

    /// The rotation-minimising x axis at `u`, for the start x equal to the
    /// Frenet normal at 0 (`phi0 = 0`). Measured from N towards B the angle
    /// is `phi(u) = phi0 - tau * s(u)`, `tau = c / (a^2 + c^2)`, `s = u *
    /// sqrt(a^2 + c^2)`, which is `-c u / sqrt(a^2 + c^2)`.
    fn rmf_x(&self, u: f64, phi0: f64) -> Vector3 {
        let tau = self.c / (self.a * self.a + self.c * self.c);
        let phi = phi0 - tau * (u * self.speed());
        self.normal(u) * phi.cos() + self.binormal(u) * phi.sin()
    }
}

impl Curve for Helix {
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
        Ok(self.origin + self.apply(self.local(u, 0)))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.domain.check(u)?;
        let point = self.origin + self.apply(self.local(u, 0));
        CurveDerivatives::from_fn(point, order, |k| self.apply(self.local(u, k)))
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let r = 2.0 * (self.a + self.c.abs() * self.end());
        BoundingBox::from_corners(
            p(self.origin.x - r, self.origin.y - r, self.origin.z - r),
            p(self.origin.x + r, self.origin.y + r, self.origin.z + r),
        )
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

/// Uniform parameters `end * i / n`, `i = 0..=n` (`n` a power of two, so the
/// last is exactly `end`).
fn uniform(start: f64, end: f64, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            if i == n {
                end
            } else {
                start + (end - start) * (i as f64 / n as f64)
            }
        })
        .collect()
}

/// The frame at the first parameter from `start_x`, then one
/// `double_reflection` per later parameter.
fn march(path: &dyn Curve, params: &[f64], start_x: Vector3) -> Vec<Frame> {
    let t = tol();
    let u0 = params[0];
    let mut frame = Frame::new(
        path.evaluate(u0).unwrap(),
        path.tangent(u0, t).unwrap(),
        start_x,
        t,
    )
    .unwrap();
    let mut out = vec![frame];
    for &u in &params[1..] {
        frame = double_reflection(
            &frame,
            path.evaluate(u).unwrap(),
            path.tangent(u, t).unwrap(),
            t,
        )
        .unwrap();
        out.push(frame);
    }
    out
}

// ---------------------------------------------------------------------------
// The halving oracle: uniform steps along the helix are fourth order.
// ---------------------------------------------------------------------------

/// The angle between the marched x axis at the end of 2 turns and the closed
/// form, with `n` uniform steps.
fn helix_error(helix: &Helix, n: usize) -> f64 {
    let params = uniform(0.0, helix.end(), n);
    let frames = march(helix, &params, helix.normal(0.0));
    let last = frames.last().unwrap();
    angle(last.x_axis(), helix.rmf_x(helix.end(), 0.0))
}

/// Halving the step divides the error by 16 (fourth order), for `n` = 16, 32
/// and 64 against `2n`. Measured with a float prototype: ratios 15.7 to 16.2.
fn assert_fourth_order(helix: &Helix, label: &str) {
    for n in [16usize, 32, 64] {
        let coarse = helix_error(helix, n);
        let fine = helix_error(helix, 2 * n);
        let ratio = coarse / fine;
        assert!(
            (14.0..=18.0).contains(&ratio),
            "{label}: n = {n}: errors {coarse:e} and {fine:e}, ratio {ratio}"
        );
    }
}

#[test]
fn halving_the_step_divides_the_helix_error_by_sixteen() {
    assert_fourth_order(&Helix::new(1.0, 1.0, p(0.0, 0.0, 0.0), 2.0), "a = c = 1");
}

#[test]
fn the_ratio_holds_for_a_shallow_helix() {
    // c = 0.2 a: mostly a circle, so the twist is slow.
    assert_fourth_order(&Helix::new(1.0, 0.2, p(0.0, 0.0, 0.0), 2.0), "c = 0.2 a");
}

#[test]
fn the_ratio_holds_for_a_steep_helix() {
    // c = 5 a: nearly a straight line, with the twist faster than the turn.
    assert_fourth_order(&Helix::new(1.0, 5.0, p(0.0, 0.0, 0.0), 2.0), "c = 5 a");
}

#[test]
fn the_ratio_holds_at_another_scale() {
    // The ratio does not depend on the radius, only on c / a.
    assert_fourth_order(&Helix::new(25.0, 25.0, p(0.0, 0.0, 0.0), 2.0), "a = c = 25");
    assert_fourth_order(
        &Helix::new(0.04, 0.008, p(0.0, 0.0, 0.0), 2.0),
        "a = 0.04, c = 0.2 a",
    );
}

#[test]
fn the_ratio_holds_far_from_the_origin() {
    // 1e4 mm away: a ulp of the position is 1.8e-12, far under the errors
    // here (3e-7 and up), so the order must not change.
    let far = p(1.0e4, -2.0e4, 3.0e4);
    assert_fourth_order(&Helix::new(1.0, 1.0, far, 2.0), "far, a = c");
    assert_fourth_order(&Helix::new(1.0, 5.0, far, 2.0), "far, c = 5 a");
}

#[test]
fn the_error_is_the_measured_size_not_just_the_ratio() {
    // From the float prototype: a = c = 1, 2 turns: n = 64 gives 4.6e-6 rad
    // and n = 128 gives 2.9e-7 rad. An order-of-magnitude window: a wrong
    // oracle with the right ratio fails here.
    let helix = Helix::new(1.0, 1.0, p(0.0, 0.0, 0.0), 2.0);
    let e64 = helix_error(&helix, 64);
    let e128 = helix_error(&helix, 128);
    assert!((2.0e-6..1.0e-5).contains(&e64), "n = 64: {e64:e}");
    assert!((1.0e-7..6.0e-7).contains(&e128), "n = 128: {e128:e}");
}

#[test]
fn a_flipped_sign_in_the_oracle_would_not_pass() {
    // The closed form turns from N towards B at tau per unit length. The
    // opposite sense, phi = +tau s, is far from the marched frame: the oracle
    // distinguishes the two.
    let helix = Helix::new(1.0, 1.0, p(0.0, 0.0, 0.0), 2.0);
    let frames = march(&helix, &uniform(0.0, helix.end(), 256), helix.normal(0.0));
    let x = frames.last().unwrap().x_axis();
    let right = angle(x, helix.rmf_x(helix.end(), 0.0));
    let wrong = angle(
        x,
        helix.rmf_x(helix.end(), 2.0 * (helix.c / helix.speed()) * helix.end()),
    );
    assert!(right < 1e-7, "right sense: {right:e}");
    assert!(wrong > 0.1, "wrong sense: {wrong:e}");
}

// ---------------------------------------------------------------------------
// Plane paths: the frame turns with the tangent and no more.
// ---------------------------------------------------------------------------

/// A plane with normal along (1, 2, 2), in a frame with a rational basis.
fn tilted_frame() -> Frame {
    Frame::new(p(1.0, 2.0, 3.0), v(1.0, 2.0, 2.0), v(2.0, 1.0, -2.0), tol()).unwrap()
}

/// Walk `path` in `n` uniform steps from an x in the plane (the unit normal
/// crossed with the tangent). After every step the axis square to the plane
/// is the normal, x is in the plane, and x is the normal crossed with the
/// tangent, which is the frame turning with the tangent and no more. Measured
/// with a float prototype: worst 5.6e-16 for the normal, 4.6e-16 for x in the
/// plane, 9.1e-16 for the turn.
#[track_caller]
fn assert_turns_with_the_tangent_only(path: &dyn Curve, normal: Vector3, n: usize) {
    let t = tol();
    let domain = path.domain();
    let params = uniform(domain.start(), domain.end(), n);
    let t0 = path.tangent(params[0], t).unwrap();
    let frames = march(path, &params, normal.cross(t0));
    assert_eq!(frames.len(), n + 1);
    for (i, f) in frames.iter().enumerate() {
        let tangent = path.tangent(params[i], t).unwrap();
        assert!(
            max_diff(f.y_axis(), normal) < 2e-15,
            "step {i}: axis square to the plane {:?} vs {normal:?}",
            f.y_axis()
        );
        assert!(
            f.x_axis().dot(normal).abs() < 2e-15,
            "step {i}: x left the plane"
        );
        assert!(
            max_diff(f.x_axis(), normal.cross(tangent)) < 5e-15,
            "step {i}: x is not the normal crossed with the tangent"
        );
        assert_orthonormal(f);
    }
}

#[test]
fn a_circle_turns_with_the_tangent_only() {
    let frame = tilted_frame();
    let circle = Circle::new(frame, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    assert_turns_with_the_tangent_only(&circle, frame.z_axis(), 32);
}

#[test]
fn an_ellipse_turns_with_the_tangent_only() {
    let frame = tilted_frame();
    let ellipse = Ellipse::new(frame, 3.0, 1.5, ParameterRange::FULL_TURN, tol()).unwrap();
    assert_turns_with_the_tangent_only(&ellipse, frame.z_axis(), 32);
}

/// An S-shaped cubic in the plane through (1, 2, 3) with normal (1, 2, 2):
/// the control net is `O + a (2, 1, -2) + b (-2, 2, -1)` for the integer
/// pairs (a, b) below, so every control point is exact and the net is exactly
/// in the plane. The curvature changes sign inside.
fn planar_s_curve() -> NurbsCurve {
    let pairs = [(0.0, 0.0), (1.0, 2.0), (2.0, -2.0), (3.0, 0.0)];
    let points = pairs
        .iter()
        .map(|&(a, b)| {
            p(
                1.0 + 2.0 * a - 2.0 * b,
                2.0 + a + 2.0 * b,
                3.0 - 2.0 * a - b,
            )
        })
        .collect();
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        points,
        vec![1.0; 4],
    )
    .unwrap()
}

#[test]
fn a_planar_spline_with_an_inflection_turns_with_the_tangent_only() {
    let curve = planar_s_curve();
    // The sign of the in-plane curvature really changes: the curve crosses
    // the chord from end to end.
    let normal = v(1.0, 2.0, 2.0).normalized().unwrap();
    let turn = |u: f64| {
        let d = curve.derivatives(u, 2).unwrap();
        d.get(1).unwrap().cross(d.get(2).unwrap()).dot(normal)
    };
    assert!(
        turn(0.1) * turn(0.9) < 0.0,
        "the test curve has no inflection"
    );
    assert_turns_with_the_tangent_only(&curve, normal, 32);
}

#[test]
fn one_large_step_on_a_plane_path_is_as_exact_as_many() {
    // On a plane the step is exact for any length: a quarter circle in one go.
    let frame = tilted_frame();
    let arc = Circle::new(frame, 2.0, ParameterRange::new(0.0, 1.5).unwrap(), tol()).unwrap();
    assert_turns_with_the_tangent_only(&arc, frame.z_axis(), 1);
    assert_turns_with_the_tangent_only(&arc, frame.z_axis(), 2);
}

// ---------------------------------------------------------------------------
// double_reflection
// ---------------------------------------------------------------------------

fn sample_from() -> Frame {
    Frame::new(
        p(1.0, -2.0, 0.5),
        v(0.3, 0.5, -0.8),
        v(1.0, 0.2, 0.4),
        tol(),
    )
    .unwrap()
}

#[test]
fn double_reflection_is_a_pure_function() {
    let from = sample_from();
    let point = p(1.4, -1.5, 0.2);
    let tangent = v(0.7, 0.2, -0.4);
    let first = double_reflection(&from, point, tangent, tol()).unwrap();
    for _ in 0..4 {
        let again = double_reflection(&from, point, tangent, tol()).unwrap();
        assert_eq!(bits(&first), bits(&again));
    }
}

#[test]
fn the_result_has_the_given_origin_and_tangent_and_orthonormal_axes() {
    let from = sample_from();
    let point = p(1.4, -1.5, 0.2);
    let unit_tangent = v(0.7, 0.2, -0.4).normalized().unwrap();
    let out = double_reflection(&from, point, unit_tangent, tol()).unwrap();
    assert_eq!(
        out.origin(),
        point,
        "origin is the given point, bit for bit"
    );
    assert!(
        max_diff(out.z_axis(), unit_tangent) < 4e-16,
        "z is the unit tangent"
    );
    assert_orthonormal(&out);
    assert_eq!(out.y_axis(), out.z_axis().cross(out.x_axis()));
}

#[test]
fn the_tangent_is_normalised_by_the_step() {
    let from = sample_from();
    let point = p(1.4, -1.5, 0.2);
    let raw = v(0.7, 0.2, -0.4);
    let unit = double_reflection(&from, point, raw.normalized().unwrap(), tol()).unwrap();
    let scaled = double_reflection(&from, point, raw * 1000.0, tol()).unwrap();
    assert!(max_diff(unit.x_axis(), scaled.x_axis()) < 1e-15);
    assert!(max_diff(unit.z_axis(), scaled.z_axis()) < 4e-16);
}

#[test]
fn a_step_matches_the_exact_rational_result() {
    // Expected values: Python `fractions`, the two reflections of Wang et al.
    // 2008 evaluated exactly (script build/P4-16/exact_dr.py), then rounded to
    // f64. Inputs that are not exact in binary (a fifth, a seventh) are
    // rounded by the frame, so the result is within a few ulps, not exact.
    //
    // Case A: from origin (0,0,0), z = (0,0,1), x = (1,0,0), to the point
    // (3,4,0) with tangent (4,0,3)/5. Exact: x = (-21/125, -24/25, 28/125),
    // y = (72/125, -7/25, -96/125).
    let from = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap();
    let out = double_reflection(&from, p(3.0, 4.0, 0.0), v(4.0, 0.0, 3.0), tol()).unwrap();
    assert!(
        max_diff(out.x_axis(), v(-0.168, -0.96, 0.224)) < 2e-15,
        "{:?}",
        out.x_axis()
    );
    assert!(
        max_diff(out.y_axis(), v(0.576, -0.28, -0.768)) < 2e-15,
        "{:?}",
        out.y_axis()
    );
    assert!(max_diff(out.z_axis(), v(0.8, 0.0, 0.6)) < 2e-15);

    // Case B: from origin (1,-1,2), z = (2,3,6)/7, x = (6,2,-3)/7, to the point
    // (4,3,6) with tangent (1,4,8)/9. Exact: x = (33608/38925, 3112/7785,
    // -11981/38925), y = (-19156/38925, 6241/7785, -13208/38925).
    let from = Frame::new(
        p(1.0, -1.0, 2.0),
        v(2.0, 3.0, 6.0),
        v(6.0, 2.0, -3.0),
        tol(),
    )
    .unwrap();
    let out = double_reflection(&from, p(4.0, 3.0, 6.0), v(1.0, 4.0, 8.0), tol()).unwrap();
    let x = v(0.8634039820166988, 0.3997430956968529, -0.3077970456005138);
    let y = v(
        -0.49212588310854205,
        0.801669877970456,
        -0.33931920359666023,
    );
    assert!(max_diff(out.x_axis(), x) < 2e-15, "{:?}", out.x_axis());
    assert!(max_diff(out.y_axis(), y) < 2e-15, "{:?}", out.y_axis());
}

// ---------------------------------------------------------------------------
// frenet_frame
// ---------------------------------------------------------------------------

#[test]
fn the_frenet_frame_of_a_helix_points_at_the_axis() {
    for (a, c, origin) in [
        (1.0, 1.0, p(0.0, 0.0, 0.0)),
        (2.0, 0.5, p(10.0, -4.0, 7.0)),
        (1.0, 5.0, p(1.0e4, -2.0e4, 3.0e4)),
    ] {
        let helix = Helix::new(a, c, origin, 2.0);
        let speed = helix.speed();
        for u in [0.0, 0.3, 1.0, PI, 5.5, helix.end() - 0.01, helix.end()] {
            let f = frenet_frame(&helix, u, tol()).unwrap();
            // x: towards the axis.
            assert!(
                max_diff(f.x_axis(), v(-u.cos(), -u.sin(), 0.0)) < 2e-15,
                "u = {u}: {:?}",
                f.x_axis()
            );
            // z: the unit tangent; y: the binormal T x N. (The binormal of a
            // helix is not constant: it turns about the axis with the point.)
            let b = v(c * u.sin() / speed, -c * u.cos() / speed, a / speed);
            assert!(max_diff(f.y_axis(), b) < 2e-15, "u = {u}: {:?}", f.y_axis());
            assert!(
                max_diff(
                    f.z_axis(),
                    v(-a * u.sin() / speed, a * u.cos() / speed, c / speed)
                ) < 2e-15
            );
            assert_orthonormal(&f);
            assert_eq!(
                f.origin(),
                helix.evaluate(u).unwrap(),
                "origin is evaluate(u), bit for bit"
            );
        }
    }
}

#[test]
fn the_frenet_binormal_of_a_plane_curve_is_the_plane_normal() {
    // The binormal of a planar curve is constant (+- the normal): on a circle
    // the frame's y axis is the circle's own z axis wherever it is asked.
    let frame = tilted_frame();
    let circle = Circle::new(frame, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let first = frenet_frame(&circle, 0.4, tol()).unwrap();
    for u in [0.0, 1.0, 2.0, 4.0, 6.0, 2.0 * PI] {
        let f = frenet_frame(&circle, u, tol()).unwrap();
        assert!(max_diff(f.y_axis(), first.y_axis()) < 4e-15, "u = {u}");
        assert!(
            max_diff(f.y_axis(), frame.z_axis()) < 4e-15,
            "counter-clockwise: y = normal"
        );
        // x points at the centre.
        let to_centre = frame.origin() - circle.evaluate(u).unwrap();
        let to_centre = v(to_centre.x, to_centre.y, to_centre.z)
            .normalized()
            .unwrap();
        assert!(max_diff(f.x_axis(), to_centre) < 4e-15, "u = {u}");
    }
}

// ---------------------------------------------------------------------------
// fixed_direction_frame
// ---------------------------------------------------------------------------

/// `d` made square to `t`, unit: the single projection, for a unit `d` not
/// near `t`.
fn square_to(d: Vector3, t: Vector3) -> Vector3 {
    let d = d.normalized().unwrap();
    (d - t * d.dot(t)).normalized().unwrap()
}

#[test]
fn the_fixed_direction_frame_is_the_direction_made_square_to_the_tangent() {
    let helix = Helix::new(2.0, 1.0, p(5.0, 5.0, 5.0), 2.0);
    let d = v(0.3, -0.5, 2.0);
    for u in [0.0, 0.7, 2.0, 5.0, helix.end()] {
        let f = fixed_direction_frame(&helix, u, d, tol()).unwrap();
        let t = helix.tangent(u, tol()).unwrap();
        assert!(max_diff(f.z_axis(), t) < 4e-16, "z is the tangent");
        assert!(
            max_diff(f.x_axis(), square_to(d, t)) < 1e-15,
            "x is d made square to T"
        );
        assert_eq!(f.y_axis(), f.z_axis().cross(f.x_axis()), "y = T x x");
        assert!(max_diff(f.y_axis(), t.cross(f.x_axis())) < 4e-16);
        assert_eq!(f.origin(), helix.evaluate(u).unwrap());
        assert_orthonormal(&f);
    }
}

#[test]
fn along_a_plane_path_the_plane_normal_gives_a_constant_x() {
    let frame = tilted_frame();
    let normal = frame.z_axis();
    let circle = Circle::new(frame, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let curve = planar_s_curve();
    let curve_normal = v(1.0, 2.0, 2.0).normalized().unwrap();
    for u in [0.0, 0.5, 1.0, 2.0, 3.5, 5.0, 2.0 * PI] {
        let f = fixed_direction_frame(&circle, u, normal, tol()).unwrap();
        assert!(
            max_diff(f.x_axis(), normal) < 2e-15,
            "circle u = {u}: {:?}",
            f.x_axis()
        );
    }
    for u in [0.0, 0.1, 0.5, 0.9, 1.0] {
        let f = fixed_direction_frame(&curve, u, curve_normal, tol()).unwrap();
        assert!(
            max_diff(f.x_axis(), curve_normal) < 2e-15,
            "spline u = {u}: {:?}",
            f.x_axis()
        );
    }
}

#[test]
fn a_direction_and_twice_the_direction_give_the_same_frame() {
    let helix = Helix::new(2.0, 1.0, p(5.0, 5.0, 5.0), 2.0);
    let d = v(0.3, -0.5, 2.0);
    for u in [0.0, 1.9, 6.0, helix.end()] {
        let once = fixed_direction_frame(&helix, u, d, tol()).unwrap();
        // Scaling by a power of two is exact, and so is its normalisation.
        for k in [2.0, 8.0, 0.25] {
            let scaled = fixed_direction_frame(&helix, u, d * k, tol()).unwrap();
            assert_eq!(bits(&once), bits(&scaled), "u = {u}, k = {k}");
        }
        // Another factor: the same frame to rounding.
        let thrice = fixed_direction_frame(&helix, u, d * 3.0, tol()).unwrap();
        assert!(max_diff(once.x_axis(), thrice.x_axis()) < 4e-16);
    }
}

#[test]
fn adding_a_multiple_of_the_tangent_to_the_direction_changes_nothing() {
    let helix = Helix::new(2.0, 1.0, p(5.0, 5.0, 5.0), 2.0);
    let d = v(0.3, -0.5, 2.0);
    for u in [0.0, 1.9, 6.0, helix.end()] {
        let t = helix.tangent(u, tol()).unwrap();
        let base = fixed_direction_frame(&helix, u, d, tol()).unwrap();
        for k in [-3.0, 0.5, 4.0] {
            let shifted = fixed_direction_frame(&helix, u, d + t * k, tol()).unwrap();
            assert!(
                max_diff(base.x_axis(), shifted.x_axis()) < 1e-14,
                "u = {u}, k = {k}: {:?} vs {:?}",
                base.x_axis(),
                shifted.x_axis()
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Rotation equivariance, within rounding.
// ---------------------------------------------------------------------------

/// A rotation with rational entries: the rows of the matrix are
/// (2,1,-2)/3, (-2,2,-1)/3, (1,2,2)/3 (a right-handed orthonormal basis).
fn rotation_basis() -> [Vector3; 3] {
    // The images of the x, y and z axes: the columns of the matrix.
    let r = 1.0 / 3.0;
    [
        v(2.0 * r, -2.0 * r, 1.0 * r),
        v(1.0 * r, 2.0 * r, 2.0 * r),
        v(-2.0 * r, -r, 2.0 * r),
    ]
}

fn rotate(vec: Vector3) -> Vector3 {
    let b = rotation_basis();
    b[0] * vec.x + b[1] * vec.y + b[2] * vec.z
}

/// A helix and the same helix rotated, with its origin rotated too.
fn helix_pair() -> (Helix, Helix) {
    let origin = p(3.0, -1.0, 2.0);
    let plain = Helix::new(2.0, 1.5, origin, 2.0);
    let rotated_origin = rotate(v(origin.x, origin.y, origin.z));
    let rotated = Helix::new(
        2.0,
        1.5,
        p(rotated_origin.x, rotated_origin.y, rotated_origin.z),
        2.0,
    )
    .with_basis(rotation_basis());
    (plain, rotated)
}

#[test]
fn the_basis_is_a_rotation() {
    let b = rotation_basis();
    assert!(
        (b[0].cross(b[1]).dot(b[2]) - 1.0).abs() < 1e-14,
        "right handed"
    );
    for a in b {
        assert!((a.length() - 1.0).abs() < 1e-15);
    }
}

const EQUIVARIANCE: f64 = 5e-13;

#[test]
fn frenet_frames_rotate_with_the_path() {
    let (plain, turned) = helix_pair();
    for u in [0.0, 1.1, 4.0, plain.end()] {
        let f = frenet_frame(&plain, u, tol()).unwrap();
        let g = frenet_frame(&turned, u, tol()).unwrap();
        assert!(
            max_diff(rotate(f.x_axis()), g.x_axis()) < EQUIVARIANCE,
            "x, u = {u}"
        );
        assert!(
            max_diff(rotate(f.y_axis()), g.y_axis()) < EQUIVARIANCE,
            "y, u = {u}"
        );
        assert!(
            max_diff(rotate(f.z_axis()), g.z_axis()) < EQUIVARIANCE,
            "z, u = {u}"
        );
    }
}

#[test]
fn fixed_direction_frames_rotate_with_the_path_and_the_direction() {
    let (plain, turned) = helix_pair();
    let d = v(0.3, -0.5, 2.0);
    for u in [0.0, 1.1, 4.0, plain.end()] {
        let f = fixed_direction_frame(&plain, u, d, tol()).unwrap();
        let g = fixed_direction_frame(&turned, u, rotate(d), tol()).unwrap();
        assert!(
            max_diff(rotate(f.x_axis()), g.x_axis()) < EQUIVARIANCE,
            "x, u = {u}"
        );
        assert!(
            max_diff(rotate(f.y_axis()), g.y_axis()) < EQUIVARIANCE,
            "y, u = {u}"
        );
        assert!(
            max_diff(rotate(f.z_axis()), g.z_axis()) < EQUIVARIANCE,
            "z, u = {u}"
        );
    }
}

#[test]
fn double_reflection_chains_rotate_with_the_path_and_the_start() {
    let (plain, turned) = helix_pair();
    let params = uniform(0.0, plain.end(), 64);
    let start = v(0.2, 1.0, -0.4);
    let a = march(&plain, &params, start);
    let b = march(&turned, &params, rotate(start));
    for (i, (f, g)) in a.iter().zip(&b).enumerate() {
        assert!(
            max_diff(rotate(f.x_axis()), g.x_axis()) < EQUIVARIANCE,
            "x, step {i}"
        );
        assert!(
            max_diff(rotate(f.z_axis()), g.z_axis()) < EQUIVARIANCE,
            "z, step {i}"
        );
    }
}
