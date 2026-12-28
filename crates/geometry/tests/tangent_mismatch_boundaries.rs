//! Behavioural tests for `tangent_mismatch` at its boundaries: the normal
//! rule's threshold, a gap at the tolerance, ties, the sample counts, the
//! errors and their order. Every expected value is worked out by hand in the
//! comment beside it. Each success is also run with the two sides swapped,
//! which must give an equal result, bit for bit.

use numeric::Tolerance;
use rcad_geometry::{
    BoundarySide, BoundingBox, Curve2, GeometryError, Line2, NormalScale, ParameterRange, PathSide,
    Point2, Point3, Side, Surface, SurfaceDerivatives, TangentMismatch, Vector2, Vector3,
    curvature_mismatch, tangent_mismatch,
};
use std::any::Any;
use std::f64::consts::PI;

use PathSide::{Left, Right};

const EPS: f64 = f64::EPSILON;
const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);
const Y: Vector3 = Vector3::new(0.0, 1.0, 0.0);

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn tol() -> Tolerance {
    Tolerance::default()
}

fn near(actual: f64, expected: f64, bound: f64) {
    assert!(
        (actual - expected).abs() <= bound,
        "{actual} is not within {bound} of {expected}"
    );
}

// ---- fixtures ----

/// A point and `S_u, S_v, S_uu, S_uv, S_vv`.
type Partials = (Point3, [Vector3; 5]);

/// A surface from a closed form of `(u, v, u side, v side)`.
struct Fx {
    u: ParameterRange,
    v: ParameterRange,
    u_breaks: Vec<f64>,
    v_breaks: Vec<f64>,
    f: Box<dyn Fn(f64, f64, Side, Side) -> Partials>,
    /// From this `u` on, the derivatives fail with the error.
    fails_from: Option<(f64, GeometryError)>,
}

impl Fx {
    fn new(
        u: (f64, f64),
        v: (f64, f64),
        f: impl Fn(f64, f64, Side, Side) -> Partials + 'static,
    ) -> Self {
        Self {
            u: range(u.0, u.1),
            v: range(v.0, v.1),
            u_breaks: Vec::new(),
            v_breaks: Vec::new(),
            f: Box::new(f),
            fails_from: None,
        }
    }

    fn failing_from(mut self, u: f64, error: GeometryError) -> Self {
        self.fails_from = Some((u, error));
        self
    }

    fn breaks(mut self, u: &[f64], v: &[f64]) -> Self {
        self.u_breaks = u.to_vec();
        self.v_breaks = v.to_vec();
        self
    }
}

fn check_side(domain: ParameterRange, x: f64, side: Side) -> Result<(), GeometryError> {
    domain.check(x)?;
    let leaves = match side {
        Side::After => x == domain.end(),
        Side::Before => x == domain.start(),
    };
    if leaves {
        Err(GeometryError::SideOutOfDomain { parameter: x, side })
    } else {
        Ok(())
    }
}

impl Surface for Fx {
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<
        std::sync::Arc<dyn rcad_geometry::Surface + Send + Sync>,
        rcad_geometry::GeometryError,
    > {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn u_domain(&self) -> ParameterRange {
        self.u
    }

    fn v_domain(&self) -> ParameterRange {
        self.v
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.u.check(u)?;
        self.v.check(v)?;
        Ok((self.f)(u, v, Side::After, Side::After).0)
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        let side = |x: f64, d: ParameterRange| {
            if x == d.end() {
                Side::Before
            } else {
                Side::After
            }
        };
        self.derivatives_from(u, v, order, side(u, self.u), side(v, self.v))
    }

    fn derivatives_from(
        &self,
        u: f64,
        v: f64,
        order: usize,
        u_side: Side,
        v_side: Side,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        check_side(self.u, u, u_side)?;
        check_side(self.v, v, v_side)?;
        if let Some((from, error)) = self.fails_from
            && u >= from
        {
            return Err(error);
        }
        if order > 2 {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: 2,
            });
        }
        let (point, d) = (self.f)(u, v, u_side, v_side);
        SurfaceDerivatives::from_fn(point, order, |i, j| match (i, j) {
            (1, 0) => d[0],
            (0, 1) => d[1],
            (2, 0) => d[2],
            (1, 1) => d[3],
            (0, 2) => d[4],
            _ => Vector3::ZERO,
        })
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        let d = self.derivatives(u, v, 1)?;
        let cross = d.get(1, 0).unwrap().cross(d.get(0, 1).unwrap());
        cross
            .normalized()
            .map_err(|_| GeometryError::UndefinedNormal { u, v })
    }

    fn u_breaks(&self) -> Vec<f64> {
        self.u_breaks.clone()
    }

    fn v_breaks(&self) -> Vec<f64> {
        self.v_breaks.clone()
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        Err(GeometryError::NonFiniteBoundingBox)
    }
}

fn line(origin: (f64, f64), velocity: (f64, f64), t: (f64, f64)) -> Line2 {
    Line2::new(
        Point2::new(origin.0, origin.1),
        Vector2::new(velocity.0, velocity.1),
        range(t.0, t.1),
    )
    .unwrap()
}

fn scale(r: f64) -> NormalScale {
    NormalScale::new(r, r, r).unwrap()
}

fn side<'a>(
    surface: &'a dyn Surface,
    path: &'a dyn Curve2,
    interior: PathSide,
    scale: NormalScale,
) -> BoundarySide<'a> {
    BoundarySide {
        surface,
        path,
        interior,
        scale,
    }
}

fn flat_scale() -> NormalScale {
    scale(1.0)
}

/// The result, after checking that swapping the sides gives an equal one,
/// bit for bit.
fn run(
    a: &BoundarySide,
    b: &BoundarySide,
    range: ParameterRange,
    n: usize,
    tolerance: Tolerance,
) -> Result<TangentMismatch, GeometryError> {
    let forward = tangent_mismatch(a, b, range, n, tolerance);
    let backward = tangent_mismatch(b, a, range, n, tolerance);
    match (&forward, &backward) {
        (Ok(x), Ok(y)) => {
            assert_eq!(x, y, "the result depends on the order of the sides");
            assert_eq!(x.gap.value.to_bits(), y.gap.value.to_bits());
            assert_eq!(x.gap.parameter.to_bits(), y.gap.parameter.to_bits());
            assert_eq!(
                x.angle.map(|w| (w.value.to_bits(), w.parameter.to_bits())),
                y.angle.map(|w| (w.value.to_bits(), w.parameter.to_bits())),
            );
        }
        (Err(x), Err(y)) => assert_eq!(x, y, "the error depends on the order of the sides"),
        _ => panic!("only one order failed: {forward:?} and {backward:?}"),
    }
    forward
}

fn angle(m: &TangentMismatch) -> f64 {
    m.angle.expect("a normal pair was compared").value
}

// ---- a rigid move and turn of a closed form ----

/// `(u, v, g(u) + k(u) v)`, from `g`, `k` and their derivatives as
/// `(value, slope)`. On the line `v = 0`: the point is `(u, 0, g)`,
/// `S_u = (1, 0, g')`, `S_v = (0, 1, k)`, so `S_u x S_v = (-g', -k, 1)` and
/// the angle to `(0, 0, 1)` is `atan(sqrt(g'^2 + k^2))`.
fn sheet(
    u: (f64, f64),
    v: (f64, f64),
    g: impl Fn(f64) -> (f64, f64) + 'static,
    k: impl Fn(f64) -> (f64, f64) + 'static,
) -> Fx {
    Fx::new(u, v, move |u, v, _, _| {
        let ((gv, gs), (kv, ks)) = (g(u), k(u));
        (
            Point3::new(u, v, gv + kv * v),
            [
                Vector3::new(1.0, 0.0, gs + ks * v),
                Vector3::new(0.0, 1.0, kv),
                Vector3::ZERO,
                Vector3::new(0.0, 0.0, ks),
                Vector3::ZERO,
            ],
        )
    })
}

fn zero(_: f64) -> (f64, f64) {
    (0.0, 0.0)
}

/// The sheet over `v` in `[-1, 0]`: below the line `v = 0`.
fn below(g: impl Fn(f64) -> (f64, f64) + 'static, k: impl Fn(f64) -> (f64, f64) + 'static) -> Fx {
    sheet((0.0, 1.0), (-1.0, 0.0), g, k)
}

/// The flat sheet over `v` in `[0, 1]`: above the line `v = 0`.
fn above() -> Fx {
    sheet((0.0, 1.0), (0.0, 1.0), zero, zero)
}

fn along_u() -> Line2 {
    line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0))
}

/// A pair along the line `v = 0` with a gap and a tilt that vary along it.
fn wavy_pair() -> (Fx, Fx) {
    (
        above(),
        below(
            |u| (0.1 * (5.0 * u).sin() + 0.1 * u, 0.5 * (5.0 * u).cos() + 0.1),
            |u| (0.4 * (3.0 * u).cos(), -1.2 * (3.0 * u).sin()),
        ),
    )
}

// ---- the normal rule: `<=` is undefined ----

/// `(u, g v, 0)`: `S_u = (1, 0, 0)`, `S_v = (0, g, 0)`, so `|S_u x S_v| = g`.
fn strip(g: f64, v: (f64, f64)) -> Fx {
    Fx::new((0.0, 1.0), v, move |u, v, _, _| {
        (
            Point3::new(u, g * v, 0.0),
            [X, Y * g, Vector3::ZERO, Vector3::ZERO, Vector3::ZERO],
        )
    })
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

#[test]
fn a_cross_product_at_the_threshold_is_undefined_and_one_ulp_above_is_not() {
    // With a scale of `(1, 1, 1)` the rule is `g * 1 <= tol * 1 * 1`, so the
    // threshold is `g = tol.linear()` itself.
    let t = tol().linear();
    let path = along_u();
    for (g, defined) in [(next_down(t), false), (t, false), (next_up(t), true)] {
        // The thin sheet above the line, a unit sheet below, and the other
        // way about: either side being undefined is enough.
        let thin = strip(g, (0.0, 1.0));
        let wide = below(zero, zero);
        let (a, b) = (
            side(&thin, &path, Left, flat_scale()),
            side(&wide, &path, Right, flat_scale()),
        );
        let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
        assert_eq!((m.compared, m.skipped) == (5, 0), defined, "{g} on a");
        assert_eq!((m.compared, m.skipped) == (0, 5), !defined, "{g} on a");

        let wide = above();
        let thin = strip(g, (-1.0, 0.0));
        let (a, b) = (
            side(&wide, &path, Left, flat_scale()),
            side(&thin, &path, Right, flat_scale()),
        );
        let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
        assert_eq!((m.compared, m.skipped) == (5, 0), defined, "{g} on b");
        assert_eq!((m.compared, m.skipped) == (0, 5), !defined, "{g} on b");
        // Whether or not the angle was measured, the gap was: the line
        // `v = 0` is common to both.
        assert_eq!(m.gap.value, 0.0);
        assert_eq!(m.angle.is_none(), !defined);
    }
}

#[test]
fn the_threshold_follows_the_scale() {
    // The size `L` of the face scales the left side of the rule: `g * L` is
    // `1e-5` for `g = 1e-5` at `L = 1`, and at `L = 2` the same `g` is over.
    let t = tol().linear();
    let thin = strip(t, (0.0, 1.0));
    let wide = below(zero, zero);
    let path = along_u();
    let m = |size: f64| {
        let a = side(
            &thin,
            &path,
            Left,
            NormalScale::new(size, 1.0, 1.0).unwrap(),
        );
        let b = side(&wide, &path, Right, flat_scale());
        run(&a, &b, range(0.0, 1.0), 3, tol()).unwrap()
    };
    assert_eq!(m(1.0).skipped, 3);
    assert_eq!(m(2.0).skipped, 0);
    assert_eq!(m(0.5).skipped, 3);
}

#[test]
fn a_cross_product_that_overflows_is_undefined_not_an_error() {
    // `S_u = (1e200, 0, 0)` and `S_v = (0, 1e200, 0)`: the cross is `1e400`.
    let huge = Fx::new((0.0, 1.0), (0.0, 1.0), |u, v, _, _| {
        (
            Point3::new(u, v, 0.0),
            [
                X * 1e200,
                Y * 1e200,
                Vector3::ZERO,
                Vector3::ZERO,
                Vector3::ZERO,
            ],
        )
    });
    let flat = below(zero, zero);
    let path = along_u();
    let a = side(&huge, &path, Left, flat_scale());
    let b = side(&flat, &path, Right, flat_scale());
    let m = run(&a, &b, range(0.0, 1.0), 4, tol()).unwrap();
    assert_eq!((m.angle, m.compared, m.skipped), (None, 0, 4));
    assert_eq!(m.gap.value, 0.0);
}

#[test]
fn a_large_tolerance_leaves_the_gap_alone() {
    // The tolerance only decides the normal rule; it is no part of the gap.
    let huge_tolerance = Tolerance::new(1e3, 1e-3).unwrap();
    let (flat, other) = (above(), below(zero, zero));
    let path = along_u();
    let a = side(&flat, &path, Left, flat_scale());
    let b = side(&other, &path, Right, flat_scale());
    // `1 * 1 <= 1e3`: every normal is undefined.
    let m = run(&a, &b, range(0.0, 1.0), 4, huge_tolerance).unwrap();
    assert_eq!((m.angle, m.compared, m.skipped), (None, 0, 4));
    assert_eq!(m.gap.value, 0.0);
}

// ---- the tolerance is not a gap threshold ----

#[test]
fn a_gap_under_at_and_over_the_tolerance_is_measured_and_returned() {
    let t = tol().linear();
    for d in [next_down(t), t, next_up(t), 10.0 * t, 1.0, 1e3] {
        let flat = above();
        let lifted = below(move |_| (d, 0.0), zero);
        let path = along_u();
        let a = side(&flat, &path, Left, flat_scale());
        let b = side(&lifted, &path, Right, flat_scale());
        let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
        // Only z differs, by `d`, so the distance is `sqrt(d^2)`.
        near(m.gap.value, d, 4.0 * EPS * d);
        assert_eq!(m.gap.parameter, 0.0, "a tie goes to the first sample");
        assert_eq!(angle(&m), 0.0);
        // `curvature_mismatch` is strict: it refuses a gap that is not under
        // the tolerance, and this measure does not.
        let curvature = curvature_mismatch(&a, &b, range(0.0, 1.0), 5, tol());
        assert_eq!(curvature.is_err(), d >= t, "{d}: {curvature:?}");
    }
}

#[test]
fn the_tolerance_does_not_change_the_numbers_while_the_normals_are_defined() {
    let (flat, bent) = wavy_pair();
    let path = along_u();
    let a = side(&flat, &path, Left, flat_scale());
    let b = side(&bent, &path, Right, flat_scale());
    let base = run(&a, &b, range(0.0, 1.0), 17, tol()).unwrap();
    for linear in [1e-12, 1e-9, 1e-7, 1e-3] {
        let m = run(
            &a,
            &b,
            range(0.0, 1.0),
            17,
            Tolerance::new(linear, 1e-3).unwrap(),
        )
        .unwrap();
        assert_eq!(m, base, "{linear}");
    }
}

// ---- angles at the ends ----

#[test]
fn identical_normals_give_exactly_zero_and_opposite_ones_exactly_pi() {
    let (top, bottom) = (above(), below(zero, zero));
    let path = along_u();
    // Different sides of the line: the normals are compared as they are.
    let a = side(&top, &path, Left, flat_scale());
    let b = side(&bottom, &path, Right, flat_scale());
    let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    assert_eq!(m.angle.unwrap().value, 0.0);
    // The same side of the line on both: the second normal is turned round
    // by the orientation rule, so a sheet folded back on itself is a fold of
    // exactly pi, not a smooth join. Rejected: turning it round only when
    // the dot product is negative, which would call the fold smooth.
    let b = side(&top, &path, Left, flat_scale());
    let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    assert_eq!(m.angle.unwrap().value, PI);
    assert_eq!(m.gap.value, 0.0);
}

#[test]
fn the_angle_is_accurate_near_zero_and_near_pi() {
    // The sheet `z = k v` has `S_u x S_v = (0, -k, 1)`; against the flat
    // sheet its angle is `atan(k)`: 1e-9 - 3.3e-28 and 1e-12 - 3.3e-37, both
    // equal to `k` as an f64. `acos` of the dot product would be off by
    // about 1e-8 at 1e-12. Turned round, the angle is `pi - atan(k)`,
    // 3.141592652589793 and 3.141592653588793 as f64 (Python: `math.pi - k`).
    // Near pi two ulps (`4 EPSILON`) are allowed, since maths libraries differ in the
    // last bit of an `atan2` there.
    for (k, near_pi) in [(1e-9, 3.141592652589793), (1e-12, 3.141592653588793)] {
        let flat = above();
        let tilted = below(zero, move |_| (k, 0.0));
        let path = along_u();
        let a = side(&flat, &path, Left, flat_scale());
        let b = side(&tilted, &path, Right, flat_scale());
        let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
        near(angle(&m), k, 4e-16);
        // The same side on both: the angle is measured from the opposite.
        let b = side(&tilted, &path, Left, flat_scale());
        let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
        near(angle(&m), near_pi, 4.0 * EPS);
    }
}

// ---- the number of samples ----

#[test]
fn fewer_than_two_samples_count_as_two() {
    let (flat, bent) = wavy_pair();
    let path = along_u();
    let a = side(&flat, &path, Left, flat_scale());
    let b = side(&bent, &path, Right, flat_scale());
    let two = run(&a, &b, range(0.0, 1.0), 2, tol()).unwrap();
    assert_eq!(two.compared + two.skipped, 2);
    for n in [0, 1] {
        assert_eq!(
            run(&a, &b, range(0.0, 1.0), n, tol()).unwrap(),
            two,
            "n = {n}"
        );
    }
    let three = run(&a, &b, range(0.0, 1.0), 3, tol()).unwrap();
    assert_eq!(three.compared + three.skipped, 3);
    // The ends are samples: parameters 0 and 1 are reachable at n = 2.
    assert!(two.gap.parameter == 0.0 || two.gap.parameter == 1.0);
}

// ---- one-sided columns at a break ----

#[test]
fn a_path_along_a_break_takes_the_normal_from_the_interior_side() {
    // A surface with a break along `v = 0`: from above, `S_v = (0, 1, 0.5)`,
    // from below `(0, 1, 0.25)`; the points agree. The normal of
    // `(1, 0, 0) x (0, 1, k)` is `(0, -k, 1)` up to length, `atan(k)` from z:
    // 0.46364760900080615 and 0.24497866312686414 (Python: `math.atan`).
    let stepped = Fx::new((0.0, 1.0), (-1.0, 1.0), |u, v, _, vs| {
        let k = if vs == Side::After { 0.5 } else { 0.25 };
        (
            Point3::new(u, v, 0.0),
            [
                X,
                Vector3::new(0.0, 1.0, k),
                Vector3::ZERO,
                Vector3::ZERO,
                Vector3::ZERO,
            ],
        )
    })
    .breaks(&[], &[0.0]);
    let path = along_u();
    let (top, bottom) = (above(), below(zero, zero));
    let a = side(&stepped, &path, Left, flat_scale());
    let b = side(&bottom, &path, Right, flat_scale());
    let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    near(angle(&m), 0.46364760900080615, 4e-16);
    let a = side(&stepped, &path, Right, flat_scale());
    let b = side(&top, &path, Left, flat_scale());
    let m = run(&a, &b, range(0.0, 1.0), 5, tol()).unwrap();
    near(angle(&m), 0.24497866312686414, 4e-16);
}

// ---- errors, first wins ----

#[test]
fn the_start_is_checked_against_a_then_b_and_then_the_end() {
    let (top, bottom) = (above(), below(zero, zero));
    let wide = |a: (f64, f64), b: (f64, f64)| {
        let (pa, pb) = (
            line((0.0, 0.0), (1.0, 0.0), a),
            line((0.0, 0.0), (1.0, 0.0), b),
        );
        let sa = side(&top, &pa, Left, flat_scale());
        let sb = side(&bottom, &pb, Right, flat_scale());
        tangent_mismatch(&sa, &sb, range(0.0, 1.0), 5, tol()).map(|_| ())
    };
    let out = |parameter: f64, a: (f64, f64)| GeometryError::ParameterOutOfDomain {
        parameter,
        domain: range(a.0, a.1),
    };
    // Both domains start after 0: a's error is the one returned.
    assert_eq!(wide((0.25, 1.0), (0.5, 1.0)), Err(out(0.0, (0.25, 1.0))));
    // Only b's does.
    assert_eq!(wide((0.0, 1.0), (0.5, 1.0)), Err(out(0.0, (0.5, 1.0))));
    // The start is checked before the end: both ends are out for a.
    assert_eq!(wide((0.25, 0.5), (0.0, 1.0)), Err(out(0.0, (0.25, 0.5))));
    // Starts are fine; the end is out of a's domain, then of b's.
    assert_eq!(wide((0.0, 0.5), (0.0, 0.75)), Err(out(1.0, (0.0, 0.5))));
    assert_eq!(wide((0.0, 1.0), (0.0, 0.75)), Err(out(1.0, (0.0, 0.75))));
    // Ends of both domains exactly at the range succeed.
    assert_eq!(wide((0.0, 1.0), (0.0, 1.0)), Ok(()));
    // And one ulp out does not.
    let (past, before) = (next_up(1.0), -1e-300);
    let (pa, pb) = (along_u(), along_u());
    let sa = side(&top, &pa, Left, flat_scale());
    let sb = side(&bottom, &pb, Right, flat_scale());
    assert_eq!(
        tangent_mismatch(&sa, &sb, range(0.0, past), 5, tol()).map(|_| ()),
        Err(out(past, (0.0, 1.0)))
    );
    assert_eq!(
        tangent_mismatch(&sa, &sb, range(before, 1.0), 5, tol()).map(|_| ()),
        Err(out(before, (0.0, 1.0)))
    );
}

#[test]
fn a_surface_error_passes_through_a_before_b_and_earlier_samples_before_later() {
    let (ea, eb) = (
        GeometryError::NonFinitePoint,
        GeometryError::NonFiniteBoundingBox,
    );
    let plain = |from: Option<(f64, GeometryError)>| {
        let s = sheet((0.0, 1.0), (0.0, 1.0), zero, zero);
        match from {
            Some((u, e)) => s.failing_from(u, e),
            None => s,
        }
    };
    let low = |from: Option<(f64, GeometryError)>| {
        let s = sheet((0.0, 1.0), (-1.0, 0.0), zero, zero);
        match from {
            Some((u, e)) => s.failing_from(u, e),
            None => s,
        }
    };
    let path = along_u();
    let call = |a: &Fx, b: &Fx| {
        let (sa, sb) = (
            side(a, &path, Left, flat_scale()),
            side(b, &path, Right, flat_scale()),
        );
        tangent_mismatch(&sa, &sb, range(0.0, 1.0), 5, tol()).map(|_| ())
    };
    // Samples are at 0, 0.25, 0.5, 0.75, 1.
    // a alone, b alone.
    assert_eq!(call(&plain(Some((0.5, ea))), &low(None)), Err(ea));
    assert_eq!(call(&plain(None), &low(Some((0.5, eb)))), Err(eb));
    // Both fail at the same sample: a's, since a is evaluated first.
    assert_eq!(
        call(&plain(Some((0.5, ea))), &low(Some((0.5, eb)))),
        Err(ea)
    );
    // b fails at 0.25, a only at 0.75: the earlier sample wins.
    assert_eq!(
        call(&plain(Some((0.75, ea))), &low(Some((0.25, eb)))),
        Err(eb)
    );
    assert_eq!(
        call(&plain(Some((0.25, ea))), &low(Some((0.75, eb)))),
        Err(ea)
    );
}

#[test]
fn a_gap_that_is_not_finite_is_overflow_after_the_sample_is_evaluated() {
    let eb = GeometryError::NonFiniteBoundingBox;
    // From u = 0.25 on, a is at z = 1.7e308 and b at z = -1.7e308: the
    // distance is 3.4e308, which is not finite.
    let far_off = |z: f64, from: f64| {
        Fx::new((0.0, 1.0), (-1.0, 1.0), move |u, v, _, _| {
            let lift = if u >= from { z } else { 0.0 };
            (
                Point3::new(u, v, lift),
                [X, Y, Vector3::ZERO, Vector3::ZERO, Vector3::ZERO],
            )
        })
    };
    let path = along_u();
    let (hi, lo) = (far_off(1.7e308, 0.25), far_off(-1.7e308, 0.25));
    let (a, b) = (
        side(&hi, &path, Left, flat_scale()),
        side(&lo, &path, Right, flat_scale()),
    );
    assert_eq!(
        tangent_mismatch(&a, &b, range(0.0, 1.0), 5, tol()).map(|_| ()),
        Err(GeometryError::Overflow)
    );
    assert_eq!(
        tangent_mismatch(&b, &a, range(0.0, 1.0), 5, tol()).map(|_| ()),
        Err(GeometryError::Overflow)
    );
    // At the same sample b's own error comes before the overflow ...
    let lo_fails = far_off(-1.7e308, 0.25).failing_from(0.25, eb);
    let b = side(&lo_fails, &path, Right, flat_scale());
    assert_eq!(
        tangent_mismatch(&a, &b, range(0.0, 1.0), 5, tol()).map(|_| ()),
        Err(eb)
    );
    // ... and a later error of b comes after an earlier overflow.
    let lo_late = far_off(-1.7e308, 0.25).failing_from(0.75, eb);
    let b = side(&lo_late, &path, Right, flat_scale());
    assert_eq!(
        tangent_mismatch(&a, &b, range(0.0, 1.0), 5, tol()).map(|_| ()),
        Err(GeometryError::Overflow)
    );
}
