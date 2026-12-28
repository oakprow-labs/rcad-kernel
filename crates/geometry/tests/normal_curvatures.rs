//! Behavioural tests for `NormalCurvatures`. Every expected value is worked
//! out by hand in the comment beside it.

use numeric::Tolerance;
use rcad_geometry::{
    Cylinder, Frame, GeometryError, NormalCurvatures, ParameterRange, Plane, Point3, Surface,
    SurfaceDerivatives, Vector2, Vector3,
};
use std::f64::consts::FRAC_PI_2 as H;

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn frame() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap()
}

fn near(actual: f64, expected: f64, bound: f64) {
    assert!(
        (actual - expected).abs() <= bound,
        "{actual} is not within {bound} of {expected}"
    );
}

/// A surface's point and partials from a function of `(i, j)`.
fn partials(order: usize, f: impl FnMut(usize, usize) -> Vector3) -> SurfaceDerivatives {
    SurfaceDerivatives::from_fn(Point3::new(0.0, 0.0, 0.0), order, f).unwrap()
}

/// `r (cos u cos v, sin u cos v, sin v)`, whose normal `S_u x S_v` points
/// outwards. Differentiating by hand:
/// `S_u = r (-sin u cos v, cos u cos v, 0)`,
/// `S_v = r (-cos u sin v, -sin u sin v, cos v)`,
/// `S_uu = r (-cos u cos v, -sin u cos v, 0)`,
/// `S_uv = r (sin u sin v, -cos u sin v, 0)`,
/// `S_vv = r (-cos u cos v, -sin u cos v, -sin v)`.
fn sphere(r: f64, u: f64, v: f64) -> SurfaceDerivatives {
    let (su, cu, sv, cv) = (u.sin(), u.cos(), v.sin(), v.cos());
    partials(2, |i, j| match (i, j) {
        (1, 0) => Vector3::new(-su * cv, cu * cv, 0.0) * r,
        (0, 1) => Vector3::new(-cu * sv, -su * sv, cv) * r,
        (2, 0) => Vector3::new(-cu * cv, -su * cv, 0.0) * r,
        (1, 1) => Vector3::new(su * sv, -cu * sv, 0.0) * r,
        _ => Vector3::new(-cu * cv, -su * cv, -sv) * r,
    })
}

/// The graph `(x, y, a x^2/2 + k x y + b y^2/2)` at `(x, y)`, with `S_x`,
/// `S_y` in the first two slots. `swap` gives `S(v, u)`, the same surface with
/// the normal reversed.
fn graph(a: f64, k: f64, b: f64, x: f64, y: f64, swap: bool) -> SurfaceDerivatives {
    let sx = Vector3::new(1.0, 0.0, a * x + k * y);
    let sy = Vector3::new(0.0, 1.0, k * x + b * y);
    let (sxx, sxy, syy) = (
        Vector3::new(0.0, 0.0, a),
        Vector3::new(0.0, 0.0, k),
        Vector3::new(0.0, 0.0, b),
    );
    partials(2, |i, j| match (swap, i, j) {
        (false, 1, 0) | (true, 0, 1) => sx,
        (false, 0, 1) | (true, 1, 0) => sy,
        (false, 2, 0) | (true, 0, 2) => sxx,
        (_, 1, 1) => sxy,
        _ => syy,
    })
}

// ---- 1. sphere ----

#[test]
fn a_sphere_curves_by_minus_one_over_r_in_every_direction() {
    let r = 2.0;
    let mut count = 0;
    for i in 0..40 {
        for j in 0..40 {
            let u = -3.0 + 6.0 * i as f64 / 39.0;
            let v = -1.5 + 3.0 * j as f64 / 39.0;
            let angle = (i * 40 + j) as f64 * 0.37;
            let direction = Vector2::new(angle.cos(), angle.sin());
            let n = NormalCurvatures::new(&sphere(r, u, v), direction).unwrap();
            near(n.along, -1.0 / r, 1e-13 / r);
            near(n.across, -1.0 / r, 1e-13 / r);
            near(n.twist, 0.0, 1e-13 / r);
            count += 1;
        }
    }
    assert_eq!(count, 1600);
}

// ---- 2. cylinder ----

#[test]
fn a_cylinder_follows_eulers_formula() {
    let r = 2.0;
    let c = Cylinder::new(
        frame(),
        r,
        range(-3.0, 3.0),
        range(-1.0, 1.0),
        Tolerance::default(),
    )
    .unwrap();
    let d = c.derivatives(0.7, 0.2, 2).unwrap();
    for alpha in [0.0, 0.3, 0.7, 1.0, H, 2.0, 2.5, 3.0] {
        // A step of `cos a / r` in `u` is `cos a` mm round the section.
        let n = NormalCurvatures::new(&d, Vector2::new(alpha.cos() / r, alpha.sin())).unwrap();
        let (s, k) = (alpha.sin(), alpha.cos());
        near(n.along, -k * k / r, 1e-13 / r);
        near(n.across, -s * s / r, 1e-13 / r);
        near(n.twist, s * k / r, 1e-13 / r);
    }
}

// ---- 3. plane ----

#[test]
fn a_plane_has_no_curvature() {
    let p = Plane::new(
        frame(),
        range(-1.0, 1.0),
        range(-1.0, 1.0),
        Tolerance::default(),
    )
    .unwrap();
    let d = p.derivatives(0.2, 0.3, 2).unwrap();
    for angle in [0.0, 0.4, H, 2.0] {
        let n = NormalCurvatures::new(&d, Vector2::new(angle.cos(), angle.sin())).unwrap();
        assert_eq!((n.along, n.twist, n.across), (0.0, 0.0, 0.0));
    }
}

// ---- 4. saddle ----

#[test]
fn a_saddle_has_pure_twist_at_the_origin() {
    // `S = (x, y, 3xy)`: `S_xy = (0, 0, 3)`, the rest of order 2 is zero, and
    // the normal is `z` at the origin, so `II(t, w) = 3` along `x`.
    let d = graph(0.0, 3.0, 0.0, 0.0, 0.0, false);
    let n = NormalCurvatures::new(&d, Vector2::new(1.0, 0.0)).unwrap();
    assert_eq!((n.along, n.twist, n.across), (0.0, 3.0, 0.0));
}

#[test]
fn a_saddle_twist_away_from_the_origin() {
    // At `(x, 0)`: `S_x = (1, 0, 0)`, `S_y = (0, 1, 3x)`, so `E = 1`, `F = 0`,
    // `G = 1 + 9x^2`. The normal is `(0, -3x, 1) / sqrt(G)`, `M = 3 / G`
    // after the unit partials, and the direction `x` is `a`, with
    // `w = b`. So twist is `3 / (1 + 9x^2)` and the others are zero.
    for x in [0.0, 0.5, -1.5, 40.0] {
        let d = graph(0.0, 3.0, 0.0, x, 0.0, false);
        let n = NormalCurvatures::new(&d, Vector2::new(1.0, 0.0)).unwrap();
        near(n.twist, 3.0 / (1.0 + 9.0 * x * x), 1e-13 * 3.0);
        near(n.along, 0.0, 1e-13);
        near(n.across, 0.0, 1e-13);
    }
}

// ---- 5. reversal ----

#[test]
fn the_swapped_graph_is_the_reverse_of_the_plain_one() {
    let (a, k, b, x, y) = (0.7, 3.0, -0.4, 0.2, -0.3);
    let angle = 0.5_f64;
    let plain = NormalCurvatures::new(
        &graph(a, k, b, x, y, false),
        Vector2::new(angle.cos(), angle.sin()),
    )
    .unwrap();
    // The same model direction has its parameters in the other order.
    let swapped = NormalCurvatures::new(
        &graph(a, k, b, x, y, true),
        Vector2::new(angle.sin(), angle.cos()),
    )
    .unwrap();
    let reversed = plain.reversed();
    assert!(plain.twist.abs() > 0.1 && plain.along.abs() > 0.1 && plain.across.abs() > 0.1);
    near(swapped.along, reversed.along, 1e-13);
    near(swapped.twist, reversed.twist, 1e-13);
    near(swapped.across, reversed.across, 1e-13);
    // The twist keeps its sign: `w` turns round with the normal.
    assert_eq!(reversed.twist, plain.twist);
    assert_eq!(reversed.along, -plain.along);
    assert_eq!(reversed.across, -plain.across);
    assert_eq!(reversed.reversed(), plain);
}

// ---- 6. largest_difference ----

fn nc(along: f64, twist: f64, across: f64) -> NormalCurvatures {
    NormalCurvatures {
        along,
        twist,
        across,
    }
}

#[test]
fn largest_difference_hand_cases() {
    // |P/2 + R/2| + hypot(P/2 - R/2, Q) for each.
    let zero = nc(0.0, 0.0, 0.0);
    assert_eq!(nc(1.0, 0.0, 0.0).largest_difference(zero), 1.0); // 1/2 + 1/2
    assert_eq!(nc(0.0, 1.0, 0.0).largest_difference(zero), 1.0); // 0 + 1
    assert_eq!(nc(1.0, 0.0, -1.0).largest_difference(zero), 1.0); // 0 + 1
    assert_eq!(nc(3.0, 4.0, -3.0).largest_difference(zero), 5.0); // 0 + hypot(3, 4)
    assert_eq!(
        nc(2.0, -3.0, 5.0).largest_difference(nc(2.0, -3.0, 5.0)),
        0.0
    );
}

#[test]
fn largest_difference_is_symmetric_and_overflow_is_infinite() {
    let (p, q) = (nc(1.0, -2.0, 0.5), nc(-3.0, 0.25, 7.0));
    assert_eq!(p.largest_difference(q), q.largest_difference(p));
    assert!(p.largest_difference(q) >= 0.0);
    let big = nc(1e308, 0.0, 0.0);
    let small = nc(-1e308, 0.0, 0.0);
    assert_eq!(big.largest_difference(small), f64::INFINITY);
    assert_eq!(small.largest_difference(big), f64::INFINITY);
}

#[test]
fn largest_difference_is_the_largest_over_directions() {
    let mut state = 0x9E37_79B9_7F4A_7C15_u64;
    let mut next = || {
        // xorshift64*, mapped to [-10, 10).
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        let bits = state.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11;
        bits as f64 / (1u64 << 53) as f64 * 20.0 - 10.0
    };
    for _ in 0..1000 {
        let p = nc(next(), next(), next());
        let q = nc(next(), next(), next());
        let (dp, dq, dr) = (p.along - q.along, p.twist - q.twist, p.across - q.across);
        let mut best = 0.0_f64;
        for i in 0..3600 {
            let theta = std::f64::consts::PI * i as f64 / 3600.0;
            let value = dp * theta.cos().powi(2)
                + 2.0 * dq * theta.sin() * theta.cos()
                + dr * theta.sin().powi(2);
            best = best.max(value.abs());
        }
        let found = p.largest_difference(q);
        assert!(found >= best - 1e-13, "{found} < {best}");
        assert!(found <= best * (1.0 + 1e-6), "{found} > {best}");
    }
}

// ---- 7. parameter speed ----

#[test]
fn the_result_does_not_depend_on_how_fast_the_parameters_run() {
    let (u, v) = (0.9, 0.4);
    let base = sphere(1.5, u, v);
    let direction = (0.6_f64, 0.8_f64);
    let expected = NormalCurvatures::new(&base, Vector2::new(direction.0, direction.1)).unwrap();
    for (fu, fv) in [
        (2.0_f64.powi(400), 1.0),
        (2.0_f64.powi(-400), 1.0),
        (1.0, 2.0_f64.powi(400)),
        (2.0_f64.powi(-400), 2.0_f64.powi(400)),
    ] {
        // `S'(u', v') = S(fu u', fv v')`.
        let scaled = partials(2, |i, j| {
            let p = base.get(i, j).unwrap();
            p * (fu.powi(i as i32) * fv.powi(j as i32))
        });
        let n = NormalCurvatures::new(&scaled, Vector2::new(direction.0 / fu, direction.1 / fv))
            .unwrap();
        near(n.along, expected.along, 1e-13);
        near(n.twist, expected.twist, 1e-13);
        near(n.across, expected.across, 1e-13);
    }
}

// ---- 8. near a pole ----

#[test]
fn it_stays_accurate_next_to_a_pole() {
    for eps in [1e-2, 1e-5, 1e-7] {
        let d = sphere(1.0, 0.4, H - eps);
        for direction in [
            Vector2::new(1.0, 0.0),
            Vector2::new(1.0, 1.0),
            Vector2::new(0.0, 1.0),
        ] {
            let n = NormalCurvatures::new(&d, direction).unwrap();
            near(n.along, -1.0, 1e-12);
            near(n.across, -1.0, 1e-12);
            near(n.twist, 0.0, 1e-12);
        }
    }
}

// ---- 9. errors ----

fn flat(su: Vector3, sv: Vector3, suu: Vector3) -> SurfaceDerivatives {
    partials(2, |i, j| match (i, j) {
        (1, 0) => su,
        (0, 1) => sv,
        (2, 0) => suu,
        _ => Vector3::ZERO,
    })
}

const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);
const Y: Vector3 = Vector3::new(0.0, 1.0, 0.0);

#[test]
fn too_low_an_order_is_reported_first() {
    for order in [0, 1] {
        let d = partials(order, |_, _| X);
        let error = NormalCurvatures::new(&d, Vector2::ZERO).unwrap_err();
        assert_eq!(
            error,
            GeometryError::UnsupportedDerivativeOrder {
                requested: 2,
                max: order
            }
        );
    }
}

#[test]
fn a_direction_without_a_direction_is_refused() {
    // Checked before the axes: these partials are parallel too.
    let d = flat(X, X, X);
    for direction in [
        Vector2::ZERO,
        Vector2::new(f64::NAN, 1.0),
        Vector2::new(1.0, f64::INFINITY),
        Vector2::new(f64::NEG_INFINITY, 0.0),
    ] {
        assert_eq!(
            NormalCurvatures::new(&d, direction).unwrap_err(),
            GeometryError::InvalidDirection
        );
    }
}

#[test]
fn axes_that_do_not_span_a_plane_are_refused() {
    let go = |su, sv| NormalCurvatures::new(&flat(su, sv, X), Vector2::new(1.0, 0.0));
    assert_eq!(
        go(Vector3::ZERO, Y).unwrap_err(),
        GeometryError::ParallelAxes
    );
    assert_eq!(
        go(X, Vector3::ZERO).unwrap_err(),
        GeometryError::ParallelAxes
    );
    assert_eq!(go(X, X * 2.0).unwrap_err(), GeometryError::ParallelAxes);
    assert_eq!(go(X, X * -2.0).unwrap_err(), GeometryError::ParallelAxes);
    assert_eq!(
        go(Vector3::new(f64::NAN, 0.0, 0.0), Y).unwrap_err(),
        GeometryError::ParallelAxes
    );
    assert_eq!(
        go(X, Vector3::new(0.0, f64::INFINITY, 0.0)).unwrap_err(),
        GeometryError::ParallelAxes
    );
}

#[test]
fn nearly_parallel_axes_give_a_number_or_overflow_never_nan() {
    let d = flat(X, Vector3::new(2.0, f64::MIN_POSITIVE, 0.0), X);
    match NormalCurvatures::new(&d, Vector2::new(1.0, 0.3)) {
        Ok(n) => assert!(n.along.is_finite() && n.twist.is_finite() && n.across.is_finite()),
        Err(error) => assert_eq!(error, GeometryError::Overflow),
    }
}

#[test]
fn a_curvature_too_large_for_an_f64_is_overflow() {
    // `S_uu . n / |S_u| / |S_u| = 1e300 / 1e-10 / 1e-10`.
    let d = flat(
        Vector3::new(1e-10, 0.0, 0.0),
        Y,
        Vector3::new(0.0, 0.0, 1e300),
    );
    assert_eq!(
        NormalCurvatures::new(&d, Vector2::new(1.0, 0.0)).unwrap_err(),
        GeometryError::Overflow
    );
}

#[test]
fn the_partials_of_order_two_that_are_not_finite_are_overflow() {
    let d = flat(X, Y, Vector3::new(f64::NAN, 0.0, 1.0));
    assert_eq!(
        NormalCurvatures::new(&d, Vector2::new(1.0, 0.0)).unwrap_err(),
        GeometryError::Overflow
    );
}
