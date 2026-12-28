//! Behavioural tests for `pcurve_error_bound`: a bound on how far
//! `S(p(t))` strays from `C(t)` over the whole domain.
//!
//! Oracles:
//!
//! - the plan's: an oblique ellipse cut from a cylinder. The plane through the
//!   axis's foot at tilt `theta` cuts the cylinder `x^2 + y^2 = r^2` in
//!   `(r cos t, r sin t, v0 + r tan(theta) cos t)`, an ellipse of x radius
//!   `r / cos(theta)` and y radius `r` whose parameter is the cylinder's
//!   angle. Its exact p-curve is `(t, v0 + A cos t)`, `A = r tan(theta)`. The
//!   true error of any p-curve is found by dense sampling (10^5 points) against
//!   the cylinder's closed form, which shares no code with the library;
//! - the chain rule worked out on truncated power series, which shares nothing
//!   with the library's formula for the fourth derivative;
//! - closed forms for the exact cases: a constant-v circle on a cylinder has
//!   the fourth derivative bounds `S40 = r` and `C4 = r`, so the bound of an
//!   exact p-curve is `(M4 / 64) h^4` with `M4 = 2 r`, worked by hand below.
//!
//! The thresholds, the parameters and the errors are in `pcurve_boundaries.rs`,
//! and what rounding does far from the origin in `pcurve_rounding.rs`.

use crate::support::Random;
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Plane, Point2, Point3, Side,
    Surface, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsSurface};
use rcad_fit::{
    ApproximationLimits, EndCondition, FitTolerance, approximate_curve_2d, pcurve_error_bound,
};
use std::f64::consts::TAU;

// ---- helpers ----

fn tol() -> Tolerance {
    // Fine enough that the radii of 1e-2 used for scaling are accepted.
    Tolerance::new(1e-9, 1e-11).unwrap()
}

fn frame(origin: [f64; 3], z: [f64; 3], x_hint: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x_hint[0], x_hint[1], x_hint[2]),
        tol(),
    )
    .unwrap()
}

fn identity() -> Frame {
    frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}

/// `S(u, v) = (r cos u, r sin u, v)`, a full turn, `v` in `[-60 k, 60 k]`.
fn cylinder(r: f64, k: f64) -> Cylinder {
    Cylinder::new(
        identity(),
        r,
        ParameterRange::FULL_TURN,
        range(-60.0 * k, 60.0 * k),
        tol(),
    )
    .unwrap()
}

/// The cylinder's closed form, for the oracle.
fn cylinder_point(r: f64, u: f64, v: f64) -> [f64; 3] {
    [r * u.cos(), r * u.sin(), v]
}

/// The ellipse cut at tilt `theta` (radians) from a cylinder of radius `r`
/// whose axis is z, over `[a, b]`: `(r cos t, r sin t, r tan(theta) cos t)`.
fn oblique(theta: f64, r: f64, a: f64, b: f64) -> Ellipse {
    let (s, c) = theta.sin_cos();
    // x axis along (cos, 0, sin), y axis (0, 1, 0), so z is (-sin, 0, cos).
    Ellipse::new(
        frame([0.0; 3], [-s, 0.0, c], [c, 0.0, s]),
        r / c,
        r,
        range(a, b),
        tol(),
    )
    .unwrap()
}

/// The `n + 1` parameters `a + (b - a) i / n`, the last exactly `b`.
fn uniform(a: f64, b: f64, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            if i == n {
                b
            } else {
                a + (b - a) * (i as f64 / n as f64)
            }
        })
        .collect()
}

fn pt2(p: &[[f64; 2]]) -> Vec<Point2> {
    p.iter().map(|&[u, v]| Point2::new(u, v)).collect()
}

fn pcurve(degree: usize, knots: &[f64], p: &[[f64; 2]], w: &[f64]) -> NurbsCurve2 {
    NurbsCurve2::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        pt2(p),
        w.to_vec(),
    )
    .unwrap()
}

/// A cubic through data `(t, map(t))`, ends fixed, within `fit_tolerance` of
/// the `n + 1` uniform samples: the kind of p-curve a fit makes.
fn fitted(
    map: impl Fn(f64) -> Point2,
    a: f64,
    b: f64,
    n: usize,
    fit_tolerance: f64,
) -> NurbsCurve2 {
    let t = uniform(a, b, n);
    let uv: Vec<Point2> = t.iter().map(|&x| map(x)).collect();
    approximate_curve_2d(
        3,
        &t,
        &uv,
        EndCondition::Fixed {
            position: uv[0],
            derivatives: &[],
        },
        EndCondition::Fixed {
            position: uv[n],
            derivatives: &[],
        },
        ApproximationLimits {
            tolerance: FitTolerance::new(fit_tolerance).unwrap(),
            max_interior_knots: 120,
        },
    )
    .unwrap()
    .curve
}

fn dist(p: [f64; 3], q: Point3) -> f64 {
    ((p[0] - q.x).powi(2) + (p[1] - q.y).powi(2) + (p[2] - q.z).powi(2)).sqrt()
}

/// The largest `|S(p(t)) - C(t)|` over `n + 1` uniform samples, with `S` in
/// closed form.
fn true_error(
    curve: &dyn Curve,
    pc: &NurbsCurve2,
    surface: impl Fn(f64, f64) -> [f64; 3],
    n: usize,
) -> f64 {
    let d = curve.domain();
    uniform(d.start(), d.end(), n)
        .into_iter()
        .map(|t| {
            let uv = pc.point_at(t).unwrap();
            dist(surface(uv.u, uv.v), curve.evaluate(t).unwrap())
        })
        .fold(0.0, f64::max)
}

fn exact_circle_on_cylinder(a: f64, b: f64) -> (Circle, Cylinder, NurbsCurve2) {
    // The circle of radius 10 at height 0.25, and the line `(t, 0.25)` in
    // the cylinder's parameters.
    let circle = Circle::new(
        frame([0.0, 0.0, 0.25], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        10.0,
        range(a, b),
        tol(),
    )
    .unwrap();
    let line = pcurve(1, &[a, a, b, b], &[[a, 0.25], [b, 0.25]], &[1.0, 1.0]);
    (circle, cylinder(10.0, 1.0), line)
}

// ---- the plan's oracle: an oblique ellipse on a cylinder ----

#[test]
fn the_bound_covers_the_true_error_of_a_fit_to_an_oblique_ellipse() {
    for degrees in [30.0_f64, 45.0, 60.0] {
        let theta = degrees.to_radians();
        let r = 10.0;
        let amplitude = r * theta.tan();
        let ellipse = oblique(theta, r, 0.0, TAU);
        let cyl = cylinder(r, 1.0);
        let map = |t: f64| Point2::new(t, amplitude * t.cos());
        // 1e-4 off at the data, so the true error is a few 1e-5 up to 1e-4.
        let p = fitted(map, 0.0, TAU, 200, 1e-4);
        let parameters = uniform(0.0, TAU, 4000);
        let bound = pcurve_error_bound(&ellipse, &cyl, &p, &parameters).unwrap();
        let dense = true_error(&ellipse, &p, |u, v| cylinder_point(r, u, v), 100_000);
        assert!(
            dense > 1e-7,
            "{degrees}: the fit is not off, so nothing is tested"
        );
        assert!(
            dense <= bound,
            "{degrees} degrees: true error {dense} over the bound {bound}"
        );
        // And the bound is not below the error at the samples it was given.
        let sampled = parameters
            .iter()
            .map(|&t| {
                let uv = p.point_at(t).unwrap();
                dist(cylinder_point(r, uv.u, uv.v), ellipse.evaluate(t).unwrap())
            })
            .fold(0.0, f64::max);
        assert!(
            sampled <= bound,
            "{degrees}: sampled {sampled} over {bound}"
        );
    }
}

#[test]
fn the_bound_covers_the_true_error_of_a_crude_p_curve() {
    // A quadratic Bezier `v(t)` through the ends of cos on [0.5, 2.5] with the
    // middle control at zero: half a millimetre off in the middle. The data
    // are exact at u (control points 0.5, 1.5, 2.5 give u = t).
    let (r, theta) = (10.0, 45.0_f64.to_radians());
    let a = r * theta.tan();
    let ellipse = oblique(theta, r, 0.5, 2.5);
    let p = pcurve(
        2,
        &[0.5, 0.5, 0.5, 2.5, 2.5, 2.5],
        &[
            [0.5, a * 0.5_f64.cos()],
            [1.5, 0.0],
            [2.5, a * 2.5_f64.cos()],
        ],
        &[1.0; 3],
    );
    let dense = true_error(&ellipse, &p, |u, v| cylinder_point(r, u, v), 100_000);
    assert!(dense > 0.3, "the crude curve is not crude: {dense}");
    for n in [8, 64, 1000] {
        let bound =
            pcurve_error_bound(&ellipse, &cylinder(r, 1.0), &p, &uniform(0.5, 2.5, n)).unwrap();
        assert!(
            dense <= bound,
            "{n} samples: true error {dense} over bound {bound}"
        );
    }
}

#[test]
fn no_parameters_at_all_still_bounds_the_whole_domain() {
    // Only the ends (and the p-curve's knots, none here) are samples.
    let (r, theta) = (10.0, 45.0_f64.to_radians());
    let a = r * theta.tan();
    let ellipse = oblique(theta, r, 0.5, 2.5);
    let p = pcurve(
        2,
        &[0.5, 0.5, 0.5, 2.5, 2.5, 2.5],
        &[
            [0.5, a * 0.5_f64.cos()],
            [1.5, 0.0],
            [2.5, a * 2.5_f64.cos()],
        ],
        &[1.0; 3],
    );
    let dense = true_error(&ellipse, &p, |u, v| cylinder_point(r, u, v), 100_000);
    let bound = pcurve_error_bound(&ellipse, &cylinder(r, 1.0), &p, &[]).unwrap();
    assert!(dense <= bound, "{dense} over {bound}");
}

#[test]
fn more_samples_of_the_same_p_curve_tighten_the_bound_towards_the_true_error() {
    let (r, theta) = (10.0, 45.0_f64.to_radians());
    let a = r * theta.tan();
    let ellipse = oblique(theta, r, 0.0, TAU);
    let p = fitted(|t| Point2::new(t, a * t.cos()), 0.0, TAU, 200, 1e-4);
    let cyl = cylinder(r, 1.0);
    let coarse = pcurve_error_bound(&ellipse, &cyl, &p, &uniform(0.0, TAU, 200)).unwrap();
    let fine = pcurve_error_bound(&ellipse, &cyl, &p, &uniform(0.0, TAU, 20_000)).unwrap();
    let dense = true_error(&ellipse, &p, |u, v| cylinder_point(r, u, v), 100_000);
    assert!(
        dense <= fine && fine < coarse,
        "{dense} <= {fine} < {coarse}"
    );
    // Close samples leave almost nothing between them.
    assert!(fine <= 1.001 * dense, "{fine} against {dense}");
}

// ---- exact p-curves: the h^4 term ----

#[test]
fn an_exact_p_curve_has_a_bound_of_m4_over_64_times_h_to_the_fourth() {
    // Circle r = 10 on the cylinder, p(t) = (t, 0.25): e = 0, e'' = 0, and
    // M4 = S40 u'^4 + C4 = 10 * 1 + 10 = 20, because the p-curve is a line with
    // u' = 1 and v' = 0, so the bound is h^4 * 20 / 64.
    let (a, b) = (0.1, 6.0);
    let (circle, cyl, line) = exact_circle_on_cylinder(a, b);
    for n in [16, 32, 64, 128] {
        let h = (b - a) / n as f64;
        let bound = pcurve_error_bound(&circle, &cyl, &line, &uniform(a, b, n)).unwrap();
        let expected = 20.0 / 64.0 * h.powi(4);
        assert!(
            (bound - expected).abs() <= 1e-5 * expected,
            "{n} samples: {bound} against {expected}"
        );
    }
}

#[test]
fn doubling_the_samples_of_an_exact_p_curve_divides_the_bound_by_sixteen() {
    let (a, b) = (0.1, 6.0);
    let (circle, cyl, line) = exact_circle_on_cylinder(a, b);
    let mut last = pcurve_error_bound(&circle, &cyl, &line, &uniform(a, b, 8)).unwrap();
    for n in [16, 32, 64, 128, 256] {
        let bound = pcurve_error_bound(&circle, &cyl, &line, &uniform(a, b, n)).unwrap();
        let ratio = last / bound;
        assert!((ratio - 16.0).abs() < 1e-3, "{n} samples: ratio {ratio}");
        last = bound;
    }
}

#[test]
fn doubling_the_samples_divides_the_bound_by_sixteen_on_a_spline_surface_too() {
    // The quarter cylinder as a rational NURBS surface (weights 1, sqrt(2)/2,
    // 1 in u), the iso-line v = 0.4 as the curve and `(t, 0.4)` as the p-curve.
    let q = 0.5_f64.sqrt();
    let surface = NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 2.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(1.0, 1.0, 2.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 2.0),
        ],
        vec![1.0, 1.0, q, q, 1.0, 1.0],
    )
    .unwrap();
    let curve = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            Point3::new(1.0, 0.0, 0.8),
            Point3::new(1.0, 1.0, 0.8),
            Point3::new(0.0, 1.0, 0.8),
        ],
        vec![1.0, q, 1.0],
    )
    .unwrap();
    let line = pcurve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.4], [1.0, 0.4]],
        &[1.0, 1.0],
    );
    let mut last = pcurve_error_bound(&curve, &surface, &line, &uniform(0.0, 1.0, 8)).unwrap();
    for n in [16, 32, 64, 128] {
        let bound = pcurve_error_bound(&curve, &surface, &line, &uniform(0.0, 1.0, n)).unwrap();
        let ratio = last / bound;
        // The bound is B h^4 + a, with a the allowance for rounding, under
        // 1e-12 on shapes of size 2. So the ratio is under 16 by at most
        // 15 a / bound.
        let band = 15.0 * 1e-12 / bound;
        assert!(
            ratio <= 16.0 + 1e-9 && ratio >= 16.0 - band,
            "{n} samples: ratio {ratio}, band {band}"
        );
        assert!(band < 1e-2, "{n}: the band is no test: {band}");
        last = bound;
    }
}

// ---- the chain rule: every term of the fourth derivative ----

/// The `order`-th derivative at 0 of `S(u(t), v(t))`, from the partials of `S`
/// there and the derivatives of `u` and `v`: their Taylor series put into that
/// of `S` and multiplied out.
fn composed(s: &dyn Fn(usize, usize) -> f64, u: &[f64], v: &[f64], order: usize) -> f64 {
    let factorial = |k: usize| (1..=k).map(|x| x as f64).product::<f64>();
    let series = |d: &[f64]| -> Vec<f64> {
        (0..=order)
            .map(|k| if k == 0 { 0.0 } else { d[k] / factorial(k) })
            .collect()
    };
    let times = |a: &[f64], b: &[f64]| -> Vec<f64> {
        (0..=order)
            .map(|k| (0..=k).map(|i| a[i] * b[k - i]).sum())
            .collect()
    };
    let (du, dv) = (series(u), series(v));
    let one: Vec<f64> = (0..=order).map(|k| f64::from(u8::from(k == 0))).collect();
    let mut total = 0.0;
    let mut in_u = one;
    for i in 0..=order {
        let mut term = in_u.clone();
        for j in 0..=order - i {
            if i + j > 0 {
                total += s(i, j) / (factorial(i) * factorial(j)) * term[order];
            }
            term = times(&term, &dv);
        }
        in_u = times(&in_u, &du);
    }
    total * factorial(order)
}

/// Knots of one Bezier piece over `[0, 1]`.
fn bezier(degree: usize) -> KnotVector {
    let knots = [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
    KnotVector::new(degree, knots).unwrap()
}

#[test]
fn between_two_samples_the_bound_is_the_ends_and_the_chain_rule_and_no_more() {
    // A patch of degree 4 by 4, a p-curve and a curve of degree 4, all with
    // random control points, so that every partial and derivative of order up
    // to 4 counts. The p-curve has random weights too, which its bounds must
    // not leave out. With the two ends alone as samples, h = 1 and the bound is
    // max |e| + (max |e''| + M4 / 8) / 8, maxima over the ends.
    let mut random = Random::new(20_261_223);
    for case in 0..25 {
        let mut point = |scale: f64| {
            let mut next = || random.between(-scale, scale);
            Point3::new(next(), next(), next())
        };
        let net: Vec<Point3> = (0..25).map(|_| point(1.0)).collect();
        let along: Vec<Point3> = (0..5).map(|_| point(1.0)).collect();
        let path: Vec<Point2> = (0..5)
            .map(|_| Point2::new(random.between(0.0, 1.0), random.between(0.0, 1.0)))
            .collect();
        let weights: Vec<f64> = (0..5).map(|_| random.between(0.5, 2.0)).collect();
        let surface = NurbsSurface::new(bezier(4), bezier(4), net, vec![1.0; 25]).unwrap();
        let curve = NurbsCurve::new(bezier(4), along, vec![1.0; 5]).unwrap();
        let spline =
            |points: Vec<Point2>| NurbsCurve2::new(bezier(4), points, weights.clone()).unwrap();
        let p = spline(path.clone());

        let partials = surface.derivative_bounds().unwrap();
        let u = spline(path.iter().map(|q| Point2::new(q.u, 0.0)).collect());
        let v = spline(path.iter().map(|q| Point2::new(0.0, q.v)).collect());
        let fourth = composed(
            &|i, j| partials[i][j],
            &u.derivative_bounds().unwrap(),
            &v.derivative_bounds().unwrap(),
            4,
        ) + curve.derivative_bounds().unwrap()[4];

        let (mut error, mut second) = (0.0_f64, 0.0_f64);
        for (t, side) in [(0.0, Side::After), (1.0, Side::Before)] {
            let at = geometry::Curve2::derivatives_from(&p, t, 2, side).unwrap();
            let s = surface.derivatives(at.point().u, at.point().v, 2).unwrap();
            let c = curve.derivatives_from(t, 2, side).unwrap();
            error = error.max((s.point() - c.point()).length());
            let du = [0.0, at.get(1).unwrap().u, at.get(2).unwrap().u];
            let dv = [0.0, at.get(1).unwrap().v, at.get(2).unwrap().v];
            let part = |pick: fn(Vector3) -> f64| {
                composed(&|i, j| pick(s.get(i, j).unwrap()), &du, &dv, 2) - pick(c.get(2).unwrap())
            };
            second = second.max(Vector3::new(part(|d| d.x), part(|d| d.y), part(|d| d.z)).length());
        }
        let expected = error + (second + fourth / 8.0) / 8.0;
        let bound = pcurve_error_bound(&curve, &surface, &p, &[]).unwrap();
        assert!(
            relative(bound, expected) <= 1e-12,
            "case {case}: {bound} against {expected}"
        );
    }
}

#[test]
fn every_derivative_of_a_cylinder_in_u_counts() {
    // u = t^4 and v = 5 t^4 on a cylinder of radius r = 4, against the chord. The
    // derivatives of t^4 are largest at t = 1: 4, 12, 24 and 24. Each partial of S
    // in u is r long, so by hand
    // M4 = r (4^4 + 6 * 4^2 * 12 + 3 * 12^2 + 4 * 4 * 24 + 24) + 5 * 24 = 9112,
    // where S_uuuu, S_uuu, S_uu (twice), S_u and S_v come in that order. At t = 1,
    // e'' = S_uu 4^2 + S_u 12 + S_v 60 is hypot(64, 48, 60) = 100 long, and at 0 it
    // is 0. The error is 0 at both ends, h = 1.
    let (r, rise) = (4.0, 5.0);
    let path = [0.0, 0.0, 0.0, 0.0, 1.0].map(|u| Point2::new(u, rise * u));
    let p = NurbsCurve2::new(bezier(4), path.to_vec(), vec![1.0; 5]).unwrap();
    let ends = [0.0, 1.0].map(|u| {
        let [x, y, z] = cylinder_point(r, u, rise * u);
        Point3::new(x, y, z)
    });
    let chord = NurbsCurve::new(bezier(1), ends.to_vec(), vec![1.0; 2]).unwrap();
    let expected = (100.0 + 9112.0 / 8.0) / 8.0;
    let bound = pcurve_error_bound(&chord, &cylinder(r, 1.0), &p, &[]).unwrap();
    assert!(
        relative(bound, expected) < 1e-12,
        "{bound} against {expected}"
    );
}

#[test]
fn the_larger_radius_of_an_ellipse_bounds_its_fourth_derivative() {
    // The chord of an arc: the p-curve has no second derivative, so e'' = -C'',
    // of length hypot(a cos t, b sin t), and M4 = C4 = max(a, b). The error is
    // 0 at both ends, h = 1.
    let (from, to) = (0.2_f64, 1.2_f64);
    for (a, b) in [(2.0, 5.0), (5.0, 2.0)] {
        let ellipse = Ellipse::new(identity(), a, b, range(from, to), tol()).unwrap();
        let on = |t: f64| [a * t.cos(), b * t.sin()];
        let chord = pcurve(1, &[from, from, to, to], &[on(from), on(to)], &[1.0; 2]);
        let second = [from, to].map(|t| (a * t.cos()).hypot(b * t.sin()));
        let expected = (second[0].max(second[1]) + 5.0 / 8.0) / 8.0;
        let bound = pcurve_error_bound(&ellipse, &plane_at([0.0; 3]), &chord, &[]).unwrap();
        assert!(
            relative(bound, expected) < 1e-12,
            "{bound} against {expected}"
        );
    }
}

/// A clamped spline on random knots with `spans` spans in `[0, 1]`.
fn random_knots(random: &mut Random, degree: usize, spans: usize) -> KnotVector {
    let mut inner: Vec<f64> = (1..spans).map(|_| random.between(0.05, 0.95)).collect();
    inner.sort_by(f64::total_cmp);
    let knots = [vec![0.0; degree + 1], inner, vec![1.0; degree + 1]].concat();
    KnotVector::new(degree, knots).unwrap()
}

#[test]
fn the_bound_covers_the_error_at_many_points_on_random_rational_splines() {
    // Uneven weights, and breaks in all three shapes and in both parameters of
    // the surface. The p-curve crosses the surface's breaks at no special place.
    let mut random = Random::new(7);
    for case in 0..60 {
        let degrees: [usize; 4] = std::array::from_fn(|_| 1 + (random.between(0.0, 3.0) as usize));
        let knots = degrees.map(|p| random_knots(&mut random, p, 3));
        let [uk, vk, ck, pk] = knots;
        let (nu, nv) = (uk.control_point_count(), vk.control_point_count());
        let mut weights =
            |n: usize| -> Vec<f64> { (0..n).map(|_| random.between(0.5, 2.0)).collect() };
        let (sw, cw, pw) = (
            weights(nu * nv),
            weights(ck.control_point_count()),
            weights(pk.control_point_count()),
        );
        let net = (0..nu * nv)
            .map(|k| {
                let z = random.between(-0.3, 0.3);
                Point3::new((k / nv) as f64, (k % nv) as f64, z)
            })
            .collect();
        let surface = NurbsSurface::new(uk, vk, net, sw).unwrap();
        let points = (0..cw.len())
            .map(|k| Point3::new(k as f64, random.between(0.0, 2.0), 0.0))
            .collect();
        let curve = NurbsCurve::new(ck, points, cw).unwrap();
        let path = (0..pw.len())
            .map(|_| Point2::new(random.between(0.0, 1.0), random.between(0.0, 1.0)))
            .collect();
        let p = NurbsCurve2::new(pk, path, pw).unwrap();
        let on_surface = |u, v| {
            let q = surface.point_at(u, v).unwrap();
            [q.x, q.y, q.z]
        };
        let dense = true_error(&curve, &p, on_surface, 5000);
        for n in [1, 40] {
            let bound = pcurve_error_bound(&curve, &surface, &p, &uniform(0.0, 1.0, n)).unwrap();
            assert!(
                dense <= bound,
                "case {case}, {n} intervals: {dense} over the bound {bound}"
            );
        }
    }
}

// ---- near a break of the surface: first order only ----

/// `S(u, v) = (u, v, g(u))` with `g` the hat through (0, 0), (1/2, 2/5),
/// (1, 1/10): C0 across `u = 1/2`, where the surface is not smooth.
fn hat_surface() -> NurbsSurface {
    let g = [0.0, 0.4, 0.1];
    let mut p = Vec::new();
    for (i, &z) in g.iter().enumerate() {
        for j in 0..2 {
            p.push(Point3::new(i as f64 * 0.5, j as f64, z));
        }
    }
    NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        p,
        vec![1.0; 6],
    )
    .unwrap()
}

/// `S(t, 0.2 + t / 2)`, exactly: a polyline with its corner at t = 1/2.
fn hat_curve() -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap(),
        vec![
            Point3::new(0.0, 0.2, 0.0),
            Point3::new(0.5, 0.45, 0.4),
            Point3::new(1.0, 0.7, 0.1),
        ],
        vec![1.0; 3],
    )
    .unwrap()
}

fn hat_pcurve() -> NurbsCurve2 {
    pcurve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.2], [1.0, 0.7]],
        &[1.0, 1.0],
    )
}

#[test]
fn across_a_surface_break_the_bound_is_first_order_and_halves_with_h() {
    // The p-curve is exact, so only the interval terms remain. Next to the
    // break at u = 1/2 an interval's box holds it, so its bound is
    // (h / 2) M1, with M1 = S10 |u'| + S01 |v'| + C1. By hand: S10 is the
    // longer of (1, 0, 0.8) and (1, 0, -0.6), sqrt(1.64); S01 = 1; the
    // p-curve's u' = 1 and v' = 1/2; C1 is the longer of (1, 1/2, 0.8) and
    // (1, 1/2, -0.6), sqrt(1.89). Every second-order term vanishes: the
    // surface and both curves are piecewise linear.
    let m1 = 1.64_f64.sqrt() * 1.0 + 1.0 * 0.5 + 1.89_f64.sqrt();
    let mut last = f64::NAN;
    for n in [8, 16, 32, 64, 128] {
        let h = 1.0 / n as f64;
        let bound = pcurve_error_bound(
            &hat_curve(),
            &hat_surface(),
            &hat_pcurve(),
            &uniform(0.0, 1.0, n),
        )
        .unwrap();
        let expected = h / 2.0 * m1;
        assert!(
            (bound - expected).abs() <= 1e-6 * expected,
            "{n}: bound {bound} against (h/2) M1 = {expected}"
        );
        if last.is_finite() {
            assert!(
                (last / bound - 2.0).abs() < 1e-5,
                "{n}: ratio {}",
                last / bound
            );
        }
        last = bound;
    }
}

#[test]
fn beside_a_break_the_speed_of_a_line_a_circle_and_an_ellipse_counts() {
    // The p-curve stays at one point of the hat's ridge, so M1 is the speed of the
    // curve alone: 1 for a line, and the larger radius for the others.
    let (from, to) = (0.25, 1.75);
    let on = range(from, to);
    let ellipse = |a, b| Ellipse::new(identity(), a, b, on, tol()).unwrap();
    let along = Vector3::new(0.0, 1.0, 0.0);
    let line = Line::new(Point3::new(0.0, 0.0, 0.0), along, on, tol()).unwrap();
    let circle = Circle::new(identity(), 3.0, on, tol()).unwrap();
    let shapes: [(&str, &dyn Curve, f64); 4] = [
        ("line", &line, 1.0),
        ("circle", &circle, 3.0),
        ("ellipse", &ellipse(2.0, 5.0), 5.0),
        ("ellipse", &ellipse(5.0, 2.0), 5.0),
    ];
    let still = pcurve(1, &[from, from, to, to], &[[0.5, 0.5]; 2], &[1.0; 2]);
    for (name, curve, speed) in shapes {
        let error = [from, to].map(|t| dist([0.5, 0.5, 0.4], curve.evaluate(t).unwrap()));
        let expected = error[0].max(error[1]) + (to - from) / 2.0 * speed;
        let bound = pcurve_error_bound(curve, &hat_surface(), &still, &[]).unwrap();
        assert!(
            relative(bound, expected) < 1e-12,
            "{name}: {bound} against {expected}"
        );
    }
}

#[test]
fn the_same_p_curve_on_a_smooth_surface_does_not_pay_the_first_order_price() {
    // Away from a break the second-order bound is far smaller than the first
    // order one for the same h: an exact constant-v circle, 128 samples.
    let (a, b) = (0.1, 6.0);
    let (circle, cyl, line) = exact_circle_on_cylinder(a, b);
    let h = (b - a) / 128.0;
    let bound = pcurve_error_bound(&circle, &cyl, &line, &uniform(a, b, 128)).unwrap();
    // First order would give (h / 2) M1 = (h / 2)(10 + 1 + 10) ~ 10 h.
    assert!(bound < 0.01 * h, "{bound} against h = {h}");
}

// ---- exact shapes: lines ----

#[test]
fn a_line_on_a_plane_with_its_exact_p_curve_has_a_bound_at_rounding() {
    let plane = Plane::new(identity(), range(-50.0, 50.0), range(-50.0, 50.0), tol()).unwrap();
    // Direction (3, 4, 0) / 5: C(t) = (3 + 0.6 t, -2 + 0.8 t, 0).
    let line = Line::new(
        Point3::new(3.0, -2.0, 0.0),
        Vector3::new(3.0, 4.0, 0.0),
        range(0.0, 20.0),
        tol(),
    )
    .unwrap();
    let p = pcurve(
        1,
        &[0.0, 0.0, 20.0, 20.0],
        &[[3.0, -2.0], [15.0, 14.0]],
        &[1.0, 1.0],
    );
    let bound = pcurve_error_bound(&line, &plane, &p, &uniform(0.0, 20.0, 10)).unwrap();
    assert!((0.0..1e-11).contains(&bound), "{bound}");
}

#[test]
fn a_generator_line_of_a_cylinder_has_a_bound_at_rounding() {
    // (r, 0, t): u = 0, v = t, both exact, so e = 0 and e'' = 0. The bound on
    // |e''''| is 0 too: each partial of S that is not 0 is taken in u alone, and
    // carries a factor u', which is 0. So only the rounding allowance is left.
    // Had u' and v' one bound between them, of 1, the S_uuuu term would leave
    // h^4 * 10 / 64 (0.0098 at 16 intervals).
    let cyl = cylinder(10.0, 1.0);
    let line = Line::new(
        Point3::new(10.0, 0.0, -5.0),
        Vector3::new(0.0, 0.0, 1.0),
        range(0.0, 8.0),
        tol(),
    )
    .unwrap();
    let p = pcurve(
        1,
        &[0.0, 0.0, 8.0, 8.0],
        &[[0.0, -5.0], [0.0, 3.0]],
        &[1.0, 1.0],
    );
    for n in [16, 64] {
        let bound = pcurve_error_bound(&line, &cyl, &p, &uniform(0.0, 8.0, n)).unwrap();
        assert!((0.0..1e-12).contains(&bound), "{n}: {bound}");
    }
}

#[test]
fn a_p_curve_off_by_a_constant_has_a_bound_of_at_least_that_constant() {
    // The line above, moved 0.01 up the cylinder: the error is exactly 0.01
    // at every t, so the bound cannot be under it.
    let cyl = cylinder(10.0, 1.0);
    let line = Line::new(
        Point3::new(10.0, 0.0, -5.0),
        Vector3::new(0.0, 0.0, 1.0),
        range(0.0, 8.0),
        tol(),
    )
    .unwrap();
    let p = pcurve(
        1,
        &[0.0, 0.0, 8.0, 8.0],
        &[[0.0, -4.99], [0.0, 3.01]],
        &[1.0, 1.0],
    );
    // Nothing else moves, so the bound is that constant and the allowance.
    let bound = pcurve_error_bound(&line, &cyl, &p, &uniform(0.0, 8.0, 200)).unwrap();
    assert!((0.01..0.01 + 1e-12).contains(&bound), "{bound}");
}

// ---- parameters ----

#[test]
fn repeated_parameters_are_accepted_and_change_nothing() {
    let (a, b) = (0.1, 6.0);
    let (circle, cyl, line) = exact_circle_on_cylinder(a, b);
    let plain = uniform(a, b, 16);
    let mut doubled: Vec<f64> = Vec::new();
    for &t in &plain {
        doubled.push(t);
        doubled.push(t);
    }
    let one = pcurve_error_bound(&circle, &cyl, &line, &plain).unwrap();
    let two = pcurve_error_bound(&circle, &cyl, &line, &doubled).unwrap();
    assert_eq!(one.to_bits(), two.to_bits());
    // Repeats of the domain's ends, which are samples anyway.
    let with_ends = [a, a, 3.0, 3.0, 3.0, b, b];
    let merged = pcurve_error_bound(&circle, &cyl, &line, &with_ends).unwrap();
    let alone = pcurve_error_bound(&circle, &cyl, &line, &[3.0]).unwrap();
    assert_eq!(merged.to_bits(), alone.to_bits());
}

#[test]
fn the_parameters_are_merged_with_the_ends_the_breaks_and_the_p_curve_knots() {
    // An interior knot of p is a sample whether or not it is listed: the same
    // bound with and without it among the parameters.
    let (r, theta) = (10.0, 45.0_f64.to_radians());
    let a = r * theta.tan();
    let ellipse = oblique(theta, r, 0.5, 2.5);
    let p = pcurve(
        2,
        &[0.5, 0.5, 0.5, 1.5, 2.5, 2.5, 2.5],
        &[
            [0.5, a * 0.5_f64.cos()],
            [1.0, 3.0],
            [2.0, -3.0],
            [2.5, a * 2.5_f64.cos()],
        ],
        &[1.0; 4],
    );
    let cyl = cylinder(r, 1.0);
    let without = pcurve_error_bound(&ellipse, &cyl, &p, &[1.0, 2.0]).unwrap();
    let with = pcurve_error_bound(&ellipse, &cyl, &p, &[1.0, 1.5, 2.0]).unwrap();
    assert_eq!(without.to_bits(), with.to_bits());
}

#[test]
fn a_break_of_the_curve_is_a_sample_whether_or_not_it_is_listed() {
    let without =
        pcurve_error_bound(&hat_curve(), &hat_surface(), &hat_pcurve(), &[0.25, 0.75]).unwrap();
    let with = pcurve_error_bound(
        &hat_curve(),
        &hat_surface(),
        &hat_pcurve(),
        &[0.25, 0.5, 0.75],
    )
    .unwrap();
    assert_eq!(without.to_bits(), with.to_bits());
}

/// The p-curve is exact up to its triple knot at 1. After it `v` is
/// `s (1 - s) (2 - s)` with `s = (t - 1) / 2`, whose second derivative in `t`
/// jumps from 0 to -3/2 there and is back at 0 at `t = 3`, a knot of the curve.
/// Between those two samples the bound is `2^2 / 8 * 3/2 = 3/4`, and the true
/// error `2 / (3 sqrt 3)`. A bound that took the second derivative from before
/// the knot would be 0.246, the end of the domain's.
#[test]
fn a_break_of_the_curve_after_one_of_the_p_curve_leaves_both_breaks() {
    let curve = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 3.0, 3.5, 3.5]).unwrap(),
        [0.0, 3.0, 3.5].map(|x| Point3::new(x, 0.0, 0.0)).to_vec(),
        vec![1.0; 3],
    )
    .unwrap();
    let path = pcurve(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 3.5, 3.5, 3.5, 3.5],
        &[
            [0.0, 0.0],
            [1.0 / 3.0, 0.0],
            [2.0 / 3.0, 0.0],
            [1.0, 0.0],
            [11.0 / 6.0, 5.0 / 6.0],
            [8.0 / 3.0, 5.0 / 48.0],
            [3.5, -15.0 / 64.0],
        ],
        &[1.0; 7],
    );
    let bound = pcurve_error_bound(&curve, &plane_at([0.0; 3]), &path, &[]).unwrap();
    assert!((bound - 0.75).abs() < 1e-12, "{bound}");
    let dense = true_error(&curve, &path, |u, v| [u, v, 0.0], 5000);
    let highest = 2.0 / 27.0_f64.sqrt();
    assert!((dense - highest).abs() < 1e-6, "{dense}");
}

/// The control points of a cubic over `[0, 2]` with a triple knot at 1: `(t, 0)`
/// on one side of the knot, and `(t, s^3 - s)` on the other with `s` the
/// distance from the end there. Its second derivative at the knot is 6 seen from
/// the side that bends and 0 from the other, as at both ends.
fn bent(before: bool) -> [[f64; 2]; 7] {
    let mut y = [0.0, -1.0 / 3.0, -2.0 / 3.0, 0.0, 0.0, 0.0, 0.0];
    if !before {
        y.reverse();
    }
    std::array::from_fn(|i| [i as f64 / 3.0, y[i]])
}

const BENT_KNOTS: [f64; 11] = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];

/// Between the samples 0, 1 and 2 the bound is `1/8 * 6`, all of it from the
/// second derivative at the knot on the side that bends. Taken from the other
/// side it would be 0, and the true error is `2 / (3 sqrt 3)`.
fn check_bent(name: &str, curve: &dyn Curve, path: &NurbsCurve2) {
    let bound = pcurve_error_bound(curve, &plane_at([0.0; 3]), path, &[]).unwrap();
    assert!((bound - 0.75).abs() < 1e-12, "{name}: {bound}");
    let dense = true_error(curve, path, |u, v| [u, v, 0.0], 5000);
    let highest = 2.0 / 27.0_f64.sqrt();
    assert!((dense - highest).abs() < 1e-6, "{name}: {dense}");
}

#[test]
fn a_bend_of_the_p_curve_counts_on_either_side_of_its_knot() {
    let line = Line::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        range(0.0, 2.0),
        tol(),
    )
    .unwrap();
    for (name, before) in [("before", true), ("after", false)] {
        let path = pcurve(3, &BENT_KNOTS, &bent(before), &[1.0; 7]);
        check_bent(name, &line, &path);
    }
}

#[test]
fn a_bend_of_the_curve_counts_on_either_side_of_its_knot() {
    let path = pcurve(1, &[0.0, 0.0, 2.0, 2.0], &[[0.0; 2], [2.0, 0.0]], &[1.0; 2]);
    for (name, before) in [("before", true), ("after", false)] {
        let points = bent(before).map(|[x, y]| Point3::new(x, y, 0.0)).to_vec();
        let knots = KnotVector::new(3, BENT_KNOTS.to_vec()).unwrap();
        let curve = NurbsCurve::new(knots, points, vec![1.0; 7]).unwrap();
        check_bent(name, &curve, &path);
    }
}

// ---- symmetry and invariance ----

/// A radius-10 quarter circle in the plane z = 0, exact, over `[0, 1]`.
fn quarter(offset: [f64; 3]) -> NurbsCurve {
    let q = 0.5_f64.sqrt();
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            Point3::new(10.0 + offset[0], offset[1], offset[2]),
            Point3::new(10.0 + offset[0], 10.0 + offset[1], offset[2]),
            Point3::new(offset[0], 10.0 + offset[1], offset[2]),
        ],
        vec![1.0, q, 1.0],
    )
    .unwrap()
}

fn plane_at(origin: [f64; 3]) -> Plane {
    Plane::new(
        frame(origin, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        range(-50.0, 50.0),
        range(-50.0, 50.0),
        tol(),
    )
    .unwrap()
}

/// A cubic fit, 1e-2 off, to the circle's `(x, y)`: a p-curve with an error
/// of a few hundredths, so the bound is far above rounding.
fn off_by_a_little() -> NurbsCurve2 {
    let c = quarter([0.0; 3]);
    fitted(
        |t| {
            let p = c.point_at(t).unwrap();
            Point2::new(p.x, p.y)
        },
        0.0,
        1.0,
        32,
        2e-2,
    )
}

fn relative(a: f64, b: f64) -> f64 {
    (a - b).abs() / a.abs().max(b.abs())
}

#[test]
fn mirroring_the_curve_and_the_p_curve_gives_the_same_bound() {
    let curve = quarter([0.0; 3]);
    let p = off_by_a_little();
    let plane = plane_at([0.0; 3]);
    // Dyadic, so mirrored parameters 1 - t are exact.
    let parameters = uniform(0.0, 1.0, 16);
    let mirrored: Vec<f64> = parameters.iter().rev().map(|t| 1.0 - t).collect();
    let forward = pcurve_error_bound(&curve, &plane, &p, &parameters).unwrap();
    let backward = pcurve_error_bound(
        &curve.reversed().unwrap(),
        &plane,
        &p.reversed().unwrap(),
        &mirrored,
    )
    .unwrap();
    assert!(
        forward > 1e-3,
        "the bound is at rounding, so nothing is tested: {forward}"
    );
    assert!(
        relative(forward, backward) <= 1e-12,
        "{forward} against {backward}"
    );
}

#[test]
fn moving_the_curve_and_the_surface_together_gives_the_same_bound() {
    let by = [2.0, -4.0, 1.0];
    let p = off_by_a_little();
    let parameters = uniform(0.0, 1.0, 4);
    let here =
        pcurve_error_bound(&quarter([0.0; 3]), &plane_at([0.0; 3]), &p, &parameters).unwrap();
    let there = pcurve_error_bound(&quarter(by), &plane_at(by), &p, &parameters).unwrap();
    assert!(here > 1e-3, "{here}");
    assert!(relative(here, there) <= 1e-12, "{here} against {there}");
}

fn scaled_quarter(k: f64) -> NurbsCurve {
    let q = 0.5_f64.sqrt();
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            Point3::new(10.0 * k, 0.0, 0.0),
            Point3::new(10.0 * k, 10.0 * k, 0.0),
            Point3::new(0.0, 10.0 * k, 0.0),
        ],
        vec![1.0, q, 1.0],
    )
    .unwrap()
}

#[test]
fn scaling_the_plane_the_curve_and_the_p_curve_scales_the_bound() {
    // A plane's (u, v) are lengths, so scaling the shape, the curve and the
    // p-curve together by k scales every constant of the bound by k.
    let unit = off_by_a_little();
    let scaled_p = |k: f64| {
        let pts: Vec<[f64; 2]> = unit
            .control_points()
            .iter()
            .map(|p| [p.u * k, p.v * k])
            .collect();
        // The knots are parameters of the curve, which does not scale.
        pcurve(unit.degree(), unit.knots().as_slice(), &pts, unit.weights())
    };
    let plane = |k: f64| {
        Plane::new(
            identity(),
            range(-50.0 * k, 50.0 * k),
            range(-50.0 * k, 50.0 * k),
            tol(),
        )
        .unwrap()
    };
    let parameters = uniform(0.0, 1.0, 16);
    let base = pcurve_error_bound(&scaled_quarter(1.0), &plane(1.0), &unit, &parameters).unwrap();
    assert!(base > 1e-3, "{base}");
    for k in [1e-3, 1e3] {
        let got =
            pcurve_error_bound(&scaled_quarter(k), &plane(k), &scaled_p(k), &parameters).unwrap();
        assert!(
            relative(got, base * k) <= 1e-12,
            "k = {k}: {got} against {}",
            base * k
        );
    }
}

#[test]
fn scaling_a_cylinder_keeps_the_bound_above_the_true_error() {
    // The radius, v and the ellipse scale by k but u, an angle, does not, so
    // the bound is not linear in k. What must hold at every scale is that it
    // covers the true error.
    let theta = 45.0_f64.to_radians();
    let a0 = 10.0 * theta.tan();
    for k in [1e-3, 1.0, 1e3] {
        let r = 10.0 * k;
        let ellipse = oblique(theta, r, 0.5, 2.5);
        let p = pcurve(
            2,
            &[0.5, 0.5, 0.5, 2.5, 2.5, 2.5],
            &[
                [0.5, a0 * k * 0.5_f64.cos()],
                [1.5, 0.0],
                [2.5, a0 * k * 2.5_f64.cos()],
            ],
            &[1.0; 3],
        );
        let bound =
            pcurve_error_bound(&ellipse, &cylinder(r, k), &p, &uniform(0.5, 2.5, 200)).unwrap();
        let dense = true_error(&ellipse, &p, |u, v| cylinder_point(r, u, v), 100_000);
        assert!(
            dense > 0.3 * k,
            "k = {k}: the p-curve is not crude: {dense}"
        );
        assert!(
            dense <= bound,
            "k = {k}: true error {dense} over the bound {bound}"
        );
    }
}

#[test]
fn the_same_inputs_give_the_same_bits() {
    let p = off_by_a_little();
    let parameters = uniform(0.0, 1.0, 37);
    let a = pcurve_error_bound(&quarter([0.0; 3]), &plane_at([0.0; 3]), &p, &parameters).unwrap();
    let b = pcurve_error_bound(&quarter([0.0; 3]), &plane_at([0.0; 3]), &p, &parameters).unwrap();
    assert_eq!(a.to_bits(), b.to_bits());
}
