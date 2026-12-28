//! Derivatives of `NurbsCurve` and `NurbsCurve2` through the `Curve` and
//! `Curve2` traits, against closed forms that share no code with the
//! implementation: the exact rational arc to order 16, and polynomial splines
//! built from their blossoms, with a known jump at a knot.

use geometry::{
    Curve, Curve2, GeometryError, MAX_DERIVATIVE_ORDER, ParameterRange, Point2, Point3, Side,
    Vector2, Vector3,
};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsCurve2};

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

// ---- a little complex arithmetic, for the arc's closed form ----

#[derive(Debug, Clone, Copy)]
struct Complex(f64, f64);

impl Complex {
    fn polar(angle: f64) -> Self {
        Self(angle.cos(), angle.sin())
    }
    fn mul(self, o: Self) -> Self {
        Self(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    fn div(self, o: Self) -> Self {
        let n = o.0 * o.0 + o.1 * o.1;
        Self(
            (self.0 * o.0 + self.1 * o.1) / n,
            (self.1 * o.0 - self.0 * o.1) / n,
        )
    }
    fn scale(self, s: f64) -> Self {
        Self(self.0 * s, self.1 * s)
    }
    fn conj(self) -> Self {
        Self(self.0, -self.1)
    }
    fn abs(self) -> f64 {
        self.0.hypot(self.1)
    }
}

fn factorial(k: usize) -> f64 {
    (1..=k).map(|i| i as f64).product()
}

/// The exact rational arc of angle `phi` from (1, 0) on the knots
/// `[a, a, a, b, b, b]`: control points (1, 0), (1, tan(phi/2)),
/// (cos phi, sin phi), weights 1, cos(phi/2), 1 (drafts/phase-3.md).
fn arc_parts(phi: f64) -> ([(f64, f64); 3], [f64; 3]) {
    (
        [(1.0, 0.0), (1.0, (phi / 2.0).tan()), (phi.cos(), phi.sin())],
        [1.0, (phi / 2.0).cos(), 1.0],
    )
}

fn arc(phi: f64, a: f64, b: f64) -> NurbsCurve {
    let (p, w) = arc_parts(phi);
    NurbsCurve::new(
        knots(2, &[a, a, a, b, b, b]),
        p.iter().map(|&(x, y)| Point3::new(x, y, 0.0)).collect(),
        w.to_vec(),
    )
    .unwrap()
}

fn arc2(phi: f64, a: f64, b: f64) -> NurbsCurve2 {
    let (p, w) = arc_parts(phi);
    NurbsCurve2::new(
        knots(2, &[a, a, a, b, b, b]),
        p.iter().map(|&(x, y)| Point2::new(x, y)).collect(),
        w.to_vec(),
    )
    .unwrap()
}

/// The `k`-th derivative in `t` of the arc above on `[0, 1]`, `k >= 1`.
///
/// With the plane as complex numbers and `c = e^(i phi/2) - 1`, the arc is
/// `f(t) = (1 + c t) / (1 + conj(c) t)`, a Moebius map of `t`, so
/// `f = c / conj(c) + (1 - c / conj(c)) / (1 + conj(c) t)` and
/// `f^(k)(t) = (1 - c / conj(c)) (-1)^k k! conj(c)^k / (1 + conj(c) t)^(k+1)`.
fn arc_derivative(phi: f64, t: f64, k: usize) -> Complex {
    // cos(phi/2) - 1 as -2 sin^2(phi/4), without cancellation at small phi.
    let c = Complex(-2.0 * (phi / 4.0).sin().powi(2), (phi / 2.0).sin());
    let cb = c.conj();
    let ratio = c.div(cb);
    let mut value = Complex(1.0 - ratio.0, -ratio.1);
    let z = Complex(1.0 + cb.0 * t, cb.1 * t);
    for _ in 0..k {
        value = value.mul(cb).div(z);
    }
    let sign = if k.is_multiple_of(2) { 1.0 } else { -1.0 };
    value.div(z).scale(sign * factorial(k))
}

/// The largest error over `k = 1..=16`, relative to the size of the exact
/// derivative and divided by `k`, of a curve's derivatives against the arc's
/// closed form, sampled on `[a, b]` with the chain-rule factor
/// `1 / (b - a)^k`.
fn worst_relative_error(
    phi: f64,
    (a, b): (f64, f64),
    derivative: impl Fn(f64, usize) -> Vec<(f64, f64)>,
) -> f64 {
    let mut worst: f64 = 0.0;
    for i in 0..=40 {
        // The last sample is the end knot exactly.
        let u = if i == 40 {
            b
        } else {
            a + (b - a) * f64::from(i) / 40.0
        };
        let t = (u - a) / (b - a);
        let got = derivative(u, MAX_DERIVATIVE_ORDER);
        for k in 1..=MAX_DERIVATIVE_ORDER {
            let exact = arc_derivative(phi, t, k).scale(1.0 / (b - a).powi(k as i32));
            let (x, y) = got[k - 1];
            let err = Complex(x - exact.0, y - exact.1).abs() / exact.abs();
            worst = worst.max(err / k as f64);
        }
    }
    worst
}

fn curve_derivs(c: &dyn Curve) -> impl Fn(f64, usize) -> Vec<(f64, f64)> + '_ {
    move |u, order| {
        let d = c.derivatives(u, order).unwrap();
        (1..=order)
            .map(|k| {
                let v = d.get(k).unwrap();
                assert_eq!(v.z, 0.0);
                (v.x, v.y)
            })
            .collect()
    }
}

fn curve2_derivs(c: &dyn Curve2) -> impl Fn(f64, usize) -> Vec<(f64, f64)> + '_ {
    move |u, order| {
        let d = c.derivatives(u, order).unwrap();
        (1..=order)
            .map(|k| {
                let v = d.get(k).unwrap();
                (v.u, v.v)
            })
            .collect()
    }
}

// ---- oracle: the exact rational arc, to order 16 ----

/// The bound on [`worst_relative_error`] for the arc of angle `phi`.
///
/// The control data is the arc rounded to `f64`: `cos(phi/2)` carries an
/// error of about 1e-16, while the arc's bend, `1 - cos(phi/2)`, is about
/// `phi^2 / 8`, and order `k` multiplies the relative error by about `k`.
/// Measured: against exact rational arithmetic on the rounded data, the
/// evaluation is within 8e-15 at every order and angle here. Against the
/// ideal arc, `error / k * min(phi, 1)` is at most 1.5e-15, which this bound
/// covers with a margin of over 2.
fn arc_bound(phi: f64) -> f64 {
    4e-15 / phi.min(1.0)
}

#[test]
fn arc_derivatives_match_the_closed_form_to_order_16() {
    for phi in [0.01, 0.1, 0.5, 1.0, std::f64::consts::FRAC_PI_2, 2.0, 3.0] {
        for domain in [(0.0, 1.0), (2.0, 5.0), (-1e3, 1e3), (1e-3, 2e-3)] {
            let c = arc(phi, domain.0, domain.1);
            let err = worst_relative_error(phi, domain, curve_derivs(&c));
            assert!(err <= arc_bound(phi), "phi {phi} on {domain:?}: {err:e}");
            let c2 = arc2(phi, domain.0, domain.1);
            let err2 = worst_relative_error(phi, domain, curve2_derivs(&c2));
            assert!(
                err2 <= arc_bound(phi),
                "2D: phi {phi} on {domain:?}: {err2:e}"
            );
        }
    }
}

#[test]
fn arc_derivatives_hold_at_a_weight_ratio_of_ten_thousand() {
    // At phi = 3.14139 the middle weight cos(phi/2) is about 1e-4: the
    // ratio of weights is about 1:1e4, the research's worst case.
    let phi = 3.14139;
    let (_, w) = arc_parts(phi);
    assert!(w[0] / w[1] > 9e3 && w[0] / w[1] < 2e4, "{}", w[0] / w[1]);
    let c = arc(phi, 0.0, 1.0);
    // Order 2, as research measured it.
    let mut worst: f64 = 0.0;
    for i in 0..=40 {
        let t = f64::from(i) / 40.0;
        let d = c.derivatives(t, 2).unwrap().get(2).unwrap();
        let exact = arc_derivative(phi, t, 2);
        worst = worst.max(Complex(d.x - exact.0, d.y - exact.1).abs() / exact.abs());
    }
    // Measured 7.4e-16; research reported 1e-13 or better.
    assert!(worst <= 1e-14, "order 2: {worst:e}");
    let all = worst_relative_error(phi, (0.0, 1.0), curve_derivs(&c));
    assert!(all <= arc_bound(phi), "orders to 16: {all:e}");
}

#[test]
fn rational_derivatives_do_not_vanish_above_the_degree() {
    // A quadratic's derivatives above order 2 are zero only when it is
    // polynomial; the arc's never are.
    let c = arc(1.0, 0.0, 1.0);
    let d = c.derivatives(0.3, MAX_DERIVATIVE_ORDER).unwrap();
    for k in 3..=MAX_DERIVATIVE_ORDER {
        assert!(d.get(k).unwrap().length() > 0.0, "order {k}");
    }
}

#[test]
fn derivatives_report_the_same_point_as_evaluate() {
    let c = arc(2.0, -1.0, 4.0);
    for u in [-1.0, -0.3, 0.0, 1.7, 4.0] {
        for order in 0..=MAX_DERIVATIVE_ORDER {
            assert_eq!(
                c.derivatives(u, order).unwrap().point(),
                c.evaluate(u).unwrap()
            );
        }
        assert_eq!(c.evaluate(u).unwrap(), c.point_at(u).unwrap());
    }
    let c2 = arc2(2.0, -1.0, 4.0);
    for u in [-1.0, 0.5, 4.0] {
        assert_eq!(
            c2.derivatives(u, 5).unwrap().point(),
            c2.evaluate(u).unwrap()
        );
        assert_eq!(c2.evaluate(u).unwrap(), c2.point_at(u).unwrap());
    }
}

// ---- oracle: polynomials ----

#[test]
fn polynomial_derivatives_are_exact_and_zero_above_the_degree() {
    // A cubic Bezier on [0, 1] in power form: B(t) = P0 + 3(P1-P0)t +
    // 3(P0-2P1+P2)t^2 + (P3-3P2+3P1-P0)t^3, with equal weights not 1.
    let p = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 2.0, 0.0),
        Point3::new(3.0, -1.0, 1.0),
        Point3::new(4.0, 0.5, -2.0),
    ];
    let c = NurbsCurve::new(
        knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]),
        p.to_vec(),
        vec![2.5; 4],
    )
    .unwrap();
    let o = Point3::new(0.0, 0.0, 0.0);
    let v = p.map(|q| q - o);
    let a1 = (v[1] - v[0]) * 3.0;
    let a2 = (v[0] - v[1] * 2.0 + v[2]) * 3.0;
    let a3 = v[3] - v[2] * 3.0 + v[1] * 3.0 - v[0];
    for i in 0..=10 {
        let t = f64::from(i) / 10.0;
        let d = c.derivatives(t, MAX_DERIVATIVE_ORDER).unwrap();
        let expected = [
            a1 + a2 * (2.0 * t) + a3 * (3.0 * t * t),
            a2 * 2.0 + a3 * (6.0 * t),
            a3 * 6.0,
        ];
        for (k, e) in expected.iter().enumerate() {
            let got = d.get(k + 1).unwrap();
            assert!((got - *e).length() <= 1e-13, "t {t} order {}", k + 1);
        }
        // Equal weights make the denominator constant, so these are exactly
        // zero, not merely small.
        for k in 4..=MAX_DERIVATIVE_ORDER {
            assert_eq!(d.get(k).unwrap(), Vector3::ZERO, "t {t} order {k}");
        }
    }
}

// ---- oracle: a polynomial spline with a known jump at a knot ----

/// The degree-`p` spline on knots `0^(p+1), 1^m, 2^(p+1)` whose graph is
/// `(u, y(u))` with `y(u) = u^p + c (u - 1)_+^e`, `e = p - m + 1`: the
/// largest jump a knot of multiplicity `m` allows, in derivative `e`.
///
/// Each control point is the blossom of the polynomial piece on a span in
/// its support (The NURBS Book, ch. 3 and Ramshaw's blossoming): `x` blossoms
/// to the mean of the arguments, `u^p` to their product, and `(u - 1)^e`,
/// as a degree-`p` polynomial, to the mean over `e`-subsets `S` of
/// `prod_{j in S} (a_j - 1)`.
struct Kinked {
    p: usize,
    m: usize,
    c: f64,
}

impl Kinked {
    fn e(&self) -> usize {
        self.p - self.m + 1
    }

    fn knot_list(&self) -> Vec<f64> {
        let mut k = vec![0.0; self.p + 1];
        k.extend(std::iter::repeat_n(1.0, self.m));
        k.extend(std::iter::repeat_n(2.0, self.p + 1));
        k
    }

    fn control_points(&self) -> Vec<(f64, f64)> {
        let t = self.knot_list();
        let (p, e) = (self.p, self.e());
        let n = t.len() - p - 1;
        (0..n)
            .map(|i| {
                let args = &t[i + 1..=i + p];
                let x = args.iter().sum::<f64>() / p as f64;
                let mut y: f64 = args.iter().product();
                // The left span is index p; control points 0..=p have it in
                // their support, the rest have the right span.
                if i > p {
                    let mut sum = 0.0;
                    let mut count = 0.0;
                    for mask in 0u32..(1 << p) {
                        if mask.count_ones() as usize == e {
                            count += 1.0;
                            sum += (0..p)
                                .filter(|j| mask & (1 << j) != 0)
                                .map(|j| args[j] - 1.0)
                                .product::<f64>();
                        }
                    }
                    y += self.c * sum / count;
                }
                (x, y)
            })
            .collect()
    }

    fn curve(&self) -> NurbsCurve {
        NurbsCurve::new(
            knots(self.p, &self.knot_list()),
            self.control_points()
                .iter()
                .map(|&(x, y)| Point3::new(x, y, 0.0))
                .collect(),
            vec![1.0; self.knot_list().len() - self.p - 1],
        )
        .unwrap()
    }

    fn curve2(&self) -> NurbsCurve2 {
        NurbsCurve2::new(
            knots(self.p, &self.knot_list()),
            self.control_points()
                .iter()
                .map(|&(x, y)| Point2::new(x, y))
                .collect(),
            vec![1.0; self.knot_list().len() - self.p - 1],
        )
        .unwrap()
    }

    /// `(x, y)^(k)` at `u` on the piece left of the knot, or right of it.
    fn derivative(&self, u: f64, k: usize, right: bool) -> (f64, f64) {
        let falling = |n: usize, k: usize| -> f64 { ((n - k + 1)..=n).map(|i| i as f64).product() };
        let x = match k {
            0 => u,
            1 => 1.0,
            _ => 0.0,
        };
        let power = |n: usize, base: f64| -> f64 {
            if k > n {
                0.0
            } else {
                falling(n, k) * base.powi((n - k) as i32)
            }
        };
        let mut y = power(self.p, u);
        if right {
            y += self.c * power(self.e(), u - 1.0);
        }
        (x, y)
    }
}

fn near(got: (f64, f64), want: (f64, f64), what: &str) {
    let err = (got.0 - want.0).hypot(got.1 - want.1);
    let scale = want.0.hypot(want.1).max(1.0);
    assert!(err <= 1e-12 * scale, "{what}: {got:?} vs {want:?}");
}

#[test]
fn one_sided_limits_at_a_knot_of_each_multiplicity_match_the_pieces() {
    for p in 1..=5 {
        for m in 1..=p {
            let s = Kinked { p, m, c: 3.0 };
            let c = s.curve();
            let c2 = s.curve2();
            let max = MAX_DERIVATIVE_ORDER;
            let at = |u: f64, side: Side| -> Vec<(f64, f64)> {
                let d = c.derivatives_from(u, max, side).unwrap();
                let d2 = c2.derivatives_from(u, max, side).unwrap();
                let p3 = d.point();
                let p2 = d2.point();
                assert_eq!((p3.x, p3.y), (p2.u, p2.v), "2D and 3D agree");
                let mut out = vec![(p3.x, p3.y)];
                for k in 1..=max {
                    let v = d.get(k).unwrap();
                    let v2 = d2.get(k).unwrap();
                    assert_eq!((v.x, v.y), (v2.u, v2.v), "2D and 3D agree");
                    out.push((v.x, v.y));
                }
                out
            };
            let what = |u: f64, k: usize, side: &str| format!("p {p} m {m} u {u} k {k} {side}");
            // Exactly at the knot, from each side.
            let before = at(1.0, Side::Before);
            let after = at(1.0, Side::After);
            for k in 0..=max {
                near(
                    before[k],
                    s.derivative(1.0, k, false),
                    &what(1.0, k, "before"),
                );
                near(after[k], s.derivative(1.0, k, true), &what(1.0, k, "after"));
            }
            // The jump is where the multiplicity puts it, and only there.
            let e = s.e();
            assert!((after[e].1 - before[e].1 - 3.0 * factorial(e)).abs() <= 1e-10);
            for k in 0..e {
                assert!(
                    (after[k].1 - before[k].1).abs() <= 1e-12,
                    "{}",
                    what(1.0, k, "continuous")
                );
            }
            // The plain derivatives at the knot are the After limit.
            let plain = c.derivatives(1.0, max).unwrap();
            assert_eq!(plain, c.derivatives_from(1.0, max, Side::After).unwrap());
            // Just below and just above, from either side: away from the knot
            // the sides agree, and each is its own piece.
            for (u, right) in [(1.0f64.next_down(), false), (1.0f64.next_up(), true)] {
                for side in [Side::Before, Side::After] {
                    let got = at(u, side);
                    for (k, &value) in got.iter().enumerate() {
                        near(value, s.derivative(u, k, right), &what(u, k, "near"));
                    }
                }
            }
        }
    }
}

/// The two-piece circular arc: angle `alpha` on `[0, 1]`, then angle `gamma`
/// on `[1, 2]`, joined at a double knot. Tangent directions agree at the join
/// but the speeds do not, so even `C'` jumps.
fn two_arcs(alpha: f64, gamma: f64) -> NurbsCurve {
    let rot = Complex::polar(alpha);
    let mid = rot.mul(Complex(1.0, (gamma / 2.0).tan()));
    let end = Complex::polar(alpha + gamma);
    NurbsCurve::new(
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]),
        vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, (alpha / 2.0).tan(), 0.0),
            Point3::new(alpha.cos(), alpha.sin(), 0.0),
            Point3::new(mid.0, mid.1, 0.0),
            Point3::new(end.0, end.1, 0.0),
        ],
        vec![1.0, (alpha / 2.0).cos(), 1.0, (gamma / 2.0).cos(), 1.0],
    )
    .unwrap()
}

#[test]
fn rational_one_sided_limits_at_a_double_knot_match_each_arc() {
    let (alpha, gamma) = (1.0, 2.0);
    let c = two_arcs(alpha, gamma);
    assert_eq!(c.breaks(), vec![1.0]);
    let rot = Complex::polar(alpha);
    let check = |u: f64, side: Side, piece_one: bool| {
        let d = c.derivatives_from(u, MAX_DERIVATIVE_ORDER, side).unwrap();
        for k in 1..=MAX_DERIVATIVE_ORDER {
            let exact = if piece_one {
                arc_derivative(alpha, u, k)
            } else {
                rot.mul(arc_derivative(gamma, u - 1.0, k))
            };
            let v = d.get(k).unwrap();
            let err = Complex(v.x - exact.0, v.y - exact.1).abs() / exact.abs();
            assert!(err <= 1e-13, "u {u} {side:?} k {k}: {err:e}");
        }
    };
    check(1.0, Side::Before, true);
    check(1.0, Side::After, false);
    for side in [Side::Before, Side::After] {
        check(1.0f64.next_down(), side, true);
        check(1.0f64.next_up(), side, false);
    }
    // The speeds differ, so C' really jumps.
    let b = c
        .derivatives_from(1.0, 1, Side::Before)
        .unwrap()
        .get(1)
        .unwrap();
    let a = c
        .derivatives_from(1.0, 1, Side::After)
        .unwrap()
        .get(1)
        .unwrap();
    assert!((b - a).length() > 0.1);
}

// ---- breaks ----

#[test]
fn breaks_are_the_distinct_interior_knots() {
    let bezier = arc(1.0, 0.0, 1.0);
    assert!(bezier.breaks().is_empty());
    let pts = |n: usize| (0..n).map(|i| Point3::new(i as f64, 0.0, 1.0)).collect();
    let c = NurbsCurve::new(
        knots(
            3,
            &[
                -2.0, -2.0, -2.0, -2.0, -1.5, 0.0, 0.0, 0.0, 0.25, 3.0, 3.0, 3.0, 3.0,
            ],
        ),
        pts(9),
        vec![1.0; 9],
    )
    .unwrap();
    assert_eq!(c.breaks(), vec![-1.5, 0.0, 0.25]);
    let c2 = NurbsCurve2::new(
        knots(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 0.75, 1.0, 1.0, 1.0]),
        (0..6).map(|i| Point2::new(i as f64, 1.0)).collect(),
        vec![1.0; 6],
    )
    .unwrap();
    assert_eq!(c2.breaks(), vec![0.5, 0.75]);
}

// ---- argument checks and errors ----

#[test]
fn orders_are_accepted_up_to_the_cap_and_refused_above() {
    let c = arc(1.0, 0.0, 1.0);
    let c2 = arc2(1.0, 0.0, 1.0);
    assert!(c.derivatives(0.5, MAX_DERIVATIVE_ORDER).is_ok());
    assert!(c2.derivatives(0.5, MAX_DERIVATIVE_ORDER).is_ok());
    for order in [MAX_DERIVATIVE_ORDER + 1, usize::MAX] {
        let refused = GeometryError::UnsupportedDerivativeOrder {
            requested: order,
            max: MAX_DERIVATIVE_ORDER,
        };
        assert_eq!(c.derivatives(0.5, order).err(), Some(refused));
        assert_eq!(
            c.derivatives_from(0.5, order, Side::Before).err(),
            Some(refused)
        );
        assert_eq!(c2.derivatives(0.5, order).err(), Some(refused));
        assert_eq!(
            c2.derivatives_from(0.5, order, Side::After).err(),
            Some(refused)
        );
    }
}

#[test]
fn a_side_that_leaves_the_domain_is_refused() {
    let c = arc(1.0, 2.0, 5.0);
    let c2 = arc2(1.0, 2.0, 5.0);
    for (u, side) in [(2.0, Side::Before), (5.0, Side::After)] {
        let refused = GeometryError::SideOutOfDomain { parameter: u, side };
        assert_eq!(c.derivatives_from(u, 2, side), Err(refused));
        assert_eq!(c2.derivatives_from(u, 2, side).err(), Some(refused));
    }
    // The sides that stay inside are fine, and the ends' plain derivatives
    // are the one-sided ones that exist.
    assert_eq!(
        c.derivatives(2.0, 3).unwrap(),
        c.derivatives_from(2.0, 3, Side::After).unwrap()
    );
    assert_eq!(
        c.derivatives(5.0, 3).unwrap(),
        c.derivatives_from(5.0, 3, Side::Before).unwrap()
    );
}

#[test]
fn parameters_outside_the_domain_are_geometry_errors() {
    let c = arc(1.0, 2.0, 5.0);
    let c2 = arc2(1.0, 2.0, 5.0);
    let domain = ParameterRange::new(2.0, 5.0).unwrap();
    for u in [
        2.0f64.next_down(),
        5.0f64.next_up(),
        f64::NAN,
        f64::INFINITY,
    ] {
        let check = |e: Option<GeometryError>| match e {
            Some(GeometryError::ParameterOutOfDomain {
                parameter,
                domain: d,
            }) => {
                assert_eq!(parameter.to_bits(), u.to_bits());
                assert_eq!(d, domain);
            }
            other => panic!("{u}: {other:?}"),
        };
        check(c.evaluate(u).err());
        check(c.derivatives(u, 2).err());
        check(c2.evaluate(u).err());
        check(c2.derivatives(u, 2).err());
        for side in [Side::Before, Side::After] {
            check(c.derivatives_from(u, 2, side).err());
            check(c2.derivatives_from(u, 2, side).err());
        }
    }
}

#[test]
fn a_weight_sum_that_would_underflow_still_gives_the_point_and_derivatives() {
    let tiny = f64::from_bits(1);
    let c = NurbsCurve::new(
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        vec![Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 4.0, 6.0)],
        vec![tiny, tiny],
    )
    .unwrap();
    assert_eq!(c.evaluate(0.5), Ok(Point3::new(1.0, 2.0, 3.0)));
    let d = c.derivatives(0.5, 2).unwrap();
    assert_eq!(d.get(1), Some(Vector3::new(2.0, 4.0, 6.0)));
    assert_eq!(d.get(2), Some(Vector3::new(0.0, 0.0, 0.0)));
}

#[test]
fn derivatives_too_large_for_an_f64_are_an_overflow() {
    // Points far apart over a tiny domain: the first derivative is about
    // 1e300 / 1e-9.
    let c = NurbsCurve::new(
        knots(1, &[0.0, 0.0, 1e-9, 1e-9]),
        vec![Point3::new(-1e300, 0.0, 0.0), Point3::new(1e300, 0.0, 0.0)],
        vec![1.0, 1.0],
    )
    .unwrap();
    assert!(c.evaluate(5e-10).is_ok());
    assert_eq!(c.derivatives(5e-10, 1), Err(GeometryError::Overflow));
    let c2 = NurbsCurve2::new(
        knots(1, &[0.0, 0.0, 1e-9, 1e-9]),
        vec![Point2::new(-1e300, 0.0), Point2::new(1e300, 0.0)],
        vec![1.0, 1.0],
    )
    .unwrap();
    assert_eq!(
        c2.derivatives(5e-10, 1).err(),
        Some(GeometryError::Overflow)
    );
}

#[test]
fn derivatives_of_order_zero_are_the_point_alone() {
    let c = arc(1.0, 0.0, 1.0);
    let d = c.derivatives(0.5, 0).unwrap();
    assert_eq!(d.point(), c.evaluate(0.5).unwrap());
    assert_eq!(d.get(1), None);
    let c2 = arc2(1.0, 0.0, 1.0);
    let d2 = c2.derivatives(0.5, 0).unwrap();
    assert_eq!(d2.get(1), None::<Vector2>);
}
