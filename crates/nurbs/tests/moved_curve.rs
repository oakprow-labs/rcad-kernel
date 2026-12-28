//! Behavioural tests for `Curve::moved` on `NurbsCurve` (G1, part 2).
//!
//! Written before the implementation: it does not compile until the API lands.
//!
//! Target path: crates/nurbs/tests/moved_curve.rs. Exact oracle values:
//! `oracle/nurbs.py` (Fractions). Curve: degree 2, knots [0,0,0,1,1,1],
//! points (6,0,0), (6,6,0), (0,6,0), weights (1, 1/2, 1). Moving transform
//! Q1 = frame at (10,20,30), z=(1,2,2), x_hint=(2,1,-2). Control points under
//! Q1 are exact integers in the oracle; the f64 axes are thirds rounded, so
//! the moved f64 points are compared within the 32 EPS M bound, not `==`.
//! Affine invariance of NURBS: Piegl and Tiller, The NURBS Book (cited in
//! design.md References). `<=` for every bound.

use geometry::{
    Circle, Curve, Curve2, Frame, GeometryError, MAX_DERIVATIVE_ORDER, ParameterRange, Plane,
    Point3, RigidTransform, Surface, Vector3,
};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsCurve};

const EPS: f64 = f64::EPSILON;

fn tol() -> Tolerance {
    Tolerance::default()
}
fn pt(a: [f64; 3]) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}
fn vec3(a: [f64; 3]) -> Vector3 {
    Vector3::new(a[0], a[1], a[2])
}
fn arr(p: Point3) -> [f64; 3] {
    [p.x, p.y, p.z]
}
fn varr(v: Vector3) -> [f64; 3] {
    [v.x, v.y, v.z]
}
fn dist(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}
fn mag(a: [f64; 3]) -> f64 {
    dist(a, [0.0; 3])
}
fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(pt(o), vec3(z), vec3(x), tol()).unwrap()
}
fn xf(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(o, z, x))
}
fn q1() -> RigidTransform {
    xf([10.0, 20.0, 30.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0])
}
/// `|got - want| <= k * EPS * m`, `<=`. Where a Q1 oracle case passes a
/// literal `60.0` (or `60.0 + u`, `60.0 + s`), it is spec section 3's M
/// rounded up: |Q1 origin| = |(10,20,30)| = 37.42 plus the case's own terms,
/// at most 22.6 in this file (shape origin terms 6, radius or |u|+|v| up to
/// 9, largest control point up to 18 summed by components). Each site's sum
/// is in the comment above it or in CARD.md; anything else is computed.
fn assert_within(got: [f64; 3], want: [f64; 3], k: f64, m: f64, what: &str) {
    let d = dist(got, want);
    assert!(
        d <= k * EPS * m,
        "{what}: error {d:e} > {:e} (got {got:?}, want {want:?})",
        k * EPS * m
    );
}

fn quad() -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            pt([6.0, 0.0, 0.0]),
            pt([6.0, 6.0, 0.0]),
            pt([0.0, 6.0, 0.0]),
        ],
        vec![1.0, 0.5, 1.0],
    )
    .unwrap()
}

/// A quadratic with a double interior knot, so a break at u = 1.
fn with_break() -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap(),
        vec![
            pt([0.0, 0.0, 0.0]),
            pt([2.0, 3.0, 1.0]),
            pt([4.0, 0.0, 2.0]),
            pt([6.0, -3.0, 1.0]),
            pt([8.0, 0.0, 0.0]),
        ],
        vec![1.0, 2.0, 1.0, 0.5, 1.0],
    )
    .unwrap()
}

fn moved_nurbs(c: &NurbsCurve, t: &RigidTransform) -> NurbsCurve {
    let m = c.moved(t).unwrap();
    m.as_any()
        .downcast_ref::<NurbsCurve>()
        .expect("a NurbsCurve moves to a NurbsCurve")
        .clone()
}

// ------------------------------------------------------------- stored data

#[test]
fn control_points_move_to_the_oracle_and_weights_and_knots_do_not() {
    // oracle/nurbs.py: Q1 sends (6,0,0), (6,6,0), (0,6,0) to (14,22,26),
    // (10,26,24), (6,24,28). Weights and knots are bitwise unchanged.
    let c = quad();
    let m = moved_nurbs(&c, &q1());
    let want = [[14.0, 22.0, 26.0], [10.0, 26.0, 24.0], [6.0, 24.0, 28.0]];
    for (i, w) in want.iter().enumerate() {
        assert_within(arr(m.control_points()[i]), *w, 32.0, 60.0, "control point");
    }
    assert_eq!(m.weights(), c.weights());
    assert_eq!(m.knots(), c.knots());
    assert_eq!(m.knots().as_slice(), c.knots().as_slice());
    assert_eq!(m.degree(), c.degree());
}

#[test]
fn integer_cube_move_gives_exact_control_points() {
    // Turn x=(0,1,0), z=(0,0,1), translation (10,20,30): X=(0,1,0),
    // Y=(-1,0,0), Z=(0,0,1). (6,0,0) -> (10,26,30); (6,6,0) -> (4,26,30);
    // (0,6,0) -> (4,20,30). Compared with `==`.
    let t = xf([10.0, 20.0, 30.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let m = moved_nurbs(&quad(), &t);
    assert_eq!(arr(m.control_points()[0]), [10.0, 26.0, 30.0]);
    assert_eq!(arr(m.control_points()[1]), [4.0, 26.0, 30.0]);
    assert_eq!(arr(m.control_points()[2]), [4.0, 20.0, 30.0]);
    // C(1/2) = (4,4,0) in exact arithmetic (oracle) -> (10 - 4, 20 + 4, 30) = (6, 24, 30).
    // The rational evaluation itself is not exact (weights 1, 1/2, 1 divide),
    // so this one is a bound: M = |t.origin| + the largest control point.
    assert_within(
        arr(m.evaluate(0.5).unwrap()),
        [6.0, 24.0, 30.0],
        32.0,
        mag([10.0, 20.0, 30.0]) + 8.5,
        "C(1/2)",
    );
}

// ----------------------------------------------------------------- oracles

#[test]
fn moved_curve_matches_the_oracle_at_dyadic_parameters() {
    // oracle: C(u) moved by Q1 at u = 0, 1/4, 1/2, 3/4, 1:
    // (14,22,26), (162/13, 300/13, 334/13), (10,24,26),
    // (98/13, 316/13, 350/13), (6,24,28). M ~ 60.
    let m = quad().moved(&q1()).unwrap();
    for (u, want) in [
        (0.0, [14.0, 22.0, 26.0]),
        (0.25, [162.0 / 13.0, 300.0 / 13.0, 334.0 / 13.0]),
        (0.5, [10.0, 24.0, 26.0]),
        (0.75, [98.0 / 13.0, 316.0 / 13.0, 350.0 / 13.0]),
        (1.0, [6.0, 24.0, 28.0]),
    ] {
        assert_within(
            arr(m.evaluate(u).unwrap()),
            want,
            32.0,
            60.0,
            &format!("C({u})"),
        );
    }
}

#[test]
fn moved_derivatives_match_the_oracle() {
    // oracle: C'(0) = (0,6,0) -> rotation only (-4,4,-2);
    // C'(1/2) = (-8,8,0) -> (-32/3, 8/3, 8/3).
    // M_1 from term_bounds: Q1's origin (37.4) is in it, since the moved
    // control points carry it (a literal 12 ignored that).
    let m = quad().moved(&q1()).unwrap();
    let m1 = term_bounds(&quad(), mag([10.0, 20.0, 30.0]), 1)[1];
    let d0 = m.derivatives(0.0, 1).unwrap().get(1).unwrap();
    assert_within(varr(d0), [-4.0, 4.0, -2.0], 32.0, m1, "C'(0)");
    let dh = m.derivatives(0.5, 1).unwrap().get(1).unwrap();
    assert_within(
        varr(dh),
        [-32.0 / 3.0, 8.0 / 3.0, 8.0 / 3.0],
        32.0,
        m1,
        "C'(1/2)",
    );
}

// ------------------------------------------------- exactness, cube rotations

fn cube(t: [f64; 3]) -> Vec<RigidTransform> {
    let axes: [[f64; 3]; 6] = [
        [1.0, 0.0, 0.0],
        [-1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, -1.0, 0.0],
        [0.0, 0.0, 1.0],
        [0.0, 0.0, -1.0],
    ];
    let mut out = Vec::new();
    for z in axes {
        for x in axes {
            if z[0] * x[0] + z[1] * x[1] + z[2] * x[2] == 0.0 {
                out.push(xf(t, z, x));
            }
        }
    }
    assert_eq!(out.len(), 24);
    out
}

#[test]
fn pure_cube_rotation_moves_evaluation_and_every_derivative_bitwise() {
    // Spec section 5: zero translation, a signed permutation of the control
    // points, weights unchanged: de Boor works per component, so the moved
    // curve evaluates bit for bit as `apply_point(original.evaluate(u))`,
    // and every derivative to MAX_DERIVATIVE_ORDER as `apply_vector`.
    for t in cube([0.0; 3]) {
        for c in [quad(), with_break()] {
            let m = c.moved(&t).unwrap();
            let d = c.domain();
            for u in [
                d.start(),
                d.start() + 0.3 * d.length(),
                d.start() + 0.7 * d.length(),
                d.end(),
            ] {
                assert_eq!(
                    m.evaluate(u).unwrap(),
                    t.apply_point(c.evaluate(u).unwrap()).unwrap(),
                    "u = {u}"
                );
                let (od, md) = (
                    c.derivatives(u, MAX_DERIVATIVE_ORDER).unwrap(),
                    m.derivatives(u, MAX_DERIVATIVE_ORDER).unwrap(),
                );
                for k in 1..=MAX_DERIVATIVE_ORDER {
                    assert_eq!(
                        md.get(k).unwrap(),
                        t.apply_vector(od.get(k).unwrap()).unwrap(),
                        "derivative {k} at {u}"
                    );
                }
            }
        }
    }
}

// --------------------------------------------- general rotations: bounds

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64 / (1u64 << 52) as f64) - 1.0
    }
    fn triple(&mut self, s: f64) -> [f64; 3] {
        [self.next() * s, self.next() * s, self.next() * s]
    }
    fn transform(&mut self, s: f64) -> RigidTransform {
        loop {
            let (z, x, o) = (self.triple(1.0), self.triple(1.0), self.triple(s));
            if let Ok(f) = Frame::new(pt(o), vec3(z), vec3(x), tol()) {
                return RigidTransform::new(f);
            }
        }
    }
}

fn biggest_point(c: &NurbsCurve) -> f64 {
    c.control_points()
        .iter()
        .map(|p| mag(arr(*p)))
        .fold(0.0, f64::max)
}

/// The smallest non-zero span between consecutive knots.
fn smallest_span(knots: &[f64]) -> f64 {
    knots
        .windows(2)
        .map(|w| w[1] - w[0])
        .filter(|d| *d > 0.0)
        .fold(f64::INFINITY, f64::min)
}

/// `D_k`, an upper bound on `sum_i |N_i^(k)(u)|` for the degree-`p` basis
/// on `knots`. Differentiating a degree-`q` B-spline gives two degree-`q-1`
/// ones with coefficients `q / (knot difference)`, each difference at least
/// the smallest span, and the basis sums to 1; so each order multiplies the
/// sum by at most `2 q / span`. Zero above the degree. (Spec section 3.)
fn basis_factor(knots: &[f64], p: usize, k: usize) -> f64 {
    if k > p {
        return 0.0;
    }
    let span = smallest_span(knots);
    (0..k).map(|j| 2.0 * (p - j) as f64 / span).product()
}

fn binom(n: usize, k: usize) -> f64 {
    (0..k).fold(1.0, |a, i| a * (n - i) as f64 / (i + 1) as f64)
}

/// Spec section 3 `M_k` for a NURBS curve moved by a transform whose origin
/// has length `mt`, for k = 0..=order: an upper bound on the sum of the
/// magnitudes of the terms of the k-th derivative.
///
/// `T_0 = mt + max |P_i|`. The translation is in every order because the
/// moved control points store `R P + t` rounded, and the `t` parts of a
/// derivative cancel only in exact arithmetic. Equal weights (polynomial):
/// `T_k = D_k T_0`. Otherwise, from `C = A / w` and
/// `C^(k) = (A^(k) - sum_{j=1..k} C(k,j) w^(j) C^(k-j)) / w` (Piegl and
/// Tiller, The NURBS Book, rational derivatives), with `w >= w_min`:
/// `T_k = rho (D_k T_0 + sum_{j=1..k} C(k,j) D_j T_{k-j})`, `rho = w_max / w_min`.
fn term_bounds(c: &NurbsCurve, mt: f64, order: usize) -> Vec<f64> {
    let knots = c.knots().as_slice();
    let p = c.degree();
    let w = c.weights();
    let (w_min, w_max) = w.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), x| {
        (lo.min(*x), hi.max(*x))
    });
    let rational = w.iter().any(|x| *x != w[0]);
    let t0 = mt + biggest_point(c);
    let mut t = vec![t0];
    for k in 1..=order {
        let d = |j: usize| basis_factor(knots, p, j);
        let tk = if rational {
            let rest: f64 = (1..=k).map(|j| binom(k, j) * d(j) * t[k - j]).sum();
            (w_max / w_min) * (d(k) * t0 + rest)
        } else {
            d(k) * t0
        };
        t.push(tk);
    }
    t
}

#[test]
fn sweep_moved_evaluation_is_within_the_bound() {
    // Bound 32 EPS M, M = |t.origin| + the largest control point magnitude.
    let mut rng = Lcg(301);
    for _ in 0..100 {
        let t = rng.transform(1e3);
        for c in [quad(), with_break()] {
            let m = c.moved(&t).unwrap();
            let size = mag(arr(t.frame().origin())) + biggest_point(&c);
            let d = c.domain();
            for i in 0..=10 {
                let u = d.start() + d.length() * (i as f64) / 10.0;
                let want = arr(t.apply_point(c.evaluate(u).unwrap()).unwrap());
                assert_within(arr(m.evaluate(u).unwrap()), want, 32.0, size, "evaluate");
            }
        }
    }
}

#[test]
fn sweep_moved_derivatives_follow_apply_vector() {
    // M_k from term_bounds (spec section 3), with |t.origin| in it.
    let mut rng = Lcg(303);
    for _ in 0..50 {
        let t = rng.transform(1e3);
        let mt = mag(arr(t.frame().origin()));
        for c in [quad(), with_break()] {
            let m = c.moved(&t).unwrap();
            let u = c.domain().start() + 0.37 * c.domain().length();
            let (od, md) = (c.derivatives(u, 3).unwrap(), m.derivatives(u, 3).unwrap());
            let bounds = term_bounds(&c, mt, 3);
            // `bounds` has one entry per order, 0 to 3.
            for (k, &bound) in bounds.iter().enumerate().skip(1) {
                let want = varr(t.apply_vector(od.get(k).unwrap()).unwrap());
                assert_within(
                    varr(md.get(k).unwrap()),
                    want,
                    32.0,
                    bound,
                    &format!("derivative {k}"),
                );
            }
        }
    }
}

// -------------------------------------------------------------- properties

#[test]
fn domain_and_breaks_are_unchanged_exactly() {
    let c = with_break();
    assert_eq!(c.breaks(), vec![1.0], "the fixture has one break");
    let m = c.moved(&q1()).unwrap();
    assert_eq!(m.domain(), c.domain());
    assert_eq!(m.breaks(), c.breaks());
}

#[test]
fn derivatives_from_each_side_of_a_break_follow_apply_vector() {
    use geometry::Side;
    let c = with_break();
    let t = q1();
    let m = c.moved(&t).unwrap();
    for side in [Side::Before, Side::After] {
        let want = varr(
            t.apply_vector(c.derivatives_from(1.0, 2, side).unwrap().get(1).unwrap())
                .unwrap(),
        );
        let got = varr(m.derivatives_from(1.0, 2, side).unwrap().get(1).unwrap());
        let m1 = term_bounds(&c, mag(arr(t.frame().origin())), 1)[1];
        assert_within(got, want, 32.0, m1, "side limit");
    }
}

#[test]
fn rational_circle_keeps_its_weights_bitwise() {
    // from_circle's weights are cosines of half-arcs: irrational, so any
    // recomputation would show. The moved curve carries the same bits.
    let circle = Circle::new(
        frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        6.0,
        ParameterRange::FULL_TURN,
        tol(),
    )
    .unwrap();
    let c = NurbsCurve::from_circle(&circle).unwrap();
    let m = moved_nurbs(&c, &q1());
    assert_eq!(m.weights(), c.weights());
    assert_eq!(m.knots(), c.knots());
    for u in [0.0, 0.3, 1.1, 2.9] {
        let u = c.domain().start() + u * c.domain().length() / 3.0;
        let want = arr(q1().apply_point(c.evaluate(u).unwrap()).unwrap());
        let m_spec = mag(arr(q1().frame().origin())) + biggest_point(&c);
        assert_within(arr(m.evaluate(u).unwrap()), want, 32.0, m_spec, "circle");
    }
}

#[test]
fn out_of_domain_parameter_fails_identically() {
    let c = quad();
    let m = c.moved(&q1()).unwrap();
    let past = f64::from_bits(1.0f64.to_bits() + 1);
    assert!(m.evaluate(1.0).is_ok());
    assert_eq!(m.evaluate(past).err(), c.evaluate(past).err());
    assert!(matches!(
        m.evaluate(past),
        Err(GeometryError::ParameterOutOfDomain { .. })
    ));
    assert_eq!(m.evaluate(-1e-300).err(), c.evaluate(-1e-300).err());
}

#[test]
fn moving_twice_equals_moving_by_the_composition() {
    let (a, b) = (
        q1(),
        xf([-5.0, 7.0, 1.0], [2.0, 3.0, 6.0], [3.0, -6.0, 2.0]),
    );
    let ab = a.compose(&b).unwrap();
    for c in [quad(), with_break()] {
        let (twice, once) = (
            c.moved(&b).unwrap().moved(&a).unwrap(),
            c.moved(&ab).unwrap(),
        );
        // M = |a.origin| + |b.origin| + max |P|; 64 EPS: two computed images
        // of one point, each within 32 EPS M (spec section 3).
        let size = mag(arr(a.frame().origin())) + mag(arr(b.frame().origin())) + biggest_point(&c);
        for i in 0..=8 {
            let u = c.domain().start() + c.domain().length() * (i as f64) / 8.0;
            assert_within(
                arr(twice.evaluate(u).unwrap()),
                arr(once.evaluate(u).unwrap()),
                64.0,
                size,
                "twice vs once",
            );
        }
    }
}

#[test]
fn identity_move_returns_an_equal_curve() {
    let c = with_break();
    let m = c.moved(&RigidTransform::IDENTITY).unwrap();
    assert_eq!(m.as_any().downcast_ref::<NurbsCurve>(), Some(&c));
}

#[test]
fn moved_bounding_box_holds_every_moved_sample() {
    let mut rng = Lcg(307);
    for _ in 0..50 {
        let t = rng.transform(1e3);
        for c in [quad(), with_break()] {
            let m = c.moved(&t).unwrap();
            let b = m.bounding_box().unwrap();
            for i in 0..=20 {
                let u = c.domain().start() + c.domain().length() * (i as f64) / 20.0;
                assert!(b.contains(m.evaluate(u).unwrap()), "u = {u}");
            }
        }
    }
}

// ------------------------------------------------------------ dynamic range

#[test]
fn moves_keep_micron_precision_at_a_kilometre() {
    let sizes = [0.0, 1e-5, 1.0, 1e3, 1e6];
    for &place in &[0.0, 1e6] {
        let far = |p: [f64; 3]| [p[0] + place, p[1] - place, p[2] + place / 2.0];
        let c = NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                pt(far([6.0, 0.0, 0.0])),
                pt(far([6.0, 6.0, 0.0])),
                pt(far([0.0, 6.0, 0.0])),
            ],
            vec![1.0, 0.5, 1.0],
        )
        .unwrap();
        for &shift in &sizes {
            for sign in [1.0, -1.0] {
                let t = xf(
                    [sign * shift, -sign * shift, sign * shift],
                    [1.0, 2.0, 3.0],
                    [-3.0, 1.0, 0.5],
                );
                let m = c.moved(&t).unwrap();
                let size = mag(arr(t.frame().origin())) + biggest_point(&c);
                for u in [0.0, 0.25, 0.5, 1.0] {
                    let want = arr(t.apply_point(c.evaluate(u).unwrap()).unwrap());
                    let got = arr(m.evaluate(u).unwrap());
                    assert!(
                        dist(got, want) <= 1e-7,
                        "{:e} mm (place {place}, shift {shift})",
                        dist(got, want)
                    );
                    assert_within(got, want, 32.0, size, "dynamic range");
                }
            }
        }
    }
}

#[test]
fn moving_there_and_back_returns_the_curve_within_bound() {
    // moved(moved(C, t), t^-1) ~ C: 64 EPS M, M the sum of both origins and
    // the largest control point (two computed images of one point).
    let t = q1();
    let inv = t.inverse().unwrap();
    for c in [quad(), with_break()] {
        let back = c.moved(&t).unwrap().moved(&inv).unwrap();
        let size =
            mag(arr(t.frame().origin())) + mag(arr(inv.frame().origin())) + biggest_point(&c);
        assert_eq!(back.domain(), c.domain());
        for i in 0..=8 {
            let u = c.domain().start() + c.domain().length() * (i as f64) / 8.0;
            assert_within(
                arr(back.evaluate(u).unwrap()),
                arr(c.evaluate(u).unwrap()),
                64.0,
                size,
                "there and back",
            );
        }
    }
}

// -------------------------------- with Surface::moved: p-curves on a plane

#[test]
fn p_curve_on_a_plane_is_untouched_and_still_traces_the_moved_edge() {
    // The plane at the world frame; the circle lies in it. The p-curve
    // is not moved; moved plane at p(t) equals moved curve at t.
    let circle = Circle::new(
        frame([1.0, 2.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        3.0,
        ParameterRange::FULL_TURN,
        tol(),
    )
    .unwrap();
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (curve, pcurve) = NurbsCurve::from_circle_on_plane(&circle, &f, tol()).unwrap();
    let pcurve_before = pcurve.clone();
    let plane = Plane::new(
        f,
        ParameterRange::new(-10.0, 10.0).unwrap(),
        ParameterRange::new(-10.0, 10.0).unwrap(),
        tol(),
    )
    .unwrap();
    let t = q1();
    let (mc, mp) = (curve.moved(&t).unwrap(), plane.moved(&t).unwrap());
    for i in 0..=8 {
        let s = curve.domain().start() + curve.domain().length() * (i as f64) / 8.0;
        let uv = pcurve.evaluate(s).unwrap();
        // 64 EPS M: the moved plane at p(s) and the moved curve at s are two
        // computed images of one point, each within 32 EPS M (spec section
        // 3); M = |t.origin| + the larger of the two shapes' own terms.
        let m_spec =
            mag(arr(t.frame().origin())) + biggest_point(&curve).max(uv.u.abs() + uv.v.abs());
        assert_within(
            arr(mp.evaluate(uv.u, uv.v).unwrap()),
            arr(mc.evaluate(s).unwrap()),
            64.0,
            m_spec,
            "S(p(s)) vs C(s)",
        );
    }
    assert_eq!(pcurve, pcurve_before);
}

#[test]
fn rational_circle_on_a_plane_moves_with_its_plane() {
    // from_circle_on_plane: the moved curve and the moved plane at the
    // unchanged p-curve agree, for a quarter-turn arc and a tilted move.
    let circle = Circle::new(
        frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        5.0,
        ParameterRange::new(0.0, 2.0).unwrap(),
        tol(),
    )
    .unwrap();
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (curve, pcurve) = NurbsCurve::from_circle_on_plane(&circle, &f, tol()).unwrap();
    let plane = Plane::new(
        f,
        ParameterRange::new(-10.0, 10.0).unwrap(),
        ParameterRange::new(-10.0, 10.0).unwrap(),
        tol(),
    )
    .unwrap();
    let t = xf([300.0, -200.0, 100.0], [1.0, 2.0, 3.0], [-3.0, 1.0, 0.5]);
    let (mc, mp) = (curve.moved(&t).unwrap(), plane.moved(&t).unwrap());
    for i in 0..=8 {
        let s = curve.domain().start() + curve.domain().length() * (i as f64) / 8.0;
        let uv = pcurve.evaluate(s).unwrap();
        let m_spec =
            mag(arr(t.frame().origin())) + biggest_point(&curve).max(uv.u.abs() + uv.v.abs());
        assert_within(
            arr(mp.evaluate(uv.u, uv.v).unwrap()),
            arr(mc.evaluate(s).unwrap()),
            64.0,
            m_spec,
            "S(p(s)) vs C(s)",
        );
    }
}
