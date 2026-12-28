//! Behavioural tests for `Surface::moved` on `NurbsSurface` (G1, part 3).
//!
//! Written before the implementation: it does not compile until the API lands.
//!
//! Target path: crates/nurbs/tests/moved_surface.rs. Exact oracle values:
//! `oracle/nurbs.py` (Fractions). Surface: bilinear, knots [0,0,1,1] in both
//! directions, points in the order `NurbsSurface::new` takes (`v` runs
//! fastest, index `i * nv + j`): (0,0,0), (0,6,0), (6,0,0), (6,6,6), all
//! weights 1. Moving transform Q1 = frame at (10,20,30), z=(1,2,2),
//! x_hint=(2,1,-2). `<=` for every bound; spec section 3.

use geometry::{
    Frame, GeometryError, MAX_DERIVATIVE_ORDER, Point3, RigidTransform, Surface, Vector3,
};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsSurface};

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
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn xf(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> RigidTransform {
    RigidTransform::new(Frame::new(pt(o), vec3(z), vec3(x), tol()).unwrap())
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

fn linear() -> KnotVector {
    KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap()
}

fn patch() -> NurbsSurface {
    NurbsSurface::new(
        linear(),
        linear(),
        vec![
            pt([0.0, 0.0, 0.0]),
            pt([0.0, 6.0, 0.0]),
            pt([6.0, 0.0, 0.0]),
            pt([6.0, 6.0, 6.0]),
        ],
        vec![1.0; 4],
    )
    .unwrap()
}

/// A rational 3x3 net (quadratic in u, linear in v) with a break in neither.
fn rational() -> NurbsSurface {
    let quad = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    let mut w = Vec::new();
    for i in 0..3 {
        for j in 0..2 {
            pts.push(pt([
                2.0 * i as f64,
                3.0 * j as f64,
                ((i * 2 + j) % 3) as f64,
            ]));
            w.push(1.0 + 0.25 * (i + j) as f64);
        }
    }
    NurbsSurface::new(quad, linear(), pts, w).unwrap()
}

/// Quadratic in both directions with a double interior knot in u, so
/// `u_breaks` is [1.0].
fn creased() -> NurbsSurface {
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut pts = Vec::new();
    for i in 0..5 {
        for j in 0..3 {
            pts.push(pt([
                2.0 * i as f64,
                2.0 * j as f64,
                ((i * 3 + j * 5) % 4) as f64,
            ]));
        }
    }
    NurbsSurface::new(ku, kv, pts, vec![1.0; 15]).unwrap()
}

fn all() -> Vec<(&'static str, NurbsSurface)> {
    vec![
        ("patch", patch()),
        ("rational", rational()),
        ("creased", creased()),
    ]
}

fn moved_nurbs(s: &NurbsSurface, t: &RigidTransform) -> NurbsSurface {
    let m = s.moved(t).unwrap();
    m.as_any()
        .downcast_ref::<NurbsSurface>()
        .expect("a NurbsSurface moves to a NurbsSurface")
        .clone()
}

fn biggest_point(s: &NurbsSurface) -> f64 {
    s.control_points()
        .iter()
        .map(|p| mag(arr(*p)))
        .fold(0.0, f64::max)
}

fn smallest_span(knots: &[f64]) -> f64 {
    knots
        .windows(2)
        .map(|w| w[1] - w[0])
        .filter(|d| *d > 0.0)
        .fold(f64::INFINITY, f64::min)
}

/// `D_k`, an upper bound on `sum_i |N_i^(k)|` for one direction's basis:
/// each order multiplies it by at most `2 q / smallest span` (degree `q`
/// falling), zero above the degree. Same derivation as moved_curve.rs.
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

/// Spec section 3 `M_(k,l)` for the moved surface (translation length
/// `mt`): an upper bound on the sum of the magnitudes of the terms of
/// `S^(k,l)`. `T_00 = mt + max |P|`. Equal weights: `Du_k Dv_l T_00`.
/// Rational, from `S = A / w` and `S^(k,l) = (A^(k,l) - sum C(k,i) C(l,j)
/// w^(i,j) S^(k-i,l-j)) / w` over `(i,j) != (0,0)` (Piegl and Tiller, The
/// NURBS Book): `T_kl = rho (Du_k Dv_l T_00 + sum C(k,i) C(l,j) Du_i Dv_j
/// T_(k-i)(l-j))`, `rho = w_max / w_min`.
fn term_bound(s: &NurbsSurface, mt: f64, k: usize, l: usize) -> f64 {
    let (ku, kv) = (s.u_knots().as_slice(), s.v_knots().as_slice());
    let (pu, pv) = (s.u_degree(), s.v_degree());
    let w = s.weights();
    let (w_min, w_max) = w.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), x| {
        (lo.min(*x), hi.max(*x))
    });
    let rational = w.iter().any(|x| *x != w[0]);
    let t00 = mt + biggest_point(s);
    let d = |i: usize, j: usize| basis_factor(ku, pu, i) * basis_factor(kv, pv, j);
    let mut t = vec![vec![0.0; l + 1]; k + 1];
    for a in 0..=k {
        for b in 0..=l {
            t[a][b] = if a == 0 && b == 0 {
                t00
            } else if !rational {
                d(a, b) * t00
            } else {
                let mut rest = 0.0;
                for i in 0..=a {
                    for j in 0..=b {
                        if i + j > 0 {
                            rest += binom(a, i) * binom(b, j) * d(i, j) * t[a - i][b - j];
                        }
                    }
                }
                (w_max / w_min) * (d(a, b) * t00 + rest)
            };
        }
    }
    t[k][l]
}

/// Spec section 3, normal of a NURBS surface (owner question 11). The normal
/// normalises `S_u x S_v`, so partials off by `dSu`, `dSv` move it by at most
/// about `2 (|dSu| |S_v| + |S_u| |dSv|) / |S_u x S_v|`. Each partial is
/// within `32 EPS T` on each of the two sides compared, so the bound is
/// `16 EPS + 128 EPS (T_10 |S_v| + |S_u| T_01) / |S_u x S_v|`; the 16 EPS is
/// the unit vector's own rounding. `mt` enters through `T`.
fn assert_normal(
    s: &NurbsSurface,
    moved: &dyn Surface,
    (u, v): (f64, f64),
    mt: f64,
    got: [f64; 3],
    want: [f64; 3],
    what: &str,
) {
    let d = moved.derivatives(u, v, 1).unwrap();
    let (su, sv) = (varr(d.get(1, 0).unwrap()), varr(d.get(0, 1).unwrap()));
    let c = [
        su[1] * sv[2] - su[2] * sv[1],
        su[2] * sv[0] - su[0] * sv[2],
        su[0] * sv[1] - su[1] * sv[0],
    ];
    let ratio = (term_bound(s, mt, 1, 0) * mag(sv) + mag(su) * term_bound(s, mt, 0, 1)) / mag(c);
    assert_within(got, want, 1.0, 16.0 + 128.0 * ratio, what);
}

// ------------------------------------------------------------- stored data

#[test]
fn control_points_move_to_the_oracle_and_weights_and_knots_do_not() {
    // oracle: Q1 sends (0,0,0), (0,6,0), (6,0,0), (6,6,6) to (10,20,30),
    // (6,24,28), (14,22,26), (12,30,28). Index order i*nv + j is kept.
    let s = patch();
    let m = moved_nurbs(&s, &q1());
    let want = [
        [10.0, 20.0, 30.0],
        [6.0, 24.0, 28.0],
        [14.0, 22.0, 26.0],
        [12.0, 30.0, 28.0],
    ];
    for (i, w) in want.iter().enumerate() {
        assert_within(arr(m.control_points()[i]), *w, 32.0, 60.0, "control point");
    }
    assert_eq!(m.weights(), s.weights());
    assert_eq!(m.u_knots(), s.u_knots());
    assert_eq!(m.v_knots(), s.v_knots());
    assert_eq!((m.u_degree(), m.v_degree()), (s.u_degree(), s.v_degree()));
}

#[test]
fn integer_cube_move_gives_exact_control_points() {
    // Turn x=(0,1,0), z=(0,0,1), translation (10,20,30): (x,y,z) ->
    // (10 - y, 20 + x, 30 + z). (0,0,0)->(10,20,30); (0,6,0)->(4,20,30);
    // (6,0,0)->(10,26,30); (6,6,6)->(4,26,36).
    let t = xf([10.0, 20.0, 30.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let m = moved_nurbs(&patch(), &t);
    let want = [
        [10.0, 20.0, 30.0],
        [4.0, 20.0, 30.0],
        [10.0, 26.0, 30.0],
        [4.0, 26.0, 36.0],
    ];
    for (i, w) in want.iter().enumerate() {
        assert_eq!(arr(m.control_points()[i]), *w, "control point {i}");
    }
    // S(1/2, 1/2) = (3,3,3/2) -> (10 - 3, 20 + 3, 30 + 3/2) = (7, 23, 31.5).
    assert_eq!(arr(m.evaluate(0.5, 0.5).unwrap()), [7.0, 23.0, 31.5]);
}

// ----------------------------------------------------------------- oracles

#[test]
fn moved_surface_matches_the_oracle() {
    // oracle: S(1/2,1/2) = (3,3,3/2) -> (21/2, 24, 28); S(1/4,3/4) =
    // (3/2, 9/2, 9/8) -> (67/8, 97/4, 113/4); S(0,0) -> (10,20,30);
    // S(1,1) -> (12,30,28).
    let m = patch().moved(&q1()).unwrap();
    for ((u, v), want) in [
        ((0.5, 0.5), [21.0 / 2.0, 24.0, 28.0]),
        ((0.25, 0.75), [67.0 / 8.0, 97.0 / 4.0, 113.0 / 4.0]),
        ((0.0, 0.0), [10.0, 20.0, 30.0]),
        ((1.0, 1.0), [12.0, 30.0, 28.0]),
    ] {
        assert_within(
            arr(m.evaluate(u, v).unwrap()),
            want,
            32.0,
            60.0,
            &format!("S({u},{v})"),
        );
    }
}

#[test]
fn moved_partials_and_normal_match_the_oracle() {
    // oracle at (1/2,1/2): S_u = (6,0,3) -> (5,4,-2); S_v = (0,6,3) ->
    // (-3,6,0); S_u x S_v = (-18,-18,36) -> rotation only (12,6,42), whose
    // unit vector is the moved normal.
    // M from term_bound with Q1's origin (37.4) in it; literal 10s ignored it.
    let s = patch();
    let mt = mag([10.0, 20.0, 30.0]);
    let m = s.moved(&q1()).unwrap();
    let d = m.derivatives(0.5, 0.5, 1).unwrap();
    assert_within(
        varr(d.get(1, 0).unwrap()),
        [5.0, 4.0, -2.0],
        32.0,
        term_bound(&s, mt, 1, 0),
        "S_u",
    );
    assert_within(
        varr(d.get(0, 1).unwrap()),
        [-3.0, 6.0, 0.0],
        32.0,
        term_bound(&s, mt, 0, 1),
        "S_v",
    );
    // `len` is the test's rounding of an exact value; the 16 EPS part of the
    // normal bound covers it.
    let len = (12.0f64 * 12.0 + 6.0 * 6.0 + 42.0 * 42.0).sqrt();
    let want = [12.0 / len, 6.0 / len, 42.0 / len];
    assert_normal(
        &s,
        &*m,
        (0.5, 0.5),
        mt,
        varr(m.normal(0.5, 0.5).unwrap()),
        want,
        "normal",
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
            if dot(z, x) == 0.0 {
                out.push(xf(t, z, x));
            }
        }
    }
    assert_eq!(out.len(), 24);
    out
}

#[test]
fn pure_cube_rotation_moves_points_and_partials_bitwise() {
    // Spec section 5: evaluation and every partial up to MAX_DERIVATIVE_ORDER
    // are bit for bit `apply_point` / `apply_vector` of the original's. The
    // normal is NOT claimed bitwise: it normalises `S_u x S_v`, whose length
    // sums squares in component order, which a permutation changes (spec
    // section 5, owner question 11). It is checked within the normal bound
    // with `mt = 0`, which here reduces to a few EPS.
    for t in cube([0.0; 3]) {
        for (name, s) in all() {
            let m = s.moved(&t).unwrap();
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for (fu, fv) in [(0.0, 0.0), (0.3, 0.7), (0.7, 0.2), (1.0, 1.0)] {
                let (u, v) = (ud.start() + fu * ud.length(), vd.start() + fv * vd.length());
                assert_eq!(
                    m.evaluate(u, v).unwrap(),
                    t.apply_point(s.evaluate(u, v).unwrap()).unwrap(),
                    "{name}"
                );
                let (od, md) = (
                    s.derivatives(u, v, 3).unwrap(),
                    m.derivatives(u, v, 3).unwrap(),
                );
                for total in 1..=3usize {
                    for j in 0..=total {
                        let i = total - j;
                        assert_eq!(
                            md.get(i, j).unwrap(),
                            t.apply_vector(od.get(i, j).unwrap()).unwrap(),
                            "{name} partial ({i},{j}) at ({u},{v})"
                        );
                    }
                }
                let want = varr(t.apply_vector(s.normal(u, v).unwrap()).unwrap());
                assert_normal(
                    &s,
                    &*m,
                    (u, v),
                    0.0,
                    varr(m.normal(u, v).unwrap()),
                    want,
                    name,
                );
            }
        }
    }
}

#[test]
fn pure_cube_rotation_keeps_the_highest_order_partials_bitwise() {
    // MAX_DERIVATIVE_ORDER, once, on one cube rotation per shape: the full
    // order is computed whatever the degrees (nurbs doc).
    let t = cube([0.0; 3]).into_iter().nth(7).unwrap();
    for (name, s) in all() {
        let m = s.moved(&t).unwrap();
        let (u, v) = (
            s.u_domain().start() + 0.3 * s.u_domain().length(),
            s.v_domain().start() + 0.6 * s.v_domain().length(),
        );
        let (od, md) = (
            s.derivatives(u, v, MAX_DERIVATIVE_ORDER).unwrap(),
            m.derivatives(u, v, MAX_DERIVATIVE_ORDER).unwrap(),
        );
        for (i, j) in [(MAX_DERIVATIVE_ORDER, 0), (0, MAX_DERIVATIVE_ORDER), (8, 8)] {
            assert_eq!(
                md.get(i, j).unwrap(),
                t.apply_vector(od.get(i, j).unwrap()).unwrap(),
                "{name} ({i},{j})"
            );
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

#[test]
fn sweep_moved_points_are_within_the_bound() {
    // Bound 32 EPS M, M = |t.origin| + the largest control point magnitude.
    let mut rng = Lcg(401);
    for _ in 0..60 {
        let t = rng.transform(1e3);
        for (name, s) in all() {
            let m = s.moved(&t).unwrap();
            let size = mag(arr(t.frame().origin())) + biggest_point(&s);
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for i in 0..=6 {
                for j in 0..=6 {
                    let u = ud.start() + ud.length() * (i as f64) / 6.0;
                    let v = vd.start() + vd.length() * (j as f64) / 6.0;
                    let want = arr(t.apply_point(s.evaluate(u, v).unwrap()).unwrap());
                    assert_within(arr(m.evaluate(u, v).unwrap()), want, 32.0, size, name);
                }
            }
        }
    }
}

#[test]
fn sweep_moved_normals_keep_their_sense_within_the_bound() {
    // Not a flat 16 EPS: the moved control points carry |t.origin| ~ 1e3,
    // and their rounding reaches the partials and so the normal.
    let mut rng = Lcg(403);
    for _ in 0..60 {
        let t = rng.transform(1e3);
        let mt = mag(arr(t.frame().origin()));
        for (name, s) in all() {
            let m = s.moved(&t).unwrap();
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for (fu, fv) in [(0.1, 0.1), (0.5, 0.5), (0.9, 0.4)] {
                let (u, v) = (ud.start() + fu * ud.length(), vd.start() + fv * vd.length());
                let want = varr(t.apply_vector(s.normal(u, v).unwrap()).unwrap());
                let got = varr(m.normal(u, v).unwrap());
                assert_normal(&s, &*m, (u, v), mt, got, want, name);
                assert!(dot(got, want) > 0.0, "{name}: normal reversed");
            }
        }
    }
}

#[test]
fn sweep_moved_partials_follow_apply_vector() {
    // M_(i,j) from term_bound (spec section 3), with |t.origin| in it.
    let mut rng = Lcg(405);
    for _ in 0..40 {
        let t = rng.transform(1e3);
        let mt = mag(arr(t.frame().origin()));
        for (name, s) in all() {
            let m = s.moved(&t).unwrap();
            let (u, v) = (
                s.u_domain().start() + 0.37 * s.u_domain().length(),
                s.v_domain().start() + 0.61 * s.v_domain().length(),
            );
            let (od, md) = (
                s.derivatives(u, v, 2).unwrap(),
                m.derivatives(u, v, 2).unwrap(),
            );
            for (i, j) in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
                let want = varr(t.apply_vector(od.get(i, j).unwrap()).unwrap());
                assert_within(
                    varr(md.get(i, j).unwrap()),
                    want,
                    32.0,
                    term_bound(&s, mt, i, j),
                    name,
                );
            }
        }
    }
}

// -------------------------------------------------------------- properties

#[test]
fn domains_and_breaks_are_unchanged_exactly() {
    let s = creased();
    assert_eq!(s.u_breaks(), vec![1.0], "the fixture has one u break");
    let m = s.moved(&q1()).unwrap();
    assert_eq!(m.u_domain(), s.u_domain());
    assert_eq!(m.v_domain(), s.v_domain());
    assert_eq!(m.u_breaks(), s.u_breaks());
    assert_eq!(m.v_breaks(), s.v_breaks());
}

#[test]
fn partials_from_each_side_of_a_crease_follow_apply_vector() {
    use geometry::Side;
    let s = creased();
    let t = q1();
    let m = s.moved(&t).unwrap();
    for side in [Side::Before, Side::After] {
        let od = s.derivatives_from(1.0, 0.5, 1, side, Side::After).unwrap();
        let md = m.derivatives_from(1.0, 0.5, 1, side, Side::After).unwrap();
        let want = varr(t.apply_vector(od.get(1, 0).unwrap()).unwrap());
        let m10 = term_bound(&s, mag(arr(t.frame().origin())), 1, 0);
        assert_within(
            varr(md.get(1, 0).unwrap()),
            want,
            32.0,
            m10,
            "S_u side limit",
        );
    }
}

#[test]
fn out_of_domain_parameters_fail_identically() {
    let s = patch();
    let m = s.moved(&q1()).unwrap();
    let past = f64::from_bits(1.0f64.to_bits() + 1);
    assert!(m.evaluate(1.0, 1.0).is_ok());
    assert_eq!(m.evaluate(past, 0.5).err(), s.evaluate(past, 0.5).err());
    assert!(matches!(
        m.evaluate(0.5, past),
        Err(GeometryError::ParameterOutOfDomain { .. })
    ));
    assert_eq!(
        m.evaluate(0.5, -1e-300).err(),
        s.evaluate(0.5, -1e-300).err()
    );
}

#[test]
fn moving_twice_equals_moving_by_the_composition() {
    let (a, b) = (
        q1(),
        xf([-5.0, 7.0, 1.0], [2.0, 3.0, 6.0], [3.0, -6.0, 2.0]),
    );
    let ab = a.compose(&b).unwrap();
    for (name, s) in all() {
        let (twice, once) = (
            s.moved(&b).unwrap().moved(&a).unwrap(),
            s.moved(&ab).unwrap(),
        );
        // M = |a.origin| + |b.origin| + max |P|; 64 EPS: two computed images
        // of one point, each within 32 EPS M (spec section 3).
        let size = mag(arr(a.frame().origin())) + mag(arr(b.frame().origin())) + biggest_point(&s);
        let (ud, vd) = (s.u_domain(), s.v_domain());
        for i in 0..=4 {
            for j in 0..=4 {
                let u = ud.start() + ud.length() * (i as f64) / 4.0;
                let v = vd.start() + vd.length() * (j as f64) / 4.0;
                assert_within(
                    arr(twice.evaluate(u, v).unwrap()),
                    arr(once.evaluate(u, v).unwrap()),
                    64.0,
                    size,
                    name,
                );
            }
        }
    }
}

#[test]
fn identity_move_returns_an_equal_surface() {
    for (name, s) in all() {
        let m = s.moved(&RigidTransform::IDENTITY).unwrap();
        assert_eq!(
            m.as_any().downcast_ref::<NurbsSurface>(),
            Some(&s),
            "{name}"
        );
    }
}

#[test]
fn moved_bounding_box_holds_every_moved_sample() {
    let mut rng = Lcg(407);
    for _ in 0..30 {
        let t = rng.transform(1e3);
        for (name, s) in all() {
            let m = s.moved(&t).unwrap();
            let b = m.bounding_box().unwrap();
            let (ud, vd) = (s.u_domain(), s.v_domain());
            for i in 0..=8 {
                for j in 0..=8 {
                    let u = ud.start() + ud.length() * (i as f64) / 8.0;
                    let v = vd.start() + vd.length() * (j as f64) / 8.0;
                    assert!(b.contains(m.evaluate(u, v).unwrap()), "{name} at ({u},{v})");
                }
            }
        }
    }
}

// ------------------------------------------------------------ dynamic range

#[test]
fn moves_keep_micron_precision_at_a_kilometre() {
    let sizes = [0.0, 1e-5, 1.0, 1e3, 1e6];
    for &place in &[0.0, 1e6] {
        let far = |p: [f64; 3]| pt([p[0] + place, p[1] - place, p[2] + place / 2.0]);
        let s = NurbsSurface::new(
            linear(),
            linear(),
            vec![
                far([0.0, 0.0, 0.0]),
                far([0.0, 6.0, 0.0]),
                far([6.0, 0.0, 0.0]),
                far([6.0, 6.0, 6.0]),
            ],
            vec![1.0; 4],
        )
        .unwrap();
        for &shift in &sizes {
            for sign in [1.0, -1.0] {
                let t = xf(
                    [sign * shift, -sign * shift, sign * shift],
                    [1.0, 2.0, 3.0],
                    [-3.0, 1.0, 0.5],
                );
                let m = s.moved(&t).unwrap();
                let size = mag(arr(t.frame().origin())) + biggest_point(&s);
                for (u, v) in [(0.0, 0.0), (0.25, 0.75), (1.0, 1.0)] {
                    let want = arr(t.apply_point(s.evaluate(u, v).unwrap()).unwrap());
                    let got = arr(m.evaluate(u, v).unwrap());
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
fn moving_there_and_back_returns_the_surface_within_bound() {
    let t = q1();
    let inv = t.inverse().unwrap();
    for (name, s) in all() {
        let back = s.moved(&t).unwrap().moved(&inv).unwrap();
        let size =
            mag(arr(t.frame().origin())) + mag(arr(inv.frame().origin())) + biggest_point(&s);
        assert_eq!(
            (back.u_domain(), back.v_domain()),
            (s.u_domain(), s.v_domain()),
            "{name}"
        );
        let (ud, vd) = (s.u_domain(), s.v_domain());
        for i in 0..=4 {
            for j in 0..=4 {
                let u = ud.start() + ud.length() * (i as f64) / 4.0;
                let v = vd.start() + vd.length() * (j as f64) / 4.0;
                assert_within(
                    arr(back.evaluate(u, v).unwrap()),
                    arr(s.evaluate(u, v).unwrap()),
                    64.0,
                    size,
                    name,
                );
            }
        }
    }
}
