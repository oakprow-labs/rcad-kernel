//! Knot insertion on a surface, and its curves at constant `u` or `v`.
//!
//! The oracles are control points worked out by hand, the surface before the
//! change at equal parameters, a patch of the unit sphere whose points have a
//! closed form, and the net itself, where a curve must return a row exactly.

use geometry::{Curve, Point3, Surface, Vector3};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsError, NurbsSurface};

/// The smallest positive `f64`, a subnormal.
const SUB: f64 = 5e-324;

struct Random(u64);

impl Random {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn between(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
}

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

/// The knots of one polynomial piece over `[0, 1]`.
fn piece(degree: usize) -> KnotVector {
    let mut t = vec![0.0; degree + 1];
    t.extend(vec![1.0; degree + 1]);
    knots(degree, &t)
}

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// Knots over `[-2, 3]`: single -1.25 and 1.5, and 0 twice from degree 2 up.
fn u_knots(degree: usize) -> KnotVector {
    let mut t = vec![-2.0; degree + 1];
    t.push(-1.25);
    t.extend(vec![0.0; degree.min(2)]);
    t.push(1.5);
    t.extend(vec![3.0; degree + 1]);
    knots(degree, &t)
}

/// Knots over `[1, 4]` with a single 2.
fn v_knots(degree: usize) -> KnotVector {
    let mut t = vec![1.0; degree + 1];
    t.push(2.0);
    t.extend(vec![4.0; degree + 1]);
    knots(degree, &t)
}

/// A random surface of the given degrees, whose coordinates are in `[-s, s]`
/// and weights in `[0.2, 5]`. The net is not square.
fn random_surface(random: &mut Random, p: usize, q: usize, s: f64) -> NurbsSurface {
    let (u, v) = (u_knots(p), v_knots(q));
    let n = u.control_point_count() * v.control_point_count();
    let points = (0..n)
        .map(|_| {
            let x = random.between(-s, s);
            let y = random.between(-s, s);
            pt(x, y, random.between(-s, s))
        })
        .collect();
    let weights = (0..n).map(|_| random.between(0.2, 5.0)).collect();
    NurbsSurface::new(u, v, points, weights).unwrap()
}

/// The same surface with `u` and `v` exchanged.
fn transposed(s: &NurbsSurface) -> NurbsSurface {
    let (nu, nv) = (
        s.u_knots().control_point_count(),
        s.v_knots().control_point_count(),
    );
    let at = |i: usize, j: usize| i * nv + j;
    let points = (0..nv)
        .flat_map(|j| (0..nu).map(move |i| at(i, j)))
        .map(|k| s.control_points()[k])
        .collect();
    let weights = (0..nv)
        .flat_map(|j| (0..nu).map(move |i| at(i, j)))
        .map(|k| s.weights()[k])
        .collect();
    NurbsSurface::new(s.v_knots().clone(), s.u_knots().clone(), points, weights).unwrap()
}

/// Degrees (2, 1), knots 0 and 1 only, and weights that are not a product of
/// a `u` part and a `v` part.
fn hand_patch_with(weights: [f64; 6]) -> NurbsSurface {
    let points = vec![
        pt(0.0, 0.0, 0.0),
        pt(0.0, 0.0, 8.0),
        pt(4.0, 8.0, 0.0),
        pt(4.0, 8.0, 8.0),
        pt(8.0, 0.0, 4.0),
        pt(8.0, 0.0, 12.0),
    ];
    NurbsSurface::new(piece(2), piece(1), points, weights.to_vec()).unwrap()
}

fn hand_patch() -> NurbsSurface {
    hand_patch_with([1.0, 1.0, 3.0, 1.0, 1.0, 1.0])
}

/// The hand patch with `a` in column 0 and `b` in column 1.
fn hand_patch_columns(a: [f64; 3], b: [f64; 3]) -> NurbsSurface {
    hand_patch_with([a[0], b[0], a[1], b[1], a[2], b[2]])
}

fn bits(x: f64) -> u64 {
    x.to_bits()
}

fn same_points(a: &[Point3], b: &[Point3]) -> bool {
    a.len() == b.len()
        && a.iter()
            .zip(b)
            .all(|(a, b)| [a.x, a.y, a.z].map(bits) == [b.x, b.y, b.z].map(bits))
}

fn same_weights(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(a, b)| bits(*a) == bits(*b))
}

/// Whether two surfaces have every number of their parts equal, bit for bit.
fn identical(a: &NurbsSurface, b: &NurbsSurface) -> bool {
    a.u_knots() == b.u_knots()
        && a.v_knots() == b.v_knots()
        && same_points(a.control_points(), b.control_points())
        && same_weights(a.weights(), b.weights())
}

/// Whether two curves have every number of their parts equal, bit for bit.
fn identical_curves(a: &NurbsCurve, b: &NurbsCurve) -> bool {
    a.knots() == b.knots()
        && same_points(a.control_points(), b.control_points())
        && same_weights(a.weights(), b.weights())
}

fn apart(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

fn gap(a: Vector3, b: Vector3) -> f64 {
    (a - b).length()
}

/// The distance between the surfaces' points and partials of total order up
/// to 2, at one `(u, v)`, as `[order 0, order 1, order 2]`.
fn surface_gaps(a: &NurbsSurface, b: &NurbsSurface, u: f64, v: f64) -> [f64; 3] {
    let (da, db) = (
        a.derivatives(u, v, 2).unwrap(),
        b.derivatives(u, v, 2).unwrap(),
    );
    let mut out = [apart(da.point(), db.point()), 0.0, 0.0];
    for (i, j) in [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2)] {
        let order = i + j;
        let d = gap(da.get(i, j).unwrap(), db.get(i, j).unwrap());
        out[order] = out[order].max(d);
    }
    out
}

/// The parameters of the grid: `n + 1` of them over `[a, b]`, ends exact.
fn grid(a: f64, b: f64, n: u32) -> Vec<f64> {
    (0..=n)
        .map(|i| {
            if i == n {
                b
            } else {
                a + (b - a) * f64::from(i) / f64::from(n)
            }
        })
        .collect()
}

const LIMITS: [f64; 3] = [1e-13, 1e-11, 1e-9];
const SIZES: [f64; 3] = [1e-3, 1.0, 1e4];

// ---------------------------------------------------------------------------
// The hand patch.

#[test]
fn the_hand_patch_gets_the_rows_worked_out_by_hand_in_u() {
    let s = hand_patch().insert_knot_u(0.5, 1).unwrap();
    let rows = [
        (pt(0.0, 0.0, 0.0), 1.0),
        (pt(0.0, 0.0, 8.0), 1.0),
        (pt(3.0, 6.0, 0.0), 2.0),
        (pt(2.0, 4.0, 8.0), 1.0),
        (pt(5.0, 6.0, 1.0), 2.0),
        (pt(6.0, 4.0, 10.0), 1.0),
        (pt(8.0, 0.0, 4.0), 1.0),
        (pt(8.0, 0.0, 12.0), 1.0),
    ];
    let points: Vec<_> = rows.iter().map(|r| r.0).collect();
    let weights: Vec<_> = rows.iter().map(|r| r.1).collect();
    assert_eq!(s.control_points(), points);
    assert_eq!(s.weights(), weights);
    assert_eq!(s.u_knots().as_slice(), [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]);
    assert_eq!(s.v_knots(), &piece(1));
}

#[test]
fn the_hand_patch_gets_the_column_worked_out_by_hand_in_v() {
    let s = hand_patch().insert_knot_v(0.5, 1).unwrap();
    let points = vec![
        pt(0.0, 0.0, 0.0),
        pt(0.0, 0.0, 4.0),
        pt(0.0, 0.0, 8.0),
        pt(4.0, 8.0, 0.0),
        pt(4.0, 8.0, 2.0),
        pt(4.0, 8.0, 8.0),
        pt(8.0, 0.0, 4.0),
        pt(8.0, 0.0, 8.0),
        pt(8.0, 0.0, 12.0),
    ];
    let weights = [1.0, 1.0, 1.0, 3.0, 2.0, 1.0, 1.0, 1.0, 1.0];
    assert_eq!(s.control_points(), points);
    assert_eq!(s.weights(), weights);
    assert_eq!(s.v_knots().as_slice(), [0.0, 0.0, 0.5, 1.0, 1.0]);
    assert_eq!(s.u_knots(), &piece(2));
}

#[test]
fn the_hand_patch_gives_the_curves_worked_out_by_hand() {
    let s = hand_patch();
    let at_u = s.curve_at_u(0.5).unwrap();
    assert_eq!(at_u.knots(), &piece(1));
    assert_eq!(
        at_u.control_points(),
        [pt(4.0, 6.0, 0.5), pt(4.0, 4.0, 9.0)]
    );
    assert_eq!(at_u.weights(), [2.0, 1.0]);

    let at_v = s.curve_at_v(0.5).unwrap();
    assert_eq!(at_v.knots(), &piece(2));
    assert_eq!(
        at_v.control_points(),
        [pt(0.0, 0.0, 4.0), pt(4.0, 8.0, 2.0), pt(8.0, 0.0, 8.0)]
    );
    assert_eq!(at_v.weights(), [1.0, 2.0, 1.0]);
}

// ---------------------------------------------------------------------------
// Shape and partials.

#[test]
fn insertion_leaves_the_shape_and_the_partials_alone() {
    let mut random = Random(0x9E37_79B9_7F4A_7C15);
    let us = grid(-2.0, 3.0, 10);
    let vs = grid(1.0, 4.0, 6);
    for p in 1..=4 {
        for q in 1..=4 {
            for s in SIZES {
                let surface = random_surface(&mut random, p, q, s);
                for (direction_u, at) in [-1.9, -1.25, 0.7, 1.5]
                    .map(|t| (true, t))
                    .into_iter()
                    .chain([1.3, 2.0, 3.9].map(|t| (false, t)))
                {
                    let knots = if direction_u {
                        surface.u_knots()
                    } else {
                        surface.v_knots()
                    };
                    let (old, degree) = (knots.multiplicity(at), knots.degree());
                    for times in 1..=degree - old {
                        let new = if direction_u {
                            surface.insert_knot_u(at, times)
                        } else {
                            surface.insert_knot_v(at, times)
                        }
                        .unwrap();
                        let (new_knots, other) = if direction_u {
                            (new.u_knots(), (new.v_knots(), surface.v_knots()))
                        } else {
                            (new.v_knots(), (new.u_knots(), surface.u_knots()))
                        };
                        assert_eq!(new_knots.multiplicity(at), old + times);
                        assert_eq!(new_knots.len(), knots.len() + times);
                        assert_eq!(other.0, other.1);
                        assert_eq!(new.u_domain(), surface.u_domain());
                        assert_eq!(new.v_domain(), surface.v_domain());
                        assert_eq!(new.control_points().len(), new.weights().len());
                        for &u in &us {
                            for &v in &vs {
                                let gaps = surface_gaps(&surface, &new, u, v);
                                for order in 0..3 {
                                    assert!(
                                        gaps[order] <= LIMITS[order] * s,
                                        "p {p} q {q} S {s} {direction_u} at {at} x{times}: \
                                         order {order} off by {} at ({u}, {v})",
                                        gaps[order]
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

/// The curve and its derivatives 1 and 2 against the surface's partials in
/// the direction of the curve, at 25 parameters including both ends.
fn check_curve(surface: &NurbsSurface, curve: &NurbsCurve, along_v: bool, fixed: f64, s: f64) {
    let domain = curve.domain();
    for t in grid(domain.start(), domain.end(), 24) {
        let (u, v) = if along_v { (fixed, t) } else { (t, fixed) };
        let on_surface = surface.derivatives(u, v, 2).unwrap();
        let on_curve = curve.derivatives(t, 2).unwrap();
        let d0 = apart(on_curve.point(), on_surface.point());
        assert!(
            d0 <= LIMITS[0] * s,
            "point off by {d0} at {t}, fixed {fixed}"
        );
        for (k, limit) in [(1, LIMITS[1]), (2, LIMITS[2])] {
            let partial = if along_v {
                on_surface.get(0, k)
            } else {
                on_surface.get(k, 0)
            }
            .unwrap();
            let d = gap(on_curve.get(k).unwrap(), partial);
            assert!(
                d <= limit * s,
                "derivative {k} off by {d} at {t}, fixed {fixed}"
            );
        }
    }
}

fn check_all_curves(surface: &NurbsSurface, s: f64) {
    let u_list = [
        -2.0,
        -1.9,
        -1.25,
        0.0,
        0.7,
        1.5,
        3.0,
        (-2.0_f64).next_up(),
        3.0_f64.next_down(),
        (-1.25_f64).next_up(),
        (-1.25_f64).next_down(),
    ];
    let v_list = [
        1.0,
        1.3,
        2.0,
        3.9,
        4.0,
        1.0_f64.next_up(),
        4.0_f64.next_down(),
        2.0_f64.next_up(),
        2.0_f64.next_down(),
    ];
    for u in u_list {
        let curve = surface.curve_at_u(u).unwrap();
        assert_eq!(curve.knots(), surface.v_knots());
        check_curve(surface, &curve, true, u, s);
    }
    for v in v_list {
        let curve = surface.curve_at_v(v).unwrap();
        assert_eq!(curve.knots(), surface.u_knots());
        check_curve(surface, &curve, false, v, s);
    }
}

#[test]
fn curves_equal_the_surface_along_their_line() {
    let mut random = Random(0xD1B5_4A32_D192_ED03);
    for p in 1..=4 {
        for q in 1..=4 {
            for s in SIZES {
                check_all_curves(&random_surface(&mut random, p, q, s), s);
            }
        }
    }
}

#[test]
fn curves_of_a_surface_of_high_degree_equal_it_along_their_line() {
    let mut random = Random(0x2545_F491_4F6C_DD1D);
    check_all_curves(&random_surface(&mut random, 25, 3, 1.0), 1.0);
}

// ---------------------------------------------------------------------------
// A patch of the unit sphere.

/// The product of two exact quarter arcs: the point at `(u, v)` is
/// `(c(u) c(v), s(u) c(v), s(v))`.
fn sphere_patch() -> NurbsSurface {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = [1.0, w, 1.0];
    let (x, y) = ([1.0, 1.0, 0.0], [0.0, 1.0, 1.0]);
    let (c, z) = ([1.0, 1.0, 0.0], [0.0, 1.0, 1.0]);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..3 {
        for j in 0..3 {
            points.push(pt(x[i] * c[j], y[i] * c[j], z[j]));
            weights.push(arc[i] * arc[j]);
        }
    }
    NurbsSurface::new(piece(2), piece(2), points, weights).unwrap()
}

/// `(c(t), s(t))` of the quarter arc, from its Bernstein terms.
fn quarter(t: f64) -> (f64, f64) {
    let b0 = (1.0 - t) * (1.0 - t);
    let b1 = 2.0_f64.sqrt() * t * (1.0 - t);
    let b2 = t * t;
    let sum = b0 + b1 + b2;
    ((b0 + b1) / sum, (b1 + b2) / sum)
}

#[test]
fn the_sphere_patch_curves_lie_on_the_sphere_where_they_should() {
    let patch = sphere_patch();
    let ts: Vec<f64> = (0..=10).map(|i| f64::from(i) / 10.0).collect();
    for &fixed in &ts {
        let at_u = patch.curve_at_u(fixed).unwrap();
        let at_v = patch.curve_at_v(fixed).unwrap();
        let (cf, sf) = quarter(fixed);
        for t in grid(0.0, 1.0, 20) {
            let (ct, st) = quarter(t);
            // `curve_at_u(fixed)` runs along `v`.
            let expected = pt(cf * ct, sf * ct, st);
            let d = apart(at_u.point_at(t).unwrap(), expected);
            assert!(d <= 1e-14, "curve at u {fixed}, v {t}: off by {d}");
            let expected = pt(ct * cf, st * cf, sf);
            let d = apart(at_v.point_at(t).unwrap(), expected);
            assert!(d <= 1e-14, "curve at v {fixed}, u {t}: off by {d}");
        }
    }
}

#[test]
fn a_collapsed_side_gives_a_curve_at_one_point() {
    let patch = sphere_patch();
    let pole = pt(0.0, 0.0, 1.0);
    let at_end = patch.curve_at_v(1.0).unwrap();
    assert!(at_end.control_points().iter().all(|&p| p == pole));
    let near = patch.curve_at_v(1.0_f64.next_down()).unwrap();
    for p in near.control_points() {
        assert!(apart(*p, pole) <= 1e-15, "{p:?}");
    }
}

// ---------------------------------------------------------------------------
// Exact results.

#[test]
fn the_four_sides_are_exact() {
    let mut random = Random(0x1234_5678_9ABC_DEF1);
    let mut surface = random_surface(&mut random, 3, 2, 10.0);
    // A negative zero must survive.
    let mut points = surface.control_points().to_vec();
    points[0] = pt(-0.0, -0.0, -0.0);
    let last = points.len() - 1;
    points[last] = pt(-0.0, 1.0, -0.0);
    surface = NurbsSurface::new(
        surface.u_knots().clone(),
        surface.v_knots().clone(),
        points,
        surface.weights().to_vec(),
    )
    .unwrap();
    let (nu, nv) = (
        surface.u_knots().control_point_count(),
        surface.v_knots().control_point_count(),
    );
    let row = |i: usize| -> (Vec<Point3>, Vec<f64>) {
        let range = i * nv..(i + 1) * nv;
        (
            surface.control_points()[range.clone()].to_vec(),
            surface.weights()[range].to_vec(),
        )
    };
    let column = |j: usize| -> (Vec<Point3>, Vec<f64>) {
        (
            (0..nu)
                .map(|i| surface.control_points()[i * nv + j])
                .collect(),
            (0..nu).map(|i| surface.weights()[i * nv + j]).collect(),
        )
    };
    for (u, (points, weights)) in [(-2.0, row(0)), (3.0, row(nu - 1))] {
        let curve = surface.curve_at_u(u).unwrap();
        assert_eq!(curve.knots(), surface.v_knots());
        assert!(same_points(curve.control_points(), &points));
        assert!(same_weights(curve.weights(), &weights));
    }
    for (v, (points, weights)) in [(1.0, column(0)), (4.0, column(nv - 1))] {
        let curve = surface.curve_at_v(v).unwrap();
        assert_eq!(curve.knots(), surface.u_knots());
        assert!(same_points(curve.control_points(), &points));
        assert!(same_weights(curve.weights(), &weights));
    }
}

#[test]
fn a_knot_of_full_multiplicity_gives_its_row_exactly() {
    let mut random = Random(0xA5A5_5A5A_1357_9BDF);
    let surface = random_surface(&mut random, 3, 2, 5.0);
    let (nu, nv) = (
        surface.u_knots().control_point_count(),
        surface.v_knots().control_point_count(),
    );
    let full = surface.insert_knot_u(0.7, 3).unwrap();
    let below = full
        .u_knots()
        .as_slice()
        .iter()
        .filter(|&&k| k < 0.7)
        .count();
    let i = below - 1;
    let curve = full.curve_at_u(0.7).unwrap();
    assert!(same_points(
        curve.control_points(),
        &full.control_points()[i * nv..(i + 1) * nv]
    ));
    assert!(same_weights(
        curve.weights(),
        &full.weights()[i * nv..(i + 1) * nv]
    ));
    // The same curve, whether or not the knot was inserted first.
    let direct = surface.curve_at_u(0.7).unwrap();
    assert!(identical_curves(&curve, &direct));

    let full = surface.insert_knot_v(2.5, 2).unwrap();
    let below = full
        .v_knots()
        .as_slice()
        .iter()
        .filter(|&&k| k < 2.5)
        .count();
    let j = below - 1;
    let nv_full = full.v_knots().control_point_count();
    let curve = full.curve_at_v(2.5).unwrap();
    let column: Vec<_> = (0..nu)
        .map(|i| full.control_points()[i * nv_full + j])
        .collect();
    let column_weights: Vec<_> = (0..nu).map(|i| full.weights()[i * nv_full + j]).collect();
    assert!(same_points(curve.control_points(), &column));
    assert!(same_weights(curve.weights(), &column_weights));
}

#[test]
fn u_and_v_are_the_same_operation() {
    let mut random = Random(0x0F1E_2D3C_4B5A_6978);
    // Degrees and counts differ.
    let surface = random_surface(&mut random, 3, 2, 3.0);
    let twin = transposed(&surface);
    assert!(identical(&transposed(&twin), &surface));
    // `twin` has the knots of `surface` the other way round.
    let by_u = surface.insert_knot_u(0.7, 2).unwrap();
    let by_v = twin.insert_knot_v(0.7, 2).unwrap();
    assert!(identical(&transposed(&by_v), &by_u));
    let by_v = surface.insert_knot_v(3.1, 1).unwrap();
    let by_u = twin.insert_knot_u(3.1, 1).unwrap();
    assert!(identical(&transposed(&by_u), &by_v));
    for t in [-2.0, -1.25, 0.3, 3.0] {
        let a = surface.curve_at_u(t).unwrap();
        let b = twin.curve_at_v(t).unwrap();
        assert!(identical_curves(&a, &b));
    }
    for t in [1.0, 2.0, 3.3, 4.0] {
        let a = surface.curve_at_v(t).unwrap();
        let b = twin.curve_at_u(t).unwrap();
        assert!(identical_curves(&a, &b));
    }
}

#[test]
fn the_rows_a_knot_does_not_touch_stay() {
    let mut random = Random(0x7777_1111_3333_5555);
    let surface = random_surface(&mut random, 3, 2, 4.0);
    let (nu, nv) = (
        surface.u_knots().control_point_count(),
        surface.v_knots().control_point_count(),
    );
    // Knots -2 x4, -1.25, 0 x2, 1.5, 3 x4: 0.7 is in the span of index 6, so
    // new rows 4 to 6 take the place of old rows 4 and 5.
    let new = surface.insert_knot_u(0.7, 1).unwrap();
    let rows = |s: &NurbsSurface, r: std::ops::Range<usize>| {
        (
            s.control_points()[r.start * nv..r.end * nv].to_vec(),
            s.weights()[r.start * nv..r.end * nv].to_vec(),
        )
    };
    assert_eq!(new.control_points().len(), (nu + 1) * nv);
    let (before_new, before_old) = (rows(&new, 0..4), rows(&surface, 0..4));
    assert!(same_points(&before_new.0, &before_old.0));
    assert!(same_weights(&before_new.1, &before_old.1));
    let (after_new, after_old) = (rows(&new, 7..nu + 1), rows(&surface, 6..nu));
    assert!(same_points(&after_new.0, &after_old.0));
    assert!(same_weights(&after_new.1, &after_old.1));
    // The rows between differ from the old ones they replace.
    assert_ne!(rows(&new, 4..7).0[..nv], rows(&surface, 4..5).0[..nv]);

    // The same in `v`: knots 1 x3, 2, 4 x3 and a knot at 3.5 in the last span
    // of degree 2: new columns 2 and 3 take the place of old column 2.
    let new = surface.insert_knot_v(3.5, 1).unwrap();
    let nv_new = nv + 1;
    for i in 0..nu {
        for j in 0..2 {
            assert_eq!(
                bits(new.control_points()[i * nv_new + j].x),
                bits(surface.control_points()[i * nv + j].x)
            );
        }
        let j = nv_new - 1;
        assert_eq!(
            bits(new.control_points()[i * nv_new + j].x),
            bits(surface.control_points()[i * nv + j - 1].x)
        );
    }
}

#[test]
fn shared_values_stay_exact() {
    let mut random = Random(0x4242_4242_4242_4242);
    let template = random_surface(&mut random, 3, 2, 5.0);
    let points: Vec<_> = template
        .control_points()
        .iter()
        .map(|p| pt(p.x, p.y, 0.1))
        .collect();
    let weights = vec![0.3; points.len()];
    let surface = NurbsSurface::new(
        template.u_knots().clone(),
        template.v_knots().clone(),
        points,
        weights,
    )
    .unwrap();
    let flat = |points: &[Point3], weights: &[f64]| {
        points.iter().all(|p| bits(p.z) == bits(0.1))
            && weights.iter().all(|&w| bits(w) == bits(0.3))
    };
    for new in [
        surface.insert_knot_u(0.7, 2).unwrap(),
        surface.insert_knot_v(3.3, 1).unwrap(),
    ] {
        assert!(flat(new.control_points(), new.weights()));
    }
    for t in [-2.0, -1.0, 0.7, 3.0] {
        let c = surface.curve_at_u(t).unwrap();
        assert!(flat(c.control_points(), c.weights()), "u {t}");
    }
    for t in [1.0, 1.5, 3.3, 4.0] {
        let c = surface.curve_at_v(t).unwrap();
        assert!(flat(c.control_points(), c.weights()), "v {t}");
    }
}

// ---------------------------------------------------------------------------
// Where a knot or a curve may be, and how many times.

fn outside_cases(domain: (f64, f64)) -> [f64; 6] {
    [
        domain.0,
        domain.1,
        domain.0.next_down(),
        domain.1.next_up(),
        f64::NAN,
        f64::INFINITY,
    ]
}

#[test]
fn a_knot_goes_strictly_inside_its_own_domain() {
    let mut random = Random(0x1111_2222_3333_4444);
    let s = random_surface(&mut random, 2, 3, 1.0);
    let (ud, vd) = (s.u_domain(), s.v_domain());
    assert_ne!(ud, vd);
    for times in [0, 1] {
        let cases = outside_cases((-2.0, 3.0))
            .into_iter()
            .chain([f64::NEG_INFINITY]);
        for knot in cases {
            match s.insert_knot_u(knot, times) {
                Err(NurbsError::KnotNotInside { knot: k, domain }) => {
                    assert_eq!(bits(k), bits(knot));
                    assert_eq!(domain, ud);
                }
                other => panic!("u {knot} x{times}: {other:?}"),
            }
        }
        let cases = outside_cases((1.0, 4.0))
            .into_iter()
            .chain([f64::NEG_INFINITY]);
        for knot in cases {
            match s.insert_knot_v(knot, times) {
                Err(NurbsError::KnotNotInside { knot: k, domain }) => {
                    assert_eq!(bits(k), bits(knot));
                    assert_eq!(domain, vd);
                }
                other => panic!("v {knot} x{times}: {other:?}"),
            }
        }
        for knot in [(-2.0_f64).next_up(), 3.0_f64.next_down()] {
            let new = s.insert_knot_u(knot, times).unwrap();
            assert_eq!(new.u_knots().multiplicity(knot), times);
        }
        for knot in [1.0_f64.next_up(), 4.0_f64.next_down()] {
            let new = s.insert_knot_v(knot, times).unwrap();
            assert_eq!(new.v_knots().multiplicity(knot), times);
        }
    }
}

#[test]
fn a_knot_goes_in_at_most_degree_times() {
    // Cubic in `u` with a double knot at 0.5, linear in `v`.
    let (p, q) = (3, 1);
    let u = knots(p, &[0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0]);
    let v = piece(q);
    let n: u32 = 6 * 2;
    let points: Vec<_> = (0..n)
        .map(|i| pt(f64::from(i), f64::from(i * i), 1.0))
        .collect();
    let s = NurbsSurface::new(u, v, points, vec![1.0; n as usize]).unwrap();

    assert_eq!(
        s.insert_knot_u(0.5, 1).unwrap().u_knots().multiplicity(0.5),
        3
    );
    for times in [2, 3, usize::MAX] {
        let multiplicity = 2usize.saturating_add(times);
        assert_eq!(
            s.insert_knot_u(0.5, times).unwrap_err(),
            NurbsError::InteriorMultiplicityTooHigh {
                knot: 0.5,
                multiplicity,
                max: 3
            }
        );
    }
    assert_eq!(
        s.insert_knot_u(0.5, 2).unwrap_err(),
        NurbsError::InteriorMultiplicityTooHigh {
            knot: 0.5,
            multiplicity: 4,
            max: 3
        }
    );
    // A fresh knot: 3 times works, 4 does not.
    assert_eq!(
        s.insert_knot_u(0.25, 3)
            .unwrap()
            .u_knots()
            .multiplicity(0.25),
        3
    );
    assert_eq!(
        s.insert_knot_u(0.25, 4).unwrap_err(),
        NurbsError::InteriorMultiplicityTooHigh {
            knot: 0.25,
            multiplicity: 4,
            max: 3
        }
    );
    assert!(matches!(
        s.insert_knot_u(0.25, usize::MAX),
        Err(NurbsError::InteriorMultiplicityTooHigh { .. })
    ));
    // Each direction has its own degree.
    assert_eq!(
        s.insert_knot_v(0.5, 1).unwrap().v_knots().multiplicity(0.5),
        1
    );
    assert_eq!(
        s.insert_knot_v(0.5, 2).unwrap_err(),
        NurbsError::InteriorMultiplicityTooHigh {
            knot: 0.5,
            multiplicity: 2,
            max: 1
        }
    );
    assert!(matches!(
        s.insert_knot_v(0.5, usize::MAX),
        Err(NurbsError::InteriorMultiplicityTooHigh { .. })
    ));
    // Nothing added: the same surface.
    assert_eq!(s.insert_knot_u(0.3, 0).unwrap(), s);
    assert_eq!(s.insert_knot_v(0.3, 0).unwrap(), s);
}

#[test]
fn the_domain_is_checked_before_the_multiplicity() {
    let u = knots(1, &[0.0, 0.0, 1.0, 1.0]);
    let s = NurbsSurface::new(u, piece(1), vec![pt(0.0, 0.0, 0.0); 4], vec![1.0; 4]).unwrap();
    assert!(matches!(
        s.insert_knot_u(1.0, usize::MAX),
        Err(NurbsError::KnotNotInside { .. })
    ));
}

#[test]
fn a_curve_may_be_anywhere_in_the_domain_ends_included() {
    let mut random = Random(0x5555_6666_7777_8888);
    let s = random_surface(&mut random, 2, 3, 1.0);
    let (ud, vd) = (s.u_domain(), s.v_domain());
    for u in [-2.0, 3.0] {
        assert!(s.curve_at_u(u).is_ok());
    }
    for v in [1.0, 4.0] {
        assert!(s.curve_at_v(v).is_ok());
    }
    for t in [
        (-2.0_f64).next_down(),
        3.0_f64.next_up(),
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        match s.curve_at_u(t) {
            Err(NurbsError::ParameterOutOfDomain { parameter, domain }) => {
                assert_eq!(bits(parameter), bits(t));
                assert_eq!(domain, ud);
            }
            other => panic!("u {t}: {other:?}"),
        }
    }
    for t in [
        1.0_f64.next_down(),
        4.0_f64.next_up(),
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        match s.curve_at_v(t) {
            Err(NurbsError::ParameterOutOfDomain { parameter, domain }) => {
                assert_eq!(bits(parameter), bits(t));
                assert_eq!(domain, vd);
            }
            other => panic!("v {t}: {other:?}"),
        }
    }
}

// ---------------------------------------------------------------------------
// Weights.

const TINY_COLUMN: [f64; 3] = [SUB, 3.0 * SUB, SUB];
const SMALL_COLUMN: [f64; 3] = [1e-300, 2e-300, 1e-300];

#[test]
fn weights_are_scaled_together() {
    let old = hand_patch_columns(TINY_COLUMN, SMALL_COLUMN);
    let new = old.insert_knot_u(0.3, 1).unwrap();
    for &u in &grid(0.0, 1.0, 10) {
        for &v in &grid(0.0, 1.0, 10) {
            let d = apart(old.point_at(u, v).unwrap(), new.point_at(u, v).unwrap());
            assert!(d <= 1e-13, "({u}, {v}): {d}");
        }
    }
    let line = old.curve_at_u(0.3).unwrap();
    for &v in &grid(0.0, 1.0, 10) {
        let d = apart(line.point_at(v).unwrap(), old.point_at(0.3, v).unwrap());
        assert!(d <= 1e-13, "v {v}: {d}");
    }
    // The weights of the new surface are all normal.
    assert!(new.weights().iter().all(|w| *w >= f64::MIN_POSITIVE));
}

#[test]
fn weights_are_scaled_exactly_when_a_new_one_would_be_subnormal() {
    let m = f64::MIN_POSITIVE;
    let patch = |w: f64| {
        NurbsSurface::new(
            piece(1),
            piece(1),
            vec![
                pt(0.0, 0.0, 0.0),
                pt(0.0, 1.0, 0.0),
                pt(1.0, 0.0, 0.0),
                pt(1.0, 1.0, 0.0),
            ],
            vec![m / 2.0, 1.0, w, 1.0],
        )
        .unwrap()
    };
    // The blend is exactly `m` or above: no scaling.
    for w in [1.5 * m, 1.5 * m + 2.0 * SUB] {
        let new = patch(w).insert_knot_u(0.5, 1).unwrap();
        assert_eq!(new.weights()[1], 1.0, "w {w}");
        assert_eq!(new.weights()[3], 1.0, "w {w}");
        assert_eq!(new.weights()[0], m / 2.0);
        assert_eq!(new.weights()[2], (m / 2.0 + w) / 2.0);
        assert!(new.weights()[2] >= m);
    }
    assert_eq!(
        patch(1.5 * m).insert_knot_u(0.5, 1).unwrap().weights()[2],
        m
    );
    // Just below `m`: every weight is scaled by 2^52.
    let new = patch(1.5 * m - 2.0 * SUB).insert_knot_u(0.5, 1).unwrap();
    let scale = 4_503_599_627_370_496.0;
    assert_eq!(new.weights()[1], scale);
    assert_eq!(new.weights()[3], scale);
    assert_eq!(new.weights()[0], m / 2.0 * scale);
    assert_eq!(
        new.weights()[2],
        (m / 2.0 + 1.5 * m - 2.0 * SUB) / 2.0 * scale
    );
}

#[test]
fn weights_that_cannot_be_scaled_are_refused() {
    let largest = f64::MAX * 2.0_f64.powi(-52);
    for w in [largest, largest.next_down()] {
        let s = hand_patch_columns(TINY_COLUMN, [w; 3]);
        assert!(s.insert_knot_u(0.5, 1).is_ok(), "{w}");
        assert!(s.curve_at_u(0.5).is_ok(), "{w}");
    }
    let s = hand_patch_columns(TINY_COLUMN, [largest.next_up(); 3]);
    assert_eq!(
        s.insert_knot_u(0.5, 1).unwrap_err(),
        NurbsError::WeightsTooFarApart
    );
    assert_eq!(
        s.curve_at_u(0.5).unwrap_err(),
        NurbsError::WeightsTooFarApart
    );
    // The ends need no scaling, and come back as they are.
    let w = largest.next_up();
    let s = hand_patch_columns(TINY_COLUMN, [w; 3]);
    let first = s.curve_at_u(0.0).unwrap();
    assert_eq!(first.weights(), [TINY_COLUMN[0], w]);
    let last = s.curve_at_u(1.0).unwrap();
    assert_eq!(last.weights(), [TINY_COLUMN[2], w]);
    assert_eq!(
        last.control_points(),
        [pt(8.0, 0.0, 4.0), pt(8.0, 0.0, 12.0)]
    );
}

#[test]
fn coordinates_of_f64_max_stay_finite() {
    let m = f64::MAX;
    let points = vec![
        pt(m, -m, m),
        pt(-m, m, m),
        pt(m, m, -m),
        pt(-m, -m, -m),
        pt(m, m, m),
        pt(-m, m, -m),
    ];
    let s = NurbsSurface::new(
        piece(2),
        piece(1),
        points,
        vec![1.0, 2.0, 0.5, 3.0, 1.0, 1.5],
    )
    .unwrap();
    let finite = |ps: &[Point3]| ps.iter().all(|p| p.is_finite());
    assert!(finite(s.insert_knot_u(0.3, 2).unwrap().control_points()));
    assert!(finite(s.insert_knot_v(0.3, 1).unwrap().control_points()));
    for t in [0.0, 0.3, 1.0] {
        assert!(finite(s.curve_at_u(t).unwrap().control_points()), "u {t}");
        assert!(finite(s.curve_at_v(t).unwrap().control_points()), "v {t}");
    }
}
