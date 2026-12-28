//! Splitting a curve, restricting it to a range, and clamping an unclamped
//! one: each result is the same curve at the same parameters.
//!
//! The oracles are control points worked out by hand, the original curve at
//! equal parameters, and, for unclamped input, the sum over the basis
//! functions of the knots as given, worked out here from their definition.

use geometry::{Curve, ParameterRange, Point2, Point3, Side};
use rcad_nurbs::{KnotVector, MAX_DEGREE, MAX_KNOT, NurbsCurve, NurbsCurve2, NurbsError};

const SUB: f64 = 5e-324;
const DEGREES: [usize; 7] = [1, 2, 3, 4, 5, 6, MAX_DEGREE];

/// Allowed distance between two ways to the same point, for a curve of unit
/// size. Both are chains of at most a few hundred blends of neighbours, which
/// lie between them, so each adds about an ulp (2e-16) and none is magnified.
const POINT: f64 = 1e-13;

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

    fn below(&mut self, n: usize) -> usize {
        (self.unit() * n as f64) as usize
    }

    fn points(&mut self, n: usize, size: f64) -> Vec<Point3> {
        let mut c = || self.between(-size, size);
        (0..n).map(|_| Point3::new(c(), c(), c())).collect()
    }

    fn weights(&mut self, n: usize) -> Vec<f64> {
        (0..n).map(|_| self.between(0.2, 5.0)).collect()
    }
}

fn points(p: &[[f64; 3]]) -> Vec<Point3> {
    p.iter().map(|&[x, y, z]| Point3::new(x, y, z)).collect()
}

fn curve(degree: usize, knots: &[f64], p: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    NurbsCurve::new(knots, points(p), weights.to_vec()).unwrap()
}

/// Over `[-2, 3]`, with knots of multiplicity 1 at -1.25, `degree - 1` at 0
/// (none for degree 1) and `degree` at 1.5.
fn random_curve(random: &mut Random, degree: usize, size: f64) -> NurbsCurve {
    let mut knots = vec![-2.0; degree + 1];
    knots.push(-1.25);
    knots.extend(vec![0.0; degree - 1]);
    knots.extend(vec![1.5; degree]);
    knots.extend(vec![3.0; degree + 1]);
    let n = knots.len() - degree - 1;
    let knots = KnotVector::new(degree, knots).unwrap();
    NurbsCurve::new(knots, random.points(n, size), random.weights(n)).unwrap()
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn distance(a: Point3, b: Point3) -> f64 {
    (a.x - b.x).hypot(a.y - b.y).hypot(a.z - b.z)
}

fn narrowest_span(c: &NurbsCurve) -> f64 {
    let widths = c.knots().as_slice().windows(2).map(|k| k[1] - k[0]);
    widths.filter(|&w| w > 0.0).fold(f64::INFINITY, f64::min)
}

/// `n + 1` parameters spread over the range, its ends exactly included.
fn samples(r: ParameterRange, n: u32) -> impl Iterator<Item = f64> {
    (0..=n).map(move |i| match i {
        0 => r.start(),
        i if i == n => r.end(),
        i => (r.start() + r.length() * f64::from(i) / f64::from(n)).clamp(r.start(), r.end()),
    })
}

/// `piece` equals `whole` over all of `piece`'s domain, in points and in the
/// derivatives to order 3 from each side there is.
fn assert_same(piece: &NurbsCurve, whole: &NurbsCurve, size: f64, what: &str) {
    // A derivative of order `k` multiplies the rounding by `k` differences
    // of neighbours, each 2 times the degree over a span. Uneven weights
    // make some derivatives far larger than that, and those are compared
    // relative to their size.
    let steep = 2.0 * piece.degree() as f64 / narrowest_span(piece).min(narrowest_span(whole));
    let d = piece.domain();
    let parameters = samples(d, 30).chain(piece.breaks());
    for u in parameters {
        let (a, b) = (piece.point_at(u).unwrap(), whole.point_at(u).unwrap());
        assert!(distance(a, b) <= POINT * size, "{what} u {u}: {a:?} {b:?}");
        for side in [Side::Before, Side::After] {
            let edge = match side {
                Side::Before => d.start(),
                Side::After => d.end(),
            };
            if u == edge {
                continue;
            }
            let a = piece.derivatives_from(u, 3, side).unwrap();
            let b = whole.derivatives_from(u, 3, side).unwrap();
            for k in 1..=3 {
                let (x, y) = (a.get(k).unwrap(), b.get(k).unwrap());
                let allowed = POINT * (size * steep.powi(k as i32) + y.length());
                let error = (x - y).length();
                assert!(
                    error <= allowed,
                    "{what} u {u} {side:?} order {k}: {x:?} {y:?}"
                );
            }
        }
    }
}

/// The curve of any knots, at `u` in `[knots[degree], knots[points])`, as the
/// basis functions are defined: 0 / 0 is 0, and degree 0 is half open.
fn by_definition(degree: usize, t: &[f64], p: &[Point3], w: &[f64], u: f64) -> Point3 {
    let mut n: Vec<f64> = t
        .windows(2)
        .map(|k| f64::from(u8::from(k[0] <= u && u < k[1])))
        .collect();
    let part = |x: f64, width: f64, n: f64| if n > 0.0 { x / width * n } else { 0.0 };
    for q in 1..=degree {
        n = (0..n.len() - 1)
            .map(|i| {
                part(u - t[i], t[i + q] - t[i], n[i])
                    + part(t[i + q + 1] - u, t[i + q + 1] - t[i + 1], n[i + 1])
            })
            .collect();
    }
    let sum = |f: &dyn Fn(usize) -> f64| -> f64 { (0..p.len()).map(|i| n[i] * w[i] * f(i)).sum() };
    let total = sum(&|_| 1.0);
    Point3::new(
        sum(&|i| p[i].x) / total,
        sum(&|i| p[i].y) / total,
        sum(&|i| p[i].z) / total,
    )
}

// Splitting.

#[test]
fn a_split_quadratic_gets_the_control_points_worked_out_by_hand() {
    let p = [[0.0, 0.0, 0.0], [4.0, 8.0, 0.0], [8.0, 0.0, 4.0]];
    let c = curve(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &p, &[1.0; 3]);
    let (a, b) = c.split(0.25).unwrap();
    let cut = [2.0, 3.0, 0.25];
    let want = curve(
        2,
        &[0.0, 0.0, 0.0, 0.25, 0.25, 0.25],
        &[p[0], [1.0, 2.0, 0.0], cut],
        &[1.0; 3],
    );
    assert_eq!(a, want);
    let want = curve(
        2,
        &[0.25, 0.25, 0.25, 1.0, 1.0, 1.0],
        &[cut, [5.0, 6.0, 1.0], p[2]],
        &[1.0; 3],
    );
    assert_eq!(b, want);

    // Weights 1, 3, 1 at 1/2 give 1, 2, 2 and 2, 2, 1.
    let c = curve(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &p, &[1.0, 3.0, 1.0]);
    let (a, b) = c.split(0.5).unwrap();
    assert_eq!(a.weights(), [1.0, 2.0, 2.0]);
    assert_eq!(b.weights(), [2.0, 2.0, 1.0]);
    let cut = [4.0, 6.0, 0.5];
    assert_eq!(a.control_points(), points(&[p[0], [3.0, 6.0, 0.0], cut]));
    assert_eq!(b.control_points(), points(&[cut, [5.0, 6.0, 1.0], p[2]]));
}

#[test]
fn both_pieces_equal_the_original() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    for size in [1e-3, 1.0, 1e4] {
        for degree in DEGREES {
            let c = random_curve(&mut random, degree, size);
            for at in [-1.9, -1.25, -0.4, 0.0, 0.7, 1.5, 2.9] {
                let what = format!("size {size} degree {degree} at {at}");
                let (a, b) = c.split(at).unwrap();
                assert_eq!(a.domain(), range(-2.0, at), "{what}");
                assert_eq!(b.domain(), range(at, 3.0), "{what}");
                assert_same(&a, &c, size, &what);
                assert_same(&b, &c, size, &what);

                let (end, start) = (a.control_points().last(), b.control_points().first());
                assert_eq!(end, start, "{what}");
                assert_eq!(a.weights().last(), b.weights().first(), "{what}");
                // The ends of a clamped curve are its end control points.
                assert_eq!(a.point_at(at), b.point_at(at), "{what}");

                // Every other knot is the one it was.
                let t = c.knots().as_slice();
                let before = t.iter().copied().filter(|&k| k < at);
                let want: Vec<f64> = before.chain(vec![at; degree + 1]).collect();
                assert_eq!(a.knots().as_slice(), want, "{what}");
                let after = t.iter().copied().filter(|&k| k > at);
                let want: Vec<f64> = vec![at; degree + 1].into_iter().chain(after).collect();
                assert_eq!(b.knots().as_slice(), want, "{what}");
            }
        }
    }
}

/// A smooth curve stays smooth over the cut: the first piece's derivatives
/// from before it are the second's from after it.
#[test]
fn the_pieces_join_smoothly_where_the_curve_is_smooth() {
    let mut random = Random(5);
    for degree in DEGREES {
        let c = random_curve(&mut random, degree, 1.0);
        let (a, b) = c.split(0.7).unwrap();
        let a = a.derivatives_from(0.7, 3, Side::Before).unwrap();
        let b = b.derivatives_from(0.7, 3, Side::After).unwrap();
        for k in 1..=3 {
            // As in `assert_same`: the spans beside the cut are 0.7 and 0.8.
            let allowed = POINT * (2.0 * degree as f64 / 0.7).powi(k as i32);
            let d = (a.get(k).unwrap() - b.get(k).unwrap()).length();
            assert!(d <= allowed, "degree {degree} order {k}: {d}");
        }
    }
}

#[test]
fn a_knot_there_as_often_as_the_degree_only_needs_the_cut() {
    for degree in DEGREES {
        let c = random_curve(&mut Random(7), degree, 1.0);
        let (a, b) = c.split(1.5).unwrap();
        let n = a.control_points().len();
        assert_eq!(a.control_points(), &c.control_points()[..n]);
        assert_eq!(b.control_points(), &c.control_points()[n - 1..]);
        assert_eq!(a.weights(), &c.weights()[..n]);
        assert_eq!(b.weights(), &c.weights()[n - 1..]);
    }
}

#[test]
fn only_the_inside_of_the_domain_can_be_split() {
    let c = random_curve(&mut Random(31), 3, 1.0);
    for at in [
        -2.0,
        3.0,
        (-2.0_f64).next_down(),
        3.0_f64.next_up(),
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        let want = NurbsError::KnotNotInside {
            knot: at,
            domain: c.domain(),
        };
        assert_eq!(c.split(at), Err(want));
    }
    assert!(matches!(
        c.split(f64::NAN),
        Err(NurbsError::KnotNotInside { .. })
    ));
    for degree in DEGREES {
        let c = random_curve(&mut Random(31), degree, 1.0);
        // One ulp from an end, and from knots of each multiplicity.
        for at in [-2.0_f64, -1.25, 0.0, 1.5, 3.0] {
            for at in [at.next_down(), at.next_up()] {
                if !(-2.0 < at && at < 3.0) {
                    continue;
                }
                let (a, b) = c.split(at).unwrap();
                assert_eq!(a.domain(), range(-2.0, at));
                assert_eq!(b.domain(), range(at, 3.0));
                for piece in [a, b] {
                    for u in samples(piece.domain(), 20) {
                        let d = distance(piece.point_at(u).unwrap(), c.point_at(u).unwrap());
                        assert!(d <= POINT, "degree {degree} at {at} u {u}: {d}");
                    }
                }
            }
        }
    }
}

// Restricting.

#[test]
fn a_restricted_line_and_quadratic_are_as_worked_out_by_hand() {
    let line = curve(
        1,
        &[0.0, 0.0, 4.0, 4.0],
        &[[0.0; 3], [4.0, 8.0, -4.0]],
        &[1.0; 2],
    );
    let want = curve(
        1,
        &[1.0, 1.0, 3.0, 3.0],
        &[[1.0, 2.0, -1.0], [3.0, 6.0, -3.0]],
        &[1.0; 2],
    );
    assert_eq!(line.restrict(range(1.0, 3.0)), Ok(want));

    // (u, u^2) has the control point ((a + b) / 2, a b) between a and b.
    let parabola = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0; 3], [0.5, 0.0, 0.0], [1.0, 1.0, 0.0]],
        &[1.0; 3],
    );
    let (a, b) = (0.25, 0.75);
    let want = curve(
        2,
        &[a, a, a, b, b, b],
        &[[a, a * a, 0.0], [0.5, a * b, 0.0], [b, b * b, 0.0]],
        &[1.0; 3],
    );
    let got = parabola.restrict(range(a, b)).unwrap();
    assert_eq!(got.knots(), want.knots());
    for (p, q) in got.control_points().iter().zip(want.control_points()) {
        // Two blends of numbers up to 1 each: a few ulps.
        assert!(distance(*p, *q) <= 1e-15, "{p:?} {q:?}");
    }
}

#[test]
fn a_restricted_curve_equals_the_original() {
    let mut random = Random(41);
    let cuts = [-2.0, -1.7, -1.5, -1.25, -0.3, 0.0, 0.7, 1.1, 1.5, 2.5, 3.0];
    for degree in DEGREES {
        let c = random_curve(&mut random, degree, 10.0);
        for (i, &from) in cuts.iter().enumerate() {
            for &to in &cuts[i + 1..] {
                let what = format!("degree {degree} [{from}, {to}]");
                let r = c.restrict(range(from, to)).unwrap();
                assert_eq!(r.domain(), range(from, to), "{what}");
                let inside = c.knots().as_slice().iter().copied();
                let inside = inside.filter(|&k| from < k && k < to);
                let mut want = vec![from; degree + 1];
                want.extend(inside);
                want.extend(vec![to; degree + 1]);
                assert_eq!(r.knots().as_slice(), want, "{what}");
                assert_same(&r, &c, 10.0, &what);
            }
        }
    }
}

#[test]
fn restricting_up_to_an_end_of_the_domain_gives_the_piece_of_a_split() {
    let mut random = Random(43);
    for degree in DEGREES {
        let c = random_curve(&mut random, degree, 1.0);
        for at in [-1.9, -1.25, 0.0, 0.7, 1.5] {
            let (a, b) = c.split(at).unwrap();
            assert_eq!(c.restrict(range(-2.0, at)).unwrap(), a);
            assert_eq!(c.restrict(range(at, 3.0)).unwrap(), b);
        }
    }
}

#[test]
fn the_whole_domain_gives_the_same_curve_exactly() {
    let mut random = Random(47);
    for degree in DEGREES {
        let c = random_curve(&mut random, degree, 1.0);
        assert_eq!(c.restrict(c.domain()), Ok(c));
    }
    // Weights that could not be blended need no blending.
    let knots = [0.0, 0.0, 0.5, 1.0, 1.0];
    let c = curve(1, &knots, &[[0.0; 3]; 3], &[SUB, 2.0 * SUB, f64::MAX]);
    assert_eq!(c.restrict(c.domain()), Ok(c));
}

#[test]
fn restricting_twice_equals_restricting_once() {
    let mut random = Random(53);
    for degree in DEGREES {
        let c = random_curve(&mut random, degree, 1.0);
        for _ in 0..20 {
            let mut u = [(); 4].map(|()| random.between(-2.0, 3.0));
            u.sort_by(f64::total_cmp);
            let (outer, inner) = (range(u[0], u[3]), range(u[1], u[2]));
            let once = c.restrict(inner).unwrap();
            let twice = c.restrict(outer).unwrap().restrict(inner).unwrap();
            assert_eq!(once.knots(), twice.knots());
            let (p, q) = (once.control_points(), twice.control_points());
            for (i, (p, q)) in p.iter().zip(q).enumerate() {
                assert!(
                    distance(*p, *q) <= POINT,
                    "degree {degree} {u:?} point {i}: {p:?} {q:?}"
                );
            }
            for (v, w) in once.weights().iter().zip(twice.weights()) {
                // Weights are blended as coordinates are, and are up to 5.
                assert!((v - w).abs() <= 5.0 * POINT, "degree {degree} {u:?}");
            }
        }
    }
}

#[test]
fn both_ends_of_a_range_must_be_in_the_domain() {
    let c = random_curve(&mut Random(59), 3, 1.0);
    let refused = |r: ParameterRange, parameter: f64| {
        let domain = c.domain();
        assert_eq!(
            c.restrict(r),
            Err(NurbsError::ParameterOutOfDomain { parameter, domain })
        );
    };
    let (below, above) = ((-2.0_f64).next_down(), 3.0_f64.next_up());
    refused(range(below, 1.0), below);
    refused(range(1.0, above), above);
    refused(range(below, 3.0), below);
    refused(range(-2.0, above), above);
    refused(range(3.0, above), above);
    refused(range(below, -2.0), below);
    refused(range(4.0, 5.0), 4.0);
    // The start is checked first.
    refused(range(below, above), below);

    for degree in DEGREES {
        let c = random_curve(&mut Random(59), degree, 1.0);
        let (first, last) = ((-2.0_f64).next_up(), 3.0_f64.next_down());
        for r in [
            range(first, 3.0),
            range(-2.0, last),
            range(first, last),
            // A range of one ulp: at each end, inside a span, and beside knots.
            range(-2.0, first),
            range(last, 3.0),
            range(0.7, 0.7_f64.next_up()),
            range(1.5, 1.5_f64.next_up()),
            range(1.5_f64.next_down(), 1.5),
            range(-SUB, 0.0),
            range(-SUB, SUB),
        ] {
            let got = c.restrict(r).unwrap();
            assert_eq!(got.domain(), r);
            for u in samples(r, 20) {
                let d = distance(got.point_at(u).unwrap(), c.point_at(u).unwrap());
                assert!(d <= POINT, "degree {degree} {r:?} u {u}: {d}");
            }
        }
    }
}

// Unclamped input.

fn from_unclamped(
    degree: usize,
    knots: &[f64],
    p: &[Point3],
    w: &[f64],
) -> Result<NurbsCurve, NurbsError> {
    NurbsCurve::from_unclamped(degree, knots.to_vec(), p.to_vec(), w.to_vec())
}

#[test]
fn a_uniform_cubic_gets_the_control_points_worked_out_by_hand() {
    let knots: Vec<f64> = (0..8).map(f64::from).collect();
    // Multiples of 6, so that the control points are whole numbers.
    let p = points(&[
        [6.0, 0.0, 12.0],
        [0.0, 18.0, 6.0],
        [12.0, -6.0, 6.0],
        [-18.0, 24.0, 0.0],
    ]);
    let c = from_unclamped(3, &knots, &p, &[1.0; 4]).unwrap();
    assert_eq!(
        c.knots().as_slice(),
        [3.0, 3.0, 3.0, 3.0, 4.0, 4.0, 4.0, 4.0]
    );
    assert_eq!(c.weights(), [1.0; 4]);
    let want = points(&[
        [3.0, 11.0, 7.0], // (P0 + 4 P1 + P2) / 6
        [4.0, 10.0, 6.0], // (2 P1 + P2) / 3
        [8.0, 2.0, 6.0],  // (P1 + 2 P2) / 3
        [5.0, 3.0, 5.0],  // (P1 + 4 P2 + P3) / 6
    ]);
    for (p, q) in c.control_points().iter().zip(&want) {
        // At most three blends by thirds and halves of numbers up to 24.
        assert!(distance(*p, *q) <= 2e-14, "{p:?} {q:?}");
    }
    assert!(distance(c.point_at(3.0).unwrap(), want[0]) <= 2e-14);
    assert!(distance(c.point_at(4.0).unwrap(), want[3]) <= 2e-14);
}

/// A quadratic B-spline on uneven knots 0 1 3 | 4 8 9, domain [3, 4]. The
/// point between knots `a` and `b` blends two old ones by where the missing
/// knot lies, and the middle one is kept.
#[test]
fn an_uneven_quadratic_gets_the_control_points_worked_out_by_hand() {
    let p = points(&[[0.0; 3], [3.0, 21.0, 0.0], [10.0, 0.0, 7.0]]);
    let c = from_unclamped(2, &[0.0, 1.0, 3.0, 4.0, 8.0, 9.0], &p, &[1.0; 3]).unwrap();
    assert_eq!(c.knots().as_slice(), [3.0, 3.0, 3.0, 4.0, 4.0, 4.0]);
    // At 3, between 1 and 4: 2/3 of P1. At 4, between 3 and 8: 1/5 of P2.
    let want = points(&[[2.0, 14.0, 0.0], [3.0, 21.0, 0.0], [4.4, 16.8, 1.4]]);
    for (p, q) in c.control_points().iter().zip(&want) {
        // One blend of numbers up to 21.
        assert!(distance(*p, *q) <= 1e-14, "{p:?} {q:?}");
    }
}

#[test]
fn already_clamped_input_comes_back_exactly() {
    let mut random = Random(61);
    for degree in DEGREES {
        let c = random_curve(&mut random, degree, 1.0);
        let t = c.knots().as_slice();
        let got = from_unclamped(degree, t, c.control_points(), c.weights()).unwrap();
        assert_eq!(got, c);
    }
    // Also the sign of each zero, and weights that could not be blended.
    let bits = |k: &[f64]| -> Vec<u64> { k.iter().map(|k| k.to_bits()).collect() };
    let (p, w) = (random.points(3, 1.0), [SUB, 2.0 * SUB, f64::MAX]);
    for knots in [
        [-0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        [0.0, 0.0, -0.0, 1.0, 1.0, 1.0],
        [-1.0, -1.0, -1.0, 0.0, 0.0, -0.0],
        [-1.0, -1.0, -1.0, -0.0, 0.0, 0.0],
    ] {
        let got = from_unclamped(2, &knots, &p, &w).unwrap();
        assert_eq!(bits(got.knots().as_slice()), bits(&knots));
        assert_eq!(got.control_points(), p);
        assert_eq!(got.weights(), w);
    }
}

/// Any run of neighbouring control points, with their knots, is an unclamped
/// curve that equals the one it was taken from over its own domain.
#[test]
fn a_run_of_a_clamped_curves_control_points_equals_that_curve() {
    let mut random = Random(67);
    let mut tried = 0;
    for degree in DEGREES {
        let c = random_curve(&mut random, degree, 10.0);
        let (t, p, w) = (c.knots().as_slice(), c.control_points(), c.weights());
        for first in 0..p.len() {
            for end in first + degree + 1..=p.len() {
                let knots = &t[first..end + degree + 1];
                let (from, to) = (t[first + degree], t[end]);
                let got = from_unclamped(degree, knots, &p[first..end], &w[first..end]);
                if from == to {
                    assert_eq!(got, Err(NurbsError::EmptyDomain { knot: from }));
                    continue;
                }
                tried += 1;
                let got = got.unwrap();
                let what = format!("degree {degree} points {first}..{end}");
                assert_eq!(got.domain(), range(from, to), "{what}");
                assert_same(&got, &c, 10.0, &what);
            }
        }
    }
    // Every degree has at least the two from an end to 1.5, and the whole.
    assert!(tried >= 3 * DEGREES.len(), "{tried}");
}

/// The definition sums `degree` products, all positive, so it is as accurate
/// as the kernel up to the number of steps.
#[test]
fn uneven_unclamped_knots_give_the_curve_they_define() {
    let mut random = Random(71);
    for degree in DEGREES {
        for spans in 1..=6 {
            let n = degree + spans;
            let mut knots = vec![random.between(-5.0, 5.0)];
            while knots.len() < n + degree + 1 {
                knots.push(knots[knots.len() - 1] + random.between(0.05, 2.0));
            }
            let (p, w) = (random.points(n, 1.0), random.weights(n));
            let c = from_unclamped(degree, &knots, &p, &w).unwrap();
            let domain = range(knots[degree], knots[n]);
            assert_eq!(c.domain(), domain);
            assert_eq!(c.control_points().len(), n);
            assert_eq!(c.breaks(), knots[degree + 1..n]);
            for u in samples(domain, 40).filter(|&u| u < domain.end()) {
                let want = by_definition(degree, &knots, &p, &w, u);
                let d = distance(c.point_at(u).unwrap(), want);
                assert!(d <= POINT, "degree {degree} spans {spans} u {u}: {d}");
            }
        }
    }
}

#[test]
fn a_periodic_curve_closes() {
    let mut random = Random(73);
    for degree in DEGREES {
        let around = degree + 4;
        let n = around + degree;
        let knots: Vec<f64> = (0..n + degree + 1).map(|i| i as f64).collect();
        let (mut p, mut w) = (random.points(around, 1.0), random.weights(around));
        p.extend_from_within(..degree);
        w.extend_from_within(..degree);
        let c = from_unclamped(degree, &knots, &p, &w).unwrap();
        assert_eq!(c.domain(), range(degree as f64, n as f64));
        let (from, to) = (c.domain().start(), c.domain().end());
        let d = distance(c.point_at(from).unwrap(), c.point_at(to).unwrap());
        assert!(d <= POINT, "degree {degree}: {d}");
        // It is as smooth over the seam as inside: degree - 1 derivatives.
        let a = c.derivatives_from(from, 3, Side::After).unwrap();
        let b = c.derivatives_from(to, 3, Side::Before).unwrap();
        for k in 1..=3.min(degree - 1) {
            // As in `assert_same`, with spans of 1.
            let allowed = POINT * (2.0 * degree as f64).powi(k as i32);
            let d = (a.get(k).unwrap() - b.get(k).unwrap()).length();
            assert!(d <= allowed, "degree {degree} order {k}: {d}");
        }
    }
}

/// The end's knot repeated `times`, `before` of the knots below it. Whatever
/// lies wholly outside the domain has no effect and is dropped, so a knot
/// repeated more than `degree + 1` times at an end is not an error.
#[test]
fn an_end_knot_may_be_repeated_any_number_of_times() {
    let mut random = Random(79);
    for degree in [1, 2, 3, 6] {
        for before in 0..=degree {
            for times in degree + 1 - before..=degree + 4 {
                let mut start: Vec<f64> = (0..before).map(|i| i as f64 - 9.0).collect();
                start.extend(vec![0.0; times]);
                let mut knots = start.clone();
                knots.push(1.0);
                // The same at the other end, mirrored about 1.
                knots.extend(start.iter().rev().map(|k| 2.0 - k));
                let n = knots.len() - degree - 1;
                let (p, w) = (random.points(n, 1.0), random.weights(n));
                let c = from_unclamped(degree, &knots, &p, &w).unwrap();
                let what = format!("degree {degree} before {before} times {times}");
                let mut want = vec![0.0; degree + 1];
                want.push(1.0);
                want.extend(vec![2.0; degree + 1]);
                assert_eq!(c.knots().as_slice(), want, "{what}");
                if times > degree {
                    // Nothing to insert: what is left is kept exactly.
                    let dropped = before + times - degree - 1;
                    assert_eq!(c.control_points(), &p[dropped..n - dropped], "{what}");
                    assert_eq!(c.weights(), &w[dropped..n - dropped], "{what}");
                }
                for i in 0..40 {
                    let u = f64::from(i) / 20.0;
                    let want = by_definition(degree, &knots, &p, &w, u);
                    let d = distance(c.point_at(u).unwrap(), want);
                    assert!(d <= POINT, "{what} u {u}: {d}");
                }
            }
        }
    }
}

#[test]
fn an_interior_knot_is_repeated_at_most_degree_times() {
    for degree in [1, 2, 3, MAX_DEGREE] {
        let list = |times: usize| -> Vec<f64> {
            let before = (0..=degree).map(|i| i as f64 - degree as f64);
            let after = (0..=degree).map(|i| 2.0 + i as f64);
            before.chain(vec![1.0; times]).chain(after).collect()
        };
        let n = |times: usize| degree + 1 + times;
        let make = |times: usize| {
            let (p, w) = (Random(83).points(n(times), 1.0), vec![1.0; n(times)]);
            from_unclamped(degree, &list(times), &p, &w)
        };
        assert_eq!(make(degree).unwrap().knots().multiplicity(1.0), degree);
        for times in [degree + 1, degree + 2] {
            assert_eq!(
                make(times),
                Err(NurbsError::InteriorMultiplicityTooHigh {
                    knot: 1.0,
                    multiplicity: times,
                    max: degree
                })
            );
        }
    }
}

#[test]
fn an_empty_domain_is_an_error_and_one_of_an_ulp_is_not() {
    let p = Random(89).points(3, 1.0);
    let make = |knots: [f64; 6]| from_unclamped(2, &knots, &p, &[1.0; 3]);
    let empty = Err(NurbsError::EmptyDomain { knot: 2.0 });
    assert_eq!(make([0.0, 1.0, 2.0, 2.0, 3.0, 4.0]), empty);
    assert_eq!(make([2.0; 6]), empty);
    assert_eq!(
        make([-1.0, -0.0, -0.0, 0.0, 0.0, 1.0]),
        Err(NurbsError::EmptyDomain { knot: 0.0 })
    );
    let next = 2.0_f64.next_up();
    let c = make([0.0, 1.0, 2.0, next, 3.0, 4.0]).unwrap();
    assert_eq!(c.domain(), range(2.0, next));
    // Between knots 1 and `next`, 2 is an ulp short of the end, and between
    // 2 and 3, `next` is an ulp past the start. Both ends are P1 but for an
    // ulp of 2 (4.4e-16) times a distance of at most 3.5.
    assert!(distance(c.point_at(2.0).unwrap(), p[1]) <= 2e-15);
    assert!(distance(c.point_at(next).unwrap(), p[1]) <= 2e-15);
}

/// Each list breaks a rule and all that come after it in the documented order.
#[test]
fn checks_run_in_the_documented_order() {
    let nan = f64::NAN;
    let bad_point = [Point3::new(0.0, nan, 0.0); 4];
    let good = [Point3::new(0.0, 0.0, 0.0); 4];
    let make = |degree, knots: &[f64], p: &[Point3], w: &[f64]| {
        from_unclamped(degree, knots, p, w).unwrap_err()
    };
    for degree in [0, MAX_DEGREE + 1, usize::MAX] {
        assert_eq!(
            make(degree, &[nan], &bad_point, &[]),
            NurbsError::InvalidDegree { degree }
        );
    }
    assert_eq!(
        make(2, &[2.0, 1.0, 0.0, 0.0, 0.0], &bad_point, &[]),
        NurbsError::TooFewKnots { degree: 2, len: 5 }
    );
    assert_eq!(
        make(1, &[], &[], &[]),
        NurbsError::TooFewKnots { degree: 1, len: 0 }
    );
    assert!(matches!(
        make(2, &[2.0, 1.0, nan, 0.0, 0.0, 0.0], &bad_point, &[]),
        NurbsError::KnotNotFinite { index: 2, .. }
    ));
    let over = MAX_KNOT.next_up();
    assert_eq!(
        make(2, &[2.0, 1.0, 0.0, 0.0, 0.0, over], &bad_point, &[]),
        NurbsError::KnotOutOfRange {
            index: 5,
            value: over
        }
    );
    assert_eq!(
        make(2, &[2.0, 1.0, 1.0, 1.0, 1.0, 1.0], &bad_point, &[]),
        NurbsError::KnotsDecreasing { index: 1 }
    );
    assert_eq!(
        make(2, &[0.0, 1.0, 1.0, 1.0, 1.0, 1.0], &bad_point, &[]),
        NurbsError::EmptyDomain { knot: 1.0 }
    );
    assert_eq!(
        make(1, &[0.0, 1.0, 2.0, 2.0, 3.0, 4.0], &bad_point[..1], &[]),
        NurbsError::InteriorMultiplicityTooHigh {
            knot: 2.0,
            multiplicity: 2,
            max: 1
        }
    );
    let knots: Vec<f64> = (0..7).map(f64::from).collect();
    for found in [0, 1, 3, 4] {
        // Degree 1 on 7 knots needs 5 points.
        assert_eq!(
            make(1, &knots, &bad_point[..found], &[]),
            NurbsError::ControlPointCountMismatch { expected: 5, found }
        );
    }
    assert_eq!(
        make(2, &knots, &bad_point, &[-1.0; 5]),
        NurbsError::WeightCountMismatch {
            expected: 4,
            found: 5
        }
    );
    assert_eq!(
        make(2, &knots, &bad_point, &[-1.0; 4]),
        NurbsError::NonFinitePoint { index: 0 }
    );
    assert_eq!(
        make(2, &knots, &good, &[1.0, 0.0, 1.0, 1.0]),
        NurbsError::InvalidWeight {
            index: 1,
            weight: 0.0
        }
    );
}

/// A point or weight with no effect on the curve is dropped, but not before
/// it is checked.
#[test]
fn what_is_dropped_is_checked_too() {
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0];
    let p = [Point3::new(f64::NAN, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0)];
    let p = [p[0], p[1], p[1]];
    assert_eq!(
        from_unclamped(1, &knots, &p, &[1.0; 3]),
        Err(NurbsError::NonFinitePoint { index: 0 })
    );
    let p = [p[1]; 3];
    assert_eq!(
        from_unclamped(1, &knots, &p, &[-1.0, 1.0, 1.0]),
        Err(NurbsError::InvalidWeight {
            index: 0,
            weight: -1.0
        })
    );
}

#[test]
fn knots_reach_the_largest_allowed() {
    let m = MAX_KNOT;
    let knots = [-m, -m / 2.0, 0.0, 1.0, m / 2.0, m];
    let p = Random(97).points(3, 1.0);
    let c = from_unclamped(2, &knots, &p, &[1.0; 3]).unwrap();
    for i in 0..20 {
        let u = f64::from(i) / 20.0;
        let want = by_definition(2, &knots, &p, &[1.0; 3], u);
        assert!(distance(c.point_at(u).unwrap(), want) <= POINT, "u {u}");
    }
}

/// Short lists of knots from a few values, right or wrong. None may panic,
/// and the ones accepted are just those the documented rules allow.
#[test]
fn hostile_input_is_an_error_not_a_panic() {
    let mut random = Random(101);
    let mut accepted = 0;
    for round in 0..200_000 {
        let degree = random.below(5);
        let len = random.below(16);
        let mut knots: Vec<f64> = (0..len)
            .map(|_| match random.below(400) {
                0 => f64::NAN,
                1 => f64::INFINITY,
                2 => f64::NEG_INFINITY,
                3 => MAX_KNOT.next_up(),
                4 => f64::MAX,
                5 => SUB,
                6 => -0.0,
                _ => random.below(6) as f64,
            })
            .collect();
        if random.below(10) > 0 {
            knots.sort_by(f64::total_cmp);
        }
        let mut n = len.saturating_sub(degree + 1);
        if random.below(10) == 0 {
            n = random.below(16);
        }
        let (p, w) = (random.points(n, 1.0), random.weights(n));
        let got = from_unclamped(degree, &knots, &p, &w);

        let right = degree > 0
            && n > degree
            && len == n + degree + 1
            && knots.iter().all(|k| k.abs() <= MAX_KNOT)
            && knots.is_sorted()
            && knots[degree] < knots[n]
            && knots
                .iter()
                .filter(|&&k| knots[degree] < k && k < knots[n])
                .all(|k| knots.iter().filter(|&j| j == k).count() <= degree);
        assert_eq!(got.is_ok(), right, "round {round} {degree} {knots:?} {n}");
        if let Ok(c) = got {
            accepted += 1;
            let domain = range(knots[degree], knots[n]);
            assert_eq!(c.domain(), domain);
            for u in samples(domain, 4).filter(|&u| u < domain.end()) {
                let want = by_definition(degree, &knots, &p, &w, u);
                let d = distance(c.point_at(u).unwrap(), want);
                assert!(d <= POINT, "round {round} {degree} {knots:?} u {u}: {d}");
            }
        }
    }
    assert!(accepted > 10_000, "{accepted}");
}

// Weights of any size, as in `insert_knot`.

#[test]
fn tiny_huge_and_uneven_weights_keep_the_shape() {
    let clamped = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let uneven = [-4.0, -3.0, -1.0, 0.0, 1.0, 1.5, 3.0, 4.0];
    let p = [[0.0, 1.0, 0.0], [1.0, 3.0, 0.0], [2.0, -1.0, 5.0], [3.0; 3]];
    let max = f64::MAX;
    for weights in [
        [SUB, 2.0 * SUB, SUB, 3.0 * SUB],
        [SUB, 1.0, 3.0 * SUB, 1.0],
        [max, max, max, max],
        [max, max / 3.0, max, max / 7.0],
        [1e-300, 1e300, 1e-300, 1.0],
        [f64::MIN_POSITIVE, max, 1.0, f64::MIN_POSITIVE],
    ] {
        let c = curve(3, &clamped, &p, &weights);
        let same = |piece: &NurbsCurve| {
            for u in samples(piece.domain(), 40) {
                let d = distance(c.point_at(u).unwrap(), piece.point_at(u).unwrap());
                // `POINT` for a curve of size 5.
                assert!(d <= 5.0 * POINT, "{weights:?} u {u}: {d}");
            }
        };
        for at in [0.3, 1e-9, 0.999] {
            let (a, b) = c.split(at).unwrap();
            same(&a);
            same(&b);
            // One factor scales both, so that they can be joined again.
            assert_eq!(a.weights().last(), b.weights().first());
        }
        same(&c.restrict(range(0.2, 0.9)).unwrap());

        // The definition needs weights it can multiply. Dividing by a power
        // of two close to the largest only loses those that don't matter.
        let c = from_unclamped(3, &uneven, &points(&p), &weights).unwrap();
        let largest = weights.iter().copied().fold(0.0, f64::max);
        let scaled = weights.map(|w| w / largest);
        for i in 0..40 {
            let u = f64::from(i) / 40.0;
            let want = by_definition(3, &uneven, &points(&p), &scaled, u);
            let d = distance(c.point_at(u).unwrap(), want);
            assert!(d <= 5.0 * POINT, "{weights:?} u {u}: {d}");
        }
    }
}

#[test]
fn weights_too_far_apart_to_store_a_blend_are_an_error() {
    let far = Err(NurbsError::WeightsTooFarApart);
    let knots = [0.0, 0.0, 0.25, 0.5, 1.0, 1.0];
    let p = [[0.0; 3], [1.0; 3], [2.0; 3], [3.0; 3]];
    let c = curve(1, &knots, &p, &[SUB, 2.0 * SUB, 1.0, f64::MAX]);
    assert_eq!(
        c.split(0.2).map(|_| ()),
        Err(NurbsError::WeightsTooFarApart)
    );
    assert_eq!(c.restrict(range(0.2, 1.0)), far);
    // At 0.25, and between the last two, no weight loses digits.
    assert!(c.split(0.25).is_ok());
    assert!(c.split(0.75).is_ok());
    // The largest weight does not act on [0.1, 0.4], so there is room.
    let r = c.restrict(range(0.1, 0.4)).unwrap();
    for u in samples(r.domain(), 20) {
        let d = distance(r.point_at(u).unwrap(), c.point_at(u).unwrap());
        assert!(d <= 3.0 * POINT, "u {u}: {d}");
    }
    // The same with the largest weight before the range.
    let c = curve(1, &knots, &p, &[f64::MAX, 1.0, 2.0 * SUB, SUB]);
    let r = c.restrict(range(0.6, 0.9)).unwrap();
    for u in samples(r.domain(), 20) {
        let d = distance(r.point_at(u).unwrap(), c.point_at(u).unwrap());
        assert!(d <= 3.0 * POINT, "u {u}: {d}");
    }

    let knots = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
    let p = points(&p[..3]);
    assert_eq!(
        from_unclamped(2, &knots, &p, &[SUB, 4.0 * SUB, f64::MAX]),
        far
    );
    assert!(from_unclamped(2, &knots, &p, &[SUB, 4.0 * SUB, 1.0]).is_ok());
}

/// On a line with weights `w0` and `w1` over `[0, 3]`, the point at `u` is
/// `u w1 / ((3 - u) w0 + u w1)` of the way along, and its weight
/// `((3 - u) w0 + u w1) / 3`. The numbers below are that in exact rationals,
/// rounded once. One ulp from the end, `1 - u / 3` has no correct digits.
#[test]
fn a_cut_next_to_the_end_is_right_with_uneven_weights() {
    let p = [[0.0; 3], [1.0; 3]];
    let c = curve(1, &[0.0, 0.0, 3.0, 3.0], &p, &[1e16, 1.0]);
    let (_, after) = c.split(3.0_f64.next_down()).unwrap();
    let (x, w) = (after.control_points()[0].x, after.weights()[0]);
    assert!((x / 0.403_177_463_170_647_73 - 1.0).abs() < 1e-15, "{x}");
    assert!((w / 2.480_297_366_166_875_2 - 1.0).abs() < 1e-15, "{w}");
}

/// The smallest parameter there is, over a span of 4: a quarter of it is not
/// an `f64`. With weights 3 SUB and 1 the point is
/// `SUB / ((4 - SUB) 3 SUB + SUB)`, 1/13 of the way along.
#[test]
fn a_cut_at_the_smallest_parameter_is_right() {
    let p = [[0.0; 3], [1.0; 3]];
    let c = curve(1, &[0.0, 0.0, 4.0, 4.0], &p, &[3.0 * SUB, 1.0]);
    let (before, after) = c.split(SUB).unwrap();
    for x in [
        c.point_at(SUB).unwrap().x,
        before.control_points()[1].x,
        after.control_points()[0].x,
    ] {
        assert!((x * 13.0 - 1.0).abs() < 1e-15, "{x}");
    }
}

#[test]
fn control_points_near_the_largest_number_do_not_overflow() {
    let m = f64::MAX;
    let p = [[m, -m, m], [m, m, m], [m, -m, -m]];
    let w = [1.0, 0.3, 7.0];
    let c = curve(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], &p, &w);
    let (a, b) = c.split(0.4).unwrap();
    let r = c.restrict(range(0.1, 0.8)).unwrap();
    let knots = [0.0, 1.0, 3.0, 4.0, 8.0, 9.0];
    let u = from_unclamped(2, &knots, &points(&p), &w).unwrap();
    for c in [a, b, r, u] {
        assert!(c.control_points().iter().all(|p| p.x == m));
    }
}

#[test]
fn a_curve_in_a_parameter_plane_works_the_same() {
    let flat = |p: &[Point3]| -> Vec<Point2> { p.iter().map(|p| Point2::new(p.x, p.y)).collect() };
    let same = |a: &NurbsCurve2, b: &NurbsCurve| {
        assert_eq!(a.knots(), b.knots());
        assert_eq!(a.weights(), b.weights());
        assert_eq!(a.control_points(), flat(b.control_points()));
    };
    let mut random = Random(103);
    let c3 = random_curve(&mut random, 3, 1.0);
    let c2 = NurbsCurve2::new(
        c3.knots().clone(),
        flat(c3.control_points()),
        c3.weights().to_vec(),
    )
    .unwrap();
    let ((a2, b2), (a3, b3)) = (c2.split(0.7).unwrap(), c3.split(0.7).unwrap());
    same(&a2, &a3);
    same(&b2, &b3);
    let r = range(-1.5, 0.7);
    same(&c2.restrict(r).unwrap(), &c3.restrict(r).unwrap());
    assert_eq!(c2.restrict(c2.domain()), Ok(c2.clone()));

    let knots: Vec<f64> = (0..10).map(|i| f64::from(i * i)).collect();
    let (p, w) = (random.points(6, 1.0), random.weights(6));
    let u2 = NurbsCurve2::from_unclamped(3, knots.clone(), flat(&p), w.clone()).unwrap();
    same(&u2, &from_unclamped(3, &knots, &p, &w).unwrap());

    assert!(matches!(
        c2.split(3.0),
        Err(NurbsError::KnotNotInside { .. })
    ));
    assert!(matches!(
        c2.restrict(range(0.0, 4.0)),
        Err(NurbsError::ParameterOutOfDomain { parameter: 4.0, .. })
    ));
    assert_eq!(
        NurbsCurve2::from_unclamped(1, vec![0.0, 1.0, 1.0, 2.0], flat(&p[..2]), vec![1.0; 2]),
        Err(NurbsError::EmptyDomain { knot: 1.0 })
    );
}
