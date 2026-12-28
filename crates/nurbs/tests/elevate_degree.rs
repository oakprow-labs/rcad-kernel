//! Degree elevation: the shape stays, the degree rises by one, and each
//! interior knot is there once more.
//!
//! Oracles: control points worked out exactly by hand (and by two unrelated
//! exact routes, see `scripts/exact.py`), a polynomial and a circle that are
//! known in closed form, the old curve at equal parameters, and properties
//! that fix the answer because the control points of a spline on given knots
//! are unique: reversal, inserting a knot before or after, splitting before
//! or after.

use geometry::{Point2, Point3};
use rcad_nurbs::{KnotVector, MAX_DEGREE, MAX_KNOT, NurbsCurve, NurbsCurve2, NurbsError};

const EPS: f64 = f64::EPSILON;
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

    fn below(&mut self, n: usize) -> usize {
        ((self.unit() * n as f64) as usize).min(n - 1)
    }
}

fn curve(degree: usize, knots: &[f64], points: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        points
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
        weights.to_vec(),
    )
    .unwrap()
}

fn curve2(degree: usize, knots: &[f64], points: &[[f64; 2]], weights: &[f64]) -> NurbsCurve2 {
    NurbsCurve2::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        points.iter().map(|&[u, v]| Point2::new(u, v)).collect(),
        weights.to_vec(),
    )
    .unwrap()
}

fn coords(c: &NurbsCurve) -> Vec<[f64; 3]> {
    c.control_points().iter().map(|p| [p.x, p.y, p.z]).collect()
}

fn distance(a: Point3, b: Point3) -> f64 {
    (a.x - b.x).hypot(a.y - b.y).hypot(a.z - b.z)
}

/// The largest absolute coordinate of the control points.
fn size_of(c: &NurbsCurve) -> f64 {
    coords(c)
        .iter()
        .flatten()
        .fold(0.0, |m: f64, v| m.max(v.abs()))
}

/// A clamped curve over `[0, k_last + gap]` with `interior` distinct interior
/// knots, each repeated 1 to `max_mult` times, control points in `[-1, 1]` and
/// weights in `[w_lo, w_hi]`. Knots are multiples of 1/16, so that mirroring
/// them is exact.
fn random_curve(
    random: &mut Random,
    degree: usize,
    interior: usize,
    max_mult: usize,
    [w_lo, w_hi]: [f64; 2],
) -> NurbsCurve {
    let mut step = 0;
    let mut knots = vec![0.0; degree + 1];
    for _ in 0..interior {
        step += 3 + random.below(14);
        let copies = 1 + random.below(max_mult.min(degree));
        knots.extend(vec![step as f64 / 16.0; copies]);
    }
    step += 3 + random.below(14);
    knots.extend(vec![step as f64 / 16.0; degree + 1]);
    let n = knots.len() - degree - 1;
    let points: Vec<_> = (0..n)
        .map(|_| [(); 3].map(|()| random.between(-1.0, 1.0)))
        .collect();
    let weights: Vec<_> = (0..n).map(|_| random.between(w_lo, w_hi)).collect();
    curve(degree, &knots, &points, &weights)
}

/// 201 parameters over the domain, with both ends and every distinct knot.
fn parameters(c: &NurbsCurve) -> Vec<f64> {
    let d = c.domain();
    let mut ts: Vec<f64> = (0..=200)
        .map(|i| {
            if i == 200 {
                d.end()
            } else {
                d.start() + (d.end() - d.start()) * i as f64 / 200.0
            }
        })
        .collect();
    ts.extend(c.knots().as_slice());
    ts.sort_by(f64::total_cmp);
    ts.dedup();
    ts
}

/// The largest distance between two curves of one domain at the same
/// parameter. Evaluation of each adds a few ulps of the size.
fn change(old: &NurbsCurve, new: &NurbsCurve) -> f64 {
    parameters(old)
        .iter()
        .map(|&t| distance(old.point_at(t).unwrap(), new.point_at(t).unwrap()))
        .fold(0.0, f64::max)
}

fn close(a: f64, b: f64, tolerance: f64) -> bool {
    (a - b).abs() <= tolerance
}

fn assert_points(c: &NurbsCurve, expected: &[[f64; 3]], tolerance: f64) {
    let got = coords(c);
    assert_eq!(got.len(), expected.len(), "number of control points");
    for (i, (g, e)) in got.iter().zip(expected).enumerate() {
        for k in 0..3 {
            assert!(
                close(g[k], e[k], tolerance),
                "point {i} coordinate {k}: {} against {}",
                g[k],
                e[k]
            );
        }
    }
}

fn assert_weights(weights: &[f64], expected: &[f64], tolerance: f64) {
    assert_eq!(weights.len(), expected.len(), "number of weights");
    for (i, (g, e)) in weights.iter().zip(expected).enumerate() {
        assert!(close(*g, *e, tolerance), "weight {i}: {g} against {e}");
    }
}

// -- By hand ---------------------------------------------------------------

#[test]
fn a_quadratic_bezier_gets_the_cubic_control_points_with_thirds() {
    // Q1 = P0/3 + 2 P1/3 = (2, 4), Q2 = 2 P1/3 + P2/3 = (4, 4).
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [3.0, 6.0, 0.0], [6.0, 0.0, 0.0]],
        &[1.0; 3],
    );
    let (e, _) = c.elevate_degree().unwrap();
    assert_eq!(e.degree(), 3);
    assert_eq!(
        e.knots().as_slice(),
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]
    );
    assert_points(
        &e,
        &[
            [0.0, 0.0, 0.0],
            [2.0, 4.0, 0.0],
            [4.0, 4.0, 0.0],
            [6.0, 0.0, 0.0],
        ],
        4.0 * EPS * 6.0,
    );
    assert_eq!(e.weights(), &[1.0; 4], "equal weights stay exactly 1");
    assert_eq!(coords(&e)[0], [0.0, 0.0, 0.0]);
    assert_eq!(coords(&e)[3], [6.0, 0.0, 0.0]);
}

#[test]
fn a_polyline_gets_its_midpoints() {
    // Degree 1 to 2: each segment [A, B] becomes A, (A + B) / 2, B, and each
    // joint, a knot repeated once, is repeated twice.
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 2.0],
        &[[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 1.0, 4.0]],
        &[1.0; 3],
    );
    let (e, _) = c.elevate_degree().unwrap();
    assert_eq!(
        e.knots().as_slice(),
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]
    );
    assert_points(
        &e,
        &[
            [0.0, 0.0, 0.0],
            [0.5, 1.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 1.5, 2.0],
            [3.0, 1.0, 4.0],
        ],
        2.0 * EPS * 4.0,
    );
    assert_eq!(e.weights(), &[1.0; 5]);
}

#[test]
fn a_rational_line_gets_the_weights_one_two_three() {
    // w' = (1, (1 + 3) / 2, 3); the middle point is (1 * P0 + 3 * P1) / 4.
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [4.0, 8.0, 0.0]],
        &[1.0, 3.0],
    );
    let (e, _) = c.elevate_degree().unwrap();
    assert_points(
        &e,
        &[[0.0, 0.0, 0.0], [3.0, 6.0, 0.0], [4.0, 8.0, 0.0]],
        4.0 * EPS * 8.0,
    );
    assert_weights(e.weights(), &[1.0, 2.0, 3.0], 4.0 * EPS * 3.0);
    assert_eq!(e.weights()[0], 1.0);
    assert_eq!(e.weights()[2], 3.0);
}

#[test]
fn a_rational_quadratic_bezier_gets_the_blended_weights_and_points() {
    // Weights 1, 2, 4 give 1, 5/3, 8/3, 4. Q1 = (P0 + 4 P1) / 5 and
    // Q2 = (P1 + P2) / 2.
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [5.0, 10.0, 5.0], [9.0, 0.0, 3.0]],
        &[1.0, 2.0, 4.0],
    );
    let (e, _) = c.elevate_degree().unwrap();
    assert_points(
        &e,
        &[
            [0.0, 0.0, 0.0],
            [4.0, 8.0, 4.0],
            [7.0, 5.0, 4.0],
            [9.0, 0.0, 3.0],
        ],
        8.0 * EPS * 10.0,
    );
    assert_weights(
        e.weights(),
        &[1.0, 5.0 / 3.0, 8.0 / 3.0, 4.0],
        8.0 * EPS * 4.0,
    );
}

#[test]
fn a_simple_knot_comes_out_again_leaving_a_double_one() {
    // Degree 2, knots 0 0 0 1 2 2 2: the cubic has 0 0 0 0 1 1 2 2 2 2.
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0],
        &[
            [0.0, 0.0, 0.0],
            [2.0, 4.0, 0.0],
            [6.0, 4.0, 0.0],
            [8.0, 0.0, 0.0],
        ],
        &[1.0; 4],
    );
    let (e, elevation) = c.elevate_degree().unwrap();
    assert_eq!(
        e.knots().as_slice(),
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0]
    );
    assert_points(
        &e,
        &[
            [0.0, 0.0, 0.0],
            [4.0 / 3.0, 8.0 / 3.0, 0.0],
            [8.0 / 3.0, 4.0, 0.0],
            [16.0 / 3.0, 4.0, 0.0],
            [20.0 / 3.0, 8.0 / 3.0, 0.0],
            [8.0, 0.0, 0.0],
        ],
        1e-14 * 8.0,
    );
    assert!(elevation.bound >= 0.0 && elevation.bound <= 1e-12 * 8.0);
    assert!(change(&c, &e) <= elevation.bound);
}

#[test]
fn a_double_knot_of_a_quadratic_needs_nothing_taken_out() {
    // The knot's multiplicity is the degree: the pieces are already Bezier
    // and the cubic has it three times.
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 3.0, 0.0],
            [3.0, 3.0, 0.0],
            [4.0, 0.0, 0.0],
            [5.0, 2.0, 0.0],
        ],
        &[1.0; 5],
    );
    let (e, _) = c.elevate_degree().unwrap();
    assert_eq!(
        e.knots().as_slice(),
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0]
    );
    assert_points(
        &e,
        &[
            [0.0, 0.0, 0.0],
            [2.0 / 3.0, 2.0, 0.0],
            [5.0 / 3.0, 3.0, 0.0],
            [3.0, 3.0, 0.0],
            [11.0 / 3.0, 1.0, 0.0],
            [13.0 / 3.0, 2.0 / 3.0, 0.0],
            [5.0, 2.0, 0.0],
        ],
        1e-14 * 5.0,
    );
    // The joint is a control point of both pieces, bit for bit.
    let p = coords(&e);
    assert_eq!(p[3], [3.0, 3.0, 0.0]);
}

#[test]
fn a_rational_cubic_with_a_simple_knot_in_the_plane_gets_the_quartic_worked_out_exactly() {
    // Exact values from `scripts/exact.py`, case H7, by two unrelated routes.
    let c = curve2(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0],
        &[[0.0, 0.0], [1.0, 2.0], [3.0, 2.0], [4.0, 0.0], [6.0, 1.0]],
        &[1.0, 2.0, 1.0, 3.0, 1.0],
    );
    let (e, _) = c.elevate_degree().unwrap();
    assert_eq!(e.degree(), 4);
    assert_eq!(
        e.knots().as_slice(),
        &[0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0, 2.0]
    );
    let expected = [
        [0.0, 0.0],
        [6.0 / 7.0, 12.0 / 7.0],
        [9.0 / 7.0, 2.0],
        [32.0 / 11.0, 16.0 / 11.0],
        [39.0 / 10.0, 1.0 / 5.0],
        [21.0 / 5.0, 1.0 / 10.0],
        [6.0, 1.0],
    ];
    assert_eq!(e.control_points().len(), expected.len());
    for (i, (p, x)) in e.control_points().iter().zip(expected).enumerate() {
        assert!(close(p.u, x[0], 1e-13), "point {i} u: {}", p.u);
        assert!(close(p.v, x[1], 1e-13), "point {i} v: {}", p.v);
    }
    assert_weights(
        e.weights(),
        &[
            1.0,
            7.0 / 4.0,
            7.0 / 4.0,
            11.0 / 8.0,
            5.0 / 2.0,
            5.0 / 2.0,
            1.0,
        ],
        1e-13,
    );
}

// -- Known in closed form --------------------------------------------------

#[test]
fn a_cubic_polynomial_curve_is_the_same_polynomial_after_elevation() {
    // (t, t^2, t^3) on [0, 1] in Bernstein form.
    let c = curve(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0 / 3.0, 0.0, 0.0],
            [2.0 / 3.0, 1.0 / 3.0, 0.0],
            [1.0, 1.0, 1.0],
        ],
        &[1.0; 4],
    );
    let split_in_two = c.insert_knot(0.4, 1).unwrap();
    for source in [c, split_in_two] {
        let (e, _) = source.elevate_degree().unwrap();
        assert_eq!(e.degree(), 4);
        for i in 0..=100 {
            let t = i as f64 / 100.0;
            let p = e.point_at(t).unwrap();
            assert!(close(p.x, t, 8.0 * EPS), "x at {t}");
            assert!(close(p.y, t * t, 8.0 * EPS), "y at {t}");
            assert!(close(p.z, t * t * t, 8.0 * EPS), "z at {t}");
        }
    }
}

#[test]
fn the_full_circle_stays_on_the_circle() {
    let s = std::f64::consts::FRAC_1_SQRT_2;
    let c = curve(
        2,
        &[
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        &[
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [-1.0, 1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [-1.0, -1.0, 0.0],
            [0.0, -1.0, 0.0],
            [1.0, -1.0, 0.0],
            [1.0, 0.0, 0.0],
        ],
        &[1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0],
    );
    let (e, elevation) = c.elevate_degree().unwrap();
    assert_eq!(e.degree(), 3);
    for i in 0..=720 {
        let t = i as f64 / 720.0;
        let p = e.point_at(t).unwrap();
        assert!(close(p.x.hypot(p.y), 1.0, 4.0 * EPS), "radius at {t}");
        assert_eq!(p.z, 0.0);
    }
    // The parameter is kept, not only the shape.
    assert!(change(&c, &e) <= elevation.bound);
}

// -- Structure -------------------------------------------------------------

#[test]
fn the_degree_and_knots_change_as_stated() {
    let mut random = Random(0x9e3779b97f4a7c15);
    for degree in 1..=8 {
        for trial in 0..6 {
            let c = random_curve(&mut random, degree, 1 + trial % 3, degree, [0.2, 5.0]);
            let (e, _) = c.elevate_degree().unwrap();
            assert_eq!(e.degree(), degree + 1);
            let (old, new) = (c.knots().as_slice(), e.knots().as_slice());
            let (a, b) = (c.domain().start(), c.domain().end());
            // Ends: exactly degree + 2 copies of the same two values.
            assert_eq!(e.domain().start().to_bits(), a.to_bits());
            assert_eq!(e.domain().end().to_bits(), b.to_bits());
            assert_eq!(new.iter().filter(|&&k| k == a).count(), degree + 2);
            assert_eq!(new.iter().filter(|&&k| k == b).count(), degree + 2);
            // Each distinct interior knot: its value, and one copy more.
            let mut inside: Vec<f64> = old[degree + 1..old.len() - degree - 1].to_vec();
            inside.dedup();
            for &u in &inside {
                assert_eq!(
                    e.knots().multiplicity(u),
                    c.knots().multiplicity(u) + 1,
                    "knot {u}"
                );
            }
            let mut inside_new: Vec<f64> = new[degree + 2..new.len() - degree - 2].to_vec();
            inside_new.dedup();
            assert_eq!(inside_new, inside, "no knot appears or goes");
            // One more control point per distinct knot, ends included.
            assert_eq!(
                e.control_points().len(),
                c.control_points().len() + inside.len() + 1
            );
            assert_eq!(e.weights().len(), e.control_points().len());
            assert!(e.weights().iter().all(|w| *w > 0.0 && w.is_finite()));
            // The first and last control points and weights are the old ones.
            let (p, q) = (coords(&c), coords(&e));
            assert_eq!(q[0], p[0]);
            assert_eq!(q[q.len() - 1], p[p.len() - 1]);
            assert_eq!(e.weights()[0], c.weights()[0]);
            assert_eq!(
                e.weights()[e.weights().len() - 1],
                c.weights()[c.weights().len() - 1]
            );
        }
    }
}

#[test]
fn unit_weights_stay_exactly_one() {
    let mut random = Random(77);
    for degree in 1..=6 {
        let c = random_curve(&mut random, degree, 3, degree, [1.0, 1.0]);
        let (e, _) = c.elevate_degree().unwrap();
        assert!(e.weights().iter().all(|&w| w == 1.0), "degree {degree}");
    }
}

#[test]
fn a_plane_curve_is_the_same_as_the_space_curve_with_z_zero() {
    let mut random = Random(5);
    for degree in 1..=5 {
        let c = random_curve(&mut random, degree, 2, degree, [0.5, 2.0]);
        let flat = curve2(
            degree,
            c.knots().as_slice(),
            &coords(&c).iter().map(|p| [p[0], p[1]]).collect::<Vec<_>>(),
            c.weights(),
        );
        let space = curve(
            degree,
            c.knots().as_slice(),
            &coords(&c)
                .iter()
                .map(|p| [p[0], p[1], 0.0])
                .collect::<Vec<_>>(),
            c.weights(),
        );
        let (e2, b2) = flat.elevate_degree().unwrap();
        let (e3, b3) = space.elevate_degree().unwrap();
        assert_eq!(e2.knots(), e3.knots());
        assert_eq!(e2.weights(), e3.weights());
        assert!(close(b2.bound, b3.bound, 1e-9 * b3.bound));
        for (p2, p3) in e2.control_points().iter().zip(e3.control_points()) {
            assert_eq!((p2.u, p2.v), (p3.x, p3.y));
            assert_eq!(p3.z, 0.0);
        }
    }
}

#[test]
fn equal_input_gives_equal_bits() {
    let mut random = Random(31);
    let c = random_curve(&mut random, 4, 3, 3, [0.2, 5.0]);
    let (a, x) = c.elevate_degree().unwrap();
    let (b, y) = c.elevate_degree().unwrap();
    assert_eq!(a, b);
    assert_eq!(x.bound.to_bits(), y.bound.to_bits());
}

// -- The shape and the bound -----------------------------------------------

#[test]
fn the_shape_stays_within_a_few_ulps_up_to_degree_five_and_within_the_bound_always() {
    let mut random = Random(0x1234_5678_9abc_def1);
    for degree in [1, 2, 3, 4, 5, 6, 8, 12] {
        for (max_mult, weights) in [
            (1, [1.0, 1.0]),
            (1, [0.2, 5.0]),
            (degree, [1.0, 1.0]),
            (degree, [0.2, 5.0]),
        ] {
            for _ in 0..3 {
                let c = random_curve(&mut random, degree, 3, max_mult, weights);
                let size = size_of(&c);
                let (e, elevation) = c.elevate_degree().unwrap();
                let moved = change(&c, &e);
                // Evaluating the two curves adds a few ulps of the size.
                assert!(
                    moved <= elevation.bound + 16.0 * EPS * size,
                    "degree {degree}: change {moved} over the bound {}",
                    elevation.bound
                );
                assert!(elevation.bound.is_finite() && elevation.bound > 0.0);
                if degree <= 5 {
                    // Measured on a float prototype: change at most 6.1 ulps of
                    // the size, bound at most 980.
                    assert!(
                        moved <= 32.0 * EPS * size,
                        "degree {degree}: change {moved}"
                    );
                    assert!(
                        elevation.bound <= 1e-12 * size,
                        "degree {degree}: bound {}",
                        elevation.bound
                    );
                }
            }
        }
    }
}

#[test]
fn a_chain_of_elevations_keeps_the_shape_and_adds_the_bounds() {
    // A polyline up to degree 5: each knot ends up there 5 times, the degree.
    let mut random = Random(404);
    let line = random_curve(&mut random, 1, 3, 1, [1.0, 1.0]);
    let mut current = line.clone();
    let mut total = 0.0;
    for degree in 2..=5 {
        let (next, elevation) = current.elevate_degree().unwrap();
        assert_eq!(next.degree(), degree);
        total += elevation.bound;
        current = next;
    }
    let size = size_of(&line);
    assert!(change(&line, &current) <= total + 16.0 * EPS * size);
    let k = line.knots().as_slice();
    for &u in &k[2..k.len() - 2] {
        assert_eq!(current.knots().multiplicity(u), 5);
    }
}

// -- Properties that fix the answer ----------------------------------------

/// `c` with its parameter mirrored: control points and weights in reverse and
/// knots `a + b - u`, which is exact for knots that are multiples of 1/16.
fn mirrored(c: &NurbsCurve) -> NurbsCurve {
    let (a, b) = (c.domain().start(), c.domain().end());
    let knots: Vec<f64> = c
        .knots()
        .as_slice()
        .iter()
        .rev()
        .map(|u| a + b - u)
        .collect();
    let mut points = coords(c);
    points.reverse();
    let mut weights = c.weights().to_vec();
    weights.reverse();
    curve(c.degree(), &knots, &points, &weights)
}

/// Whether two curves on the same knots have control points and weights equal
/// to within `n` ulps of the size, and of the weight.
fn same_net(a: &NurbsCurve, b: &NurbsCurve, n: f64) {
    assert_eq!(a.knots(), b.knots());
    let size = size_of(a);
    assert_points(b, &coords(a), n * EPS * size);
    for (i, (x, y)) in a.weights().iter().zip(b.weights()).enumerate() {
        assert!(close(*x, *y, n * EPS * x.max(*y)), "weight {i}: {x} {y}");
    }
}

#[test]
fn elevating_the_mirror_is_the_mirror_of_elevating() {
    let mut random = Random(2024);
    for degree in [2, 3] {
        for weights in [[1.0, 1.0], [0.2, 5.0]] {
            for _ in 0..10 {
                let c = random_curve(&mut random, degree, 3, degree, weights);
                let (a, _) = mirrored(&c).elevate_degree().unwrap();
                let (b, _) = c.elevate_degree().unwrap();
                // Measured at most 2.2 ulps of the size.
                same_net(&a, &mirrored(&b), 64.0);
            }
        }
    }
}

#[test]
fn inserting_a_knot_before_or_after_gives_the_same_net() {
    let mut random = Random(808);
    for degree in [2, 3] {
        for weights in [[1.0, 1.0], [0.2, 5.0]] {
            for _ in 0..10 {
                let c = random_curve(&mut random, degree, 2, degree - 1, weights);
                let d = c.domain();
                // A multiple of 1/32 inside the domain, which is not a knot.
                let mut u = ((d.start() + (d.end() - d.start()) * random.between(0.1, 0.9)) * 32.0)
                    .round()
                    / 32.0;
                if c.knots().multiplicity(u) > 0 {
                    u += 1.0 / 32.0;
                }
                if !(d.start() < u && u < d.end()) || c.knots().multiplicity(u) > 0 {
                    continue;
                }
                let (before, _) = c.insert_knot(u, 1).unwrap().elevate_degree().unwrap();
                let (elevated, _) = c.elevate_degree().unwrap();
                let after = elevated.insert_knot(u, 2).unwrap();
                // Measured at most 2.5 ulps of the size.
                same_net(&before, &after, 64.0);
            }
        }
    }
}

#[test]
fn splitting_a_curve_before_or_after_gives_the_same_pieces() {
    let mut random = Random(909);
    for degree in [2, 3] {
        for weights in [[1.0, 1.0], [0.2, 5.0]] {
            for _ in 0..10 {
                let c = random_curve(&mut random, degree, 2, degree - 1, weights);
                let d = c.domain();
                let u = ((d.start() + (d.end() - d.start()) * random.between(0.1, 0.9)) * 32.0)
                    .round()
                    / 32.0;
                if !(d.start() < u && u < d.end()) || c.knots().multiplicity(u) > 0 {
                    continue;
                }
                let (left, right) = c.split(u).unwrap();
                let (left_e, _) = left.elevate_degree().unwrap();
                let (right_e, _) = right.elevate_degree().unwrap();
                let (whole, _) = c.elevate_degree().unwrap();
                let (whole_left, whole_right) = whole.split(u).unwrap();
                // Measured at most 1.7 ulps of the size.
                same_net(&left_e, &whole_left, 64.0);
                same_net(&right_e, &whole_right, 64.0);
            }
        }
    }
}

#[test]
fn scaling_all_weights_by_a_power_of_two_changes_nothing_but_the_weights() {
    let mut random = Random(66);
    for degree in [1, 2, 3, 5] {
        let c = random_curve(&mut random, degree, 3, degree, [0.2, 5.0]);
        for scale in [2.0f64.powi(40), 2.0f64.powi(-40)] {
            let scaled = curve(
                degree,
                c.knots().as_slice(),
                &coords(&c),
                &c.weights().iter().map(|w| w * scale).collect::<Vec<_>>(),
            );
            let (a, x) = c.elevate_degree().unwrap();
            let (b, y) = scaled.elevate_degree().unwrap();
            assert_eq!(coords(&a), coords(&b), "degree {degree}");
            let back: Vec<f64> = b.weights().iter().map(|w| w / scale).collect();
            assert_eq!(a.weights(), back.as_slice());
            assert_eq!(x.bound.to_bits(), y.bound.to_bits());
        }
    }
}

// -- Boundaries and limits -------------------------------------------------

fn bezier_of_degree(random: &mut Random, degree: usize) -> NurbsCurve {
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    let points: Vec<_> = (0..=degree)
        .map(|_| [(); 3].map(|()| random.between(-1.0, 1.0)))
        .collect();
    curve(degree, &knots, &points, &vec![1.0; degree + 1])
}

fn one_knot_curve(random: &mut Random, degree: usize) -> NurbsCurve {
    let mut knots = vec![0.0; degree + 1];
    knots.push(1.0);
    knots.extend(vec![2.0; degree + 1]);
    let points: Vec<_> = (0..knots.len() - degree - 1)
        .map(|_| [(); 3].map(|()| random.between(-1.0, 1.0)))
        .collect();
    let weights = vec![1.0; points.len()];
    curve(degree, &knots, &points, &weights)
}

#[test]
fn degree_24_goes_to_25_and_25_is_refused() {
    let mut random = Random(25);
    let c = bezier_of_degree(&mut random, MAX_DEGREE - 1);
    let (e, elevation) = c.elevate_degree().unwrap();
    assert_eq!(e.degree(), MAX_DEGREE);
    assert_eq!(e.control_points().len(), MAX_DEGREE + 1);
    // No knot to take out: only rounding in the bound.
    assert!(elevation.bound <= 1e-12 * size_of(&c));
    assert!(change(&c, &e) <= elevation.bound);

    let top = bezier_of_degree(&mut random, MAX_DEGREE);
    assert_eq!(
        top.elevate_degree().err(),
        Some(NurbsError::InvalidDegree {
            degree: MAX_DEGREE + 1
        })
    );
    // With a knot too: the degree is checked before any work.
    let top_knot = one_knot_curve(&mut random, MAX_DEGREE);
    assert_eq!(
        top_knot.elevate_degree().err(),
        Some(NurbsError::InvalidDegree {
            degree: MAX_DEGREE + 1
        })
    );
}

#[test]
fn the_plane_curve_has_the_same_limit() {
    let k = |degree: usize| {
        let mut knots = vec![0.0; degree + 1];
        knots.extend(vec![1.0; degree + 1]);
        knots
    };
    let line = |degree: usize| {
        curve2(
            degree,
            &k(degree),
            &(0..=degree).map(|i| [i as f64, 0.0]).collect::<Vec<_>>(),
            &vec![1.0; degree + 1],
        )
    };
    assert_eq!(
        line(MAX_DEGREE - 1).elevate_degree().unwrap().0.degree(),
        MAX_DEGREE
    );
    assert_eq!(
        line(MAX_DEGREE).elevate_degree().err(),
        Some(NurbsError::InvalidDegree {
            degree: MAX_DEGREE + 1
        })
    );
}

#[test]
fn degree_24_with_a_knot_takes_23_copies_out_and_reports_the_change() {
    // 23 copies of the added knot come out. Measured over six curves: change
    // at most 6.4e-13, bound at most 1.1e-12.
    let mut random = Random(240);
    for _ in 0..4 {
        let c = one_knot_curve(&mut random, MAX_DEGREE - 1);
        let size = size_of(&c);
        let (e, elevation) = c.elevate_degree().unwrap();
        assert_eq!(e.degree(), MAX_DEGREE);
        assert!(elevation.bound <= 1e-9 * size, "bound {}", elevation.bound);
        assert!(change(&c, &e) <= elevation.bound + 16.0 * EPS * size);
    }
}

#[test]
fn degree_1_is_the_other_end_of_the_range() {
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[1.0, 2.0, 3.0], [4.0, 6.0, 8.0]],
        &[1.0, 1.0],
    );
    let (e, _) = c.elevate_degree().unwrap();
    assert_eq!(e.degree(), 2);
    assert_points(
        &e,
        &[[1.0, 2.0, 3.0], [2.5, 4.0, 5.5], [4.0, 6.0, 8.0]],
        4.0 * EPS * 8.0,
    );
}

#[test]
fn knots_at_the_largest_allowed_value_are_kept() {
    let mut random = Random(1);
    for (a, b) in [(0.0, MAX_KNOT), (-MAX_KNOT, MAX_KNOT), (-MAX_KNOT, 0.0)] {
        let mid = (a + b) / 2.0;
        let degree = 3;
        let mut knots = vec![a; degree + 1];
        knots.push(mid);
        knots.extend(vec![b; degree + 1]);
        let n = knots.len() - degree - 1;
        let points: Vec<_> = (0..n)
            .map(|_| [(); 3].map(|()| random.between(-1.0, 1.0)))
            .collect();
        let c = curve(degree, &knots, &points, &vec![1.0; n]);
        let (e, elevation) = c.elevate_degree().unwrap();
        assert_eq!(e.domain().start(), a);
        assert_eq!(e.domain().end(), b);
        assert_eq!(e.knots().multiplicity(mid), 2);
        assert!(change(&c, &e) <= elevation.bound + 16.0 * EPS);
    }
}

#[test]
fn two_knots_an_ulp_apart_end_in_a_correct_curve_or_a_named_refusal() {
    let u = 0.5f64;
    let v = u.next_up();
    let degree = 3;
    let mut random = Random(9);
    let knots = [&[0.0; 4][..], &[u, v][..], &[1.0; 4][..]].concat();
    let n = knots.len() - degree - 1;
    let points: Vec<_> = (0..n)
        .map(|_| [(); 3].map(|()| random.between(-1.0, 1.0)))
        .collect();
    let c = curve(degree, &knots, &points, &vec![1.0; n]);
    match c.elevate_degree() {
        Ok((e, elevation)) => {
            assert_eq!(e.knots().multiplicity(u), 2);
            assert_eq!(e.knots().multiplicity(v), 2);
            assert!(elevation.bound.is_finite());
            assert!(change(&c, &e) <= elevation.bound + 16.0 * EPS * size_of(&c));
        }
        Err(NurbsError::ElevationFailed { .. } | NurbsError::WeightsTooFarApart) => {}
        Err(other) => panic!("unexpected error {other:?}"),
    }
}

// -- Weights of any size ---------------------------------------------------

fn quadratic_with(weights: [f64; 3]) -> NurbsCurve {
    curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]],
        &weights,
    )
}

#[test]
fn weights_far_from_one_are_elevated_without_scaling() {
    for weights in [
        [SUB; 3],
        [f64::MIN_POSITIVE; 3],
        [1e-200, 1e-200, 1e-200],
        [f64::MAX; 3],
        [1.0, 1e-300, 1.0],
        [f64::MAX, 1.0, f64::MAX],
        [SUB, f64::MAX, SUB],
        [1e-160, 1.0, 1e160],
    ] {
        let c = quadratic_with(weights);
        let (e, elevation) = c.elevate_degree().unwrap();
        assert!(
            change(&c, &e) <= elevation.bound + 16.0 * EPS * 2.0,
            "{weights:?}"
        );
        assert!(e.weights().iter().all(|w| *w > 0.0 && w.is_finite()));
        // Elevated weights lie between the old ones; the ends are kept.
        assert_eq!(e.weights()[0], weights[0]);
        assert_eq!(e.weights()[3], weights[2]);
    }
}

#[test]
fn subnormal_weights_that_differ_are_scaled_up_as_knot_insertion_does() {
    // 5/3 of the smallest weight is not a weight: the curve's weights are
    // scaled by 2^52 first, which leaves the curve alone.
    let c = quadratic_with([SUB, 2.0 * SUB, 3.0 * SUB]);
    let (e, elevation) = c.elevate_degree().unwrap();
    assert!(e.weights().iter().all(|w| *w >= f64::MIN_POSITIVE));
    assert!(change(&c, &e) <= elevation.bound + 16.0 * EPS * 2.0);
}

#[test]
fn weights_that_cannot_be_scaled_into_range_are_refused_by_name() {
    // The same, but the largest weight would overflow when scaled.
    let c = quadratic_with([SUB, 2.0 * SUB, f64::MAX]);
    assert_eq!(
        c.elevate_degree().err(),
        Some(NurbsError::WeightsTooFarApart)
    );
}

/// A refusal that was found by search and is kept as a literal: degree 12,
/// ten simple interior knots and weights from 0.625 to 5. Eleven copies of
/// the knot 7.5 have to come out of the degree 13 curve, and only ten do.
#[test]
fn a_curve_whose_added_copies_will_not_all_come_out_is_refused_by_name() {
    let mut knots = vec![0.0; 13];
    knots.extend([
        0.3125, 1.25, 2.1875, 2.625, 3.4375, 4.6875, 5.4375, 5.75, 6.25, 7.5,
    ]);
    knots.extend(vec![8.5; 13]);
    let points = [
        [-0.5, 0.25],
        [-0.75, 0.75],
        [0.75, -0.75],
        [-0.75, -0.25],
        [0.0, -0.5],
        [-0.5, -1.0],
        [-0.75, 0.5],
        [-0.5, 0.25],
        [0.5, 0.75],
        [-0.5, 0.5],
        [0.5, -0.25],
        [0.5, -0.75],
        [0.75, 0.5],
        [0.25, 0.25],
        [0.25, -0.25],
        [-1.0, 0.5],
        [-0.25, 0.75],
        [-1.0, -1.0],
        [0.25, -0.75],
        [0.5, 1.0],
        [1.0, 0.25],
        [-0.5, 1.0],
        [0.0, 0.0],
    ];
    let weights = [
        4.125, 3.375, 2.625, 2.75, 4.875, 4.375, 1.0, 4.375, 3.875, 4.75, 0.5, 2.625, 1.75, 2.75,
        2.625, 4.875, 3.375, 0.625, 2.375, 3.25, 2.875, 5.0, 0.625,
    ];
    let c = curve2(12, &knots, &points, &weights);
    let before = c.clone();
    assert_eq!(
        c.elevate_degree(),
        Err(NurbsError::ElevationFailed {
            knot: 7.5,
            removed: 10,
            needed: 11
        })
    );
    // The curve is only borrowed, so nothing of it can have changed.
    assert_eq!(c, before);
}

// -- The order of the checks, the allowance and the weight threshold -------

#[test]
fn the_degree_is_refused_before_weights_that_would_also_be_refused() {
    // On their own these weights are refused: 5/3 of the smallest weight is
    // subnormal and scaling by 2^52 would overflow the largest (see
    // `weights_that_cannot_be_scaled_into_range_are_refused_by_name`). At
    // degree 25 the degree is named first.
    let degree = MAX_DEGREE;
    let weights_for = |n: usize| {
        let mut w = vec![1.0; n];
        w[..3].copy_from_slice(&[SUB, 2.0 * SUB, f64::MAX]);
        w
    };
    let points = |n: usize| -> Vec<[f64; 3]> { (0..n).map(|i| [i as f64, 0.0, 0.0]).collect() };

    let mut bezier = vec![0.0; degree + 1];
    bezier.extend(vec![1.0; degree + 1]);
    let n = degree + 1;
    let c = curve(degree, &bezier, &points(n), &weights_for(n));
    assert_eq!(
        c.elevate_degree().err(),
        Some(NurbsError::InvalidDegree { degree: 26 })
    );

    let mut one_knot = vec![0.0; degree + 1];
    one_knot.push(1.0);
    one_knot.extend(vec![2.0; degree + 1]);
    let n = degree + 2;
    let c = curve(degree, &one_knot, &points(n), &weights_for(n));
    assert_eq!(
        c.elevate_degree().err(),
        Some(NurbsError::InvalidDegree { degree: 26 })
    );
}

#[test]
fn with_no_knot_to_take_out_the_bound_is_exactly_the_allowance() {
    // Allowance: 32 (p + 1) EPS size, with p the old degree.
    let mut random = Random(25);
    let c = bezier_of_degree(&mut random, MAX_DEGREE - 1);
    let (_, elevation) = c.elevate_degree().unwrap();
    assert_eq!(elevation.bound, 32.0 * 25.0 * (EPS * size_of(&c)));

    // A double knot of a quadratic: the pieces are already Bezier, so no
    // copy comes out. Size 5.
    let c = curve(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0],
        &[
            [0.0, 0.0, 0.0],
            [1.0, 3.0, 0.0],
            [3.0, 3.0, 0.0],
            [4.0, 0.0, 0.0],
            [5.0, 2.0, 0.0],
        ],
        &[1.0; 5],
    );
    let (_, elevation) = c.elevate_degree().unwrap();
    assert_eq!(elevation.bound, 32.0 * 3.0 * (EPS * 5.0));
}

#[test]
fn a_curve_at_the_origin_still_gets_a_bound_above_zero() {
    // Size 0: the allowance falls back to 32 (p + 1) times the smallest
    // subnormal, so the bound is above 0 as documented.
    let c = curve(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[[0.0; 3]; 4],
        &[1.0; 4],
    );
    let (e, elevation) = c.elevate_degree().unwrap();
    assert_eq!(elevation.bound, 32.0 * 4.0 * SUB);
    assert!(elevation.bound > 0.0);
    assert!(coords(&e).iter().flatten().all(|&x| x == 0.0));

    // Coordinates so small that EPS times the size is 0.
    let c = curve(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[[SUB; 3]; 4],
        &[1.0; 4],
    );
    let (_, elevation) = c.elevate_degree().unwrap();
    assert_eq!(elevation.bound, 32.0 * 4.0 * SUB);
}

#[test]
fn a_blended_weight_of_exactly_the_smallest_normal_is_kept() {
    // The middle weight is (w0 + w1) / 2, a tie that rounds to the smallest
    // normal weight. The rule refuses a weight strictly below it (`<`), so
    // this one is kept and nothing is scaled.
    let (lo, hi) = (f64::MIN_POSITIVE, f64::MIN_POSITIVE.next_up());
    let c = curve(
        1,
        &[0.0, 0.0, 1.0, 1.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]],
        &[lo, hi],
    );
    let (e, _) = c.elevate_degree().unwrap();
    assert_eq!(e.weights(), &[lo, lo, hi][..]);
}
