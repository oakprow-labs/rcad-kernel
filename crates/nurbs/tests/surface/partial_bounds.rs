//! `derivative_bounds`: numbers at least as large as the length of every partial
//! derivative up to order 4 in each parameter, from the control net alone.
//!
//! The oracles share nothing with the code under test:
//!
//! - nets worked by hand, and surfaces whose partials are known;
//! - the bound's formula worked in exact fractions (Python `fractions`, with the
//!   norms at 60 digits);
//! - dense sampling through the `Surface` trait, at every break from each side.
//!
//! A comparison with a sampled value allows a relative slack of 1e-12, as the
//! bounds hold to rounding.

use super::fixtures::*;
use geometry::{Point3, Side, Surface};
use rcad_nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use std::f64::consts::FRAC_PI_2;

const SLACK: f64 = 1e-12;

/// `[i][j]` is for the partial taken `i` times in `u` and `j` times in `v`, and
/// `[0][0]` for the distance from the origin.
type Lengths = [[f64; 5]; 5];

/// Every index of a [`Lengths`].
fn entries() -> impl Iterator<Item = (usize, usize)> {
    (0..25).map(|n| (n / 5, n % 5))
}

// ---- helpers ----

struct Rng(u64);

impl Rng {
    /// splitmix64, so the tests are deterministic and need no crate.
    fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        (z >> 11) as f64 / (1u64 << 53) as f64
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}

fn with_points(s: &NurbsSurface, f: impl Fn(Point3) -> [f64; 3]) -> NurbsSurface {
    let points = s.control_points().iter().map(|&p| {
        let [x, y, z] = f(p);
        Point3::new(x, y, z)
    });
    let (u, v) = (s.u_knots().clone(), s.v_knots().clone());
    NurbsSurface::new(u, v, points.collect(), s.weights().to_vec()).unwrap()
}

fn moved(s: &NurbsSurface, by: [f64; 3]) -> NurbsSurface {
    with_points(s, |p| [p.x + by[0], p.y + by[1], p.z + by[2]])
}

fn scaled(s: &NurbsSurface, by: f64) -> NurbsSurface {
    with_points(s, |p| [p.x * by, p.y * by, p.z * by])
}

/// The same surface with `u` and `v` exchanged.
fn swapped(s: &NurbsSurface) -> NurbsSurface {
    let nv = s.v_knots().control_point_count();
    let order = || (0..nv).flat_map(|j| (j..s.weights().len()).step_by(nv));
    NurbsSurface::new(
        s.v_knots().clone(),
        s.u_knots().clone(),
        order().map(|at| s.control_points()[at]).collect(),
        order().map(|at| s.weights()[at]).collect(),
    )
    .unwrap()
}

/// Entry by entry to a relative `slack`, where an expected 0 has to be 0.
fn assert_near(bounds: Lengths, expected: Lengths, slack: f64, what: &str) {
    for (i, j) in entries() {
        let (bound, want) = (bounds[i][j], expected[i][j]);
        assert!(
            (bound - want).abs() <= slack * want,
            "{what}: ({i}, {j}): {bound} and {want}"
        );
    }
}

/// The parameters at which to sample one direction, each with the side to take
/// it from: `n + 1` even ones, and every break from both sides.
fn places(knots: &KnotVector, breaks: Vec<f64>, n: u32) -> Vec<(f64, Side)> {
    let ends = (knots.domain().start(), knots.domain().end());
    let mut places: Vec<_> = (0..n).map(|i| (grid(ends, i, n), Side::After)).collect();
    places.push((ends.1, Side::Before));
    places.extend(breaks.iter().map(|&t| (t, Side::Before)));
    places.extend(breaks.iter().map(|&t| (t, Side::After)));
    places
}

fn lengths(s: &NurbsSurface, (u, us): (f64, Side), (v, vs): (f64, Side)) -> Lengths {
    let d = s.derivatives_from(u, v, 8, us, vs).unwrap();
    let mut lengths = [[0.0; 5]; 5];
    for (i, j) in entries() {
        lengths[i][j] = match (i, j) {
            (0, 0) => (d.point() - Point3::new(0.0, 0.0, 0.0)).length(),
            _ => d.get(i, j).unwrap().length(),
        };
    }
    lengths
}

/// Fails if a partial on an even grid of `n + 1` by `n + 1`, or at a break from
/// any side, is longer than its bound.
fn check(s: &NurbsSurface, n: u32, what: &str) {
    let bounds = s.derivative_bounds().unwrap();
    for u in places(s.u_knots(), s.u_breaks(), n) {
        for v in places(s.v_knots(), s.v_breaks(), n) {
            let lengths = lengths(s, u, v);
            for (i, j) in entries() {
                assert!(
                    lengths[i][j] <= bounds[i][j] * (1.0 + SLACK),
                    "{what}: ({i}, {j}) at {u:?}, {v:?}: {} over the bound {}",
                    lengths[i][j],
                    bounds[i][j]
                );
            }
        }
    }
}

// ---- the shapes used ----

fn polynomial_net() -> NurbsSurface {
    net_with_weights(vec![1.0; 24])
}

fn octant() -> NurbsSurface {
    let unit = (0.0, 1.0);
    arcs(1.0, (FRAC_PI_2, FRAC_PI_2), unit, unit)
}

/// Quadratic with a C0 break at `u = 1`, and cubic with one at `v = 2` and a
/// simple knot at 3, so that control points that belong to no span turn up in
/// both directions.
fn creased(weight: impl Fn(usize) -> f64) -> NurbsSurface {
    let u = knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 3.0, 3.0, 3.0]);
    let v = [0.0, 0.0, 0.0, 0.0, 2.0, 2.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0];
    let point = |n: usize| {
        let (i, j) = (n / 8, n % 8);
        let z = ((3 * i * i + 5 * j + i * j) % 7) as f64;
        Point3::new(2.0 * i as f64, 1.5 * j as f64, z)
    };
    let points = (0..40).map(point).collect();
    NurbsSurface::new(u, knots(3, &v), points, (0..40).map(weight).collect()).unwrap()
}

fn creased_rational() -> NurbsSurface {
    creased(|n| [1.0, 0.7, 2.0, 0.4, 1.5, 3.0, 0.9][n * n % 7])
}

fn shapes() -> [(&'static str, NurbsSurface); 7] {
    [
        ("net", net(1.0, 1.0)),
        ("polynomial net", polynomial_net()),
        ("octant", octant()),
        ("reciprocal", reciprocal()),
        ("saddle", saddle(3, 2)),
        ("creased", creased(|_| 1.0)),
        ("creased rational", creased_rational()),
    ]
}

// ---- exact values ----

/// The net is `g_j F_i`, so the control points of the partial `(i, j)` are the
/// products of those of `F^(i)` and `g^(j)`, and the longest is the product of
/// the longest. By hand, one Bezier span each:
///
/// - `F = (0,0,0), (1,3,3), (3,2,1), (3,0,3), (1,0,2)`, of degree 4: the longest
///   control points are `(1,3,3)`, `4 (1,3,3)`, `12 (1,-4,-5)`, `24 (-3,3,9)` and
///   `24 (3,0,-16)`, of squared lengths 19, 304, 6048, 57024 and 152640;
/// - `g = 1, -1, 2, 0, 1, 3`, of degree 5: the largest are 3, `5 * 3`, `20 * 5`,
///   `60 * -10` and `120 * 18`.
#[test]
fn a_polynomial_patch_has_its_longest_derivative_control_points() {
    let f = [
        [0.0, 0.0, 0.0],
        [1.0, 3.0, 3.0],
        [3.0, 2.0, 1.0],
        [3.0, 0.0, 3.0],
        [1.0, 0.0, 2.0],
    ];
    let g = [1.0, -1.0, 2.0, 0.0, 1.0, 3.0];
    let points = f
        .iter()
        .flat_map(|&[x, y, z]| g.iter().map(move |&g| Point3::new(g * x, g * y, g * z)));
    let unit = (0.0, 1.0);
    let s = NurbsSurface::new(
        piece(4, unit),
        piece(5, unit),
        points.collect(),
        vec![1.0; 30],
    );

    let in_u = [19.0_f64, 304.0, 6048.0, 57024.0, 152640.0].map(f64::sqrt);
    let in_v = [3.0, 15.0, 100.0, 600.0, 2160.0];
    let expected = in_u.map(|x| in_v.map(|y| x * y));
    let bounds = s.unwrap().derivative_bounds().unwrap();
    assert_near(bounds, expected, SLACK, "patch");
}

/// `(u, v, u v)` over `[0, 2]` by `[0, 1.5]`, with a break in each parameter:
/// `S_u = (1, 0, v)`, `S_v = (0, 1, u)` and `S_uv = (0, 0, 1)`, and the other
/// partials are 0. The control points are rounded, and each difference can
/// double that and multiplies it by the degree over a span: 0.5 is the shortest
/// in `u`, and 0.25 in `v`.
#[test]
fn a_saddle_has_its_largest_partials() {
    for (p, q) in [(1, 1), (1, 4), (5, 2), (3, 3), (4, 5)] {
        let bounds = saddle(p, q).derivative_bounds().unwrap();
        for (i, j) in entries() {
            let want = match (i, j) {
                (0, 0) => 15.25_f64.sqrt(),
                (1, 0) => 3.25_f64.sqrt(),
                (0, 1) => 5.0_f64.sqrt(),
                (1, 1) => 1.0,
                _ => 0.0,
            };
            let steps = ((4 * p) as f64).powi(i as i32) * ((8 * q) as f64).powi(j as i32);
            let allowed = 4.0 * f64::EPSILON * steps;
            let off = (bounds[i][j] - want).abs();
            assert!(
                off <= allowed,
                "degrees {p}, {q}: ({i}, {j}): {off:e} over {allowed:e}"
            );
        }
    }
}

/// `12 (1, u, v) / (1 + u + v)`: every bound depends only on `i + j`, and the
/// largest partials are at the corner `(0, 0)`.
#[rustfmt::skip]
const RECIPROCAL: Lengths = [
    [12.0, 18.240625540836156, 36.48125108167231, 109.44375324501694, 437.77501298006774],
    [18.240625540836156, 36.48125108167231, 109.44375324501694, 437.77501298006774, 2188.8750649003387],
    [36.48125108167231, 109.44375324501694, 437.77501298006774, 2188.8750649003387, 13133.250389402034],
    [109.44375324501694, 437.77501298006774, 2188.8750649003387, 13133.250389402034, 91932.75272581424],
    [437.77501298006774, 2188.8750649003387, 13133.250389402034, 91932.75272581424, 735462.0218065139],
];

#[rustfmt::skip]
const NET: Lengths = [
    [14.031215200402281, 227.46117913970807, 9149.528649938035, 551548.0086929094, 44333124.22424475],
    [244.2812408132007, 10073.824047839595, 613492.0170010178, 49557931.46965313, 4994126680.223355],
    [10178.11573773315, 642182.6695183557, 52909152.79218131, 5396625020.984018, 657259125224.8563],
    [631194.418738454, 53841284.960856766, 5611749092.277904, 693503950729.6555, 99289838134535.72],
    [52205310.55751934, 5611502668.272833, 708232727643.5684, 102949978431620.23, 1.6963551296994594e+16],
];

#[rustfmt::skip]
const POLYNOMIAL_NET: Lengths = [
    [14.031215200402281, 18.466185312619388, 34.23813663153998, 0.0, 0.0],
    [15.305227865013967, 72.0, 144.1700384962146, 0.0, 0.0],
    [56.07930891950158, 288.0, 576.6801539848584, 0.0, 0.0],
    [105.71426664759827, 641.9328836883914, 1293.539502467723, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0],
];

#[test]
fn the_bounds_are_the_formula_worked_in_fractions() {
    for (name, s, expected) in [
        ("reciprocal", reciprocal(), RECIPROCAL),
        ("net", net(1.0, 1.0), NET),
        ("polynomial net", polynomial_net(), POLYNOMIAL_NET),
    ] {
        assert_near(s.derivative_bounds().unwrap(), expected, SLACK, name);
    }
}

/// A surface that is one curve, repeated across the other parameter, has the
/// bounds of that curve and no other partial, to the bit.
#[test]
fn a_surface_that_is_a_curve_has_the_bounds_of_the_curve() {
    let points: Vec<Point3> = [[0.0, 0.0, 0.0], [1.0, 2.0, 0.0], [3.0, 3.0, 1.0]]
        .iter()
        .chain(&[[5.0, 1.0, 2.0], [6.0, 0.0, 0.0]])
        .map(|&[x, y, z]| Point3::new(x, y, z))
        .collect();
    let weights = vec![1.0, 2.0, 0.5, 3.0, 1.0];
    let along = knots(3, &[0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]);
    let curve = NurbsCurve::new(along.clone(), points.clone(), weights.clone()).unwrap();
    let across = knots(2, &[0.0, 0.0, 0.0, 1.0, 3.0, 3.0, 3.0]);
    let s = NurbsSurface::new(across, along, points.repeat(4), weights.repeat(4)).unwrap();

    let expected = curve.derivative_bounds().unwrap();
    let in_v = s.derivative_bounds().unwrap();
    assert_eq!(in_v, [expected, [0.0; 5], [0.0; 5], [0.0; 5], [0.0; 5]]);
    let in_u = swapped(&s).derivative_bounds().unwrap();
    assert_eq!(in_u, expected.map(|b| [b, 0.0, 0.0, 0.0, 0.0]));
}

// ---- dense sampling ----

#[test]
fn no_sampled_partial_is_over_the_bound() {
    for (name, s) in shapes() {
        check(&s, 60, name);
    }
}

#[test]
fn the_bounds_cover_every_side_of_a_c0_knot() {
    for (name, s) in [
        ("creased", creased(|_| 1.0)),
        ("creased rational", creased_rational()),
    ] {
        // Without a jump there would be nothing to cover.
        for (first, second, partial) in [
            ((1.0, 0.7), (Side::Before, Side::After), (1, 0)),
            ((0.7, 2.0), (Side::After, Side::Before), (0, 1)),
        ] {
            let at = |us, vs| {
                let d = s.derivatives_from(first.0, first.1, 1, us, vs).unwrap();
                d.get(partial.0, partial.1).unwrap()
            };
            let jump = (at(second.0, second.1) - at(Side::After, Side::After)).length();
            assert!(jump > 0.1, "{name}: a jump of {jump}");
        }
        // Only the breaks and the ends.
        check(&s, 1, name);
    }
}

#[test]
fn the_bounds_hold_for_random_surfaces_of_degree_one_to_five() {
    let mut rng = Rng(11);
    // Up to 2 interior knots, each repeated 1 to `degree` times.
    let random_knots = |rng: &mut Rng, degree: usize| {
        let mut knots = vec![0.0; degree + 1];
        let mut at = 0.0;
        for _ in 0..(rng.next() * 3.0) as usize {
            at += rng.range(0.2, 1.5);
            let repeats = 1 + (rng.next() * degree as f64) as usize;
            knots.extend(vec![at; repeats]);
        }
        knots.extend(vec![at + rng.range(0.2, 1.5); degree + 1]);
        KnotVector::new(degree, knots).unwrap()
    };
    for case in 0..50 {
        let (p, q) = (1 + case % 5, 1 + case / 5 % 5);
        let (u, v) = (random_knots(&mut rng, p), random_knots(&mut rng, q));
        let n = u.control_point_count() * v.control_point_count();
        let points = (0..n)
            .map(|_| {
                let [x, y, z] = std::array::from_fn(|_| rng.range(-9.0, 9.0));
                Point3::new(x, y, z)
            })
            .collect();
        let rational = case < 25;
        let weights = (0..n)
            .map(|_| if rational { rng.range(0.2, 3.0) } else { 1.0 })
            .collect();
        let s = NurbsSurface::new(u, v, points, weights).unwrap();
        check(&s, 12, &format!("case {case}, degrees {p} and {q}"));
    }
}

// ---- invariances ----

/// The order of the net and which knots belong to which index: `net` is 6 by 4
/// and of degrees 3 and 2.
#[test]
fn exchanging_u_and_v_exchanges_the_indices() {
    for (name, s) in shapes() {
        let bounds = s.derivative_bounds().unwrap();
        let other = swapped(&s).derivative_bounds().unwrap();
        for (i, j) in entries() {
            let (a, b) = (bounds[i][j], other[j][i]);
            // The saddle's partials that are 0 are so to rounding only.
            assert!(
                (a - b).abs() <= SLACK * a + 1e-9 * bounds[0][0],
                "{name}: ({i}, {j}): {a} and {b}"
            );
        }
    }
}

/// Every partial taken once in `u` is divided by `a` when the `u` knots are
/// multiplied by it, and once more for each order.
#[test]
fn stretching_a_parameter_divides_its_partials() {
    for (a, b) in [(4.0, 1.0), (1.0, 0.125), (0.5, 1024.0)] {
        let (u, v, points, weights) = net_parts(1.0, 1.0);
        let by = |k: &KnotVector, f: f64| {
            let stretched: Vec<f64> = k.as_slice().iter().map(|t| t * f).collect();
            knots(k.degree(), &stretched)
        };
        let s = NurbsSurface::new(by(&u, a), by(&v, b), points, weights).unwrap();
        let mut expected = NET;
        for (i, j) in entries() {
            expected[i][j] /= f64::powi(a, i as i32) * f64::powi(b, j as i32);
        }
        let what = format!("u by {a}, v by {b}");
        assert_near(s.derivative_bounds().unwrap(), expected, SLACK, &what);
    }
}

/// The shift is by powers of two and the points of `net` are eighths, so the
/// moved points are exact.
#[test]
fn moving_a_surface_leaves_its_partial_bounds_alone() {
    let by = [1_048_576.0, -262_144.0, 524_288.0];
    for s in [net(1.0, 1.0), polynomial_net(), reciprocal()] {
        let here = s.derivative_bounds().unwrap();
        let mut there = moved(&s, by).derivative_bounds().unwrap();
        // Entry (0, 0) is a distance from the origin, which does change.
        assert!(there[0][0] > 1.0e6);
        there[0][0] = here[0][0];
        assert_eq!(here, there);
    }
}

/// A bound taken from the absolute coordinates would lose the digits of the
/// small differences.
#[test]
fn a_small_surface_far_from_the_origin_keeps_its_bounds() {
    let shift = [1_048_576.0; 3];
    // With uneven weights the bounds depend a little on the point the net is
    // taken relative to, and that is rounded to 2^-33 out there, 1e-7 of the
    // surface's size.
    for (s, slack) in [(polynomial_net(), 0.0), (net(1.0, 1.0), 1e-5)] {
        let far = moved(&scaled(&s, 1e-3), shift);
        // The move rounds the points, so compare with the surface as it was
        // stored, moved back exactly.
        let near = moved(&far, shift.map(|x| -x));
        let mut far = far.derivative_bounds().unwrap();
        let near = near.derivative_bounds().unwrap();
        far[0][0] = near[0][0];
        assert_near(far, near, slack, "far");
    }
}

#[test]
fn scaling_the_points_scales_every_entry() {
    for by in [2.5_f64, -3.0, 1e-3, 1e6] {
        for (s, expected) in [
            (net(1.0, 1.0), NET),
            (polynomial_net(), POLYNOMIAL_NET),
            (reciprocal(), RECIPROCAL),
        ] {
            let expected = expected.map(|row| row.map(|b| b * by.abs()));
            let bounds = scaled(&s, by).derivative_bounds().unwrap();
            assert_near(bounds, expected, SLACK, &format!("by {by:e}"));
        }
    }
}

#[test]
fn the_bounds_hold_from_a_thousandth_of_a_millimetre_to_a_kilometre() {
    for by in [1e-3, 1.0, 1e6] {
        for (name, s) in shapes() {
            check(&scaled(&s, by), 8, &format!("{name} by {by:e}"));
        }
    }
}
