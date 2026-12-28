//! Part b of P4-10: the measurement behind Decision D1.
//!
//! How far does moving one interior knot by the merge limit move the curve?
//! Setup, from `oracle/knot_limit.py` (exact rationals): degree p, three
//! interior knots at `c + L/4`, `c + L/2`, `c + 3L/4`, a dyadic control polygon
//! (so `f64` holds it exactly), and a second curve with the middle knot moved
//! up by exactly `L * 2^-44`. The change over 1001 samples is
//! `size * 2^-44 * g(p)` with `g` independent of `L` and of `size`.
//!
//! Oracle `g(p)` (the script's output at limit 2^-44, identical to the 2^-40
//! run to the printed digits, as the change is linear in the shift):
//!
//! | p | smooth | jagged |
//! |---|--------|--------|
//! | 1 | 0.282982 | 5.34046 |
//! | 2 | 0.138318 | 2.68095 |
//! | 3 | 0.10502 | 1.2034 |
//! | 4 | 0.10297 | 1.52864 |
//! | 5 | 0.104908 | 1.15277 |
//! | 8 | 0.119922 | 1.06059 |
//!
//! At size 2^20 mm and `L = 1` the worst is 5.34046 * 2^20 * 2^-44 = 3.18e-7 mm,
//! under a tenth of the default linear tolerance (1e-6 mm): that is the
//! acceptance. The tests assert the bound, assert that the library's evaluation
//! agrees with the oracle `g`, and print `g(p)` (run with `--nocapture`).

use crate::common;

use common::*;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{CompatibleCurve, KNOT_MERGE_FRACTION, make_compatible};

const INTERIOR: usize = 3;
const DEGREES: [usize; 6] = [1, 2, 3, 4, 5, 8];
const SIZE: f64 = 1048576.0; // 2^20 mm
const BUDGET: f64 = 1e-6; // a tenth of the default linear tolerance, 1e-5

/// Oracle g(p), smooth fixture: the largest change over 1001 samples divided
/// by `size * 2^-44`.
const G_SMOOTH: [(usize, f64); 6] = [
    (1, 0.282982),
    (2, 0.138318),
    (3, 0.10502),
    (4, 0.10297),
    (5, 0.104908),
    (8, 0.119922),
];

/// Oracle g(p), jagged fixture.
const G_JAGGED: [(usize, f64); 6] = [
    (1, 5.34046),
    (2, 2.68095),
    (3, 1.2034),
    (4, 1.52864),
    (5, 1.15277),
    (8, 1.06059),
];

fn smooth_points(count: usize, size: f64) -> Vec<geometry::Point3> {
    (0..count)
        .map(|i| {
            let t = i as f64 / 16.0;
            p(
                size * t,
                size * t * t,
                size * (t - 0.5) * (t - 0.5) * (t - 0.5),
            )
        })
        .collect()
}

fn jagged_points(count: usize, size: f64) -> Vec<geometry::Point3> {
    // a_i = ((7 i) mod 16 - 8) / 8, b_i = ((5 i) mod 16 - 8) / 8,
    // c_i = ((3 i) mod 16 - 8) / 8: neighbours up to a whole `size` apart.
    let a = |m: usize, i: usize| ((m * i) % 16) as f64 / 8.0 - 1.0;
    (0..count)
        .map(|i| p(size * a(7, i), size * a(5, i), size * a(3, i)))
        .collect()
}

type Fixture = fn(usize, f64) -> Vec<geometry::Point3>;

/// Three interior knots at `c + L/4`, `c + L/2 + moved`, `c + 3L/4`.
fn with_middle_knot_moved(
    degree: usize,
    c: f64,
    length: f64,
    points: Vec<geometry::Point3>,
    moved: f64,
) -> NurbsCurve {
    let mut knots = vec![c; degree + 1];
    knots.extend([
        c + length / 4.0,
        c + length / 2.0 + moved,
        c + 3.0 * length / 4.0,
    ]);
    knots.extend(vec![c + length; degree + 1]);
    let count = points.len();
    NurbsCurve::new(
        KnotVector::new(degree, knots).unwrap(),
        points,
        vec![1.0; count],
    )
    .unwrap()
}

/// The largest distance between two curves over 1001 evenly spaced parameters.
fn largest_change(a: &NurbsCurve, b: &NurbsCurve) -> f64 {
    let domain = a.domain();
    spaced(domain.start(), domain.end(), 1000)
        .into_iter()
        .map(|u| (a.point_at(u).unwrap() - b.point_at(u).unwrap()).length())
        .fold(0.0, f64::max)
}

/// The change of moving the middle knot by exactly `length * 2^-44`.
fn change_by_limit(degree: usize, length: f64, size: f64, fixture: Fixture) -> f64 {
    let points = fixture(degree + 1 + INTERIOR, size);
    let shift = length * KNOT_MERGE_FRACTION;
    let base = with_middle_knot_moved(degree, 0.0, length, points.clone(), 0.0);
    let moved = with_middle_knot_moved(degree, 0.0, length, points, shift);
    largest_change(&base, &moved)
}

/// Rounding allowance of evaluating a point near `size`: 32 ulps of the model.
fn rounding(size: f64) -> f64 {
    32.0 * EPS * size
}

#[test]
fn the_limit_used_is_two_to_the_minus_forty_four() {
    assert_eq!(KNOT_MERGE_FRACTION, 2f64.powi(-44));
}

#[test]
fn the_largest_change_over_1001_samples_is_under_a_tenth_of_the_tolerance_at_2_to_the_20_mm() {
    // Both fixtures, every degree, L = 1 and L = 2^-20, the middle knot moved by
    // exactly L * 2^-44. Strict `<`: at 1e-6 it would already be too much.
    let mut worst = (0.0f64, "", 0usize);
    for (name, fixture) in [
        ("smooth", smooth_points as Fixture),
        ("jagged", jagged_points),
    ] {
        for degree in DEGREES {
            for length in [1.0, 2f64.powi(-20)] {
                let change = change_by_limit(degree, length, SIZE, fixture);
                let g = change / (SIZE * KNOT_MERGE_FRACTION);
                eprintln!(
                    "knot_limit: {name} p={degree} L={length:e}: g = {g:.6}, change {change:e} mm"
                );
                assert!(
                    change < BUDGET,
                    "{name} p={degree} L={length:e}: {change:e} mm is not under {BUDGET:e}"
                );
                if change > worst.0 {
                    worst = (change, name, degree);
                }
            }
        }
    }
    eprintln!(
        "knot_limit: worst at 2^20 mm: {:e} mm ({} p={})",
        worst.0, worst.1, worst.2
    );
    // The oracle's worst, jagged p = 1: 5.34046 * 2^-24 = 3.18e-7 mm.
    assert_eq!(worst.1, "jagged");
    assert_eq!(worst.2, 1);
}

#[test]
fn the_measured_change_agrees_with_the_exact_rational_oracle() {
    // g is independent of L and of size, so every combination must give g(p),
    // within 2 percent plus the rounding of evaluating the polygon.
    for (name, fixture, table) in [
        ("smooth", smooth_points as Fixture, G_SMOOTH),
        ("jagged", jagged_points as Fixture, G_JAGGED),
    ] {
        for (degree, g) in table {
            for length in [1.0, 2f64.powi(-20)] {
                for size in [1.0, 1024.0, SIZE] {
                    let change = change_by_limit(degree, length, size, fixture);
                    let want = size * KNOT_MERGE_FRACTION * g;
                    let allowed = 0.02 * want + rounding(size);
                    assert!(
                        (change - want).abs() <= allowed,
                        "{name} p={degree} L={length:e} size={size}: {change:e} vs {want:e}"
                    );
                }
            }
        }
    }
}

#[test]
fn the_change_scales_with_the_shift() {
    // Linear in the shift: half the limit gives half the change (smooth, p = 3).
    let points = smooth_points(3 + 1 + INTERIOR, SIZE);
    let base = with_middle_knot_moved(3, 0.0, 1.0, points.clone(), 0.0);
    let full = largest_change(
        &base,
        &with_middle_knot_moved(3, 0.0, 1.0, points.clone(), KNOT_MERGE_FRACTION),
    );
    let half = largest_change(
        &base,
        &with_middle_knot_moved(3, 0.0, 1.0, points, KNOT_MERGE_FRACTION / 2.0),
    );
    assert!(
        (half - full / 2.0).abs() <= 0.02 * full + rounding(SIZE),
        "{half:e} vs {full:e}"
    );
}

/// A pair: the first curve with its middle knot at `s`, the second with it one
/// ulp under the limit above `s`; they merge, and the second moves.
fn merge_pair(degree: usize, size: f64, fixture: Fixture) -> (NurbsCurve, Vec<CompatibleCurve>) {
    let (c, length) = (0.0, 1.0);
    let s = c + length / 2.0;
    let k = next_down(s + length * KNOT_MERGE_FRACTION);
    let points = fixture(degree + 1 + INTERIOR, size);
    let a = with_middle_knot_moved(degree, c, length, points.clone(), 0.0);
    let b = with_middle_knot_moved(degree, c, length, points, k - s);
    let out = make_compatible(&[a, b.clone()], tolerance()).unwrap();
    assert_eq!(out[1].knot_shift, k - s, "p {degree} size {size}");
    (b, out)
}

/// The largest distance between the input's point at `u` and the output's point
/// at `map.apply(u)` over 1001 evenly spaced `u`.
fn shape_gap(input: &NurbsCurve, out: &CompatibleCurve) -> f64 {
    let domain = input.domain();
    spaced(domain.start(), domain.end(), 1000)
        .into_iter()
        .map(|u| {
            let before = input.point_at(u).unwrap();
            let after = out.curve.point_at(out.map.apply(u)).unwrap();
            (before - after).length()
        })
        .fold(0.0, f64::max)
}

#[test]
fn make_compatible_with_a_merge_changes_the_curve_by_no_more_than_the_measured_amount() {
    // The knot moved is one ulp under the limit, so the change is at most the
    // measured one (g times size times limit), plus rounding; and at 2^20 mm it
    // is under 1e-6 mm for both fixtures.
    for (fixture, table) in [
        (smooth_points as Fixture, G_SMOOTH),
        (jagged_points as Fixture, G_JAGGED),
    ] {
        for (degree, g) in table {
            for size in [1e-3, 1.0, 1024.0, SIZE] {
                let (b, out) = merge_pair(degree, size, fixture);
                let gap = shape_gap(&b, &out[1]);
                let allowed = 1.02 * size * KNOT_MERGE_FRACTION * g + rounding(size);
                assert!(
                    gap <= allowed,
                    "p {degree} size {size}: {gap:e} > {allowed:e}"
                );
                if size == SIZE {
                    assert!(gap < BUDGET, "p {degree}: {gap:e} mm");
                }
            }
        }
    }
}

#[test]
fn the_curve_that_did_not_move_is_unchanged_by_a_merge() {
    let (_, out) = merge_pair(3, SIZE, jagged_points);
    assert_eq!(out[0].knot_shift, 0.0);
    assert_eq!(out[0].bound, 0.0);
}
