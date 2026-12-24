//! Seeded polygons in (u, v) on flat surfaces of degree 1 and 2 with `u` and
//! `v` breaks, against the area as an exact fraction. Written before the code.
//!
//! The exact area shares nothing with the measure: the polygon is cut into the
//! cells between the breaks, and the polynomial `x'(u) y'(v)` is summed over
//! the triangles of each. Corners and breaks are on one grid of sixteenths, so
//! sides cross breaks at the ends of steps and between them, run along them,
//! and pass through the crossings of two.

use crate::area_u_breaks::{HEIGHT, Pieces, assert_measures, flat, polygon, sheet};
use std::cmp::Ordering;
use std::ops::{Add, Div, Mul, Sub};
use test_bodies::placements::Rng;

/// The greatest common divisor.
fn shared(a: i128, b: i128) -> i128 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

/// A fraction in lowest terms with a positive denominator.
#[derive(Clone, Copy, PartialEq)]
pub struct Fraction(i128, i128);

impl Fraction {
    pub const ZERO: Self = Self(0, 1);

    fn new(over: i128, under: i128) -> Self {
        let by = shared(over, under) * under.signum();
        Self(over / by, under / by)
    }

    /// `x`, which is a whole number of 2^-20.
    pub fn of(x: f64) -> Self {
        let whole = x * f64::from(1 << 20);
        assert_eq!(whole.fract(), 0.0);
        Self::new(whole as i128, 1 << 20)
    }

    pub fn value(self) -> f64 {
        self.0 as f64 / self.1 as f64
    }
}

impl Add for Fraction {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        let by = shared(self.1, b.1);
        let (own, other) = (self.1 / by, b.1 / by);
        Self::new(self.0 * other + b.0 * own, own * b.1)
    }
}

impl Sub for Fraction {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        self + Self(-b.0, b.1)
    }
}

impl Mul for Fraction {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self::new(self.0 * b.0, self.1 * b.1)
    }
}

impl Div for Fraction {
    type Output = Self;
    fn div(self, b: Self) -> Self {
        Self::new(self.0 * b.1, self.1 * b.0)
    }
}

impl PartialOrd for Fraction {
    fn partial_cmp(&self, b: &Self) -> Option<Ordering> {
        (self.0 * b.1).partial_cmp(&(b.0 * self.1))
    }
}

type Corner = [Fraction; 2];

/// The part of the polygon where `keeps * (coordinate - level) >= 0`, with
/// `keeps` 1 or -1. The parts of a polygon that crosses itself keep their
/// signs.
fn cut(polygon: &[Corner], axis: usize, level: Fraction, keeps: Fraction) -> Vec<Corner> {
    let off = |p: &Corner| keeps * (p[axis] - level);
    let mut kept = Vec::new();
    for (i, b) in polygon.iter().enumerate() {
        let a = &polygon[(i + polygon.len() - 1) % polygon.len()];
        let (fa, fb) = (off(a), off(b));
        if (fa >= Fraction::ZERO) != (fb >= Fraction::ZERO) {
            let t = fa / (fa - fb);
            kept.push([0, 1].map(|k| a[k] + t * (b[k] - a[k])));
        }
        if fb >= Fraction::ZERO {
            kept.push(*b);
        }
    }
    kept
}

/// One piece of a function of one parameter: where it lies, and its derivative
/// at the ends, which is linear between them.
pub struct Piece {
    pub ends: [Fraction; 2],
    pub slopes: [Fraction; 2],
}

impl Piece {
    fn slope(&self, at: Fraction) -> Fraction {
        let along = (at - self.ends[0]) / (self.ends[1] - self.ends[0]);
        self.slopes[0] + along * (self.slopes[1] - self.slopes[0])
    }
}

pub fn exact_pieces(p: &Pieces) -> Vec<Piece> {
    let ends = [&[0.0], &p.breaks[..], &[1.0]].concat();
    let degree = Fraction::of(p.degree as f64);
    let piece = |(i, ends): (usize, &[f64])| {
        let ends = [ends[0], ends[1]].map(Fraction::of);
        let step = |j: usize| {
            let [a, b] = [j, j + 1].map(|k| Fraction::of(p.values[p.degree * i + k]));
            degree * (b - a) / (ends[1] - ends[0])
        };
        Piece {
            slopes: [step(0), step(p.degree - 1)],
            ends,
        }
    };
    ends.windows(2).enumerate().map(piece).collect()
}

/// The integral of `x'(u) y'(v)` over the polygon.
fn exact_area(x: &Pieces, y: &Pieces, polygon: &[[f64; 2]]) -> f64 {
    let whole: Vec<Corner> = polygon.iter().map(|p| p.map(Fraction::of)).collect();
    let one = Fraction::of(1.0);
    let half = Fraction::of(0.5);
    let mut total = Fraction::ZERO;
    for u in &exact_pieces(x) {
        for v in &exact_pieces(y) {
            let mut cell = whole.clone();
            for (axis, piece) in [(0, u), (1, v)] {
                cell = cut(&cell, axis, piece.ends[0], one);
                cell = cut(&cell, axis, piece.ends[1], Fraction::ZERO - one);
            }
            for pair in cell.windows(2) {
                let corners = [cell[0], pair[0], pair[1]];
                let [a, b, c] = corners;
                let twice = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
                // Exact for degree 2: a third of the area at each midpoint.
                for (p, q) in [(a, b), (b, c), (c, a)] {
                    let [s, t] = [0, 1].map(|k| (p[k] + q[k]) * half);
                    total = total + twice * u.slope(s) * v.slope(t) / Fraction::of(6.0);
                }
            }
        }
    }
    total.value()
}

/// Rises from 0, with at most `most` breaks on the grid. One control value in
/// four is a long way above the one before.
pub fn rising(rng: &mut Rng, degree: usize, most: u64) -> Pieces {
    let count = rng.below(most + 1);
    let mut breaks: Vec<f64> = (0..count)
        .map(|_| (1 + rng.below(15)) as f64 / 16.0)
        .collect();
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    let mut values = vec![0.0];
    for _ in 0..degree * (breaks.len() + 1) {
        let far = if rng.below(4) == 0 { 64 } else { 4 };
        values.push(values[values.len() - 1] + (1 + rng.below(far)) as f64 / 64.0);
    }
    Pieces {
        degree,
        breaks,
        values,
    }
}

fn corners(rng: &mut Rng) -> Vec<[f64; 2]> {
    let count = 3 + rng.below(4) as usize;
    let mut corners: Vec<[f64; 2]> = Vec::new();
    while corners.len() < count {
        let next = [0; 2].map(|_| rng.below(17) as f64 / 16.0);
        if corners.last() != Some(&next) && corners.first() != Some(&next) {
            corners.push(next);
        }
    }
    corners
}

#[test]
fn the_exact_area_of_known_shapes_is_right() {
    let steep = Pieces {
        degree: 1,
        breaks: vec![0.5, 0.75],
        values: vec![0.0, 0.25, 0.75, 1.0],
    };
    // x = u (2 - u) up to 1 / 2 and then x = 3 / 4 + (u - 1 / 2).
    let curved = Pieces {
        degree: 2,
        breaks: vec![0.5],
        values: vec![0.0, 0.5, 0.75, 1.0, 1.25],
    };
    let plain = Pieces {
        degree: 1,
        breaks: vec![],
        values: vec![0.0, 1.0],
    };
    let square = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let triangle = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
    assert_eq!(exact_area(&steep, &plain, &square), 1.0);
    assert_eq!(exact_area(&curved, &plain, &square), 1.25);
    // The integral of x over [0, 1].
    assert_eq!(exact_area(&steep, &plain, &triangle), 0.40625);
    assert_eq!(exact_area(&curved, &plain, &triangle), 17.0 / 24.0);
    let turned = [triangle[0], triangle[2], triangle[1]];
    assert_eq!(exact_area(&steep, &plain, &turned), -0.40625);
}

#[test]
fn a_polygon_across_breaks_has_its_exact_area() {
    let mut rng = Rng::new(0x75_62_72_6b);
    for case in 0..160 {
        let [x, y] = [3, 2].map(|most| {
            let degree = 1 + rng.below(2) as usize;
            rising(&mut rng, degree, most)
        });
        let corners = corners(&mut rng);
        let area = exact_area(&x, &y, &corners);
        let what = format!(
            "case {case}: {corners:?}, u {:?} {:?}, v {:?} {:?}",
            x.breaks, x.values, y.breaks, y.values
        );
        let (body, _) = sheet(&flat(&x, &y), &polygon(&corners));
        assert_measures(&body, 1e-11, [area, area * HEIGHT / 3.0], &what);
    }
}
