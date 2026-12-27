//! Seeded parabolas that turn back at a break, against the area as an exact
//! fraction. Written before the code.
//!
//! The side is `u = b + c (t - p) (t - q)`, `v = t`, with the break `b` and
//! the crossings `p` and `q` on a grid, half of them inside one of the equal
//! steps that breaks are looked for in. So the area left of it, the integral
//! of `x(u(t)) y'(t)`, is one of polynomials with rational coefficients
//! between rational ends.

use crate::area_u_breaks::{HEIGHT, Pieces, flat, options, sheet, spline};
use crate::area_u_breaks_exact::{Fraction, Piece, exact_pieces, rising};
use crate::collapsed_bodies::path;
use test_bodies::placements::Rng;

/// What a few roundings in evaluating the side and the surface can add, which
/// a measure's error does not cover and which shows next to an area of 0.005.
/// Far less than a missed turn: the first one here left the area off by 1e-10.
const EVALUATION: f64 = 4.0 * f64::EPSILON;

/// A polynomial, its coefficients from the constant one up.
type Polynomial = Vec<Fraction>;

fn add(a: &[Fraction], b: &[Fraction]) -> Polynomial {
    let at = |p: &[Fraction], k: usize| p.get(k).copied().unwrap_or(Fraction::ZERO);
    (0..a.len().max(b.len()))
        .map(|k| at(a, k) + at(b, k))
        .collect()
}

fn times(a: &[Fraction], b: &[Fraction]) -> Polynomial {
    let mut all = vec![Fraction::ZERO; a.len() + b.len() - 1];
    for (i, &p) in a.iter().enumerate() {
        for (j, &q) in b.iter().enumerate() {
            all[i + j] = all[i + j] + p * q;
        }
    }
    all
}

fn value(p: &[Fraction], t: Fraction) -> Fraction {
    let from_the_top = p.iter().rev();
    from_the_top.fold(Fraction::ZERO, |sum, &c| sum * t + c)
}

/// The integral of `p` that is zero at 0.
fn whole(p: &[Fraction]) -> Polynomial {
    let raised = p.iter().enumerate();
    let raised = raised.map(|(k, &c)| c / Fraction::of((k + 1) as f64));
    [Fraction::ZERO].into_iter().chain(raised).collect()
}

/// The slope of a piece as a polynomial of its parameter.
fn slope(piece: &Piece) -> Polynomial {
    let ([from, to], [first, last]) = (piece.ends, piece.slopes);
    let rate = (last - first) / (to - from);
    vec![first - rate * from, rate]
}

/// The integral over `[0, 1]` of `x(u(t)) y'(t)`, where `u` meets the breaks
/// of `x` only at `crossings`.
fn exact_area(x: &Pieces, y: &Pieces, u: &[Fraction], crossings: &[f64]) -> f64 {
    let [xs, ys] = [x, y].map(exact_pieces);
    let mut cuts = [&[0.0, 1.0], crossings, &y.breaks].concat();
    cuts.sort_by(f64::total_cmp);
    let mut total = Fraction::ZERO;
    for w in cuts.windows(2).filter(|w| w[0] < w[1]) {
        let [from, to] = [w[0], w[1]].map(Fraction::of);
        let middle = (from + to) / Fraction::of(2.0);
        let holding = |pieces: &[Piece], at: Fraction| {
            let under = pieces.iter().filter(|p| p.ends[1] < at).count();
            under.min(pieces.len() - 1)
        };
        // `x` on its piece, from its slope and its value where that starts.
        let i = holding(&xs, value(u, middle));
        let rise = whole(&slope(&xs[i]));
        let start = Fraction::of(x.values[x.degree * i]) - value(&rise, xs[i].ends[0]);
        // The same in `t`.
        let powers = [vec![Fraction::of(1.0)], u.to_vec(), times(u, u)];
        let x_of_u = rise
            .iter()
            .zip(&powers)
            .fold(vec![start], |sum, (&c, power)| {
                add(&sum, &times(&[c], power))
            });
        let speed = slope(&ys[holding(&ys, middle)]);
        let area = whole(&times(&x_of_u, &speed));
        total = total + value(&area, to) - value(&area, from);
    }
    total.value()
}

/// `b + c (t - p) (t - q)`.
fn parabola([b, c, p, q]: [f64; 4]) -> Polynomial {
    let [b, c, p, q] = [b, c, p, q].map(Fraction::of);
    let minus = |r: Fraction| vec![Fraction::ZERO - r, Fraction::of(1.0)];
    add(&[b], &times(&[c], &times(&minus(p), &minus(q))))
}

#[test]
fn the_exact_area_of_known_shapes_is_right() {
    let bent = Pieces::linear(&[[0.25, 0.5]]);
    let plain = Pieces::linear(&[]);
    // `x` is `2 u` up to 1 / 4 and `1 / 2 + 2 (u - 1 / 4) / 3` above, so the
    // area is `1 / 2 + 2 / 3 (1 / 3 - 1 / 8)` and 4 / 3 of the part under the
    // break, which is `-(1 / 4)^3 / 6`.
    let u = parabola([0.25, 1.0, 0.0, 0.25]);
    assert_eq!(exact_area(&bent, &plain, &u, &[0.25]), 183.0 / 288.0);
    // `u = t^2`, `x = u (2 - u)` and `y = t^2`: the integral of
    // `(2 t^2 - t^4) 2 t`.
    let [curved, square] = [|u: f64| u * (2.0 - u), |v: f64| v * v];
    let x = Pieces::quadratic(&[], curved);
    let y = Pieces::quadratic(&[], square);
    let u = parabola([0.0, 1.0, 0.0, 0.0]);
    assert_eq!(exact_area(&x, &y, &u, &[]), 2.0 / 3.0);
}

#[test]
fn a_side_that_turns_back_at_a_break_leaves_its_exact_area() {
    let mut rng = Rng::new(0x74_75_72_6e);
    for case in 0..160 {
        let mut x = rising(&mut rng, 1 + case % 2, 0);
        let mut y = rising(&mut rng, 1 + case / 2 % 2, 1);
        // One more piece of `x`, a long way up or a little.
        let b = (3 + rng.below(11)) as f64 / 16.0;
        x.breaks.push(b);
        for _ in 0..x.degree {
            let far = if rng.below(2) == 0 { 64 } else { 4 };
            x.values
                .push(x.values[x.values.len() - 1] + (1 + rng.below(far)) as f64 / 64.0);
        }
        let apart = if rng.below(2) == 0 { 16 } else { 128 };
        let p = rng.below(240);
        let q = (p + rng.below(apart)).min(256);
        let [p, q] = [p, q].map(|r| r as f64 / 256.0);
        let c = [0.125, -0.125, 0.0625, -0.0625][rng.below(4) as usize];
        // The breaks of `y` that are between the crossings, now and then.
        if let Some(at) = y.breaks.first_mut().filter(|_| p < q) {
            *at = (p + q) / 2.0;
        }
        let area = exact_area(&x, &y, &parabola([b, c, p, q]), &[p, q]);
        let foot = b + c * p * q;
        let top = b + c * (1.0 - p) * (1.0 - q);
        let side = [[foot, 0.0], [foot - c * (p + q) / 2.0, 0.5], [top, 1.0]];
        let sides = [[0.0, 0.0], [foot, 0.0], [top, 1.0], [0.0, 1.0]];
        for turned in [false, true] {
            // A quarter turn round, where the slopes of `y` run backwards.
            let at = |[u, v]: [f64; 2]| if turned { [1.0 - v, u] } else { [u, v] };
            let surface = if turned {
                let end = y.values[y.values.len() - 1];
                let back = Pieces {
                    degree: y.degree,
                    breaks: y.breaks.iter().rev().map(|v| 1.0 - v).collect(),
                    values: y.values.iter().rev().map(|y| end - y).collect(),
                };
                flat(&back, &x)
            } else {
                flat(&x, &y)
            };
            let [under, foot, top, over] = sides.map(at);
            let sides = [
                path(under, foot),
                spline(2, &[], &side.map(at)),
                path(top, over),
                path(over, under),
            ];
            let what = format!(
                "case {case}: turned {turned}, break {b}, by {c}, crossings {p} and {q}, \
                 x {:?}, y {:?} {:?}",
                x.values, y.breaks, y.values
            );
            let (body, _) = sheet(&surface, &sides);
            let (face, _) = body.faces().iter().next().unwrap();
            for target in [1e-3, 1e-12] {
                let options = options(target);
                for (measured, exact) in [
                    (body.face_area(face, &options), area),
                    (body.face_volume(face, &options), area * HEIGHT / 3.0),
                ] {
                    let measured = measured.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let off = (measured.value() - exact).abs();
                    assert!(
                        off <= measured.error() + EVALUATION,
                        "{what}: off by {off}, {measured:?}"
                    );
                }
            }
        }
    }
}
