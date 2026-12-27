//! The area and the volume contribution of a face with a side that turns back
//! at a break of its surface, and so can cross it twice inside one of the 16
//! equal steps that breaks are looked for in. Written before the code, except
//! `a_side_that_turns_back_is_cut_only_where_it_crosses`, which came after it.
//!
//! Each case is measured with the break in `u`, and a quarter turn round with
//! the same break in `v`. The areas are in closed form.

use crate::area_u_breaks::{
    HEIGHT, Pieces, Shape, around, assert_measures, flat, measured_on, sheet, spline,
};
use crate::collapsed_bodies::{Pcurve, clamped, path};
use geometry::{Circle2, ParameterRange, Point2, Vector2, Winding};
use nurbs::NurbsCurve2;
use std::f64::consts::FRAC_PI_2;
use std::sync::Arc;

/// A polynomial in `t`, its coefficients from the constant one up.
type Polynomial = Vec<f64>;

/// `by` times the product of `t - r` over the `roots`.
fn product(by: f64, roots: &[f64]) -> Polynomial {
    roots.iter().fold(vec![by], |p, r| {
        let mut next = vec![0.0; p.len() + 1];
        for (k, c) in p.iter().enumerate() {
            next[k] -= r * c;
            next[k + 1] += c;
        }
        next
    })
}

fn value(p: &[f64], t: f64) -> f64 {
    p.iter().rev().fold(0.0, |sum, c| sum * t + c)
}

fn integral(p: &[f64], [from, to]: [f64; 2]) -> f64 {
    let whole = |t: f64| {
        let terms = p.iter().enumerate().rev();
        terms.fold(0.0, |sum, (k, c)| (sum + c / (k + 1) as f64) * t)
    };
    whole(to) - whole(from)
}

/// The integral over `span` of `x(level + p(t))`, where `x` bends at `level`
/// alone and `p` changes sign at `roots` alone.
fn beside(x: &Pieces, p: &[f64], roots: &[f64], span: [f64; 2]) -> f64 {
    let (level, height) = (x.breaks[0], x.values[1]);
    let inside = roots
        .iter()
        .copied()
        .filter(|r| (span[0]..span[1]).contains(r));
    let mut cuts: Vec<f64> = span.into_iter().chain(inside).collect();
    cuts.sort_by(f64::total_cmp);
    let part = |w: &[f64]| {
        let slope = if value(p, (w[0] + w[1]) / 2.0) < 0.0 {
            height / level
        } else {
            (1.0 - height) / (1.0 - level)
        };
        height * (w[1] - w[0]) + slope * integral(p, [w[0], w[1]])
    };
    cuts.windows(2).map(part).sum()
}

/// The point as it is, or a quarter turn round the middle of the domain: what
/// was `u` is `v`.
fn placed([u, v]: [f64; 2], turned: bool) -> [f64; 2] {
    if turned { [1.0 - v, u] } else { [u, v] }
}

/// A surface and the sides of a face on it.
type Bounded = (Shape, Vec<Pcurve>);

/// The surface `(x(u), v)` and these sides, and both a quarter turn round.
fn both_ways(x: &Pieces, sides: impl Fn(bool) -> Vec<Pcurve>) -> [Bounded; 2] {
    let plain = Pieces::linear(&[]);
    [
        (flat(x, &plain), sides(false)),
        (flat(&plain, x), sides(true)),
    ]
}

/// The part of the domain left of a side from `foot` to `top`.
fn left_of(x: &Pieces, [foot, top]: [[f64; 2]; 2], side: impl Fn(bool) -> Pcurve) -> [Bounded; 2] {
    both_ways(x, |turned| {
        let corners = [[0.0, foot[1]], foot, top, [0.0, top[1]]];
        let [under, foot, top, over] = corners.map(|p| placed(p, turned));
        vec![
            path(under, foot),
            side(turned),
            path(top, over),
            path(over, under),
        ]
    })
}

/// [`left_of`] the side `(u(t), t)` with these Bézier values of `u`, in pieces
/// between `knots`.
fn left_of_spline(x: &Pieces, knots: &[f64], u: &[f64]) -> [Bounded; 2] {
    let degree = (u.len() - 1) / (knots.len() + 1);
    let ends = [&[0.0], knots, &[1.0]].concat();
    let v = (0..u.len()).map(|i| {
        let (piece, along) = (i / degree, (i % degree) as f64 / degree as f64);
        let next = ends.get(piece + 1).unwrap_or(&1.0);
        ends[piece] + along * (next - ends[piece])
    });
    let points: Vec<_> = u.iter().copied().zip(v).map(|(u, v)| [u, v]).collect();
    let repeated: Vec<f64> = knots.iter().flat_map(|&t| vec![t; degree]).collect();
    left_of(x, [points[0], points[points.len() - 1]], |turned| {
        let points: Vec<_> = points.iter().map(|&p| placed(p, turned)).collect();
        spline(degree, &repeated, &points)
    })
}

/// The Bézier values of `level + p(t)` on `[0, 1]`, of degree 2 or 3.
fn bezier(level: f64, p: &[f64]) -> Vec<f64> {
    let [a, b, c, d] = [0, 1, 2, 3].map(|k| p.get(k).copied().unwrap_or(0.0));
    if p.len() == 3 {
        vec![level + a, level + (a + b / 2.0), level + (a + b + c)]
    } else {
        vec![
            level + a,
            level + (a + b / 3.0),
            level + (a + 2.0 * b / 3.0 + c / 3.0),
            level + (a + b + c + d),
        ]
    }
}

fn assert_areas(faces: &[Bounded; 2], targets: &[f64], area: f64, what: &str) {
    for ((surface, sides), axis) in faces.iter().zip(["u", "v"]) {
        let (body, _) = sheet(surface, sides);
        for &target in targets {
            let what = format!("{what}, in {axis}, target {target}");
            assert_measures(&body, target, [area, area * HEIGHT / 3.0], &what);
        }
    }
}

const ALL: [f64; 3] = [1e-3, 1e-6, 1e-12];

/// `u = 1 / 4 + by (t - first) (t - second)`.
#[test]
fn a_side_that_crosses_a_break_twice_inside_a_step_has_its_area() {
    let tiny = 2f64.powi(-20);
    for [first, second] in [
        [0.26, 0.30],
        [0.251, 0.312],
        [0.28, 0.2801],
        [0.27 - tiny, 0.27 + tiny],
        [0.01, 0.05],
        [0.95, 0.99],
    ] {
        for by in [0.5, -0.25] {
            let roots = [first, second];
            let p = product(by, &roots);
            for at in around(0.25) {
                let x = Pieces::linear(&[[at, 0.6]]);
                let area = beside(&x, &p, &roots, [0.0, 1.0]);
                let what = format!("crossings at {first} and {second}, by {by}, break {at}");
                let faces = left_of_spline(&x, &[], &bezier(0.25, &p));
                assert_areas(&faces, &ALL, area, &what);
            }
        }
    }
}

/// Rounding, and a break one ulp off, put the crossing at the end of the step
/// on it or on either side.
#[test]
fn a_side_that_crosses_a_break_at_the_end_of_a_step_and_inside_it_has_its_area() {
    for [first, second] in [
        [0.25, 0.30],
        [0.26, 0.3125],
        [0.0, 0.05],
        [0.95, 1.0],
        [0.0, 0.0625],
    ] {
        for by in [0.5, -0.25] {
            let roots = [first, second];
            let p = product(by, &roots);
            for at in around(0.25) {
                let x = Pieces::linear(&[[at, 0.6]]);
                let area = beside(&x, &p, &roots, [0.0, 1.0]);
                let what = format!("crossings at {first} and {second}, by {by}, break {at}");
                let faces = left_of_spline(&x, &[], &bezier(0.25, &p));
                assert_areas(&faces, &ALL, area, &what);
            }
        }
    }
}

#[test]
fn a_side_that_turns_on_the_break_or_beside_it_has_its_area() {
    // The middle of a step, two places inside one, the end of one, and either
    // end of the side, which is then level there with no turn inside a step.
    for turn in [0.28125, 0.27, 0.3, 0.25, 0.0, 1.0] {
        for by in [0.5, -0.1875] {
            let p = product(by, &[turn, turn]);
            for at in around(0.25) {
                let x = Pieces::linear(&[[at, 0.6]]);
                let area = beside(&x, &p, &[], [0.0, 1.0]);
                let what = format!("turn at {turn}, by {by}, break {at}");
                let faces = left_of_spline(&x, &[], &bezier(0.25, &p));
                assert_areas(&faces, &ALL, area, &what);
            }
        }
    }
}

/// A face that ends at the side, which turns towards the break at `t = 9 / 32`,
/// where every value is exact.
#[test]
fn a_turn_is_cut_round_only_if_it_is_past_the_break() {
    let [under, on, over] = around(0.25);
    for (by, short, past) in [(0.5, under, over), (-0.25, over, under)] {
        let u = bezier(0.25, &product(by, &[0.28125, 0.28125]));
        // The far side of the face from the break.
        let far = if by > 0.0 { 1.0 } else { 0.0 };
        for (at, is_cut) in [(short, false), (on, false), (past, true)] {
            let faces = both_ways(&Pieces::linear(&[[at, 0.6]]), |turned| {
                let corners = [[u[0], 0.0], [u[2], 1.0], [far, 1.0], [far, 0.0]];
                let [foot, top, over, under] = corners.map(|p| placed(p, turned));
                let side = [foot, placed([u[1], 0.5], turned), top];
                vec![
                    spline(2, &[], &side),
                    path(top, over),
                    path(over, under),
                    path(under, foot),
                ]
            });
            for ((surface, sides), axis) in faces.into_iter().zip(["u", "v"]) {
                let [told, hidden] =
                    [false, true].map(|hides| measured_on(surface.clone(), hides, &sides));
                let what = format!("by {by}, break {at} in {axis}: {told:?}, {hidden:?}");
                if is_cut {
                    assert!(told.1 > hidden.1, "{what}");
                } else {
                    assert_eq!(told, hidden, "{what}");
                }
            }
        }
    }
}

/// The side is above the break, under it and above it again, so in three
/// parts, whether its turn is in the step of one crossing or of both. Each
/// part takes 4 points and then 8, with as many for each integral along `u`,
/// and twice that where the integral goes through the break.
#[test]
fn a_side_that_turns_back_is_cut_only_where_it_crosses() {
    for roots in [
        [0.26, 0.30],
        [0.26, 0.34],
        [0.22, 0.30],
        [0.255, 0.355],
        [0.20, 0.31],
        [0.2, 0.7],
    ] {
        let x = Pieces::linear(&[[0.25, 0.6]]);
        let faces = left_of_spline(&x, &[], &bezier(0.25, &product(0.5, &roots)));
        // In `u`, that is 2 + 1 + 2 and 1 for the side at `u = 0`. In `v`, 3
        // and 2 for each of the two sides that go straight through the break.
        for ((surface, sides), parts) in faces.into_iter().zip([6, 7]) {
            let (_, calls) = measured_on(surface, false, &sides);
            let each = parts * (4 * 4 + 8 * 8);
            assert_eq!(calls, 2 * each, "{roots:?}, an area and a volume");
        }
    }
}

/// Down through one break and then a second, and back through both.
#[test]
fn a_turn_past_two_breaks_inside_a_step_is_cut_round_at_both() {
    let (turn, half, less) = (0.28125, 5.0 / 256.0, 3.0 / 256.0);
    for by in [1.0, -0.25] {
        // The width of the turn at `off` past the first break is `less`.
        let off = by * (less * less - half * half);
        let mut bends: [[f64; 2]; 2] = [[0.25, 0.6], [0.25 + off, 0.6 + 2.0 * off]];
        bends.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let x = Pieces::linear(&bends);
        let p = product(by, &[turn - half, turn + half]);
        // Each break bends `x` where the side is under it, by the integral of
        // `min(u - break, 0)`.
        let slope = |i: usize| {
            let ends = [&[0.0], &x.breaks[..], &[1.0]].concat();
            (x.values[i + 1] - x.values[i]) / (ends[i + 1] - ends[i])
        };
        let above = 1.0 + slope(2) * (integral(&p, [0.0, 1.0]) + 0.25 - 1.0);
        let under = |level: f64, half: f64| {
            let past = -by * (2.0 * half).powi(3) / 6.0;
            let whole = integral(&p, [0.0, 1.0]) + 0.25 - level;
            if by > 0.0 { past } else { whole - past }
        };
        let widths = if by > 0.0 { [less, half] } else { [half, less] };
        let bend = |i: usize| (slope(i) - slope(i + 1)) * under(x.breaks[i], widths[i]);
        let area = above + bend(0) + bend(1);
        let faces = left_of_spline(&x, &[], &bezier(0.25, &p));
        assert_areas(&faces, &ALL, area, &format!("by {by}"));
    }
}

/// The side has a corner at `t = 1 / 2`, just before or just after which it
/// turns: which way it goes there depends on the side of the corner.
#[test]
fn a_turn_beside_a_corner_of_the_side_is_cut_round() {
    let x = Pieces::linear(&[[0.25, 0.6]]);
    for [first, second] in [[0.475, 0.49], [0.51, 0.525], [0.475, 0.5], [0.5, 0.525]] {
        let roots = [first, second];
        let p = product(0.5, &roots);
        let before = second <= 0.5;
        // The other half goes on straight, down through the break.
        let slope = if before { -0.375 } else { 0.375 };
        let line = vec![value(&p, 0.5) - 0.5 * slope, slope];
        let root = [0.5 - value(&p, 0.5) / slope];
        let u = Pieces::quadratic(&[0.5], |t| {
            0.25 + value(if (t < 0.5) == before { &p } else { &line }, t)
        });
        let (bent, straight) = if before {
            ([0.0, 0.5], [0.5, 1.0])
        } else {
            ([0.5, 1.0], [0.0, 0.5])
        };
        let area = beside(&x, &p, &roots, bent) + beside(&x, &line, &root, straight);
        let what = format!("crossings at {first} and {second}");
        assert_areas(&left_of_spline(&x, &[0.5], &u.values), &ALL, area, &what);
    }
}

/// `u - 1 / 4` is `(t - first) (t - second) (t - third)` over 2, where `third`
/// is such that it is level at `t = 0`: the side does not yet go either way at
/// the end of the step. Again run backwards, level at `t = 1`.
#[test]
fn a_turn_in_a_step_that_starts_or_ends_level_is_cut_round() {
    let x = Pieces::linear(&[[0.25, 0.6]]);
    for [first, second] in [[0.02, 0.05], [0.0, 0.05]] {
        let roots = [first, second, -first * second / (first + second)];
        let p = product(0.5, &roots);
        let area = beside(&x, &p, &roots, [0.0, 1.0]);
        let mut u = bezier(0.25, &p);
        u[1] = u[0];
        for level_at in ["start", "end"] {
            let what = format!("crossings at {first} and {second} from the {level_at}");
            assert_areas(&left_of_spline(&x, &[], &u), &ALL, area, &what);
            u.reverse();
        }
    }
}

/// An arc of one radian about `(1 / 2, 1 / 2)` whose furthest point is inside
/// a step, past a break by an angle of `half` on either side.
#[test]
fn an_arc_with_its_furthest_point_past_a_break_has_its_area() {
    let (radius, turn) = (0.375, 0.47);
    let on = |t: f64| {
        let angle = t - turn;
        [0.5 + radius * angle.cos(), 0.5 + radius * angle.sin()]
    };
    for half in [0.01f64, 0.015] {
        let x = Pieces::linear(&[[0.5 + radius * half.cos(), 0.3]]);
        let faces = left_of(&x, [on(0.0), on(1.0)], |turned| {
            let quarter = if turned { FRAC_PI_2 } else { 0.0 };
            let angle = quarter - turn;
            let start = Vector2::new(radius * angle.cos(), radius * angle.sin());
            let domain = ParameterRange::new(0.0, 1.0).unwrap();
            let centre = Point2::new(0.5, 0.5);
            Arc::new(Circle2::new(centre, start, Winding::CounterClockwise, domain).unwrap())
        });
        let cap = |half: f64| radius * radius * (half - half.sin() * half.cos());
        let [foot, top] = [on(0.0), on(1.0)];
        let whole = (foot[0] + top[0]) / 2.0 * (top[1] - foot[1]) + cap(0.5);
        let (level, height) = (x.breaks[0], x.values[1]);
        let [low, high] = [height / level, (1.0 - height) / (1.0 - level)];
        let area = low * whole + (high - low) * cap(half);
        assert_areas(&faces, &ALL, area, &format!("half an angle of {half}"));
    }
}

/// The Bézier values of `level + p(t)` on `[0, 1]`, of any degree.
fn bernstein(level: f64, p: &[f64]) -> Vec<f64> {
    let degree = p.len() - 1;
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    (0..=degree)
        .map(|i| {
            let share = |k| choose(i, k) / choose(degree, k);
            level + (0..=i).map(|k| share(k) * p[k]).sum::<f64>()
        })
        .collect()
}

/// Three crossings in one step: the side turns twice there, and both ends of
/// the step are on opposite sides of the break.
#[test]
fn a_side_that_crosses_a_break_three_times_inside_a_step_has_its_area() {
    let roots = [0.251, 0.28, 0.312];
    for by in [2.0, -0.5] {
        let p = product(by, &roots);
        for at in around(0.25) {
            let x = Pieces::linear(&[[at, 0.6]]);
            let area = beside(&x, &p, &roots, [0.0, 1.0]);
            let what = format!("three crossings, by {by}, break {at}");
            let faces = left_of_spline(&x, &[], &bernstein(0.25, &p));
            assert_areas(&faces, &ALL, area, &what);
        }
    }
}

/// Level at both ends of the step from `1 / 4` to `5 / 16`, past the break
/// between them.
#[test]
fn a_side_level_at_both_ends_of_a_step_that_crosses_a_break_inside_it_has_its_area() {
    let under = 225.0 / 2f64.powi(28);
    // It also crosses once on either side of the step.
    let out = 31f64.sqrt() / 128.0;
    let roots = [-out, -1.0 / 128.0, 1.0 / 128.0, out].map(|r| 9.0 / 32.0 + r);
    for by in [1.5, -0.75] {
        let mut p = product(by, &[0.25, 0.25, 0.3125, 0.3125]);
        p[0] -= by * under;
        for at in around(0.25) {
            let x = Pieces::linear(&[[at, 0.6]]);
            let area = beside(&x, &p, &roots, [0.0, 1.0]);
            let what = format!("level ends, by {by}, break {at}");
            let faces = left_of_spline(&x, &[], &bernstein(0.25, &p));
            assert_areas(&faces, &ALL, area, &what);
        }
    }
}

/// Several crossings in one step, some where the step is halved and so halved
/// again: at `9 / 32`, `17 / 64` and so on, where every value is exact.
fn assert_areas_of_crossings(sets: &[&[f64]], factors: &[f64]) {
    for &roots in sets {
        for &by in factors {
            let p = product(by, roots);
            let x = Pieces::linear(&[[0.25, 0.6]]);
            let area = beside(&x, &p, roots, [0.0, 1.0]);
            let what = format!("crossings at {roots:?}, by {by}");
            let faces = left_of_spline(&x, &[], &bernstein(0.25, &p));
            assert_areas(&faces, &ALL, area, &what);
        }
    }
}

#[test]
fn a_crossing_where_a_step_is_halved_is_cut_at() {
    let sets: [&[f64]; 4] = [
        &[0.25390625, 0.2578125, 0.26171875],
        &[0.26, 0.28125, 0.29, 0.296875],
        &[0.26, 0.28125, 0.296875],
        &[0.27, 0.28125, 0.3],
    ];
    assert_areas_of_crossings(&sets, &[1.0, -0.5]);
}

/// The other crossings are all on one side of the halving, or both ends of the
/// part are on one side of the break.
#[test]
fn a_crossing_at_an_end_of_a_halved_part_is_cut_at() {
    let sets: [&[f64]; 4] = [
        &[0.265625, 0.28125],
        &[0.28125, 0.296875, 0.3],
        &[0.25, 0.28125, 0.3125],
        &[0.3, 0.5, 0.53],
    ];
    assert_areas_of_crossings(&sets, &[1.0, -0.25]);
}

/// Three and four crossings on multiples of `1 / 256` in one step.
fn on_the_grid(count: usize, every: usize) -> Vec<Vec<f64>> {
    let mut sets = vec![vec![]];
    for _ in 0..count {
        sets = sets
            .iter()
            .flat_map(|set: &Vec<u32>| {
                let after = set.last().map_or(64, |&last| last + 1);
                (after..=80).map(move |next| [set.as_slice(), &[next]].concat())
            })
            .collect();
    }
    let roots = |set: Vec<u32>| set.iter().map(|&k| f64::from(k) / 256.0).collect();
    sets.into_iter().step_by(every).map(roots).collect()
}

#[test]
fn a_side_with_three_crossings_on_halvings_has_its_area() {
    let sets = on_the_grid(3, 41);
    let sets: Vec<&[f64]> = sets.iter().map(Vec::as_slice).collect();
    assert_areas_of_crossings(&sets, &[-0.5]);
}

#[test]
fn a_side_with_four_crossings_on_halvings_has_its_area() {
    let sets = on_the_grid(4, 149);
    let sets: Vec<&[f64]> = sets.iter().map(Vec::as_slice).collect();
    assert_areas_of_crossings(&sets, &[2.0]);
}

/// Simpson's rule, for a smooth function.
fn simpson([from, to]: [f64; 2], f: impl Fn(f64) -> f64) -> f64 {
    const PARTS: u32 = 20_000;
    let step = (to - from) / f64::from(PARTS);
    let weighted = (0..=PARTS).map(|i| {
        let weight = match i {
            0 | PARTS => 1.0,
            _ if i % 2 == 1 => 4.0,
            _ => 2.0,
        };
        weight * f(from + step * f64::from(i))
    });
    weighted.sum::<f64>() * step / 3.0
}

/// `u - 1 / 4 = p(t) / w(t)` and `v = t`, where `w = 1 + 4 t - 4 t^2`: the
/// weights are 1, 7 / 3, 7 / 3 and 1.
#[test]
fn a_rational_side_that_crosses_a_break_three_times_inside_a_step_has_its_area() {
    let weights = [1.0, 7.0 / 3.0, 7.0 / 3.0, 1.0];
    let v = [0.0, 1.0 / 7.0, 6.0 / 7.0, 1.0];
    let x = Pieces::linear(&[[0.25, 0.6]]);
    for roots in [[0.251, 0.28, 0.312], [0.26, 0.28125, 0.296875]] {
        for by in [2.0, -0.5] {
            let p = product(by, &roots);
            let q = bernstein(0.0, &p);
            let u: Vec<f64> = (0..4).map(|i| 0.25 + q[i] / weights[i]).collect();
            let points: Vec<_> = (0..4).map(|i| [u[i], v[i]]).collect();
            let faces = left_of(&x, [points[0], points[3]], |turned| {
                let points = points.iter().map(|&p| placed(p, turned));
                let points = points.map(|[u, v]| Point2::new(u, v)).collect();
                let knots = clamped(3, &[]);
                Arc::new(NurbsCurve2::new(knots, points, weights.to_vec()).unwrap())
            });
            let slope = |t: f64| {
                if value(&p, t) < 0.0 {
                    0.6 / 0.25
                } else {
                    0.4 / 0.75
                }
            };
            let cuts = [0.0, roots[0], roots[1], roots[2], 1.0];
            let part = |w: &[f64]| {
                let slope = slope((w[0] + w[1]) / 2.0);
                let under = |t: f64| value(&p, t) / (1.0 + 4.0 * t - 4.0 * t * t);
                simpson([w[0], w[1]], |t| 0.6 + slope * under(t))
            };
            let area = cuts.windows(2).map(part).sum();
            let what = format!("rational, crossings at {roots:?}, by {by}");
            assert_areas(&faces, &ALL, area, &what);
        }
    }
}

/// A knot between two crossings, or on one, in the same step: `u - 1 / 4` is
/// `(t - first) (t - second)` before the knot and goes on with the same value
/// and slope after it, to cross again.
#[test]
fn a_side_of_two_spans_with_crossings_in_one_step_has_its_area() {
    let x = Pieces::linear(&[[0.25, 0.6]]);
    for [first, second, knot] in [[0.26, 0.27, 0.28125], [0.26, 0.28125, 0.28125]] {
        let before = product(0.125, &[first, second]);
        // `before + bend (t - knot)^2` after the knot.
        let bend = -0.375;
        let after = [
            before[0] + bend * knot * knot,
            before[1] - 2.0 * bend * knot,
            before[2] + bend,
        ];
        let root = -after[1] / after[2] - second;
        let third = if knot > second {
            let spread = (after[1] * after[1] - 4.0 * after[2] * after[0]).sqrt();
            (-after[1] - spread) / (2.0 * after[2])
        } else {
            root
        };
        let u = Pieces::quadratic(&[knot], |t| {
            0.25 + value(if t < knot { &before } else { &after }, t)
        });
        let area = beside(&x, &before, &[first, second], [0.0, knot])
            + beside(&x, &after, &[third], [knot, 1.0]);
        let what = format!("crossings at {first}, {second} and {third}, knot {knot}");
        assert_areas(&left_of_spline(&x, &[knot], &u.values), &ALL, area, &what);
    }
}

/// How far from an end of a side, or from a crossing of another level, a
/// crossing is put: from well above rounding to just over `1e-9` of the side.
const NEAR: [f64; 5] = [1e-11, 1e-10, 5e-10, 9e-10, 2e-9];

/// The equal steps find no crossing of three in one step, or one, so the one
/// next to the end is the spline's own.
#[test]
fn a_crossing_close_to_the_start_of_a_side_is_cut_at() {
    for eps in NEAR {
        assert_areas_of_crossings(&[&[eps, 0.02, 0.045]], &[0.7, -0.25]);
    }
}

#[test]
fn a_crossing_close_to_the_end_of_a_side_is_cut_at() {
    for eps in NEAR {
        assert_areas_of_crossings(&[&[0.955, 0.98, 1.0 - eps]], &[0.2, -0.2]);
    }
}

/// The side `u - 1 / 4 = p(t)`, `v = t`, on a surface with a `v` break beside
/// one of its crossings of the `u` break.
#[test]
fn a_crossing_close_to_a_crossing_of_the_other_coordinate_is_cut_at() {
    let roots = [0.251, 0.28, 0.312];
    let x = Pieces::linear(&[[0.25, 0.6]]);
    for eps in NEAR {
        for (by, at) in [(2.0, 0.28 - eps), (2.0, 0.28 + eps), (-0.5, 0.28 + eps)] {
            let p = product(by, &roots);
            let y = Pieces::linear(&[[at, 0.7]]);
            let area = 0.7 / at * beside(&x, &p, &roots, [0.0, at])
                + 0.3 / (1.0 - at) * beside(&x, &p, &roots, [at, 1.0]);
            let [plain, turned] = left_of_spline(&x, &[], &bernstein(0.25, &p));
            let mirrored = Pieces::linear(&[[1.0 - at, 0.3]]);
            let faces = [(flat(&x, &y), plain.1), (flat(&mirrored, &x), turned.1)];
            let what = format!("crossing {eps} from a break at {at}, by {by}");
            assert_areas(&faces, &ALL, area, &what);
        }
    }
}

/// One polynomial in two spans, with a knot beside one of its crossings.
#[test]
fn a_crossing_close_to_a_knot_of_the_side_is_cut_at() {
    let x = Pieces::linear(&[[0.25, 0.6]]);
    let roots = [0.1, 0.5];
    for eps in NEAR {
        for (by, knot) in [(0.5, 0.5 - eps), (0.5, 0.5 + eps), (-0.5, 0.5 + eps)] {
            let p = product(by, &roots);
            let u = Pieces::quadratic(&[knot], |t| 0.25 + value(&p, t));
            let area = beside(&x, &p, &roots, [0.0, 1.0]);
            let what = format!("crossing {eps} from a knot at {knot}, by {by}");
            assert_areas(&left_of_spline(&x, &[knot], &u.values), &ALL, area, &what);
        }
    }
}
