//! Splines with a plane against two other ways to the same answer: P5-16's
//! solver, on lines, circles and ellipses written as splines, and dense
//! sampling, on random rational splines. The sampler has its own evaluation
//! and shares no code with the solver.

use crate::curve_roots::{BINARY, below, binary_tol, point, solve, vector};
use crate::curve_spline_plane::{floor, graph_over};
use crate::fixtures::{frame, plane, range, tol};
use crate::splines::{Random, Twin};
use geometry::{Circle, Ellipse, Line, Plane};
use nurbs::NurbsCurve;
use rcad_intersect::Contact::{self, Tangent, Transversal};
use rcad_intersect::CurveSurfaceIntersection::{self, LiesIn};
use std::f64::consts::TAU;

const T: f64 = BINARY;
/// The default tolerance, in millimetres.
const LINEAR: f64 = 1e-5;

/// A line, a circle or an ellipse `offset` mm from the origin.
fn random_twin(random: &mut Random, offset: f64) -> Twin {
    let from = random.direction().map(|x| x * offset);
    let (size, other) = (random.between(1.0, 100.0), random.between(1.0, 100.0));
    let on = frame(from, random.direction(), random.direction());
    match random.below(3) {
        0 => {
            let along = vector(random.direction());
            let domain = range(-random.between(1.0, 50.0), random.between(1.0, 50.0));
            Twin::line(Line::new(point(from), along, domain, tol()).unwrap())
        }
        1 => Twin::circle(Circle::new(on, size, random.arc(), tol()).unwrap()),
        _ => Twin::ellipse(Ellipse::new(on, size, other, random.arc(), tol()).unwrap()),
    }
}

/// A plane near `twin`: at a random height, beside a point where the curve is
/// highest above it, or beside an end of the curve. "Beside" is under and over
/// the tolerance, on both sides.
fn random_plane(random: &mut Random, twin: &Twin) -> Plane {
    let domain = twin.curve.domain();
    let normal = random.direction();
    let height = |t: f64| (twin.curve.evaluate(t).unwrap() - point([0.0; 3])).dot(vector(normal));
    let steps = 256;
    let at =
        |i: usize| (domain.start() + domain.length() * i as f64 / steps as f64).min(domain.end());
    let highest = (0..=steps)
        .map(at)
        .max_by(|&a, &b| height(a).total_cmp(&height(b)));
    let t = match random.below(4) {
        0 => refine(
            &height,
            highest.unwrap(),
            domain.length() / steps as f64,
            twin,
        ),
        1 => domain.start(),
        2 => domain.end(),
        _ => random.between(domain.start(), domain.end()),
    };
    let beside = random.pick(&[-1.5, -0.9, -0.3, 0.3, 0.9, 1.5]) * LINEAR;
    let up = vector(normal).normalized().unwrap();
    let on = twin.curve.evaluate(t).unwrap() + up * beside;
    let flat = frame([on.x, on.y, on.z], normal, random.direction());
    plane(flat, (-1e7, 1e7), (-1e7, 1e7))
}

/// The highest point within `step` of `near`, by ternary search.
fn refine(height: &dyn Fn(f64) -> f64, near: f64, step: f64, twin: &Twin) -> f64 {
    let domain = twin.curve.domain();
    let mut low = (near - step).max(domain.start());
    let mut high = (near + step).min(domain.end());
    for _ in 0..100 {
        let third = (high - low) / 3.0;
        if height(low + third) < height(high - third) {
            low += third;
        } else {
            high -= third;
        }
    }
    0.5 * (low + high)
}

fn compare(twin: &Twin, on: &Plane, about: &str) -> usize {
    let exact = solve(&*twin.curve, on, tol());
    let found = solve(&twin.spline, on, tol());
    let (exact, found) = match (&exact, &found) {
        (LiesIn { deviation: a, .. }, LiesIn { deviation: b, .. }) => {
            assert!((a - b).abs() < 1e-3 * LINEAR, "{about}: {a}, {b}");
            return 0;
        }
        (LiesIn { .. }, _) | (_, LiesIn { .. }) => panic!("{about}: {exact:?}, {found:?}"),
        _ => (exact.points(), found.points()),
    };
    assert_eq!(exact.len(), found.len(), "{about}: {exact:#?}, {found:#?}");
    for (a, b) in exact.iter().zip(found) {
        assert_eq!(a.contact, b.contact, "{about}: {exact:#?}, {found:#?}");
        let apart = (a.point - b.point).length();
        assert!(apart < 0.1 * LINEAR, "{about}: {apart}, {a:?}, {b:?}");
        let expected = twin.parameter(a.parameter);
        assert!(
            (expected - b.parameter).abs() < 1e-6,
            "{about}: {a:?}, {b:?}"
        );
    }
    found.len()
}

#[test]
fn a_line_circle_or_ellipse_as_a_spline_gives_the_points_of_the_curve_itself() {
    for (offset, seed) in [(0.0, 1), (1e4, 2), (1e6, 3)] {
        let mut random = Random(seed);
        let mut points = 0;
        for case in 0..500 {
            let twin = random_twin(&mut random, offset);
            let on = random_plane(&mut random, &twin);
            points += compare(&twin, &on, &format!("case {case} at {offset}"));
        }
        assert!(points > 500, "{points} at {offset}");
    }
}

#[test]
fn a_line_circle_or_ellipse_in_the_plane_lies_in_it_as_a_spline_too() {
    let mut random = Random(4);
    for case in 0..100 {
        let flat = frame([0.0; 3], random.direction(), random.direction());
        let height = random.between(-2.0, 2.0) * LINEAR;
        let up = flat.origin() + flat.z_axis() * height;
        let [z, x] = [flat.z_axis(), flat.x_axis()].map(|v| [v.x, v.y, v.z]);
        let above = frame([up.x, up.y, up.z], z, x);
        let (a, b) = (random.between(1.0, 9.0), random.between(1.0, 9.0));
        let twins = [
            Twin::line(Line::new(up, flat.x_axis(), range(-a, b), tol()).unwrap()),
            Twin::circle(Circle::new(above, a, random.arc(), tol()).unwrap()),
            Twin::ellipse(Ellipse::new(above, a, b, random.arc(), tol()).unwrap()),
        ];
        for twin in &twins {
            let on = plane(flat, (-1e3, 1e3), (-1e3, 1e3));
            compare(twin, &on, &format!("case {case}, {height} over"));
        }
    }
}

/// An arc of a circle or an ellipse, `offset` mm from the origin, that starts or
/// ends where it is level with a tilted plane, and that plane: through the end,
/// or less than the tolerance from it. The end is `turns` turns on.
fn level_end(random: &mut Random, offset: f64, turns: f64) -> (Twin, Plane) {
    let centre = random.direction().map(|x| x * offset);
    let on = frame(centre, random.direction(), random.direction());
    let (a, b) = (random.between(1.0, 100.0), random.between(1.0, 100.0));
    let tilted = random.direction();
    let up = vector(tilted).normalized().unwrap();
    let b = random.pick(&[a, b]);
    let end = (b * on.y_axis().dot(up)).atan2(a * on.x_axis().dot(up)) + turns * TAU;
    let length = random.between(0.3, 6.0);
    let domain = random.pick(&[range(end, end + length), range(end - length, end)]);
    let twin = if a == b {
        Twin::circle(Circle::new(on, a, domain, tol()).unwrap())
    } else {
        Twin::ellipse(Ellipse::new(on, a, b, domain, tol()).unwrap())
    };
    let beside = random.pick(&[-0.9, -0.5, 0.0, 0.5, 0.9]) * LINEAR;
    let along = vector(random.direction()) * random.pick(&[0.0, 100.0]);
    let from = twin.curve.evaluate(end).unwrap() + up * beside + (along - up * along.dot(up));
    let flat = frame([from.x, from.y, from.z], tilted, random.direction());
    (twin, plane(flat, (-1e7, 1e7), (-1e7, 1e7)))
}

/// Rounding gives the spline a slope at the end that the arc does not have: that
/// of its control points, which grows with `offset`, and that of the angle, which
/// grows with `turns`.
#[test]
fn an_arc_that_starts_or_ends_level_with_the_plane_touches_it_there_as_a_spline_too() {
    let mut random = Random(7);
    for (offset, turns) in [
        (0.0, 0.0),
        (1e2, 0.0),
        (1e4, 0.0),
        (1e6, 0.0),
        (0.0, 1e3),
        (0.0, -1e3),
        (1e4, 1e2),
    ] {
        for case in 0..200 {
            let (twin, on) = level_end(&mut random, offset, turns);
            let about = format!("case {case} at {offset}, {turns} turns on");
            assert!(compare(&twin, &on, &about) > 0, "{about}");
        }
    }
}

/// A rational graph whose heights are a few times the tolerance, or many.
pub fn random_graph(random: &mut Random) -> NurbsCurve {
    let degree = 1 + random.below(9);
    let mut inner: Vec<f64> = (0..random.below(6))
        .map(|_| (1 + random.below(1023)) as f64 / 1024.0)
        .collect();
    inner.sort_by(f64::total_cmp);
    inner.dedup();
    if let Some(&knot) = inner.first() {
        inner.extend(vec![knot; random.below(degree)]);
    }
    inner.sort_by(f64::total_cmp);
    let count = degree + 1 + inner.len();
    let size = random.pick(&[0.9, 2.0, 5.0, 100.0]) * T;
    let heights: Vec<f64> = (0..count).map(|_| random.between(-size, size)).collect();
    let weights: Vec<f64> = (0..count)
        .map(|_| random.between(-2.0, 2.0).exp())
        .collect();
    graph_over([0.0, 1.0], &inner, &heights, &weights)
}

/// The point of `curve` at `t`, on the span that starts at `knots[span]`, by
/// de Boor's algorithm.
fn sampled_point(curve: &NurbsCurve, span: usize, t: f64) -> [f64; 3] {
    let (degree, knots) = (curve.degree(), curve.knots().as_slice());
    let mut row: Vec<[f64; 4]> = (span - degree..=span)
        .map(|i| {
            let (p, weight) = (curve.control_points()[i], curve.weights()[i]);
            [p.x * weight, p.y * weight, p.z * weight, weight]
        })
        .collect();
    for level in 1..=degree {
        for j in (level..=degree).rev() {
            let i = span - degree + j;
            let share = (t - knots[i]) / (knots[i + degree + 1 - level] - knots[i]);
            row[j] = [0, 1, 2, 3].map(|k| (1.0 - share) * row[j - 1][k] + share * row[j][k]);
        }
    }
    let [x, y, z, weight] = row[degree];
    [x / weight, y / weight, z / weight]
}

/// The height that `height_of` gives the point of `curve` at `t`, on the span
/// that starts at `knots[span]`.
fn sampled_height(
    curve: &NurbsCurve,
    span: usize,
    t: f64,
    height_of: impl Fn([f64; 3]) -> f64,
) -> f64 {
    height_of(sampled_point(curve, span, t))
}

/// The heights of points along `curve`, in order, with every knot and every
/// extreme that 300 steps on each span find.
pub fn samples(curve: &NurbsCurve, height_of: impl Fn([f64; 3]) -> f64) -> Vec<f64> {
    const STEPS: usize = 300;
    let knots = curve.knots().as_slice();
    let mut all = Vec::new();
    for span in (0..knots.len() - 1).filter(|&i| knots[i] < knots[i + 1]) {
        let step = (knots[span + 1] - knots[span]) / STEPS as f64;
        let height = |t: f64| sampled_height(curve, span, t, &height_of);
        let at = |i: usize| knots[span] + step * i as f64;
        let row: Vec<f64> = (0..=STEPS).map(|i| height(at(i))).collect();
        let mut found: Vec<[f64; 2]> = (0..=STEPS).map(|i| [at(i), row[i]]).collect();
        let mut look = |from: usize, to: usize| {
            for sign in [1.0, -1.0] {
                let t = highest(|t| sign * height(t), at(from), at(to));
                found.push([t, height(t)]);
            }
        };
        // The first and the last step may each hide an extreme beside a knot.
        look(0, 1);
        look(STEPS - 1, STEPS);
        for i in 1..STEPS {
            if (row[i] >= row[i - 1]) == (row[i] >= row[i + 1]) {
                look(i - 1, i + 1);
            }
        }
        found.sort_by(|a, b| a[0].total_cmp(&b[0]));
        all.extend(found.iter().map(|&[_, h]| h));
    }
    all
}

/// Where `f` is largest between `low` and `high`, by ternary search.
fn highest(f: impl Fn(f64) -> f64, mut low: f64, mut high: f64) -> f64 {
    for _ in 0..60 {
        let third = (high - low) / 3.0;
        if f(low + third) < f(high - third) {
            low += third;
        } else {
            high -= third;
        }
    }
    0.5 * (low + high)
}

pub type Judgement = Result<Vec<(Contact, f64)>, f64>;

/// What the rules say of the heights sampled along a curve, which are off by up to
/// `rounding`: `Err` with the deviation if it lies in the surface, and otherwise
/// each contact, with the height at the touches inside. `None` if a height is too
/// near the tolerance to call.
pub fn judged(heights: &[f64], rounding: f64) -> Option<Judgement> {
    let near = |h: &f64| (h.abs() - T).abs() < 1e-9 * T;
    if heights.iter().any(near) {
        return None;
    }
    let outside = |h: &f64| h.abs() >= T;
    let Some(first) = heights.iter().position(outside) else {
        return Some(Err(heights.iter().fold(0.0, |a: f64, h| a.max(h.abs()))));
    };
    let last = heights.iter().rposition(outside).unwrap();
    let end = |inside: &[f64], side: f64| {
        // The first height that differs tells the way the curve goes.
        let start = inside[0];
        let moves = inside
            .iter()
            .map(|h| h - start)
            .find(|d| d.abs() > rounding);
        let leaves = moves.is_none_or(|d| d * side > 0.0);
        let contact = if start * side <= 0.0 && leaves {
            Transversal
        } else {
            Tangent
        };
        (contact, start)
    };
    let mut found = Vec::new();
    if first > 0 {
        found.push(end(&heights[..first], heights[first]));
    }
    let mut from = first;
    for to in first + 1..=last {
        if !outside(&heights[to]) {
            continue;
        }
        let (side, inside) = (heights[from].signum(), &heights[from + 1..to]);
        if side != heights[to].signum() {
            found.push((Transversal, 0.0));
        } else if !inside.is_empty() {
            let nearest = inside.iter().map(|h| h * side).fold(T, f64::min);
            found.push((Tangent, nearest * side));
        }
        from = to;
    }
    if last + 1 < heights.len() {
        let back: Vec<f64> = heights[last + 1..].iter().rev().copied().collect();
        found.push(end(&back, heights[last]));
    }
    Some(Ok(found))
}

#[test]
fn random_rational_splines_give_what_dense_sampling_does() {
    let mut random = Random(5);
    let (mut called, mut touches, mut inside) = (0, 0, 0);
    for case in 0..500 {
        let curve = random_graph(&mut random);
        let Some(expected) = judged(&samples(&curve, |p| p[2]), 1e-12 * T) else {
            continue;
        };
        called += 1;
        let result = solve(&curve, &floor(), binary_tol());
        let about = format!("case {case}: {expected:?}, {result:?}, {curve:?}");
        match (&expected, &result) {
            (Err(largest), LiesIn { deviation, .. }) => {
                assert!((largest - deviation).abs() < 1e-9 * T, "{about}");
                inside += 1;
            }
            (Ok(expected), found) if !matches!(found, LiesIn { .. }) => {
                let found = found.points();
                assert_eq!(expected.len(), found.len(), "{about}");
                for ((contact, height), point) in expected.iter().zip(found) {
                    assert_eq!(*contact, point.contact, "{about}");
                    assert!((point.point.z - height).abs() < 1e-9 * T, "{about}");
                    touches += usize::from(*contact == Tangent);
                }
            }
            _ => panic!("{about}"),
        }
    }
    assert!(
        called > 480 && touches > 200 && inside > 20,
        "{called}, {touches}, {inside}"
    );
}

/// The kind of a result and its contacts.
pub fn shape(result: &CurveSurfaceIntersection) -> (bool, Vec<Contact>) {
    let contacts = result.points().iter().map(|p| p.contact).collect();
    (matches!(result, LiesIn { .. }), contacts)
}

#[test]
fn running_a_spline_backwards_or_inserting_knots_changes_no_contact() {
    let mut random = Random(6);
    for case in 0..500 {
        let curve = random_graph(&mut random);
        let result = shape(&solve(&curve, &floor(), binary_tol()));
        let back = curve.reversed().unwrap();
        let mut back = shape(&solve(&back, &floor(), binary_tol()));
        back.1.reverse();
        assert_eq!(result, back, "case {case}: {curve:?}");
        let knot = random.between(0.001, below(1.0));
        let cut = curve.insert_knot(knot, 1 + random.below(curve.degree()));
        let cut = shape(&solve(&cut.unwrap(), &floor(), binary_tol()));
        assert_eq!(result, cut, "case {case}, a knot at {knot}: {curve:?}");
    }
}
