//! Splines that come back to a place they were at: corners, cusps and curves that go straight back,
//! beside a straight curve that is given in several ways.

use crate::curve_curve_splines::polyline;
use crate::curve_curve_support::{binary, floor, segment, solve};
use crate::curve_roots::{BINARY, point};
use crate::fixtures::{range, tol};
use crate::splines::Random;
use geometry::Curve;
use nurbs::{KnotVector, NurbsCurve};
use rcad_intersect::Contact;
use rcad_intersect::Contact::{Tangent, Transversal};

pub fn cubic(knots: &[f64], points: &[[f64; 3]]) -> NurbsCurve {
    let weights = vec![1.0; points.len()];
    let points = points.iter().map(|&p| point(p)).collect();
    NurbsCurve::new(KnotVector::new(3, knots.to_vec()).unwrap(), points, weights).unwrap()
}

/// A straight way as a line and as splines that are followed, or measured
/// against, beside a spline over parameters near 0.
pub fn straight(a: [f64; 3], b: [f64; 3]) -> Vec<Box<dyn Curve>> {
    let mut ways: Vec<Box<dyn Curve>> = vec![Box::new(segment(a, b))];
    for (from, to) in [(-9.0, -7.0), (0.0, 1.0), (0.0, 20.0), (9.0, 12.0)] {
        let knots = KnotVector::new(1, vec![from, from, to, to]).unwrap();
        let points = vec![point(a), point(b)];
        ways.push(Box::new(
            NurbsCurve::new(knots, points, vec![1.0; 2]).unwrap(),
        ));
    }
    ways
}

/// `(4 s^2, 2 s^3)`, with its cusp at the origin at `s = 0`.
fn cusp() -> NurbsCurve {
    let third = 4.0 / 3.0;
    cubic(
        &[-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0],
        &[
            [4.0, -2.0, 0.0],
            [-third, 2.0, 0.0],
            [-third, -2.0, 0.0],
            [4.0, 2.0, 0.0],
        ],
    )
}

/// The cusp inside a piece, at its middle, and at a knot; and a way straight out
/// and back.
fn tips() -> Vec<NurbsCurve> {
    let out = |back: f64| polyline(&[[4.0, 0.0, 0.0], [0.0; 3], [back, 0.0, 0.0]]);
    vec![
        cusp().restrict(range(-1.0, 0.7)).unwrap(),
        cusp().restrict(range(-0.6, 0.97)).unwrap(),
        cusp(),
        cusp().insert_knot(0.0, 1).unwrap(),
        cusp().insert_knot(0.0, 3).unwrap(),
        out(4.0),
        out(1.5),
    ]
}

/// The two arms of a tip are on one side of what passes it.
#[test]
fn what_passes_a_tip_touches_it_however_it_is_given() {
    let within = tol().linear();
    for (i, tip) in tips().iter().enumerate() {
        for share in [0.02, 0.97, 0.9999, -0.02, -0.9] {
            for lean in [0.1, -0.7] {
                let x = -share * within;
                let (a, b) = ([x - 3.0 * lean, -3.0, 0.0], [x + 2.7 * lean, 2.7, 0.0]);
                for way in straight(a, b) {
                    let result = solve(tip, &*way, &floor(), tol());
                    let what = format!("{i} {share} {lean} {:?}: {result:?}", way.domain());
                    assert_eq!(result.points().len(), 1, "{what}");
                    assert_eq!(result.points()[0].contact, Tangent, "{what}");
                }
            }
        }
        for share in [1.0 + 1e-3, 1.5] {
            for way in straight([-share * within, -3.0, 0.0], [-share * within, 3.0, 0.0]) {
                assert!(solve(tip, &*way, &floor(), tol()).is_empty());
            }
        }
    }
}

#[test]
fn two_tips_touch() {
    let half = 0.5 * BINARY;
    let there = |x: f64, y: f64| polyline(&[[4.0, y, 0.0], [x, y, 0.0], [4.0, y, 0.0]]);
    let from_left = |x: f64| polyline(&[[-4.0, 0.0, 0.0], [x, 0.0, 0.0], [-4.0, 0.0, 0.0]]);
    let from_below = |y: f64| polyline(&[[0.0, -4.0, 0.0], [0.0, y, 0.0], [0.0, -4.0, 0.0]]);
    for x in [-half, 0.0, half] {
        for other in [
            from_left(0.0),
            from_below(half),
            from_below(0.0),
            from_below(-half),
        ] {
            let result = solve(&there(x, 0.0), &other, &floor(), binary());
            assert_eq!(result.points().len(), 1, "{result:?}");
            assert_eq!(result.points()[0].contact, Tangent);
            let result = solve(&cusp(), &other, &floor(), binary());
            assert_eq!(result.points().len(), 1, "{result:?}");
            assert_eq!(result.points()[0].contact, Tangent);
        }
    }
}

/// How far to the left of the way from `a` to `b` a point is.
pub fn left_of(a: [f64; 3], b: [f64; 3], p: [f64; 3]) -> f64 {
    let (u, v) = ([b[0] - a[0], b[1] - a[1]], [p[0] - a[0], p[1] - a[1]]);
    (u[0] * v[1] - u[1] * v[0]) / u[0].hypot(u[1])
}

/// A corner less than the tolerance from a straight way crosses it if its two
/// arms end on two sides of it, whichever of the two curves is followed.
#[test]
fn random_corners_meet_a_straight_spline_as_their_arms_lie() {
    let mut random = Random(370);
    let within = tol().linear();
    let mut seen = [0, 0];
    for case in 0..200 {
        let first = random.between(0.0, std::f64::consts::TAU);
        // Down to a wedge of 0.01 radians, and up to nearly straight.
        let wedge = 10f64.powf(random.between(-2.0, 0.49));
        let arm = |angle: f64, long: f64| [long * angle.cos(), long * angle.sin(), 0.0];
        let (p, q) = (
            arm(first, random.between(2.0, 4.0)),
            arm(first + wedge, random.between(2.0, 4.0)),
        );
        let corner = polyline(&[p, [0.0; 3], q]);
        let way = random.between(0.0, std::f64::consts::TAU);
        let (sin, cos) = way.sin_cos();
        let aside = within * random.between(-0.97, 0.97);
        let at = |long: f64| [long * cos - aside * sin, long * sin + aside * cos, 0.0];
        let (a, b) = (at(-3.0), at(2.7));
        let sides = [left_of(a, b, p), left_of(a, b, q)];
        // An arm nearly along the way is near it for long.
        if sides.iter().any(|s| s.abs() < 0.05) {
            continue;
        }
        let contact = if sides[0] * sides[1] < 0.0 {
            Transversal
        } else {
            Tangent
        };
        for way in straight(a, b) {
            let result = solve(&corner, &*way, &floor(), tol());
            let what = format!("case {case}, wedge {wedge}: {:?} {result:?}", way.domain());
            let odd = result.points().iter().filter(|p| p.contact == Transversal);
            assert_eq!(
                odd.count() % 2,
                usize::from(contact == Transversal),
                "{what}"
            );
            if result.points().len() == 1 {
                seen[usize::from(contact == Tangent)] += 1;
                expect_contact(result.points()[0].contact, contact, &what);
            }
        }
    }
    assert!(seen.iter().all(|&count| count > 100), "{seen:?}");
}

fn expect_contact(found: Contact, expected: Contact, what: &str) {
    assert_eq!(found, expected, "{what}");
}

#[test]
fn random_ways_past_a_cusp_touch_it() {
    let mut random = Random(371);
    let within = tol().linear();
    let mut touched = 0;
    for case in 0..40 {
        let tips = tips();
        let tip = &tips[random.below(tips.len())];
        // Not nearly along the arms, which head for the right.
        let way = random.between(0.8, std::f64::consts::PI - 0.8);
        let (sin, cos) = way.sin_cos();
        let aside = within * random.between(0.02, 0.97);
        let at = |long: f64| [long * cos - aside * sin, long * sin + aside * cos, 0.0];
        for way in straight(at(-3.0), at(2.7)) {
            let result = solve(tip, &*way, &floor(), tol());
            let what = format!("case {case}: {tip:?} {:?} {result:?}", way.domain());
            assert_eq!(result.points().len(), 1, "{what}");
            assert_eq!(result.points()[0].contact, Tangent, "{what}");
            touched += 1;
        }
    }
    assert_eq!(touched, 200);
}
