//! Behavioural tests for the local curve through points.
//!
//! Between two neighbouring points the curve only moves forward along the line
//! from one to the other, never past either, and stays within a quarter of
//! their distance from that line. Expected values are closed forms, or follow
//! from how the points were made.

use crate::support::Random;
use geometry::{Curve, Point2, Point3, Side, Vector3};
use nurbs::NurbsCurve;
use rcad_fit::{
    FitError, Parameterization, interpolate_curve, interpolate_curve_local,
    interpolate_curve_local_2d,
};
use std::f64::consts::{FRAC_PI_2, PI};

const EPS: f64 = f64::EPSILON;

fn at(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

fn local(points: &[Point3]) -> NurbsCurve {
    interpolate_curve_local(points).unwrap()
}

fn parameters(points: &[Point3]) -> Vec<f64> {
    Parameterization::CHORD_LENGTH.parameters(points).unwrap()
}

fn length(points: &[Point3]) -> f64 {
    points.windows(2).map(|w| (w[1] - w[0]).length()).sum()
}

fn random_unit(random: &mut Random) -> Vector3 {
    let z = random.between(-1.0, 1.0);
    let turn = random.between(0.0, 2.0 * PI);
    let r = (1.0 - z * z).sqrt();
    Vector3::new(r * turn.cos(), r * turn.sin(), z)
}

/// `count` points in space, with steps in any direction from `10^-decades` to
/// `10^decades` long.
fn random_walk(random: &mut Random, count: usize, decades: f64) -> Vec<Point3> {
    let mut points = vec![Point3::new(0.0, 0.0, 0.0)];
    while points.len() < count {
        let step = random_unit(random) * 10f64.powf(random.between(-decades, decades));
        points.push(points[points.len() - 1] + step);
    }
    points
}

/// The curve's velocity at each point, on both sides of it, over the length of
/// the polygon: `None` before the first and after the last.
fn velocities(points: &[Point3]) -> Vec<[Option<Vector3>; 2]> {
    let (curve, total) = (local(points), length(points));
    let from = |t: f64, side| {
        let d = curve.derivatives_from(t, 1, side).ok()?;
        Some(d.get(1).unwrap() * (1.0 / total))
    };
    let both = |t: f64| [from(t, Side::Before), from(t, Side::After)];
    parameters(points).into_iter().map(both).collect()
}

fn velocity(points: &[Point3], index: usize) -> Vector3 {
    velocities(points)[index][0].unwrap()
}

/// Checks what the curve promises, to a rounding error of the whole length.
pub fn assert_promises(points: &[Point3]) {
    assert_promises_within(points, 1e-15 * length(points));
}

/// Checks what the curve promises on every piece, at 33 places.
fn assert_promises_within(points: &[Point3], slack: f64) {
    let (curve, t) = (local(points), parameters(points));
    for (ends, span) in points.windows(2).zip(t.windows(2)) {
        let gap = (ends[1] - ends[0]).length();
        let forward = (ends[1] - ends[0]).normalized().unwrap();
        let mut before = 0.0;
        for k in 0..=32 {
            let part = f64::from(k) / 32.0;
            let u = (span[0] + (span[1] - span[0]) * part).min(span[1]);
            let from_start = curve.point_at(u).unwrap() - ends[0];
            let along = from_start.dot(forward);
            let across = (from_start - forward * along).length();
            assert!(along >= before - slack, "back at {u}: {points:?}");
            assert!(along <= gap + slack, "past the end at {u}: {points:?}");
            assert!(across <= gap / 4.0 + slack, "{across} at {u}: {points:?}");
            before = along;
        }
    }
}

#[test]
fn points_on_a_line_give_the_line_at_constant_speed() {
    let mut random = Random::new(31);
    let start = Point3::new(5.0, 7.0, -3.0);
    for places in [&[0.0, 1.0][..], &[0.0, 0.125, 2.0, 2.5, 2.625, 9.0]] {
        for _ in 0..20 {
            let along = random_unit(&mut random);
            let points: Vec<Point3> = places.iter().map(|&s| start + along * s).collect();
            let curve = local(&points);
            let whole = along * places[places.len() - 1];
            for k in 0..=100 {
                let u = f64::from(k) / 100.0;
                let d = curve.derivatives(u, 1).unwrap();
                assert!((d.point() - (start + whole * u)).length() <= 1e-12);
                assert!((d.get(1).unwrap() - whole).length() <= 1e-12);
            }
        }
    }
}

#[test]
fn every_point_is_met_at_its_chord_length_parameter() {
    let mut random = Random::new(11);
    for count in [2, 3, 10, 2000] {
        let mut place = || random.between(-1.0, 1.0);
        let points: Vec<Point3> = (0..count)
            .map(|_| Point3::new(place(), place(), place()))
            .collect();
        let (curve, t) = (local(&points), parameters(&points));

        let mut knots = vec![0.0; 4];
        knots.extend(t[1..count - 1].iter().flat_map(|&t| [t, t]));
        knots.extend([1.0; 4]);
        assert_eq!(curve.degree(), 3);
        assert_eq!(curve.knots().as_slice(), knots);
        assert!(curve.weights().iter().all(|&w| w == 1.0));
        assert_eq!(curve.control_points()[0], points[0]);
        assert_eq!(curve.control_points().last(), points.last());
        // The error does not grow with the number of points.
        for (&t, &p) in t.iter().zip(&points) {
            let miss = (curve.point_at(t).unwrap() - p).length();
            assert!(miss <= 4.0 * EPS, "{count} points: {miss}");
        }
    }
}

#[test]
fn between_two_points_it_moves_forward_and_stays_within_a_quarter_of_the_gap() {
    let mut random = Random::new(5);
    for k in 0..500 {
        assert_promises(&random_walk(&mut random, 3 + k % 8, 3.0));
    }
}

#[test]
fn far_from_the_origin_the_promises_hold_to_a_rounding_error_of_the_coordinates() {
    let mut random = Random::new(37);
    let back_and_forth = [(0.0, 0.0), (1e-3, 0.0), (5e-4, 0.0), (1.5e-3, 3e-4)];
    let mut rows = vec![back_and_forth.map(|(x, y)| at(x, y)).to_vec()];
    for k in 0..500 {
        rows.push(random_walk(&mut random, 3 + k % 8, 2.0));
    }
    for (k, row) in rows.iter().enumerate() {
        let shift = match k {
            0 => Vector3::new(1e6, 1e6, 0.0),
            _ => random_unit(&mut random) * 1e6,
        };
        let points: Vec<Point3> = row.iter().map(|&p| p + shift).collect();
        let coordinates = points.iter().flat_map(|p| [p.x, p.y, p.z]);
        let largest = coordinates.map(f64::abs).fold(0.0, f64::max);
        assert_promises_within(&points, 1e-15 * (length(&points) + largest));
    }
}

#[test]
fn the_quarter_of_the_gap_is_reached() {
    // The tangent at (1, 0) follows the very short step up.
    let points = [at(0.0, 0.0), at(1.0, 0.0), at(1.0, 1e-9), at(2.0, 1.0)];
    let middle = parameters(&points)[1] / 2.0;
    let lowest = local(&points).point_at(middle).unwrap().y;
    assert!((lowest + 0.25).abs() <= 1e-8, "{lowest}");
    assert_promises(&points);
}

/// A step of 1 along `x` to the origin, then one of `second` turned by `angle`.
fn turn(angle: f64, second: f64) -> [Point3; 3] {
    let end = at(second * angle.cos(), second * angle.sin());
    [at(-1.0, 0.0), at(0.0, 0.0), end]
}

#[test]
fn a_turn_of_ninety_degrees_and_either_side_of_it_never_goes_back() {
    // Beyond 90 degrees, each direction's share of the tangent is limited.
    for second in [1e-10, 1e-3, 1.0, 1e3, 1e10] {
        let square = [at(-1.0, 0.0), at(0.0, 0.0), at(0.0, second)];
        assert_promises(&square);
        for off in [-1e-9, 1e-9] {
            // No jump at the threshold.
            let change = velocity(&turn(FRAC_PI_2 + off, second), 1) - velocity(&square, 1);
            assert!(change.length() <= 1e-8);
        }
        for beyond in [-1e-9, 1e-9, 1e-3, FRAC_PI_2 / 2.0, FRAC_PI_2 - 1e-5] {
            let points = turn(FRAC_PI_2 + beyond, second);
            assert_promises(&points);
            let tangent = velocity(&points, 1);
            for ends in points.windows(2) {
                let forward = (ends[1] - ends[0]).normalized().unwrap();
                assert!(tangent.dot(forward) >= -4.0 * EPS, "{second}, {beyond}");
            }
        }
    }
}

#[test]
fn a_tangent_is_that_of_the_parabola_until_it_would_go_back_along_a_chord() {
    // Steps of 1 and 2. A parabola through the points weighs the directions
    // 2 to 1.
    let share = |angle: f64| velocity(&turn(angle, 2.0), 1);
    let at_60 = share(PI / 3.0);
    let expected = Vector3::new(2.0 / 3.0 + 0.5 / 3.0, 0.75f64.sqrt() / 3.0, 0.0);
    assert!((at_60 - expected).length() <= 1e-14);
    // At 135 degrees that would go back along the second chord: 1/3 - 2/3 c,
    // with c = cos 45. The tangent is square to that chord instead.
    let at_135 = share(0.75 * PI);
    assert!(at_135.x > 0.0 && (at_135.x - at_135.y).abs() <= 1e-14);
}

#[test]
fn it_stops_only_where_the_points_turn_exactly_back() {
    let mut random = Random::new(3);
    let mut whole = |from: f64, to: f64| random.between(from, to + 1.0).floor();
    let mut rows = vec![vec![
        at(0.0, 0.0),
        at(1.0, 0.0),
        at(0.0, 0.0),
        at(-1.0, 0.0),
    ]];
    while rows.len() <= 1000 {
        let [x, y, z, a, b, c] = [0; 6].map(|_| whole(-9.0, 9.0));
        let (corner, along) = (Point3::new(x, y, z), Vector3::new(a, b, c));
        if along.length() > 0.0 {
            // Steps of 1 to 9 times the same vector, there and back.
            let [there, back] = [0; 2].map(|_| corner - along * whole(1.0, 9.0));
            rows.push(vec![there, corner, back]);
        }
    }
    for points in rows {
        for v in velocities(&points)[1].map(Option::unwrap) {
            assert!(v.length() <= 1e-15, "{points:?}");
        }
        assert_promises(&points);
    }
    for angle in [1e-3, 1e-6, 1e-9] {
        for second in [0.1, 1.0, 10.0] {
            let points = turn(PI - angle, second);
            let speed = velocity(&points, 1).length();
            assert!(speed >= 0.49 * angle, "{angle}: {speed}");
            assert_promises(&points);
        }
    }
}

#[test]
fn a_narrow_hairpin_turns_very_sharply() {
    // At a turn in a single point the speed is h / (2 l). The second derivative
    // by length is -2 / l along a side that ends there, -4 / l along one that
    // goes on straight, and -6 / l along one that turns back again.
    for (l, h) in [(1.0, 1e-2), (1.0, 1e-4), (20.0, 0.1)] {
        let curvature = |row: [(f64, f64); 4], side| {
            let points = row.map(|(x, y)| at(x, y));
            let turn = parameters(&points)[1];
            let d = local(&points).derivatives_from(turn, 2, side).unwrap();
            let (v, a) = (d.get(1).unwrap(), d.get(2).unwrap());
            v.cross(a).length() / v.length().powi(3)
        };
        let straight = [(0.0, 0.0), (l, 0.0), (0.0, h), (-l, h)];
        let zigzag = [(0.0, 0.0), (l, 0.0), (0.0, h), (l, 2.0 * h)];
        for (row, side, times) in [
            (straight, Side::Before, 8.0),
            (straight, Side::After, 16.0),
            (zigzag, Side::After, 24.0),
        ] {
            let ratio = curvature(row, side) / (times * l / h.powi(2));
            assert!((ratio - 1.0).abs() <= 0.02, "{l}, {h}, {times}: {ratio}");
        }
    }
}

#[test]
fn the_tangent_is_continuous_and_the_curvature_is_not() {
    let mut random = Random::new(23);
    for _ in 0..100 {
        let points = random_walk(&mut random, 8, 3.0);
        for sides in &velocities(&points)[1..7] {
            let [before, after] = sides.map(Option::unwrap);
            assert!((after - before).length() <= 1e-9);
            // At a point it is no faster than the polygon.
            assert!(before.length() <= 1.0 + 1e-9);
        }
    }
    let points = [at(0.0, 0.0), at(1.0, 0.0), at(2.0, 1.0), at(3.0, 0.0)];
    let (curve, t) = (local(&points), parameters(&points)[1]);
    let [before, after] = [Side::Before, Side::After]
        .map(|side| curve.derivatives_from(t, 2, side).unwrap().get(2).unwrap());
    assert!((after - before).length() > 1.0);
}

#[test]
fn a_point_moves_the_curve_only_as_far_as_two_points_away() {
    let mut random = Random::new(29);
    let points = random_walk(&mut random, 12, 1.0);
    let mut moved = points.clone();
    moved[6] = moved[6] + Vector3::new(3.0, -2.0, 1.0);
    let (before, after) = (local(&points), local(&moved));
    let total = length(&points) + length(&moved);
    // Control points `2 i` and `2 i + 1` are the ones beside point `i`.
    let pairs = before.control_points().iter().zip(after.control_points());
    for (k, (p, q)) in pairs.enumerate() {
        let change = (*p - *q).length();
        if (10..=15).contains(&k) {
            assert!(change > 1e-6, "{k}: {change}");
        } else {
            assert!(change <= 1e-15 * total, "{k}: {change}");
        }
    }
}

#[test]
fn reversing_moving_and_turning_the_points_does_the_same_to_the_curve() {
    let mut random = Random::new(7);
    for _ in 0..50 {
        // A tangent follows a short step beside a long one, so rounding in the
        // short one's ends counts for more. The steps are not too uneven here.
        let points = random_walk(&mut random, 9, 1.0);
        let (control, total) = (local(&points).control_points().to_vec(), length(&points));

        let reversed: Vec<Point3> = points.iter().rev().copied().collect();
        let back = local(&reversed);
        for (p, q) in control.iter().zip(back.control_points().iter().rev()) {
            assert!((*p - *q).length() <= 1e-13 * total);
        }

        // Turned about a random axis (Rodrigues' formula), then moved.
        let (axis, angle) = (random_unit(&mut random), random.between(0.0, PI));
        let shift = random_unit(&mut random) * total;
        let moved = |p: &Point3| {
            let v = *p - Point3::new(0.0, 0.0, 0.0);
            let turned = v * angle.cos()
                + axis.cross(v) * angle.sin()
                + axis * (axis.dot(v) * (1.0 - angle.cos()));
            Point3::new(0.0, 0.0, 0.0) + turned + shift
        };
        let elsewhere = local(&points.iter().map(moved).collect::<Vec<_>>());
        for (p, q) in control.iter().zip(elsewhere.control_points()) {
            assert!((moved(p) - *q).length() <= 1e-12 * total);
        }
    }
}

#[test]
fn the_size_of_the_points_has_no_say() {
    let points = random_walk(&mut Random::new(9), 9, 1.0);
    let control = local(&points).control_points().to_vec();
    let sized = |p: &Point3, s: f64| Point3::new(p.x * s, p.y * s, p.z * s);
    let at_size = |s: f64| local(&points.iter().map(|p| sized(p, s)).collect::<Vec<_>>());
    // A power of two scales every step of the work exactly.
    let scale = f64::from(1 << 20);
    for (p, q) in control.iter().zip(at_size(scale).control_points()) {
        assert_eq!(sized(p, scale), *q);
    }
    for scale in [1e-150, 1e150] {
        for (p, q) in control.iter().zip(at_size(scale).control_points()) {
            assert!((*p - sized(q, 1.0 / scale)).length() <= 1e-13 * length(&points));
        }
    }
}

#[test]
fn a_corner_far_from_the_origin_keeps_its_tangents() {
    // The coordinates are rounded to 1.2e-10 there, which turns a tangent by
    // about that over the step.
    let mut random = Random::new(17);
    for (step, tolerance) in [(1.0, 1e-9), (0.01, 1e-7)] {
        for _ in 0..60 {
            let (before, after) = (random_unit(&mut random), random_unit(&mut random));
            let run = |corner: Point3| -> Vec<Point3> {
                let there = (0..4).map(|k| corner - before * (step * f64::from(4 - k)));
                let on = (0..5).map(|k| corner + after * (step * f64::from(k)));
                there.chain(on).collect()
            };
            let near = velocities(&run(Point3::new(0.0, 0.0, 0.0)));
            let far = velocities(&run(Point3::new(1e6, 1e6, 1e6)));
            for (a, b) in near.iter().flatten().zip(far.iter().flatten()) {
                if let (Some(a), Some(b)) = (a, b) {
                    assert!((*a - *b).length() <= tolerance, "{:?}", *a - *b);
                }
            }
        }
    }
}

#[test]
fn half_a_circle_is_met_to_fourth_order() {
    // Each inner tangent is the true one times cos q, with q = pi / (2 n) half
    // the angle of a step, so an inner piece is cos(q) (1 + sin(q)^2 / 2) from
    // the centre at its middle.
    for (n, limit) in [(16, 4.7e-5), (32, 3.0e-6), (64, 1.9e-7)] {
        let q = PI / f64::from(2 * n);
        let points: Vec<Point3> = (0..=n)
            .map(|k| 2.0 * q * f64::from(k))
            .map(|a| at(a.cos(), a.sin()))
            .collect();
        let curve = local(&points);
        let radius = |u: f64| {
            let p = curve.point_at(u).unwrap();
            p.x.hypot(p.y)
        };
        let middle = q.cos() * (1.0 + q.sin().powi(2) / 2.0);
        for k in 1..n - 1 {
            let u = (f64::from(k) + 0.5) / f64::from(n);
            assert!((radius(u) - middle).abs() <= 1e-14);
        }
        let error = |k: i32| (radius(f64::from(k) / 4096.0) - 1.0).abs();
        assert!((0..=4096).map(error).fold(0.0, f64::max) < limit);
    }
}

/// The furthest a curve through points of `y = sin x` over `[0, 6]` is from it,
/// to first order, at 2000 places.
fn miss_on_a_sine(curve: &NurbsCurve) -> f64 {
    let miss = |k: i32| {
        let p = curve.point_at(f64::from(k) / 2000.0).unwrap();
        (p.y - p.x.sin()).abs() / 1.0f64.hypot(p.x.cos())
    };
    (0..=2000).map(miss).fold(0.0, f64::max)
}

/// Points of the sine at `n` steps in `x`, each second one `ratio` times the
/// one before it.
fn sine(n: i32, ratio: f64) -> Vec<Point3> {
    let place = |k: i32| f64::from(k / 2) * (1.0 + ratio) + f64::from(k % 2);
    let x = |k: i32| 6.0 * place(k) / place(n);
    (0..=n).map(|k| at(x(k), x(k).sin())).collect()
}

#[test]
fn on_a_sine_the_error_falls_by_eight_and_the_smooth_curve_is_nearer() {
    let errors = [32, 64, 128].map(|n| miss_on_a_sine(&local(&sine(n, 1.0))));
    assert!(errors.windows(2).all(|e| e[0] / e[1] >= 7.0), "{errors:?}");
    // 5.3e-6 here, and 4.6e-8 for the smooth curve.
    assert!(5e-6 < errors[2] && errors[2] < 5.5e-6, "{errors:?}");
    let points = sine(128, 1.0);
    let t = Parameterization::default().parameters(&points).unwrap();
    let smooth = interpolate_curve(3, &t, &points, &[], &[]).unwrap();
    assert!(miss_on_a_sine(&smooth) < 5e-8);
}

#[test]
fn uneven_points_of_a_smooth_curve_keep_the_order_of_the_error() {
    // The reason for chord length. With centripetal parameters the tangents
    // halve the turn whatever the steps, and the error falls by 4 only.
    for ratio in [3.0, 10.0] {
        let errors = [32, 64, 128].map(|n| miss_on_a_sine(&local(&sine(n, ratio))));
        assert!(errors.windows(2).all(|e| e[0] / e[1] >= 7.0), "{errors:?}");
    }
}

#[test]
fn the_curve_in_parameter_space_is_the_one_in_the_plane() {
    let points: Vec<Point3> = random_walk(&mut Random::new(13), 9, 3.0)
        .iter()
        .map(|p| at(p.x, p.y))
        .collect();
    let flat: Vec<Point2> = points.iter().map(|p| Point2::new(p.x, p.y)).collect();
    let (curve, flat) = (local(&points), interpolate_curve_local_2d(&flat).unwrap());
    assert_eq!(flat.knots(), curve.knots());
    assert_eq!(flat.weights(), curve.weights());
    for (p, q) in flat.control_points().iter().zip(curve.control_points()) {
        assert_eq!([p.u.to_bits(), p.v.to_bits()], [q.x, q.y].map(f64::to_bits));
    }
}

#[test]
fn faulty_points_are_named() {
    let cases: [(&[(f64, f64)], FitError); 6] = [
        (&[], FitError::TooFewPoints { count: 0 }),
        (&[(1.0, 0.0)], FitError::TooFewPoints { count: 1 }),
        (
            &[(0.0, 0.0), (0.0, 0.0), (1.0, f64::NAN)],
            FitError::NonFinitePoint { index: 2 },
        ),
        (
            &[(0.0, 0.0), (1.0, 0.0), (1.0, -0.0)],
            FitError::RepeatedPoint { index: 2 },
        ),
        (&[(-1e308, 0.0), (1e308, 0.0)], FitError::Overflow),
        (
            &[(1000.0, 0.0), (0.0, 0.0), (1e-14, 0.0), (1.0, 0.0)],
            FitError::CoincidentParameters { index: 2 },
        ),
    ];
    for (points, error) in cases {
        let space: Vec<Point3> = points.iter().map(|&(x, y)| at(x, y)).collect();
        let plane: Vec<Point2> = points.iter().map(|&(x, y)| Point2::new(x, y)).collect();
        assert_eq!(interpolate_curve_local(&space).err(), Some(error));
        assert_eq!(interpolate_curve_local_2d(&plane).err(), Some(error));
    }
}

#[test]
fn a_control_point_too_large_is_an_overflow() {
    // The tangent at the corner leans on along x, so a control point is about
    // (1/3)(1/2) of a step past the largest coordinate.
    let corner = |x: f64| [at(x - 1e307, 0.0), at(x, 0.0), at(x, 1e307)];
    let points = corner(f64::MAX);
    assert!(Parameterization::CHORD_LENGTH.parameters(&points).is_ok());
    assert_eq!(
        interpolate_curve_local(&points).err(),
        Some(FitError::Overflow)
    );
    assert!(interpolate_curve_local(&corner(f64::MAX - 2e306)).is_ok());
}
