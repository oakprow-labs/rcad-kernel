//! Frames of paths on a sphere, where the double reflection is exact however
//! long a step is, so that the sampling takes few steps and most parameters are
//! deep inside one.
//!
//! Oracle: the closed form. Along a path on a sphere the direction from the
//! centre, `n`, turns with the frame, so `x` keeps its components on `n` and on
//! `t x n`.

use crate::path_frames_support::{
    Custom, DISTANCES, Waves, around, around_samples, assert_frame, in_order, p, place, spiral,
    sum_of, tol, v, viviani,
};
use geometry::{Curve, ParameterRange, Point3, Vector3};
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{FrameRule, PathFrames};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// The rotation-minimising `x` at each of `parameters`, from `start`, for a
/// `path` on a sphere about `centre`.
fn on_sphere(path: &dyn Curve, centre: Point3, start: Vector3, parameters: &[f64]) -> Vec<Vector3> {
    let axes = |u: f64| {
        let t = path.tangent(u, tol()).unwrap();
        let out = path.evaluate(u).unwrap() - centre;
        let n = (out - t * out.dot(t)).normalized().unwrap();
        (n, t.cross(n))
    };
    let (n, b) = axes(path.domain().start());
    let t = n.cross(b);
    let x = (start - t * start.dot(t)).normalized().unwrap();
    let (along_n, along_b) = (x.dot(n), x.dot(b));
    let carried = |&u: &f64| {
        let (n, b) = axes(u);
        n * along_n + b * along_b
    };
    parameters.iter().map(carried).collect()
}

/// Checks 2000 even parameters, those around the samples, and those around
/// `again`. At the origin the path must be one that is sampled in few steps;
/// farther away rounding asks for more.
///
/// The bound grows with the distance: where a path passes a sample's point at an
/// angle, the rounding of the points turns a chord just over the tolerance.
#[track_caller]
fn check_on_sphere(path: &dyn Curve, centre: Point3, again: &[f64], what: &str) {
    let away = (centre - p(0.0, 0.0, 0.0)).length();
    let bound = 1e-8 + 2e-11 * away;
    let start = v(0.3, -1.0, 0.2);
    let domain = path.domain();
    let frames = PathFrames::new(path, FrameRule::RotationMinimising { start }, tol()).unwrap();
    let taken = frames.samples().len() - 1;
    assert!(away > 0.0 || taken < 40, "{what}: {taken} steps");
    let mut asked = around_samples(path);
    asked.extend((0..=2000).map(|i| domain.start() + domain.length() * f64::from(i) / 2000.0));
    for &u in again {
        asked.extend(around(u, domain.length()));
    }
    let asked = in_order(asked, domain);
    for (&u, x) in asked.iter().zip(on_sphere(path, centre, start, &asked)) {
        assert_frame(&frames.frame_at(u).unwrap(), path, u, x, bound, what);
    }
}

#[test]
fn a_spiral_on_a_sphere_keeps_its_frame_inside_every_step() {
    for distance in DISTANCES {
        for turns in [4.0, 5.0, 9.0, 13.0] {
            let path = Custom {
                origin: place(distance),
                domain: ParameterRange::new(0.0, 1.0).unwrap(),
                local: spiral(turns),
            };
            let what = format!("{turns} turns at {distance}");
            check_on_sphere(&path, path.origin, &[], &what);
        }
    }
}

/// Viviani's curve crosses itself at every whole turn.
#[test]
fn vivianis_curve_keeps_its_frame_inside_every_step() {
    for distance in DISTANCES {
        for turns in [2.0, 5.2, 7.4] {
            let path = Custom {
                origin: place(distance),
                domain: ParameterRange::new(0.0, turns * TAU).unwrap(),
                local: viviani,
            };
            let crossings: Vec<f64> = (1..8).map(|k| f64::from(k) * TAU).collect();
            let what = format!("{turns} turns at {distance}");
            check_on_sphere(&path, path.origin, &crossings, &what);
        }
    }
}

/// The curve with these coordinates seen from the origin on the sphere of radius
/// 10 about it, with its first two derivatives.
fn seen_from_origin([x, y, z]: [Waves; 3]) -> impl Fn(f64, usize) -> Vector3 {
    move |u, k| {
        let at = |k: usize| v(sum_of(x, u, k), sum_of(y, u, k), sum_of(z, u, k));
        let (to, rate) = (at(0), at(1));
        let length = to.length();
        // The derivatives of one over the length.
        let first = -to.dot(rate) / length.powi(3);
        let second = 3.0 * to.dot(rate).powi(2) / length.powi(5)
            - (rate.dot(rate) + to.dot(at(2))) / length.powi(3);
        let on_unit = match k {
            0 => to * (1.0 / length),
            1 => rate * (1.0 / length) + to * first,
            2 => at(2) * (1.0 / length) + rate * (2.0 * first) + to * second,
            _ => Vector3::ZERO,
        };
        on_unit * 10.0
    }
}

/// At the parameters given no step to the frame has a second mirror longer than
/// a tenth, and that from the sample before is all but zero.
#[test]
fn a_curve_on_a_sphere_keeps_its_frame_where_no_step_is_firm() {
    let curves: [([Waves; 3], f64); 2] = [
        (
            [
                &[(6.0, 5.0, FRAC_PI_2), (-7.0, 5.0, 0.0)],
                &[(-13.0, 4.0, FRAC_PI_2)],
                &[(-1.0, 4.0, 0.0), (-4.0, 0.0, FRAC_PI_2)],
            ],
            5.5 * PI,
        ),
        (
            [
                &[
                    (2.595_401_222_530_073_3, 4.0, FRAC_PI_2),
                    (-2.0, 0.0, FRAC_PI_2),
                ],
                &[(-7.987_942_208_710_681, 4.0, FRAC_PI_2)],
                &[
                    (-6.284_318_801_785_7, 3.0, 0.0),
                    (6.961_862_207_540_296, 2.0, 0.0),
                ],
            ],
            PI,
        ),
    ];
    for distance in DISTANCES {
        for (k, (waves, again)) in curves.into_iter().enumerate() {
            let path = Custom {
                origin: place(distance),
                domain: ParameterRange::new(0.0, 3.0 * TAU).unwrap(),
                local: seen_from_origin(waves),
            };
            let what = format!("curve {k} at {distance}");
            check_on_sphere(&path, path.origin, &[again], &what);
        }
    }
}

/// A rational Bezier curve on the sphere of radius 10 about `centre`: the
/// inverse stereographic image of the plane Bezier curve with these control
/// points, `(2x, 2y, x^2 + y^2 - 1) / (x^2 + y^2 + 1)`.
fn bezier_on_sphere(centre: Point3, x: &[f64], y: &[f64]) -> NurbsCurve {
    let degree = x.len() - 1;
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    // The control values of the product of two Bezier functions.
    let product = |a: &[f64], b: &[f64], k: usize| -> f64 {
        let term = |i: usize| choose(degree, i) * choose(degree, k - i) * a[i] * b[k - i];
        let terms = k.saturating_sub(degree)..=k.min(degree);
        terms.map(term).sum::<f64>() / choose(2 * degree, k)
    };
    let one = vec![1.0; degree + 1];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for k in 0..=2 * degree {
        let squares = product(x, x, k) + product(y, y, k);
        let weight = squares + 1.0;
        let to = v(
            2.0 * product(x, &one, k),
            2.0 * product(y, &one, k),
            squares - 1.0,
        );
        points.push(centre + to * (10.0 / weight));
        weights.push(weight);
    }
    let mut knots = vec![0.0; 2 * degree + 1];
    knots.extend(vec![1.0; 2 * degree + 1]);
    NurbsCurve::new(KnotVector::new(2 * degree, knots).unwrap(), points, weights).unwrap()
}

#[test]
fn a_rational_bezier_on_a_sphere_keeps_its_frame_inside_every_step() {
    let nets: [(&[f64], &[f64]); 4] = [
        (&[2.5, 1.0, 0.0, 2.0], &[-3.0, 1.0, 0.0, -0.5]),
        (&[-1.0, 0.0, -2.5, -2.0], &[2.5, 2.0, -0.5, 0.0]),
        (&[-1.5, -2.5, -2.0, 0.0, -3.0], &[-0.5, 0.0, 2.5, 2.0, 1.0]),
        (
            &[1.0, 0.0, -2.0, -0.5, -0.5],
            &[-0.5, -2.0, -0.5, 0.0, -2.5],
        ),
    ];
    for distance in [0.0, 100.0] {
        for (k, (x, y)) in nets.into_iter().enumerate() {
            let centre = place(distance);
            let path = bezier_on_sphere(centre, x, y);
            let radius = (path.evaluate(0.3).unwrap() - centre).length();
            assert!((radius - 10.0).abs() < 1e-9);
            check_on_sphere(&path, centre, &[], &format!("net {k} at {distance}"));
        }
    }
}
