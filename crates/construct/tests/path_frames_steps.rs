//! The rule of one step: which chord and which second mirror give a direction,
//! and which probe a step goes through.

use crate::path_frames_support::{Custom, angle, p, tol, v};
use construct::{FrameRule, PathFrames, double_reflection};
use geometry::{Frame, ParameterRange, Vector3};

/// `x` after the two reflections of a step, `mirror` being the first one's.
fn reflected(x: Vector3, before: Vector3, after: Vector3, mirror: Vector3) -> Vector3 {
    let reflect = |a: Vector3, m: Vector3| a - m * (2.0 * a.dot(m) / m.dot(m));
    let x = reflect(x, mirror);
    reflect(x, after - reflect(before, mirror))
}

/// A short chord that lies along the sum of the tangents, as far as they differ,
/// is used; one farther off is replaced by the sum.
#[test]
fn a_short_chord_is_used_only_while_it_lies_along_the_tangents() {
    let from = along_x();
    let turn = 0.1f64;
    let after = v(turn.cos(), turn.sin(), 0.0);
    let sum = from.z_axis() + after;
    let along = sum.normalized().unwrap();
    let limit = (after - from.z_axis()).length();
    for (share, used) in [(0.999_999, true), (1.000_001, false)] {
        let chord = (along + v(0.0, 0.0, limit * share)) * 1e-6;
        let to = double_reflection(&from, from.origin() + chord, after, tol()).unwrap();
        let by_chord = reflected(from.x_axis(), from.z_axis(), after, chord);
        let by_sum = reflected(from.x_axis(), from.z_axis(), after, sum);
        assert!(angle(by_chord, by_sum) > 1e-3);
        let expected = if used { by_chord } else { by_sum };
        assert!(angle(to.x_axis(), expected) < 1e-12, "share {share}");
    }
}

/// A frame at the origin with `x` along y and `z` along x.
fn along_x() -> Frame {
    Frame::new(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), tol()).unwrap()
}

/// A chord square to an unchanged tangent: the double reflection flips `x`,
/// and a chord that is only rounding must not.
#[test]
fn a_chord_is_rounding_at_or_below_the_linear_tolerance() {
    let linear = tol().linear();
    let from = along_x();
    for (length, x) in [
        (0.0, 1.0),
        (linear.next_down(), 1.0),
        (linear, 1.0),
        (linear.next_up(), -1.0),
    ] {
        let to = double_reflection(&from, p(0.0, length, 0.0), from.z_axis(), tol()).unwrap();
        assert_eq!(to.x_axis(), v(0.0, x, 0.0), "chord {length:e}");
    }
}

/// Where the chord is only rounding the frame takes the smallest rotation from
/// the old tangent to the new one, at every angle between them short of a
/// reversal.
#[test]
fn a_rounding_chord_turns_the_frame_with_the_tangent() {
    let from = along_x();
    let point = from.origin() + v(0.0, 0.0, 1e-12);
    for turn in [0.3, 1.5, std::f64::consts::FRAC_PI_2, 1.6, 2.5, 3.1] {
        let (s, c) = f64::sin_cos(turn);
        let to = double_reflection(&from, point, v(c, s, 0.0), tol()).unwrap();
        assert!((to.x_axis() - v(-s, c, 0.0)).length() < 1e-12, "{turn}");
    }
}

/// A chord of exactly zero says nothing about the path: below a right angle
/// between the tangents the step takes the smallest rotation, and from a right
/// angle on only the second reflection, as it always has.
#[test]
fn a_zero_chord_turns_with_the_tangent_only_below_a_right_angle() {
    let from = along_x();
    for (along, x) in [(1e-9, v(-1.0, 0.0, 0.0)), (0.0, v(1.0, 0.0, 0.0))] {
        let to = double_reflection(&from, from.origin(), v(along, 1.0, 0.0), tol()).unwrap();
        assert!((to.x_axis() - x).length() < 1e-8, "along {along:e}");
    }
}

/// The sum of two tangents that are all but reversed is only rounding: up to a
/// length of the angular tolerance (`<=`) the frame keeps its `x`.
#[test]
fn a_reversal_is_up_to_the_angular_tolerance() {
    let from = along_x();
    let point = from.origin() + v(0.0, 0.0, 1e-12);
    let angular = tol().angular();
    for (short, turned) in [
        (0.0, false),
        (angular.next_down(), false),
        (angular, false),
        (angular.next_up(), true),
        (1e-9, true),
    ] {
        let to = double_reflection(&from, point, v(-1.0, short, 0.0), tol()).unwrap();
        let x = if turned {
            v(-short, -1.0, 0.0)
        } else {
            from.x_axis()
        };
        assert!((to.x_axis() - x).length() < 1e-8, "short by {short:e}");
    }
}

/// Where the second mirror, the new tangent less the reflected old one, is no
/// longer than 0.1 (`<=`), its direction is not trusted and the frame turns with
/// the tangent. The middle tangent has a second mirror of exactly that length.
#[test]
fn a_second_mirror_is_too_short_at_or_below_a_tenth() {
    let from = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap();
    let tilted = |length: f64| {
        let c = 1.0 - length * length / 2.0;
        v(0.0, (1.0 - c * c).sqrt(), c)
    };
    for (after, x) in [
        (tilted(0.1 * (1.0 - 1e-9)), 1.0),
        (v(0.0, 0.099_874_921_777_190_9, 0.995), 1.0),
        (tilted(0.1 * (1.0 + 1e-9)), -1.0),
    ] {
        let to = double_reflection(&from, p(1.0, 0.0, 0.0), after, tol()).unwrap();
        assert!((to.x_axis() - v(x, 0.0, 0.0)).length() < 1e-12, "{after:?}");
    }
}

/// The parameter asked of [`marked`], and the two probes between the sample at
/// 0 and it.
const ASKED: f64 = 0.8;

const PROBES: [f64; 2] = [0.5 * ASKED, ASKED * 0.381_966_011_250_105_1];

/// A line along x, except that at [`ASKED`] and at the two probes the point and
/// tangent are these. No sample or probe of the sampling is at any of them.
fn marked(marks: [(Vector3, Vector3); 3]) -> Custom<impl Fn(f64, usize) -> Vector3> {
    let local = move |u: f64, k: usize| {
        let at = [ASKED, PROBES[0], PROBES[1]].iter().position(|&m| m == u);
        match (at, k) {
            (Some(i), 0) => marks[i].0,
            (Some(i), 1) => marks[i].1,
            (None, 0) => v(u, 0.0, 0.0),
            (None, 1) => v(1.0, 0.0, 0.0),
            _ => v(0.0, 0.0, 0.0),
        }
    };
    Custom {
        origin: p(0.0, 0.0, 0.0),
        domain: ParameterRange::new(0.0, 4.0).unwrap(),
        local,
    }
}

/// The step through a probe is taken where the point asked is within the linear
/// tolerance of the sample (`<=`) and a probe is farther than that (`<`), and it
/// goes through the farthest probe.
#[test]
fn the_step_round_an_excursion_is_through_the_farthest_probe_past_the_tolerance() {
    let linear = tol().linear();
    let target = v(1.0, 0.5, 0.5);
    let tangents = [v(1.0, 1.0, 0.0), v(1.0, 0.0, 1.0)];
    let start = v(0.0, 1.0, 0.0);
    // The distances from the sample of the point asked and of the two probes,
    // and the probe the step goes through.
    let cases = [
        (linear, [1.0, 0.0], Some(0)),
        (linear.next_up(), [1.0, 0.0], None),
        (0.0, [linear, 0.0], None),
        (0.0, [linear.next_up(), 0.0], Some(0)),
        (0.0, [0.0, linear], None),
        (0.0, [0.0, linear.next_up()], Some(1)),
        (0.0, [1.0, 2.0 * linear], Some(0)),
        (0.0, [2.0 * linear, 1.0], Some(1)),
    ];
    for (asked, away, through) in cases {
        let offsets = [v(0.0, away[0], 0.0), v(0.0, 0.0, away[1])];
        let point = v(asked, 0.0, 0.0);
        let path = marked([
            (point, target),
            (offsets[0], tangents[0]),
            (offsets[1], tangents[1]),
        ]);
        let rule = FrameRule::RotationMinimising { start };
        let frames = PathFrames::new(&path, rule, tol()).unwrap();
        assert_eq!(frames.samples()[1], 1.0);
        let first = frames.frame_at(0.0).unwrap();
        let carried = |from: &Frame, to: Vector3, tangent: Vector3| {
            double_reflection(from, p(to.x, to.y, to.z), tangent, tol()).unwrap()
        };
        let ways = [
            carried(&first, point, target),
            carried(&carried(&first, offsets[0], tangents[0]), point, target),
            carried(&carried(&first, offsets[1], tangents[1]), point, target),
        ];
        let expected = ways[through.map_or(0, |i| i + 1)].x_axis();
        let got = frames.frame_at(ASKED).unwrap().x_axis();
        let what = format!("{asked:e} {away:?}");
        assert!(angle(got, expected) < 1e-12, "{what}");
        assert!(
            ways.iter().any(|f| angle(f.x_axis(), expected) > 1e-3),
            "{what}: no other way differs"
        );
    }
}
