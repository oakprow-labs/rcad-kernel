//! The rules of one step of a path's frames: when a chord or a second mirror
//! gives a direction, which point a step goes through where they do not, and
//! which steps the sampling accepts.
//!
//! The paths here are given point by point, so that each case puts one length
//! at its threshold.

use crate::path_frames_support::{Custom, angle, p, tol, v};
use construct::{FrameRule, PathFrames, double_reflection};
use geometry::{Curve, Frame, ParameterRange, Vector3};

/// The parameter asked of a path, inside its first step `[0, 1]`, and the two
/// probes between the sample at 0 and it. No probe of the sampling is at them.
const ASKED: f64 = 0.8;
const PROBES: [f64; 2] = [0.5 * ASKED, ASKED * 0.381_966_011_250_105_1];

/// An offset and a tangent.
type Mark = (Vector3, Vector3);

const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);

/// Over `[0, 4]` with its first tangent along x: at these parameters the offset
/// and tangent given, and elsewhere a point along x with the tangent x.
fn marked(
    along: fn(f64) -> f64,
    marks: Vec<(f64, Mark)>,
) -> Custom<impl Fn(f64, usize) -> Vector3> {
    let local = move |u: f64, k: usize| {
        let mark = marks.iter().find(|(at, _)| *at == u);
        match (mark, k) {
            (Some((_, (offset, _))), 0) => *offset,
            (Some((_, (_, tangent))), 1) => *tangent,
            (None, 0) => X * along(u),
            (None, 1) => X,
            _ => Vector3::ZERO,
        }
    };
    Custom {
        origin: p(0.0, 0.0, 0.0),
        domain: ParameterRange::new(0.0, 4.0).unwrap(),
        local,
    }
}

/// Moves on evenly, so that the sample after the first is one away from it.
fn moving(u: f64) -> f64 {
    u
}

/// Stays at the first point until the sample after it.
fn waiting(u: f64) -> f64 {
    (u - 1.0).max(0.0)
}

fn frames_of(path: &dyn Curve) -> PathFrames<'_> {
    let start = v(0.0, 1.0, 0.0);
    PathFrames::new(path, FrameRule::RotationMinimising { start }, tol()).unwrap()
}

/// The frame at [`ASKED`] of a path whose sample after 0 is at 1.
#[track_caller]
fn asked(along: fn(f64) -> f64, marks: Vec<(f64, Mark)>) -> Frame {
    let path = marked(along, marks);
    let frames = frames_of(&path);
    assert_eq!(frames.samples()[1], 1.0);
    frames.frame_at(ASKED).unwrap()
}

/// The frame at 0 of every path here: `x` along y and `z` along x.
fn first() -> Frame {
    Frame::new(p(0.0, 0.0, 0.0), X, v(0.0, 1.0, 0.0), tol()).unwrap()
}

fn reflect(a: Vector3, mirror: Vector3) -> Vector3 {
    a - mirror * (2.0 * a.dot(mirror) / mirror.dot(mirror))
}

/// `x` after the two reflections of a step, `mirror` being the first one's.
fn reflected(x: Vector3, before: Vector3, after: Vector3, mirror: Vector3) -> Vector3 {
    reflect(reflect(x, mirror), after - reflect(before, mirror))
}

/// The length of the second mirror of a step.
fn mirror_length(before: Vector3, after: Vector3, chord: Vector3) -> f64 {
    (after - reflect(before, chord)).length()
}

/// The unit vector `from` turned towards `to`, square to it, until the two are
/// `length` apart.
fn tilted(from: Vector3, to: Vector3, length: f64) -> Vector3 {
    let c = 1.0 - length * length / 2.0;
    from * c + to * (1.0 - c * c).sqrt()
}

/// Second mirrors just under, at and just over a tenth, and whether the step is
/// firm.
fn tenths(from: Vector3, to: Vector3) -> [(Vector3, bool); 3] {
    let exact = from * 0.995 + to * 0.099_874_921_777_190_9;
    assert_eq!((exact.normalized().unwrap() - from).length(), 0.1);
    [
        (tilted(from, to, 0.1 * (1.0 - 1e-9)), false),
        (exact, false),
        (tilted(from, to, 0.1 * (1.0 + 1e-9)), true),
    ]
}

/// The public step is the two reflections, whatever the length of its chord.
#[test]
fn double_reflection_uses_a_chord_however_short() {
    let from = first();
    let after = v(0.3f64.cos(), 0.3f64.sin(), 0.0);
    for length in [1.0, tol().linear(), 1e-12] {
        let chord = v(0.0, 0.0, length);
        let to = double_reflection(&from, from.origin() + chord, after, tol()).unwrap();
        let x = reflected(from.x_axis(), X, after, chord);
        assert!((to.x_axis() - x).length() < 1e-12, "{length:e}");
        assert!((x - v(-0.3f64.sin(), 0.3f64.cos(), 0.0)).length() > 1.9);
    }
}

/// A chord square to the two tangents flips `x`, unless it may be only rounding:
/// at the linear tolerance and below it (`<=`), whether the path has nowhere
/// else to step from or the sample after.
#[test]
fn a_chord_may_be_rounding_at_or_below_the_linear_tolerance() {
    let linear = tol().linear();
    let (s, c) = 0.3f64.sin_cos();
    let after = v(c, s, 0.0);
    let turned = v(-s, c, 0.0);
    for along in [waiting, moving] {
        for (length, x) in [
            (0.0, turned),
            (linear.next_down(), turned),
            (linear, turned),
            (linear.next_up(), turned * -1.0),
        ] {
            let chord = v(0.0, 0.0, length);
            let to = asked(along, vec![(ASKED, (chord, after))]);
            assert!(angle(to.x_axis(), x) < 1e-4, "chord {length:e}");
        }
    }
    assert!(mirror_length(X, after, v(0.0, 0.0, 1.0)) > 0.29);
}

/// A short chord that lies along the sum of the tangents, as far as they differ,
/// is used; one farther off is replaced by the sum.
#[test]
fn a_short_chord_is_used_only_while_it_lies_along_the_tangents() {
    let after = v(0.1f64.cos(), 0.1f64.sin(), 0.0);
    let sum = X + after;
    let along = sum.normalized().unwrap();
    let limit = (after - X).length();
    for (share, used) in [(0.999_999, true), (1.000_001, false)] {
        let chord = (along + v(0.0, 0.0, limit * share)) * 1e-6;
        let to = asked(waiting, vec![(ASKED, (chord, after))]);
        let by_chord = reflected(first().x_axis(), X, after, chord);
        let by_sum = reflected(first().x_axis(), X, after, sum);
        assert!(angle(by_chord, by_sum) > 1e-3);
        let expected = if used { by_chord } else { by_sum };
        assert!(angle(to.x_axis(), expected) < 1e-12, "share {share}");
    }
}

/// Where the chord is only rounding, or zero, the frame takes the smallest
/// rotation from the old tangent to the new one, at every angle between them
/// short of a reversal.
#[test]
fn a_rounding_chord_turns_the_frame_with_the_tangent() {
    for length in [0.0, 1e-12] {
        for turn in [0.3, 1.5, std::f64::consts::FRAC_PI_2, 1.6, 2.5, 3.1] {
            let (s, c) = f64::sin_cos(turn);
            let mark = (v(0.0, 0.0, length), v(c, s, 0.0));
            let to = asked(waiting, vec![(ASKED, mark)]);
            let off = (to.x_axis() - v(-s, c, 0.0)).length();
            assert!(off < 1e-12, "{length:e}, {turn}");
        }
    }
}

/// The sum of two tangents that are all but reversed is only rounding: up to a
/// length of the angular tolerance (`<=`) the frame keeps its `x`.
#[test]
fn a_reversal_is_up_to_the_angular_tolerance() {
    let angular = tol().angular();
    for (short, turned) in [
        (0.0, false),
        (angular.next_down(), false),
        (angular, false),
        (angular.next_up(), true),
        (1e-9, true),
    ] {
        let mark = (v(0.0, 0.0, 1e-12), v(-1.0, short, 0.0));
        let to = asked(waiting, vec![(ASKED, mark)]);
        let x = if turned {
            v(-short, -1.0, 0.0)
        } else {
            first().x_axis()
        };
        assert!((to.x_axis() - x).length() < 1e-8, "short by {short:e}");
    }
}

/// A step from the sample before is taken only if its second mirror is longer
/// than a tenth (`>`). Else the frame comes from the sample after here.
#[test]
fn a_second_mirror_is_too_short_at_or_below_a_tenth() {
    let point = v(0.0, 1.0, 0.0);
    for (after, firm) in tenths(X, v(0.0, 0.0, 1.0)) {
        let mark = (point, after);
        let from = if firm {
            first()
        } else {
            Frame::new(p(1.0, 0.0, 0.0), X, first().x_axis(), tol()).unwrap()
        };
        let chord = p(0.0, 1.0, 0.0) - from.origin();
        let x = reflected(from.x_axis(), X, after, chord);
        let to = asked(moving, vec![(ASKED, mark)]);
        assert!(angle(to.x_axis(), x) < 1e-12, "{after:?}");
        let direct = reflected(first().x_axis(), X, after, point);
        assert_eq!(angle(direct, x) > 1e-3, !firm);
    }
}

/// The step from the sample after, or from a probe, must have a second mirror
/// longer than a tenth too (`>`), and so must the step to the probe.
#[test]
fn a_step_through_another_point_is_taken_only_if_it_is_firm() {
    let here = Vector3::ZERO;
    let (y, z) = (v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    // From the sample after, at x with the tangent z, back to the first point.
    for (tangent, firm) in tenths(z, y) {
        let nowhere = (here, X);
        let marks = vec![
            (ASKED, (here, tangent)),
            (PROBES[0], nowhere),
            (PROBES[1], nowhere),
            (1.0, (X, z)),
        ];
        // The step to the sample after is in the plane square to y.
        let round = reflected(y, z, tangent, X);
        let direct = reflected(y, X, tangent, X + tangent);
        assert!(angle(round, direct) > 1.0);
        let x = if firm { round } else { direct };
        let to = asked(moving, marks);
        assert!(angle(to.x_axis(), x) < 1e-12, "after: {tangent:?}");
    }
    // To a probe at y and back to the first point.
    let target = v(0.0, 0.6, 0.8);
    for probe in PROBES {
        for (tangent, firm) in tenths(X, z) {
            let marks = vec![(ASKED, (here, target)), (probe, (y, tangent))];
            let round = reflected(reflected(y, X, tangent, y), tangent, target, y);
            let direct = reflected(y, X, target, X + target);
            assert!(angle(round, direct) > 1e-3);
            let x = if firm { round } else { direct };
            let to = asked(waiting, marks);
            assert!(angle(to.x_axis(), x) < 1e-12, "{probe}: {tangent:?}");
        }
    }
}

/// Of the sample after and the two probes, the frame comes through the one whose
/// steps have the longest second mirror, the shorter of a probe's two counting;
/// through the first of them on a tie.
#[test]
fn a_step_goes_through_the_point_whose_shorter_mirror_is_longest() {
    let here = Vector3::ZERO;
    let y = first().x_axis();
    let target = v(-1.0, 1.0, 1.0).normalized().unwrap();
    // The second mirrors of the steps to and from each are 1.70 and 1.70, 1.05
    // and 1.05, 1.90 and 0.52, 0.47 and 1.92; from the sample after, 0.92.
    let best = (v(-2.0, -2.0, 1.0), v(0.0, 0.0, -1.0));
    let good = (v(2.0, -1.0, 2.0), v(0.0, 1.0, 0.0));
    let short_out = (v(-2.0, 0.0, 1.0), v(1.0, 1.0, -1.0));
    let short_in = (v(-2.0, -2.0, 1.0), v(0.0, -1.0, 0.0));
    let flat = v(-0.6, 0.0, 0.8);
    let left = (v(-2.0, -2.0, 1.0), v(0.0, -0.6, 0.8));
    let right = (v(-2.0, 2.0, 1.0), v(0.0, 0.6, 0.8));
    let way = |target: Vector3, (point, tangent): Mark| {
        let tangent = tangent.normalized().unwrap();
        let x = reflected(y, X, tangent, point);
        reflected(x, tangent, target, point)
    };
    let from_after = |target: Vector3| reflected(y, X, target, X);
    type Along = fn(f64) -> f64;
    let cases: [(Along, Vector3, [Mark; 2], Vector3); 9] = [
        (moving, target, [short_out, short_in], from_after(target)),
        (moving, target, [best, short_out], way(target, best)),
        (moving, target, [short_out, best], way(target, best)),
        (moving, target, [best, good], way(target, best)),
        (moving, target, [good, best], way(target, best)),
        (
            waiting,
            target,
            [short_out, short_in],
            way(target, short_out),
        ),
        (
            waiting,
            target,
            [short_in, short_out],
            way(target, short_out),
        ),
        (waiting, flat, [left, right], way(flat, left)),
        (waiting, flat, [right, left], way(flat, right)),
    ];
    for (k, (along, target, probes, x)) in cases.into_iter().enumerate() {
        let marks = vec![
            (ASKED, (here, target)),
            (PROBES[0], probes[0]),
            (PROBES[1], probes[1]),
        ];
        let to = asked(along, marks);
        assert!(angle(to.x_axis(), x) < 1e-12, "case {k}");
        let ways = [
            from_after(target),
            way(target, probes[0]),
            way(target, probes[1]),
        ];
        let apart = ways.iter().filter(|&&other| angle(other, x) > 1e-3).count();
        assert_eq!(apart, 2, "case {k}: another way gives the same");
    }
}

fn steps(path: &dyn Curve) -> usize {
    frames_of(path).samples().len() - 1
}

/// The sampling halves a step whose second mirror is not longer than a tenth
/// (`<=`), though two steps through its probes agree with it, as on any plane
/// path.
#[test]
fn a_step_with_a_short_mirror_is_halved() {
    let y = v(0.0, 1.0, 0.0);
    for (tangent, firm) in tenths(X, y) {
        let path = marked(moving, vec![(1.0, (y, tangent))]);
        assert_eq!(steps(&path) == 4, firm, "{tangent:?}");
    }
}

/// A step with no second mirror is not accepted for having its probes at its
/// start: its end must be there too.
#[test]
fn a_step_that_leaves_at_its_end_is_halved() {
    let y = v(0.0, 1.0, 0.0);
    assert_eq!(steps(&marked(waiting, vec![])), 4);
    assert!(steps(&marked(waiting, vec![(1.0, (y, X))])) > 4);
}

/// A probe at the start or the end of a step, with another tangent, is no sign
/// that the step is right: the path has come back there in between.
#[test]
fn a_probe_at_an_end_of_a_step_does_not_confirm_it() {
    let turned = v(0.3f64.cos(), 0.3f64.sin(), 0.0);
    assert_eq!(steps(&marked(moving, vec![])), 4);
    for end in [Vector3::ZERO, X] {
        let path = marked(moving, vec![(0.5, (end, turned))]);
        assert!(steps(&path) > 4, "{end:?}");
    }
}
