//! The rules of one step of a path's frames: when a chord or a second mirror
//! gives a direction, which point a step goes through where they do not, and
//! which steps the sampling accepts.
//!
//! The paths here are given point by point, so that each case puts one length
//! at its threshold.

use crate::path_frames_support::{Custom, angle, p, tol, v};
use geometry::{Curve, Frame, ParameterRange, Point3, Vector3};
use rcad_construct::{FrameRule, PathFrames, double_reflection};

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

/// [`tilted`], with a difference whose length is `length` to the last bit.
fn exactly_tilted(from: Vector3, to: Vector3, length: f64) -> Vector3 {
    let near = tilted(from, to, length);
    let ulp = near.dot(to).next_up() - near.dot(to);
    (-32..=32)
        .map(|k| near + to * (f64::from(k) * ulp))
        .find(|t| (t.normalized().unwrap() - from).length() == length)
        .unwrap()
}

/// Second mirrors just under, at and just over a tenth, and whether the step is
/// firm.
fn tenths(from: Vector3, to: Vector3) -> [(Vector3, bool); 3] {
    [
        (tilted(from, to, 0.1 * (1.0 - 1e-9)), false),
        (exactly_tilted(from, to, 0.1), false),
        (tilted(from, to, 0.1 * (1.0 + 1e-9)), true),
    ]
}

/// The lengths of a chord that, times a second mirror of one over `share`, a
/// power of two, are an ulp under, at and an ulp over the linear tolerance, and
/// whether the step has a direction.
fn chords(share: f64) -> [(f64, bool); 3] {
    let at = tol().linear() * share;
    [(at.next_down(), false), (at, false), (at.next_up(), true)]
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
/// else to step from or the sample after. The second mirror here is so long that
/// the tolerance it has to pass with the chord is far below.
#[test]
fn a_chord_may_be_rounding_at_or_below_the_linear_tolerance() {
    let linear = tol().linear();
    let (s, c) = 1.5f64.sin_cos();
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
    assert!(mirror_length(X, after, v(0.0, 0.0, 1.0)) > 1.3);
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

/// The frame at [`ASKED`] of a path that stays at `origin` until then and comes
/// there by `chord`, to the tangent `after`.
#[track_caller]
fn asked_from(origin: Point3, chord: Vector3, after: Vector3) -> Frame {
    let mut path = marked(waiting, vec![(ASKED, (chord, after))]);
    path.origin = origin;
    let frames = frames_of(&path);
    assert_eq!(frames.samples()[1], 1.0);
    frames.frame_at(ASKED).unwrap()
}

/// Checks that the step used `chord`, or the sum of the tangents in its place.
#[track_caller]
fn assert_used(to: &Frame, chord: Vector3, after: Vector3, used: bool, what: &str) {
    let by_chord = reflected(first().x_axis(), X, after, chord);
    let by_sum = reflected(first().x_axis(), X, after, X + after);
    assert!(angle(by_chord, by_sum) > 1e-3, "{what}");
    let expected = if used { by_chord } else { by_sum };
    assert!(angle(to.x_axis(), expected) < 1e-12, "{what}");
}

/// A chord along the sum of the tangents that may be only rounding, 1e-12 long at
/// a coordinate of 1024, is used only while the tangents are at most a tenth apart
/// (`<=`).
#[test]
fn a_rounding_chord_along_the_tangents_is_used_up_to_a_tenth_between_them() {
    let y = v(0.0, 1.0, 0.0);
    let chord = v(0.96, 0.0, 0.04) * 1e-12;
    for (after, used) in [
        (tilted(X, y, 0.1 * (1.0 - 1e-9)), true),
        (exactly_tilted(X, y, 0.1), true),
        (tilted(X, y, 0.1 * (1.0 + 1e-9)), false),
    ] {
        let to = asked_from(p(0.0, -1024.0, 0.0), chord, after);
        assert_used(&to, chord, after, used, &format!("{after:?}"));
    }
}

/// With tangents farther apart, a chord along their sum is used only if it is
/// longer (`>`) than 1000 times the rounding of the largest coordinate, whichever
/// that is.
#[test]
fn a_short_chord_round_a_bend_is_used_only_if_it_is_longer_than_its_rounding() {
    let after = v(0.6, 0.8, 0.0);
    // 7, 24 and 25 make a right angle, so the length is exact.
    let chord = v(24.0, 0.0, 7.0) * (40.0 * 1024.0 * f64::EPSILON);
    assert_eq!(chord.length(), 1e3 * f64::EPSILON * 1024.0);
    let at = 1024.0f64;
    for (origin, used) in [
        (p(0.0, at.next_down(), 0.0), true),
        (p(0.0, at, 0.0), false),
        (p(0.0, at.next_up(), 0.0), false),
        (p(0.0, -at.next_down(), 0.0), true),
        (p(0.0, -at, 0.0), false),
        (p(-512.0, 0.0, 0.0), true),
        (p(-2048.0, 0.0, 0.0), false),
        (p(3.0, 0.0, -512.0), true),
        (p(3.0, 0.0, -2048.0), false),
    ] {
        let to = asked_from(origin, chord, after);
        assert_used(&to, chord, after, used, &format!("{origin:?}"));
    }
}

/// The rounding is that of the largest coordinate, not of the point's distance
/// from the origin: here the chord is longer than 1000 roundings of 800 but not
/// of the 1131 that two such coordinates make.
#[test]
fn a_short_chord_round_a_bend_is_measured_against_one_coordinate() {
    let after = v(0.6, 0.8, 0.0);
    let origin = p(800.0, 800.0, 0.0);
    let chord = v(24.0, 0.0, 7.0) * (40.0 * 1024.0 * f64::EPSILON);
    // As the path's points have it, rounded at 800.
    let chord = (origin + chord) - origin;
    let distance = (origin - p(0.0, 0.0, 0.0)).length();
    assert!(chord.length() > 1e3 * f64::EPSILON * 800.0);
    assert!(chord.length() < 1e3 * f64::EPSILON * distance);
    let to = asked_from(origin, chord, after);
    assert_used(&to, chord, after, true, "two large coordinates");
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

/// Where no way is firm, a step still has a direction while its chord times its
/// second mirror is longer than the linear tolerance (`>`): the step from the
/// sample before, whose chord is square to the tangents here and flips `x`.
/// Else the frame takes the smallest rotation, however long the chord.
#[test]
fn a_short_mirror_has_a_direction_only_with_a_chord_long_enough() {
    let (y, z) = (v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let after = exactly_tilted(X, y, 0.0625);
    for (length, used) in chords(16.0) {
        let to = asked(waiting, vec![(ASKED, (z * length, after))]);
        let turned = reflected(y, X, after, X + after);
        let x = if used { turned * -1.0 } else { turned };
        assert!(angle(to.x_axis(), x) < 1e-9, "chord {length:e}");
    }
    for (mirror, used) in [(0.999e-5, false), (1.001e-5, true)] {
        let to = asked(waiting, vec![(ASKED, (z, tilted(X, y, mirror)))]);
        let x = if used { y * -1.0 } else { y };
        assert!(angle(to.x_axis(), x) < 1e-4, "mirror {mirror:e}");
    }
}

/// So must the step from the sample after, or from a probe, and the step to the
/// probe.
#[test]
fn a_step_through_another_point_is_taken_only_if_it_has_a_direction() {
    let here = Vector3::ZERO;
    let (y, z) = (v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    // From the sample after, along x with the tangent z, back to the first point.
    let tangent = exactly_tilted(z, y, 0.0625);
    for (length, used) in chords(16.0) {
        let nowhere = (here, X);
        let marks = vec![
            (ASKED, (here, tangent)),
            (PROBES[0], nowhere),
            (PROBES[1], nowhere),
            (1.0, (X * length, z)),
        ];
        // The step to the sample after is in the plane square to y.
        let round = reflected(y, z, tangent, X);
        let direct = reflected(y, X, tangent, X + tangent);
        assert!(angle(round, direct) > 1.0);
        let x = if used { round } else { direct };
        let to = asked(moving, marks);
        assert!(angle(to.x_axis(), x) < 1e-12, "after: {length:e}");
    }
    // To a probe along y and back to the first point.
    let target = v(0.0, 0.6, 0.8);
    let tangent = exactly_tilted(X, z, 0.0625);
    for probe in PROBES {
        for (length, used) in chords(16.0) {
            let marks = vec![(ASKED, (here, target)), (probe, (y * length, tangent))];
            let round = reflected(reflected(y, X, tangent, y), tangent, target, y);
            let direct = reflected(y, X, target, X + target);
            assert!(angle(round, direct) > 1e-3);
            let x = if used { round } else { direct };
            let to = asked(waiting, marks);
            assert!(angle(to.x_axis(), x) < 1e-12, "{probe}: {length:e}");
        }
    }
}

/// The step from the sample before is one of the ways: it is taken while its
/// second mirror, 0.05 here, is the longest, though it is not firm. The sample
/// after is at the point asked, so that the step from it has no direction.
#[test]
fn the_step_from_the_sample_before_counts_among_the_others() {
    let (y, z) = (v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0));
    let after = tilted(X, z, 0.05);
    let through = z * 3.0;
    for (out, direct) in [(0.02, true), (0.08, false)] {
        let tangent = tilted(X, y, out);
        let marks = vec![
            (ASKED, (y, after)),
            (PROBES[0], (through, tangent)),
            (1.0, (y, tilted(X, z, 0.3))),
        ];
        let by_probe = reflected(
            reflected(y, X, tangent, through),
            tangent,
            after,
            y - through,
        );
        let by_chord = reflected(y, X, after, y);
        assert!(angle(by_probe, by_chord) > 0.1);
        assert!((mirror_length(X, after, y) - 0.05).abs() < 1e-12);
        let back = mirror_length(tangent, after, y - through);
        assert_eq!(out.min(back) < 0.05, direct);
        let x = if direct { by_chord } else { by_probe };
        let to = asked(waiting, marks);
        assert!(angle(to.x_axis(), x) < 1e-12, "{out}");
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

/// A step whose second mirror is longer than a tenth is halved too unless its
/// chord times that mirror is longer than the linear tolerance.
#[test]
fn a_step_with_a_chord_too_short_for_its_mirror_is_halved() {
    let y = v(0.0, 1.0, 0.0);
    let tangent = exactly_tilted(X, y, 0.5);
    for (length, firm) in chords(2.0) {
        let path = marked(moving, vec![(1.0, (y * length, tangent))]);
        assert_eq!(steps(&path) == 4, firm, "{length:e}");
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
