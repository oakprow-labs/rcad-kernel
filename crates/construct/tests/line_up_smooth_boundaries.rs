//! `line_up_sections` on closed sections of one segment (3.6): the thresholds of the start move,
//! each tried at the value the library itself reports, one ulp under it and one ulp over it.
//!
//! Every threshold here is read from the library, not computed by the test, because the point
//! the start moves to is found by Newton's method and is not known to the bit:
//!
//! * move needed: `B(t1).distance(P0) >= linear` moves (equal moves). `t1` is read from the
//!   `Parameter(t1)` of a run with a small tolerance, and the distance is then computed exactly
//!   as the plan says, with `point_at` and the distance of two points (`dist`);
//! * ambiguity: `|d2 - d1| < linear` and `|B(t2) - B(t1)| >= linear`. `difference` is read from
//!   `AmbiguousStart`; at `linear == difference` the pair is not ambiguous. `first` and `second`
//!   are read from it too, and `|B(second) - B(first)|` computed with `point_at`;
//! * crease: `with_start`'s `angle >= angular` is a crease and leaves the section unchanged. The
//!   angle is read from `with_start`'s own `Crease` error, and the `with_start` call itself is
//!   asserted to fail (or not) as expected first.
//!
//! Section 0 is a plain closed polygon of one segment; section 1 is lifted by 1 and starts
//! elsewhere. The target of the nearest-point search is `T = a0 + (cB - cA)`, `a0` the first
//! control point of section 0 and `cA`, `cB` the centres of the two (D7): for a section 1 with
//! the same centre as section 0 lifted, `T` is `a0` lifted.
//!
//! Where a fixture has a start `P0` that is itself a foot of the nearest-point search, it would
//! sit at the very threshold; the starts below are placed so that the closed curve has no
//! minimum there (the distance is decreasing through `P0`), which is what a closed curve's start
//! is: a start, not an end.

use crate::common::section_limits::*;
use crate::common::sections::conic_section;
use nurbs::{NurbsCurve, NurbsError};
use rcad_construct::{ConstructError, LinedUp, SectionChange, StartMove};

fn parameter_of(lined: &LinedUp) -> f64 {
    assert!(!lined.changes[1].turned);
    match lined.changes[1].start {
        StartMove::Parameter(t) => t,
        other => panic!("expected Parameter, got {other:?}"),
    }
}

fn moved_to(t: f64) -> SectionChange {
    SectionChange::new(false, StartMove::Parameter(t))
}

// ---------------------------------------------------------------- the start move: `>= linear`
// Section 0: the rectangle (+-4, +-1) at z = 0, starting in the middle of its top leg (0, 1, 0).
// Section 1: the same rectangle at z = 1, starting at (shift, 1, 1): `T = (0, 1, 1)`, on the
// top leg, `shift` from the start. The nearest point is at about `shift`, and the closed curve
// is smooth at the start.

fn plain_a() -> Section {
    polyline_segment(&[
        [0.0, 1.0, 0.0],
        [-4.0, 1.0, 0.0],
        [-4.0, -1.0, 0.0],
        [4.0, -1.0, 0.0],
        [4.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
    ])
}

/// As `plain_a`, lifted to z = 1 and starting at `(shift, 1, 1)`. `bend` lifts the point before
/// the closing joint by that much in y, which makes a crease there of about `bend / 3.5` radians.
fn mover_bent(shift: f64, bend: f64) -> Section {
    polyline_segment(&[
        [shift, 1.0, 1.0],
        [-4.0, 1.0, 1.0],
        [-4.0, -1.0, 1.0],
        [4.0, -1.0, 1.0],
        [4.0, 1.0 + bend, 1.0],
        [shift, 1.0, 1.0],
    ])
}

fn mover(shift: f64) -> Section {
    mover_bent(shift, 0.0)
}

#[test]
fn a_move_of_exactly_the_linear_tolerance_moves_and_one_ulp_less_than_it_does_not() {
    // `B(t1).distance(P0) >= linear` moves.
    for shift in [0.5, pow2(-10)] {
        let sections = vec![plain_a(), mover(shift)];
        let b = &sections[1][0];

        // Read t1 with a tolerance far below the move.
        let t1 = parameter_of(&run_default(&sections).unwrap());
        let domain = b.domain();
        assert!(domain.start() < t1 && t1 < domain.end(), "t1 = {t1}");
        let p0 = b.control_points()[0];
        let d = dist(b.point_at(t1).unwrap(), p0);
        assert!(
            (d - shift).abs() < 1e-9,
            "the fixture should move by about {shift}, moves by {d}"
        );

        // linear == d: moves, to the same t1 (the search does not depend on the tolerance).
        for linear in [d, down(d)] {
            let lined = run(&sections, linear, ANGULAR).unwrap();
            assert_eq!(
                lined.changes[1],
                moved_to(t1),
                "shift {shift}, linear {linear:e}"
            );
            let moved = &lined.sections[1][0];
            assert_eq!(
                (moved.domain().start(), moved.domain().end()),
                (domain.start(), domain.end()),
                "the domain is unchanged"
            );
            assert!(
                dist(
                    moved.point_at(domain.start()).unwrap(),
                    b.point_at(t1).unwrap()
                ) < 1e-12,
                "the moved curve starts where the old one was at t1"
            );
        }

        // linear one ulp over d: `d < linear`, no move needed; the curve comes back bit for bit.
        let lined = run(&sections, up(d), ANGULAR).unwrap();
        assert_eq!(lined.changes[1], UNCHANGED, "shift {shift}");
        assert_eq!(lined.sections[1], sections[1], "shift {shift}");
    }
}

#[test]
fn the_nearest_point_does_not_depend_on_the_tolerance() {
    let sections = vec![plain_a(), mover(0.5)];
    let t1 = parameter_of(&run_default(&sections).unwrap());
    for linear in [pow2(-40), pow2(-20), 0.25] {
        for angular in [ANGULAR, 1e-6] {
            let lined = run(&sections, linear, angular).unwrap();
            assert_eq!(lined.changes[1], moved_to(t1), "linear {linear:e}");
        }
    }
}

// ---------------------------------------------------------------- a knot beside it: `< linear / 8`
// `plain_a` against the same rectangle with more points on its top leg. `T = (0, 1, 1)`, so a
// point at `(side, 1, 1)` is about `|side|` from the nearest point.

/// As `mover(2.0)`, with a knot at each `side` of the top leg, in order.
fn mover_with_knots(sides: &[f64]) -> Section {
    let mut points = vec![[2.0, 1.0, 1.0]];
    points.extend(sides.iter().map(|&side| [side, 1.0, 1.0]));
    points.extend([
        [-4.0, 1.0, 1.0],
        [-4.0, -1.0, 1.0],
        [4.0, -1.0, 1.0],
        [4.0, 1.0, 1.0],
        [2.0, 1.0, 1.0],
    ]);
    polyline_segment(&points)
}

#[test]
fn the_start_goes_to_a_knot_nearer_than_an_eighth_of_the_linear_tolerance() {
    // `B(knot).distance(B(t1)) < linear / 8` starts at the knot, before `t1` or after it.
    for side in [pow2(-10), -pow2(-10)] {
        let sections = vec![plain_a(), mover_with_knots(&[side])];
        let b = &sections[1][0];
        let t1 = parameter_of(&run_default(&sections).unwrap());
        let knot = b.knots().as_slice()[2];
        assert_eq!(t1 > knot, side > 0.0, "t1 = {t1}");
        let d = dist(b.point_at(knot).unwrap(), b.point_at(t1).unwrap());
        assert!((d - side.abs()).abs() < 1e-9, "{d}");
        for (eighth, start) in [(down(d), t1), (d, t1), (up(d), knot)] {
            let linear = 8.0 * eighth;
            let lined = run(&sections, linear, ANGULAR).unwrap();
            assert_eq!(lined.changes[1], moved_to(start), "{side} {linear:e}");
        }
    }
}

#[test]
fn the_start_goes_to_the_nearer_of_two_knots() {
    let (near, far) = (pow2(-15), pow2(-14));
    for (sides, nearer) in [([far, -near], 1), ([near, -far], 0)] {
        let sections = vec![plain_a(), mover_with_knots(&sides)];
        let knots = &sections[1][0].knots().as_slice()[2..4];
        let lined = run(&sections, pow2(-10), ANGULAR).unwrap();
        assert_eq!(lined.changes[1], moved_to(knots[nearer]), "{sides:?}");
    }
}

/// The ends of a curve that closes with a gap are not one place: the nearest point is 1.05
/// tolerances from the start and 0.1 from the end, and the start moves to it.
#[test]
fn the_start_does_not_go_to_the_end_of_the_curve() {
    let linear = pow2(-10);
    let (start, end) = (-1.05 * linear, -0.1 * linear);
    let gapped = polyline_segment(&[
        [start, 1.0, 1.0],
        [-4.0, 1.0, 1.0],
        [-4.0, -1.0, 1.0],
        [4.0, -1.0, 1.0],
        [4.0, 1.0, 1.0],
        [end, 1.0, 1.0],
    ]);
    let last = gapped[0].domain().end();
    let t = parameter_of(&run(&[plain_a(), gapped], linear, ANGULAR).unwrap());
    assert!(last - 1e-3 < t && t < last, "{t}");
}

// ---------------------------------------------------------------- the crease: `angle >= angular`
// The closing joint of section 1 has a crease of `angle`. `with_start` refuses a crease when
// `angle >= angular`; line_up_sections then leaves the section as it is (a crease fixes the
// start). One ulp over, `with_start` accepts it and the start moves.

#[test]
fn a_crease_at_exactly_the_angular_tolerance_leaves_the_start_and_one_ulp_over_it_moves_it() {
    let sections = vec![plain_a(), mover_bent(0.5, pow2(-12))];
    let b = &sections[1][0];

    // The P4-2 call itself: what `with_start` says at the default tolerance.
    let angle = match b.with_start(1.5, tol(LINEAR, ANGULAR)) {
        Err(NurbsError::Crease { angle }) => angle,
        other => panic!("with_start should find a crease, got {other:?}"),
    };
    assert!(angle > ANGULAR && angle < 1e-3, "angle {angle:e}");
    // Its rule: refused at `angular == angle` (`>=`), accepted one ulp over it, refused one under.
    assert!(matches!(
        b.with_start(1.5, tol(LINEAR, angle)),
        Err(NurbsError::Crease { .. })
    ));
    assert!(b.with_start(1.5, tol(LINEAR, up(angle))).is_ok());
    assert!(matches!(
        b.with_start(1.5, tol(LINEAR, down(angle))),
        Err(NurbsError::Crease { .. })
    ));

    // The crease decides: at the angle, and under it, the section is unchanged ...
    for angular in [angle, down(angle), ANGULAR] {
        let lined = run(&sections, LINEAR, angular).unwrap();
        assert_eq!(lined.changes[1], UNCHANGED, "angular {angular:e}");
        assert_eq!(lined.sections[1], sections[1], "angular {angular:e}");
    }
    // ... and one ulp over it, the start moves.
    let lined = run(&sections, LINEAR, up(angle)).unwrap();
    let t = parameter_of(&lined);
    assert!(b.domain().start() < t && t < b.domain().end());
    assert_ne!(lined.sections[1], sections[1]);
}

// ---------------------------------------------------------------- rounding at the joint: `<`
// Far from the origin, rounding alone turns the tangents at the closing joint by more than the
// angular tolerance. An angle under 64 roundings of the largest coordinate over the shorter leg
// there is no crease, and the start moves.

/// `section`, moved by `off` along each axis.
fn far(section: &Section, off: f64) -> Section {
    let curve = &section[0];
    let points = curve.control_points().iter();
    let points = points.map(|q| pt([q.x + off, q.y + off, q.z + off]));
    let knots = curve.knots().clone();
    vec![NurbsCurve::new(knots, points.collect(), curve.weights().to_vec()).unwrap()]
}

/// The largest coordinate is 2^20 mm and the shorter leg 3.5 mm, so the limit is a bend of
/// 2^-26 mm, to 4 parts in a million.
#[test]
fn a_bend_that_rounding_can_cause_does_not_keep_the_start() {
    let off = pow2(20);
    for (part, rounding) in [(0.5, true), (0.9, true), (1.1, false), (2.0, false)] {
        let mover = far(&mover_bent(0.5, part * pow2(-26)), off);
        assert!(
            matches!(
                mover[0].with_start(1.5, tol(LINEAR, ANGULAR)),
                Err(NurbsError::Crease { .. })
            ),
            "fixture {part}"
        );
        let lined = run_default(&[far(&plain_a(), off), mover]).unwrap();
        assert_eq!(lined.changes[1] != UNCHANGED, rounding, "{part}");
    }
}

/// A leg `<` a hundredth of the linear tolerance does not count: one of 2^-20 mm, 2^20 mm
/// from the origin, would let through an angle of 2^-6.
#[test]
fn a_leg_under_a_hundredth_of_the_linear_tolerance_allows_no_rounding() {
    let (off, leg, ulp) = (pow2(20), pow2(-20), pow2(-32));
    let linear = 100.0 * leg;
    assert_eq!(0.01 * linear, leg);
    for (leg, angle, rounding) in [
        (leg - ulp, 0.015, false),
        (leg, 0.015, true),
        (leg, 0.017, false),
        (leg + ulp, 0.015, true),
    ] {
        let (sin, cos): (f64, f64) = (angle, 1.0);
        let mover = polyline_segment(&[
            [0.5, 1.0, 1.0],
            [-4.0, 1.0, 1.0],
            [-4.0, -1.0, 1.0],
            [4.0, -1.0, 1.0],
            [4.0, 1.0, 1.0],
            [0.5 + leg * cos, 1.0 + leg * sin, 1.0],
            [0.5, 1.0, 1.0],
        ]);
        let sections = [far(&plain_a(), off), far(&mover, off)];
        let lined = run(&sections, linear, ANGULAR).unwrap();
        assert_eq!(lined.changes[1] != UNCHANGED, rounding, "{leg:e} {angle}");
    }
}

/// A bend that rounding can cause is no crease, however far out the section is along one axis.
#[test]
fn a_bend_that_rounding_can_cause_does_not_keep_the_start_far_along_one_axis() {
    let off = pow2(20);
    for axis in 0..3 {
        for (part, rounding) in [(0.5, true), (2.0, false)] {
            let mut by = [0.0; 3];
            by[axis] = off;
            let moved = |section: &Section| {
                let points = section[0].control_points().iter();
                let points = points.map(|q| pt([q.x + by[0], q.y + by[1], q.z + by[2]]));
                let curve = &section[0];
                let curve = NurbsCurve::new(
                    curve.knots().clone(),
                    points.collect(),
                    curve.weights().to_vec(),
                );
                vec![curve.unwrap()]
            };
            let mover = moved(&mover_bent(0.5, part * pow2(-26)));
            let lined = run_default(&[moved(&plain_a()), mover]).unwrap();
            assert_eq!(lined.changes[1] != UNCHANGED, rounding, "{axis} {part}");
        }
    }
}

/// The short leg may be the first one, after the closing joint, as well as the last.
#[test]
fn a_short_first_leg_allows_the_rounding_the_last_one_does() {
    let (off, leg) = (pow2(20), pow2(-20));
    let linear = 100.0 * leg;
    for (angle, rounding) in [(0.015, true), (0.017, false)] {
        let mover = polyline_segment(&[
            [0.5, 1.0, 1.0],
            [0.5 - leg, 1.0 + leg * angle, 1.0],
            [-4.0, 1.0, 1.0],
            [-4.0, -1.0, 1.0],
            [4.0, -1.0, 1.0],
            [4.0, 1.0, 1.0],
            [0.5, 1.0, 1.0],
        ]);
        let sections = [far(&plain_a(), off), far(&mover, off)];
        let lined = run(&sections, linear, ANGULAR).unwrap();
        assert_eq!(lined.changes[1] != UNCHANGED, rounding, "{angle}");
    }
}

#[test]
fn circles_far_from_the_origin_are_started_where_the_one_before_starts() {
    for (radius, off) in [(1.0, 1e5), (1.0, 1e6), (10.0, 1e6), (0.01, 1e3)] {
        let mut creased = 0;
        for k in 1..20 {
            let theta = 0.3 * f64::from(k);
            let second = conic_section([0.0, 0.0, 3.0 * radius], radius, radius, theta);
            let second = far(&second, off);
            let half = second[0].domain().end() / 2.0;
            let found = second[0].with_start(half, tol(LINEAR, ANGULAR));
            creased += u32::from(matches!(found, Err(NurbsError::Crease { .. })));
            let first = far(&conic_section([0.0; 3], radius, radius, 0.0), off);
            let lined = run_default(&[first, second]).unwrap();
            let start = lined.sections[1][0].control_points()[0];
            let expected = [radius + off, off, 3.0 * radius + off];
            assert!(
                dist(start, pt(expected)) < 1e-6,
                "{radius} {off} {theta} {start:?}"
            );
        }
        assert!(creased > 0, "fixture {radius} {off}");
    }
}

// ---------------------------------------------------------------- ambiguity: `|d2 - d1| < linear`
// Section 0: the unit square starting on its right leg at (1, eta, 0), `eta = 2^-19`.
// Section 1: the rectangle (+-4, +-1) at z = 1, starting on its right leg (4, 0.5, 1). `T` is
// (1, eta, 1) up to the centres' rounding, between the top leg (distance 1 - eta) and the
// bottom leg (1 + eta): two minima 2 apart whose distances differ by about 2^-18.

const ETA: f64 = 1.0 / 524288.0; // 2^-19

fn ambiguity_a() -> Section {
    polyline_segment(&[
        [1.0, ETA, 0.0],
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [-1.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
        [1.0, ETA, 0.0],
    ])
}

/// `bend` moves the point before the closing joint in x by that much (a crease there).
fn ambiguity_b(bend: f64) -> Section {
    polyline_segment(&[
        [4.0, 0.5, 1.0],
        [4.0, 1.0, 1.0],
        [-4.0, 1.0, 1.0],
        [-4.0, -1.0, 1.0],
        [4.0 + bend, -1.0, 1.0],
        [4.0, 0.5, 1.0],
    ])
}

/// `(first, second, difference)` of the `AmbiguousStart` of section 1.
fn read_ambiguity(sections: &[Section], linear: f64, angular: f64) -> (f64, f64, f64) {
    match run(sections, linear, angular) {
        Err(ConstructError::AmbiguousStart {
            section: 1,
            first,
            second,
            difference,
        }) => (first, second, difference),
        other => panic!("expected AmbiguousStart at 1, got {other:?}"),
    }
}

#[test]
fn a_difference_of_exactly_the_linear_tolerance_is_not_ambiguous() {
    // Ambiguous only when `|d2 - d1| < linear` (and the points are far enough apart): at
    // linear == difference, and under it, the start is moved to the nearest point; one ulp over,
    // it is refused. The two minima are 2 apart, far over every tolerance used here.
    let sections = vec![ambiguity_a(), ambiguity_b(0.0)];
    let (first, second, difference) = read_ambiguity(&sections, LINEAR, ANGULAR);
    assert!(
        difference > 0.0 && difference < LINEAR,
        "difference {difference:e}"
    );
    assert_ne!(first, second);

    for linear in [difference, down(difference)] {
        let lined = run(&sections, linear, ANGULAR).unwrap();
        let t = parameter_of(&lined);
        assert!(
            t == first || t == second,
            "moved to {t}, minima {first} and {second}"
        );
    }
    for linear in [up(difference), 2.0 * difference] {
        assert_eq!(
            read_ambiguity(&sections, linear, ANGULAR),
            (first, second, difference),
            "linear {linear:e}"
        );
    }
}

#[test]
fn the_ambiguity_is_not_a_function_of_the_angular_tolerance_but_the_crease_goes_first() {
    // The same pair with a crease at the closing joint of section 1: at the default angular the
    // crease fixes the start and the ambiguity is never raised; with the crease allowed
    // (angular over the crease), the ambiguity is.
    let sections = vec![ambiguity_a(), ambiguity_b(pow2(-14))];
    let b = &sections[1][0];
    let angle = match b.with_start(1.5, tol(LINEAR, ANGULAR)) {
        Err(NurbsError::Crease { angle }) => angle,
        other => panic!("with_start should find a crease, got {other:?}"),
    };
    // At the crease angle: still a crease, so unchanged. One ulp over: ambiguous.
    for angular in [ANGULAR, down(angle), angle] {
        let lined = run(&sections, LINEAR, angular).unwrap();
        assert_eq!(lined.changes[1], UNCHANGED, "angular {angular:e}");
        assert_eq!(lined.sections[1], sections[1]);
    }
    assert!(matches!(
        run(&sections, LINEAR, up(angle)).unwrap_err(),
        ConstructError::AmbiguousStart { section: 1, .. }
    ));
}

#[test]
fn as_given_does_not_look_for_an_ambiguous_start() {
    let sections = vec![ambiguity_a(), ambiguity_b(0.0)];
    assert!(matches!(
        run_default(&sections).unwrap_err(),
        ConstructError::AmbiguousStart { section: 1, .. }
    ));
    let lined = run_as_given(&sections, LINEAR, ANGULAR).unwrap();
    assert_eq!(lined.sections, sections);
    assert_eq!(lined.changes, vec![UNCHANGED; 2]);
}

// ---------------------------------------------------------------- ambiguity: the second clause
// `|B(t2) - B(t1)| >= linear` is needed too. Section 1 is a "house": a flat bottom, vertical
// sides, and a roof with an apex at (0, 1, 1), whose two legs slope by m = 2^-11, so the foot of
// the perpendicular from `T` on each roof leg is a little off the apex: two minima, mirror
// images, `p` apart (about 3e-4), with equal distances. Section 0 is the rectangle
// (+-1, +-0.7) starting at the middle of its top leg (0, 0.7, 0): `T` is about (0, 0.7, 1), 0.3
// under the apex.

const LINEAR_HOUSE: f64 = 1.0 / 16384.0; // 2^-14, under p

fn house_a() -> Section {
    polyline_segment(&[
        [0.0, 0.7, 0.0],
        [-1.0, 0.7, 0.0],
        [-1.0, -0.7, 0.0],
        [1.0, -0.7, 0.0],
        [1.0, 0.7, 0.0],
        [0.0, 0.7, 0.0],
    ])
}

fn house_b() -> Section {
    let m = pow2(-11);
    polyline_segment(&[
        [0.0, -1.0, 1.0],
        [4.0, -1.0, 1.0],
        [4.0, 1.0 - 4.0 * m, 1.0],
        [0.0, 1.0, 1.0],
        [-4.0, 1.0 - 4.0 * m, 1.0],
        [-4.0, -1.0, 1.0],
        [0.0, -1.0, 1.0],
    ])
}

#[test]
fn two_minima_exactly_the_linear_tolerance_apart_are_ambiguous_and_one_ulp_less_apart_are_not() {
    // `|B(t2) - B(t1)| >= linear` (and `|d2 - d1| < linear`, here about 1e-16): at linear == p
    // the pair is ambiguous; at the next f64 above p it is not.
    let sections = vec![house_a(), house_b()];
    let (first, second, difference) = read_ambiguity(&sections, LINEAR_HOUSE, ANGULAR);
    let b = &sections[1][0];
    let p = dist(b.point_at(first).unwrap(), b.point_at(second).unwrap());
    assert!((LINEAR_HOUSE..1e-3).contains(&p), "p = {p:e}");
    assert!(difference < LINEAR_HOUSE, "difference {difference:e}");

    // Ambiguous at p and one ulp under it, with the same minima.
    for linear in [p, down(p)] {
        assert_eq!(
            read_ambiguity(&sections, linear, ANGULAR),
            (first, second, difference),
            "linear {linear:e}"
        );
    }
    // One ulp over p: `p < linear`, the two minima count as one place; the start is moved to the
    // nearest of them.
    let lined = run(&sections, up(p), ANGULAR).unwrap();
    let t = parameter_of(&lined);
    assert!(
        t == first || t == second,
        "moved to {t}, minima {first} and {second}"
    );
}

// ---------------------------------------------------------------- the order of the errors
// On one section: no orientation, then the right angle, then an ambiguous start.
// The ambiguous pair, standing at a right angle: section 0 is the unit square in the plane
// x = 0 starting at (0, 1, eta); section 1 is the rectangle (+-4, +-1) in the plane y = 1,
// starting at (4, 1, 0.5): `T` is (0, 2, eta), the two nearest points are (0, 1, 1) and
// (0, 1, -1) and their distances differ by about 2.7e-6, under 2^-17.

fn square_in_x_plane() -> Section {
    polyline_segment(&[
        [0.0, 1.0, ETA],
        [0.0, 1.0, 1.0],
        [0.0, -1.0, 1.0],
        [0.0, -1.0, -1.0],
        [0.0, 1.0, -1.0],
        [0.0, 1.0, ETA],
    ])
}

fn rectangle_in_y_plane(scale: f64) -> Section {
    scaled(
        &polyline_segment(&[
            [4.0, 1.0, 0.5],
            [4.0, 1.0, 1.0],
            [-4.0, 1.0, 1.0],
            [-4.0, 1.0, -1.0],
            [4.0, 1.0, -1.0],
            [4.0, 1.0, 0.5],
        ]),
        scale,
    )
}

#[test]
fn no_orientation_comes_before_the_right_angle_and_the_right_angle_before_the_ambiguity() {
    // Control: with the lifted section 1 the pair is ambiguous (the same shape, in a plane
    // parallel to section 0's).
    assert!(matches!(
        run_default(&[ambiguity_a(), ambiguity_b(0.0)]).unwrap_err(),
        ConstructError::AmbiguousStart { section: 1, .. }
    ));
    // At a right angle: the right angle is raised, though the start is ambiguous too.
    assert!(matches!(
        run_default(&[square_in_x_plane(), rectangle_in_y_plane(1.0)]).unwrap_err(),
        ConstructError::OrientationsAtRightAngles { section: 1, .. }
    ));
    // Scaled down by 2^20, section 1 has no orientation: that comes first.
    assert!(matches!(
        run_default(&[square_in_x_plane(), rectangle_in_y_plane(pow2(-20))]).unwrap_err(),
        ConstructError::NoOrientation { section: 1, .. }
    ));
    // And section 0 with no orientation, before anything of section 1's.
    assert!(matches!(
        run_default(&[
            scaled(&square_in_x_plane(), pow2(-20)),
            rectangle_in_y_plane(1.0)
        ])
        .unwrap_err(),
        ConstructError::NoOrientation { section: 0, .. }
    ));
}

#[test]
fn the_first_section_in_index_order_wins_among_pass_two_errors() {
    // Section 1 is ambiguous; section 2 would be at a right angle to section 1 as lined up.
    // Section 1 is named.
    let third = stand_up(&ambiguity_b(0.0), 5.0);
    assert!(matches!(
        run_default(&[ambiguity_a(), ambiguity_b(0.0), third]).unwrap_err(),
        ConstructError::AmbiguousStart { section: 1, .. }
    ));
}

// ---------------------------------------------------------------- what is passed through
// `with_start` and `reversed` fail for their own reasons; line_up_sections reports them as
// `Nurbs(_)`, unchanged. Each fixture first asserts that the P4-2 call itself fails as expected.

#[test]
fn reversed_cannot_always_reverse_and_the_turn_reports_it() {
    // Domain [0.5, 3], an interior knot one ulp above 0.5: a + b = 3.5 rounds in the binade of 3,
    // and 3.5 - next_up(0.5) rounds to 3 = b, which is where the last knot is.
    let e = pow2(-20);
    let b = curve_section(
        1,
        vec![0.5, 0.5, up(0.5), 1.0, 1.5, 2.0, 2.5, 3.0, 3.0],
        &[
            [-0.5, 1.0, 1.0],
            [-0.5 + e, 1.0, 1.0],
            [4.0, 1.0, 1.0],
            [4.0, -1.0, 1.0],
            [-4.0, -1.0, 1.0],
            [-4.0, 1.0, 1.0],
            [-0.5, 1.0, 1.0],
        ],
        vec![1.0; 7],
    );
    let direct = b[0].reversed().unwrap_err();
    assert_eq!(
        direct,
        NurbsError::KnotsCollide {
            first: 0.5,
            second: up(0.5)
        }
    );
    // Section 1 runs the other way round (clockwise seen from +z): it is turned, and the turn
    // fails.
    assert_eq!(
        run_default(&[plain_a(), b]).unwrap_err(),
        ConstructError::Nurbs(direct)
    );
}

#[test]
fn with_start_cannot_always_move_the_knots_and_the_move_reports_it() {
    // An interior knot 2^-60 above the start: the knots below the new start are moved up by
    // about 4.9 (b - t1), and 2^-60 is lost against the start's image.
    let e = pow2(-20);
    let kc = |bend: f64| {
        curve_section(
            1,
            vec![0.0, 0.0, pow2(-60), 1.0, 2.0, 3.0, 4.0, 5.0, 5.0],
            &[
                [0.5, 1.0, 1.0],
                [0.5 - e, 1.0, 1.0],
                [-4.0, 1.0, 1.0],
                [-4.0, -1.0, 1.0],
                [4.0, -1.0, 1.0],
                [4.0, 1.0 + bend, 1.0],
                [0.5, 1.0, 1.0],
            ],
            vec![1.0; 7],
        )
    };
    let b = kc(0.0);
    let direct = b[0].with_start(0.11, tol(LINEAR, ANGULAR)).unwrap_err();
    assert_eq!(
        direct,
        NurbsError::KnotsCollide {
            first: 0.0,
            second: pow2(-60)
        }
    );
    assert_eq!(
        run_default(&[plain_a(), b]).unwrap_err(),
        ConstructError::Nurbs(direct)
    );

    // `with_start` looks for a crease before it moves the knots: with a crease at the closing
    // joint the section is unchanged, the collision never reached.
    let creased = kc(pow2(-12));
    assert!(matches!(
        creased[0].with_start(0.11, tol(LINEAR, ANGULAR)),
        Err(NurbsError::Crease { .. })
    ));
    let lined = run_default(&[plain_a(), creased.clone()]).unwrap();
    assert_eq!(lined.changes[1], UNCHANGED);
    assert_eq!(lined.sections[1], creased);
}

/// A closed quadratic curve whose first two control points are the same point: no tangent at
/// its start.
fn no_tangent_at(z: f64) -> Section {
    curve_section(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0],
        &[
            [0.5, 1.0, z],
            [0.5, 1.0, z],
            [-4.0, 1.0, z],
            [-4.0, -1.0, z],
            [4.0, -1.0, z],
            [4.0, 1.0, z],
            [0.5, 1.0, z],
        ],
        vec![1.0; 7],
    )
}

#[test]
fn a_start_with_no_tangent_cannot_be_moved_and_the_move_reports_it() {
    let b = no_tangent_at(1.0);
    let direct = b[0].with_start(0.5, tol(LINEAR, ANGULAR)).unwrap_err();
    assert!(matches!(direct, NurbsError::UndefinedTangent { .. }));
    assert_eq!(
        run_default(&[plain_a(), b]).unwrap_err(),
        ConstructError::Nurbs(direct)
    );
}

#[test]
fn a_section_that_does_not_need_to_move_never_calls_with_start() {
    // Section 1 is section 0 lifted, starting at the same place: no move is needed, and
    // `with_start` (which would refuse this curve) is not called.
    let (a, b) = (no_tangent_at(0.0), no_tangent_at(1.0));
    assert!(b[0].with_start(0.5, tol(LINEAR, ANGULAR)).is_err());
    let lined = run_default(&[a, b.clone()]).unwrap();
    assert_eq!(lined.changes[1], UNCHANGED);
    assert_eq!(lined.sections[1], b);
}

#[test]
fn weights_too_far_apart_for_the_move_are_reported() {
    // Weights 1, 1.5e154, 1, 1, 1, 1.5e154 on the six control points: the first leg collapses
    // onto its far end and the last onto the start, so the curve is the polygon without its top
    // legs, and the weights scaled to meet at the new start overflow (1.5e154 * 1.5e154 > MAX).
    // Section 0 is the unit square starting at the middle of its bottom leg (0, -1, 0), whose
    // target is the middle of the bottom leg of section 1: the move is to t = 2.5.
    let heavy = curve_section(
        1,
        vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0],
        &[
            [0.5, 1.0, 1.0],
            [-4.0, 1.0, 1.0],
            [-4.0, -1.0, 1.0],
            [4.0, -1.0, 1.0],
            [4.0, 1.0, 1.0],
            [0.5, 1.0, 1.0],
        ],
        vec![1.0, 1.5e154, 1.0, 1.0, 1.0, 1.5e154],
    );
    let a = polyline_segment(&[
        [0.0, -1.0, 0.0],
        [1.0, -1.0, 0.0],
        [1.0, 1.0, 0.0],
        [-1.0, 1.0, 0.0],
        [-1.0, -1.0, 0.0],
        [0.0, -1.0, 0.0],
    ]);
    let direct = heavy[0].with_start(2.5, tol(LINEAR, ANGULAR)).unwrap_err();
    assert_eq!(direct, NurbsError::WeightsTooFarApart);
    assert_eq!(
        run_default(&[a, heavy]).unwrap_err(),
        ConstructError::Nurbs(NurbsError::WeightsTooFarApart)
    );
}
