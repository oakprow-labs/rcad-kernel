//! `line_up_sections` on closed sections of two or more segments: the thresholds of Pass 2, each
//! tried exactly at the limit, one ulp under it and one ulp over it, with the rule (`<` or `<=`)
//! stated where it is tried.
//!
//! * No orientation: `|A| < perimeter * linear` is refused; equal is accepted (P4-9's rule).
//!   `area` and `perimeter` are read from the `NoOrientation` error itself, so that the edge is
//!   exact whatever the quadrature rounds to.
//! * Right angle: `deviation < angular` is refused; equal is accepted. The deviation is read
//!   from `OrientationsAtRightAngles` (run with a wide band first).
//! * Ties: the twist of a start is compared in exact arithmetic; an exact tie keeps the given
//!   start, or the smallest shift. A one-ulp change on one coordinate breaks it in the true
//!   direction; the f64 sums cannot show such a change.
//! * Order of errors.
//!
//! Squares have corners `(+-1, +-1)`, joint 0 at `(1, 1)`, counter-clockwise; `a_j` below are the
//! joints of section 0 and `b_j` those of section 1, `C_k = sum_j a_j . b_{(j+k) % 4}`.

use crate::common::section_limits::*;
use rcad_construct::{ConstructError, LinedUp, SectionChange, StartMove};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

// ---------------------------------------------------------------- the area: no orientation
// Refused when `area < perimeter * linear`; accepted when `area >= perimeter * linear`.

/// Sections whose area and perimeter are read from the library: squares of several sizes and a
/// rectangle. Each has four segments and a vector area along +z.
fn shapes(z: f64) -> Vec<(&'static str, Section)> {
    vec![
        ("square h = 2^-20", square_of(pow2(-20), z)),
        ("square h = 1", square_of(1.0, z)),
        ("square h = 3", square_of(3.0, z)),
        ("square h = 2^20", square_of(pow2(20), z)),
        (
            "rectangle 6 x 2",
            closed_polygon(&[
                [3.0, 1.0, z],
                [-3.0, 1.0, z],
                [-3.0, -1.0, z],
                [3.0, -1.0, z],
            ]),
        ),
    ]
}

#[test]
fn the_area_edge_of_section_one_is_exact_and_equal_is_accepted() {
    for (name, shape) in shapes(1.0) {
        let (area, perimeter) = read_area_at_1(&shape);
        assert!(area > 0.0 && perimeter > 0.0, "{name}");
        let edge = largest_accepted_linear(area, perimeter);
        // The rule, in the library's own arithmetic: `edge` is accepted and `up(edge)` refused.
        assert!(perimeter * edge <= area, "{name}");
        assert!(area < perimeter * up(edge), "{name}");

        let sections = |linear: f64| run(&[huge_reference(), shape.clone()], linear, ANGULAR);
        // At the edge: accepted (`area >= perimeter * linear`).
        assert!(sections(edge).is_ok(), "{name}: at the edge");
        // One ulp under it: accepted, with room.
        assert!(sections(down(edge)).is_ok(), "{name}: one ulp under");
        // One ulp over it: refused, naming the same area and perimeter.
        assert_eq!(
            sections(up(edge)).unwrap_err(),
            ConstructError::NoOrientation {
                section: 1,
                area,
                perimeter
            },
            "{name}: one ulp over"
        );
    }
}

#[test]
fn the_area_edge_of_section_zero_is_exact_and_equal_is_accepted() {
    for (name, shape) in shapes(0.0) {
        let (area, perimeter) = read_area_at_0(&shape);
        let edge = largest_accepted_linear(area, perimeter);
        assert!(
            perimeter * edge <= area && area < perimeter * up(edge),
            "{name}"
        );

        let sections = |linear: f64| run(&[shape.clone(), huge_reference()], linear, ANGULAR);
        assert!(sections(edge).is_ok(), "{name}: at the edge");
        assert!(sections(down(edge)).is_ok(), "{name}: one ulp under");
        assert_eq!(
            sections(up(edge)).unwrap_err(),
            ConstructError::NoOrientation {
                section: 0,
                area,
                perimeter
            },
            "{name}: one ulp over"
        );
    }
}

#[test]
fn the_area_is_the_same_whichever_linear_tolerance_it_is_read_at() {
    // The error reports what was computed, not what was compared: the edge cannot move with
    // the tolerance.
    let shape = square_of(1.0, 1.0);
    let first = read_area_at_1(&shape);
    for linear in [pow2(20), pow2(30), pow2(39)] {
        match run(&[huge_reference(), shape.clone()], linear, ANGULAR) {
            Err(ConstructError::NoOrientation {
                section: 1,
                area,
                perimeter,
            }) => assert_eq!((area, perimeter), first, "linear {linear:e}"),
            other => panic!("linear {linear:e}: {other:?}"),
        }
    }
}

/// Four joints on the x axis, out and back: a closed section with no area at all.
fn flat(z: f64) -> Section {
    closed_polygon(&[[0.0, 0.0, z], [1.0, 0.0, z], [2.0, 0.0, z], [1.0, 0.0, z]])
}

#[test]
fn a_section_with_no_area_has_an_area_of_exactly_zero_and_is_refused() {
    match run_default(&[square(0.0), flat(0.0)]).unwrap_err() {
        ConstructError::NoOrientation {
            section: 1,
            area,
            perimeter,
        } => {
            assert_eq!(area, 0.0);
            assert!(perimeter > 0.0);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_reference_with_no_area_is_refused_before_section_one_is_looked_at() {
    // Section 0 is checked first, even when section 1 is fine and even when it is refused too.
    for second in [square(1.0), flat(1.0)] {
        assert!(matches!(
            run_default(&[flat(0.0), second]).unwrap_err(),
            ConstructError::NoOrientation { section: 0, .. }
        ));
    }
}

// ---------------------------------------------------------------- the right-angle band
// A square tilted about x by `phi` and lifted by 1: the angle between the vector areas is `phi`
// up to rounding, so `deviation = |angle - pi/2|` is about `|phi - pi/2|`. `deviation < angular`
// is refused; `deviation >= angular` is accepted, and then `angle > pi/2` turns the section.

fn tilted_pair(phi: f64) -> Vec<Section> {
    vec![square(0.0), tilt_x(&square(0.0), phi, 1.0)]
}

/// The deviation the library reports for `phi`, read with a band wide enough to refuse it.
fn deviation_of(phi: f64) -> f64 {
    match run(&tilted_pair(phi), LINEAR, 0.5) {
        Err(ConstructError::OrientationsAtRightAngles {
            section: 1,
            deviation,
        }) => deviation,
        other => panic!("phi {phi:e}: {other:?}"),
    }
}

#[test]
fn the_band_edge_is_exact_equal_is_accepted_one_ulp_over_is_refused() {
    for phi in [
        FRAC_PI_2 - 1e-3,
        FRAC_PI_2 + 1e-3,
        FRAC_PI_2 - 1e-6,
        FRAC_PI_2 + 1e-9,
    ] {
        let deviation = deviation_of(phi);
        assert!(deviation > 0.0 && deviation < 0.5, "phi {phi:e}");
        let pair = tilted_pair(phi);

        // angular == deviation: `deviation < angular` is false, so the pair is accepted, and the
        // side of the right angle decides the turn.
        let accepted = run(&pair, LINEAR, deviation).unwrap();
        assert_eq!(accepted.changes[1].turned, phi > FRAC_PI_2, "phi {phi:e}");

        // One ulp over: `deviation < angular`, refused, reporting the same deviation.
        assert_eq!(
            run(&pair, LINEAR, up(deviation)).unwrap_err(),
            ConstructError::OrientationsAtRightAngles {
                section: 1,
                deviation
            },
            "phi {phi:e}"
        );

        // One ulp under: accepted, on the same side.
        let under = run(&pair, LINEAR, down(deviation)).unwrap();
        assert_eq!(under.changes[1].turned, phi > FRAC_PI_2, "phi {phi:e}");
    }
}

#[test]
fn a_tilt_far_from_a_right_angle_is_kept_below_it_and_turned_above_it() {
    let kept = run_default(&tilted_pair(FRAC_PI_4)).unwrap();
    assert!(!kept.changes[1].turned);
    let turned = run_default(&tilted_pair(3.0 * FRAC_PI_4)).unwrap();
    assert!(turned.changes[1].turned);
}

#[test]
fn an_exact_right_angle_is_refused_at_the_default_band() {
    // `stand_up` is an exact coordinate permutation: the vector areas are at a right angle.
    let pair = vec![square(0.0), stand_up(&square(0.0), 1.0)];
    match run_default(&pair).unwrap_err() {
        ConstructError::OrientationsAtRightAngles {
            section: 1,
            deviation,
        } => assert!(deviation < ANGULAR, "deviation {deviation:e}"),
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_band_edge_does_not_depend_on_the_linear_tolerance() {
    let phi = FRAC_PI_2 - 1e-3;
    let deviation = deviation_of(phi);
    for linear in [LINEAR, pow2(-30), 0.25] {
        assert!(run(&tilted_pair(phi), linear, deviation).is_ok());
        assert_eq!(
            run(&tilted_pair(phi), linear, up(deviation)).unwrap_err(),
            ConstructError::OrientationsAtRightAngles {
                section: 1,
                deviation
            }
        );
    }
}

// ---------------------------------------------------------------- ties between starts
// `a` is the square, `b` a diamond `(r,0,1) (0,r,1) (-r,0,1) (0,-r,1)`: C_0 = C_1 = 4 r and
// C_2 = C_3 = -4 r, so shifts 0 and 1 tie. Greatest `C_k` wins; a tie goes to the smallest `k`,
// so a tie with the given start (k = 0) keeps it.

fn diamond(r: f64) -> [Xyz; 4] {
    [[r, 0.0, 1.0], [0.0, r, 1.0], [-r, 0.0, 1.0], [0.0, -r, 1.0]]
}

/// The expected report and section 1 for a shift `k` of `given`: the given list when `k == 0`,
/// and `Segment(k)` with the list rotated left by `k` otherwise.
fn shifted_by(k: usize, given: &Section) -> (SectionChange, Section) {
    if k == 0 {
        (UNCHANGED, given.clone())
    } else {
        (
            SectionChange::new(false, StartMove::Segment(k)),
            rotate_list(given, k),
        )
    }
}

fn check_shift(joints: &[Xyz; 4], listed_by: usize, expected_k: usize, what: &str) {
    let given = rotate_list(&closed_polygon(joints), listed_by);
    let lined =
        run_default(&[square(0.0), given.clone()]).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let (change, section) = shifted_by(expected_k, &given);
    assert_eq!(lined.changes[1], change, "{what}");
    assert_eq!(lined.sections[1], section, "{what}");
}

#[test]
fn an_exact_tie_takes_the_smallest_shift_whichever_corner_the_list_starts_at() {
    // Listed `s` places on, `C_k` is the diamond's `C_{k + s}`: shifts tie where `(k + s) % 4`
    // is 0 or 1. s = 0: {0, 1} -> 0. s = 1: {3, 0} -> 0. s = 2: {2, 3} -> 2. s = 3: {1, 2} -> 1.
    for r in [1.0, 2.0, 0.75] {
        for (s, k) in [(0, 0), (1, 0), (2, 2), (3, 1)] {
            check_shift(&diamond(r), s, k, &format!("r = {r}, listed {s} on"));
        }
    }
}

#[test]
fn a_given_start_at_either_tied_corner_is_kept() {
    // `<` against `<=`: the shift 0 ties with another and is not given up.
    for r in [1.0, 2.0, 0.75] {
        for s in [0, 1] {
            let given = rotate_list(&closed_polygon(&diamond(r)), s);
            let lined = run_default(&[square(0.0), given.clone()]).unwrap();
            assert_eq!(lined.changes[1], UNCHANGED, "r = {r}, listed {s} on");
            assert_eq!(lined.sections[1], given);
        }
    }
}

#[test]
fn the_tie_is_decided_the_same_way_one_hundred_times() {
    let given = rotate_list(&closed_polygon(&diamond(2.0)), 3);
    let first = run_default(&[square(0.0), given.clone()]).unwrap();
    assert_eq!(first.changes[1].start, StartMove::Segment(1));
    for _ in 0..100 {
        assert_eq!(run_default(&[square(0.0), given.clone()]).unwrap(), first);
    }
}

#[test]
fn one_ulp_on_one_coordinate_breaks_the_tie_in_the_true_direction() {
    // b0 = (r, e, 1) and b2 = (-r, e2, 1). Then
    //   C_0 = 4 r + e - e2    and    C_1 = 4 r + e2 - e,   C_0 - C_1 = 2 (e - e2).
    // e2 = e is a tie (shift 0 kept); e2 one ulp above e gives C_1 the lead (shift 1); e2 one
    // ulp below gives C_0 the lead (shift 0). The differences are 2 ulp(e): about 2^-81 for
    // e = 2^-30, against sums of about 4 whose own ulp is 2^-50.
    for r in [1.0, 0.75] {
        for e in [pow2(-30), pow2(-10), 0.125] {
            let make = |e2: f64| [[r, e, 1.0], [0.0, r, 1.0], [-r, e2, 1.0], [0.0, -r, 1.0]];
            check_shift(&make(e), 0, 0, &format!("r = {r}, e = {e:e}: e2 = e"));
            check_shift(
                &make(up(e)),
                0,
                1,
                &format!("r = {r}, e = {e:e}: e2 one ulp above"),
            );
            check_shift(
                &make(down(e)),
                0,
                0,
                &format!("r = {r}, e = {e:e}: e2 one ulp below"),
            );
        }
    }
}

#[test]
fn one_subnormal_unit_on_one_coordinate_breaks_the_tie_in_the_true_direction() {
    for r in [1.0, 0.75] {
        // b0 = (r, y, 1): C_0 - C_1 = 2 y.
        let b0 = |y: f64| [[r, y, 1.0], [0.0, r, 1.0], [-r, 0.0, 1.0], [0.0, -r, 1.0]];
        check_shift(&b0(TINY), 0, 0, &format!("r = {r}: b0.y = +TINY"));
        check_shift(&b0(-TINY), 0, 1, &format!("r = {r}: b0.y = -TINY"));
        // b1 = (x, r, 1): C_0 - C_1 = -2 x.
        let b1 = |x: f64| [[r, 0.0, 1.0], [x, r, 1.0], [-r, 0.0, 1.0], [0.0, -r, 1.0]];
        check_shift(&b1(TINY), 0, 1, &format!("r = {r}: b1.x = +TINY"));
        check_shift(&b1(-TINY), 0, 0, &format!("r = {r}: b1.x = -TINY"));
    }
}

#[test]
fn a_change_that_does_not_enter_the_sum_leaves_the_tie_alone() {
    // a has z = 0, so b's z never enters any C_k: one ulp on a z leaves the tie as it was.
    let mut joints = diamond(1.0);
    joints[0][2] = up(1.0);
    joints[2][2] = down(1.0);
    check_shift(&joints, 0, 0, "z changed");
}

// ---------------------------------------------------------------- the order of the errors

fn stood_up() -> Section {
    stand_up(&square(0.0), 1.0)
}

#[test]
fn no_orientation_is_raised_before_the_right_angle_on_one_section() {
    // The same section, at a right angle to section 0: refused for its angle at half-width 1,
    // and for having no orientation once it is scaled down by 2^20.
    assert!(matches!(
        run_default(&[square(0.0), stood_up()]).unwrap_err(),
        ConstructError::OrientationsAtRightAngles { section: 1, .. }
    ));
    let small = scaled(&stood_up(), pow2(-20));
    assert!(matches!(
        run_default(&[square(0.0), small]).unwrap_err(),
        ConstructError::NoOrientation { section: 1, .. }
    ));
}

#[test]
fn the_first_section_in_index_order_wins() {
    // Section 1 at a right angle, section 2 with no area: section 1.
    assert!(matches!(
        run_default(&[square(0.0), stood_up(), flat(2.0)]).unwrap_err(),
        ConstructError::OrientationsAtRightAngles { section: 1, .. }
    ));
    // Section 1 with no area, section 2 at a right angle to section 0: section 1.
    assert!(matches!(
        run_default(&[square(0.0), flat(1.0), stood_up()]).unwrap_err(),
        ConstructError::NoOrientation { section: 1, .. }
    ));
}

#[test]
fn a_pass_one_error_in_a_later_section_wins_over_a_pass_two_error_in_an_earlier_one() {
    // Section 1 has no area (Pass 2); section 2 has five segments (Pass 1).
    assert_eq!(
        run_default(&[square(0.0), flat(1.0), regular_polygon(5, 2.0)]).unwrap_err(),
        ConstructError::SegmentCount {
            section: 2,
            expected: 4,
            found: 5
        }
    );
    // Section 1 at a right angle (Pass 2); section 2 has a gap of 0.5 between segments 1 and 2.
    let mut gapped = square(2.0);
    gapped[2] = segment([-1.0, -0.5, 2.0], [1.0, -1.0, 2.0]);
    assert_eq!(
        run_default(&[square(0.0), stood_up(), gapped]).unwrap_err(),
        ConstructError::SectionGap {
            section: 2,
            segment: 1,
            distance: 0.5
        }
    );
    // Section 0 has no area (Pass 2); section 1 is open (Pass 1, closure over all).
    assert_eq!(
        run_default(&[flat(0.0), zigzag(4, 1.0)]).unwrap_err(),
        ConstructError::MixedSectionClosure { open: 1, closed: 0 }
    );
}

#[test]
fn as_given_neither_orients_nor_looks_for_a_right_angle() {
    for sections in [
        vec![square(0.0), stood_up()],
        vec![flat(0.0), flat(1.0)],
        vec![square(0.0), rotate_list(&tilt_x(&square(0.0), 2.5, 1.0), 2)],
    ] {
        let lined: LinedUp = run_as_given(&sections, LINEAR, ANGULAR).unwrap();
        assert_eq!(lined.sections, sections);
        assert_eq!(lined.changes, vec![UNCHANGED; 2]);
    }
}
