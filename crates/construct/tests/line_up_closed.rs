//! `line_up_sections` on closed sections of two or more segments: the orientation (turn), the
//! right-angle band, and the least-twist start with its tie rule. The edges of the area test
//! and of the band are in `line_up_closed_boundaries.rs`.
//!
//! Oracles: `oracle/sections.py` (exact Fractions; each test names the line it uses) and, for
//! the rotated polygons at float angles, the angles themselves. Squares have corners
//! `(+-1, +-1)`, joint 0 at `(1, 1)`, counter-clockwise, so the vector area (side 2) is `(0, 0, 4)`.

use crate::common::sections::*;
use rcad_construct::{ConstructError, LineUpOptions, SectionChange, StartMove, line_up_sections};
use std::f64::consts::{FRAC_PI_2, PI};

fn t() -> numeric::Tolerance {
    tol(1e-5, 1e-11)
}

fn lined(sections: &[Section]) -> rcad_construct::LinedUp {
    line_up_sections(sections, LineUpOptions::default(), t()).unwrap()
}

fn change(turned: bool, start: StartMove) -> SectionChange {
    SectionChange::new(turned, start)
}

const KEEP: SectionChange = SectionChange::new(false, StartMove::Unchanged);

fn xy(j: &[Xyz]) -> Vec<[f64; 2]> {
    j.iter().map(|q| [q[0], q[1]]).collect()
}

// ---------------------------------------------------------------- rotated copies come back

#[test]
fn the_same_square_is_kept() {
    let sections = vec![unit_square(0.0), unit_square(1.0)];
    let out = lined(&sections);
    assert_eq!(out.changes, vec![KEEP, KEEP]);
    assert_eq!(out.sections, sections);
}

#[test]
fn a_square_with_its_list_rotated_comes_back() {
    // oracle/sections.py, "rotated square": C_k tables; k = 1, 2, 3 give Segment(3), (2), (1).
    // Section 1 segment i is section 0 segment (i + k) % 4, so the way back is 4 - k.
    for k in 1..4 {
        let given = rotate_list(&unit_square(1.0), k);
        let out = lined(&[unit_square(0.0), given.clone()]);
        assert_eq!(
            out.changes[1],
            change(false, StartMove::Segment(4 - k)),
            "k = {k}"
        );
        // x and y of the joints equal section 0's, bit for bit.
        assert_eq!(
            xy(&joints_closed(&out.sections[1])),
            xy(&joints_closed(&unit_square(0.0))),
            "k = {k}"
        );
        // A move rotates the list only: the curves are the given ones, untouched.
        assert_eq!(out.sections[1], rotate_list(&given, 4 - k), "k = {k}");
    }
}

#[test]
fn a_square_rotated_by_the_other_direction_is_found_too() {
    // The same, with the list rotated the other way: k = 4 - m.
    let given = rotate_list(&unit_square(1.0), 3);
    let out = lined(&[unit_square(0.0), given]);
    assert_eq!(out.changes[1].start, StartMove::Segment(1));
}

#[test]
fn a_rotation_by_a_non_multiple_goes_to_the_nearest_corner() {
    // Section 1 is the square rotated by `theta` about z and lifted; its corner i is at the
    // angle 45 + 90 i + theta degrees. The corner to start at is the one nearest section 0's
    // joint 0, at 45 degrees; the shift is that corner's index. The angles are chosen at least
    // 10 degrees from a tie (a tie is at an odd multiple of 45 degrees).
    for theta_deg in [30.0, 100.0, 130.0, 250.0, 330.0, -20.0] {
        let theta = f64::to_radians(theta_deg);
        let given = rotate_z_to(&unit_square(0.0), theta, 1.0);
        let wrap = |a: f64| ((a + 180.0).rem_euclid(360.0)) - 180.0;
        let k = (0..4)
            .min_by(|&i, &j| {
                let di = wrap(45.0 + 90.0 * i as f64 + theta_deg - 45.0).abs();
                let dj = wrap(45.0 + 90.0 * j as f64 + theta_deg - 45.0).abs();
                di.partial_cmp(&dj).unwrap()
            })
            .unwrap();
        let out = lined(&[unit_square(0.0), given.clone()]);
        let want = if k == 0 {
            StartMove::Unchanged
        } else {
            StartMove::Segment(k)
        };
        assert_eq!(out.changes[1], change(false, want), "theta = {theta_deg}");
        assert_eq!(
            out.sections[1],
            rotate_list(&given, k),
            "theta = {theta_deg}"
        );
    }
}

// ---------------------------------------------------------------- turning

#[test]
fn a_mirrored_square_is_turned_and_then_started_at_the_nearest_corner() {
    // oracle/sections.py, "mirrored square": the mirror (x -> -x) at z = 1, listed in the
    // mirrored order, is clockwise. Turned it runs (-1,1), (-1,-1), (1,-1), (1,1); C = [0, -8, 0, 8]
    // so the start moves by 3.
    let given = mirror_x(&unit_square(1.0));
    let out = lined(&[unit_square(0.0), given.clone()]);
    assert_eq!(out.changes[1], change(true, StartMove::Segment(3)));
    assert_eq!(
        xy(&joints_closed(&out.sections[1])),
        xy(&joints_closed(&unit_square(0.0)))
    );
}

#[test]
fn a_turned_closed_section_is_the_segments_reversed_each_reversed_and_then_rotated() {
    let given = mirror_x(&unit_square(1.0));
    let out = lined(&[unit_square(0.0), given.clone()]);
    let turned: Section = given.iter().rev().map(|c| c.reversed().unwrap()).collect();
    assert_eq!(out.sections[1], rotate_list(&turned, 3));
}

#[test]
fn a_turned_closed_section_keeps_its_start_joint_before_any_move() {
    // With as little to move as possible: the mirror, started where section 0 starts after the
    // turn. Mirrored joint 0 is (-1, 1); the turned section starts there too, so the move is
    // needed only because section 0 starts at (1, 1).
    let given = mirror_x(&unit_square(1.0));
    let turned_joint_0 = start_of(&given[0]);
    let turned: Section = given.iter().rev().map(|c| c.reversed().unwrap()).collect();
    assert_eq!(start_of(&turned[0]), turned_joint_0);
}

#[test]
fn a_square_and_a_tilt_of_sixty_degrees_are_kept() {
    // The angle between vector areas is 60 degrees: less than a right angle, kept.
    let given = tilt_x(&unit_square(0.0), PI / 3.0, 1.0);
    assert!(!lined(&[unit_square(0.0), given]).changes[1].turned);
}

#[test]
fn a_tilt_of_one_hundred_and_twenty_degrees_is_turned() {
    let given = tilt_x(&unit_square(0.0), 2.0 * PI / 3.0, 1.0);
    assert!(lined(&[unit_square(0.0), given]).changes[1].turned);
}

// ---------------------------------------------------------------- ties: the diamond

fn diamond(r: f64, z: f64) -> [Xyz; 4] {
    [[r, 0.0, z], [0.0, r, z], [-r, 0.0, z], [0.0, -r, z]]
}

#[test]
fn a_diamond_against_a_square_ties_and_takes_the_smaller_shift() {
    // oracle/sections.py, "diamonds": C = [4r, 4r, -4r, -4r], ties at k = 0 and 1, smallest 0.
    // Each diamond corner is exactly as far from two square corners. r = 1, 2, 3/4 are exact.
    for r in [1.0, 2.0, 0.75] {
        let given = closed_polygon(&diamond(r, 1.0));
        let out = lined(&[unit_square(0.0), given.clone()]);
        assert_eq!(out.changes[1], KEEP, "r = {r}");
        assert_eq!(out.sections[1], given, "r = {r}");
    }
}

#[test]
fn the_tie_is_decided_the_same_way_every_time() {
    let sections = vec![unit_square(0.0), closed_polygon(&diamond(1.0, 1.0))];
    let first = lined(&sections);
    for _ in 0..100 {
        assert_eq!(lined(&sections), first);
    }
}

#[test]
fn given_from_the_other_tied_corner_is_kept() {
    // oracle/sections.py: given the diamond from corner 1, ties are at k = 0 and 3: smallest 0.
    for r in [1.0, 2.0, 0.75] {
        let d = diamond(r, 1.0);
        let given = closed_polygon(&[d[1], d[2], d[3], d[0]]);
        let out = lined(&[unit_square(0.0), given.clone()]);
        assert_eq!(out.changes[1], KEEP, "r = {r}");
        assert_eq!(out.sections[1], given, "r = {r}");
    }
}

#[test]
fn given_two_corners_on_the_smaller_of_two_shifts_is_taken() {
    // oracle/sections.py: given from corner 2, ties are at k = 2 and 3: smallest 2, which is the
    // diamond as first listed.
    for r in [1.0, 2.0, 0.75] {
        let d = diamond(r, 1.0);
        let given = closed_polygon(&[d[2], d[3], d[0], d[1]]);
        let out = lined(&[unit_square(0.0), given.clone()]);
        assert_eq!(
            out.changes[1],
            change(false, StartMove::Segment(2)),
            "r = {r}"
        );
        assert_eq!(out.sections[1], rotate_list(&given, 2), "r = {r}");
    }
}

#[test]
fn one_subnormal_unit_over_the_tie_keeps_the_start() {
    // Move diamond corner 0 to (1, +e, 1) with e = 2^-1074: C_0 = 4 + e, C_1 = 4 - e.
    // C_0 wins, as it also does on a tie, so Unchanged.
    let mut d = diamond(1.0, 1.0);
    d[0] = [1.0, 5e-324, 1.0];
    let out = lined(&[unit_square(0.0), closed_polygon(&d)]);
    assert_eq!(out.changes[1], KEEP);
}

#[test]
fn one_subnormal_unit_under_the_tie_moves_the_start() {
    // Corner 0 at (1, -e, 1): C_0 = 4 - e, C_1 = 4 + e. Rounding in f64 sees a tie and keeps
    // k = 0; the exact sums choose k = 1.
    let mut d = diamond(1.0, 1.0);
    d[0] = [1.0, -5e-324, 1.0];
    let out = lined(&[unit_square(0.0), closed_polygon(&d)]);
    assert_eq!(out.changes[1].start, StartMove::Segment(1));
}

// ---------------------------------------------------------------- the right-angle band

/// A square tilted about x by `phi` and lifted by 1: the vector area is turned from +z by `phi`.
fn tilted(phi: f64) -> Vec<Section> {
    vec![unit_square(0.0), tilt_x(&unit_square(0.0), phi, 1.0)]
}

/// The deviation `|angle - pi/2|` the error reports for a tilt, read from a run with a wide band.
fn deviation_of(phi: f64) -> f64 {
    match line_up_sections(&tilted(phi), LineUpOptions::default(), tol(1e-5, 1.0)).unwrap_err() {
        ConstructError::OrientationsAtRightAngles {
            section: 1,
            deviation,
        } => deviation,
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_tilt_near_a_right_angle_reports_how_far_it_is() {
    let d = deviation_of(FRAC_PI_2 - 1e-6);
    assert!((d - 1e-6).abs() < 1e-12, "deviation {d:e}");
    let d = deviation_of(FRAC_PI_2 + 1e-6);
    assert!((d - 1e-6).abs() < 1e-12, "deviation {d:e}");
}

#[test]
fn a_right_angle_to_within_rounding_is_refused() {
    let err = line_up_sections(&tilted(FRAC_PI_2), LineUpOptions::default(), t()).unwrap_err();
    assert!(
        matches!(
            err,
            ConstructError::OrientationsAtRightAngles { section: 1, .. }
        ),
        "{err:?}"
    );
}

#[test]
fn the_band_is_checked_against_the_previous_section_as_lined_up() {
    // [A, B 60 deg from A, C 150 deg from A] -> C is 90 deg from B: refused, named section 2,
    // although C is 150 deg from section 0 and would be turned if compared with it.
    let a = unit_square(0.0);
    let b = tilt_x(&a, PI / 3.0, 1.0);
    let c = tilt_x(&a, 5.0 * PI / 6.0, 2.0);
    let err = line_up_sections(&[a, b, c], LineUpOptions::default(), tol(1e-5, 1e-6)).unwrap_err();
    assert!(
        matches!(
            err,
            ConstructError::OrientationsAtRightAngles { section: 2, .. }
        ),
        "{err:?}"
    );
}

#[test]
fn a_loft_that_bends_by_more_than_ninety_degrees_in_steps_is_not_turned() {
    // 0, 60, 120 degrees: each step is 60, kept; C is 120 from A, which alone would turn it.
    let a = unit_square(0.0);
    let b = tilt_x(&a, PI / 3.0, 1.0);
    let c = tilt_x(&a, 2.0 * PI / 3.0, 2.0);
    let out = lined(&[a, b, c]);
    assert!(!out.changes[1].turned && !out.changes[2].turned);
}

#[test]
fn as_given_ignores_the_band() {
    let ok = line_up_sections(
        &tilted(FRAC_PI_2),
        LineUpOptions::default().with_as_given(true),
        t(),
    );
    assert!(ok.is_ok());
}

// ---------------------------------------------------------------- no orientation

fn flat_section(z: f64) -> Section {
    // Four segments out and back along x: closed, zero vector area.
    closed_polygon(&[[0.0, 0.0, z], [1.0, 0.0, z], [2.0, 0.0, z], [1.0, 0.0, z]])
}

#[test]
fn a_closed_section_with_no_area_has_no_orientation() {
    let err = line_up_sections(
        &[unit_square(0.0), flat_section(1.0)],
        LineUpOptions::default(),
        t(),
    )
    .unwrap_err();
    assert!(
        matches!(err, ConstructError::NoOrientation { section: 1, .. }),
        "{err:?}"
    );
}

#[test]
fn a_reference_with_no_area_cannot_orient_the_next() {
    let err = line_up_sections(
        &[flat_section(0.0), unit_square(1.0)],
        LineUpOptions::default(),
        t(),
    )
    .unwrap_err();
    assert!(
        matches!(err, ConstructError::NoOrientation { .. }),
        "{err:?}"
    );
}

// The edge where an area is too small to have a sign (`area < perimeter * linear` is refused,
// equal accepted) is tested in `line_up_closed_boundaries.rs`, with the right-angle band edge.

// ---------------------------------------------------------------- more than four segments

#[test]
fn a_regular_pentagon_rotated_by_two_comes_back() {
    let a = regular_polygon(5, 1.0, 0.0);
    for k in 1..5 {
        let b = rotate_list(&regular_polygon(5, 1.0, 1.0), k);
        let out = lined(&[a.clone(), b]);
        assert_eq!(
            out.changes[1],
            change(false, StartMove::Segment(5 - k)),
            "k = {k}"
        );
    }
}

#[test]
fn a_closed_section_of_two_segments_with_no_area_is_refused() {
    // Two degree-1 segments close only as a line out and back: no area. (A two-segment section
    // with area needs curved segments; add one when P4-9's profile helpers exist.)
    let two = closed_polygon(&[[0.0; 3], [1.0, 0.0, 0.0]]);
    let err = line_up_sections(
        &[two.clone(), translate(&two, [0.0, 0.0, 1.0])],
        LineUpOptions::default(),
        t(),
    )
    .unwrap_err();
    assert!(
        matches!(err, ConstructError::NoOrientation { .. }),
        "{err:?}"
    );
}

// ---------------------------------------------------------------- more segments: a unique best in the middle

#[test]
fn regular_polygons_of_six_and_eight_segments_come_back_from_every_shift() {
    // The same polygon (bit-identical joints) lifted with its list rotated by k: the best shift is
    // n - k, unique (other shifts lose by at least 1 - cos(2 pi / n) per joint), including the
    // shifts in the middle of the range. The O(n^2) loop must not stop at the first improvement.
    for n in [6, 8] {
        let a = regular_polygon(n, 1.0, 0.0);
        for k in 1..n {
            let b = rotate_list(&regular_polygon(n, 1.0, 1.0), k);
            let out = lined(&[a.clone(), b.clone()]);
            assert_eq!(
                out.changes[1],
                change(false, StartMove::Segment(n - k)),
                "n = {n}, k = {k}"
            );
            assert_eq!(out.sections[1], rotate_list(&b, n - k), "n = {n}, k = {k}");
        }
    }
}

// ---------------------------------------------------------------- non-planar closed sections (D4, Q7)

/// `oracle/vector_area.py`: a saddle quadrilateral, vector area (0, 0, 2), and a twisted
/// quadrilateral with corners `(1, 1, z), (-1, 1, z + c), (-1, -1, z), (1, -1, z - c)`, vector
/// area `(2c, -2c, 4)`. Neither is planar.
fn saddle(z: f64) -> Section {
    closed_polygon(&[
        [1.0, 0.0, z],
        [0.0, 1.0, z + 0.5],
        [-1.0, 0.0, z],
        [0.0, -1.0, z + 0.5],
    ])
}

fn twisted(c: f64, z: f64) -> Section {
    closed_polygon(&[
        [1.0, 1.0, z],
        [-1.0, 1.0, z + c],
        [-1.0, -1.0, z],
        [1.0, -1.0, z - c],
    ])
}

#[test]
fn a_non_planar_section_along_a_square_is_kept_and_its_rotated_list_comes_back() {
    // Saddle area (0, 0, 2) is parallel to the square's (0, 0, 4).
    let out = lined(&[unit_square(0.0), saddle(1.0)]);
    assert!(!out.changes[1].turned);
    let out = lined(&[saddle(0.0), rotate_list(&saddle(1.0), 1)]);
    assert_eq!(out.changes[1], change(false, StartMove::Segment(3)));
}

#[test]
fn a_non_planar_section_listed_the_other_way_is_turned() {
    // The saddle with its joints in the other order: area (0, 0, -2), anti-parallel.
    let mut j = joints_closed(&saddle(1.0));
    j.reverse();
    assert!(lined(&[saddle(0.0), closed_polygon(&j)]).changes[1].turned);
}

#[test]
fn the_vector_area_decides_not_the_projection_on_one_plane() {
    // twisted(2): area (4, -4, 4); twisted(-6): (-12, 12, 4). Their xy projections run the same
    // way (z parts 4 and 4), but the vector areas are 131 degrees apart (dot -80, deviation from a
    // right angle 0.72 rad): turned. A per-plane sign alone would keep it.
    let out = lined(&[twisted(2.0, 0.0), twisted(-6.0, 3.0)]);
    assert!(out.changes[1].turned);
    // And twisted(2) against a square (dot 16, 55 degrees): kept.
    assert!(!lined(&[unit_square(0.0), twisted(2.0, 1.0)]).changes[1].turned);
}

// ---------------------------------------------------------------- after a turn, the area is recomputed

#[test]
fn the_next_section_is_compared_with_the_area_of_the_curves_returned() {
    // Spec 3.3: after a turn, A_i is the area of the turned (and moved) section as returned,
    // recomputed, not the negated area of the given one. All three sections are heptagons (the
    // counts must match). Section 1 is tilted by 3 rad (turned); section 2 is tilted by 1.2 rad,
    // which is inside a band of 1 rad about a right angle from turned section 1, so the
    // deviation is reported. Feeding the returned section 1 back in must report the same
    // deviation, bit for bit: both runs then compare section 2 with the area of the same curves.
    // (A turned and moved section sums the same terms in another order, so an implementation
    // that negated the given section's area instead would usually differ in the last bits.)
    let wide = tol(1e-5, 1.0);
    let a = regular_polygon(7, 1.0, 0.0);
    let b = tilt_x(&regular_polygon(7, 1.3, 0.0), 3.0, 1.0);
    let c = tilt_x(&regular_polygon(7, 0.9, 0.0), 1.2, 2.0);
    let first = line_up_sections(
        &[a.clone(), b.clone(), c.clone()],
        LineUpOptions::default(),
        wide,
    );
    let d1 = match first {
        Err(ConstructError::OrientationsAtRightAngles {
            section: 2,
            deviation,
        }) => deviation,
        other => panic!("{other:?}"),
    };
    assert!(d1 > 0.0 && d1 < 1.0, "fixture: {d1}");
    // Section 1 alone, lined up against a, then fed back as given.
    let b_out = line_up_sections(&[a.clone(), b], LineUpOptions::default(), wide).unwrap();
    assert!(b_out.changes[1].turned, "fixture: section 1 is turned");
    let second = line_up_sections(
        &[a, b_out.sections[1].clone(), c],
        LineUpOptions::default(),
        wide,
    );
    match second {
        Err(ConstructError::OrientationsAtRightAngles {
            section: 2,
            deviation,
        }) => {
            assert_eq!(deviation.to_bits(), d1.to_bits(), "{deviation:e} vs {d1:e}");
        }
        other => panic!("{other:?}"),
    }
}

// ---------------------------------------------------------------- Pass 2: the order of errors

#[test]
fn pass_two_reports_the_first_section_in_index_order() {
    let a = unit_square(0.0);
    let right = tilt_x(&a, FRAC_PI_2, 1.0);
    // Right angle at 1, no orientation at 2: section 1.
    let err = line_up_sections(
        &[a.clone(), right.clone(), flat_section(2.0)],
        LineUpOptions::default(),
        t(),
    )
    .unwrap_err();
    assert!(
        matches!(
            err,
            ConstructError::OrientationsAtRightAngles { section: 1, .. }
        ),
        "{err:?}"
    );
    // No orientation at 1, right angle at 2: section 1.
    let err = line_up_sections(
        &[a, flat_section(1.0), right],
        LineUpOptions::default(),
        t(),
    )
    .unwrap_err();
    assert!(
        matches!(err, ConstructError::NoOrientation { section: 1, .. }),
        "{err:?}"
    );
}

#[test]
fn a_turn_that_succeeds_hands_on_to_the_next_section() {
    // [A, mirror of A (turned), C at a right angle to the turned mirror]: the turn of section 1
    // succeeds, and the error is section 2's, not section 1's.
    let a = unit_square(0.0);
    let err = line_up_sections(
        &[
            a.clone(),
            mirror_x(&unit_square(1.0)),
            tilt_x(&a, FRAC_PI_2, 2.0),
        ],
        LineUpOptions::default(),
        t(),
    )
    .unwrap_err();
    assert!(
        matches!(
            err,
            ConstructError::OrientationsAtRightAngles { section: 2, .. }
        ),
        "{err:?}"
    );
}

#[test]
fn a_pass_one_error_in_a_later_section_wins_over_a_pass_two_error_in_an_earlier_one() {
    // Pass 1 runs over every section before Pass 2 starts (spec 3.2).
    let a = unit_square(0.0);
    let err = line_up_sections(
        &[a.clone(), tilt_x(&a, FRAC_PI_2, 1.0), vec![]],
        LineUpOptions::default(),
        t(),
    )
    .unwrap_err();
    assert_eq!(err, ConstructError::EmptySection { section: 2 });
}
