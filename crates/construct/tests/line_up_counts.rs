//! `line_up_sections`: the boundaries of the structural checks (Pass 1) and of the turn decision
//! for open sections.
//!
//! Every distance is an exact dyadic number and `linear` is set to it, so a threshold is tried at
//! the bit: exactly at it, `next_down` and `next_up`. The rule at each one is stated in the
//! test's name or its first comment:
//!
//! * a gap between two segments joins when `distance < linear`; `distance >= linear` is a gap;
//! * a section is closed when the distance from its last point to its first is `< linear`;
//!   `>= linear` is open;
//! * counts are equal to section 0's or refused.
//!
//! Open sections turn when the turned joints are strictly nearer; an exact tie keeps the section
//! as given. The ties are decided in exact arithmetic: a one-ulp change on one coordinate breaks
//! them in the true direction.

use crate::common::section_limits::*;
use rcad_construct::{ConstructError, LinedUp, SectionChange, StartMove};

fn open(n: usize, z: f64) -> Section {
    zigzag(n, z)
}

/// A closed section of `n` segments. One segment is smooth; two go out and back (no area, which
/// Pass 1 does not look at); three or more are regular polygons.
fn closed(n: usize, z: f64) -> Section {
    match n {
        1 => closed_one(z),
        2 => closed_polygon(&[[0.0, 0.0, z], [1.0, 0.0, z]]),
        _ => regular_polygon(n, z),
    }
}

// ---------------------------------------------------------------- trivial inputs

#[test]
fn no_sections_is_ok_and_empty() {
    let lined = run_default(&[]).unwrap();
    assert!(lined.sections.is_empty());
    assert!(lined.changes.is_empty());
}

#[test]
fn one_section_comes_back_bit_for_bit_and_is_not_checked_against_anything() {
    for section in [open(1, 0.0), open(4, 0.0), closed(4, 0.0), closed(1, 0.0)] {
        let lined = run_default(std::slice::from_ref(&section)).unwrap();
        assert_eq!(lined.sections, vec![section]);
        assert_eq!(lined.changes, vec![UNCHANGED]);
    }
}

// ---------------------------------------------------------------- counts: n against n + 1
// A count is equal to section 0's or it is refused; there is no tolerance in a count.

#[test]
fn equal_counts_are_accepted_for_n_1_and_4() {
    for n in [1, 4] {
        assert!(
            run_default(&[open(n, 0.0), open(n, 1.0)]).is_ok(),
            "open, n = {n}"
        );
        assert!(
            run_default(&[closed(n, 0.0), closed(n, 1.0)]).is_ok(),
            "closed, n = {n}"
        );
    }
}

#[test]
fn n_then_n_plus_one_is_refused_by_name() {
    for n in [1, 4] {
        let expected = ConstructError::SegmentCount {
            section: 1,
            expected: n,
            found: n + 1,
        };
        assert_eq!(
            run_default(&[open(n, 0.0), open(n + 1, 1.0)]).unwrap_err(),
            expected,
            "open, n = {n}"
        );
        assert_eq!(
            run_default(&[closed(n, 0.0), closed(n + 1, 1.0)]).unwrap_err(),
            expected,
            "closed, n = {n}"
        );
    }
}

#[test]
fn n_plus_one_then_n_is_refused_by_name() {
    for n in [1, 4] {
        let expected = ConstructError::SegmentCount {
            section: 1,
            expected: n + 1,
            found: n,
        };
        assert_eq!(
            run_default(&[open(n + 1, 0.0), open(n, 1.0)]).unwrap_err(),
            expected,
            "open, n = {n}"
        );
        assert_eq!(
            run_default(&[closed(n + 1, 0.0), closed(n, 1.0)]).unwrap_err(),
            expected,
            "closed, n = {n}"
        );
    }
}

#[test]
fn n_n_then_n_plus_one_names_section_two() {
    for n in [1, 4] {
        let expected = ConstructError::SegmentCount {
            section: 2,
            expected: n,
            found: n + 1,
        };
        assert_eq!(
            run_default(&[open(n, 0.0), open(n, 1.0), open(n + 1, 2.0)]).unwrap_err(),
            expected,
            "open, n = {n}"
        );
        assert_eq!(
            run_default(&[closed(n, 0.0), closed(n, 1.0), closed(n + 1, 2.0)]).unwrap_err(),
            expected,
            "closed, n = {n}"
        );
    }
}

#[test]
fn counts_are_compared_with_section_zero_not_with_the_previous_section() {
    // [4, 5, 4]: section 1 is the first to differ from section 0 and is named, although section 2
    // equals section 0 and differs from its predecessor.
    assert_eq!(
        run_default(&[open(4, 0.0), open(5, 1.0), open(4, 2.0)]).unwrap_err(),
        ConstructError::SegmentCount {
            section: 1,
            expected: 4,
            found: 5
        }
    );
    // [4, 4, 5, 5]: sections 2 and 3 both differ from section 0; the first is named.
    assert_eq!(
        run_default(&[open(4, 0.0), open(4, 1.0), open(5, 2.0), open(5, 3.0)]).unwrap_err(),
        ConstructError::SegmentCount {
            section: 2,
            expected: 4,
            found: 5
        }
    );
}

// ---------------------------------------------------------------- empty sections

#[test]
fn an_empty_section_is_refused_by_index() {
    assert_eq!(
        run_default(&[open(2, 0.0), vec![]]).unwrap_err(),
        ConstructError::EmptySection { section: 1 }
    );
    assert_eq!(
        run_default(&[vec![], open(2, 0.0)]).unwrap_err(),
        ConstructError::EmptySection { section: 0 }
    );
    assert_eq!(
        run_default(&[vec![]]).unwrap_err(),
        ConstructError::EmptySection { section: 0 }
    );
}

// ---------------------------------------------------------------- the gap between segments
// `distance < linear` joins; `distance >= linear` is a gap (not strictly under, as P4-9's `Gap`).

/// Two segments along x: the first ends at `(0, 0, z)`, the second starts at `gap` along x
/// (`axis` 0) or y (`axis` 1) from there, so the distance between them is exactly `gap`. (Along z
/// the sum `z + gap` would round, and the distance with it.)
fn with_gap(gap: f64, axis: usize, z: f64) -> Section {
    let mut start = [0.0, 0.0, z];
    start[axis] += gap;
    vec![
        segment([-1.0, 0.0, z], [0.0, 0.0, z]),
        segment(start, [start[0] + 1.0, start[1], start[2]]),
    ]
}

#[test]
fn a_gap_of_exactly_the_linear_tolerance_is_a_gap() {
    // `distance >= linear` is a gap.
    for linear in LINEARS {
        for axis in 0..2 {
            assert_eq!(
                run(
                    &[open(2, 0.0), with_gap(linear, axis, 1.0)],
                    linear,
                    ANGULAR
                )
                .unwrap_err(),
                ConstructError::SectionGap {
                    section: 1,
                    segment: 0,
                    distance: linear
                },
                "linear {linear:e}, axis {axis}"
            );
        }
    }
}

#[test]
fn a_gap_one_ulp_under_the_linear_tolerance_is_joined() {
    // `distance < linear` joins.
    for linear in LINEARS {
        for axis in 0..2 {
            let result = run(
                &[open(2, 0.0), with_gap(down(linear), axis, 1.0)],
                linear,
                ANGULAR,
            );
            assert!(result.is_ok(), "linear {linear:e}, axis {axis}: {result:?}");
        }
    }
}

#[test]
fn a_gap_one_ulp_over_the_linear_tolerance_is_a_gap() {
    for linear in LINEARS {
        for axis in 0..2 {
            assert_eq!(
                run(
                    &[open(2, 0.0), with_gap(up(linear), axis, 1.0)],
                    linear,
                    ANGULAR
                )
                .unwrap_err(),
                ConstructError::SectionGap {
                    section: 1,
                    segment: 0,
                    distance: up(linear)
                },
                "linear {linear:e}, axis {axis}"
            );
        }
    }
}

#[test]
fn a_gap_in_section_zero_is_named_with_its_segment_index() {
    // Three segments; the gap is between segments 1 and 2, exactly the tolerance.
    let mut three = open(3, 0.0);
    three[2] = segment([3.0, 5.0, 0.0], [4.0, 5.0, 0.0]);
    match run_default(&[three, open(3, 1.0)]).unwrap_err() {
        ConstructError::SectionGap {
            section: 0,
            segment: 1,
            distance,
        } => assert!(distance > 1.0),
        other => panic!("{other:?}"),
    }
    let mut at_the_tolerance = open(3, 0.0);
    at_the_tolerance[2] = segment([2.0 + LINEAR, 0.0, 0.0], [3.0, 0.0, 0.0]);
    // Segment 1 of `open(3, _)` ends at (2, 0, 0): the distance is exactly LINEAR.
    assert_eq!(
        run_default(&[at_the_tolerance, open(3, 1.0)]).unwrap_err(),
        ConstructError::SectionGap {
            section: 0,
            segment: 1,
            distance: LINEAR
        }
    );
}

#[test]
fn the_lowest_gap_of_a_section_is_the_one_named() {
    let mut s = open(4, 0.0);
    s[1] = segment([1.0 + LINEAR, 1.0, 0.0], [2.0, 0.0, 0.0]);
    s[3] = segment([3.0, 5.0, 0.0], [4.0, 0.0, 0.0]);
    // Segment 0 ends at (1, 1, 0) and segment 1 starts LINEAR away along x. Segment 2 ends at
    // (3, 1, 0) and segment 3 starts 4 away. The lower index is named.
    match run_default(&[s, open(4, 1.0)]).unwrap_err() {
        ConstructError::SectionGap {
            section: 0,
            segment: 0,
            distance,
        } => assert_eq!(distance, LINEAR),
        other => panic!("{other:?}"),
    }
}

// ---------------------------------------------------------------- open and closed
// A section is closed when the distance from its last control point to its first is
// `< linear`; `>= linear` is open.

/// Four segments through five joints, the last at `(closing, 0, z)` and the first at `(0, 0, z)`,
/// so the closing distance is exactly `closing`. The square has side 4: its area stays above
/// `perimeter * linear` at every linear tolerance tried, so Pass 1 is the only check that can fail.
fn square_closing_at(closing: f64, z: f64) -> Section {
    open_polyline(&[
        [0.0, 0.0, z],
        [4.0, 0.0, z],
        [4.0, 4.0, z],
        [0.0, 4.0, z],
        [closing, 0.0, z],
    ])
}

#[test]
fn a_closing_distance_of_exactly_the_linear_tolerance_is_open() {
    // `distance >= linear` is open; section 0 is closed, so the pair is mixed.
    for linear in LINEARS {
        assert_eq!(
            run(
                &[square_closing_at(0.0, 0.0), square_closing_at(linear, 1.0)],
                linear,
                ANGULAR
            )
            .unwrap_err(),
            ConstructError::MixedSectionClosure { open: 1, closed: 0 },
            "linear {linear:e}"
        );
    }
}

#[test]
fn a_closing_distance_one_ulp_under_the_linear_tolerance_is_closed() {
    // `distance < linear` is closed: both sections are closed and the pair is accepted.
    for linear in LINEARS {
        let result = run(
            &[
                square_closing_at(0.0, 0.0),
                square_closing_at(down(linear), 1.0),
            ],
            linear,
            ANGULAR,
        );
        assert!(result.is_ok(), "linear {linear:e}: {result:?}");
    }
}

#[test]
fn a_closing_distance_one_ulp_over_the_linear_tolerance_is_open() {
    for linear in LINEARS {
        assert_eq!(
            run(
                &[
                    square_closing_at(0.0, 0.0),
                    square_closing_at(up(linear), 1.0)
                ],
                linear,
                ANGULAR
            )
            .unwrap_err(),
            ConstructError::MixedSectionClosure { open: 1, closed: 0 },
            "linear {linear:e}"
        );
    }
}

#[test]
fn the_same_closing_distances_name_the_open_one_first_when_section_zero_is_open() {
    // [open at the tolerance, closed under it]: `open: 0`, `closed: 1`.
    assert_eq!(
        run_default(&[
            square_closing_at(LINEAR, 0.0),
            square_closing_at(down(LINEAR), 1.0)
        ])
        .unwrap_err(),
        ConstructError::MixedSectionClosure { open: 0, closed: 1 }
    );
    // Both at the tolerance: both open, no mixing.
    assert!(
        run_default(&[
            square_closing_at(LINEAR, 0.0),
            square_closing_at(LINEAR, 1.0)
        ])
        .is_ok()
    );
}

#[test]
fn a_mixed_pair_names_the_lowest_open_and_the_lowest_closed_section() {
    let c = |z| closed(4, z);
    let o = |z| open(4, z);
    let cases: [(Vec<Section>, usize, usize); 5] = [
        (vec![c(0.0), o(1.0)], 1, 0),
        (vec![o(0.0), c(1.0)], 0, 1),
        (vec![c(0.0), c(1.0), o(2.0)], 2, 0),
        (vec![c(0.0), o(1.0), c(2.0), o(3.0)], 1, 0),
        (vec![o(0.0), o(1.0), c(2.0), c(3.0), o(4.0)], 0, 2),
    ];
    for (sections, open_index, closed_index) in cases {
        assert_eq!(
            run_default(&sections).unwrap_err(),
            ConstructError::MixedSectionClosure {
                open: open_index,
                closed: closed_index
            }
        );
    }
}

#[test]
fn one_open_segment_against_one_closed_segment_is_mixed() {
    assert_eq!(
        run_default(&[open(1, 0.0), closed(1, 1.0)]).unwrap_err(),
        ConstructError::MixedSectionClosure { open: 0, closed: 1 }
    );
}

// ---------------------------------------------------------------- the order of the checks

#[test]
fn within_a_section_emptiness_comes_before_the_gap_and_the_gap_before_the_count() {
    // Empty section 1 beside a count that would also differ.
    assert_eq!(
        run_default(&[open(3, 0.0), vec![]]).unwrap_err(),
        ConstructError::EmptySection { section: 1 }
    );
    // Section 1 has two segments with a gap, against section 0's three: the gap is named.
    assert!(matches!(
        run_default(&[open(3, 0.0), with_gap(1.0, 0, 1.0)]).unwrap_err(),
        ConstructError::SectionGap {
            section: 1,
            segment: 0,
            ..
        }
    ));
    // The same section without the gap: the count.
    assert_eq!(
        run_default(&[open(3, 0.0), open(2, 1.0)]).unwrap_err(),
        ConstructError::SegmentCount {
            section: 1,
            expected: 3,
            found: 2
        }
    );
}

#[test]
fn sections_are_checked_in_index_order_and_the_first_error_wins() {
    // Section 1 has the wrong count; section 2 has a gap: section 1.
    assert_eq!(
        run_default(&[open(2, 0.0), open(3, 1.0), with_gap(1.0, 0, 2.0)]).unwrap_err(),
        ConstructError::SegmentCount {
            section: 1,
            expected: 2,
            found: 3
        }
    );
    // Swapped: the gap, now in section 1, is named.
    assert!(matches!(
        run_default(&[open(2, 0.0), with_gap(1.0, 0, 2.0), open(3, 1.0)]).unwrap_err(),
        ConstructError::SectionGap { section: 1, .. }
    ));
    // An empty section 2 after a wrong count in section 1: section 1.
    assert_eq!(
        run_default(&[open(2, 0.0), open(3, 1.0), vec![]]).unwrap_err(),
        ConstructError::SegmentCount {
            section: 1,
            expected: 2,
            found: 3
        }
    );
}

#[test]
fn closure_is_checked_after_every_section_has_passed_the_per_section_checks() {
    // [closed, open, wrong count]: sections 0 and 1 are mixed, but the count of section 2 is a
    // per-section check and comes first.
    assert_eq!(
        run_default(&[closed(4, 0.0), open(4, 1.0), open(5, 2.0)]).unwrap_err(),
        ConstructError::SegmentCount {
            section: 2,
            expected: 4,
            found: 5
        }
    );
    // The same for a gap in the last section.
    assert!(matches!(
        run_default(&[open(2, 0.0), closed(2, 1.0), with_gap(1.0, 0, 2.0)]).unwrap_err(),
        ConstructError::SectionGap { section: 2, .. }
    ));
    // A mixed pair whose second section also has the wrong count: the count of section 1 is
    // named, not the closure.
    assert_eq!(
        run_default(&[closed(4, 0.0), open(5, 1.0)]).unwrap_err(),
        ConstructError::SegmentCount {
            section: 1,
            expected: 4,
            found: 5
        }
    );
}

// ---------------------------------------------------------------- as_given

#[test]
fn as_given_still_raises_every_pass_one_error() {
    for linear in LINEARS {
        let g = |sections: &[Section]| run_as_given(sections, linear, ANGULAR).unwrap_err();
        assert_eq!(
            g(&[open(4, 0.0), open(5, 1.0)]),
            ConstructError::SegmentCount {
                section: 1,
                expected: 4,
                found: 5
            }
        );
        assert_eq!(
            g(&[open(2, 0.0), vec![]]),
            ConstructError::EmptySection { section: 1 }
        );
        assert_eq!(
            g(&[open(2, 0.0), with_gap(linear, 0, 1.0)]),
            ConstructError::SectionGap {
                section: 1,
                segment: 0,
                distance: linear
            }
        );
        assert_eq!(
            g(&[square_closing_at(0.0, 0.0), square_closing_at(linear, 1.0)]),
            ConstructError::MixedSectionClosure { open: 1, closed: 0 }
        );
    }
}

#[test]
fn as_given_accepts_what_is_one_ulp_inside_the_thresholds_and_returns_it_bit_for_bit() {
    let sections = [
        open(2, 0.0),
        with_gap(down(LINEAR), 0, 1.0),
        with_gap(0.0, 1, 2.0),
    ];
    let lined = run_as_given(&sections, LINEAR, ANGULAR).unwrap();
    assert_eq!(lined.sections, sections.to_vec());
    assert_eq!(lined.changes, vec![UNCHANGED; 3]);
}

#[test]
fn as_given_asks_for_no_orientation_and_moves_no_start() {
    // A closed section with no area at all, and a closed section that would be turned and
    // shifted: neither is looked at.
    let flat = closed_polygon(&[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let sections = vec![flat.clone(), flat];
    let lined = run_as_given(&sections, LINEAR, ANGULAR).unwrap();
    assert_eq!(lined.sections, sections);
    assert_eq!(lined.changes, vec![UNCHANGED; 2]);

    let mirrored = map_points(&square(1.0), |q| [-q[0], q[1], q[2]]);
    let sections = vec![square(0.0), rotate_list(&mirrored, 2)];
    let lined = run_as_given(&sections, LINEAR, ANGULAR).unwrap();
    assert_eq!(lined.sections, sections);
    assert_eq!(lined.changes, vec![UNCHANGED; 2]);
}

// ---------------------------------------------------------------- open sections: the turn tie
// Section 0 is `a`; section 1 is turned when the sum of the products of corresponding joints is
// greater for the turned joints (the joints nearer, exactly). An exact tie keeps the section as
// given: the rule is `turned > given`, strict.
//
// a = (-1,0,0), (0,0,0), (1,0,0); b = (x0, -1, 1), (0, 0, 1), (x2, 1, 1). Then
//   given  = a0.b0 + a1.b1 + a2.b2 = -x0 + x2
//   turned = a0.b2 + a1.b1 + a2.b0 = -x2 + x0
// so `given - turned = 2 (x2 - x0)`: the sign of one subtraction, exact in rationals.

fn open_a() -> Section {
    open_polyline(&[[-1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
}

fn open_b(x0: f64, x2: f64) -> Section {
    open_polyline(&[[x0, -1.0, 1.0], [0.0, 0.0, 1.0], [x2, 1.0, 1.0]])
}

fn kept(lined: &LinedUp, b: &Section) {
    assert_eq!(lined.changes[1], UNCHANGED);
    assert_eq!(&lined.sections[1], b);
}

fn turned_result(lined: &LinedUp, b: &Section) {
    assert_eq!(
        lined.changes[1],
        SectionChange::new(true, StartMove::Unchanged)
    );
    assert_eq!(lined.sections[1], turned(b));
}

#[test]
fn an_exact_tie_between_given_and_turned_keeps_the_open_section_as_given() {
    // x0 = x2 = 0: given = turned = 0.
    let b = open_b(0.0, 0.0);
    kept(&run_default(&[open_a(), b.clone()]).unwrap(), &b);
    // One segment: a = (-1,0,0), (1,0,0); b = (0,-1,1), (0,1,1): both sums are 0.
    let a1 = open_polyline(&[[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let b1 = open_polyline(&[[0.0, -1.0, 1.0], [0.0, 1.0, 1.0]]);
    kept(&run_default(&[a1, b1.clone()]).unwrap(), &b1);
}

#[test]
fn a_one_subnormal_unit_on_one_coordinate_breaks_the_open_tie_in_the_true_direction() {
    // x0 = +TINY, x2 = 0: given = -TINY, turned = +TINY: turned wins by 2 TINY.
    let b = open_b(TINY, 0.0);
    turned_result(&run_default(&[open_a(), b.clone()]).unwrap(), &b);
    // x0 = -TINY: given = +TINY, turned = -TINY: as given.
    let b = open_b(-TINY, 0.0);
    kept(&run_default(&[open_a(), b.clone()]).unwrap(), &b);
    // x2 = +TINY: given = +TINY: as given. x2 = -TINY: turned.
    let b = open_b(0.0, TINY);
    kept(&run_default(&[open_a(), b.clone()]).unwrap(), &b);
    let b = open_b(0.0, -TINY);
    turned_result(&run_default(&[open_a(), b.clone()]).unwrap(), &b);
}

#[test]
fn a_one_ulp_difference_at_normal_scale_decides_the_open_turn_exactly() {
    // x0 = x, x2 = x: a tie, whatever x is. Then x2 one ulp above or below x: given - turned =
    // 2 (x2 - x0) is exactly 2 ulp(x), far below what the f64 sums (about x) can show.
    for x in [pow2(-30), 1.0, pow2(40)] {
        let tie = open_b(x, x);
        kept(&run_default(&[open_a(), tie.clone()]).unwrap(), &tie);

        let above = open_b(x, up(x));
        kept(&run_default(&[open_a(), above.clone()]).unwrap(), &above);

        let below = open_b(x, down(x));
        turned_result(&run_default(&[open_a(), below.clone()]).unwrap(), &below);
    }
}

#[test]
fn the_open_tie_is_the_same_every_time() {
    let b = open_b(pow2(-30), pow2(-30));
    let first = run_default(&[open_a(), b.clone()]).unwrap();
    for _ in 0..100 {
        assert_eq!(run_default(&[open_a(), b.clone()]).unwrap(), first);
    }
}

#[test]
fn the_turn_of_an_open_section_is_decided_against_the_section_before_as_lined_up() {
    // One segment each; all products are integers.
    //   a = (0,0,0) (5,0,0)    b = (0,0,1) (3,4,1)    c = (0,0,2) (-3,4,2)
    // b against a: given 15, turned 0: as given.
    // c against b: given 2 + 9 = 11, turned 2 + 2 = 4: as given.
    // c against a, which is not what is asked: given -15, turned 0: it would turn.
    let a = open_polyline(&[[0.0, 0.0, 0.0], [5.0, 0.0, 0.0]]);
    let b = open_polyline(&[[0.0, 0.0, 1.0], [3.0, 4.0, 1.0]]);
    let c = open_polyline(&[[0.0, 0.0, 2.0], [-3.0, 4.0, 2.0]]);
    let lined = run_default(&[a, b.clone(), c.clone()]).unwrap();
    assert_eq!(lined.changes, vec![UNCHANGED; 3]);
    assert_eq!(lined.sections[1], b);
    assert_eq!(lined.sections[2], c);
}
