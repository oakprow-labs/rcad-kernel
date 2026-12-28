//! `split_sections_at` at its edges: a point on an existing joint, the length of a piece against
//! the linear tolerance, and the order of the points.
//!
//! A piece whose length is less than or equal to the linear tolerance is an error: under and at
//! it fail, strictly over it is cut. The linear tolerance here is 2^-17 and the segment is
//! `(0, 0, 0)` to `(1, 0, 0)` over `[0, 1]`, so a cut at `t` leaves pieces of length exactly
//! `t` and `1 - t`.

use crate::common::sections::*;
use rcad_construct::{ConstructError, MatchPoint, MatchPoints, split_sections_at};

fn pts(list: &[(usize, f64)]) -> MatchPoints {
    MatchPoints::new(list.iter().map(|&(s, p)| MatchPoint::new(s, p)).collect())
}

fn run(sections: &[Section], lists: &[MatchPoints]) -> Result<Vec<Section>, ConstructError> {
    split_sections_at(sections, lists, tol(pow2(-17), 1e-11))
}

fn one_line() -> Vec<Section> {
    vec![vec![segment([0.0, 0.0, 0.0], [1.0, 0.0, 0.0])]]
}

fn zig() -> Section {
    zigzag(3, 0.0)
}

#[test]
fn a_point_on_an_existing_joint_adds_no_piece() {
    for list in [
        [(1, 0.0), (2, 0.0)],
        [(0, 1.0), (1, 1.0)],
        [(0, 1.0), (2, 0.0)],
    ] {
        let cut = run(&[zig()], &[pts(&list)]).unwrap();
        assert_eq!(cut[0], zig(), "{list:?}");
    }
}

#[test]
fn points_at_the_ends_of_an_open_section_add_no_piece() {
    let cut = run(&[zig()], &[pts(&[(0, 0.0), (1, 0.0), (2, 0.0), (2, 1.0)])]).unwrap();
    assert_eq!(cut[0].len(), 3);
}

#[test]
fn a_first_piece_just_under_at_and_just_over_the_tolerance() {
    let linear = pow2(-17);
    let under = run(&one_line(), &[pts(&[(0, down(linear))])]);
    assert!(
        matches!(
            under,
            Err(ConstructError::PieceTooShort {
                section: 0,
                piece: 0,
                ..
            })
        ),
        "{under:?}"
    );
    let at = run(&one_line(), &[pts(&[(0, linear)])]);
    assert!(
        matches!(at, Err(ConstructError::PieceTooShort { piece: 0, .. })),
        "{at:?}"
    );
    let over = run(&one_line(), &[pts(&[(0, up(linear))])]).unwrap();
    assert_eq!(over[0].len(), 2);
}

#[test]
fn a_last_piece_just_under_at_and_just_over_the_tolerance() {
    let linear = pow2(-17);
    let at = 1.0 - linear;
    let under = run(&one_line(), &[pts(&[(0, up(at))])]);
    assert!(
        matches!(under, Err(ConstructError::PieceTooShort { piece: 1, .. })),
        "{under:?}"
    );
    let exactly = run(&one_line(), &[pts(&[(0, at)])]);
    assert!(matches!(
        exactly,
        Err(ConstructError::PieceTooShort { piece: 1, .. })
    ));
    let over = run(&one_line(), &[pts(&[(0, down(at))])]).unwrap();
    assert_eq!(over[0].len(), 2);
}

#[test]
fn the_end_of_a_segment_and_the_start_of_the_next_are_one_place() {
    let result = run(&[zig()], &[pts(&[(0, 1.0), (1, 0.0)])]);
    assert_eq!(
        result,
        Err(ConstructError::MatchPointsNotAscending {
            section: 0,
            point: 1
        })
    );
}

#[test]
fn in_a_closed_section_the_start_and_the_end_are_one_place() {
    let result = run(&[unit_square(0.0)], &[pts(&[(0, 0.0), (3, 1.0)])]);
    assert_eq!(
        result,
        Err(ConstructError::MatchPointsNotAscending {
            section: 0,
            point: 1
        })
    );
    let corners = pts(&[(1, 0.0), (2, 0.0), (3, 0.0), (3, 1.0)]);
    let cut = run(&[unit_square(0.0)], &[corners]).unwrap();
    assert_eq!(cut[0], rotate_list(&unit_square(0.0), 1));
}

#[test]
fn points_out_of_order_name_the_first_one_that_is_not_after_the_one_before() {
    for list in [
        [(1, 0.5), (0, 0.5)],
        [(1, 0.5), (1, 0.25)],
        [(1, 0.5), (1, 0.5)],
    ] {
        let result = run(&[zig()], &[pts(&list)]);
        assert_eq!(
            result,
            Err(ConstructError::MatchPointsNotAscending {
                section: 0,
                point: 1
            }),
            "{list:?}"
        );
    }
}

#[test]
fn the_section_and_point_of_an_order_error_are_the_first_in_index_order() {
    let ok = pts(&[(0, 0.5), (1, 0.5)]);
    let bad = pts(&[(1, 0.5), (0, 0.5)]);
    let straight = open_polyline(&[[0.0; 3], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
    let result = run(&[straight.clone(), straight], &[ok, bad]);
    assert_eq!(
        result,
        Err(ConstructError::MatchPointsNotAscending {
            section: 1,
            point: 1
        })
    );
}
