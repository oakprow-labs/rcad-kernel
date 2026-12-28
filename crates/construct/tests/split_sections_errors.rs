//! `split_sections_at`: the errors, and what is checked first.
//!
//! Order: `EmptySection`, `SectionGap` and `MixedSectionClosure` for the sections; then
//! `MatchPointListCount`, `NoMatchPoints` and `MatchPointCount`; then section by section
//! `MatchPointOutOfRange`, `MatchPointsNotAscending`, `UnlistedCrease` and `PieceTooShort`.

use crate::common::sections::*;
use geometry::{Curve, Side};
use rcad_construct::{ConstructError, MatchPoint, MatchPoints, split_sections_at};
use std::f64::consts::FRAC_PI_2;

fn pts(list: &[(usize, f64)]) -> MatchPoints {
    MatchPoints::new(list.iter().map(|&(s, p)| MatchPoint::new(s, p)).collect())
}

fn run(sections: &[Section], lists: &[MatchPoints]) -> Result<Vec<Section>, ConstructError> {
    split_sections_at(sections, lists, tol(1e-5, 1e-11))
}

#[test]
fn a_crease_that_is_not_listed_is_an_error_naming_the_joint() {
    let zig = zigzag(3, 0.0);
    let result = run(&[zig], &[pts(&[(0, 0.5), (2, 0.5)])]);
    match result {
        Err(ConstructError::UnlistedCrease {
            section: 0,
            joint: 1,
            angle,
        }) => {
            assert!(angle > 0.5, "{angle}");
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_seam_of_a_closed_section_is_a_joint_too() {
    let square = unit_square(0.0);
    let result = run(&[square], &[pts(&[(1, 0.0), (2, 0.0), (3, 0.0)])]);
    assert!(
        matches!(
            result,
            Err(ConstructError::UnlistedCrease {
                section: 0,
                joint: 0,
                ..
            })
        ),
        "{result:?}"
    );
}

#[test]
fn a_joint_is_a_crease_at_the_angular_tolerance_and_smooth_just_under_it() {
    // Tangents (1, 0, 0) and (0, 1, 0): a quarter turn, exactly pi / 2.
    let bend = open_polyline(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0]]);
    let angle = nurbs::angle_between(
        bend[0]
            .tangent_from(1.0, Side::Before, tol(1e-5, 1e-11))
            .unwrap(),
        bend[1]
            .tangent_from(0.0, Side::After, tol(1e-5, 1e-11))
            .unwrap(),
    )
    .unwrap();
    assert_eq!(angle, FRAC_PI_2);
    let with = |angular: f64| {
        split_sections_at(
            std::slice::from_ref(&bend),
            &[pts(&[(1, 0.5)])],
            tol(1e-5, angular),
        )
    };
    assert!(matches!(
        with(FRAC_PI_2),
        Err(ConstructError::UnlistedCrease { joint: 1, .. })
    ));
    assert!(matches!(
        with(down(FRAC_PI_2)),
        Err(ConstructError::UnlistedCrease { .. })
    ));
    assert_eq!(with(up(FRAC_PI_2)).unwrap()[0].len(), 2);
}

#[test]
fn the_number_of_lists_must_be_the_number_of_sections() {
    let result = run(&[zigzag(2, 0.0), zigzag(2, 1.0)], &[pts(&[(0, 0.5)])]);
    assert_eq!(
        result,
        Err(ConstructError::MatchPointListCount {
            sections: 2,
            lists: 1
        })
    );
}

#[test]
fn every_section_has_the_number_of_points_of_the_first() {
    let result = run(
        &[zigzag(2, 0.0), zigzag(2, 1.0)],
        &[pts(&[(0, 0.5)]), pts(&[(0, 0.5), (1, 0.5)])],
    );
    assert_eq!(
        result,
        Err(ConstructError::MatchPointCount {
            section: 1,
            expected: 1,
            found: 2
        })
    );
}

#[test]
fn a_section_with_no_points_is_an_error() {
    let result = run(&[zigzag(2, 0.0)], &[pts(&[])]);
    assert_eq!(result, Err(ConstructError::NoMatchPoints { section: 0 }));
}

#[test]
fn a_point_outside_its_segment_is_an_error() {
    let zig = zigzag(2, 0.0);
    for bad in [
        (2, 0.5),
        (0, 1.5),
        (0, -0.5),
        (0, f64::NAN),
        (0, f64::INFINITY),
        (0, up(1.0)),
    ] {
        let result = run(std::slice::from_ref(&zig), &[pts(&[(0, 0.25), bad])]);
        assert!(
            matches!(
                result,
                Err(ConstructError::MatchPointOutOfRange {
                    section: 0,
                    point: 1
                })
            ),
            "{bad:?}: {result:?}"
        );
    }
}

#[test]
fn the_ends_of_the_domain_are_in_range() {
    let line = zigzag(1, 0.0);
    assert_eq!(
        run(std::slice::from_ref(&line), &[pts(&[(0, 0.0)])]).unwrap()[0],
        line
    );
    assert_eq!(
        run(std::slice::from_ref(&line), &[pts(&[(0, 1.0)])]).unwrap()[0],
        line
    );
}

#[test]
fn the_sections_are_checked_before_the_points() {
    assert_eq!(
        run(&[vec![]], &[pts(&[(0, 0.5)])]),
        Err(ConstructError::EmptySection { section: 0 })
    );
    let gap = vec![
        segment([0.0; 3], [1.0, 0.0, 0.0]),
        segment([2.0, 0.0, 0.0], [3.0, 0.0, 0.0]),
    ];
    assert!(matches!(
        run(&[gap], &[pts(&[(9, 0.5)])]),
        Err(ConstructError::SectionGap {
            section: 0,
            segment: 0,
            ..
        })
    ));
    let result = run(
        &[zigzag(3, 0.0), unit_square(0.0)],
        &[pts(&[(0, 0.5)]), pts(&[(0, 0.5)])],
    );
    assert_eq!(
        result,
        Err(ConstructError::MixedSectionClosure { open: 0, closed: 1 })
    );
}

#[test]
fn no_sections_give_no_sections() {
    assert_eq!(run(&[], &[]).unwrap(), Vec::<Section>::new());
}

#[test]
fn sections_may_have_different_numbers_of_segments() {
    let result = run(
        &[zigzag(3, 0.0), zigzag(2, 1.0)],
        &[pts(&[(0, 0.5), (2, 0.5)]), pts(&[(0, 0.5), (1, 0.5)])],
    );
    assert!(
        matches!(
            result,
            Err(ConstructError::UnlistedCrease { section: 0, .. })
        ),
        "{result:?}"
    );
    let straight = |n: usize, z: f64| {
        let joints: Vec<Xyz> = (0..=n).map(|i| [i as f64, 0.0, z]).collect();
        open_polyline(&joints)
    };
    let result = run(
        &[straight(3, 0.0), straight(2, 1.0)],
        &[
            pts(&[(0, 0.5), (1, 0.5), (2, 0.5)]),
            pts(&[(0, 0.5), (0, 0.75), (1, 0.5)]),
        ],
    )
    .unwrap();
    assert_eq!((result[0].len(), result[1].len()), (4, 4));
}
