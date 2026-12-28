//! Sharp sections of a lofted body (P4-29): each ends one layer of sides and
//! starts the next, so the surface has a crease there and no side has one inside.

use crate::extrude::{assert_volume, counts};
use crate::loft::{KINDS, Section, backwards, build, check, circle, mapped, p, row, square};
use construct::{ConstructError, LoftOptions, LoftSection};
use numeric::Tolerance;
use rcad_kernel::{LoftBodyOptions, LoftError};
use std::f64::consts::PI;
use topology::BodyKind;

/// The sections, with those at `sharp` marked.
fn marked(sections: &[Section], sharp: &[usize]) -> Vec<LoftSection> {
    let mut row = row(sections);
    for &at in sharp {
        row[at] = row[at].clone().sharp();
    }
    row
}

fn built(
    sections: &[LoftSection],
    options: &LoftBodyOptions,
    kind: BodyKind,
) -> Result<rcad_kernel::LayeredBody, LoftError> {
    build(sections, options, kind, Tolerance::default())
}

/// Sides of 2, 4, 2 and 4 mm at heights of 0, 3, 6 and 9 mm.
fn waist() -> [Section; 4] {
    [
        square(2.0, 0.0),
        square(4.0, 3.0),
        square(2.0, 6.0),
        square(4.0, 9.0),
    ]
}

/// The same body as the ruled loft: every section has its edges, and the faces and
/// the volume are those of two frustums.
#[test]
fn a_sharp_section_in_a_smooth_loft_makes_two_layers() {
    let sections = [square(2.0, 0.0), square(4.0, 3.0), square(2.0, 6.0)];
    let smooth = LoftBodyOptions::default();
    for kind in KINDS {
        let plain = built(&row(&sections), &smooth, kind).unwrap();
        let sharp = built(&marked(&sections, &[1]), &smooth, kind).unwrap();
        check(&sharp, &sections, kind, "sharp");
        let ruled = built(&row(&sections), &LoftBodyOptions::ruled(), kind).unwrap();
        assert_eq!(counts(sharp.body()), counts(ruled.body()));
        if kind == BodyKind::Solid {
            assert_volume(&sharp, 56.0, "sharp");
            // The sides double: four to a layer, and two caps.
            assert_eq!(plain.body().faces().len(), 6);
            assert_eq!(sharp.body().faces().len(), 10);
        }
    }
}

/// The section that is sharp need not be where lining up leaves it: it is lined
/// up and stays sharp.
#[test]
fn a_sharp_section_is_still_lined_up() {
    let sections = [square(2.0, 0.0), square(4.0, 3.0), square(2.0, 6.0)];
    let mut given = sections.clone();
    given[1].rotate_left(3);
    given[2] = backwards(&given[2]);
    given[2].rotate_left(1);
    for kind in KINDS {
        let options = LoftBodyOptions::default();
        let sharp = built(&marked(&given, &[1]), &options, kind).unwrap();
        check(&sharp, &sections, kind, "shifted");
    }
}

/// A circle's side has a seam. With one sharp section there are two such sides.
#[test]
fn a_sharp_circle_gives_two_sides_with_a_seam_each() {
    let sections = [circle(2.0, 0.0), circle(1.0, 3.0), circle(2.0, 6.0)];
    let options = LoftBodyOptions::default();
    for kind in KINDS {
        let sharp = built(&marked(&sections, &[1]), &options, kind).unwrap();
        check(&sharp, &sections, kind, "sharp circles");
        if kind == BodyKind::Solid {
            assert_eq!(counts(sharp.body()), [3, 5, 4, 4, 1]);
            // Two cones of 3 mm, from a radius of 2 to 1 and from 1 to 2.
            assert_volume(&sharp, 14.0 * PI, "sharp circles");
        }
    }
}

/// Smooth across the three sections on one side of the sharp one, and straight to
/// the first. The sides of the cross-section there are 4 - 8 v + 8 v^2 mm over
/// 6 mm of height, and 28 mm³ is the frustum between.
#[test]
fn the_pieces_of_a_loft_are_fitted_each_on_its_own() {
    let sections = waist();
    let expected = 28.0 + 224.0 / 5.0;
    let options = LoftBodyOptions::default();
    let mirrored: Vec<_> = sections.iter().rev().cloned().collect();
    for (sections, sharp, rings) in [(sections.to_vec(), 1, [0, 1, 3]), (mirrored, 2, [0, 2, 3])] {
        for kind in KINDS {
            let body = built(&marked(&sections, &[sharp]), &options, kind).unwrap();
            let rings: Vec<_> = rings.iter().map(|&k| sections[k].clone()).collect();
            check(&body, &rings, kind, "waist");
            if kind == BodyKind::Solid {
                assert_volume(&body, expected, "waist");
            }
        }
    }
}

/// The second and the second-last of four sections together: three layers, each a
/// frustum of 28 mm³, as in a ruled loft.
#[test]
fn sharp_sections_beside_both_ends() {
    let sections = waist();
    let options = LoftBodyOptions::default();
    for kind in KINDS {
        let body = built(&marked(&sections, &[1, 2]), &options, kind).unwrap();
        check(&body, &sections, kind, "beside the ends");
        if kind == BodyKind::Solid {
            assert_volume(&body, 84.0, "beside the ends");
        }
    }
}

/// Every inner section of a ruled loft is sharp already.
#[test]
fn a_sharp_flag_changes_nothing_in_a_ruled_loft() {
    let sections = waist();
    let ruled = LoftBodyOptions::ruled();
    for kind in KINDS {
        let plain = built(&row(&sections), &ruled, kind).unwrap();
        let sharp = built(&marked(&sections, &[1, 2]), &ruled, kind).unwrap();
        assert_eq!(counts(plain.body()), counts(sharp.body()));
        check(&sharp, &sections, kind, "ruled and sharp");
    }
}

/// A piece of two sections has degree 1 at most. A degree that is given holds
/// for every piece.
#[test]
fn a_degree_has_to_fit_every_piece() {
    let sections = waist();
    let sharp = marked(&sections, &[1]);
    let degree = |degree| {
        let fit = LoftOptions::default().with_degree(degree);
        built(
            &sharp,
            &LoftBodyOptions::default().with_fit(fit),
            BodyKind::Solid,
        )
    };
    assert!(degree(1).is_ok());
    let error = degree(2).unwrap_err();
    let expected = ConstructError::InvalidDegree {
        degree: 2,
        sections: 2,
    };
    assert_eq!(error, LoftError::Construct(expected));
}

/// There is nothing to split before the first section or after the last.
#[test]
fn a_sharp_end_section_is_refused() {
    let sections = [square(2.0, 0.0), square(4.0, 3.0), square(2.0, 6.0)];
    for (sharp, named) in [(vec![0], 0), (vec![2], 2), (vec![2, 0], 0), (vec![1, 2], 2)] {
        for options in [LoftBodyOptions::default(), LoftBodyOptions::ruled()] {
            for kind in KINDS {
                let error = built(&marked(&sections, &sharp), &options, kind).unwrap_err();
                assert!(
                    matches!(error, LoftError::SharpSection { section, .. } if section == named)
                );
            }
        }
    }
    let two = [square(2.0, 0.0), square(4.0, 3.0)];
    let error = built(
        &marked(&two, &[1]),
        &LoftBodyOptions::default(),
        BodyKind::Solid,
    );
    assert!(matches!(
        error.unwrap_err(),
        LoftError::SharpSection { section: 1, .. }
    ));
}

/// Sections on a straight line give a prism whatever the pieces are.
#[test]
fn pieces_of_different_degrees_join_in_one_body() {
    let leaning = |z: f64| mapped(&square(2.0, 0.0), |q| p(q.x + z, q.y - z, z));
    let sections = [0.0, 1.0, 2.0, 3.0].map(leaning);
    let options = LoftBodyOptions::default();
    let sharp = built(&marked(&sections, &[2]), &options, BodyKind::Solid).unwrap();
    let rings = [
        sections[0].clone(),
        sections[2].clone(),
        sections[3].clone(),
    ];
    check(&sharp, &rings, BodyKind::Solid, "leaning");
    assert_volume(&sharp, 12.0, "leaning");
}
