//! P4-15: end derivatives with sharp sections and point ends.
//!
//! Decisions under test: the derivatives are given at the loft's outer ends
//! only (the start of the first piece, the end of the last); a sharp section is
//! a plain crease with no derivative condition; each piece has its own degree
//! and counts the derivatives at the ends it touches as conditions; a point
//! section has no control points to take vectors, so derivatives there are
//! refused.

use crate::common;
use crate::ends_common;

use common::*;
use ends_common::*;
use geometry::{Surface, Vector3};
use rcad_construct::{
    ConstructError, LoftEnd, LoftEnds, LoftOptions, LoftSection, loft_sections, loft_with_ends,
};

fn section(k: usize) -> LoftSection {
    LoftSection::curves(line_section(k))
}

/// Sections 0..n of lines, those at `sharp` flagged.
fn row(n: usize, sharp: &[usize]) -> Vec<LoftSection> {
    (0..n)
        .map(|k| {
            if sharp.contains(&k) {
                section(k).sharp()
            } else {
                section(k)
            }
        })
        .collect()
}

fn up() -> Vector3 {
    v(0.0, 0.0, 2.0)
}

fn tangent(t: Vector3) -> rcad_construct::EndDerivatives {
    derivatives(vec![vec![t; 2]], None)
}

fn tangent_and_curvature(t: Vector3, c: Vector3) -> rcad_construct::EndDerivatives {
    derivatives(vec![vec![t; 2]], Some(vec![vec![c; 2]]))
}

fn degrees(l: &rcad_construct::Loft) -> Vec<usize> {
    l.pieces()
        .iter()
        .map(|piece| piece.surfaces[0].v_degree())
        .collect()
}

#[test]
fn free_ends_are_loft_sections_bit_for_bit_with_sharp_sections() {
    let sections = row(6, &[2, 4]);
    let a = loft_sections(&sections, LoftOptions::default(), tolerance()).unwrap();
    let b = loft_with_ends(
        &sections,
        &LoftEnds::default(),
        LoftOptions::default(),
        tolerance(),
    )
    .unwrap();
    assert_eq!(a, b);
}

#[test]
fn derivatives_are_given_at_the_outer_ends_of_a_split_loft() {
    let sections = row(5, &[2]);
    let first = tangent_and_curvature(up(), v(0.0, 0.5, 0.0));
    let last = tangent_and_curvature(up() * 1.5, v(0.25, 0.0, 0.0));
    let ends = loft_ends(Some(first), Some(last));
    let l = loft_with_ends(&sections, &ends, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(l.pieces().len(), 2);

    let start = &l.pieces()[0].surfaces[0];
    let u = start.u_domain().start() * 0.5 + start.u_domain().end() * 0.5;
    let d = start.derivatives(u, 0.0, 2).unwrap();
    assert_vector(
        d.get(0, 1).unwrap(),
        [0.0, 0.0, 2.0],
        1e-9,
        "S_v at the start",
    );
    assert_vector(
        d.get(0, 2).unwrap(),
        [0.0, 0.5, 0.0],
        1e-9,
        "S_vv at the start",
    );

    let end = &l.pieces()[1].surfaces[0];
    let d = end.derivatives(u, 1.0, 2).unwrap();
    assert_vector(
        d.get(0, 1).unwrap(),
        [0.0, 0.0, 3.0],
        1e-9,
        "S_v at the end",
    );
    assert_vector(
        d.get(0, 2).unwrap(),
        [0.25, 0.0, 0.0],
        1e-9,
        "S_vv at the end",
    );
}

#[test]
fn a_sharp_section_has_no_derivative_condition_and_stays_a_crease() {
    let sections = row(5, &[2]);
    let ends = loft_ends(Some(tangent(up() * 0.5)), Some(tangent(up() * 3.0)));
    let l = loft_with_ends(&sections, &ends, LoftOptions::default(), tolerance()).unwrap();
    let (a, b) = (&l.pieces()[0].surfaces[0], &l.pieces()[1].surfaces[0]);
    let u = a.u_domain().start();
    let before = a.derivatives(u, 1.0, 1).unwrap().get(0, 1).unwrap();
    let after = b.derivatives(u, 0.0, 1).unwrap().get(0, 1).unwrap();
    // The two pieces meet at a crease: their v tangents there differ.
    assert!((before - after).length() > 1e-3, "{before:?} {after:?}");
}

#[test]
fn pieces_still_share_their_boundary_bit_for_bit() {
    let sections = row(6, &[2, 4]);
    let ends = loft_ends(Some(tangent(up())), Some(tangent_and_curvature(up(), up())));
    let l = loft_with_ends(&sections, &ends, LoftOptions::default(), tolerance()).unwrap();
    for pair in l.pieces().windows(2) {
        let (a, b) = (&pair[0].surfaces[0], &pair[1].surfaces[0]);
        let (rows_a, rows_b) = (v_count(a), v_count(b));
        for i in 0..a.u_knots().control_point_count() {
            let last = i * rows_a + rows_a - 1;
            let first = i * rows_b;
            assert_eq!(a.control_points()[last], b.control_points()[first]);
            assert_eq!(a.weights()[last].to_bits(), b.weights()[first].to_bits());
        }
    }
}

fn v_count(surface: &nurbs::NurbsSurface) -> usize {
    surface.control_points().len() / surface.u_knots().control_point_count()
}

#[test]
fn a_piece_between_sharp_sections_is_the_same_with_or_without_ends() {
    let sections = row(7, &[2, 4]);
    let plain_loft = loft_sections(&sections, LoftOptions::default(), tolerance()).unwrap();
    let ends = loft_ends(
        Some(tangent_and_curvature(up(), up())),
        Some(tangent_and_curvature(up(), up())),
    );
    let l = loft_with_ends(&sections, &ends, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(l.pieces()[1], plain_loft.pieces()[1]);
    assert_ne!(l.pieces()[0], plain_loft.pieces()[0]);
    assert_ne!(l.pieces()[2], plain_loft.pieces()[2]);
}

#[test]
fn each_piece_counts_only_the_derivatives_at_the_ends_it_touches() {
    // Pieces of 2 and 3 sections.
    let sections = row(4, &[1]);
    let free = loft_with_ends(
        &sections,
        &LoftEnds::default(),
        LoftOptions::default(),
        tolerance(),
    )
    .unwrap();
    assert_eq!(degrees(&free), [1, 2]);

    let first = loft_ends(Some(tangent(up())), None);
    let l = loft_with_ends(&sections, &first, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(degrees(&l), [2, 2]);

    let last = loft_ends(None, Some(tangent(up())));
    let l = loft_with_ends(&sections, &last, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(degrees(&l), [1, 3]);

    let both = loft_ends(Some(tangent(up())), Some(tangent_and_curvature(up(), up())));
    let l = loft_with_ends(&sections, &both, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(degrees(&l), [2, 3]);
}

#[test]
fn a_given_degree_is_checked_against_each_piece_with_its_own_derivatives() {
    // Pieces of 2 and 3 sections: degree 2 needs a condition more in the first.
    let sections = row(4, &[1]);
    let options = LoftOptions::default().with_degree(2);
    let run = |ends: &LoftEnds, options| loft_with_ends(&sections, ends, options, tolerance());

    assert_eq!(
        run(&LoftEnds::default(), options).err(),
        Some(ConstructError::InvalidDegree {
            degree: 2,
            sections: 2
        })
    );
    // A tangent at the start is that condition: s = 1 = degree - 1.
    let ends = loft_ends(Some(tangent(up())), None);
    assert!(run(&ends, options).is_ok());
    // A tangent at the end belongs to the last piece, not the first.
    let ends = loft_ends(None, Some(tangent(up())));
    assert_eq!(
        run(&ends, options).err(),
        Some(ConstructError::InvalidDegree {
            degree: 2,
            sections: 2
        })
    );
    // Degree 3: the first piece has enough with two derivatives, the second
    // piece (3 sections, none at its start) has not.
    let ends = loft_ends(Some(tangent_and_curvature(up(), up())), None);
    assert_eq!(
        run(&ends, LoftOptions::default().with_degree(3)).err(),
        Some(ConstructError::InvalidDegree {
            degree: 3,
            sections: 3
        })
    );
    // With the last end's tangent too, the second piece has 4 conditions.
    let ends = loft_ends(Some(tangent_and_curvature(up(), up())), Some(tangent(up())));
    assert!(run(&ends, LoftOptions::default().with_degree(3)).is_ok());
}

#[test]
fn too_many_derivatives_is_judged_at_the_degree_of_the_piece_they_touch() {
    // Pieces of 5 and 4 sections.
    let sections = row(8, &[4]);
    let both = tangent_and_curvature(up(), up());
    let run = |ends: &LoftEnds, degree| {
        loft_with_ends(
            &sections,
            ends,
            LoftOptions::default().with_degree(degree),
            tolerance(),
        )
    };
    // Two derivatives at an end: degree 3 (= count + 1) passes, 2 is refused.
    let first = loft_ends(Some(both.clone()), None);
    assert!(run(&first, 3).is_ok());
    assert_eq!(
        run(&first, 2).err(),
        Some(ConstructError::TooManyEndDerivatives {
            end: LoftEnd::First,
            count: 2,
            degree: 2
        })
    );
    let last = loft_ends(None, Some(both.clone()));
    assert!(run(&last, 3).is_ok());
    assert_eq!(
        run(&last, 2).err(),
        Some(ConstructError::TooManyEndDerivatives {
            end: LoftEnd::Last,
            count: 2,
            degree: 2
        })
    );
    // Both ends too many: the first is named.
    let ends = loft_ends(Some(both.clone()), Some(both));
    assert!(matches!(
        run(&ends, 2),
        Err(ConstructError::TooManyEndDerivatives {
            end: LoftEnd::First,
            ..
        })
    ));
}

#[test]
fn derivatives_given_for_a_point_end_are_refused() {
    let point = |p| LoftSection::point(p);
    let mut sections = vec![point(p(0.0, 0.0, -1.0))];
    sections.extend((0..3).map(section));
    let first = loft_ends(Some(tangent(up())), None);
    assert_eq!(
        loft_with_ends(&sections, &first, LoftOptions::default(), tolerance()).err(),
        Some(ConstructError::EndOnPoint {
            end: LoftEnd::First
        })
    );

    let mut sections: Vec<LoftSection> = (0..3).map(section).collect();
    sections.push(point(p(0.0, 0.0, 7.0)));
    let last = loft_ends(None, Some(tangent(up())));
    assert_eq!(
        loft_with_ends(&sections, &last, LoftOptions::default(), tolerance()).err(),
        Some(ConstructError::EndOnPoint { end: LoftEnd::Last })
    );
}

#[test]
fn a_point_at_one_end_does_not_stop_derivatives_at_the_other() {
    // The section at the far end is an open line: the point's row, whose first
    // and last control points coincide, must not make it look closed, so the
    // two end vectors of the line need not be equal.
    let mut sections = vec![LoftSection::point(p(0.0, 0.0, -1.0))];
    sections.extend((0..3).map(section));
    let last = derivatives(vec![vec![up(), up() * 2.0]], None);
    let ends = loft_ends(None, Some(last));
    let l = loft_with_ends(&sections, &ends, LoftOptions::default(), tolerance()).unwrap();
    assert!(l.pieces()[0].collapsed.v_start);
    let surface = &l.pieces()[0].surfaces[0];
    let d = surface
        .derivatives(surface.u_domain().start(), 1.0, 1)
        .unwrap();
    assert_vector(
        d.get(0, 1).unwrap(),
        [0.0, 0.0, 2.0],
        1e-9,
        "S_v at the end",
    );
}

#[test]
fn derivatives_are_checked_against_the_end_section_not_the_neighbour() {
    // Two segments at the last section, one set of vectors: refused by shape.
    let sections: Vec<LoftSection> = (0..3).map(section).collect();
    let ends = loft_ends(None, Some(derivatives(vec![vec![up(); 2]; 2], None)));
    assert!(matches!(
        loft_with_ends(&sections, &ends, LoftOptions::default(), tolerance()),
        Err(ConstructError::EndDerivativeSegments {
            end: LoftEnd::Last,
            order: 1,
            expected: 1,
            found: 2
        })
    ));
}
