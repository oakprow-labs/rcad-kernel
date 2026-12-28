//! `split_sections_at`: cutting sections at matching points, each a segment and a parameter in
//! that segment's own domain.
//!
//! Oracles: every output point is the original curve's point at the mapped parameter; a circle
//! cut at four equal angles gives four equal arcs; a section cut at its own corners is unchanged
//! and lofts to the same surface; a rounded rectangle cut at the middles of its arcs has the four
//! pieces of a square. Boundaries are in `split_sections_boundaries.rs`, errors in
//! `split_sections_errors.rs`.

use crate::common::sections::*;
use geometry::Point3;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{LoftOptions, MatchPoint, MatchPoints, loft, split_sections_at};
use std::f64::consts::FRAC_1_SQRT_2;

fn t() -> numeric::Tolerance {
    tol(1e-5, 1e-11)
}

pub fn points(list: &[(usize, f64)]) -> MatchPoints {
    MatchPoints::new(list.iter().map(|&(s, p)| MatchPoint::new(s, p)).collect())
}

fn split(sections: &[Section], lists: &[MatchPoints]) -> Vec<Section> {
    split_sections_at(sections, lists, t()).unwrap()
}

fn close(a: Point3, b: Point3, error: f64) -> bool {
    (a - b).length() <= error
}

#[test]
fn circle_cut_at_four_equal_angles_gives_four_equal_arcs() {
    let circle = circle_section(2.0, 0.0, 0.0);
    let cut = split(
        std::slice::from_ref(&circle),
        &[points(&[(0, 0.0), (0, 0.25), (0, 0.5), (0, 0.75)])],
    );
    assert_eq!(cut[0].len(), 4);
    let chord = 2.0 * std::f64::consts::SQRT_2;
    for (k, piece) in cut[0].iter().enumerate() {
        let (a, b) = (piece.domain().start(), piece.domain().end());
        assert_eq!((a, b), (k as f64 / 4.0, (k + 1) as f64 / 4.0));
        let first = piece.point_at(a).unwrap();
        let last = piece.point_at(b).unwrap();
        assert!(((last - first).length() - chord).abs() < 1e-12);
        let middle = piece.point_at((a + b) / 2.0).unwrap();
        assert!((middle.x.hypot(middle.y) - 2.0).abs() < 1e-12);
    }
}

#[test]
fn every_output_point_is_the_original_point_at_the_same_parameter() {
    let circle = circle_section(2.0, 0.3, 1.0);
    let cut = split(
        std::slice::from_ref(&circle),
        &[points(&[(0, 0.1), (0, 0.35), (0, 0.8)])],
    );
    assert_eq!(cut[0].len(), 3);
    // The last piece wraps the seam: [0.8, 1] then [0, 0.1], the second moved to start at 1.
    let original = &circle[0];
    for piece in &cut[0][..2] {
        let (a, b) = (piece.domain().start(), piece.domain().end());
        for i in 0..=8 {
            let u = a + (b - a) * f64::from(i) / 8.0;
            assert!(close(
                piece.point_at(u).unwrap(),
                original.point_at(u).unwrap(),
                1e-12
            ));
        }
    }
    let wrapped = &cut[0][2];
    assert_eq!(wrapped.domain().start(), 0.8);
    for i in 0..=8 {
        let u = 0.8 + 0.2 * f64::from(i) / 8.0;
        assert!(close(
            wrapped.point_at(u).unwrap(),
            original.point_at(u).unwrap(),
            1e-12
        ));
        let v = 1.0 + 0.1 * f64::from(i) / 8.0;
        let back = original.point_at(0.1 * f64::from(i) / 8.0).unwrap();
        assert!(close(wrapped.point_at(v).unwrap(), back, 1e-12));
    }
}

#[test]
fn a_section_cut_at_its_own_corners_is_unchanged_and_lofts_the_same() {
    let sections = [unit_square(0.0), unit_square(2.0)];
    let corners = points(&[(0, 0.0), (1, 0.0), (2, 0.0), (3, 0.0)]);
    let cut = split(&sections, &[corners.clone(), corners]);
    assert_eq!(cut, sections.to_vec());
    let options = LoftOptions::default();
    assert_eq!(
        loft(&cut, options, t()).unwrap(),
        loft(&sections, options, t()).unwrap()
    );
}

/// A rounded rectangle of half sides 2 and 1, corner radius 0.5, counter-clockwise from the
/// bottom line: line, arc, line, arc, line, arc, line, arc. Arcs are exact quarter conics over
/// `[0, 1]`.
fn rounded_rectangle() -> Section {
    let (a, b, r) = (2.0, 1.0, 0.5);
    let line = |p: [f64; 2], q: [f64; 2]| segment([p[0], p[1], 0.0], [q[0], q[1], 0.0]);
    let arc = |p: [f64; 2], c: [f64; 2], q: [f64; 2]| {
        NurbsCurve::new(
            KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
            vec![
                pt([p[0], p[1], 0.0]),
                pt([c[0], c[1], 0.0]),
                pt([q[0], q[1], 0.0]),
            ],
            vec![1.0, FRAC_1_SQRT_2, 1.0],
        )
        .unwrap()
    };
    vec![
        line([-a + r, -b], [a - r, -b]),
        arc([a - r, -b], [a, -b], [a, -b + r]),
        line([a, -b + r], [a, b - r]),
        arc([a, b - r], [a, b], [a - r, b]),
        line([a - r, b], [-a + r, b]),
        arc([-a + r, b], [-a, b], [-a, b - r]),
        line([-a, b - r], [-a, -b + r]),
        arc([-a, -b + r], [-a, -b], [-a + r, -b]),
    ]
}

#[test]
fn a_rounded_rectangle_cut_at_the_arc_middles_matches_a_square() {
    let rounded = rounded_rectangle();
    let cut = split(
        std::slice::from_ref(&rounded),
        &[points(&[(1, 0.5), (3, 0.5), (5, 0.5), (7, 0.5)])],
    );
    assert_eq!(cut[0].len(), 4);
    let (a, b, r) = (2.0, 1.0, 0.5);
    let m = r * (1.0 - FRAC_1_SQRT_2);
    let corners = [
        [a - m, -b + m],
        [a - m, b - m],
        [-a + m, b - m],
        [-a + m, -b + m],
    ];
    for (k, piece) in cut[0].iter().enumerate() {
        let start = piece.point_at(piece.domain().start()).unwrap();
        let end = piece.point_at(piece.domain().end()).unwrap();
        assert!(
            close(start, pt([corners[k][0], corners[k][1], 0.0]), 1e-12),
            "{k}"
        );
        assert!(close(
            end,
            pt([corners[(k + 1) % 4][0], corners[(k + 1) % 4][1], 0.0]),
            1e-12
        ));
    }
    // A square lofts to it: the same four segments.
    let square = closed_polygon(&[[a, -b, 0.0], [a, b, 0.0], [-a, b, 0.0], [-a, -b, 0.0]]);
    assert!(
        loft(
            &[cut[0].clone(), translate(&square, [0.0, 0.0, 1.0])],
            LoftOptions::default(),
            t()
        )
        .is_ok()
    );
    // Piece 0 is the second half of the first arc, the whole right line and the first half of
    // the next arc, each part's parameter moved on from the one before.
    let piece = &cut[0][0];
    assert_eq!(piece.domain().start(), 0.5);
    for i in 0..=8 {
        let u = 0.5 + 0.5 * f64::from(i) / 8.0;
        assert!(close(
            piece.point_at(u).unwrap(),
            rounded[1].point_at(u).unwrap(),
            1e-12
        ));
        let u = 1.0 + f64::from(i) / 8.0;
        assert!(close(
            piece.point_at(u).unwrap(),
            rounded[2].point_at(u - 1.0).unwrap(),
            1e-12
        ));
        let u = 2.0 + 0.5 * f64::from(i) / 8.0;
        assert!(close(
            piece.point_at(u).unwrap(),
            rounded[3].point_at(u - 2.0).unwrap(),
            1e-12
        ));
    }
}

#[test]
fn an_unlisted_smooth_joint_of_an_open_section_is_joined() {
    let line = open_polyline(&[
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [3.0, 0.0, 0.0],
    ]);
    let cut = split(
        std::slice::from_ref(&line),
        &[points(&[(1, 0.0), (2, 0.5)])],
    );
    assert_eq!(cut[0].len(), 3);
    assert_eq!(cut[0][0], line[0]);
    // Segment 1 whole, then the first half of segment 2, moved on to start at 1.
    let middle = &cut[0][1];
    assert_eq!((middle.domain().start(), middle.domain().end()), (0.0, 1.5));
    assert!(close(
        middle.point_at(1.25).unwrap(),
        pt([2.25, 0.0, 0.0]),
        1e-12
    ));
    assert_eq!(end_of(&cut[0][2]), [3.0, 0.0, 0.0]);
    assert!(close(
        cut[0][2].point_at(cut[0][2].domain().start()).unwrap(),
        pt([2.5, 0.0, 0.0]),
        1e-12
    ));
}
