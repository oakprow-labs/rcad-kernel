//! A loft is one `Loft` made of pieces: `loft_sections` returns a single `Loft`
//! and `Loft::pieces()` gives its pieces in order. Sharp sections are the
//! creases between pieces, and a loft with no sharp section is one piece.

use crate::common::*;
use rcad_construct::{Loft, LoftOptions, LoftPiece, LoftSection, loft, loft_sections};

fn stack(n: usize, flags: &[usize]) -> Vec<LoftSection> {
    (0..n)
        .map(|i| {
            let z = 3.0 * i as f64;
            let s = LoftSection::curves(vec![line_curve(p(0.0, 0.0, z), p(2.0, 0.0, z), 0.0, 1.0)]);
            if flags.contains(&i) { s.sharp() } else { s }
        })
        .collect()
}

fn build(n: usize, flags: &[usize]) -> Loft {
    loft_sections(&stack(n, flags), LoftOptions::default(), tolerance()).unwrap()
}

#[test]
fn no_sharp_section_is_exactly_one_piece() {
    for n in 2..=5 {
        let l = build(n, &[]);
        assert_eq!(l.pieces().len(), 1, "n = {n}");
        assert_eq!(l.pieces()[0].sections.len(), n);
    }
}

#[test]
fn loft_is_the_one_piece_of_loft_sections_without_flags() {
    let curves: Vec<Vec<_>> = (0..4)
        .map(|i| {
            let z = 3.0 * i as f64;
            vec![line_curve(p(0.0, 0.0, z), p(2.0, 0.0, z), 0.0, 1.0)]
        })
        .collect();
    let plain = loft(&curves, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(plain, build(4, &[]));
    assert_eq!(plain.pieces().len(), 1);
}

#[test]
fn sharp_sections_split_the_loft_into_pieces_in_order() {
    let l = build(6, &[2, 4]);
    let counts: Vec<usize> = l.pieces().iter().map(|q| q.sections.len()).collect();
    assert_eq!(counts, vec![3, 3, 2]);
}

#[test]
fn neighbouring_pieces_meet_at_the_sharp_section_curve() {
    let l = build(5, &[1, 3]);
    assert_eq!(l.pieces().len(), 3);
    for pair in l.pieces().windows(2) {
        let (a, b): (&LoftPiece, &LoftPiece) = (&pair[0], &pair[1]);
        assert_eq!(a.sections.last(), b.sections.first());
        let (sa, sb) = (&a.surfaces[0], &b.surfaces[0]);
        let (u, ua) = (sa.u_domain().start(), sa.u_domain().end());
        for t in [u, 0.5 * (u + ua), ua] {
            assert_eq!(sa.point_at(t, 1.0).unwrap(), sb.point_at(t, 0.0).unwrap());
        }
    }
}

#[test]
fn the_outer_sections_of_the_loft_are_the_outer_sections_of_the_outer_pieces() {
    let l = build(5, &[2]);
    let first = l.pieces().first().unwrap();
    let last = l.pieces().last().unwrap();
    assert_eq!(first.sections.len() + last.sections.len(), 6);
    assert_eq!(first.parameters.first(), Some(&0.0));
    assert_eq!(last.parameters.last(), Some(&1.0));
}

#[test]
fn a_section_gives_back_what_it_was_made_of() {
    let curves = vec![line_curve(p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0), 0.0, 1.0)];
    let section = LoftSection::curves(curves.clone());
    assert_eq!(section.segments(), Some(curves.as_slice()));
    assert!(!section.is_sharp());
    let sharp = section.sharp();
    assert_eq!(sharp.segments(), Some(curves.as_slice()));
    assert!(sharp.is_sharp());

    assert_eq!(
        LoftSection::curves(Vec::new()).segments(),
        Some([].as_slice())
    );
    let point = LoftSection::point(p(1.0, 2.0, 3.0));
    assert_eq!(point.segments(), None);
    assert!(!point.is_sharp() && point.sharp().is_sharp());
}
