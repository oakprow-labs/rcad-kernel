//! `loft_sections(sections, options, tolerance)` with sharp sections (P4-14,
//! part 1): a flag on an inner section splits the loft there into two lofts
//! that share the section.
//!
//! Oracles (spec): sections on a bent polyline with every inner section sharp
//! give `ruled` between each pair; the shared section is the same net bit for
//! bit; without flags the result is `vec![loft(..)]`; every section is met in
//! every piece; without the flag the surface is smooth at the section, with it
//! the normals meet at the polyline's bend angle.
//!
//! The names `LoftSection`, `loft_sections` are provisional (owner question).
//! Where a test asserts bit-for-bit equality it says why: one side is a copy
//! of the other, or both run the same operations on the same values.

use crate::common;

use common::*;
use fit::Parameterization;
use geometry::{NormalScale, Point3, Side, Surface, Vector3};
use nurbs::{NurbsCurve, NurbsSurface, SurfaceDirection, find_surface_creases};
use rcad_construct::{
    CompatibleCurve, LoftOptions, LoftPiece, LoftSection, loft, loft_sections, ruled_surface,
};
use std::f64::consts::TAU;

// ---- helpers ----

/// A bent polyline in the plane x = 0. Steps (exact integers):
/// d1 = (0, 0, 3), d2 = (0, 4, 3), d3 = (0, 0, 3), d4 = (0, -3, 4),
/// d5 = (0, 0, 3).
const PATH: [[f64; 3]; 6] = [
    [0.0, 0.0, 0.0],
    [0.0, 0.0, 3.0],
    [0.0, 4.0, 6.0],
    [0.0, 4.0, 9.0],
    [0.0, 1.0, 13.0],
    [0.0, 1.0, 16.0],
];

/// The angle between consecutive steps of PATH at its inner points 1..=4,
/// derived with Python fractions from `cos = d.d' / (|d||d'|)` and
/// `sin = |d x d'| / (|d||d'|)`, every one a ratio of integers over 15:
///   d1,d2: dot 9,  |cross| 12, norms 3*5  -> cos 3/5, sin 4/5 -> atan2(4, 3)
///   d2,d3: dot 9,  |cross| 12, norms 5*3  -> cos 3/5, sin 4/5 -> atan2(4, 3)
///   d3,d4: dot 12, |cross| 9,  norms 3*5  -> cos 4/5, sin 3/5 -> atan2(3, 4)
///   d4,d5: dot 12, |cross| 9,  norms 5*3  -> cos 4/5, sin 3/5 -> atan2(3, 4)
fn bends() -> [f64; 4] {
    [
        4.0f64.atan2(3.0),
        4.0f64.atan2(3.0),
        3.0f64.atan2(4.0),
        3.0f64.atan2(4.0),
    ]
}

fn at(i: usize, k: f64) -> Point3 {
    p(k * PATH[i][0], k * PATH[i][1], k * PATH[i][2])
}

/// The first `n` sections: a line along x, length 2k, at each path point.
fn lines_on_path(n: usize, k: f64) -> Vec<NurbsCurve> {
    (0..n)
        .map(|i| {
            let c = at(i, k);
            line_curve(c, p(c.x + 2.0 * k, c.y, c.z), 0.0, 1.0)
        })
        .collect()
}

/// The first `n` sections: a circle of radius 1.5k about the axis z through
/// each path point.
fn circles_on_path(n: usize, k: f64) -> Vec<NurbsCurve> {
    (0..n)
        .map(|i| {
            circle_curve(
                frame(at(i, k), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
                1.5 * k,
                range(0.0, TAU),
            )
        })
        .collect()
}

/// Different degree, domain-free shapes, weights, all open: so that making
/// the sections compatible does real work.
fn mixed_open(n: usize, k: f64) -> Vec<NurbsCurve> {
    (0..n)
        .map(|i| {
            let kf = i as f64;
            let degree = 2 + i % 3;
            let base = bezier_curve(degree, 0.0, 1.0, k * (1.0 + 0.25 * kf));
            let mut w = vec![1.0; degree + 1];
            w[1] = 1.0 + 0.1 * kf;
            spline_curve(
                degree,
                base.knots().as_slice().to_vec(),
                base.control_points()
                    .iter()
                    .map(|q| p(q.x, q.y, q.z + 2.0 * k * kf))
                    .collect(),
                w,
            )
        })
        .collect()
}

fn one_segment(curves: &[NurbsCurve]) -> Vec<Vec<NurbsCurve>> {
    curves.iter().map(|c| vec![c.clone()]).collect()
}

/// `curves` as sections, one segment each, sharp at the indices in `flags`.
fn flagged(curves: &[NurbsCurve], flags: &[usize]) -> Vec<LoftSection> {
    curves
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let s = LoftSection::curves(vec![c.clone()]);
            if flags.contains(&i) { s.sharp() } else { s }
        })
        .collect()
}

fn plain(sections: &[Vec<NurbsCurve>]) -> Vec<LoftSection> {
    sections.iter().cloned().map(LoftSection::curves).collect()
}

/// The `(first, last)` section index of every piece.
fn piece_ranges(n: usize, flags: &[usize]) -> Vec<(usize, usize)> {
    let mut cuts = vec![0];
    cuts.extend(flags.iter().copied());
    cuts.push(n - 1);
    cuts.windows(2).map(|w| (w[0], w[1])).collect()
}

fn opts() -> LoftOptions {
    LoftOptions::default()
}

fn degree1() -> LoftOptions {
    LoftOptions::default().with_degree(1)
}

fn angle(a: Vector3, b: Vector3) -> f64 {
    a.cross(b).length().atan2(a.dot(b))
}

fn coords(points: &[Point3]) -> Vec<f64> {
    points.iter().flat_map(|q| [q.x, q.y, q.z]).collect()
}

#[track_caller]
fn assert_same_surface(a: &NurbsSurface, b: &NurbsSurface, what: &str) {
    assert_eq!(a.u_degree(), b.u_degree(), "{what}: u degree");
    assert_eq!(a.v_degree(), b.v_degree(), "{what}: v degree");
    assert_bits_eq(a.u_knots().as_slice(), b.u_knots().as_slice(), what);
    assert_bits_eq(a.v_knots().as_slice(), b.v_knots().as_slice(), what);
    assert_bits_eq(a.weights(), b.weights(), what);
    assert_bits_eq(
        &coords(a.control_points()),
        &coords(b.control_points()),
        what,
    );
}

/// The largest distance between `a(u, v)` and `b(u, v)` over an
/// `(n + 1) x (n + 1)` grid of `a`'s domain.
fn grid_gap(a: &NurbsSurface, b: &NurbsSurface, n: usize) -> f64 {
    let (ud, vd) = (a.u_domain(), a.v_domain());
    let mut worst = 0.0f64;
    for u in spaced(ud.start(), ud.end(), n) {
        for t in spaced(vd.start(), vd.end(), n) {
            let gap = (a.point_at(u, t).unwrap() - b.point_at(u, t).unwrap()).length();
            assert!(gap.is_finite());
            worst = worst.max(gap);
        }
    }
    worst
}

/// The point of the input curve that `cc` follows at the compatible
/// parameter `u` (the inverse of `cc.map`, clamped into the input's domain).
fn input_point(input: &NurbsCurve, cc: &CompatibleCurve, u: f64) -> Point3 {
    if cc.map.from == cc.map.to {
        return input.point_at(u).unwrap();
    }
    let (a, b) = (cc.map.from.start(), cc.map.from.end());
    let (c, d) = (cc.map.to.start(), cc.map.to.end());
    let x = if u == c {
        a
    } else if u == d {
        b
    } else {
        a + (u - c) * ((b - a) / (d - c))
    };
    input.point_at(x.clamp(a, b)).unwrap()
}

/// Oracle 4: every section of this piece is met at its own `v`, 33 `u` per
/// segment, within `1e-12 * size` plus the elevation bound of its curve.
#[track_caller]
fn assert_piece_met(piece: &LoftPiece, inputs: &[Vec<NurbsCurve>], size: f64, what: &str) {
    assert_eq!(piece.sections.len(), inputs.len(), "{what}: sections");
    assert_eq!(piece.parameters.len(), inputs.len(), "{what}: parameters");
    for (s, surface) in piece.surfaces.iter().enumerate() {
        let dom = surface.u_domain();
        for (k, t) in piece.parameters.iter().enumerate() {
            let cc = &piece.sections[k][s];
            for u in spaced(dom.start(), dom.end(), 32) {
                let got = surface.point_at(u, *t).unwrap();
                let want = input_point(&inputs[k][s], cc, u);
                let gap = (got - want).length();
                assert!(
                    gap <= 1e-12 * size + cc.bound,
                    "{what}: segment {s}, section {k}, u = {u}: gap {gap:e} (size {size})"
                );
            }
        }
    }
}

#[track_caller]
fn assert_parameters_span_zero_to_one(piece: &LoftPiece, what: &str) {
    let t = &piece.parameters;
    assert_eq!(t[0].to_bits(), 0.0f64.to_bits(), "{what}: first is +0.0");
    assert_eq!(
        t.last().unwrap().to_bits(),
        1.0f64.to_bits(),
        "{what}: last is 1.0"
    );
    assert!(t.windows(2).all(|w| w[0] < w[1]), "{what}: increasing");
}

/// Oracle 2: the last net row of each piece is the first net row of the next,
/// points and weights, for every segment; their `u` knots and degrees are
/// equal; and the shared section is the same compatible curves in both.
/// Bit for bit: the end rows of a loft are copies of its end sections'
/// compatible curves, and both pieces copy the same one.
#[track_caller]
fn assert_shared_rows(pieces: &[LoftPiece], what: &str) {
    for (k, pair) in pieces.windows(2).enumerate() {
        let (a, b) = (&pair[0], &pair[1]);
        assert_eq!(
            a.sections.last().unwrap(),
            b.sections.first().unwrap(),
            "{what}: shared section's compatible curves, pieces {k} and {}",
            k + 1
        );
        assert_eq!(a.surfaces.len(), b.surfaces.len(), "{what}: segments");
        let (nva, nvb) = (a.parameters.len(), b.parameters.len());
        for (s, (sa, sb)) in a.surfaces.iter().zip(&b.surfaces).enumerate() {
            let w = format!("{what}: pieces {k}/{}, segment {s}", k + 1);
            assert_eq!(sa.u_degree(), sb.u_degree(), "{w}: u degree");
            assert_bits_eq(sa.u_knots().as_slice(), sb.u_knots().as_slice(), &w);
            let nu = sa.control_points().len() / nva;
            assert_eq!(nu, sb.control_points().len() / nvb, "{w}: net width");
            let shared = &a.sections.last().unwrap()[s].curve;
            for i in 0..nu {
                let last = sa.control_points()[i * nva + nva - 1];
                let first = sb.control_points()[i * nvb];
                assert_eq!(
                    [last.x.to_bits(), last.y.to_bits(), last.z.to_bits()],
                    [first.x.to_bits(), first.y.to_bits(), first.z.to_bits()],
                    "{w}: point {i}"
                );
                assert_eq!(
                    sa.weights()[i * nva + nva - 1].to_bits(),
                    sb.weights()[i * nvb].to_bits(),
                    "{w}: weight {i}"
                );
                // And both are the section's own compatible curve.
                let q = shared.control_points()[i];
                assert_eq!(
                    [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()],
                    [last.x.to_bits(), last.y.to_bits(), last.z.to_bits()],
                    "{w}: point {i} is the section's"
                );
                assert_eq!(
                    shared.weights()[i].to_bits(),
                    sa.weights()[i * nva + nva - 1].to_bits(),
                    "{w}: weight {i} is the section's"
                );
            }
        }
    }
}

fn all_subsets(inner: std::ops::RangeInclusive<usize>) -> Vec<Vec<usize>> {
    let items: Vec<usize> = inner.collect();
    (0..1usize << items.len())
        .map(|mask| {
            items
                .iter()
                .enumerate()
                .filter(|(b, _)| mask >> b & 1 == 1)
                .map(|(_, &i)| i)
                .collect()
        })
        .collect()
}

// ---- oracle 1: polyline with sharp flags gives ruled between each pair ----

#[track_caller]
fn assert_every_piece_is_ruled(curves: &[NurbsCurve], size: f64, what: &str) {
    let n = curves.len();
    let flags: Vec<usize> = (1..n - 1).collect();
    let pieces = loft_sections(&flagged(curves, &flags), opts(), tolerance())
        .unwrap()
        .pieces()
        .to_vec();
    assert_eq!(pieces.len(), n - 1, "{what}: one piece per pair");
    for (k, piece) in pieces.iter().enumerate() {
        let want = ruled_surface(&curves[k], &curves[k + 1], tolerance()).unwrap();
        assert_eq!(piece.surfaces.len(), 1);
        let s = &piece.surfaces[0];
        assert_eq!(s.v_degree(), 1, "{what}: piece {k} is degree 1 in v");
        assert_eq!(piece.parameters, vec![0.0, 1.0], "{what}: piece {k}");
        let gap = grid_gap(s, &want.surface, 8);
        assert!(gap <= 1e-12 * size, "{what}: piece {k}: gap {gap:e}");
    }
}

#[test]
fn sharp_lines_on_a_bent_polyline_are_the_ruled_surfaces_between_each_pair() {
    let curves = lines_on_path(5, 1.0);
    assert_every_piece_is_ruled(&curves, 16.0, "lines");
}

#[test]
fn sharp_circles_on_a_bent_polyline_are_the_ruled_surfaces_between_each_pair() {
    let curves = circles_on_path(6, 1.0);
    assert_every_piece_is_ruled(&curves, 17.5, "circles");
}

#[test]
fn the_ruled_oracle_holds_at_scales_1e_minus_3_and_1e3() {
    for k in [1e-3, 1e3] {
        let lines = lines_on_path(6, k);
        assert_every_piece_is_ruled(&lines, 16.0 * k, &format!("lines at {k:e}"));
        let circles = circles_on_path(4, k);
        assert_every_piece_is_ruled(&circles, 12.0 * k, &format!("circles at {k:e}"));
    }
}

#[test]
fn the_number_of_pieces_is_the_number_of_flags_plus_one() {
    // Every subset of the inner sections 1..=4 of six sections.
    let curves = lines_on_path(6, 1.0);
    for flags in all_subsets(1..=4) {
        let pieces = loft_sections(&flagged(&curves, &flags), opts(), tolerance())
            .unwrap()
            .pieces()
            .to_vec();
        assert_eq!(pieces.len(), flags.len() + 1, "flags {flags:?}");
        let ranges = piece_ranges(6, &flags);
        for (piece, (a, b)) in pieces.iter().zip(ranges) {
            let m = b - a + 1;
            assert_eq!(piece.parameters.len(), m, "flags {flags:?}: sections");
            assert_eq!(piece.sections.len(), m, "flags {flags:?}: sections");
            assert_eq!(
                piece.surfaces[0].v_degree(),
                3.min(m - 1),
                "flags {flags:?}: degree is min(3, m - 1) per piece"
            );
        }
    }
}

#[test]
fn an_explicit_degree_applies_to_every_piece() {
    // Flag at 2 of 5: two pieces of three sections; degree 2 is the most.
    let curves = lines_on_path(5, 1.0);
    let options = LoftOptions::default().with_degree(2);
    let pieces = loft_sections(&flagged(&curves, &[2]), options, tolerance())
        .unwrap()
        .pieces()
        .to_vec();
    assert_eq!(pieces.len(), 2);
    for piece in &pieces {
        assert_eq!(piece.surfaces[0].v_degree(), 2);
    }
}

#[test]
fn a_piece_is_the_plain_loft_of_its_own_sections() {
    // Same-shaped sections, so making all of them compatible together changes
    // nothing a piece alone would not: each piece equals `loft` of its
    // sections, parameters bit for bit (same distances), surface within
    // rounding.
    let curves = lines_on_path(5, 1.0);
    let size = 16.0;
    for flags in [vec![2], vec![1], vec![3], vec![1, 3], vec![1, 2, 3]] {
        let pieces = loft_sections(&flagged(&curves, &flags), opts(), tolerance())
            .unwrap()
            .pieces()
            .to_vec();
        for (k, (a, b)) in piece_ranges(5, &flags).into_iter().enumerate() {
            let own = loft(&one_segment(&curves[a..=b]), opts(), tolerance()).unwrap();
            assert_bits_eq(
                &pieces[k].parameters,
                &own.pieces()[0].parameters,
                &format!("flags {flags:?}, piece {k}: parameters"),
            );
            assert_eq!(
                pieces[k].surfaces[0].v_degree(),
                own.pieces()[0].surfaces[0].v_degree()
            );
            let gap = grid_gap(&pieces[k].surfaces[0], &own.pieces()[0].surfaces[0], 8);
            assert!(gap <= 1e-12 * size, "flags {flags:?}, piece {k}: {gap:e}");
        }
    }
}

// ---- oracle 2: the shared section, bit for bit ----

#[test]
fn the_shared_section_is_the_same_net_in_both_pieces() {
    let curves = lines_on_path(6, 1.0);
    for flags in all_subsets(1..=4) {
        if flags.is_empty() {
            continue;
        }
        let pieces = loft_sections(&flagged(&curves, &flags), opts(), tolerance())
            .unwrap()
            .pieces()
            .to_vec();
        assert_shared_rows(&pieces, &format!("lines, flags {flags:?}"));
    }
}

#[test]
fn rational_circles_share_their_points_and_weights_exactly() {
    let curves = circles_on_path(6, 1.0);
    // The circle's interior weights are not 1, so the weights count.
    assert!(
        curves[0]
            .weights()
            .iter()
            .any(|&w| w != 1.0 && w.is_finite())
    );
    for flags in [vec![1], vec![2], vec![1, 2], vec![1, 3], vec![1, 2, 3, 4]] {
        let pieces = loft_sections(&flagged(&curves, &flags), opts(), tolerance())
            .unwrap()
            .pieces()
            .to_vec();
        assert_shared_rows(&pieces, &format!("circles, flags {flags:?}"));
    }
}

#[test]
fn sections_of_different_degree_weights_and_domain_still_share_exactly() {
    // Open curves of degree 2, 3, 4, 2, 3, with weights not 1: they are made
    // compatible once, across all pieces, so both pieces have one `u` knot
    // vector for the shared section.
    let curves = mixed_open(5, 1.0);
    for flags in [vec![1], vec![2], vec![3], vec![1, 3], vec![1, 2, 3]] {
        let pieces = loft_sections(&flagged(&curves, &flags), opts(), tolerance())
            .unwrap()
            .pieces()
            .to_vec();
        assert_eq!(pieces.len(), flags.len() + 1);
        assert_shared_rows(&pieces, &format!("mixed, flags {flags:?}"));
        // Every piece's surfaces have the same `u` knots: one per segment.
        for piece in &pieces[1..] {
            assert_bits_eq(
                piece.surfaces[0].u_knots().as_slice(),
                pieces[0].surfaces[0].u_knots().as_slice(),
                "u knots across pieces",
            );
        }
    }
}

#[test]
fn a_shared_section_of_two_segments_is_shared_in_both_segments() {
    // Two segments per section, joined, closed: a rounded square's two halves.
    let sections: Vec<Vec<NurbsCurve>> = (0..5).map(|k| two_halves(k as f64)).collect();
    let l: Vec<LoftSection> = sections
        .iter()
        .cloned()
        .enumerate()
        .map(|(i, s)| {
            let s = LoftSection::curves(s);
            if i == 2 { s.sharp() } else { s }
        })
        .collect();
    let pieces = loft_sections(&l, opts(), tolerance())
        .unwrap()
        .pieces()
        .to_vec();
    assert_eq!(pieces.len(), 2);
    assert_eq!(pieces[0].surfaces.len(), 2);
    assert_shared_rows(&pieces, "two segments");
}

/// A closed section of two half circles, at height `h`, radius `1 + h / 4`.
fn two_halves(h: f64) -> Vec<NurbsCurve> {
    let f = frame(p(0.0, 0.0, h), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    let r = 1.0 + h / 4.0;
    vec![
        circle_curve(f, r, range(0.0, TAU / 2.0)),
        circle_curve(f, r, range(TAU / 2.0, TAU)),
    ]
}

#[test]
fn bit_for_bit_sharing_holds_at_every_scale() {
    for k in [1e-3, 1.0, 1e3] {
        for curves in [circles_on_path(5, k), lines_on_path(5, k)] {
            let pieces = loft_sections(&flagged(&curves, &[1, 3]), opts(), tolerance())
                .unwrap()
                .pieces()
                .to_vec();
            assert_shared_rows(&pieces, &format!("scale {k:e}"));
        }
    }
}

// ---- oracle 3: no flags is loft ----

#[track_caller]
fn assert_is_the_plain_loft(sections: &[Vec<NurbsCurve>], options: LoftOptions, what: &str) {
    let want = loft(sections, options, tolerance()).unwrap();
    let got = loft_sections(&plain(sections), options, tolerance()).unwrap();
    assert_eq!(got.pieces().len(), 1, "{what}: one piece");
    let got = &got.pieces()[0];
    // Equal as values (this includes the sections and the parameters)...
    assert_eq!(got.sections, want.pieces()[0].sections, "{what}: sections");
    assert_eq!(got.surfaces.len(), want.pieces()[0].surfaces.len());
    // ...and bit for bit: same operations on the same values.
    assert_bits_eq(&got.parameters, &want.pieces()[0].parameters, what);
    for (s, (a, b)) in got
        .surfaces
        .iter()
        .zip(&want.pieces()[0].surfaces)
        .enumerate()
    {
        assert_same_surface(a, b, &format!("{what}: segment {s}"));
    }
}

#[test]
fn without_flags_or_points_two_three_and_four_sections_are_one_plain_loft() {
    for n in [2, 3, 4] {
        assert_is_the_plain_loft(
            &one_segment(&lines_on_path(n, 1.0)),
            opts(),
            &format!("{n} lines"),
        );
        assert_is_the_plain_loft(
            &one_segment(&circles_on_path(n, 1.0)),
            opts(),
            &format!("{n} circles"),
        );
        assert_is_the_plain_loft(
            &one_segment(&mixed_open(n, 1.0)),
            opts(),
            &format!("{n} mixed"),
        );
    }
}

#[test]
fn without_flags_the_options_pass_through_unchanged() {
    let sections = one_segment(&mixed_open(5, 1.0));
    for (degree, parameterization) in [
        (Some(1), Parameterization::UNIFORM),
        (Some(2), Parameterization::CHORD_LENGTH),
        (Some(4), Parameterization::CENTRIPETAL),
        (None, Parameterization::UNIFORM),
    ] {
        let mut options = LoftOptions::default().with_parameterization(parameterization);
        if let Some(degree) = degree {
            options = options.with_degree(degree);
        }
        assert_is_the_plain_loft(&sections, options, &format!("{degree:?}"));
    }
}

#[test]
fn without_flags_multi_segment_closed_sections_are_one_plain_loft() {
    for n in [2, 3, 4] {
        let sections: Vec<Vec<NurbsCurve>> = (0..n).map(|k| two_halves(k as f64)).collect();
        assert_is_the_plain_loft(&sections, opts(), &format!("{n} closed pairs"));
    }
}

// ---- oracle 4: every section met, every piece; parameters 0 to 1 ----

#[test]
fn every_section_is_met_in_every_piece() {
    let shapes: [(&str, Vec<NurbsCurve>, f64); 3] = [
        ("lines", lines_on_path(6, 1.0), 18.0),
        ("circles", circles_on_path(6, 1.0), 19.5),
        ("mixed", mixed_open(6, 1.0), 12.0),
    ];
    for (name, curves, size) in &shapes {
        let sections = one_segment(curves);
        for flags in [
            vec![],
            vec![1],
            vec![2],
            vec![3],
            vec![1, 4],
            vec![2, 3],
            vec![1, 2, 3, 4],
        ] {
            let pieces = loft_sections(&flagged(curves, &flags), opts(), tolerance())
                .unwrap()
                .pieces()
                .to_vec();
            for (k, (a, b)) in piece_ranges(6, &flags).into_iter().enumerate() {
                let what = format!("{name}, flags {flags:?}, piece {k}");
                assert_piece_met(&pieces[k], &sections[a..=b], *size, &what);
            }
        }
    }
}

#[test]
fn every_section_of_a_two_segment_loft_is_met_in_every_piece() {
    let sections: Vec<Vec<NurbsCurve>> = (0..5).map(|k| two_halves(k as f64)).collect();
    let l: Vec<LoftSection> = sections
        .iter()
        .cloned()
        .enumerate()
        .map(|(i, s)| {
            let s = LoftSection::curves(s);
            if i == 1 || i == 3 { s.sharp() } else { s }
        })
        .collect();
    let pieces = loft_sections(&l, opts(), tolerance())
        .unwrap()
        .pieces()
        .to_vec();
    assert_eq!(pieces.len(), 3);
    for (k, (a, b)) in piece_ranges(5, &[1, 3]).into_iter().enumerate() {
        assert_piece_met(&pieces[k], &sections[a..=b], 6.0, &format!("piece {k}"));
    }
}

#[test]
fn each_pieces_parameters_start_at_exactly_zero_and_end_at_exactly_one() {
    for k in [1e-3, 1.0, 1e3] {
        let curves = lines_on_path(6, k);
        for flags in all_subsets(1..=4) {
            let pieces = loft_sections(&flagged(&curves, &flags), opts(), tolerance())
                .unwrap()
                .pieces()
                .to_vec();
            for (i, piece) in pieces.iter().enumerate() {
                assert_parameters_span_zero_to_one(piece, &format!("{k:e}, {flags:?}, piece {i}"));
                for surface in &piece.surfaces {
                    let d = surface.v_domain();
                    assert_eq!(d.start().to_bits(), 0.0f64.to_bits());
                    assert_eq!(d.end().to_bits(), 1.0f64.to_bits());
                }
            }
        }
    }
}

#[test]
fn a_pieces_parameters_come_from_its_own_distances_only() {
    // Sections 0..=2 are 3, 5 mm apart (path steps d1, d2); a flag at 2 means
    // the first piece's chord-length parameters are [0, 3/8, 1], whatever
    // the second piece is: 3 / (3 + 5) = 0.375 is exact in binary.
    let curves = lines_on_path(5, 1.0);
    let options = LoftOptions::default().with_parameterization(Parameterization::CHORD_LENGTH);
    let pieces = loft_sections(&flagged(&curves, &[2]), options, tolerance())
        .unwrap()
        .pieces()
        .to_vec();
    assert_eq!(pieces[0].parameters, vec![0.0, 0.375, 1.0]);
    // Steps d3 = 3 and d4 = 5: the second piece is [0, 3/8, 1] too.
    assert_eq!(pieces[1].parameters, vec![0.0, 0.375, 1.0]);
    let pieces = loft_sections(&flagged(&curves, &[1]), options, tolerance())
        .unwrap()
        .pieces()
        .to_vec();
    // First piece: one step of 3, [0, 1]. Second: steps 5, 3, 5.
    assert_eq!(pieces[0].parameters, vec![0.0, 1.0]);
    let want = [0.0, 5.0 / 13.0, 8.0 / 13.0, 1.0];
    assert_eq!(pieces[1].parameters.len(), 4);
    for (a, b) in pieces[1].parameters.iter().zip(want) {
        assert_near(*a, b, 4.0 * EPS, "chord length of the second piece");
    }
}

// ---- oracle 5: smooth without the flag, a crease of the bend with it ----

fn scale_of(size: f64) -> NormalScale {
    NormalScale::new(size, size, size).unwrap()
}

#[test]
fn without_the_flag_the_surface_has_no_crease_at_an_inner_section() {
    let curves = lines_on_path(6, 1.0);
    let l = &loft_sections(&flagged(&curves, &[]), opts(), tolerance()).unwrap();
    let creases = find_surface_creases(
        &l.pieces()[0].surfaces[0],
        1e-6,
        &scale_of(20.0),
        tolerance(),
    )
    .unwrap();
    assert!(creases.creases.is_empty(), "{:?}", creases.creases);
    // The one-sided S_v from below and above agree in direction at every inner
    // section's v: the interpolant has a continuous tangent.
    let s = &l.pieces()[0].surfaces[0];
    for (k, t) in l.pieces()[0].parameters.iter().enumerate().take(5).skip(1) {
        for u in [0.25, 0.5, 0.75] {
            let sv = |side| {
                s.derivatives_from(u, *t, 1, Side::After, side)
                    .unwrap()
                    .get(0, 1)
                    .unwrap()
            };
            let (below, above) = (sv(Side::Before), sv(Side::After));
            assert!(
                angle(below, above) < 1e-9,
                "section {k}, u {u}: S_v turns by {:e}",
                angle(below, above)
            );
            assert!((below.length() - above.length()).abs() <= 1e-9 * below.length());
        }
    }
}

#[test]
fn a_degree_one_loft_without_the_flag_is_creased_by_the_bend_which_the_flag_splits_off() {
    // The contrast: at degree 1 the interpolant itself bends at each section,
    // and find_surface_creases measures the bend angle there; with the flag,
    // each piece is flat across its width and the bend is the angle between
    // the pieces (next test).
    let curves = lines_on_path(5, 1.0);
    let one = &loft_sections(&flagged(&curves, &[]), degree1(), tolerance()).unwrap();
    let found = find_surface_creases(
        &one.pieces()[0].surfaces[0],
        1e-6,
        &scale_of(20.0),
        tolerance(),
    )
    .unwrap();
    let v_lines: Vec<_> = found
        .creases
        .iter()
        .filter(|c| c.direction == SurfaceDirection::V)
        .collect();
    assert_eq!(v_lines.len(), 3, "one crease line per inner section");
    for (crease, want) in v_lines.iter().zip(bends()) {
        assert_near(crease.angle, want, 1e-12, "crease angle is the bend");
    }
    for (crease, t) in v_lines.iter().zip(&one.pieces()[0].parameters[1..4]) {
        assert_near(
            crease.parameter,
            *t,
            1e-12,
            "crease sits at the section's v",
        );
    }
}

#[test]
fn with_the_flag_the_normals_of_neighbouring_pieces_meet_at_the_bend_angle() {
    // S_u = (2, 0, 0) and S_v is the step d, so the normal is x cross d, a
    // quarter turn of d about x: the angle between the normals is the angle
    // between the steps.
    for k in [1e-3, 1.0, 1e3] {
        let curves = lines_on_path(6, k);
        let flags = [1, 2, 3, 4];
        let pieces = loft_sections(&flagged(&curves, &flags), opts(), tolerance())
            .unwrap()
            .pieces()
            .to_vec();
        for (i, want) in bends().into_iter().enumerate() {
            let before = pieces[i].surfaces[0].normal(0.5, 1.0).unwrap();
            let after = pieces[i + 1].surfaces[0].normal(0.5, 0.0).unwrap();
            assert_near(
                angle(before, after),
                want,
                1e-12,
                &format!("bend at section {} (scale {k:e})", i + 1),
            );
        }
    }
}

#[test]
fn the_flag_changes_nothing_on_a_straight_path_but_the_split() {
    // Collinear sections: the normals agree across the flag.
    let curves: Vec<NurbsCurve> = (0..4)
        .map(|i| {
            let z = 3.0 * i as f64;
            line_curve(p(0.0, 0.0, z), p(2.0, 0.0, z), 0.0, 1.0)
        })
        .collect();
    let pieces = loft_sections(&flagged(&curves, &[1, 2]), opts(), tolerance())
        .unwrap()
        .pieces()
        .to_vec();
    for pair in pieces.windows(2) {
        let a = pair[0].surfaces[0].normal(0.5, 1.0).unwrap();
        let b = pair[1].surfaces[0].normal(0.5, 0.0).unwrap();
        assert!(angle(a, b) < 1e-12);
    }
}

// ---- properties ----

#[test]
fn reversing_the_sections_gives_the_pieces_in_reverse_with_v_flipped() {
    let n = 6;
    for curves in [lines_on_path(n, 1.0), circles_on_path(n, 1.0)] {
        for flags in [
            vec![],
            vec![2],
            vec![1, 3],
            vec![1, 2],
            vec![3],
            vec![1, 2, 3, 4],
        ] {
            let forward = loft_sections(&flagged(&curves, &flags), opts(), tolerance()).unwrap();
            let reversed_curves: Vec<NurbsCurve> = curves.iter().rev().cloned().collect();
            // The flags stay on the same sections: index i becomes n - 1 - i.
            let reversed_flags: Vec<usize> = flags.iter().rev().map(|i| n - 1 - i).collect();
            let backward = loft_sections(
                &flagged(&reversed_curves, &reversed_flags),
                opts(),
                tolerance(),
            )
            .unwrap();
            let (forward, backward) = (forward.pieces(), backward.pieces());
            assert_eq!(forward.len(), backward.len(), "flags {flags:?}");
            for (i, f) in forward.iter().enumerate() {
                let b = &backward[forward.len() - 1 - i];
                assert_eq!(f.parameters.len(), b.parameters.len());
                for (x, y) in f.parameters.iter().zip(b.parameters.iter().rev()) {
                    assert_near(*x, 1.0 - y, 1e-13, "parameters mirrored");
                }
                let (ud, vd) = (f.surfaces[0].u_domain(), f.surfaces[0].v_domain());
                for u in spaced(ud.start(), ud.end(), 8) {
                    for t in spaced(vd.start(), vd.end(), 8) {
                        let x = f.surfaces[0].point_at(u, t).unwrap();
                        let y = b.surfaces[0].point_at(u, 1.0 - t).unwrap();
                        assert!(
                            (x - y).length() <= 1e-11 * 20.0,
                            "flags {flags:?}, piece {i}, ({u}, {t}): {:e}",
                            (x - y).length()
                        );
                    }
                }
            }
        }
    }
}

fn shifted(c: &NurbsCurve, t: [f64; 3]) -> NurbsCurve {
    spline_curve(
        c.degree(),
        c.knots().as_slice().to_vec(),
        c.control_points()
            .iter()
            .map(|q| p(q.x + t[0], q.y + t[1], q.z + t[2]))
            .collect(),
        c.weights().to_vec(),
    )
}

#[test]
fn translating_every_section_translates_every_surface_point() {
    let t = [3.5, -2.25, 7.0];
    for curves in [circles_on_path(5, 1.0), mixed_open(5, 1.0)] {
        let moved: Vec<NurbsCurve> = curves.iter().map(|c| shifted(c, t)).collect();
        for flags in [vec![], vec![2], vec![1, 3], vec![1, 2, 3]] {
            let a = loft_sections(&flagged(&curves, &flags), opts(), tolerance()).unwrap();
            let b = loft_sections(&flagged(&moved, &flags), opts(), tolerance()).unwrap();
            assert_eq!(a.pieces().len(), b.pieces().len());
            for (pa, pb) in a.pieces().iter().zip(b.pieces()) {
                // Distances are differences of shifted values: equal only up to rounding.
                for (x, y) in pa.parameters.iter().zip(&pb.parameters) {
                    assert_near(*x, *y, 1e-13, "parameters");
                }
                let (ud, vd) = (pa.surfaces[0].u_domain(), pa.surfaces[0].v_domain());
                for u in spaced(ud.start(), ud.end(), 8) {
                    for s in spaced(vd.start(), vd.end(), 8) {
                        let x = pa.surfaces[0].point_at(u, s).unwrap();
                        let y = pb.surfaces[0].point_at(u, s).unwrap();
                        assert_point(
                            y,
                            [x.x + t[0], x.y + t[1], x.z + t[2]],
                            1e-11 * 30.0,
                            "moved",
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn scaling_every_section_by_1e_minus_3_and_1e3_keeps_the_shape() {
    for flags in [vec![], vec![2], vec![1, 3]] {
        let unit = loft_sections(
            &flagged(&circles_on_path(5, 1.0), &flags),
            opts(),
            tolerance(),
        )
        .unwrap();
        for k in [1e-3, 1e3] {
            let scaled = loft_sections(
                &flagged(&circles_on_path(5, k), &flags),
                opts(),
                tolerance(),
            )
            .unwrap();
            assert_eq!(unit.pieces().len(), scaled.pieces().len());
            for (a, b) in unit.pieces().iter().zip(scaled.pieces()) {
                for (x, y) in a.parameters.iter().zip(&b.parameters) {
                    assert_near(*x, *y, 1e-12, "parameters are scale free");
                }
                let (ud, vd) = (a.surfaces[0].u_domain(), a.surfaces[0].v_domain());
                for u in spaced(ud.start(), ud.end(), 8) {
                    for t in spaced(vd.start(), vd.end(), 8) {
                        let x = a.surfaces[0].point_at(u, t).unwrap();
                        let y = b.surfaces[0].point_at(u, t).unwrap();
                        assert_point(
                            y,
                            [x.x * k, x.y * k, x.z * k],
                            1e-11 * 20.0 * k,
                            &format!("scale {k:e}, flags {flags:?}"),
                        );
                    }
                }
            }
        }
    }
}
