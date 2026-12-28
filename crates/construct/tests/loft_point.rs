//! Ends at a point (P4-14, part 2): `LoftSection::point` as the first or last
//! section of `loft_sections`, and `Loft::collapsed`.
//!
//! Oracles (spec): a circle and a point give a cone's equation; the apex row is
//! the point bit for bit and the collapsed flag is set on that side; the point
//! row's weights are the neighbour compatible section's, bit for bit, interior
//! weights included; the point's compatible curve has `map.from == map.to`
//! (the common domain), bound 0.0 and knot shift 0.0.
//!
//! The names `LoftSection`, `CollapsedSides`, `loft_sections` are provisional
//! (owner question). Bit-for-bit assertions say why: one side is a copy of the
//! other.

use crate::common;

use common::*;
use fit::Parameterization;
use geometry::Point3;
use nurbs::{NurbsCurve, NurbsSurface};
use rcad_construct::{CollapsedSides, LoftOptions, LoftPiece, LoftSection, loft, loft_sections};
use std::f64::consts::{FRAC_1_SQRT_2, TAU};

// ---- helpers ----

fn opts() -> LoftOptions {
    LoftOptions::default()
}

fn collapsed(v_start: bool, v_end: bool) -> CollapsedSides {
    CollapsedSides::new(v_start, v_end)
}

fn circle_at(c: [f64; 3], r: f64) -> NurbsCurve {
    circle_curve(
        frame(p(c[0], c[1], c[2]), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        r,
        range(0.0, TAU),
    )
}

/// A quarter arc of radius `r` about `(cx, cy)` at height `h`, parameter on
/// `[a, b]`, weights `[1, w, 1]` (a circle when `w` is 1/sqrt 2).
fn arc_on(a: f64, b: f64, r: f64, cx: f64, cy: f64, h: f64, w: f64) -> NurbsCurve {
    spline_curve(
        2,
        vec![a, a, a, b, b, b],
        vec![p(cx + r, cy, h), p(cx + r, cy + r, h), p(cx, cy + r, h)],
        vec![1.0, w, 1.0],
    )
}

fn apex(c: [f64; 3], h: f64) -> Point3 {
    p(c[0], c[1], c[2] + h)
}

fn curves(c: NurbsCurve) -> LoftSection {
    LoftSection::curves(vec![c])
}

fn bits(q: Point3) -> [u64; 3] {
    [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]
}

/// The net row `j` of a surface of `n_v` rows: `(point, weight)` per column.
fn net_row(s: &NurbsSurface, n_v: usize, j: usize) -> Vec<(Point3, f64)> {
    let n_u = s.control_points().len() / n_v;
    (0..n_u)
        .map(|i| (s.control_points()[i * n_v + j], s.weights()[i * n_v + j]))
        .collect()
}

/// The largest violation of the cone's equation over a 33 x 33 grid:
/// `|p_xy - c_xy| = R (1 - (p_z - c_z) / h)`.
fn cone_violation(l: &LoftPiece, r: f64, c: [f64; 3], h: f64) -> f64 {
    let s = &l.surfaces[0];
    let (ud, vd) = (s.u_domain(), s.v_domain());
    let mut worst = 0.0f64;
    for u in spaced(ud.start(), ud.end(), 32) {
        for t in spaced(vd.start(), vd.end(), 32) {
            let q = s.point_at(u, t).unwrap();
            let radial = (q.x - c[0]).hypot(q.y - c[1]);
            let want = r * (1.0 - (q.z - c[2]) / h);
            worst = worst.max((radial - want).abs());
        }
    }
    worst
}

#[track_caller]
fn assert_cone(l: &LoftPiece, r: f64, c: [f64; 3], h: f64, what: &str) {
    let gap = cone_violation(l, r, c, h);
    assert!(
        gap <= 1e-12 * r,
        "{what}: cone equation off by {gap:e} (R = {r:e})"
    );
}

/// The largest control-point distance per neighbouring pair of sections, over
/// all segments, point rows included.
fn section_distances(l: &LoftPiece) -> Vec<f64> {
    (0..l.sections.len() - 1)
        .map(|k| {
            let mut largest = 0.0f64;
            for s in 0..l.sections[0].len() {
                let a = l.sections[k][s].curve.control_points();
                let b = l.sections[k + 1][s].curve.control_points();
                for (x, y) in a.iter().zip(b) {
                    let d = (y.x - x.x).hypot(y.y - x.y).hypot(y.z - x.z);
                    largest = largest.max(d);
                }
            }
            largest
        })
        .collect()
}

/// A row of the net is the point `q`, bit for bit, with the weights `w`.
#[track_caller]
fn assert_row_is_point(l: &LoftPiece, segment: usize, j: usize, q: Point3, w: &[f64], what: &str) {
    let row = net_row(&l.surfaces[segment], l.parameters.len(), j);
    assert_eq!(row.len(), w.len(), "{what}: width");
    for (i, (point, weight)) in row.iter().enumerate() {
        assert_eq!(bits(*point), bits(q), "{what}: point {i} of row {j}");
        assert_eq!(weight.to_bits(), w[i].to_bits(), "{what}: weight {i}");
    }
}

/// The compatible curve `cc` of a point section built from `neighbour`: same
/// knots and weights as it, every control point `q`, the common domain as its
/// map, bound and knot shift 0.0. Bit for bit: the point row is built from the
/// neighbour's curve by copying.
#[track_caller]
fn assert_point_section(
    cc: &rcad_construct::CompatibleCurve,
    neighbour: &rcad_construct::CompatibleCurve,
    q: Point3,
    what: &str,
) {
    assert_eq!(
        cc.curve.degree(),
        neighbour.curve.degree(),
        "{what}: degree"
    );
    assert_bits_eq(
        cc.curve.knots().as_slice(),
        neighbour.curve.knots().as_slice(),
        what,
    );
    assert_bits_eq(cc.curve.weights(), neighbour.curve.weights(), what);
    assert_eq!(
        cc.curve.control_points().len(),
        neighbour.curve.control_points().len()
    );
    for (i, c) in cc.curve.control_points().iter().enumerate() {
        assert_eq!(bits(*c), bits(q), "{what}: control point {i}");
    }
    let common = neighbour.map.to;
    assert_eq!(cc.map.from, common, "{what}: map.from is the common domain");
    assert_eq!(cc.map.to, common, "{what}: map.to is the common domain");
    assert_eq!(cc.bound.to_bits(), 0.0f64.to_bits(), "{what}: bound");
    assert_eq!(
        cc.knot_shift.to_bits(),
        0.0f64.to_bits(),
        "{what}: knot_shift"
    );
}

// ---- oracle 6: a circle and a point are a cone ----

const CONES: [(f64, [f64; 3], f64); 4] = [
    (1.0, [0.0, 0.0, 0.0], 2.0),
    (2.5, [0.5, -0.3, 1.0], 4.0),
    (3.0, [-1.0, 2.0, -3.0], -2.0),
    (0.75, [0.0, 0.0, 5.0], 0.5),
];

#[test]
fn a_circle_and_a_point_are_a_cone_with_the_point_as_apex() {
    for (r, c, h) in CONES {
        let top = apex(c, h);
        let l = &loft_sections(
            &[curves(circle_at(c, r)), LoftSection::point(top)],
            opts(),
            tolerance(),
        )
        .unwrap();
        assert_eq!(l.pieces().len(), 1);
        let l = &l.pieces()[0];
        assert_eq!(l.surfaces.len(), 1);
        assert_eq!(l.surfaces[0].v_degree(), 1);
        assert_eq!(l.parameters, vec![0.0, 1.0]);
        assert_cone(l, r, c, h, &format!("R {r}, c {c:?}, h {h}"));
        // The v = 1 row is the apex, bit for bit, whatever the weights.
        let w = l.sections[0][0].curve.weights().to_vec();
        assert_row_is_point(l, 0, 1, top, &w, "apex row");
        assert_eq!(l.collapsed, collapsed(false, true));
        // The v = 0 row is the circle's net.
        let row0 = net_row(&l.surfaces[0], 2, 0);
        for (i, (q, wq)) in row0.iter().enumerate() {
            assert_eq!(bits(*q), bits(l.sections[0][0].curve.control_points()[i]));
            assert_eq!(wq.to_bits(), w[i].to_bits());
        }
    }
}

#[test]
fn a_point_first_gives_the_same_cone_with_the_start_collapsed() {
    for (r, c, h) in CONES {
        let top = apex(c, h);
        let l = &loft_sections(
            &[LoftSection::point(top), curves(circle_at(c, r))],
            opts(),
            tolerance(),
        )
        .unwrap();
        assert_cone(
            &l.pieces()[0],
            r,
            c,
            h,
            &format!("point first, R {r}, h {h}"),
        );
        assert_eq!(l.pieces()[0].collapsed, collapsed(true, false));
        let w = l.pieces()[0].sections[1][0].curve.weights().to_vec();
        assert_row_is_point(&l.pieces()[0], 0, 0, top, &w, "apex row");
        assert_eq!(l.pieces()[0].parameters, vec![0.0, 1.0]);
    }
}

#[test]
fn the_cone_holds_at_scales_1e_minus_3_and_1e3() {
    for k in [1e-3, 1e3] {
        for (r, c, h) in CONES {
            let (r, h) = (r * k, h * k);
            let c = [c[0] * k, c[1] * k, c[2] * k];
            let top = apex(c, h);
            let l = &loft_sections(
                &[curves(circle_at(c, r)), LoftSection::point(top)],
                opts(),
                tolerance(),
            )
            .unwrap();
            assert_cone(&l.pieces()[0], r, c, h, &format!("scale {k:e}, R {r:e}"));
            let w = l.pieces()[0].sections[0][0].curve.weights().to_vec();
            assert_row_is_point(&l.pieces()[0], 0, 1, top, &w, &format!("scale {k:e}: apex"));
            assert_eq!(l.pieces()[0].collapsed, collapsed(false, true));
        }
    }
}

#[test]
fn a_line_and_a_point_are_the_triangle_between_them() {
    // S(u, v) = (1 - v) L(u) + v P with L(t) = A + (B - A)(u - 2) / 4 on [2, 6]:
    // the loft is degree 1 over two sections, so the row of the point is P.
    let (a, b, top) = (p(0.0, 0.0, 0.0), p(4.0, 1.0, 0.5), p(1.0, 3.0, 2.0));
    let line = line_curve(a, b, 2.0, 6.0);
    for l in [
        loft_sections(
            &[curves(line.clone()), LoftSection::point(top)],
            opts(),
            tolerance(),
        )
        .unwrap(),
        loft_sections(
            &[LoftSection::point(top), curves(line.clone())],
            opts(),
            tolerance(),
        )
        .unwrap(),
    ] {
        let l = &l.pieces()[0];
        let first_is_point = l.collapsed.v_start;
        let s = &l.surfaces[0];
        assert_eq!((s.u_domain().start(), s.u_domain().end()), (2.0, 6.0));
        for u in spaced(2.0, 6.0, 16) {
            for t in spaced(0.0, 1.0, 16) {
                let frac = (u - 2.0) / 4.0;
                let on_line = p(
                    a.x + (b.x - a.x) * frac,
                    a.y + (b.y - a.y) * frac,
                    a.z + (b.z - a.z) * frac,
                );
                let t_line = if first_is_point { 1.0 - t } else { t };
                let want = [
                    (1.0 - t_line) * on_line.x + t_line * top.x,
                    (1.0 - t_line) * on_line.y + t_line * top.y,
                    (1.0 - t_line) * on_line.z + t_line * top.z,
                ];
                assert_point(s.point_at(u, t).unwrap(), want, 1e-12 * 4.0, "triangle");
            }
        }
    }
}

#[test]
fn a_point_at_the_first_and_at_the_last_section_collapses_both_sides() {
    let c = [0.0, 0.0, 1.0];
    let (bottom, top) = (p(0.0, 0.0, 0.0), p(0.0, 0.0, 3.0));
    // Three sections: degree 2 by default.
    let l = &loft_sections(
        &[
            LoftSection::point(bottom),
            curves(circle_at(c, 1.0)),
            LoftSection::point(top),
        ],
        opts(),
        tolerance(),
    )
    .unwrap();
    assert_eq!(l.pieces().len(), 1);
    let l = &l.pieces()[0];
    assert_eq!(l.collapsed, collapsed(true, true));
    assert_eq!(l.surfaces[0].v_degree(), 2);
    let w = l.sections[1][0].curve.weights().to_vec();
    assert_row_is_point(l, 0, 0, bottom, &w, "first row");
    assert_row_is_point(l, 0, 2, top, &w, "last row");
    // Four sections: two circles between the points.
    let l = &loft_sections(
        &[
            LoftSection::point(bottom),
            curves(circle_at([0.0, 0.0, 1.0], 1.0)),
            curves(circle_at([0.0, 0.0, 2.0], 1.5)),
            LoftSection::point(top),
        ],
        opts(),
        tolerance(),
    )
    .unwrap();
    assert_eq!(l.pieces()[0].collapsed, collapsed(true, true));
    assert_eq!(l.pieces()[0].surfaces[0].v_degree(), 3);
    let w1 = l.pieces()[0].sections[1][0].curve.weights().to_vec();
    let w2 = l.pieces()[0].sections[2][0].curve.weights().to_vec();
    assert_row_is_point(
        &l.pieces()[0],
        0,
        0,
        bottom,
        &w1,
        "first row (neighbour is section 1)",
    );
    assert_row_is_point(
        &l.pieces()[0],
        0,
        3,
        top,
        &w2,
        "last row (neighbour is section 2)",
    );
    assert_eq!(l.pieces()[0].parameters.len(), 4);
}

#[test]
fn lofts_without_points_have_no_collapsed_side() {
    let none = collapsed(false, false);
    let a = circle_at([0.0, 0.0, 0.0], 1.0);
    let b = circle_at([0.0, 0.0, 2.0], 2.0);
    let c = circle_at([0.0, 0.0, 4.0], 1.0);
    let plain = loft(
        &[vec![a.clone()], vec![b.clone()], vec![c.clone()]],
        opts(),
        tolerance(),
    )
    .unwrap();
    assert_eq!(plain.pieces()[0].collapsed, none);
    for pieces in [
        loft_sections(&[curves(a.clone()), curves(b.clone())], opts(), tolerance()).unwrap(),
        loft_sections(
            &[
                curves(a.clone()),
                curves(b.clone()).sharp(),
                curves(c.clone()),
            ],
            opts(),
            tolerance(),
        )
        .unwrap(),
    ] {
        for piece in pieces.pieces() {
            assert_eq!(piece.collapsed, none);
        }
    }
}

// ---- oracle 7: weights and the point's compatible curve ----

#[test]
fn the_point_row_has_the_neighbours_weights_bit_for_bit_interior_ones_too() {
    // A rational circle: interior weights are not 1.
    let circle = circle_at([0.0, 0.0, 0.0], 1.0);
    assert!(circle.weights().iter().any(|&w| w != 1.0));
    let top = p(0.0, 0.0, 2.0);
    let l = &loft_sections(
        &[curves(circle), LoftSection::point(top)],
        opts(),
        tolerance(),
    )
    .unwrap();
    let neighbour = &l.pieces()[0].sections[0][0];
    assert!(neighbour.curve.weights().iter().any(|&w| w != 1.0));
    assert_point_section(
        &l.pieces()[0].sections[1][0],
        neighbour,
        top,
        "point section",
    );
    let w = neighbour.curve.weights().to_vec();
    assert_row_is_point(&l.pieces()[0], 0, 1, top, &w, "surface row");
}

#[test]
fn a_first_point_takes_its_weights_from_section_one() {
    let top = p(0.0, 0.0, -1.0);
    let l = &loft_sections(
        &[
            LoftSection::point(top),
            curves(circle_at([0.0, 0.0, 0.0], 1.0)),
            curves(circle_at([0.0, 0.0, 1.0], 2.0)),
        ],
        opts(),
        tolerance(),
    )
    .unwrap();
    assert_point_section(
        &l.pieces()[0].sections[0][0],
        &l.pieces()[0].sections[1][0],
        top,
        "first point",
    );
}

#[test]
fn the_neighbour_not_the_first_curve_decides_the_last_points_weights() {
    // Section 0 is a circle (weight w = 1/sqrt 2 inside); section 1 has a
    // different interior weight 0.9. The point after section 1 takes 0.9.
    let a = arc_on(0.0, 1.0, 1.0, 0.0, 0.0, 0.0, FRAC_1_SQRT_2);
    let b = arc_on(0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 0.9);
    let top = p(0.5, 0.5, 3.0);
    let l = &loft_sections(
        &[curves(a), curves(b), LoftSection::point(top)],
        opts(),
        tolerance(),
    )
    .unwrap();
    let point = &l.pieces()[0].sections[2][0];
    assert_eq!(
        point.curve.weights()[1],
        0.9,
        "interior weight of the neighbour"
    );
    assert_point_section(point, &l.pieces()[0].sections[1][0], top, "last point");
    assert_ne!(
        l.pieces()[0].sections[0][0].curve.weights()[1].to_bits(),
        point.curve.weights()[1].to_bits()
    );
    // The surface's last row carries them.
    let w = l.pieces()[0].sections[1][0].curve.weights().to_vec();
    assert_row_is_point(&l.pieces()[0], 0, 2, top, &w, "last row");
}

#[test]
fn the_common_domain_is_the_first_curve_sections_not_the_points() {
    // The curves' domain is [3, 5]; the point section's map is [3, 5] to
    // [3, 5], and the surface's u domain is [3, 5].
    let a = arc_on(3.0, 5.0, 1.0, 0.0, 0.0, 0.0, FRAC_1_SQRT_2);
    let b = arc_on(3.0, 5.0, 2.0, 0.0, 0.0, 1.0, FRAC_1_SQRT_2);
    let top = p(0.0, 0.0, 4.0);
    for sections in [
        vec![
            LoftSection::point(p(0.0, 0.0, -1.0)),
            curves(a.clone()),
            curves(b.clone()),
        ],
        vec![
            curves(a.clone()),
            curves(b.clone()),
            LoftSection::point(top),
        ],
    ] {
        let l = &loft_sections(&sections, opts(), tolerance()).unwrap();
        let s = &l.pieces()[0].surfaces[0];
        assert_eq!((s.u_domain().start(), s.u_domain().end()), (3.0, 5.0));
        let k = if l.pieces()[0].collapsed.v_start {
            0
        } else {
            2
        };
        let cc = &l.pieces()[0].sections[k][0];
        assert_eq!((cc.map.from.start(), cc.map.from.end()), (3.0, 5.0));
        assert_eq!(cc.map.from, cc.map.to);
        assert_eq!(cc.bound.to_bits(), 0);
        assert_eq!(cc.knot_shift.to_bits(), 0);
        assert_eq!(
            (cc.curve.domain().start(), cc.curve.domain().end()),
            (3.0, 5.0)
        );
    }
}

#[test]
fn a_curve_section_in_another_domain_is_mapped_but_the_point_is_not() {
    // The second circle is on [10, 14]: make_compatible maps it to [3, 5].
    let a = arc_on(3.0, 5.0, 1.0, 0.0, 0.0, 0.0, FRAC_1_SQRT_2);
    let b = arc_on(10.0, 14.0, 2.0, 0.0, 0.0, 1.0, FRAC_1_SQRT_2);
    let top = p(0.0, 0.0, 4.0);
    let l = &loft_sections(
        &[curves(a), curves(b), LoftSection::point(top)],
        opts(),
        tolerance(),
    )
    .unwrap();
    assert_ne!(
        l.pieces()[0].sections[1][0].map.from,
        l.pieces()[0].sections[1][0].map.to
    );
    let point = &l.pieces()[0].sections[2][0];
    assert_eq!(point.map.from, point.map.to);
    assert_eq!(
        (point.map.to.start(), point.map.to.end()),
        (3.0, 5.0),
        "the common domain"
    );
}

// ---- two segments, and the distances ----

fn two_halves(h: f64, r: f64) -> Vec<NurbsCurve> {
    let f = frame(p(0.0, 0.0, h), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0));
    vec![
        circle_curve(f, r, range(0.0, TAU / 2.0)),
        circle_curve(f, r, range(TAU / 2.0, TAU)),
    ]
}

#[test]
fn a_closed_section_of_two_segments_and_a_point_are_a_cone_in_both_segments() {
    let top = p(0.0, 0.0, 2.0);
    for first in [false, true] {
        let mut sections = vec![LoftSection::curves(two_halves(0.0, 1.5))];
        sections.insert(if first { 0 } else { 1 }, LoftSection::point(top));
        let l = &loft_sections(&sections, opts(), tolerance()).unwrap();
        assert_eq!(l.pieces()[0].surfaces.len(), 2);
        assert_eq!(l.pieces()[0].collapsed, collapsed(first, !first));
        let (curve_k, point_k, j) = if first { (1, 0, 0) } else { (0, 1, 1) };
        for s in 0..2 {
            let w = l.pieces()[0].sections[curve_k][s].curve.weights().to_vec();
            assert_row_is_point(&l.pieces()[0], s, j, top, &w, &format!("segment {s}"));
            assert_point_section(
                &l.pieces()[0].sections[point_k][s],
                &l.pieces()[0].sections[curve_k][s],
                top,
                &format!("segment {s}"),
            );
            // Cone equation on this segment.
            let surface = &l.pieces()[0].surfaces[s];
            let (ud, vd) = (surface.u_domain(), surface.v_domain());
            for u in spaced(ud.start(), ud.end(), 16) {
                for t in spaced(vd.start(), vd.end(), 16) {
                    let q = surface.point_at(u, t).unwrap();
                    let want = 1.5 * (1.0 - q.z / 2.0);
                    assert_near(q.x.hypot(q.y), want, 1e-12 * 1.5, "cone, two segments");
                }
            }
        }
    }
}

#[test]
fn the_parameters_use_the_distances_to_the_point_row_too() {
    let sections = [
        LoftSection::point(p(0.0, 0.0, -1.0)),
        curves(circle_at([0.0, 0.0, 0.0], 1.0)),
        curves(circle_at([0.0, 0.0, 1.5], 2.0)),
        LoftSection::point(p(0.0, 0.0, 4.0)),
    ];
    for parameterization in [
        Parameterization::UNIFORM,
        Parameterization::CENTRIPETAL,
        Parameterization::CHORD_LENGTH,
    ] {
        let options = LoftOptions::default().with_parameterization(parameterization);
        let l = &loft_sections(&sections, options, tolerance()).unwrap();
        let d = section_distances(&l.pieces()[0]);
        assert_eq!(d.len(), 3);
        // The first and last distances are from the apex to the farthest
        // control point of the neighbour.
        let far = |q: Point3, curve: &NurbsCurve| {
            curve
                .control_points()
                .iter()
                .map(|c| (*c - q).length())
                .fold(0.0, f64::max)
        };
        assert_near(
            d[0],
            far(p(0.0, 0.0, -1.0), &l.pieces()[0].sections[1][0].curve),
            4.0 * EPS * 8.0,
            "d0",
        );
        assert_near(
            d[2],
            far(p(0.0, 0.0, 4.0), &l.pieces()[0].sections[2][0].curve),
            4.0 * EPS * 8.0,
            "d2",
        );
        let want = parameterization.parameters_from_distances(&d).unwrap();
        assert_eq!(l.pieces()[0].parameters.len(), want.len());
        for (a, b) in l.pieces()[0].parameters.iter().zip(&want) {
            assert_near(*a, *b, 4.0 * EPS, "parameters from the distances");
        }
    }
}

// ---- sections met, point ends in a pieces-and-points loft ----

#[test]
fn the_curve_sections_and_the_apexes_are_met_in_a_longer_loft() {
    let (bottom, top) = (p(0.0, 0.0, 0.0), p(0.0, 0.0, 6.0));
    let radii = [1.0, 2.0, 1.5, 2.5];
    let sections: Vec<LoftSection> = std::iter::once(LoftSection::point(bottom))
        .chain((0..4).map(|i| curves(circle_at([0.0, 0.0, 1.0 + i as f64], radii[i]))))
        .chain(std::iter::once(LoftSection::point(top)))
        .collect();
    let l = &loft_sections(&sections, opts(), tolerance()).unwrap();
    assert_eq!(l.pieces()[0].collapsed, collapsed(true, true));
    let s = &l.pieces()[0].surfaces[0];
    let size = 6.0;
    for (k, t) in l.pieces()[0].parameters.iter().enumerate() {
        for u in spaced(s.u_domain().start(), s.u_domain().end(), 16) {
            let q = s.point_at(u, *t).unwrap();
            if k == 0 {
                assert_point(q, [0.0, 0.0, 0.0], 1e-12 * size, "bottom apex");
            } else if k == 5 {
                assert_point(q, [0.0, 0.0, 6.0], 1e-12 * size, "top apex");
            } else {
                assert_near(
                    q.x.hypot(q.y),
                    radii[k - 1],
                    1e-12 * size,
                    &format!("radius {k}"),
                );
                assert_near(q.z, k as f64, 1e-12 * size, &format!("height {k}"));
            }
        }
    }
}

#[test]
fn a_sharp_section_and_points_at_both_ends_split_into_a_cone_and_a_cone_like_piece() {
    let (bottom, top) = (p(0.0, 0.0, 0.0), p(0.0, 0.0, 5.0));
    for k in [1e-3, 1.0, 1e3] {
        let scale = |q: Point3| p(q.x * k, q.y * k, q.z * k);
        let circle = |z: f64, r: f64| curves(circle_at([0.0, 0.0, z * k], r * k));
        let sections = [
            LoftSection::point(scale(bottom)),
            circle(1.0, 1.0),
            circle(2.0, 2.0).sharp(),
            circle(3.0, 1.5),
            circle(4.0, 1.0),
            LoftSection::point(scale(top)),
        ];
        let pieces = loft_sections(&sections, opts(), tolerance())
            .unwrap()
            .pieces()
            .to_vec();
        assert_eq!(pieces.len(), 2, "scale {k:e}");
        assert_eq!(pieces[0].collapsed, collapsed(true, false));
        assert_eq!(pieces[1].collapsed, collapsed(false, true));
        assert_eq!(pieces[0].sections.len(), 3);
        assert_eq!(pieces[1].sections.len(), 4);
        // The shared section: same net, bit for bit, and the same curves.
        assert_eq!(pieces[0].sections[2], pieces[1].sections[0]);
        let (a, b) = (&pieces[0], &pieces[1]);
        let (nva, nvb) = (a.parameters.len(), b.parameters.len());
        let last = net_row(&a.surfaces[0], nva, nva - 1);
        let first = net_row(&b.surfaces[0], nvb, 0);
        assert_eq!(last.len(), first.len());
        for ((q, wq), (r, wr)) in last.iter().zip(&first) {
            assert_eq!(bits(*q), bits(*r), "scale {k:e}");
            assert_eq!(wq.to_bits(), wr.to_bits(), "scale {k:e}");
        }
        assert_bits_eq(
            a.surfaces[0].u_knots().as_slice(),
            b.surfaces[0].u_knots().as_slice(),
            "u knots",
        );
        // The apexes are the end rows of their pieces.
        let w0 = a.sections[1][0].curve.weights().to_vec();
        assert_row_is_point(a, 0, 0, scale(bottom), &w0, "bottom");
        let w3 = b.sections[2][0].curve.weights().to_vec();
        assert_row_is_point(b, 0, nvb - 1, scale(top), &w3, "top");
        for piece in &pieces {
            assert_eq!(piece.parameters[0].to_bits(), 0.0f64.to_bits());
            assert_eq!(piece.parameters.last().unwrap().to_bits(), 1.0f64.to_bits());
        }
    }
}

// ---- properties ----

#[test]
fn reversing_a_loft_with_a_point_swaps_the_collapsed_sides_and_flips_v() {
    let c = [0.5, -0.5, 0.0];
    let top = p(0.5, -0.5, 3.0);
    let forward_sections = vec![
        curves(circle_at(c, 1.0)),
        curves(circle_at([0.5, -0.5, 1.5], 2.0)),
        LoftSection::point(top),
    ];
    let mut backward_sections = forward_sections.clone();
    backward_sections.reverse();
    let f = &loft_sections(&forward_sections, opts(), tolerance()).unwrap();
    let b = &loft_sections(&backward_sections, opts(), tolerance()).unwrap();
    assert_eq!(f.pieces()[0].collapsed, collapsed(false, true));
    assert_eq!(b.pieces()[0].collapsed, collapsed(true, false));
    for (x, y) in f.pieces()[0]
        .parameters
        .iter()
        .zip(b.pieces()[0].parameters.iter().rev())
    {
        assert_near(*x, 1.0 - y, 1e-13, "parameters mirrored");
    }
    let (ud, vd) = (
        f.pieces()[0].surfaces[0].u_domain(),
        f.pieces()[0].surfaces[0].v_domain(),
    );
    for u in spaced(ud.start(), ud.end(), 16) {
        for t in spaced(vd.start(), vd.end(), 16) {
            let x = f.pieces()[0].surfaces[0].point_at(u, t).unwrap();
            let y = b.pieces()[0].surfaces[0].point_at(u, 1.0 - t).unwrap();
            assert!(
                (x - y).length() <= 1e-11 * 3.0,
                "({u}, {t}): {:e}",
                (x - y).length()
            );
        }
    }
}

#[test]
fn translating_a_cone_translates_every_point_and_keeps_the_collapsed_side() {
    let shift = [3.5, -2.25, 7.0];
    let (r, c, h) = (2.0, [0.0, 0.0, 0.0], 3.0);
    let moved_c = [c[0] + shift[0], c[1] + shift[1], c[2] + shift[2]];
    let a = &loft_sections(
        &[curves(circle_at(c, r)), LoftSection::point(apex(c, h))],
        opts(),
        tolerance(),
    )
    .unwrap();
    let b = &loft_sections(
        &[
            curves(circle_at(moved_c, r)),
            LoftSection::point(apex(moved_c, h)),
        ],
        opts(),
        tolerance(),
    )
    .unwrap();
    assert_eq!(a.pieces()[0].collapsed, b.pieces()[0].collapsed);
    for u in spaced(
        a.pieces()[0].surfaces[0].u_domain().start(),
        a.pieces()[0].surfaces[0].u_domain().end(),
        16,
    ) {
        for t in spaced(0.0, 1.0, 16) {
            let x = a.pieces()[0].surfaces[0].point_at(u, t).unwrap();
            let y = b.pieces()[0].surfaces[0].point_at(u, t).unwrap();
            assert_point(
                y,
                [x.x + shift[0], x.y + shift[1], x.z + shift[2]],
                1e-11 * 12.0,
                "translated",
            );
        }
    }
    assert_cone(&b.pieces()[0], r, moved_c, h, "translated cone");
}

#[test]
fn scaling_a_cone_by_1e_minus_3_and_1e3_scales_its_points() {
    let (r, c, h) = (2.0, [0.5, 0.25, -1.0], 3.0);
    let unit = &loft_sections(
        &[curves(circle_at(c, r)), LoftSection::point(apex(c, h))],
        opts(),
        tolerance(),
    )
    .unwrap();
    for k in [1e-3, 1e3] {
        let ck = [c[0] * k, c[1] * k, c[2] * k];
        let scaled = &loft_sections(
            &[
                curves(circle_at(ck, r * k)),
                LoftSection::point(apex(ck, h * k)),
            ],
            opts(),
            tolerance(),
        )
        .unwrap();
        for u in spaced(
            unit.pieces()[0].surfaces[0].u_domain().start(),
            unit.pieces()[0].surfaces[0].u_domain().end(),
            16,
        ) {
            for t in spaced(0.0, 1.0, 16) {
                let x = unit.pieces()[0].surfaces[0].point_at(u, t).unwrap();
                let y = scaled.pieces()[0].surfaces[0].point_at(u, t).unwrap();
                assert_point(
                    y,
                    [x.x * k, x.y * k, x.z * k],
                    1e-11 * 4.0 * k,
                    &format!("scale {k:e}"),
                );
            }
        }
    }
}
