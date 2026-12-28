//! `loft(sections, options, tolerance)`: surfaces through sections, one per
//! segment, `u` the compatible curves' parameter, `v` in `[0, 1]` across the
//! sections, net index `i * n_v + j`.
//!
//! Oracles (spec section 5): a known surface back (the vase), every section
//! met, circles stay circles, end rows copied, segments sharing boundaries,
//! the knots, agreement with `ruled`, the default parameterization.
//!
//! Where a test asserts bit-for-bit equality it says why: the two sides run
//! the same operations on the same values, or one side is a copy of the other.

use crate::common;

use common::*;
use fit::Parameterization;
use geometry::Point3;
use nurbs::{NurbsCurve, NurbsSurface};
use rcad_construct::{CompatibleCurve, Loft, LoftOptions, loft, make_compatible, ruled_surface};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI};

// ---- helpers ----

fn options(degree: Option<usize>, parameterization: Parameterization) -> LoftOptions {
    let options = LoftOptions::default().with_parameterization(parameterization);
    match degree {
        Some(degree) => options.with_degree(degree),
        None => options,
    }
}

/// One curve per section, one segment each.
fn one_segment(curves: Vec<NurbsCurve>) -> Vec<Vec<NurbsCurve>> {
    curves.into_iter().map(|c| vec![c]).collect()
}

/// The same knots and degree, new points and weights.
fn rebuilt(c: &NurbsCurve, shift: Point3, weights: Vec<f64>) -> NurbsCurve {
    let points = c
        .control_points()
        .iter()
        .map(|q| p(q.x + shift.x, q.y + shift.y, q.z + shift.z))
        .collect();
    spline_curve(c.degree(), c.knots().as_slice().to_vec(), points, weights)
}

fn size_of_sections(sections: &[Vec<NurbsCurve>]) -> f64 {
    let all: Vec<&NurbsCurve> = sections.iter().flatten().collect();
    size_of(&all)
}

fn n_v(l: &Loft) -> usize {
    l.pieces()[0].parameters.len()
}

/// The point of the input curve that `cc` follows at the compatible
/// parameter `u`: the inverse of `cc.map`, clamped into the input's domain.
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

/// Oracle 2: at 33 `u` per segment, `S_s(u, t_k)` is the input curve's
/// point, within `1e-12 * size` (plus the elevation bound `make_compatible`
/// states for the curve, which is 0.0 when no elevation was needed).
#[track_caller]
fn assert_sections_met(l: &Loft, inputs: &[Vec<NurbsCurve>], size: f64) {
    assert_eq!(l.pieces()[0].sections.len(), inputs.len());
    for (s, surface) in l.pieces()[0].surfaces.iter().enumerate() {
        let dom = surface.u_domain();
        for (k, t) in l.pieces()[0].parameters.iter().enumerate() {
            let cc = &l.pieces()[0].sections[k][s];
            for u in spaced(dom.start(), dom.end(), 32) {
                let got = surface.point_at(u, *t).unwrap();
                let want = input_point(&inputs[k][s], cc, u);
                let gap = (got - want).length();
                assert!(
                    gap <= 1e-12 * size + cc.bound,
                    "segment {s}, section {k}, u = {u}: gap {gap:e} (size {size})"
                );
            }
        }
    }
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

fn coords(points: &[Point3]) -> Vec<f64> {
    points.iter().flat_map(|q| [q.x, q.y, q.z]).collect()
}

/// Point `index` of a net, as `[x, y, z]` bits.
fn bits(q: Point3) -> [u64; 3] {
    [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()]
}

/// Oracle 9's formula: the largest control-point distance per neighbouring
/// pair of sections, over all segments, in fit's own expression.
fn section_distances(l: &Loft) -> Vec<f64> {
    (0..l.pieces()[0].sections.len() - 1)
        .map(|k| {
            let mut largest = 0.0f64;
            for s in 0..l.pieces()[0].sections[0].len() {
                let a = l.pieces()[0].sections[k][s].curve.control_points();
                let b = l.pieces()[0].sections[k + 1][s].curve.control_points();
                for (x, y) in a.iter().zip(b) {
                    let d = (y.x - x.x).hypot(y.y - x.y).hypot(y.z - x.z);
                    largest = largest.max(d);
                }
            }
            largest
        })
        .collect()
}

fn assert_parameters_well_formed(l: &Loft) {
    let t = &l.pieces()[0].parameters;
    assert_eq!(t[0].to_bits(), 0.0f64.to_bits(), "first parameter is +0.0");
    assert_eq!(*t.last().unwrap(), 1.0, "last parameter is exactly 1");
    assert!(t.windows(2).all(|w| w[0] < w[1]), "strictly increasing");
}

// ---- oracle 1: the vase, a known surface back ----

/// `sum_a c[a] * C(q, a) v^a (1 - v)^(q - a)`.
fn bernstein_poly(c: &[f64], v: f64) -> f64 {
    let q = c.len() - 1;
    let mut binomial = 1.0;
    let mut sum = 0.0;
    for (a, ca) in c.iter().enumerate() {
        if a > 0 {
            binomial = binomial * (q - a + 1) as f64 / a as f64;
        }
        sum += ca * binomial * v.powi(a as i32) * (1.0 - v).powi((q - a) as i32);
    }
    sum
}

/// Quarter arc of radius 1: control points `(x_i, y_i)`, weights `w_i`.
const ARC_XY: [(f64, f64); 3] = [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)];
const ARC_W: [f64; 3] = [1.0, FRAC_1_SQRT_2, 1.0];

fn vase_radius(q: usize) -> Vec<f64> {
    [
        vec![1.0, 2.0],
        vec![1.0, 2.5, 1.5],
        vec![1.0, 3.0, 0.5, 2.0],
    ][q - 1]
        .clone()
}

fn vase_height(q: usize) -> Vec<f64> {
    [
        vec![0.0, 3.0],
        vec![0.0, 4.0, 2.0],
        vec![0.0, 2.0, 5.0, 3.0],
    ][q - 1]
        .clone()
}

/// The vase cut at `v = k / q`: the quarter arc at radius `r(v)` and height
/// `h(v)`, both Bezier polynomials of degree `q` in `v`.
fn vase_sections(q: usize) -> Vec<Vec<NurbsCurve>> {
    let (radius, height) = (vase_radius(q), vase_height(q));
    (0..=q)
        .map(|k| {
            let v = k as f64 / q as f64;
            let (r, h) = (bernstein_poly(&radius, v), bernstein_poly(&height, v));
            let points = ARC_XY.iter().map(|&(x, y)| p(r * x, r * y, h)).collect();
            vec![spline_curve(
                2,
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                points,
                ARC_W.to_vec(),
            )]
        })
        .collect()
}

/// S(u, v) = (r(v) * arc_x(u), r(v) * arc_y(u), h(v)) is itself a rational
/// patch, Bezier of degree `q` in `v`, with control points `(R_a x_i,
/// R_a y_i, H_a)` and weights `w_i` for every `a` (the weights do not depend
/// on `v`, so the Bernstein functions in `v` sum to 1 and divide out). The
/// loft through `q + 1` sections at `v = k / q` with `UNIFORM` parameters
/// and degree `q` is that patch, because interpolation of a degree `q`
/// polynomial at `q + 1` sites is exact.
#[track_caller]
fn assert_vase(q: usize) {
    let sections = vase_sections(q);
    let size = size_of_sections(&sections);
    let l = loft(
        &sections,
        options(Some(q), Parameterization::UNIFORM),
        tolerance(),
    )
    .unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 1);
    let s = &l.pieces()[0].surfaces[0];
    let (radius, height) = (vase_radius(q), vase_height(q));
    let nv = q + 1;
    assert_eq!(s.v_degree(), q);
    assert_eq!(s.u_degree(), 2);
    assert_eq!(s.control_points().len(), 3 * nv);
    for (i, &(x, y)) in ARC_XY.iter().enumerate() {
        for a in 0..nv {
            let want = [radius[a] * x, radius[a] * y, height[a]];
            let got = s.control_points()[i * nv + a];
            for (g, w) in [got.x, got.y, got.z].into_iter().zip(want) {
                assert!(
                    (g - w).abs() <= 1e-12 * size,
                    "q = {q}, net ({i}, {a}): {g} vs {w}"
                );
            }
            let weight = s.weights()[i * nv + a];
            assert!(
                (weight - ARC_W[i]).abs() <= 1e-12,
                "q = {q}, weight ({i}, {a}): {weight} vs {}",
                ARC_W[i]
            );
        }
    }
    // Knots exactly: Bezier in v. Bitwise because they are 0.0 and 1.0 copies.
    let mut bezier = vec![0.0; q + 1];
    bezier.extend(vec![1.0; q + 1]);
    assert_bits_eq(s.v_knots().as_slice(), &bezier, "v knots");
    // UNIFORM: t_k = k / n computed as a sum over a total, the same
    // quotient as `k as f64 / q as f64`.
    let sites: Vec<f64> = (0..=q).map(|k| k as f64 / q as f64).collect();
    assert_bits_eq(&l.pieces()[0].parameters, &sites, "parameters");
}

#[test]
fn the_vase_is_met_back_at_degree_1() {
    assert_vase(1);
}

#[test]
fn the_vase_is_met_back_at_degree_2() {
    assert_vase(2);
}

#[test]
fn the_vase_is_met_back_at_degree_3() {
    assert_vase(3);
}

#[test]
fn the_vase_agrees_with_its_closed_form_between_the_sections() {
    // The loft is the vase everywhere, not only at the sections.
    for q in 1..=3 {
        let sections = vase_sections(q);
        let size = size_of_sections(&sections);
        let l = loft(
            &sections,
            options(Some(q), Parameterization::UNIFORM),
            tolerance(),
        )
        .unwrap();
        let (radius, height) = (vase_radius(q), vase_height(q));
        let s = &l.pieces()[0].surfaces[0];
        for u in spaced(0.0, 1.0, 10) {
            // The arc itself, as the input section at that u.
            let arc = sections[0][0].point_at(u).unwrap();
            let r0 = bernstein_poly(&radius, 0.0);
            for v in spaced(0.0, 1.0, 10) {
                let r = bernstein_poly(&radius, v);
                let want = [arc.x / r0 * r, arc.y / r0 * r, bernstein_poly(&height, v)];
                let got = s.point_at(u, v).unwrap();
                assert_point(got, want, 1e-12 * size, &format!("q = {q}, ({u}, {v})"));
            }
        }
    }
}

// ---- oracle 2: every section is met ----

#[test]
fn every_section_is_met_for_curves_of_different_degree_domain_and_knots() {
    let a = rebuilt(
        &bezier_curve(2, 0.0, 1.0, 2.0),
        p(0.0, 0.0, 0.0),
        vec![1.0, 0.8, 1.0],
    );
    let b = rebuilt(
        &bezier_curve(3, 2.0, 5.0, 3.0),
        p(0.0, 0.0, 4.0),
        vec![1.0, 1.2, 0.9, 1.0],
    );
    let c = rebuilt(
        &curve_with_knots(2, 0.0, 3.0, &[1.0, 2.0], 2.5),
        p(1.0, -1.0, 8.0),
        vec![1.0, 1.1, 0.7, 1.3, 1.0],
    );
    // End weights 2, not 1: make_compatible scales them to 1.
    let d = rebuilt(
        &bezier_curve(2, -1.0, 1.0, 1.5),
        p(0.0, 1.0, 12.0),
        vec![2.0, 1.0, 2.0],
    );
    let sections = one_segment(vec![a, b, c, d]);
    let size = size_of_sections(&sections);
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 1);
    assert_eq!(l.pieces()[0].surfaces[0].v_degree(), 3);
    assert_sections_met(&l, &sections, size);
}

#[test]
fn every_section_is_met_with_the_given_degree_and_parameterization() {
    let sections = one_segment(
        (0..6)
            .map(|k| {
                let kf = k as f64;
                rebuilt(
                    &bezier_curve(3, 0.0, 1.0, 1.0 + 0.25 * kf),
                    p(0.5 * kf, kf * kf * 0.3, 2.0 * kf),
                    vec![1.0, 1.0 + 0.1 * kf, 0.9, 1.0],
                )
            })
            .collect(),
    );
    let size = size_of_sections(&sections);
    for q in [1, 2, 3, 4, 5] {
        for (name, parameterization) in [
            ("uniform", Parameterization::UNIFORM),
            ("centripetal", Parameterization::CENTRIPETAL),
            ("chord length", Parameterization::CHORD_LENGTH),
        ] {
            let l = loft(&sections, options(Some(q), parameterization), tolerance()).unwrap();
            assert_eq!(l.pieces()[0].surfaces[0].v_degree(), q, "{name}");
            assert_sections_met(&l, &sections, size);
        }
    }
}

#[test]
fn every_section_of_every_segment_is_met() {
    let sections: Vec<Vec<NurbsCurve>> = (0..4).map(joined_pair).collect();
    let size = size_of_sections(&sections);
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 2);
    assert_sections_met(&l, &sections, size);
}

/// Two segments of section `k`, bitwise joined: a quadratic from `A` to
/// `B` and a line from `B` to `C`. `B` is one value shared by both curves.
fn joined_pair(k: usize) -> Vec<NurbsCurve> {
    let (s, h) = (1.0 + 0.5 * k as f64, k as f64);
    let a = p(0.0, 0.0, h);
    let m = p(1.5 * s, -s, h + 1.0);
    let b = p(2.0 * s, s, h + 0.5);
    let c = p(3.0 * s, 3.5 * s, 1.5 * h);
    vec![
        spline_curve(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![a, m, b],
            vec![1.0, 0.8, 1.0],
        ),
        line_curve(b, c, 0.0, 2.0),
    ]
}

// ---- oracles 3 and 4: circles ----

/// An arc of `angle` at `radius` about `(cx, cy)`, at height `h`.
fn arc(angle: f64, radius: f64, cx: f64, cy: f64, h: f64) -> NurbsCurve {
    circle_curve(
        frame(p(cx, cy, h), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        radius,
        range(0.0, angle),
    )
}

#[test]
fn arcs_of_one_angle_keep_every_columns_weights_and_lie_at_the_sections_radius() {
    let radii = [1.0, 2.5, 1.5, 3.0];
    let centres = [(0.0, 0.0), (0.5, -0.3), (-0.4, 0.2), (0.1, 0.1)];
    let heights = [0.0, 1.0, 2.5, 3.0];
    let sections = one_segment(
        (0..4)
            .map(|k| arc(1.2, radii[k], centres[k].0, centres[k].1, heights[k]))
            .collect(),
    );
    let size = size_of_sections(&sections);
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    let s = &l.pieces()[0].surfaces[0];
    let nv = n_v(&l);
    // The input's own weights, the same for every section.
    let w = l.pieces()[0].sections[0][0].curve.weights().to_vec();
    for section in &l.pieces()[0].sections[1..4] {
        assert_bits_eq(section[0].curve.weights(), &w, "sections' weights");
    }
    // Weights: interpolating one constant in every row of the fourth
    // coordinate. Within 4 EPSILON, relative.
    for (i, wi) in w.iter().enumerate() {
        for j in 0..nv {
            let got = s.weights()[i * nv + j];
            assert!(
                (got - wi).abs() <= 4.0 * EPS * wi,
                "column {i}, row {j}: weight {got:e} vs {wi:e}"
            );
        }
    }
    // Radius, centre and height at every section.
    for (k, t) in l.pieces()[0].parameters.iter().enumerate() {
        let dom = s.u_domain();
        for u in spaced(dom.start(), dom.end(), 32) {
            let q = s.point_at(u, *t).unwrap();
            let r = (q.x - centres[k].0).hypot(q.y - centres[k].1);
            assert_near(
                r,
                radii[k],
                1e-12 * size,
                &format!("radius, section {k}, u {u}"),
            );
            assert_near(
                q.z,
                heights[k],
                1e-12 * size,
                &format!("height, section {k}"),
            );
        }
    }
    assert_sections_met(&l, &sections, size);
}

#[test]
fn arcs_of_90_60_and_30_degrees_are_each_met_as_circles_in_every_order() {
    let angles = [FRAC_PI_2, PI / 3.0, PI / 6.0];
    let radii = [2.0, 1.0, 3.0];
    let centres = [(0.0, 0.0), (0.4, 0.2), (-0.3, 0.5)];
    let heights = [0.0, 1.5, 3.0];
    for order in permutations(3) {
        let sections = one_segment(
            order
                .iter()
                .map(|&a| arc(angles[a], radii[a], centres[a].0, centres[a].1, heights[a]))
                .collect(),
        );
        let size = size_of_sections(&sections);
        let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
        let s = &l.pieces()[0].surfaces[0];
        assert_eq!(s.v_degree(), 2);
        for (k, &a) in order.iter().enumerate() {
            let dom = s.u_domain();
            for u in spaced(dom.start(), dom.end(), 32) {
                let q = s.point_at(u, l.pieces()[0].parameters[k]).unwrap();
                let r = (q.x - centres[a].0).hypot(q.y - centres[a].1);
                assert_near(
                    r,
                    radii[a],
                    1e-12 * size,
                    &format!("{order:?}: radius, section {k}"),
                );
                assert_near(
                    q.z,
                    heights[a],
                    1e-12 * size,
                    &format!("{order:?}: height, section {k}"),
                );
            }
        }
        assert_sections_met(&l, &sections, size);
    }
}

// ---- oracle 5: end rows copied ----

/// Values `x` with `(w * x) / w != x`: dividing a weighted coordinate back
/// does not return the coordinate.
fn inexact_under_weight(w: f64, count: usize) -> Vec<f64> {
    let found: Vec<f64> = (1..2000)
        .map(|n| n as f64 * 0.1)
        .filter(|&x| (w * x) / w != x)
        .take(count)
        .collect();
    assert_eq!(found.len(), count, "no coordinates found for weight {w}");
    found
}

#[test]
fn end_rows_equal_the_first_and_last_sections_bit_for_bit() {
    // Middle weights 0.7, 1.9 and 0.3 are chosen so that dividing a weighted
    // coordinate back changes it: the copy is what keeps the bits.
    let weights = [0.7, 1.9, 0.3];
    let mut sections = Vec::new();
    for (k, &weight) in weights.iter().enumerate() {
        let kf = k as f64;
        let xs = inexact_under_weight(weight, 3);
        let points = vec![
            p(0.0 + kf, 0.0, kf),
            p(xs[0], xs[1], xs[2]),
            p(4.0, 1.0 + kf, 0.5 * kf),
        ];
        sections.push(vec![spline_curve(
            2,
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            points,
            vec![1.0, weight, 1.0],
        )]);
    }
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    let s = &l.pieces()[0].surfaces[0];
    let nv = n_v(&l);
    for (end, k) in [(0, 0), (nv - 1, 2)] {
        let cc = &l.pieces()[0].sections[k][0].curve;
        for i in 0..3 {
            assert_eq!(
                bits(s.control_points()[i * nv + end]),
                bits(cc.control_points()[i]),
                "point, column {i}, row {end}"
            );
            assert_eq!(
                s.weights()[i * nv + end].to_bits(),
                cc.weights()[i].to_bits(),
                "weight, column {i}, row {end}"
            );
        }
    }
}

#[test]
fn end_rows_copy_the_scaled_weights_when_the_input_end_weights_are_not_one() {
    // make_compatible divides by the first weight (3); the loft copies what it
    // returned, not what it was given.
    let sections = one_segment(
        (0..3)
            .map(|k| {
                let kf = k as f64;
                spline_curve(
                    2,
                    vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                    vec![
                        p(kf, 0.0, 0.0),
                        p(1.0, 1.0 + 0.1 * kf, kf),
                        p(2.0, 0.0, 1.0 + kf),
                    ],
                    vec![3.0, 1.7 + kf, 3.0],
                )
            })
            .collect(),
    );
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    let s = &l.pieces()[0].surfaces[0];
    let nv = n_v(&l);
    for (end, k) in [(0, 0), (nv - 1, 2)] {
        let cc = &l.pieces()[0].sections[k][0].curve;
        assert_eq!((cc.weights()[0], cc.weights()[2]), (1.0, 1.0));
        for i in 0..3 {
            assert_eq!(
                bits(s.control_points()[i * nv + end]),
                bits(cc.control_points()[i])
            );
            assert_eq!(
                s.weights()[i * nv + end].to_bits(),
                cc.weights()[i].to_bits()
            );
        }
    }
}

// ---- oracle 6: neighbouring segments share their boundary ----

/// The `u`-column `i` of a net: `n_v` points and weights.
fn column(s: &NurbsSurface, i: usize) -> (Vec<[u64; 3]>, Vec<u64>) {
    let nv = s.v_knots().control_point_count();
    let points = (0..nv)
        .map(|j| bits(s.control_points()[i * nv + j]))
        .collect();
    let weights = (0..nv).map(|j| s.weights()[i * nv + j].to_bits()).collect();
    (points, weights)
}

fn last_column(s: &NurbsSurface) -> (Vec<[u64; 3]>, Vec<u64>) {
    column(s, s.u_knots().control_point_count() - 1)
}

#[test]
fn neighbouring_surfaces_share_their_boundary_bit_for_bit() {
    // The sections are joined bit for bit, so both columns are interpolated
    // from identical rows with identical parameters and knots.
    let sections: Vec<Vec<NurbsCurve>> = (0..4).map(joined_pair).collect();
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 2);
    assert_eq!(
        last_column(&l.pieces()[0].surfaces[0]),
        column(&l.pieces()[0].surfaces[1], 0)
    );
    assert_bits_eq(
        l.pieces()[0].surfaces[0].v_knots().as_slice(),
        l.pieces()[0].surfaces[1].v_knots().as_slice(),
        "v knots shared",
    );
}

/// A closed section of three line segments; the corners are single values
/// shared by the segments that meet there.
fn triangle(k: usize) -> Vec<NurbsCurve> {
    let (s, h) = (1.0 + 0.5 * k as f64, k as f64);
    let (v0, v1, v2) = (p(0.0, 0.0, h), p(4.0 * s, 0.0, h), p(s, 3.0 * s, h + 0.25));
    vec![
        line_curve(v0, v1, 0.0, 1.0),
        line_curve(v1, v2, 0.0, 2.0),
        line_curve(v2, v0, 5.0, 6.0),
    ]
}

#[test]
fn a_closed_loft_shares_the_seam_between_the_last_surface_and_the_first() {
    let sections: Vec<Vec<NurbsCurve>> = (0..3).map(triangle).collect();
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 3);
    for s in 0..2 {
        assert_eq!(
            last_column(&l.pieces()[0].surfaces[s]),
            column(&l.pieces()[0].surfaces[s + 1], 0),
            "joint {s}"
        );
    }
    assert_eq!(
        last_column(&l.pieces()[0].surfaces[2]),
        column(&l.pieces()[0].surfaces[0], 0),
        "seam"
    );
    for s in &l.pieces()[0].surfaces {
        assert_bits_eq(
            s.v_knots().as_slice(),
            l.pieces()[0].surfaces[0].v_knots().as_slice(),
            "v knots",
        );
    }
    assert_sections_met(&l, &sections, size_of_sections(&sections));
}

#[test]
fn every_surface_has_the_same_v_knots_and_parameters_are_the_lofts() {
    let sections: Vec<Vec<NurbsCurve>> = (0..5).map(triangle).collect();
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(l.pieces()[0].parameters.len(), 5);
    let want = fit::interpolation_knots(3, &l.pieces()[0].parameters, 0, 0).unwrap();
    for s in &l.pieces()[0].surfaces {
        assert_bits_eq(s.v_knots().as_slice(), want.as_slice(), "v knots");
    }
}

// ---- the result's shape ----

#[test]
fn the_result_has_one_surface_per_segment_and_the_sections_as_given() {
    let sections: Vec<Vec<NurbsCurve>> = (0..4).map(joined_pair).collect();
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 2);
    assert_eq!(l.pieces()[0].parameters.len(), 4);
    assert_eq!(l.pieces()[0].sections.len(), 4);
    assert!(l.pieces()[0].sections.iter().all(|row| row.len() == 2));
    assert_parameters_well_formed(&l);
    // u: section 0's domain, degree and knots, for each segment.
    let piece = &l.pieces()[0];
    for s in 0..2 {
        let first = &piece.sections[0][s].curve;
        let surface = &piece.surfaces[s];
        assert_eq!(surface.u_degree(), first.degree());
        assert_bits_eq(
            surface.u_knots().as_slice(),
            first.knots().as_slice(),
            "u knots",
        );
        assert_eq!(surface.u_domain(), sections[0][s].domain());
        assert_eq!(
            surface.control_points().len(),
            first.control_points().len() * 4
        );
    }
    // The sections are what make_compatible returns for each segment's column.
    for s in 0..2 {
        let column: Vec<NurbsCurve> = sections.iter().map(|row| row[s].clone()).collect();
        let want = make_compatible(&column, tolerance()).unwrap();
        for (k, w) in want.iter().enumerate() {
            assert_eq!(&l.pieces()[0].sections[k][s], w, "section {k}, segment {s}");
        }
    }
}

// ---- oracle 7: the knots ----

fn line_sections(heights: &[f64]) -> Vec<Vec<NurbsCurve>> {
    heights
        .iter()
        .enumerate()
        .map(|(k, &h)| {
            vec![line_curve(
                p(0.1 * k as f64, 0.0, h),
                p(3.0, 1.0 + 0.2 * k as f64, h),
                0.0,
                1.0,
            )]
        })
        .collect()
}

fn bezier_knots(q: usize) -> Vec<f64> {
    let mut knots = vec![0.0; q + 1];
    knots.extend(vec![1.0; q + 1]);
    knots
}

#[test]
fn two_three_and_four_sections_at_the_default_degree_have_bezier_knots() {
    for (n, q) in [(2, 1), (3, 2), (4, 3)] {
        let heights: Vec<f64> = (0..n).map(|k| [0.0, 1.0, 3.5, 4.0][k]).collect();
        let l = loft(
            &line_sections(&heights),
            LoftOptions::default(),
            tolerance(),
        )
        .unwrap();
        let s = &l.pieces()[0].surfaces[0];
        assert_eq!(s.v_degree(), q, "{n} sections");
        // Exactly 0.0 and 1.0: the clamped ends are copies, with no interior.
        assert_bits_eq(
            s.v_knots().as_slice(),
            &bezier_knots(q),
            &format!("{n} sections"),
        );
    }
}

#[test]
fn five_sections_at_the_default_degree_have_one_interior_knot_the_mean_of_three_parameters() {
    let l = loft(
        &line_sections(&[0.0, 1.0, 3.0, 3.5, 7.0]),
        LoftOptions::default(),
        tolerance(),
    )
    .unwrap();
    let t = &l.pieces()[0].parameters;
    let s = &l.pieces()[0].surfaces[0];
    assert_eq!(s.v_degree(), 3);
    let knots = s.v_knots().as_slice();
    assert_eq!(knots.len(), 9);
    assert_bits_eq(&knots[..4], &[0.0; 4], "start");
    assert_bits_eq(&knots[5..], &[1.0; 4], "end");
    // As fit computes it, bit for bit (the same call on the same parameters)...
    let want = fit::interpolation_knots(3, t, 0, 0).unwrap();
    assert_bits_eq(knots, want.as_slice(), "knots");
    // ...and in value (t1 + t2 + t3) / 3, which differs from fit's order of
    // summation by at most a few roundings.
    assert_near(
        knots[4],
        (t[1] + t[2] + t[3]) / 3.0,
        4.0 * EPS,
        "interior knot",
    );
}

#[test]
fn a_given_degree_changes_the_knots_to_match() {
    let heights = [0.0, 1.0, 3.0, 3.5, 7.0];
    for q in [1, 2, 3, 4] {
        let l = loft(
            &line_sections(&heights),
            options(Some(q), Parameterization::default()),
            tolerance(),
        )
        .unwrap();
        let want = fit::interpolation_knots(q, &l.pieces()[0].parameters, 0, 0).unwrap();
        assert_eq!(l.pieces()[0].surfaces[0].v_degree(), q);
        assert_bits_eq(
            l.pieces()[0].surfaces[0].v_knots().as_slice(),
            want.as_slice(),
            &format!("q = {q}"),
        );
    }
    // n - 1 sections degree: Bezier.
    let l = loft(
        &line_sections(&heights),
        options(Some(4), Parameterization::default()),
        tolerance(),
    )
    .unwrap();
    assert_bits_eq(
        l.pieces()[0].surfaces[0].v_knots().as_slice(),
        &bezier_knots(4),
        "q = n - 1",
    );
}

// ---- oracle 8: agreement with ruled ----

#[test]
fn two_sections_at_degree_one_are_the_ruled_surface_bit_for_bit() {
    // Different degree, domain and weights, so make_compatible does real work
    // on both sides. Both interpolate or copy the same rows: two rows at
    // degree 1 are the control points themselves, and both copy the ends.
    let a = rebuilt(
        &bezier_curve(2, 0.0, 1.0, 2.0),
        p(0.0, 0.0, 0.0),
        vec![1.0, 0.6, 1.0],
    );
    let b = line_curve(p(0.0, 1.0, 3.0), p(5.0, 2.0, 3.5), 10.0, 18.0);
    let want = ruled_surface(&a, &b, tolerance()).unwrap();
    let l = loft(
        &[vec![a], vec![b]],
        options(Some(1), Parameterization::default()),
        tolerance(),
    )
    .unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 1);
    assert_same_surface(&l.pieces()[0].surfaces[0], &want.surface, "loft vs ruled");
    assert_eq!(l.pieces()[0].sections[0][0], want.first);
    assert_eq!(l.pieces()[0].sections[1][0], want.second);
}

#[test]
fn two_sections_at_the_default_degree_are_the_ruled_surface_too() {
    // The default degree for two sections is min(3, 1) = 1.
    let a = line_curve(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), 1.0, 3.0);
    let b = line_curve(p(0.0, 3.0, 1.0), p(4.0, 1.0, 2.0), 10.0, 18.0);
    let want = ruled_surface(&a, &b, tolerance()).unwrap();
    let l = loft(&[vec![a], vec![b]], LoftOptions::default(), tolerance()).unwrap();
    assert_same_surface(&l.pieces()[0].surfaces[0], &want.surface, "loft vs ruled");
}

// ---- oracle 9: the default parameterization is centripetal ----

#[test]
fn the_default_parameters_are_centripetal_over_the_largest_control_point_distances() {
    let sections: Vec<Vec<NurbsCurve>> = (0..5).map(joined_pair).collect();
    let l = loft(&sections, LoftOptions::default(), tolerance()).unwrap();
    let d = section_distances(&l);
    let want = Parameterization::CENTRIPETAL
        .parameters_from_distances(&d)
        .unwrap();
    assert_bits_eq(&l.pieces()[0].parameters, &want, "centripetal");
    assert_eq!(
        LoftOptions::default().parameterization,
        Parameterization::CENTRIPETAL
    );
    assert_eq!(LoftOptions::default().degree, None);
}

#[test]
fn the_distance_is_the_largest_over_all_segments_and_columns() {
    // Segment 0 moves 1 per section; segment 1 moves by 1, 4, 9, ... in one
    // corner. The largest per pair is segment 1's, so parameters follow it.
    let sections: Vec<Vec<NurbsCurve>> = (0..4)
        .map(|k| {
            let kf = k as f64;
            let b = p(2.0, 0.0, kf);
            vec![
                line_curve(p(0.0, 0.0, kf), b, 0.0, 1.0),
                line_curve(b, p(4.0, 0.0, kf + kf * kf), 0.0, 1.0),
            ]
        })
        .collect();
    let l = loft(
        &sections,
        options(None, Parameterization::CHORD_LENGTH),
        tolerance(),
    )
    .unwrap();
    // Pairs: segment 1's far end moves 2, 4, 6 (k + k^2: 0, 2, 6, 12).
    let want = Parameterization::CHORD_LENGTH
        .parameters_from_distances(&section_distances(&l))
        .unwrap();
    assert_bits_eq(&l.pieces()[0].parameters, &want, "chord length");
    assert_eq!(section_distances(&l), vec![2.0, 4.0, 6.0]);
    assert_bits_eq(
        &l.pieces()[0].parameters,
        &[0.0, 2.0 / 12.0, 6.0 / 12.0, 1.0],
        "hand-worked",
    );
}

#[test]
fn each_parameterization_option_is_used() {
    let sections: Vec<Vec<NurbsCurve>> = (0..4).map(joined_pair).collect();
    for (name, p) in [
        ("uniform", Parameterization::UNIFORM),
        ("chord length", Parameterization::CHORD_LENGTH),
        ("exponent 0.3", Parameterization::new(0.3).unwrap()),
    ] {
        let l = loft(&sections, options(None, p), tolerance()).unwrap();
        let want = p.parameters_from_distances(&section_distances(&l)).unwrap();
        assert_bits_eq(&l.pieces()[0].parameters, &want, name);
    }
}
