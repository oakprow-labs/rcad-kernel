//! P4-15 part a: `loft_with_ends`, the derivatives a loft is given at its end
//! sections.
//!
//! Oracles (spec "Oracles"): the surface's `S_v` and `S_vv` at `v = 0` and
//! `v = 1` are the field `D(t) = sum N_i w_i T_i / sum N_i w_i` of the given
//! curve; every section is still met and the end rows are copied; a translated
//! circle with `T = L * axis`, `T2 = 0` is a cylinder; a loft built with
//! the exact vectors of a sphere (or of a cylinder) leaves it with the same
//! position, normal and normal curvature; symmetry, power-of-two scaling and
//! translation; `LoftEnds::default()` is `loft`; segments keep sharing their
//! boundary column.
//!
//! The bound for the derivatives (`derivative_bound`): control points are
//! found by a banded solve whose rounding is a small multiple of
//! `eps * M`, with `M` the largest of the model's size and the given vectors;
//! the multiple is at most the number of control points across `v`, `n_v`,
//! times a constant 16 for the collocation. Each derivative of order `k`
//! divides differences of control points by knot spans, and a B-spline of
//! degree `p` has `|N^(k)| <= p^k / h^k` (`h` the smallest knot span), so the
//! error is at most `16 n_v p^k eps M / h^k`. No looser factor is allowed for.
//!
//! Where a test asserts bit-for-bit equality it says why.
//!
//! Written before the implementation; public API only. The names `loft_with_ends`,
//! `LoftEnds`, `EndDerivatives` and `LoftEnd` are the spec's, and provisional.

use crate::common;
use crate::ends_common;

use common::*;
use ends_common::*;
use fit::Parameterization;
use geometry::{Cylinder, Line2, Point2, Point3, Surface, Vector2, Vector3};
use nurbs::{AngleMap, NurbsCurve, NurbsSurface};
use rcad_construct::{DomainMap, EndDerivatives, Loft, LoftEnds, LoftOptions, loft};
use std::f64::consts::TAU;

// ---- fixtures ----

struct Fixture {
    name: String,
    sections: Vec<Vec<NurbsCurve>>,
    closed: bool,
    /// Orders prescribed at the first and the last end (0, 1 or 2).
    s: usize,
    e: usize,
    options: LoftOptions,
}

const FIRST_PHASE: f64 = 0.0;
const LAST_PHASE: f64 = 50.0;

fn end_of(
    section: &[NurbsCurve],
    closed: bool,
    orders: usize,
    scale: f64,
    phase: f64,
) -> Option<EndDerivatives> {
    if orders == 0 {
        return None;
    }
    Some(derivatives(
        tangent_vectors(section, closed, 1, scale, phase),
        (orders == 2).then(|| tangent_vectors(section, closed, 2, scale, phase + 0.5)),
    ))
}

impl Fixture {
    fn ends(&self, scale: f64) -> LoftEnds {
        loft_ends(
            end_of(&self.sections[0], self.closed, self.s, scale, FIRST_PHASE),
            end_of(
                self.sections.last().unwrap(),
                self.closed,
                self.e,
                scale,
                LAST_PHASE,
            ),
        )
    }

    fn run(&self) -> Loft {
        ends_loft(&self.sections, &self.ends(1.0), self.options, tolerance())
            .unwrap_or_else(|e| panic!("{}: {e:?}", self.name))
    }

    /// The degree the loft must have: `min(3, n + s + e - 1)` unless chosen.
    fn degree(&self) -> usize {
        self.options
            .degree
            .unwrap_or_else(|| 3.min(self.sections.len() + self.s + self.e - 1))
    }
}

fn fixture(
    name: String,
    sections: Vec<Vec<NurbsCurve>>,
    closed: bool,
    (s, e): (usize, usize),
) -> Fixture {
    Fixture {
        name,
        sections,
        closed,
        s,
        e,
        options: LoftOptions::default(),
    }
}

const COMBOS: [(usize, usize); 6] = [(1, 0), (0, 1), (1, 1), (2, 0), (2, 1), (2, 2)];

fn fixtures() -> Vec<Fixture> {
    let mut out = Vec::new();
    for n in 2..=5 {
        for &(s, e) in &COMBOS {
            out.push(fixture(
                format!("lines n={n} s={s} e={e}"),
                (0..n).map(line_section).collect(),
                false,
                (s, e),
            ));
            out.push(fixture(
                format!("mixed degrees and knots n={n} s={s} e={e}"),
                (0..n).map(mixed_section).collect(),
                false,
                (s, e),
            ));
            out.push(fixture(
                format!("rational circles n={n} s={s} e={e}"),
                (0..n).map(circle_section).collect(),
                true,
                (s, e),
            ));
        }
    }
    for n in 2..=4 {
        for (s, e) in [(1, 1), (2, 2)] {
            out.push(fixture(
                format!("two segments n={n} s={s} e={e}"),
                (0..n).map(bend_section).collect(),
                false,
                (s, e),
            ));
            out.push(fixture(
                format!("closed triangles n={n} s={s} e={e}"),
                (0..n).map(triangle_section).collect(),
                true,
                (s, e),
            ));
        }
    }
    let mut chosen = fixture(
        "mixed n=5 degree 5, s=2 e=2".into(),
        (0..5).map(mixed_section).collect(),
        false,
        (2, 2),
    );
    chosen.options.degree = Some(5);
    out.push(chosen);
    let mut quadratic = fixture(
        "lines n=4 degree 2, s=1 e=1".into(),
        (0..4).map(line_section).collect(),
        false,
        (1, 1),
    );
    quadratic.options.degree = Some(2);
    out.push(quadratic);
    out
}

fn size_of_sections(sections: &[Vec<NurbsCurve>]) -> f64 {
    let all: Vec<&NurbsCurve> = sections.iter().flatten().collect();
    size_of(&all)
}

// ---- the bound ----

/// `M`: the model's size or the longest given vector.
fn magnitude(f: &Fixture, scale: f64) -> f64 {
    let ends = f.ends(scale);
    let mut m = size_of_sections(&f.sections);
    for end in [ends.first, ends.last].into_iter().flatten() {
        for row in end.first.iter().chain(end.second.iter().flatten()) {
            for t in row {
                m = m.max(t.length());
            }
        }
    }
    m
}

/// For each prescribed end, order and segment: `S_v` and `S_vv` at 41 `u`
/// agree with the field.
#[track_caller]
fn assert_derivatives_are_given(f: &Fixture, l: &Loft, ends: &LoftEnds, m: f64) {
    let n = f.sections.len();
    for (k, v_at, end) in [(0, 0.0, &ends.first), (n - 1, 1.0, &ends.last)] {
        let Some(end) = end else { continue };
        let given = [Some(&end.first), end.second.as_ref()];
        for (index, vectors) in given.into_iter().enumerate() {
            let Some(vectors) = vectors else { continue };
            let order = index + 1;
            for (s, surface) in l.pieces()[0].surfaces.iter().enumerate() {
                let map = &l.pieces()[0].sections[k][s].map;
                let field = field_curve(&f.sections[k][s], &vectors[s]);
                let bound = derivative_bound(surface, m, order);
                let dom = surface.u_domain();
                for u in spaced(dom.start(), dom.end(), 40) {
                    let d = surface.derivatives(u, v_at, 2).unwrap();
                    let got = d.get(0, order).unwrap();
                    let want = field_at(&field, given_parameter(map, u));
                    let err = diff_length(got, want);
                    assert!(
                        err <= bound,
                        "{}: end {k}, order {order}, segment {s}, u = {u}: {got:?} vs {want:?}, \
                         error {err:e} over bound {bound:e}",
                        f.name
                    );
                }
            }
        }
    }
}

// ---- 1. the derivatives at the ends are the ones given ----

#[test]
fn the_derivatives_at_the_ends_are_the_field_of_the_given_vectors() {
    for f in fixtures() {
        let l = f.run();
        let m = magnitude(&f, 1.0);
        assert_derivatives_are_given(&f, &l, &f.ends(1.0), m);
    }
}

#[test]
fn the_v_degree_and_net_follow_the_degree_rule() {
    for f in fixtures() {
        let l = f.run();
        let n = f.sections.len();
        for surface in &l.pieces()[0].surfaces {
            assert_eq!(surface.v_degree(), f.degree(), "{}: degree", f.name);
            assert_eq!(
                n_v(surface),
                n + f.s + f.e,
                "{}: one control point per condition",
                f.name
            );
        }
        assert_eq!(l.pieces()[0].parameters.len(), n, "{}: parameters", f.name);
    }
}

// ---- 2. sections met, end rows copied ----

fn input_point(input: &NurbsCurve, map: &DomainMap, u: f64) -> Point3 {
    input.point_at(given_parameter(map, u)).unwrap()
}

#[test]
fn every_section_is_met_within_1e_12_of_the_size() {
    for f in fixtures() {
        let l = f.run();
        let size = size_of_sections(&f.sections);
        for (s, surface) in l.pieces()[0].surfaces.iter().enumerate() {
            let dom = surface.u_domain();
            for (k, t) in l.pieces()[0].parameters.iter().enumerate() {
                let cc = &l.pieces()[0].sections[k][s];
                for u in spaced(dom.start(), dom.end(), 32) {
                    let got = surface.point_at(u, *t).unwrap();
                    let want = input_point(&f.sections[k][s], &cc.map, u);
                    let gap = (got - want).length();
                    assert!(
                        gap <= 1e-12 * size + cc.bound,
                        "{}: segment {s}, section {k}, u = {u}: gap {gap:e} (size {size})",
                        f.name
                    );
                }
            }
        }
    }
}

#[test]
fn the_first_and_last_rows_are_the_end_sections_copied_bit_for_bit() {
    for f in fixtures() {
        let l = f.run();
        let n = f.sections.len();
        for (s, surface) in l.pieces()[0].surfaces.iter().enumerate() {
            let nv = n_v(surface);
            for (k, j) in [(0, 0), (n - 1, nv - 1)] {
                let curve = &l.pieces()[0].sections[k][s].curve;
                for (i, q) in curve.control_points().iter().enumerate() {
                    let at = surface.control_points()[i * nv + j];
                    assert_eq!(
                        [at.x.to_bits(), at.y.to_bits(), at.z.to_bits()],
                        [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()],
                        "{}: section {k}, segment {s}, point {i}",
                        f.name
                    );
                    assert_eq!(
                        surface.weights()[i * nv + j].to_bits(),
                        curve.weights()[i].to_bits(),
                        "{}: section {k}, segment {s}, weight {i}",
                        f.name
                    );
                }
            }
        }
    }
}

// ---- 3. closed form: a translated circle is a cylinder ----

/// Equal spacing `L / (m - 1)` along the axis, `T = L * axis` at both ends and
/// `T2 = 0`: `z(v) = L v` and the radius is constant. The radius is exactly the
/// section's, and the points are sums of a few terms of size `r` and `L`: the
/// bound is `256 eps` times the larger, which is `4 * 64 eps * size`.
#[test]
fn a_circle_translated_along_its_axis_gives_a_cylinder() {
    let (r, length) = (1.5, 3.0);
    for m in [3usize, 4] {
        let sections: Vec<Vec<NurbsCurve>> = (0..m)
            .map(|k| {
                vec![circle_curve(
                    unit_frame_at(length * k as f64 / (m - 1) as f64),
                    r,
                    range(0.0, TAU),
                )]
            })
            .collect();
        let axis = Vector3::new(0.0, 0.0, length);
        let count = sections[0][0].control_points().len();
        let end = derivatives(
            vec![vec![axis; count]],
            Some(vec![vec![Vector3::ZERO; count]]),
        );
        let ends = loft_ends(Some(end.clone()), Some(end));
        let l = ends_loft(&sections, &ends, LoftOptions::default(), tolerance()).unwrap();
        let surface = &l.pieces()[0].surfaces[0];
        let dom = surface.u_domain();
        let bound = 256.0 * EPS * r.max(length);
        for u in spaced(dom.start(), dom.end(), 48) {
            for t in spaced(0.0, 1.0, 16) {
                let q = surface.point_at(u, t).unwrap();
                let radius = q.x.hypot(q.y);
                assert!(
                    (radius - r).abs() <= bound,
                    "m = {m}, u = {u}, v = {t}: radius {radius}"
                );
                assert!(
                    (q.z - length * t).abs() <= bound,
                    "m = {m}, u = {u}, v = {t}: height {}",
                    q.z
                );
            }
        }
    }
}

// ---- 4. beside a sphere and a cylinder ----

/// Section 0 at latitude `phi0`, section 1 at `phi1` (not on the `LAMBDA`
/// parameterization, so that a loft without `second` bends away from the
/// sphere).
fn sphere_loft(phi0: f64, phi1: f64, second: bool) -> (NurbsSurface, Sphere) {
    let eq = equator();
    let (s0, s1) = (at_latitude(&eq, phi0), at_latitude(&eq, phi1));
    let (t1, t2) = sphere_vectors(&eq, phi0);
    let ends = loft_ends(Some(derivatives(vec![t1], second.then(|| vec![t2]))), None);
    let l = ends_loft(
        &[vec![s0], vec![s1]],
        &ends,
        LoftOptions::default(),
        tolerance(),
    )
    .unwrap();
    let sphere = Sphere::new(eq, p(0.0, 0.0, 0.0), R, range(phi0 - 1.0, phi0));
    (
        l.pieces()[0].surfaces.clone().into_iter().next().unwrap(),
        sphere,
    )
}

fn measure_sphere(phi0: f64, phi1: f64, second: bool) -> Measured {
    let (surface, sphere) = sphere_loft(phi0, phi1, second);
    let dom = sphere.u_domain();
    let path = Line2::new(Point2::new(dom.start(), phi0), Vector2::new(1.0, 0.0), dom).unwrap();
    measure(&surface, &sphere, &path, R)
}

#[test]
fn a_loft_with_tangent_and_curvature_leaves_the_equator_as_the_sphere_does() {
    let (surface, _) = sphere_loft(0.0, 1.0, true);
    let found = measure_sphere(0.0, 1.0, true);
    assert!(found.gap <= 1e-12 * R, "gap {:e}", found.gap);
    assert!(
        found.angle <= angle_bound(&surface),
        "angle {:e}",
        found.angle
    );
    assert!(
        found.curvature <= curvature_bound(&surface),
        "curvature mismatch {:e} (bound {:e})",
        found.curvature,
        curvature_bound(&surface)
    );
}

#[test]
fn a_loft_with_tangent_and_curvature_leaves_another_latitude_as_the_sphere_does() {
    for phi0 in [0.6, -0.4] {
        let (surface, _) = sphere_loft(phi0, phi0 + 0.9, true);
        let found = measure_sphere(phi0, phi0 + 0.9, true);
        assert!(found.gap <= 1e-12 * R, "phi0 {phi0}: gap {:e}", found.gap);
        assert!(
            found.angle <= angle_bound(&surface),
            "phi0 {phi0}: {:e}",
            found.angle
        );
        assert!(
            found.curvature <= curvature_bound(&surface),
            "phi0 {phi0}: curvature mismatch {:e}",
            found.curvature
        );
    }
}

/// The same tangent without `second`: still G1, but the curvature mismatch is
/// clearly nonzero, so the measure sees the difference. The quadratic through
/// the section at latitude 1.0 with `lambda = 0.5` has normal curvature about
/// 3.7/R against the sphere's 1/R: over half of 1/R is a safe floor.
#[test]
fn without_second_the_curvature_mismatch_is_clearly_nonzero() {
    let (surface, _) = sphere_loft(0.0, 1.0, false);
    let found = measure_sphere(0.0, 1.0, false);
    assert!(found.gap <= 1e-12 * R, "gap {:e}", found.gap);
    assert!(
        found.angle <= angle_bound(&surface),
        "angle {:e}",
        found.angle
    );
    assert!(
        found.curvature > 0.5 / R,
        "curvature mismatch {:e} is not clearly nonzero",
        found.curvature
    );
}

/// Section 0 is the cylinder's circle; section 1 is a wider circle one unit
/// up, so the loft flares away from the cylinder; `T1 = L axis`, `T2 = 0`.
fn cylinder_loft(second: bool) -> (NurbsSurface, Cylinder, AnglePath) {
    let circle0 = circle(unit_frame_at(0.0), R, range(0.0, TAU));
    let s0 = NurbsCurve::from_circle(&circle0).unwrap();
    let s1 = circle_curve(unit_frame_at(1.0), 1.5 * R, range(0.0, TAU));
    let count = s0.control_points().len();
    let ends = loft_ends(
        Some(derivatives(
            vec![vec![v(0.0, 0.0, 2.0); count]],
            second.then(|| vec![vec![Vector3::ZERO; count]]),
        )),
        None,
    );
    let l = ends_loft(
        &[vec![s0.clone()], vec![s1]],
        &ends,
        LoftOptions::default(),
        tolerance(),
    )
    .unwrap();
    let cylinder = Cylinder::new(
        unit_frame_at(0.0),
        R,
        range(0.0, TAU),
        range(-1.0, 0.0),
        tolerance(),
    )
    .unwrap();
    let path = AnglePath::new(s0, AngleMap::from_circle(&circle0), R, 0.0);
    (
        l.pieces()[0].surfaces.clone().into_iter().next().unwrap(),
        cylinder,
        path,
    )
}

#[test]
fn a_loft_with_tangent_and_zero_curvature_leaves_a_cylinder_as_it_does() {
    let (surface, cylinder, path) = cylinder_loft(true);
    let found = measure(&surface, &cylinder, &path, R);
    assert!(found.gap <= 1e-12 * R, "gap {:e}", found.gap);
    assert!(found.angle <= 4.0 * derivative_bound(&surface, 2.0 * R, 1) / 2.0);
    assert!(
        found.curvature <= 4.0 * derivative_bound(&surface, 2.0 * R, 2) / 4.0,
        "curvature mismatch {:e}",
        found.curvature
    );
}

/// Without `second` the loft flares: its normal curvature across is of the
/// order of `|S_vv| / |S_v|^2 = (1.5R - R)*2 / 4 = R/4 = 0.5` against the
/// cylinder's 0; a quarter is a safe floor.
#[test]
fn without_second_the_curvature_mismatch_beside_a_cylinder_is_clearly_nonzero() {
    let (surface, cylinder, path) = cylinder_loft(false);
    let found = measure(&surface, &cylinder, &path, R);
    assert!(found.gap <= 1e-12 * R, "gap {:e}", found.gap);
    assert!(
        found.curvature > 0.25,
        "curvature mismatch {:e} is not clearly nonzero",
        found.curvature
    );
}

// ---- 5. properties ----

/// Sections reversed, the two ends swapped, first derivatives negated and second
/// ones kept: the same surface read backwards, `S(u, 1 - v)`.
#[test]
fn reversing_the_sections_and_negating_the_tangents_gives_the_surface_backwards() {
    let sets: Vec<Fixture> = vec![
        fixture(
            "mixed n=3".into(),
            (0..3).map(mixed_section).collect(),
            false,
            (2, 2),
        ),
        fixture(
            "circles n=4".into(),
            (0..4).map(circle_section).collect(),
            true,
            (2, 1),
        ),
        fixture(
            "lines n=5".into(),
            (0..5).map(line_section).collect(),
            false,
            (1, 1),
        ),
    ];
    for f in sets {
        let ends = f.ends(1.0);
        let flip = |e: &Option<EndDerivatives>| {
            e.as_ref().map(|e| {
                derivatives(
                    e.first
                        .iter()
                        .map(|row| row.iter().map(|t| neg(*t)).collect())
                        .collect(),
                    e.second.clone(),
                )
            })
        };
        let reversed_ends = loft_ends(flip(&ends.last), flip(&ends.first));
        let reversed: Vec<Vec<NurbsCurve>> = f.sections.iter().rev().cloned().collect();
        let a = f.run();
        let b = ends_loft(&reversed, &reversed_ends, f.options, tolerance()).unwrap();
        let size = size_of_sections(&f.sections);
        let m = magnitude(&f, 1.0);
        for (sa, sb) in a.pieces()[0].surfaces.iter().zip(&b.pieces()[0].surfaces) {
            let dom = sa.u_domain();
            for u in spaced(dom.start(), dom.end(), 12) {
                for t in spaced(0.0, 1.0, 12) {
                    let pa = sa.point_at(u, t).unwrap();
                    let pb = sb.point_at(u, 1.0 - t).unwrap();
                    assert!(
                        (pa - pb).length() <= 1e-12 * size,
                        "{}: u = {u}, v = {t}: {pa:?} vs {pb:?}",
                        f.name
                    );
                }
                for (t, order) in [(0.0, 1), (0.0, 2), (1.0, 1), (1.0, 2)] {
                    let da = sa.derivatives(u, t, 2).unwrap().get(0, order).unwrap();
                    let db = sb
                        .derivatives(u, 1.0 - t, 2)
                        .unwrap()
                        .get(0, order)
                        .unwrap();
                    // d/dv flips sign for odd orders.
                    let db = if order == 1 { neg(db) } else { db };
                    let bound = 2.0 * derivative_bound(sa, m, order);
                    assert!(
                        diff_length(da, db) <= bound,
                        "{}: order {order} at v = {t}, u = {u}",
                        f.name
                    );
                }
            }
        }
    }
}

fn scale_sections(sections: &[Vec<NurbsCurve>], f: f64) -> Vec<Vec<NurbsCurve>> {
    sections
        .iter()
        .map(|s| s.iter().map(|c| scaled(c, f)).collect())
        .collect()
}

/// Scaling by 4 (a power of two, and a square so that the centripetal square
/// roots scale exactly) scales every operation exactly: sections, `T`, `T2`,
/// and the tolerance. Knots, weights and parameters are the same bits, and every
/// control point is 4 times as large.
#[test]
fn scaling_by_a_power_of_two_scales_the_surfaces_bit_for_bit() {
    let sets = vec![
        fixture(
            "circles n=3".into(),
            (0..3).map(circle_section).collect(),
            true,
            (2, 1),
        ),
        fixture(
            "mixed n=3".into(),
            (0..3).map(mixed_section).collect(),
            false,
            (2, 2),
        ),
        fixture(
            "triangles n=3".into(),
            (0..3).map(triangle_section).collect(),
            true,
            (1, 2),
        ),
    ];
    for f in sets {
        let reference = f.run();
        for factor in [4.0, 0.25] {
            let t = tolerance();
            let scaled_tolerance =
                numeric::Tolerance::new(t.linear() * factor, t.angular()).unwrap();
            let l = ends_loft(
                &scale_sections(&f.sections, factor),
                &f.ends(factor),
                f.options,
                scaled_tolerance,
            )
            .unwrap();
            assert_bits_eq(
                &l.pieces()[0].parameters,
                &reference.pieces()[0].parameters,
                &f.name,
            );
            for (a, b) in l.pieces()[0]
                .surfaces
                .iter()
                .zip(&reference.pieces()[0].surfaces)
            {
                assert_bits_eq(a.u_knots().as_slice(), b.u_knots().as_slice(), &f.name);
                assert_bits_eq(a.v_knots().as_slice(), b.v_knots().as_slice(), &f.name);
                assert_bits_eq(a.weights(), b.weights(), &f.name);
                let want: Vec<f64> = b
                    .control_points()
                    .iter()
                    .flat_map(|q| [q.x * factor, q.y * factor, q.z * factor])
                    .collect();
                let got: Vec<f64> = a
                    .control_points()
                    .iter()
                    .flat_map(|q| [q.x, q.y, q.z])
                    .collect();
                assert_bits_eq(&got, &want, &f.name);
            }
        }
    }
}

/// Translating every section by a dyadic offset moves the surface and leaves
/// its derivatives where they were, to the rounding of the larger size.
#[test]
fn translating_all_sections_leaves_the_derivatives_unchanged() {
    let sets = vec![
        fixture(
            "mixed n=4".into(),
            (0..4).map(mixed_section).collect(),
            false,
            (2, 2),
        ),
        fixture(
            "circles n=3".into(),
            (0..3).map(circle_section).collect(),
            true,
            (1, 2),
        ),
    ];
    let (dx, dy, dz) = (3.0, -2.0, 1.5);
    for f in sets {
        let a = f.run();
        let moved_sections: Vec<Vec<NurbsCurve>> = f
            .sections
            .iter()
            .map(|s| s.iter().map(|c| moved(c, dx, dy, dz)).collect())
            .collect();
        let b = ends_loft(&moved_sections, &f.ends(1.0), f.options, tolerance()).unwrap();
        let m =
            magnitude(&f, 1.0).max(dx.abs() + dy.abs() + dz.abs()) + size_of_sections(&f.sections);
        for (sa, sb) in a.pieces()[0].surfaces.iter().zip(&b.pieces()[0].surfaces) {
            let dom = sa.u_domain();
            for u in spaced(dom.start(), dom.end(), 12) {
                for t in [0.0, 1.0] {
                    let da = sa.derivatives(u, t, 2).unwrap();
                    let db = sb.derivatives(u, t, 2).unwrap();
                    for order in [1, 2] {
                        let err = diff_length(da.get(0, order).unwrap(), db.get(0, order).unwrap());
                        let bound = 2.0 * derivative_bound(sa, m, order);
                        assert!(err <= bound, "{}: order {order}, u = {u}, v = {t}", f.name);
                    }
                    let shift = db.point() - da.point();
                    assert!(
                        (shift - v(dx, dy, dz)).length() <= 1e-12 * m,
                        "{}: position shift",
                        f.name
                    );
                }
            }
        }
    }
}

/// A tangent at one end only works, and the other end is free: the net has
/// one more control point across `v`, sections are met, and the given end's
/// derivatives are the field.
#[test]
fn a_tangent_at_one_end_only_works_and_leaves_the_other_end_free() {
    for (s, e) in [(1, 0), (0, 1), (2, 0), (0, 2)] {
        let f = fixture(
            format!("mixed n=3 s={s} e={e}"),
            (0..3).map(mixed_section).collect(),
            false,
            (s, e),
        );
        let l = f.run();
        for surface in &l.pieces()[0].surfaces {
            assert_eq!(n_v(surface), 3 + s + e);
        }
        let m = magnitude(&f, 1.0);
        assert_derivatives_are_given(&f, &l, &f.ends(1.0), m);
        let size = size_of_sections(&f.sections);
        for (seg, surface) in l.pieces()[0].surfaces.iter().enumerate() {
            let dom = surface.u_domain();
            for (k, t) in l.pieces()[0].parameters.iter().enumerate() {
                for u in spaced(dom.start(), dom.end(), 8) {
                    let got = surface.point_at(u, *t).unwrap();
                    let want =
                        input_point(&f.sections[k][seg], &l.pieces()[0].sections[k][seg].map, u);
                    assert!(
                        (got - want).length()
                            <= 1e-12 * size + l.pieces()[0].sections[k][seg].bound,
                        "{}: section {k}",
                        f.name
                    );
                }
            }
        }
    }
}

// ---- 6. LoftEnds::default() is `loft` ----

fn assert_same_surface(a: &NurbsSurface, b: &NurbsSurface, what: &str) {
    assert_eq!(a.u_degree(), b.u_degree(), "{what}: u degree");
    assert_eq!(a.v_degree(), b.v_degree(), "{what}: v degree");
    assert_bits_eq(a.u_knots().as_slice(), b.u_knots().as_slice(), what);
    assert_bits_eq(a.v_knots().as_slice(), b.v_knots().as_slice(), what);
    assert_bits_eq(a.weights(), b.weights(), what);
    let coords = |s: &NurbsSurface| -> Vec<f64> {
        s.control_points()
            .iter()
            .flat_map(|q| [q.x, q.y, q.z])
            .collect()
    };
    assert_bits_eq(&coords(a), &coords(b), what);
}

/// `ends_loft(&LoftEnds::default(), ..)` and `loft(..)` run the same
/// operations on the same values: equal bit for bit, in every field.
#[test]
fn no_ends_is_bit_identical_to_loft() {
    let mut cases: Vec<(String, Vec<Vec<NurbsCurve>>, LoftOptions)> = Vec::new();
    for n in 2..=5 {
        let default = LoftOptions::default();
        cases.push((
            format!("lines {n}"),
            (0..n).map(line_section).collect(),
            default,
        ));
        cases.push((
            format!("mixed {n}"),
            (0..n).map(mixed_section).collect(),
            default,
        ));
        cases.push((
            format!("circles {n}"),
            (0..n).map(circle_section).collect(),
            default,
        ));
        cases.push((
            format!("bends {n}"),
            (0..n).map(bend_section).collect(),
            default,
        ));
        cases.push((
            format!("triangles {n}"),
            (0..n).map(triangle_section).collect(),
            default,
        ));
    }
    for parameterization in [Parameterization::UNIFORM, Parameterization::CHORD_LENGTH] {
        cases.push((
            format!("mixed 4, {parameterization:?}"),
            (0..4).map(mixed_section).collect(),
            LoftOptions::default()
                .with_degree(2)
                .with_parameterization(parameterization),
        ));
    }
    for (name, sections, options) in cases {
        let a = loft(&sections, options, tolerance()).unwrap();
        let b = ends_loft(&sections, &LoftEnds::default(), options, tolerance()).unwrap();
        assert_bits_eq(&a.pieces()[0].parameters, &b.pieces()[0].parameters, &name);
        assert_eq!(
            a.pieces()[0].surfaces.len(),
            b.pieces()[0].surfaces.len(),
            "{name}"
        );
        for (x, y) in a.pieces()[0].surfaces.iter().zip(&b.pieces()[0].surfaces) {
            assert_same_surface(x, y, &name);
        }
        for (ra, rb) in a.pieces()[0].sections.iter().zip(&b.pieces()[0].sections) {
            for (x, y) in ra.iter().zip(rb) {
                assert_same_net(&x.curve, &y.curve, &name);
                assert!(
                    x.map.from == y.map.from && x.map.to == y.map.to,
                    "{name}: map"
                );
                assert_eq!(x.bound.to_bits(), y.bound.to_bits(), "{name}");
            }
        }
    }
}

// ---- 7. segments share their boundary column ----

fn column(surface: &NurbsSurface, i: usize) -> (Vec<[u64; 3]>, Vec<u64>) {
    let nv = n_v(surface);
    let range = i * nv..(i + 1) * nv;
    (
        surface.control_points()[range.clone()]
            .iter()
            .map(|q| [q.x.to_bits(), q.y.to_bits(), q.z.to_bits()])
            .collect(),
        surface.weights()[range]
            .iter()
            .map(|w| w.to_bits())
            .collect(),
    )
}

fn first_column(surface: &NurbsSurface) -> (Vec<[u64; 3]>, Vec<u64>) {
    column(surface, 0)
}

fn last_column(surface: &NurbsSurface) -> (Vec<[u64; 3]>, Vec<u64>) {
    column(surface, surface.u_knots().control_point_count() - 1)
}

/// Joint vectors that differ by `0.4` of the linear tolerance (and the seam by
/// `0.3`): under it, so accepted; the second segment's first column is then the
/// first segment's last, bit for bit.
#[test]
fn neighbouring_segments_share_their_boundary_column_with_vectors_under_the_tolerance() {
    let lin = tolerance().linear();
    for (name, closed, section_of) in [
        (
            "two segments",
            false,
            bend_section as fn(usize) -> Vec<NurbsCurve>,
        ),
        (
            "closed triangle",
            true,
            triangle_section as fn(usize) -> Vec<NurbsCurve>,
        ),
    ] {
        let sections: Vec<Vec<NurbsCurve>> = (0..3).map(section_of).collect();
        let nseg = sections[0].len();
        let perturb = |mut rows: Vec<Vec<Vector3>>| {
            // Segment j + 1 starts 0.4 lin (along x) from where segment j ends.
            for row in rows.iter_mut().take(nseg).skip(1) {
                row[0] = row[0] + v(0.4 * lin, 0.0, 0.0);
            }
            if closed {
                let last = rows[nseg - 1].len() - 1;
                rows[nseg - 1][last] = rows[nseg - 1][last] + v(0.0, 0.3 * lin, 0.0);
            }
            rows
        };
        let make = |section: &[NurbsCurve], phase: f64| {
            derivatives(
                perturb(tangent_vectors(section, closed, 1, 1.0, phase)),
                Some(perturb(tangent_vectors(
                    section,
                    closed,
                    2,
                    1.0,
                    phase + 0.5,
                ))),
            )
        };
        let ends = loft_ends(
            Some(make(&sections[0], FIRST_PHASE)),
            Some(make(&sections[2], LAST_PHASE)),
        );
        let l = ends_loft(&sections, &ends, LoftOptions::default(), tolerance())
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(l.pieces()[0].surfaces.len(), nseg);
        for j in 0..nseg - 1 {
            assert_eq!(
                last_column(&l.pieces()[0].surfaces[j]),
                first_column(&l.pieces()[0].surfaces[j + 1]),
                "{name}: joint {j}"
            );
        }
        if closed {
            assert_eq!(
                last_column(&l.pieces()[0].surfaces[nseg - 1]),
                first_column(&l.pieces()[0].surfaces[0]),
                "{name}: seam"
            );
        }
        // So the end derivatives agree bit for bit across the joint.
        for j in 0..nseg - 1 {
            let (a, b) = (&l.pieces()[0].surfaces[j], &l.pieces()[0].surfaces[j + 1]);
            for (t, order) in [(0.0, 1), (0.0, 2), (1.0, 1), (1.0, 2)] {
                let da = a.derivatives(a.u_domain().end(), t, 2).unwrap();
                let db = b.derivatives(b.u_domain().start(), t, 2).unwrap();
                let (x, y) = (da.get(0, order).unwrap(), db.get(0, order).unwrap());
                assert_eq!(
                    [x.x.to_bits(), x.y.to_bits(), x.z.to_bits()],
                    [y.x.to_bits(), y.y.to_bits(), y.z.to_bits()],
                    "{name}: joint {j}, v = {t}, order {order}"
                );
            }
        }
    }
}
