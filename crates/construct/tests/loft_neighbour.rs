//! P4-15 part b: `end_derivatives_from_surface`, the end derivatives of a loft
//! taken from the surface it continues, at either end.
//!
//! Oracles:
//!
//! - Beside a sphere, a cylinder and a plane the helper returns the vectors
//!   known in closed form (`ends_common::sphere_vectors`, `L * axis`, `a e_u +
//!   b e_v`): there `W * D` lies in the section's space, so the square solve
//!   at the Greville sites is exact up to rounding. `HELPER_BOUND` is
//!   `4e-12 R`: the collocation matrix of a 9-point quadratic basis has a
//!   condition number below 30, each row carries at most `8 eps` relative to
//!   `|D| <= sqrt(2) lambda R`, and `T = c / w` costs `sqrt(2)` more; that is
//!   `1.4e-13 R` at `lambda = 1/2`, and the bound allows about 30 times it
//!   because the growth of the banded elimination was not measured.
//! - Linearity in `across`: a power of two scales the vectors bit for bit.
//! - A loft built from the vectors leaves the neighbour with the same points,
//!   the same normals (`tangent_mismatch`, P4-6) and the same normal curvature
//!   (`curvature_mismatch`, task 29), which share no code with the helper.
//! - On a general NURBS neighbour the mismatches are measured and printed
//!   (`--nocapture`), not asserted to a design bound: the numbers go to the
//!   owner (docs/enhancements.md).
//!
//! Written before the implementation; public API only; names provisional.

use crate::common;
use crate::ends_common;

use common::*;
use ends_common::*;
use geometry::{
    BoundarySide, Curve2, Cylinder, Line2, NormalScale, ParameterRange, PathSide, Plane, Point2,
    Surface, Vector2, Vector3, curvature_mismatch, tangent_mismatch,
};
use nurbs::{AngleMap, KnotVector, NurbsCurve, NurbsSurface};
use rcad_construct::{
    EndDerivatives, EndSurfaceOptions, LoftEnd, LoftOptions, end_derivatives_from_surface,
    loft_with_ends,
};
use std::f64::consts::TAU;

const HELPER_BOUND: f64 = 4e-12 * R;
const SIZE: f64 = 4.0;
const SAMPLES: usize = 16;
const ENDS: [LoftEnd; 2] = [LoftEnd::First, LoftEnd::Last];

#[track_caller]
fn assert_rows(got: &[Vec<Vector3>], want: &[Vector3], bound: f64, what: &str) {
    assert_eq!(got.len(), 1, "{what}: one segment");
    assert_eq!(got[0].len(), want.len(), "{what}: one vector per point");
    for (i, (g, w)) in got[0].iter().zip(want).enumerate() {
        assert!(
            diff_length(*g, *w) <= bound,
            "{what}: vector {i}: {g:?} vs {w:?}"
        );
    }
}

fn same_bits(a: Vector3, b: Vector3) -> bool {
    [a.x, a.y, a.z]
        .iter()
        .zip([b.x, b.y, b.z])
        .all(|(x, y)| x.to_bits() == y.to_bits())
}

/// The `v` domain of a sphere that meets a section at latitude `phi0` at
/// `end`, the loft going up in `v`: the neighbour is below at `First`, above at
/// `Last`.
fn neighbour_range(end: LoftEnd, phi0: f64) -> ParameterRange {
    match end {
        LoftEnd::First => range(phi0 - 1.0, phi0),
        LoftEnd::Last => range(phi0, phi0 + 1.0),
        _ => unreachable!(),
    }
}

fn latitude_path(eq: &NurbsCurve, phi0: f64) -> Line2 {
    let dom = eq.domain();
    Line2::new(Point2::new(dom.start(), phi0), Vector2::new(1.0, 0.0), dom).unwrap()
}

fn sphere_helper(end: LoftEnd, phi0: f64, across_v: f64, curvature: bool) -> EndDerivatives {
    let eq = equator();
    let sphere = Sphere::new(eq.clone(), p(0.0, 0.0, 0.0), R, neighbour_range(end, phi0));
    let path = latitude_path(&eq, phi0);
    end_derivatives_from_surface(
        end,
        &[at_latitude(&eq, phi0)],
        &sphere,
        &[&path as &dyn Curve2],
        Vector2::new(0.0, across_v),
        with_curvature(curvature),
        tolerance(),
    )
    .unwrap()
}

// ---- the sphere ----

#[test]
fn beside_a_sphere_the_helper_gives_the_exact_vectors_at_both_ends() {
    let eq = equator();
    for end in ENDS {
        for phi0 in [0.0, 0.3, -0.7, 1.2] {
            let got = sphere_helper(end, phi0, LAMBDA, true);
            let (t1, t2) = sphere_vectors(&eq, phi0);
            let what = format!("{end:?} at {phi0}");
            assert_rows(&got.first, &t1, HELPER_BOUND, &format!("T1 {what}"));
            assert_rows(
                &got.second.expect("second asked for"),
                &t2,
                HELPER_BOUND,
                &format!("T2 {what}"),
            );
        }
    }
}

#[test]
fn at_the_equator_the_vectors_are_lambda_r_z_and_minus_lambda_squared_p() {
    let eq = equator();
    for end in ENDS {
        let got = sphere_helper(end, 0.0, LAMBDA, true);
        for t in &got.first[0] {
            assert_vector(*t, [0.0, 0.0, LAMBDA * R], HELPER_BOUND, "lambda R z");
        }
        for (t, q) in got.second.unwrap()[0].iter().zip(eq.control_points()) {
            let want = [-LAMBDA * LAMBDA * q.x, -LAMBDA * LAMBDA * q.y, 0.0];
            assert_vector(*t, want, HELPER_BOUND, "-lambda^2 P");
        }
    }
}

#[test]
fn without_curvature_there_is_no_second_derivative_and_the_same_tangent() {
    for end in ENDS {
        let without = sphere_helper(end, 0.3, LAMBDA, false);
        assert!(without.second.is_none());
        let with = sphere_helper(end, 0.3, LAMBDA, true);
        assert_rows(&with.first, &without.first[0], 2.0 * HELPER_BOUND, "T1");
    }
}

#[test]
fn across_scaled_by_a_power_of_two_scales_t1_by_k_and_t2_by_k_squared_bit_for_bit() {
    for end in ENDS {
        let base = sphere_helper(end, 0.3, LAMBDA, true);
        for k in [2.0, 0.5, 4.0, 0.125, 1024.0] {
            let got = sphere_helper(end, 0.3, k * LAMBDA, true);
            for (g, w) in got.first[0].iter().zip(&base.first[0]) {
                assert!(same_bits(*g, *w * k), "{end:?} k {k}: T1");
            }
            for (g, w) in got.second.as_ref().unwrap()[0]
                .iter()
                .zip(&base.second.as_ref().unwrap()[0])
            {
                assert!(same_bits(*g, *w * (k * k)), "{end:?} k {k}: T2");
            }
        }
    }
}

#[test]
fn the_vectors_scale_with_the_radius_over_six_orders_of_magnitude() {
    for r in [1e-3, 1.0, 1e3] {
        let eq = circle_curve(unit_frame_at(0.0), r, range(0.0, TAU));
        for end in ENDS {
            let phi0 = 0.3_f64;
            let sphere = Sphere::new(eq.clone(), p(0.0, 0.0, 0.0), r, neighbour_range(end, phi0));
            let path = latitude_path(&eq, phi0);
            let section = spline_curve(
                eq.degree(),
                eq.knots().as_slice().to_vec(),
                eq.control_points()
                    .iter()
                    .map(|q| p(q.x * phi0.cos(), q.y * phi0.cos(), r * phi0.sin()))
                    .collect(),
                eq.weights().to_vec(),
            );
            let got = end_derivatives_from_surface(
                end,
                &[section],
                &sphere,
                &[&path as &dyn Curve2],
                Vector2::new(0.0, LAMBDA),
                with_curvature(true),
                tolerance(),
            )
            .unwrap();
            let (sn, cs) = phi0.sin_cos();
            let t1: Vec<Vector3> = eq
                .control_points()
                .iter()
                .map(|q| v(-sn * q.x, -sn * q.y, r * cs) * LAMBDA)
                .collect();
            assert_rows(&got.first, &t1, 4e-12 * r, &format!("r {r:e} {end:?}"));
        }
    }
}

#[test]
fn the_negated_across_with_the_neighbour_on_the_other_side_negates_t1_and_keeps_t2() {
    let eq = equator();
    for end in ENDS {
        // Going down: the neighbour lies above the section at `First`, below at `Last`.
        let flipped = match end {
            LoftEnd::First => range(0.3, 1.3),
            LoftEnd::Last => range(-0.7, 0.3),
            _ => unreachable!(),
        };
        let sphere = Sphere::new(eq.clone(), p(0.0, 0.0, 0.0), R, flipped);
        let path = latitude_path(&eq, 0.3);
        let down = end_derivatives_from_surface(
            end,
            &[at_latitude(&eq, 0.3)],
            &sphere,
            &[&path as &dyn Curve2],
            Vector2::new(0.0, -LAMBDA),
            with_curvature(true),
            tolerance(),
        )
        .unwrap();
        let up = sphere_helper(end, 0.3, LAMBDA, true);
        for (a, b) in up.first[0].iter().zip(&down.first[0]) {
            assert!(a.x == -b.x && a.y == -b.y && a.z == -b.z, "{end:?}: T1");
        }
        for (a, b) in up.second.as_ref().unwrap()[0]
            .iter()
            .zip(&down.second.as_ref().unwrap()[0])
        {
            assert!(a.x == b.x && a.y == b.y && a.z == b.z, "{end:?}: T2");
        }
    }
}

// ---- the cylinder and the plane ----

fn cylinder_beside(end: LoftEnd) -> (Cylinder, AnglePath, NurbsCurve) {
    let circle0 = circle(unit_frame_at(0.0), R, range(0.0, TAU));
    let s0 = NurbsCurve::from_circle(&circle0).unwrap();
    let v_domain = match end {
        LoftEnd::First => range(-1.0, 0.0),
        _ => range(0.0, 1.0),
    };
    let cylinder = Cylinder::new(
        unit_frame_at(0.0),
        R,
        range(0.0, TAU),
        v_domain,
        tolerance(),
    )
    .unwrap();
    let path = AnglePath::new(s0.clone(), AngleMap::from_circle(&circle0), R, 0.0);
    (cylinder, path, s0)
}

fn cylinder_helper(end: LoftEnd, length: f64) -> (EndDerivatives, NurbsCurve) {
    let (cylinder, path, s0) = cylinder_beside(end);
    let got = end_derivatives_from_surface(
        end,
        std::slice::from_ref(&s0),
        &cylinder,
        &[&path as &dyn Curve2],
        Vector2::new(0.0, length),
        with_curvature(true),
        tolerance(),
    )
    .unwrap();
    (got, s0)
}

#[test]
fn beside_a_cylinder_the_vectors_are_the_axis_times_l_and_zero() {
    for end in ENDS {
        for length in [2.0, 0.5, 8.0] {
            let (got, s0) = cylinder_helper(end, length);
            let count = s0.control_points().len();
            assert_rows(
                &got.first,
                &vec![v(0.0, 0.0, length); count],
                4e-12 * length,
                &format!("{end:?}: T1 = L axis"),
            );
            assert_rows(
                &got.second.unwrap(),
                &vec![Vector3::ZERO; count],
                4e-12 * length * length,
                &format!("{end:?}: T2 = 0"),
            );
        }
    }
}

/// Segments of a polyline in the plane `z = 0` (`u = x`, `v = y`), each `((x0,
/// y0), (x1, y1), a, b)` with parameters `[a, b]`, as curves and as paths on
/// the plane. All values are dyadic, so the paths meet the curves exactly.
/// `((x0, y0), (x1, y1), a, b)`.
type Piece = ((f64, f64), (f64, f64), f64, f64);

fn plane_pieces(spec: &[Piece]) -> (Plane, Vec<NurbsCurve>, Vec<Line2>) {
    let plane = Plane::new(
        unit_frame_at(0.0),
        range(-1.0, 4.0),
        range(-1.0, 3.0),
        tolerance(),
    )
    .unwrap();
    let mut section = Vec::new();
    let mut paths = Vec::new();
    for &((x0, y0), (x1, y1), a, b) in spec {
        section.push(line_curve(p(x0, y0, 0.0), p(x1, y1, 0.0), a, b));
        let vel = Vector2::new((x1 - x0) / (b - a), (y1 - y0) / (b - a));
        let origin = Point2::new(x0 - a * vel.u, y0 - a * vel.v);
        paths.push(Line2::new(origin, vel, range(a, b)).unwrap());
    }
    (plane, section, paths)
}

#[test]
fn a_slanted_across_on_a_plane_gives_constant_vectors_and_a_loft_accepts_them() {
    let (plane, section, paths) = plane_pieces(&[
        ((0.0, 0.0), (1.0, 0.5), 0.0, 1.0),
        ((1.0, 0.5), (2.0, 1.5), 3.0, 5.0),
        ((2.0, 1.5), (3.0, 2.5), 5.0, 9.0),
    ]);
    let paths: Vec<&dyn Curve2> = paths.iter().map(|q| q as &dyn Curve2).collect();
    for end in ENDS {
        let got = end_derivatives_from_surface(
            end,
            &section,
            &plane,
            &paths,
            Vector2::new(0.3, 1.0),
            with_curvature(true),
            tolerance(),
        )
        .unwrap();
        for row in &got.first {
            for t in row {
                assert_vector(*t, [0.3, 1.0, 0.0], 1e-12, &format!("{end:?} T1"));
            }
        }
        for row in got.second.as_ref().unwrap() {
            for t in row {
                assert_vector(*t, [0.0, 0.0, 0.0], 1e-12, &format!("{end:?} T2"));
            }
        }
        let other: Vec<NurbsCurve> = section.iter().map(|c| moved(c, 0.0, 0.0, 1.0)).collect();
        let (sections, ends) = match end {
            LoftEnd::First => (vec![section.clone(), other], loft_ends(Some(got), None)),
            _ => (vec![other, section.clone()], loft_ends(None, Some(got))),
        };
        let l = ends_loft(&sections, &ends, LoftOptions::default(), tolerance())
            .unwrap_or_else(|e| panic!("{end:?}: the loft refused the helper's vectors: {e:?}"));
        assert_eq!(l.pieces()[0].surfaces.len(), section.len());
    }
}

// ---- a loft built from the helper, measured against its neighbour ----

struct Both {
    gap: f64,
    angle: f64,
    curvature: f64,
    compared: usize,
    skipped: usize,
    /// Stretches between breaks of either surface: `SAMPLES` samples each.
    pieces: usize,
}

/// `tangent_mismatch` and `curvature_mismatch` of the loft's boundary at `end`
/// against `neighbour` along `path`. At `First` the loft is on the left of its
/// `v = 0` boundary and the neighbour on the right; at `Last` the other way.
fn both(end: LoftEnd, surface: &NurbsSurface, neighbour: &dyn Surface, path: &dyn Curve2) -> Both {
    let dom = surface.u_domain();
    let (v_at, mine, theirs) = match end {
        LoftEnd::First => (surface.v_domain().start(), PathSide::Left, PathSide::Right),
        _ => (surface.v_domain().end(), PathSide::Right, PathSide::Left),
    };
    let start = Point2::new(dom.start(), v_at);
    let loft_path = Line2::new(start, Vector2::new(1.0, 0.0), dom).unwrap();
    let a = BoundarySide {
        surface,
        path: &loft_path,
        interior: mine,
        scale: NormalScale::from_samples(surface, R, dom, surface.v_domain(), 9).unwrap(),
    };
    let b = BoundarySide {
        surface: neighbour,
        path,
        interior: theirs,
        scale: NormalScale::from_samples(
            neighbour,
            R,
            neighbour.u_domain(),
            neighbour.v_domain(),
            9,
        )
        .unwrap(),
    };
    let g1 = tangent_mismatch(&a, &b, dom, SAMPLES, tolerance()).unwrap();
    let g2 = curvature_mismatch(&a, &b, dom, SAMPLES, tolerance()).unwrap();
    let mut breaks: Vec<f64> = surface
        .u_breaks()
        .into_iter()
        .chain(neighbour.u_breaks())
        .filter(|t| dom.start() < *t && *t < dom.end())
        .collect();
    breaks.sort_by(f64::total_cmp);
    breaks.dedup();
    Both {
        gap: g1.gap.value,
        angle: g1.angle.expect("normals compared").value,
        curvature: g2.worst.expect("curvature compared").value,
        compared: g1.compared,
        skipped: g1.skipped,
        pieces: breaks.len() + 1,
    }
}

/// The loft of `near` (the section at `end`) and `far`, with `given` there.
fn loft_at(end: LoftEnd, near: NurbsCurve, far: NurbsCurve, given: EndDerivatives) -> NurbsSurface {
    let (sections, ends) = match end {
        LoftEnd::First => (vec![vec![near], vec![far]], loft_ends(Some(given), None)),
        _ => (vec![vec![far], vec![near]], loft_ends(None, Some(given))),
    };
    let loft = ends_loft(&sections, &ends, LoftOptions::default(), tolerance()).unwrap();
    assert_eq!(loft.pieces().len(), 1);
    loft.pieces()[0].surfaces[0].clone()
}

fn sphere_loft(end: LoftEnd, phi0: f64, curvature: bool) -> (NurbsSurface, Sphere, Line2) {
    let eq = equator();
    let far = match end {
        LoftEnd::First => phi0 + 1.0,
        _ => phi0 - 1.0,
    };
    let given = sphere_helper(end, phi0, LAMBDA, curvature);
    let surface = loft_at(end, at_latitude(&eq, phi0), at_latitude(&eq, far), given);
    let sphere = Sphere::new(eq.clone(), p(0.0, 0.0, 0.0), R, neighbour_range(end, phi0));
    (surface, sphere, latitude_path(&eq, phi0))
}

#[test]
fn a_loft_from_the_helper_continues_the_sphere_to_second_order_at_both_ends() {
    for end in ENDS {
        for phi0 in [0.0, 0.6, -0.4] {
            let (surface, sphere, path) = sphere_loft(end, phi0, true);
            let m = both(end, &surface, &sphere, &path);
            let what = format!("{end:?} at {phi0}");
            assert!(m.gap <= 1e-12 * SIZE, "{what}: gap {:e}", m.gap);
            assert!(
                m.angle <= angle_bound(&surface),
                "{what}: angle {:e}",
                m.angle
            );
            assert!(
                m.curvature <= curvature_bound(&surface),
                "{what}: curvature {:e}",
                m.curvature
            );
            assert_eq!((m.skipped, m.compared), (0, SAMPLES * m.pieces), "{what}");
        }
    }
}

/// Without curvature the loft is G1 and clearly not G2: through two sections
/// and `T1` it is a quadratic across `v`, whose second derivative is not the
/// sphere's. The mismatch is of the order of `1 / R`; `0.5 / R` is the floor.
#[test]
fn a_loft_from_the_helper_without_curvature_is_g1_and_not_g2() {
    for end in ENDS {
        let (surface, sphere, path) = sphere_loft(end, 0.0, false);
        let m = both(end, &surface, &sphere, &path);
        assert!(m.gap <= 1e-12 * SIZE, "{end:?}: gap {:e}", m.gap);
        assert!(
            m.angle <= angle_bound(&surface),
            "{end:?}: angle {:e}",
            m.angle
        );
        assert!(
            m.curvature >= 0.5 / R,
            "{end:?}: curvature {:e}",
            m.curvature
        );
    }
}

#[test]
fn a_loft_from_the_helper_continues_the_cylinder_at_both_ends() {
    for end in ENDS {
        let length = 2.0;
        let (cylinder, path, s0) = cylinder_beside(end);
        let (given, _) = cylinder_helper(end, length);
        let height = if end == LoftEnd::First { 1.0 } else { -1.0 };
        let far = circle_curve(unit_frame_at(height), 1.5 * R, range(0.0, TAU));
        let surface = loft_at(end, s0, far, given);
        let m = both(end, &surface, &cylinder, &path);
        assert!(m.gap <= 1e-12 * SIZE, "{end:?}: gap {:e}", m.gap);
        let angle = 4.0 * derivative_bound(&surface, 5.0, 1) / length;
        assert!(m.angle <= angle, "{end:?}: angle {:e}", m.angle);
        assert_eq!((m.skipped, m.compared), (0, SAMPLES * m.pieces), "{end:?}");
    }
}

// ---- a general NURBS neighbour: measured, not bounded ----

/// A non-rational bicubic whose row of control points at `v = 1` is `top`
/// refined twice and the one at `v = 0` is `bottom` refined twice, so the
/// iso-curves are exactly those curves; the rows between are perturbed. Its
/// `v` partial at an edge lies in the space of the refined curve, not of
/// `top` or `bottom`: `W D` is not in the coarse section's space, and the
/// helper's vectors match the neighbour's only at the section's Greville
/// sites. The section refined twice is in the neighbour's space.
fn general_neighbour() -> (NurbsCurve, NurbsCurve, NurbsSurface) {
    let top = curve_with_knots(3, 0.0, 1.0, &[0.3, 0.6], 1.0);
    let bottom = moved(
        &curve_with_knots(3, 0.0, 1.0, &[0.3, 0.6], 1.5),
        0.0,
        0.0,
        -1.0,
    );
    let (fine_top, fine_bottom) = (refined(&refined(&top)), refined(&refined(&bottom)));
    let n_u = fine_top.control_points().len();
    let n_v = 5;
    let mut points = Vec::new();
    for (i, (t, b)) in fine_top
        .control_points()
        .iter()
        .zip(fine_bottom.control_points())
        .enumerate()
    {
        for j in 0..n_v {
            let (a, h) = (i as f64, (n_v - 1 - j) as f64);
            let wobble = v(
                0.05 * h * (a + h).cos(),
                0.075 * h * (0.7 * a + 1.3 * h).sin(),
                0.0,
            );
            points.push(match j {
                0 => *b,
                _ if j == n_v - 1 => *t,
                _ => {
                    let s = j as f64 / (n_v - 1) as f64;
                    p(
                        b.x + s * (t.x - b.x) + wobble.x,
                        b.y + s * (t.y - b.y) + wobble.y,
                        b.z + s * (t.z - b.z),
                    )
                }
            });
        }
    }
    let surface = NurbsSurface::new(
        KnotVector::new(3, fine_top.knots().as_slice().to_vec()).unwrap(),
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        points,
        vec![1.0; n_u * n_v],
    )
    .unwrap();
    (top, bottom, surface)
}

/// One round of knot insertion: the midpoint of every distinct knot span.
fn refined(c: &NurbsCurve) -> NurbsCurve {
    let mut knots: Vec<f64> = c.knots().as_slice().to_vec();
    knots.dedup();
    let mut out = c.clone();
    for w in knots.windows(2) {
        out = out.insert_knot(0.5 * (w[0] + w[1]), 1).unwrap();
    }
    out
}

#[test]
fn on_a_general_nurbs_neighbour_the_mismatch_is_measured_and_printed() {
    let (top, bottom, neighbour) = general_neighbour();
    for end in ENDS {
        let (mut section, v_at, drop) = match end {
            LoftEnd::First => (top.clone(), 1.0, 1.5),
            _ => (bottom.clone(), 0.0, -1.5),
        };
        let mut seen = Vec::new();
        let dom = section.domain();
        let path = Line2::new(Point2::new(dom.start(), v_at), Vector2::new(1.0, 0.0), dom).unwrap();
        for rounds in 0..=2 {
            if rounds > 0 {
                section = refined(&section);
            }
            let helper = end_derivatives_from_surface(
                end,
                std::slice::from_ref(&section),
                &neighbour,
                &[&path as &dyn Curve2],
                Vector2::new(0.0, 0.5),
                with_curvature(true),
                tolerance(),
            )
            .unwrap();
            let far = moved(&section, 0.0, 0.0, drop);
            let surface = loft_at(end, section.clone(), far, helper);
            let m = both(end, &surface, &neighbour, &path);
            eprintln!(
                "P4-15b general NURBS neighbour, {end:?}, {rounds} round(s), {} control \
                 points: gap {:e}, angle {:e} rad, curvature mismatch {:e} 1/mm \
                 ({} compared, {} skipped)",
                section.control_points().len(),
                m.gap,
                m.angle,
                m.curvature,
                m.compared,
                m.skipped
            );
            assert!(m.angle.is_finite() && m.curvature.is_finite());
            assert!(m.gap <= 1e-12 * SIZE, "{end:?}, {rounds}: gap {:e}", m.gap);
            assert_eq!(m.skipped, 0);
            seen.push((m.angle, m.curvature));
        }
        // Twice refined, the section is in the neighbour's space and the
        // vectors are exact: the mismatch is rounding. Each round before it
        // is better than the one before.
        assert!(
            seen[0].0 > seen[1].0 && seen[1].0 > seen[2].0,
            "{end:?}: {seen:?}"
        );
        assert!(
            seen[0].1 > seen[1].1 && seen[1].1 > seen[2].1,
            "{end:?}: {seen:?}"
        );
        assert!(seen[2].0 <= 1e-12 && seen[2].1 <= 1e-9, "{end:?}: {seen:?}");
    }
}

#[test]
fn the_helper_output_is_the_shape_loft_with_ends_checks() {
    // Two sections, tangent and curvature at both ends: the fewest the default
    // degree 3 allows (`2 + 2 + 2 - 1`); the helper's output is accepted at
    // both ends at once.
    let eq = equator();
    let sections = [at_latitude(&eq, 0.0), at_latitude(&eq, 1.0)];
    let first = sphere_helper(LoftEnd::First, 0.0, LAMBDA, true);
    let last = sphere_helper(LoftEnd::Last, 1.0, LAMBDA, true);
    let ends = loft_ends(Some(first), Some(last));
    let sections: Vec<Vec<NurbsCurve>> = sections.into_iter().map(|c| vec![c]).collect();
    let l = loft_with_ends(
        &plain(&sections),
        &ends,
        LoftOptions::default(),
        tolerance(),
    )
    .unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 1);
}

fn with_curvature(curvature: bool) -> EndSurfaceOptions {
    EndSurfaceOptions::default().with_curvature(curvature)
}
