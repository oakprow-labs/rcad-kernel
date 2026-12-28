//! `ruled_surface(first, second, tolerance)`: `u` is the common parameter (the first
//! curve's domain), `v` runs over [0, 1] in degree 1, `v = 0` is the first
//! curve and `v = 1` the second.  The surface is always a spline (D4).
//!
//! Closed forms: `oracle/ruled.py` (Fractions, rounded once to f64).

use crate::common;

use common::*;
use geometry::Point3;
use nurbs::NurbsCurve;
use rcad_construct::{ConstructError, make_compatible, ruled_surface};
use std::f64::consts::{FRAC_PI_2, PI};

// ---- two lines, in closed form -------------------------------------------

/// A from (0,0,0) to (4,0,0) on [1, 3]; B from (0,3,1) to (4,1,2) on [10, 18].
/// The common domain is [1, 3]; t = (u - 1) / 2 on both.
fn skew_lines() -> (NurbsCurve, NurbsCurve) {
    (
        line_curve(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), 1.0, 3.0),
        line_curve(p(0.0, 3.0, 1.0), p(4.0, 1.0, 2.0), 10.0, 18.0),
    )
}

/// S(u, v) = (1 - v) (p0 + t (p1 - p0)) + v (q0 + t (q1 - q0)); here
/// (4t, v (3 - 2t), v (1 + t)).
fn skew_closed_form(u: f64, v: f64) -> [f64; 3] {
    let t = (u - 1.0) / 2.0;
    [4.0 * t, v * (3.0 - 2.0 * t), v * (1.0 + t)]
}

#[test]
fn two_skew_lines_give_the_hyperbolic_paraboloid_at_exact_points() {
    // oracle/ruled.py "skew lines", exact rationals rounded once.
    let (a, b) = skew_lines();
    let s = ruled_surface(&a, &b, tolerance()).unwrap();
    let cases = [
        (1.0, 0.0, [0.0, 0.0, 0.0]),
        (1.5, 0.5, [1.0, 1.25, 0.625]),
        (2.0, 0.25, [2.0, 0.5, 0.375]),
        (2.5, 1.0, [3.0, 1.5, 1.75]),
        (3.0, 0.75, [4.0, 0.75, 1.5]),
        (1.75, 1.0 / 3.0, [1.5, 0.75, 0.4583333333333333]),
    ];
    for (u, v, want) in cases {
        let got = s.surface.point_at(u, v).unwrap();
        assert_point(got, want, rounding(4.0), &format!("S({u}, {v})"));
    }
}

#[test]
fn two_skew_lines_agree_with_the_closed_form_on_an_11_by_11_grid() {
    let (a, b) = skew_lines();
    let s = ruled_surface(&a, &b, tolerance()).unwrap();
    for u in spaced(1.0, 3.0, 10) {
        for v in spaced(0.0, 1.0, 10) {
            let got = s.surface.point_at(u, v).unwrap();
            assert_point(
                got,
                skew_closed_form(u, v),
                rounding(4.0),
                &format!("({u}, {v})"),
            );
        }
    }
}

#[test]
fn two_parallel_coplanar_lines_give_a_flat_strip() {
    // A (0,0,0)-(4,0,0) on [1, 3]; B (0,2,0)-(4,2,0) on [0, 1].  S = (4t, 2v, 0).
    let a = line_curve(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), 1.0, 3.0);
    let b = line_curve(p(0.0, 2.0, 0.0), p(4.0, 2.0, 0.0), 0.0, 1.0);
    let s = ruled_surface(&a, &b, tolerance()).unwrap();
    for u in spaced(1.0, 3.0, 10) {
        for v in spaced(0.0, 1.0, 10) {
            let t = (u - 1.0) / 2.0;
            let got = s.surface.point_at(u, v).unwrap();
            assert_point(
                got,
                [4.0 * t, 2.0 * v, 0.0],
                rounding(4.0),
                &format!("({u}, {v})"),
            );
            assert_eq!(got.z, 0.0, "flat at ({u}, {v})");
        }
    }
    // oracle "strip": S(1.5, 0.5) = (1, 1, 0); S(2.5, 0.25) = (3, 0.5, 0).
    assert_point(
        s.surface.point_at(1.5, 0.5).unwrap(),
        [1.0, 1.0, 0.0],
        rounding(4.0),
        "strip",
    );
    assert_point(
        s.surface.point_at(2.5, 0.25).unwrap(),
        [3.0, 0.5, 0.0],
        rounding(4.0),
        "strip",
    );
}

#[test]
fn the_closed_form_holds_across_the_dynamic_range() {
    let domains = [
        (0.0, 2f64.powi(-20)),
        (0.0, 1.0),
        (524288.0, 1048576.0),
        (-1048576.0, 1048576.0),
    ];
    for (c, d) in domains {
        for size in [1e-3, 1.0, 1048576.0] {
            let (p0, p1) = (p(0.0, 0.0, 0.0), p(size, 0.0, 0.0));
            let (q0, q1) = (p(0.0, 3.0 * size, size), p(size, size, 2.0 * size));
            let a = line_curve(p0, p1, c, d);
            let b = line_curve(q0, q1, 5.0, 9.0);
            let s = ruled_surface(&a, &b, tolerance()).unwrap();
            for u in spaced(c, d, 10) {
                let t = (u - c) / (d - c);
                for v in spaced(0.0, 1.0, 10) {
                    let want = [
                        size * t,
                        v * (3.0 * size - 2.0 * size * t),
                        v * (size + size * t),
                    ];
                    let got = s.surface.point_at(u, v).unwrap();
                    assert_point(
                        got,
                        want,
                        4.0 * rounding(3.0 * size),
                        &format!("[{c}, {d}] size {size} ({u}, {v})"),
                    );
                }
            }
        }
    }
}

// ---- two circles on one axis: a cylinder or a cone, as a point set ---------

fn radial(point: Point3) -> f64 {
    (point.x * point.x + point.y * point.y).sqrt()
}

fn assert_cone(
    surface: &nurbs::NurbsSurface,
    (r1, h1): (f64, f64),
    (r2, h2): (f64, f64),
    what: &str,
) {
    let size = r1.max(r2).max(h1.abs()).max(h2.abs());
    let u0 = surface.u_domain();
    for u in spaced(u0.start(), u0.end(), 10) {
        for v in spaced(0.0, 1.0, 10) {
            let point = surface.point_at(u, v).unwrap();
            // Distance from the axis: r1 + (r2 - r1) v; height h1 + (h2 - h1) v.
            let want_r = r1 + (r2 - r1) * v;
            let want_z = h1 + (h2 - h1) * v;
            assert_near(
                radial(point),
                want_r,
                1e-12 * r1.max(r2),
                &format!("{what} radius ({u}, {v})"),
            );
            assert_near(
                point.z,
                want_z,
                rounding(size),
                &format!("{what} height ({u}, {v})"),
            );
        }
    }
}

#[test]
fn two_circles_of_one_radius_give_a_cylinder() {
    for domain in [range(0.0, 2.0 * PI), range(0.0, FRAC_PI_2), range(0.3, 2.9)] {
        let a = circle_curve(unit_frame_at(0.0), 3.0, domain);
        let b = circle_curve(unit_frame_at(5.0), 3.0, domain);
        let s = ruled_surface(&a, &b, tolerance()).unwrap();
        assert_cone(&s.surface, (3.0, 0.0), (3.0, 5.0), &format!("{domain:?}"));
    }
}

#[test]
fn two_circles_of_different_radii_give_a_cone() {
    // Radii 2 and 5 at heights 1 and 4.  oracle "cone": at v = 1/4, 1/2, 3/4 the
    // radius is 2.75, 3.5, 4.25 and the height 1.75, 2.5, 3.25.
    for domain in [range(0.0, 2.0 * PI), range(0.0, FRAC_PI_2), range(0.3, 2.9)] {
        let a = circle_curve(unit_frame_at(1.0), 2.0, domain);
        let b = circle_curve(unit_frame_at(4.0), 5.0, domain);
        let s = ruled_surface(&a, &b, tolerance()).unwrap();
        assert_cone(&s.surface, (2.0, 1.0), (5.0, 4.0), &format!("{domain:?}"));
        let u = s.surface.u_domain();
        if domain.start() == 0.0 {
            // Angle 0 is on the x axis.
            let mid = s.surface.point_at(u.start(), 0.5).unwrap();
            assert_point(mid, [3.5, 0.0, 2.5], 1e-12, "the arc's start, halfway");
        }
    }
}

#[test]
fn a_cone_with_the_second_circle_the_smaller_and_the_lower_one_first() {
    let a = circle_curve(unit_frame_at(4.0), 5.0, range(0.0, 2.0 * PI));
    let b = circle_curve(unit_frame_at(1.0), 2.0, range(0.0, 2.0 * PI));
    let s = ruled_surface(&a, &b, tolerance()).unwrap();
    assert_cone(&s.surface, (5.0, 4.0), (2.0, 1.0), "downwards");
}

// ---- structure of the result ----------------------------------------------

#[test]
fn the_surface_is_degree_one_in_v_over_zero_to_one_and_has_the_first_curves_u() {
    let (a, b) = skew_lines();
    let s = ruled_surface(&a, &b, tolerance()).unwrap();
    assert_eq!(s.surface.v_degree(), 1);
    assert_bits_eq(
        s.surface.v_knots().as_slice(),
        &[0.0, 0.0, 1.0, 1.0],
        "v knots",
    );
    assert_eq!(
        s.surface.u_domain(),
        a.domain(),
        "u runs over the first curve's domain"
    );
    assert_bits_eq(
        s.surface.u_knots().as_slice(),
        s.first.curve.knots().as_slice(),
        "u knots",
    );
    assert_eq!(s.surface.u_degree(), s.first.curve.degree());
}

#[test]
fn the_net_rows_are_the_compatible_curves_bit_for_bit() {
    // Net index i * 2 + j: row i, then the first curve (v = 0) and the second (v = 1).
    let a = curve_with_knots(2, 0.0, 1.0, &[0.25, 0.5], 2.0);
    let b = circle_curve(unit_frame_at(1.0), 3.0, range(0.0, FRAC_PI_2));
    let s = ruled_surface(&a, &b, tolerance()).unwrap();
    let both = make_compatible(&[a, b], tolerance()).unwrap();
    assert_eq!(s.first, both[0]);
    assert_eq!(s.second, both[1]);
    let points = s.surface.control_points();
    let weights = s.surface.weights();
    let n = s.first.curve.control_points().len();
    assert_eq!(points.len(), 2 * n);
    assert_eq!(weights.len(), 2 * n);
    for i in 0..n {
        let (pa, pb) = (
            s.first.curve.control_points()[i],
            s.second.curve.control_points()[i],
        );
        assert_bits_eq(
            &[points[2 * i].x, points[2 * i].y, points[2 * i].z],
            &[pa.x, pa.y, pa.z],
            "A row",
        );
        assert_bits_eq(
            &[
                points[2 * i + 1].x,
                points[2 * i + 1].y,
                points[2 * i + 1].z,
            ],
            &[pb.x, pb.y, pb.z],
            "B row",
        );
        assert_eq!(
            weights[2 * i].to_bits(),
            s.first.curve.weights()[i].to_bits()
        );
        assert_eq!(
            weights[2 * i + 1].to_bits(),
            s.second.curve.weights()[i].to_bits()
        );
    }
}

#[test]
fn curves_of_different_degree_and_knots_give_the_higher_degree_in_u() {
    let line = line_curve(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), 0.0, 1.0);
    let arc = circle_curve(unit_frame_at(1.0), 2.0, range(0.0, FRAC_PI_2));
    let s = ruled_surface(&line, &arc, tolerance()).unwrap();
    assert_eq!(s.surface.u_degree(), 2);
    assert_eq!(s.surface.v_degree(), 1);
    assert_eq!(s.first.curve.degree(), 2);
    assert!(s.first.bound.is_finite() && s.first.bound >= 0.0);
    assert_eq!(s.second.bound, 0.0, "the arc is already degree 2");
    // The first edge (v = 0) is the line within the elevation bound.  The common
    // domain is the line's own, so its map is the identity.
    let u = s.surface.u_domain();
    for t in spaced(u.start(), u.end(), 100) {
        let on_surface = s.surface.point_at(t, 0.0).unwrap();
        let on_line = line.point_at(t).unwrap();
        assert!((on_surface - on_line).length() <= s.first.bound + rounding(4.0));
    }
}

// ---- properties ------------------------------------------------------------

fn along(s: &rcad_construct::RuledSurface, u: f64) -> [Point3; 2] {
    [
        s.surface.point_at(u, 0.0).unwrap(),
        s.surface.point_at(u, 1.0).unwrap(),
    ]
}

#[test]
fn every_ruling_is_a_straight_segment_even_for_rational_input() {
    // A rational quadratic with unequal middle weight, and an arc: their weight
    // functions differ, so v is not the fraction along the ruling, but the
    // ruling stays straight: every point is on the line from S(u, 0) to S(u, 1).
    let rational = spline_curve(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![p(0.0, 0.0, 0.0), p(1.0, 3.0, 0.0), p(4.0, 0.0, 1.0)],
        vec![2.0, 5.0, 2.0],
    );
    let arc = circle_curve(unit_frame_at(2.0), 3.0, range(0.0, FRAC_PI_2));
    let s = ruled_surface(&rational, &arc, tolerance()).unwrap();
    let size = 8.0;
    let u = s.surface.u_domain();
    for t in spaced(u.start(), u.end(), 50) {
        let [start, end] = along(&s, t);
        let d = end - start;
        let length = d.length();
        for v in spaced(0.0, 1.0, 20) {
            let point = s.surface.point_at(t, v).unwrap();
            let off = (point - start).cross(d).length() / length;
            assert!(
                off <= rounding(size),
                "u {t}, v {v}: {off:e} off the ruling"
            );
        }
    }
}

#[test]
fn for_non_rational_input_v_is_the_fraction_along_the_ruling() {
    let a = curve_with_knots(2, 0.0, 1.0, &[0.5], 2.0);
    let b = curve_with_knots(3, 4.0, 6.0, &[5.0], 3.0);
    let s = ruled_surface(&a, &b, tolerance()).unwrap();
    let u = s.surface.u_domain();
    for t in spaced(u.start(), u.end(), 50) {
        let [start, end] = along(&s, t);
        for v in spaced(0.0, 1.0, 10) {
            let want = start + (end - start) * v;
            let got = s.surface.point_at(t, v).unwrap();
            assert!((got - want).length() <= rounding(3.0), "u {t} v {v}");
        }
    }
}

#[test]
fn the_edges_are_the_compatible_curves_within_the_elevation_bound() {
    let a = curve_with_knots(1, 0.0, 1.0, &[0.5], 1.0);
    let b = curve_with_knots(3, 2.0, 7.0, &[3.0, 4.5], 2.0);
    let s = ruled_surface(&a, &b, tolerance()).unwrap();
    let u = s.surface.u_domain();
    for t in spaced(u.start(), u.end(), 200) {
        let on_a = s.first.curve.point_at(t).unwrap();
        let on_b = s.second.curve.point_at(t).unwrap();
        assert!((s.surface.point_at(t, 0.0).unwrap() - on_a).length() <= rounding(2.0));
        assert!((s.surface.point_at(t, 1.0).unwrap() - on_b).length() <= rounding(2.0));
    }
}

#[test]
fn swapping_the_curves_swaps_the_rows_bit_for_bit_when_the_domains_agree() {
    let a = curve_with_knots(2, 0.0, 1.0, &[0.25, 0.75], 2.0);
    let b = curve_with_knots(3, 0.0, 1.0, &[0.5], 3.0);
    let ab = ruled_surface(&a, &b, tolerance()).unwrap();
    let ba = ruled_surface(&b, &a, tolerance()).unwrap();
    assert_bits_eq(
        ab.surface.u_knots().as_slice(),
        ba.surface.u_knots().as_slice(),
        "u knots",
    );
    let (pab, pba) = (ab.surface.control_points(), ba.surface.control_points());
    assert_eq!(pab.len(), pba.len());
    for i in 0..pab.len() / 2 {
        for (x, y) in [(2 * i, 2 * i + 1), (2 * i + 1, 2 * i)] {
            assert_bits_eq(
                &[pab[x].x, pab[x].y, pab[x].z],
                &[pba[y].x, pba[y].y, pba[y].z],
                "swapped row",
            );
        }
        assert_eq!(
            ab.surface.weights()[2 * i].to_bits(),
            ba.surface.weights()[2 * i + 1].to_bits()
        );
    }
    // As point sets: S_ba(u, v) = S_ab(u, 1 - v).
    let u = ab.surface.u_domain();
    for t in spaced(u.start(), u.end(), 10) {
        for v in spaced(0.0, 1.0, 10) {
            let x = ba.surface.point_at(t, v).unwrap();
            let y = ab.surface.point_at(t, 1.0 - v).unwrap();
            assert!((x - y).length() <= rounding(3.0), "({t}, {v})");
        }
    }
}

#[test]
fn two_curves_that_coincide_are_not_refused() {
    // Q9: left to the caller.  The surface has no area, and every ruling is a point.
    let a = curve_with_knots(2, 0.0, 1.0, &[0.5], 2.0);
    let s = ruled_surface(&a, &a.clone(), tolerance()).unwrap();
    for t in spaced(0.0, 1.0, 10) {
        let on_a = a.point_at(t).unwrap();
        for v in spaced(0.0, 1.0, 4) {
            assert!((s.surface.point_at(t, v).unwrap() - on_a).length() <= rounding(2.0));
        }
    }
}

// ---- the refusals are make_compatible's, in its order -------------------------

#[test]
fn an_open_curve_with_a_closed_one_is_refused_whichever_is_first() {
    let arc = circle_curve(unit_frame_at(0.0), 2.0, range(0.0, FRAC_PI_2));
    let full = circle_curve(unit_frame_at(1.0), 2.0, range(0.0, 2.0 * PI));
    assert_eq!(
        ruled_surface(&arc, &full, tolerance()).unwrap_err(),
        ConstructError::MixedClosure { open: 0, closed: 1 }
    );
    assert_eq!(
        ruled_surface(&full, &arc, tolerance()).unwrap_err(),
        ConstructError::MixedClosure { open: 1, closed: 0 }
    );
}

#[test]
fn unequal_end_weights_are_refused_and_name_the_curve() {
    let good = line_with_end_weights(1.0, 1.0);
    let bad = line_with_end_weights(1.0, 2.0);
    assert_eq!(
        ruled_surface(&good, &bad, tolerance()).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 1,
            first: 1.0,
            last: 2.0
        }
    );
    assert_eq!(
        ruled_surface(&bad, &good, tolerance()).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 0,
            first: 1.0,
            last: 2.0
        }
    );
}

#[test]
fn the_errors_come_in_the_order_make_compatible_gives_them() {
    // Open and closed would be MixedClosure, but the weights are checked first.
    let open_bad = line_with_end_weights(1.0, 3.0);
    let closed = closed_loop();
    assert_eq!(
        ruled_surface(&open_bad, &closed, tolerance()).unwrap_err(),
        make_compatible(&[open_bad.clone(), closed.clone()], tolerance()).unwrap_err()
    );
    assert_eq!(
        ruled_surface(&open_bad, &closed, tolerance()).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 0,
            first: 1.0,
            last: 3.0
        }
    );
}
