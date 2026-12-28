//! P4-14, part 3: the smoothness oracle with `geometry::tangent_mismatch`
//! (P4-6). Along the shared section of two pieces made with a sharp flag the
//! gap is 0 and the angle between the normals is the polyline's bend angle;
//! without the flag, along the section as an interior line of one loft, the
//! angle is below the angular tolerance.
//!

use crate::common;

use common::*;
use geometry::{
    BoundarySide, Line2, NormalScale, PathSide, Point2, Point3, Vector2, tangent_mismatch,
};
use nurbs::{NurbsCurve, NurbsSurface};
use rcad_construct::{LoftOptions, LoftSection, loft_sections};
use std::f64::consts::TAU;

/// The bent polyline of loft_sharp.rs: steps (0,0,3), (0,4,3), (0,0,3),
/// (0,-3,4), (0,0,3).
const PATH: [[f64; 3]; 6] = [
    [0.0, 0.0, 0.0],
    [0.0, 0.0, 3.0],
    [0.0, 4.0, 6.0],
    [0.0, 4.0, 9.0],
    [0.0, 1.0, 13.0],
    [0.0, 1.0, 16.0],
];

/// The angle between consecutive steps at path points 1..=4, exact ratios
/// over 15 (see loft_sharp.rs): `atan2(sin, cos)` = atan2(4, 3), atan2(4, 3),
/// atan2(3, 4), atan2(3, 4).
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

fn lines_on_path(n: usize, k: f64) -> Vec<NurbsCurve> {
    (0..n)
        .map(|i| {
            let c = at(i, k);
            line_curve(c, p(c.x + 2.0 * k, c.y, c.z), 0.0, 1.0)
        })
        .collect()
}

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

struct Mismatch {
    gap: f64,
    angle: f64,
    compared: usize,
    skipped: usize,
}

/// The mismatch along `v = va` of `a` (used below it) and `v = vb` of `b`
/// (used above it), over `a`'s `u` domain, 16 samples per piece.
fn along(a: &NurbsSurface, va: f64, b: &NurbsSurface, vb: f64) -> Mismatch {
    let ud = a.u_domain();
    let (la, lb) = (
        Line2::new(Point2::new(0.0, va), Vector2::new(1.0, 0.0), ud).unwrap(),
        Line2::new(Point2::new(0.0, vb), Vector2::new(1.0, 0.0), ud).unwrap(),
    );
    let found = tangent_mismatch(
        &side(a, &la, PathSide::Right),
        &side(b, &lb, PathSide::Left),
        ud,
        16,
        tolerance(),
    )
    .unwrap();
    Mismatch {
        gap: found.gap.value,
        angle: found.angle.expect("normals are defined").value,
        compared: found.compared,
        skipped: found.skipped,
    }
}

fn side<'a>(s: &'a NurbsSurface, path: &'a Line2, interior: PathSide) -> BoundarySide<'a> {
    BoundarySide {
        surface: s,
        path,
        interior,
        scale: NormalScale::from_samples(s, model_size(s), s.u_domain(), s.v_domain(), 8).unwrap(),
    }
}

/// The largest coordinate of the surface's net.
fn model_size(s: &NurbsSurface) -> f64 {
    s.control_points()
        .iter()
        .flat_map(|q| [q.x.abs(), q.y.abs(), q.z.abs()])
        .fold(0.0, f64::max)
}

#[test]
fn with_the_flag_the_shared_section_has_gap_zero_and_the_bend_as_angle() {
    for k in [1e-3, 1.0, 1e3] {
        let curves = lines_on_path(6, k);
        let pieces = loft_sections(
            &flagged(&curves, &[1, 2, 3, 4]),
            LoftOptions::default(),
            tolerance(),
        )
        .unwrap()
        .pieces()
        .to_vec();
        assert_eq!(pieces.len(), 5);
        for (i, want) in bends().into_iter().enumerate() {
            let m = along(&pieces[i].surfaces[0], 1.0, &pieces[i + 1].surfaces[0], 0.0);
            assert_eq!(
                m.gap,
                0.0,
                "scale {k:e}, section {}: gap, bit for bit",
                i + 1
            );
            assert_near(
                m.angle,
                want,
                1e-12,
                &format!("scale {k:e}, section {}", i + 1),
            );
            assert_eq!(m.skipped, 0);
            assert!(m.compared >= 16);
        }
    }
}

#[test]
fn with_the_flag_on_rational_circles_the_gap_is_zero_bit_for_bit() {
    let curves = circles_on_path(5, 1.0);
    let pieces = loft_sections(
        &flagged(&curves, &[1, 2, 3]),
        LoftOptions::default(),
        tolerance(),
    )
    .unwrap()
    .pieces()
    .to_vec();
    for i in 0..3 {
        let m = along(&pieces[i].surfaces[0], 1.0, &pieces[i + 1].surfaces[0], 0.0);
        assert_eq!(m.gap, 0.0, "section {}", i + 1);
        // Circles on a bent path are creased across the section: not 0.
        assert!(m.angle > 0.1, "section {}: {}", i + 1, m.angle);
    }
}

#[test]
fn with_the_flag_on_a_straight_path_the_angle_is_zero() {
    let curves: Vec<NurbsCurve> = (0..4)
        .map(|i| {
            let z = 3.0 * i as f64;
            line_curve(p(0.0, 0.0, z), p(2.0, 0.0, z), 0.0, 1.0)
        })
        .collect();
    let pieces = loft_sections(
        &flagged(&curves, &[1, 2]),
        LoftOptions::default(),
        tolerance(),
    )
    .unwrap()
    .pieces()
    .to_vec();
    for i in 0..2 {
        let m = along(&pieces[i].surfaces[0], 1.0, &pieces[i + 1].surfaces[0], 0.0);
        assert_eq!(m.gap, 0.0);
        assert!(m.angle <= 1e-12, "{}", m.angle);
    }
}

#[test]
fn without_the_flag_the_section_is_a_smooth_interior_line() {
    // One loft; the line v = t_k of its surface seen from below and from above.
    // Degree 3 through six sections is C2 there, so the normals agree to
    // rounding, far under the angular tolerance.
    for k in [1e-3, 1.0, 1e3] {
        let curves = lines_on_path(6, k);
        let loft =
            loft_sections(&flagged(&curves, &[]), LoftOptions::default(), tolerance()).unwrap();
        let l = &loft.pieces()[0];
        let s = &l.surfaces[0];
        for t in &l.parameters[1..5] {
            let m = along(s, *t, s, *t);
            assert_eq!(m.gap, 0.0, "same surface, same point");
            assert!(
                m.angle < tolerance().angular(),
                "scale {k:e}, v = {t}: angle {:e}",
                m.angle
            );
        }
    }
}

#[test]
fn without_the_flag_at_degree_one_the_interior_line_is_creased_by_the_bend() {
    // The contrast: a degree 1 loft bends at each section, so the same
    // measurement gives the bend angle there.
    let curves = lines_on_path(5, 1.0);
    let options = LoftOptions::default().with_degree(1);
    let loft = loft_sections(&flagged(&curves, &[]), options, tolerance()).unwrap();
    let l = &loft.pieces()[0];
    let s = &l.surfaces[0];
    for (t, want) in l.parameters[1..4].iter().zip(bends()) {
        let m = along(s, *t, s, *t);
        assert_eq!(m.gap, 0.0);
        assert_near(m.angle, want, 1e-12, &format!("v = {t}"));
    }
}
