//! design.md's validation case (P4-33): a loft through spline sections, one of
//! them fitted from dense points (task 32), that meets a neighbour with G2, has a
//! region of high curvature and ends at a point that collapses.
//!
//! The neighbour is a barrel of circles below `z = 0`. The loft continues it
//! from the circle of radius 2 they share, through a fitted section with a sharp
//! nose, to an apex. Every answer is judged against something that does not come
//! from the loft: the formula the dense points were sampled from, the normal
//! curvature worked from the two surfaces' derivatives, and the independent
//! measure of `test-bodies`.
//!
//! `kernel` takes no end derivatives (docs/enhancements.md), so G2 is shown on
//! `construct`'s surface, and the body is the same sections with that end free.

use crate::loft::{KINDS, Section, build, check_saved, mapped, p, row};
use construct::{
    EndSurfaceOptions, Loft, LoftEnd, LoftEnds, LoftOptions, LoftSection,
    end_derivatives_from_surface, loft, loft_with_ends,
};
use fit::{ApproximationLimits, CurveApproximation, EndCondition, FitTolerance, approximate_curve};
use geometry::{
    BoundarySide, Curve2, Line2, NormalScale, PathSide, Point2, Point3, Surface, Vector2, Vector3,
    curvature_mismatch, tangent_mismatch,
};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsSurface};
use std::f64::consts::{PI, TAU};
use test_bodies::measure;
use topology::{BodyKind, MeasureOptions};

/// The fit's tolerance, mm: the default linear tolerance times ten.
const FIT: f64 = 1e-4;
/// The nose: how far it stands out of the circle of radius 1.6, and its width
/// in radians.
const BUMP: f64 = 0.6;
const WIDTH: f64 = 0.2;
const HEIGHT: f64 = 1.5;
const APEX: f64 = 3.0;
const DATA: usize = 400;
/// The neighbour's `v` per unit of the loft's: both then run at about 3 mm per
/// unit, so the tangent carried over is of the loft's own size.
const ACROSS: f64 = 1.0;

/// The radius of the middle section at the angle `theta`: what was sampled.
fn radius(theta: f64) -> f64 {
    1.6 + BUMP * (-((theta - PI) / WIDTH).powi(2)).exp()
}

fn data_point(i: usize) -> (f64, Point3) {
    let s = i as f64 / DATA as f64;
    // The seam is one point, bit for bit.
    let theta = if i == DATA { 0.0 } else { TAU * s };
    let (sin, cos) = theta.sin_cos();
    let r = radius(theta);
    (s, p(r * cos, r * sin, HEIGHT))
}

fn closed_fit(points: &[(f64, Point3)], speed: f64) -> CurveApproximation {
    let (parameters, points): (Vec<f64>, Vec<Point3>) = points.iter().copied().unzip();
    let tangent = [Vector3::new(0.0, speed, 0.0)];
    let seam = EndCondition::Fixed {
        position: points[0],
        derivatives: &tangent,
    };
    let limits = ApproximationLimits {
        tolerance: FitTolerance::new(FIT).unwrap(),
        max_interior_knots: 200,
    };
    approximate_curve(3, &parameters, &points, seam, seam, limits).unwrap()
}

/// At theta = 0 the nose is exp(-247) off, so the tangent is the circle's.
fn fitted() -> CurveApproximation {
    let points: Vec<_> = (0..=DATA).map(data_point).collect();
    closed_fit(&points, TAU * radius(0.0))
}

/// A circle as a spline without weights, fitted and then scaled, so every one
/// has the same knots.
fn ring(radius: f64, z: f64) -> Section {
    let data = |i: usize| {
        let s = i as f64 / DATA as f64;
        let (sin, cos) = if i == DATA { 0.0 } else { TAU * s }.sin_cos();
        (s, p(cos, sin, 0.0))
    };
    let unit = closed_fit(&(0..=DATA).map(data).collect::<Vec<_>>(), TAU).curve;
    mapped(&vec![unit], |q| p(radius * q.x, radius * q.y, z))
}

fn base() -> Section {
    ring(2.0, 0.0)
}

fn sections() -> Vec<LoftSection> {
    let mut sections = row(&[base(), vec![fitted().curve]]);
    sections.push(LoftSection::point(p(0.0, 0.0, APEX)));
    sections
}

/// The face the loft continues: its `v = 1` side is the base circle.
fn neighbour() -> NurbsSurface {
    let below = [ring(2.4, -3.0), ring(2.5, -1.5), base()];
    let built = loft(&below, LoftOptions::default(), Tolerance::default()).unwrap();
    built.pieces()[0].surfaces[0].clone()
}

fn along(surface: &NurbsSurface, v: f64) -> Line2 {
    let domain = surface.u_domain();
    let start = Point2::new(domain.start(), v);
    Line2::new(start, Vector2::new(1.0, 0.0), domain).unwrap()
}

fn continued(curvature: bool, across: f64) -> Loft {
    let (tolerance, neighbour) = (Tolerance::default(), neighbour());
    let path = along(&neighbour, 1.0);
    let first = end_derivatives_from_surface(
        LoftEnd::First,
        &base(),
        &neighbour,
        &[&path as &dyn Curve2],
        Vector2::new(0.0, across),
        EndSurfaceOptions::default().with_curvature(curvature),
        tolerance,
    )
    .unwrap();
    let ends = LoftEnds::default().with_first(first);
    loft_with_ends(&sections(), &ends, LoftOptions::default(), tolerance).unwrap()
}

fn spread(surface: &NurbsSurface, count: usize) -> impl Iterator<Item = f64> {
    let domain = surface.u_domain();
    let (start, length) = (domain.start(), domain.end() - domain.start());
    (0..=count).map(move |i| start + length * i as f64 / count as f64)
}

/// The normal curvature along `v`, with the normal turned outward from the
/// axis. The surfaces are round at the join, so this is the direction across it.
fn across_curvature(surface: &NurbsSurface, u: f64, v: f64) -> f64 {
    let d = surface.derivatives(u, v, 2).unwrap();
    let (su, sv) = (d.get(1, 0).unwrap(), d.get(0, 1).unwrap());
    let normal = su.cross(sv).normalized().unwrap();
    let at = d.point();
    let outward = normal.dot(Vector3::new(at.x, at.y, 0.0)).signum();
    outward * d.get(0, 2).unwrap().dot(normal) / sv.dot(sv)
}

struct Join {
    gap: f64,
    angle: f64,
    curvature: f64,
}

/// What `geometry`'s mismatch measures give along the shared circle.
fn join(surface: &NurbsSurface) -> Join {
    let neighbour = neighbour();
    let (mine, theirs) = (along(surface, 0.0), along(&neighbour, 1.0));
    let side = |surface, path, interior| BoundarySide {
        surface,
        path,
        interior,
        scale: NormalScale::from_samples(surface, 4.0, surface.u_domain(), surface.v_domain(), 9)
            .unwrap(),
    };
    let a = side(
        surface as &dyn Surface,
        &mine as &dyn Curve2,
        PathSide::Left,
    );
    let b = side(&neighbour, &theirs, PathSide::Right);
    let domain = surface.u_domain();
    let tolerance = Tolerance::default();
    let tangent = tangent_mismatch(&a, &b, domain, 33, tolerance).unwrap();
    let curvature = curvature_mismatch(&a, &b, domain, 33, tolerance).unwrap();
    assert_eq!((tangent.skipped, curvature.skipped), (0, 0));
    Join {
        gap: tangent.gap.value,
        angle: tangent.angle.unwrap().value,
        curvature: curvature.worst.unwrap().value,
    }
}

#[test]
fn the_fitted_section_stays_by_the_formula_and_keeps_its_nose() {
    let fit = fitted();
    assert!(fit.max_residual <= FIT, "{}", fit.max_residual);
    // Between the data points too, along the radius.
    let off = |i: usize| {
        let q = fit.curve.point_at(i as f64 / 20000.0).unwrap();
        let theta = q.y.atan2(q.x).rem_euclid(TAU);
        (q.x.hypot(q.y) - radius(theta))
            .abs()
            .max((q.z - HEIGHT).abs())
    };
    let worst = (0..=20000).map(off).fold(0.0, f64::max);
    println!("residual {:e}, between points {worst:e}", fit.max_residual);
    assert!(worst <= 2.0 * FIT, "{worst}");
}

/// At the nose `r' = 0` and `r'' = -2 BUMP / WIDTH^2`, so the curvature of the
/// sampled curve is `(1 - r'' / r) / r`: a radius of 0.15 mm.
#[test]
fn the_region_of_high_curvature_is_in_the_loft() {
    let r = radius(PI);
    let right = (1.0 + 2.0 * BUMP / WIDTH.powi(2) / r) / r;
    assert!(right > 6.0, "{right}");
    let built = continued(true, ACROSS);
    let piece = &built.pieces()[0];
    let u = piece.sections[1][0].map.apply(0.5);
    let surface = &piece.surfaces[0];
    let d = surface.derivatives(u, piece.parameters[1], 2).unwrap();
    let (first, second) = (d.get(1, 0).unwrap(), d.get(2, 0).unwrap());
    let found = first.cross(second).length() / first.length().powi(3);
    println!("curvature at the nose {found}, formula {right}");
    assert!((found - right).abs() <= 0.02 * right, "{found} {right}");
}

#[test]
fn the_loft_passes_through_its_sections() {
    let built = continued(true, ACROSS);
    let piece = &built.pieces()[0];
    let (surface, v) = (&piece.surfaces[0], piece.parameters[1]);
    let map = piece.sections[1][0].map;
    for (s, point) in (0..=DATA).map(data_point) {
        let there = surface.point_at(map.apply(s), v).unwrap();
        assert!((there - point).length() <= FIT + 1e-12, "{s} {there:?}");
    }
    for u in spread(surface, 64) {
        let q = surface.point_at(u, 0.0).unwrap();
        assert!((q.x.hypot(q.y) - 2.0).abs() <= 2.0 * FIT && q.z.abs() <= 1e-12);
    }
}

#[test]
fn it_meets_its_neighbour_with_g2() {
    let built = continued(true, ACROSS);
    let surface = &built.pieces()[0].surfaces[0];
    let found = join(surface);
    let Join {
        gap,
        angle,
        curvature,
    } = found;
    println!("gap {gap:e}, angle {angle:e}, curvature {curvature:e}");
    assert!(gap <= 1e-12, "{gap:e}");
    assert!(angle <= 1e-9, "{angle:e}");
    assert!(curvature <= 1e-9, "{curvature:e}");
    // The same from the derivatives alone, and not by two flat meridians.
    let neighbour = neighbour();
    for u in spread(surface, 64) {
        let theirs = across_curvature(&neighbour, u, 1.0);
        let mine = across_curvature(surface, u, 0.0);
        assert!(theirs.abs() > 0.05, "{theirs}");
        assert!((mine - theirs).abs() <= 1e-9, "{u}: {mine} {theirs}");
    }
}

#[test]
fn without_the_second_derivative_it_meets_with_g1_only() {
    let built = continued(false, ACROSS);
    let found = join(&built.pieces()[0].surfaces[0]);
    let Join {
        gap,
        angle,
        curvature,
    } = found;
    println!("gap {gap:e}, angle {angle:e}, curvature {curvature:e}");
    assert!(gap <= 1e-12 && angle <= 1e-9, "{gap:e} {angle:e}");
    assert!(curvature > 0.05, "{curvature:e}");
}

/// The highest `z` and the nearest approach to the axis short of the apex.
fn reach(surface: &NurbsSurface) -> (f64, f64) {
    let (mut top, mut near) = (0.0_f64, f64::INFINITY);
    for u in spread(surface, 64) {
        for j in 0..200 {
            let q = surface.point_at(u, f64::from(j) / 200.0).unwrap();
            (top, near) = (top.max(q.z), near.min(q.x.hypot(q.y)));
        }
    }
    (top, near)
}

#[test]
fn the_end_collapses_to_the_apex_and_the_side_stays_below_it() {
    let built = continued(true, ACROSS);
    let piece = &built.pieces()[0];
    assert!(piece.collapsed.v_end && !piece.collapsed.v_start);
    let surface = &piece.surfaces[0];
    for u in spread(surface, 64) {
        let tip = surface.point_at(u, 1.0).unwrap();
        assert!((tip - p(0.0, 0.0, APEX)).length() <= 1e-12, "{tip:?}");
        assert!(surface.normal(u, 1.0).is_err(), "{u}");
    }
    let (top, near) = reach(surface);
    println!("highest point {top}, nearest to the axis {near}");
    assert!(top < APEX && near > 0.0, "{top} {near}");
}

/// A recorded answer, and a limit (docs/enhancements.md): the size of `across`
/// is the caller's, and at half the size above the loft rises past its apex and
/// comes back down to it, with nothing said.
#[test]
fn with_a_short_tangent_the_loft_rises_past_its_apex() {
    let built = continued(true, 0.5);
    let surface = &built.pieces()[0].surfaces[0];
    let (top, _) = reach(surface);
    assert!((top - 3.1358).abs() <= 1e-3, "{top}");
    let Join {
        gap,
        angle,
        curvature,
    } = join(surface);
    assert!(gap <= 1e-12 && angle <= 1e-9 && curvature <= 1e-9);
}

#[test]
fn the_same_sections_make_a_body_that_checks_and_saves() {
    for kind in KINDS {
        let options = rcad_kernel::LoftBodyOptions::default();
        let built = build(&sections(), &options, kind, Tolerance::default()).unwrap();
        let body = built.body();
        body.validate(Tolerance::default()).unwrap();
        body.validate_geometry(Tolerance::default()).unwrap();
        let faces = if kind == BodyKind::Solid { 2 } else { 1 };
        assert_eq!(body.faces().len(), faces);
        assert_eq!((body.vertices().len(), body.edges().len()), (2, 2));
        check_saved(&built, 1);
        if kind == BodyKind::Solid {
            let mine = body.volume(&MeasureOptions::default()).unwrap();
            let theirs = measure::volume(body).unwrap();
            println!("volume {mine:?}, measured apart {theirs}");
            assert!((mine.value() - theirs).abs() <= mine.error() + 1e-6 * theirs);
        }
    }
}

#[test]
fn the_fitted_section_is_a_spline_closed_on_itself() {
    let curve: NurbsCurve = fitted().curve;
    let points = curve.control_points();
    assert_eq!(points[0], points[points.len() - 1]);
}
