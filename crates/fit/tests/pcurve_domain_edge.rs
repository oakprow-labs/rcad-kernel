//! `fit_pcurve` along an edge of the surface's domain, just past it, and across the
//! seam of a cylinder.
//!
//! The geometric check of a body evaluates the surface at an edge's p-curve, and a
//! point one ulp outside the domain is a fault there. Rounding is enough to put one
//! there where the edge runs along the domain's own, and the error of the fit is where
//! the edge only touches it. `checked_at` gives the parameters that the check samples.
//! A body that is checked with such an edge is in `topology`, in
//! `crates/topology/tests/fitted_pcurve_on_the_edge.rs`.
//!
//! Whatever comes back is inside at every point that the check samples, exactly.
//! `assert_accepted_or_refused` holds each fit to that.
//!
//! Between its ends the map may be past the edge by rounding, which is `64 eps` for each
//! unit of the domain's end that is farther from 0. The case at that, one ulp under and
//! one ulp over are all here. The comparison is `<=`. The two ends must be inside.

use crate::pcurve_boundaries::{plane, range, xy_frame};
use crate::pcurve_fit::{Oblique, Revolved, assert_promise, limits, true_error, upright};
use crate::support::Random;
use geometry::{
    Curve, Curve2, Cylinder, Ellipse, GeometryError, Line, ParameterRange, Plane, Point2, Point3,
    Surface,
};
use numeric::Tolerance;
use nurbs::{AngleMap, KnotVector, MAX_DEGREE, NurbsCurve, NurbsCurve2, NurbsSurface};
use rcad_fit::{FitError, PcurveFit, fit_pcurve};
use std::cell::Cell;
use std::f64::consts::{PI, TAU};

// ---- helpers ----

fn bits(p: Point2) -> [u64; 2] {
    [p.u.to_bits(), p.v.to_bits()]
}

/// Where the geometric check of a body samples an edge: the ends of each piece
/// between two breaks of the curve or of the p-curve, and 15 points between them
/// (`Body::GEOMETRY_SAMPLES_PER_PIECE` steps).
pub(crate) fn checked_at(curve: &dyn Curve, pcurve: &NurbsCurve2) -> Vec<f64> {
    let domain = curve.domain();
    let mut cuts = [curve.breaks(), pcurve.breaks(), vec![domain.end()]].concat();
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut times = vec![domain.start()];
    let mut start = domain.start();
    for end in cuts {
        times.extend((1..16).map(|i| start + (end - start) * (f64::from(i) / 16.0)));
        times.push(end);
        start = end;
    }
    times
}

/// That the check of a body can evaluate the surface at every sample, and that the
/// ends of the p-curve are the map's, bit for bit.
fn assert_stays_on(
    what: &str,
    curve: &dyn Curve,
    surface: &dyn Surface,
    map: &dyn Fn(f64) -> Point2,
    fit: &PcurveFit,
) {
    for t in checked_at(curve, &fit.curve) {
        let uv = fit.curve.point_at(t).unwrap();
        if let Err(error) = surface.evaluate(uv.u, uv.v) {
            panic!("{what}: at {t}: {error}");
        }
    }
    let points = fit.curve.control_points();
    let domain = curve.domain();
    assert_eq!(bits(points[0]), bits(map(domain.start())), "{what}");
    let last = points[points.len() - 1];
    assert_eq!(bits(last), bits(map(domain.end())), "{what}");
}

/// Whether there is a fit. If so, the check of a body takes it, and if not, the reason is
/// a point outside the domain.
fn assert_accepted_or_refused(
    what: &str,
    curve: &dyn Curve,
    surface: &dyn Surface,
    map: &dyn Fn(f64) -> Point2,
    fit: &Result<PcurveFit, FitError>,
) -> bool {
    match fit {
        Ok(fit) => assert_stays_on(what, curve, surface, map, fit),
        Err(error) => assert!(
            matches!(
                error,
                FitError::Geometry(GeometryError::ParameterOutOfDomain { .. })
            ),
            "{what}: {error}"
        ),
    }
    fit.is_ok()
}

// ---- along the edge of the domain ----

/// P4-26a's case: the circle at either end of the profile of a revolved spline,
/// which is an edge of its domain. The end is 0, positive, negative, and far from 0
/// for the length of the domain.
#[test]
fn the_rims_of_a_revolved_spline_stay_inside_its_domain() {
    let cone: (&[f64], &[f64]) = (&[12.0, 8.0], &[0.0, 4.0]);
    let dome: (&[f64], &[f64]) = (&[8.0, 11.0, 10.0], &[0.0, 3.0, 4.0]);
    for v in [
        range(0.0, 3.7),
        range(-3.7, 0.0),
        range(0.3, 7.3),
        range(-7.3, -0.3),
        range(1000.1, 1003.3),
    ] {
        for ((radii, heights), end, request) in [(cone, 2.5, 1e-3), (dome, TAU, 1e-5)] {
            let revolved = Revolved {
                radii,
                heights,
                end,
            };
            let count = radii.len();
            let ends = [vec![v.start(); count], vec![v.end(); count]].concat();
            let unit = revolved.surface();
            let surface = NurbsSurface::new(
                unit.u_knots().clone(),
                KnotVector::new(count - 1, ends).unwrap(),
                unit.control_points().to_vec(),
                unit.weights().to_vec(),
            )
            .unwrap();
            for (rim, edge) in [(0, v.start()), (count - 1, v.end())] {
                let what = format!("{radii:?} over {end}, v = {edge}");
                let (r, height) = (radii[rim], heights[rim]);
                let circle = revolved.circle_of(r, height);
                let angles = AngleMap::from_circle(&circle);
                let map = |t: f64| Point2::new(angles.parameter_at(t).unwrap(), edge);
                let fit = fit_pcurve(&circle, &surface, Some(&map), limits(request))
                    .unwrap_or_else(|error| panic!("{what}: {error}"));
                assert_stays_on(&what, &circle, &surface, &map, &fit);
                let error = true_error(
                    &fit,
                    |t| [r * t.cos(), r * t.sin(), height],
                    |u, w| revolved.point(revolved.arcs(), u, (w - v.start()) / v.length()),
                );
                assert_promise(&what, request, &fit, error);
            }
        }
    }
}

/// The cubic over `domain` along the straight line of the plane `z = 0` at `edge` in
/// one coordinate, `u` if `across_u` and else `v`. In the other it goes from 0 to 10,
/// at an uneven speed, so that its p-curve needs knots.
fn uneven_line(across_u: bool, edge: f64, domain: (f64, f64), weights: [f64; 4]) -> NurbsCurve {
    let point = |along: f64| match across_u {
        true => Point3::new(edge, along, 0.0),
        false => Point3::new(along, edge, 0.0),
    };
    NurbsCurve::new(
        KnotVector::new(3, [[domain.0; 4], [domain.1; 4]].concat()).unwrap(),
        [0.0, 1.0, 4.0, 10.0].map(point).to_vec(),
        weights.to_vec(),
    )
    .unwrap()
}

/// The plane `z = 0` that ends at `edge` in one coordinate, and goes on for `width`
/// from there.
fn plane_that_ends(across_u: bool, edge: f64, width: f64) -> Plane {
    let ends = (edge.min(edge + width), edge.max(edge + width));
    match across_u {
        true => plane(ends, (-1.0, 11.0)),
        false => plane((-1.0, 11.0), ends),
    }
}

/// Fits `curve`, which is on the plane `z = 0`, with its own points as the map and a
/// tolerance of 0.01, and checks that the p-curve stays on `surface`.
fn assert_fits_along_the_edge(
    what: &str,
    curve: &NurbsCurve,
    surface: &Plane,
    degree: usize,
) -> PcurveFit {
    let map = |t: f64| {
        let p = curve.evaluate(t).unwrap();
        Point2::new(p.x, p.y)
    };
    let limits = limits(1e-2).with_degree(degree);
    let fit = fit_pcurve(curve, surface, Some(&map), limits)
        .unwrap_or_else(|error| panic!("{what}: {error}"));
    assert!(fit.bound <= 1e-2, "{what}");
    assert_stays_on(what, curve, surface, &map, &fit);
    fit
}

/// `count` random edges for each of `degrees`, on every side of the domain, over a
/// curve of `spans` equal spans.
fn assert_stays_inside_at_random_edges(
    seed: u64,
    degrees: impl IntoIterator<Item = usize>,
    count: usize,
    spans: u8,
) {
    let mut random = Random::new(seed);
    for degree in degrees {
        for case in 0..count {
            let across_u = case % 2 == 0;
            let side = if case % 4 < 2 { 1.0 } else { -1.0 };
            let sign = if case % 8 < 4 { 1.0 } else { -1.0 };
            let size = [0.01, 10.0, 1000.0][case / 8 % 3];
            let edge = sign * size * random.between(0.5, 1.5);
            let start = random.between(-3.0, 3.0);
            let domain = (start, start + random.between(0.5, 6.5));
            let weights = [1.0, random.between(0.3, 2.3), random.between(0.3, 2.3), 1.0];
            let mut curve = uneven_line(across_u, edge, domain, weights);
            for i in 1..spans {
                let share = f64::from(i) / f64::from(spans);
                let knot = domain.0 + (domain.1 - domain.0) * share;
                curve = curve.insert_knot(knot, 1).unwrap();
            }
            let surface = plane_that_ends(across_u, edge, side * random.between(1.0, 9.0));
            let what = format!("degree {degree}, case {case}, edge {edge}");
            assert_fits_along_the_edge(&what, &curve, &surface, degree);
        }
    }
}

/// A high degree takes more steps to evaluate, and each of them rounds. The map is
/// the curve's own points, which round too, and a fit of a high degree makes that some
/// thousand times larger.
#[test]
fn every_degree_stays_inside_at_random_edges() {
    assert_stays_inside_at_random_edges(0x5eed, 1..=MAX_DEGREE, 24, 1);
}

/// The check samples between the breaks of the curve too, so here the first sample is
/// at 1/160 of the domain, where the p-curve is still close to its end on the edge.
/// With no room left at the edge, about one in 8 of these has a sample outside.
#[test]
fn a_curve_with_a_break_close_to_its_ends_stays_inside() {
    assert_stays_inside_at_random_edges(0xca5e, [3], 400, 10);
}

/// The straight line of the plane `z = 0` along `v = edge`, over `[0, 8]` with a break at a
/// thousandth of that.
fn line_with_a_break_near_its_start(edge: f64) -> NurbsCurve {
    let ends = [0.0, 0.008, 8.0];
    let knots = KnotVector::new(1, [&ends[..1], &ends, &ends[2..]].concat()).unwrap();
    let points = ends.map(|t| Point3::new(t, edge, 0.0)).to_vec();
    NurbsCurve::new(knots, points, vec![1.0; 3]).unwrap()
}

/// The check takes points between the end and the break, where a p-curve hardly moves with
/// its control points. So the room that these leave at the edge is less there than what a
/// high degree rounds by.
#[test]
fn a_break_very_close_to_an_end_leaves_no_degree_outside() {
    for degree in 1..=MAX_DEGREE {
        for tenths in 66..80_u8 {
            let edge = f64::from(tenths) / 10.0;
            let curve = line_with_a_break_near_its_start(edge);
            for width in [5.0, -5.0] {
                let surface = plane_that_ends(false, edge, width);
                let what = format!("degree {degree}, v = {edge}, {width} on");
                assert_fits_along_the_edge(&what, &curve, &surface, degree);
            }
        }
    }
}

/// `64 eps` of 4 is `2^-44`. The path is straight along the edge, so one move of that much
/// takes both of the inner control points away from it, and no second one follows.
#[test]
fn a_p_curve_that_one_move_puts_inside_is_not_moved_again() {
    for across_u in [true, false] {
        let (line, surface) = line_across(across_u, (1.0, 4.0), [4.0; 2]);
        let map = |t: f64| place(across_u, 4.0, t);
        let fit = fit_pcurve(&line, &surface, Some(&map), limits(1e-3)).unwrap();
        let points = fit.curve.control_points().iter();
        let across: Vec<f64> = points.map(|p| if across_u { p.u } else { p.v }).collect();
        let held = 4.0 - 2.0_f64.powi(-44);
        assert_eq!(across, [4.0, held, held, 4.0]);
    }
}

/// After one move of its control points the first of these is still an ulp outside, and the
/// others are after two. Three are made before the p-curve is fitted to more samples.
#[test]
fn a_p_curve_beside_a_break_is_moved_again_before_it_is_fitted_again() {
    let edge = 5.6;
    let curve = line_with_a_break_near_its_start(edge);
    let surface = plane_that_ends(false, edge, -5.0);
    for degree in [7, 16, 18] {
        let what = format!("degree {degree}");
        let fit = assert_fits_along_the_edge(&what, &curve, &surface, degree);
        assert_eq!(fit.samples, 2 * degree.max(8) + 1, "{what}");
    }
}

/// Rounding is relative to the value, so on an edge at 0 a p-curve that is 0 needs
/// no room, and stays 0 all along.
#[test]
fn a_path_along_an_edge_at_zero_is_zero() {
    for width in [5.0, -5.0] {
        let curve = uneven_line(false, 0.0, (0.0, 1.0), [1.0, 0.5, 2.0, 1.0]);
        let surface = plane_that_ends(false, 0.0, width);
        let map = |t: f64| Point2::new(curve.evaluate(t).unwrap().x, 0.0);
        let fit = fit_pcurve(&curve, &surface, Some(&map), limits(1e-5)).unwrap();
        assert_stays_on("v = 0", &curve, &surface, &map, &fit);
        assert!(fit.curve.control_points().iter().all(|p| p.v == 0.0));
    }
}

/// The map is off by up to 2 ulps on either side of the edge between the ends, as one
/// that is worked out from points in space is. The edge at 0 has no ulp to speak of,
/// so there it is off by those of the other end of the domain.
#[test]
fn a_map_that_rounds_to_either_side_of_the_edge_is_held_inside() {
    for (edge, width) in [
        (3.7, -5.0),
        (0.3, 5.0),
        (-3.7, 5.0),
        (0.0, 5.0),
        (0.0, -5.0),
    ] {
        for (degree, request) in [(1, 1e-2), (3, 1e-5), (9, 1e-5), (MAX_DEGREE, 1e-2)] {
            let what = format!("v = {edge}, {width} on, degree {degree}");
            let curve = uneven_line(false, edge, (0.0, 1.0), [1.0, 0.5, 2.0, 1.0]);
            let surface = plane_that_ends(false, edge, width);
            let size = edge.abs().max((edge + width).abs());
            let map = |t: f64| {
                let off = match t {
                    0.0 | 1.0 => 0.0,
                    _ => 2.0 * f64::EPSILON * size * (1e4 * t).sin(),
                };
                Point2::new(curve.evaluate(t).unwrap().x, edge + off)
            };
            let limits = limits(request).with_degree(degree);
            let fit = fit_pcurve(&curve, &surface, Some(&map), limits)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_stays_on(&what, &curve, &surface, &map, &fit);
        }
    }
}

/// The map is off to either side of the edge by up to `times` 64 of the ulps of the farther
/// end of the domain, and exact at its own ends. Under 1 that is rounding, and all of these
/// are fitted. Over it the p-curve is held inside only where the map is close enough. It can
/// come out just outside elsewhere, by less than what counts as rounding, and the check of a
/// body refuses that too.
#[test]
fn a_map_off_by_more_than_rounding_gives_no_p_curve_that_the_check_refuses() {
    let mut random = Random::new(0x01f5);
    for times in [0.98, 1.1, 1.3, 1.6, 3.0, 16.0] {
        let (mut fitted, count) = (0, 60);
        for case in 0..count {
            let edge = random.between(0.5, 900.0) * if case % 2 == 0 { 1.0 } else { -1.0 };
            let width = random.between(0.5, 900.0) * if case % 4 < 2 { 1.0 } else { -1.0 };
            let domain = (edge.min(edge + width), edge.max(edge + width));
            let size = domain.0.abs().max(domain.1.abs());
            let across_u = case % 8 < 4;
            let (line, surface) = line_across(across_u, domain, [edge; 2]);
            let (speed, turn) = (random.between(0.1, 40.0), random.between(0.0, 6.0));
            let map = |t: f64| {
                let off = match t {
                    0.0 | 8.0 => 0.0,
                    _ => times * 64.0 * f64::EPSILON * size * (speed * t + turn).sin(),
                };
                place(across_u, edge + off, t)
            };
            let limits = limits(1e-3)
                .with_degree([3, 5, 7][case % 3])
                .with_max_samples(1_000);
            let what = format!("{times} at {edge} of {domain:?}, case {case}");
            let fit = fit_pcurve(&line, &surface, Some(&map), limits);
            if assert_accepted_or_refused(&what, &line, &surface, &map, &fit) {
                fitted += 1;
            }
        }
        match times {
            0.98 => assert_eq!(fitted, count),
            16.0 => assert!(0 < fitted && fitted < count, "{fitted}"),
            _ => assert!(fitted > 0, "{times}"),
        }
    }
}

/// Rounding at the far end of this domain is more than the way of the path from the edge
/// at 0, but the map is inside, so it stands. The ends of the map are not on the edge.
#[test]
fn a_path_beside_an_edge_is_not_taken_on_it() {
    let (beside, far) = (1e-5, 1e9);
    assert!(beside < 64.0 * f64::EPSILON * far);
    let curve = uneven_line(false, beside, (0.0, 1.0), [1.0, 0.5, 2.0, 1.0]);
    let surface = plane((-1.0, 11.0), (0.0, far));
    let map = |t: f64| Point2::new(curve.evaluate(t).unwrap().x, beside);
    let fit = fit_pcurve(&curve, &surface, Some(&map), limits(1e-6)).unwrap();
    for control in fit.curve.control_points() {
        assert!((control.v - beside).abs() < 1e-18, "{}", control.v);
    }
}

/// The straight edge of the plane `z = 0` from `a` to `b`, and its fit at degree 1 with at
/// most `knots` interior knots.
fn fit_straight(
    surface: &Plane,
    a: Point2,
    b: Point2,
    knots: usize,
) -> (Line, Result<PcurveFit, FitError>) {
    let [from, to] = [a, b].map(|p| Point3::new(p.u, p.v, 0.0));
    let line = Line::between(from, to, Tolerance::default()).unwrap();
    let map = straight(a, b, line.domain().end());
    let limits = limits(1e-6).with_degree(1).with_max_interior_knots(knots);
    let fit = fit_pcurve(&line, surface, Some(&map), limits);
    (line, fit)
}

/// The straight path from `a` to `b` over `[0, end]`, exact at both.
fn straight(a: Point2, b: Point2, end: f64) -> impl Fn(f64) -> Point2 {
    move |t| {
        let share = t / end;
        let blend = |a: f64, b: f64| a * (1.0 - share) + b * share;
        Point2::new(blend(a.u, b.u), blend(a.v, b.v))
    }
}

/// Calls `check` with 200 random rectangles, as planes that end there, and the two ends of
/// each of their sides.
fn each_side_of_random_rectangles(mut check: impl FnMut(&str, &Plane, Point2, Point2)) {
    let mut random = Random::new(0x1e55);
    let mut pair = || {
        let start = random.between(-20.0, 20.0);
        (start, start + random.between(0.5, 30.0))
    };
    for _ in 0..200 {
        let (u, v) = (pair(), pair());
        let corners = [(u.0, v.0), (u.1, v.0), (u.1, v.1), (u.0, v.1)];
        let corners = corners.map(|(u, v)| Point2::new(u, v));
        for i in 0..4 {
            let what = format!("side {i} of {u:?} by {v:?}");
            check(&what, &plane(u, v), corners[i], corners[(i + 1) % 4]);
        }
    }
}

/// A straight p-curve of degree 1 has no control point between its ends that could be
/// moved inside, and blending two equal end values rounds. So it is given one, by a
/// knot in the middle.
#[test]
fn a_straight_p_curve_along_the_edge_is_given_a_point_to_hold_inside() {
    each_side_of_random_rectangles(|what, surface, a, b| {
        let (line, fit) = fit_straight(surface, a, b, 1);
        let fit = fit.unwrap_or_else(|error| panic!("{what}: {error}"));
        let map = straight(a, b, line.domain().end());
        assert_stays_on(what, &line, surface, &map, &fit);
        assert_eq!(fit.curve.breaks(), [line.domain().end() / 2.0], "{what}");
        assert!(fit.bound < 1e-11, "{what}: {}", fit.bound);
    });
}

/// Without a knot it stays the line between its ends. If that rounds past the edge where the
/// check looks, no samples mend it.
#[test]
fn a_straight_p_curve_that_may_have_no_knot_is_refused_if_it_rounds_past_the_edge() {
    let (mut fitted, mut refused) = (0, 0);
    each_side_of_random_rectangles(|what, surface, a, b| {
        let (line, fit) = fit_straight(surface, a, b, 0);
        let map = straight(a, b, line.domain().end());
        if assert_accepted_or_refused(what, &line, surface, &map, &fit) {
            assert_eq!(fit.unwrap().curve.control_points(), [a, b], "{what}");
            fitted += 1;
        } else {
            refused += 1;
        }
    });
    assert!(fitted > 0 && refused > 0, "{fitted} fitted, {refused} not");
}

/// One that is away from the edge needs none, and neither does one at 0, which does
/// not round.
#[test]
fn a_straight_p_curve_has_no_knot_that_it_does_not_need() {
    let surface = plane((0.0, 7.3), (-3.0, 25.4));
    let at = Point2::new;
    for (a, b) in [
        (at(1.0, 0.1), at(7.0, 25.0)),
        (at(7.3, 0.1), at(1.0, 25.4)),
        (at(0.0, 0.1), at(0.0, 25.0)),
    ] {
        let (_, fit) = fit_straight(&surface, a, b, 1);
        assert_eq!(fit.unwrap().curve.control_points(), [a, b]);
    }
}

/// The straight line up a cylinder where its angle ends, at a whole turn.
#[test]
fn the_line_of_a_cylinder_at_a_whole_turn_stays_inside_its_domain() {
    let heights = range(0.0, 12.8);
    let turn = ParameterRange::FULL_TURN;
    let cylinder = Cylinder::new(upright(0.0), 10.0, turn, heights, Tolerance::default()).unwrap();
    let ends = [0.0, 12.8].map(|v| cylinder.evaluate(TAU, v).unwrap());
    let line = Line::between(ends[0], ends[1], Tolerance::default()).unwrap();
    let map = |t: f64| Point2::new(TAU, t);
    let limits = limits(1e-6).with_degree(1);
    let fit = fit_pcurve(&line, &cylinder, Some(&map), limits).unwrap();
    assert_stays_on("u = 2 pi", &line, &cylinder, &map, &fit);
}

// ---- touching the edge of the domain ----

/// The oblique ellipse on a cylinder that is just as high, or starts at the ellipse's
/// lowest point. The fit is off there by its own error, to either side, and the check
/// samples the p-curve there, since it is in the middle of the domain. The third is on
/// a cylinder that ends in both.
#[test]
fn an_oblique_ellipse_that_touches_the_edge_of_the_domain_stays_inside() {
    let r = 10.0;
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    for degrees in [20.0, 30.0, 45.0, 60.0] {
        for (middle, half) in [(PI, PI), (TAU, PI), (PI, 1.3), (TAU, 2.0)] {
            let domain = range(middle - half, middle + half);
            let edge = Oblique::new(r, degrees, domain);
            let map = |t: f64| edge.path(t);
            let (low, high) = (map(PI).v, map(TAU).v);
            for heights in [(low, high + 1.0), (low - 1.0, high), (low, high)] {
                let heights = range(heights.0, heights.1);
                let surface = Cylinder::new(upright(0.0), r, domain, heights, fine).unwrap();
                for (degree, request) in [
                    (2, 1e-3),
                    (3, 1e-3),
                    (3, 1e-6),
                    (4, 1e-5),
                    (5, 1e-3),
                    (5, 1e-6),
                    (7, 1e-6),
                ] {
                    let what = format!(
                        "{degrees} degrees over {domain:?} in {heights:?}, \
                         degree {degree}, {request:e}"
                    );
                    let limits = limits(request).with_degree(degree);
                    let fit = fit_pcurve(&edge.ellipse, &surface, Some(&map), limits)
                        .unwrap_or_else(|error| panic!("{what}: {error}"));
                    assert_stays_on(&what, &edge.ellipse, &surface, &map, &fit);
                    assert_promise(&what, request, &fit, edge.true_error(&fit));
                }
            }
        }
    }
}

/// Here the path touches the edge anywhere in the domain, so mostly not at a sample of
/// the fit. The check can still take a point close to that, where the p-curve is outside
/// by a part of the fit's error: in about one of 15 of these if only the samples are held
/// inside.
#[test]
fn a_path_that_touches_the_edge_between_samples_stays_inside() {
    let (r, degrees) = (10.0, 45.0);
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let mut random = Random::new(0x70c4);
    for case in 0..100 {
        let touch = if case % 2 == 0 { PI } else { TAU };
        let domain = range(
            touch - random.between(0.1, 3.1),
            touch + random.between(0.1, 3.1),
        );
        let edge = Oblique::new(r, degrees, domain);
        let map = |t: f64| edge.path(t);
        let heights = range(map(PI).v, map(TAU).v);
        let surface = Cylinder::new(upright(0.0), r, domain, heights, fine).unwrap();
        for (degree, request) in [(2, 1e-2), (3, 1e-2), (4, 1e-3), (5, 1e-3)] {
            let what = format!("over {domain:?}, degree {degree}, {request:e}");
            let limits = limits(request).with_degree(degree);
            let fit = fit_pcurve(&edge.ellipse, &surface, Some(&map), limits)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_stays_on(&what, &edge.ellipse, &surface, &map, &fit);
            assert_promise(&what, request, &fit, edge.true_error(&fit));
        }
    }
}

/// Here the path touches the edge at one of the first samples of the fit. The check does
/// not look there once the p-curve has knots, which move its steps. The p-curve is outside
/// there by a part of the fit's error, and that is an error at a sample. So it is held
/// inside at the samples too.
#[test]
fn a_path_that_touches_the_edge_at_a_sample_stays_inside() {
    let (r, degrees, width) = (10.0, 45.0, 2.0);
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    for touch in 1..8 {
        let start = PI - width * f64::from(touch) / 8.0;
        let domain = range(start, start + width);
        let edge = Oblique::new(r, degrees, domain);
        let map = |t: f64| edge.path(t);
        let heights = range(map(PI).v, 20.0);
        let surface = Cylinder::new(upright(0.0), r, domain, heights, fine).unwrap();
        for (degree, request) in [(3, 1e-1), (4, 1e-4), (5, 1e-2), (5, 1e-3), (6, 1e-4)] {
            let what = format!("at {touch}/8, degree {degree}, {request:e}");
            let limits = limits(request).with_degree(degree);
            let fit = fit_pcurve(&edge.ellipse, &surface, Some(&map), limits)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_stays_on(&what, &edge.ellipse, &surface, &map, &fit);
            assert_promise(&what, request, &fit, edge.true_error(&fit));
        }
    }
}

/// An ellipse on the plane that is just its box touches all four edges, in `u` and in
/// `v`. The first turn starts on one of them, and the second between two.
#[test]
fn an_ellipse_in_its_own_box_stays_inside() {
    let (a, b) = (7.3, 3.1);
    let surface = plane((-a, a), (-b, b));
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let map = |t: f64| Point2::new(a * t.cos(), b * t.sin());
    for start in [0.0, PI / 4.0] {
        let ellipse = Ellipse::new(xy_frame(), a, b, range(start, start + TAU), fine).unwrap();
        for (degree, request) in [(3, 1e-3), (3, 1e-6), (5, 1e-6), (7, 1e-6)] {
            let what = format!("from {start}, degree {degree}, {request:e}");
            let limits = limits(request).with_degree(degree);
            let fit = fit_pcurve(&ellipse, &surface, Some(&map), limits)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_stays_on(&what, &ellipse, &surface, &map, &fit);
            let on_plane = |u: f64, v: f64| [u, v, 0.0];
            let on_ellipse = |t: f64| [a * t.cos(), b * t.sin(), 0.0];
            assert_promise(&what, request, &fit, true_error(&fit, on_ellipse, on_plane));
        }
    }
}

/// Only the error of the fit is mended, not that of the map. Here the map itself is
/// a billionth past the edge at the lowest point, which is less than the tolerance.
#[test]
fn a_map_that_passes_the_edge_where_it_should_touch_it_is_still_an_error() {
    let edge = Oblique::new(10.0, 45.0, ParameterRange::FULL_TURN);
    let map = |t: f64| edge.path(t);
    let heights = range(map(PI).v + 1e-9, 20.0);
    let turn = ParameterRange::FULL_TURN;
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let surface = Cylinder::new(upright(0.0), 10.0, turn, heights, fine).unwrap();
    for degree in [3, 5] {
        let limits = limits(1e-3).with_degree(degree);
        let fit = fit_pcurve(&edge.ellipse, &surface, Some(&map), limits);
        assert!(
            matches!(
                fit,
                Err(FitError::Geometry(
                    GeometryError::ParameterOutOfDomain { .. }
                ))
            ),
            "degree {degree}: {fit:?}"
        );
    }
}

/// The fit of an oblique ellipse from `before` its lowest point to `after` it, on a
/// cylinder that starts `past` above that point. The map is outside for a short way, and
/// the p-curve is not moved there. If one comes back, the check of a body takes it, and
/// if not, that is for a point outside the domain.
fn fit_cut_past_the_edge(
    (before, after): (f64, f64),
    past: f64,
    degree: usize,
) -> Result<PcurveFit, FitError> {
    let domain = range(PI - before, PI + after);
    let edge = Oblique::new(10.0, 45.0, domain);
    let map = |t: f64| edge.path(t);
    let heights = range(map(PI).v + past, 20.0);
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let surface = Cylinder::new(upright(0.0), 10.0, domain, heights, fine).unwrap();
    let limits = limits(1e-3).with_degree(degree);
    let fit = fit_pcurve(&edge.ellipse, &surface, Some(&map), limits);
    let what = format!("{past:e} past over {domain:?}, degree {degree}");
    assert_accepted_or_refused(&what, &edge.ellipse, &surface, &map, &fit);
    fit
}

#[test]
fn a_map_past_the_edge_between_samples_gives_no_p_curve_that_the_check_refuses() {
    let mut random = Random::new(0xfa57);
    for _ in 0..20 {
        let around = (random.between(0.1, 3.1), random.between(0.1, 3.1));
        for past in [1e-6, 1e-4] {
            for degree in [2, 3, 5] {
                let _ = fit_cut_past_the_edge(around, past, degree);
            }
        }
    }
}

/// Both would come back outside at a point that the check takes, which is no sample. The
/// map is outside there too.
///
/// - More samples give the first other knots, so the check takes other points, and the
///   p-curve is inside at all of them.
/// - The second has one knot, in the middle, in every round. So the check always takes the
///   point at 25/32 of the domain, and in the third round that is a sample.
///
/// The maths library decides the last bits of a fit, so no choice in these two may be close.
/// At every point looked at, the p-curve and the map are more than 3e-5 inside or outside.
/// The sample that gets a knot has an error at least 1% above that of the next one that
/// would put it elsewhere, and each error and bound is at least 0.1% from its limit.
#[test]
fn a_p_curve_outside_where_the_map_is_too_is_fitted_to_more_samples_or_refused() {
    let mended = fit_cut_past_the_edge((1.8, 2.9), 1e-4, 5);
    assert!(mended.is_ok(), "{mended:?}");
    let refused = fit_cut_past_the_edge((0.7, 0.2), 1e-4, 4);
    assert!(refused.is_err(), "{refused:?}");
}

// ---- past the edge ----

/// The point at `across` in one coordinate, `u` if `across_u` and else `v`, and at `along`
/// in the other.
fn place(across_u: bool, across: f64, along: f64) -> Point2 {
    match across_u {
        true => Point2::new(across, along),
        false => Point2::new(along, across),
    }
}

/// The straight line on the plane `z = 0` over `[0, 8]`, from `ends[0]` to `ends[1]` in one
/// coordinate and from 0 to 8 in the other. The plane is over `domain` in the first, and
/// goes on past the line in the second. The first samples are the whole numbers, and the
/// check takes the halves too.
fn line_across(across_u: bool, domain: (f64, f64), ends: [f64; 2]) -> (NurbsCurve, Plane) {
    let points = [(ends[0], 0.0), (ends[1], 8.0)].map(|(across, along)| {
        let p = place(across_u, across, along);
        Point3::new(p.u, p.v, 0.0)
    });
    let knots = KnotVector::new(1, vec![0.0, 0.0, 8.0, 8.0]).unwrap();
    let curve = NurbsCurve::new(knots, points.to_vec(), vec![1.0; 2]).unwrap();
    let surface = match across_u {
        true => plane(domain, (-1.0, 9.0)),
        false => plane((-1.0, 9.0), domain),
    };
    (curve, surface)
}

/// The end of the domain that is farther from 0 is 4, or -4, in each of these, so
/// `64 eps` of it is `2^-44`, which is also exact beside 4. The map is on the edge at its
/// two ends and past it by this much between them. That far out the p-curve is held
/// inside, and one ulp further out it is not (`<=`).
#[test]
fn a_map_past_the_edge_between_its_ends_is_held_inside_up_to_64_ulps() {
    let most = 2.0_f64.powi(-44);
    for (domain, edge) in [
        ((-1.0, 4.0), 4.0),
        ((0.0, 4.0), 0.0),
        ((-4.0, 1.0), -4.0),
        ((-4.0, 0.0), 0.0),
        ((-2.0, 4.0), -2.0),
    ] {
        let (past, under, over): (f64, f64, f64) = if edge == domain.1 {
            let past: f64 = edge + most;
            (past, past.next_down(), past.next_up())
        } else {
            let past: f64 = edge - most;
            (past, past.next_up(), past.next_down())
        };
        for across_u in [true, false] {
            let (line, surface) = line_across(across_u, domain, [edge; 2]);
            for (mapped, held) in [(under, true), (past, true), (over, false)] {
                let what = format!("{mapped} for {edge} of {domain:?}");
                let map = |t: f64| match t {
                    0.0 | 8.0 => place(across_u, edge, t),
                    _ => place(across_u, mapped, t),
                };
                let fit = fit_pcurve(&line, &surface, Some(&map), limits(1e-3));
                let fitted = assert_accepted_or_refused(&what, &line, &surface, &map, &fit);
                assert_eq!(fitted, held, "{what}");
            }
        }
    }
}

/// The first and the last control point are the map's, so nothing brings them inside, and
/// the check of a body is exact there too. The path comes from the edge or goes to it. No
/// sample is of use, so the map is asked for the first 9 only.
#[test]
fn an_end_of_the_map_one_ulp_past_the_edge_is_an_error() {
    for (domain, edge) in [
        ((1.0, 4.0), 4.0_f64),
        ((-4.0, -1.0), -4.0),
        ((0.0, 3.0), 0.0),
        ((-3.0, 0.0), 0.0),
    ] {
        let inner = (domain.0 + domain.1) / 2.0;
        let (inside, outside) = match edge == domain.1 {
            true => (edge.next_down(), edge.next_up()),
            false => (edge.next_up(), edge.next_down()),
        };
        for (across_u, at_start) in [(true, true), (true, false), (false, true), (false, false)] {
            let order = |end: f64| if at_start { [end, inner] } else { [inner, end] };
            let (line, surface) = line_across(across_u, domain, order(edge));
            for mapped in [inside, edge, outside] {
                let what = format!("{mapped:e} for {edge} of {domain:?}");
                let asked = Cell::new(0);
                let [a, b] = order(mapped);
                let path = straight(place(across_u, a, 0.0), place(across_u, b, 8.0), 8.0);
                let map = |t: f64| {
                    asked.set(asked.get() + 1);
                    path(t)
                };
                let fit = fit_pcurve(&line, &surface, Some(&map), limits(1e-3));
                if mapped == outside {
                    let error = GeometryError::ParameterOutOfDomain {
                        parameter: outside,
                        domain: range(domain.0, domain.1),
                    };
                    assert_eq!(fit, Err(FitError::Geometry(error)), "{what}");
                    assert_eq!(asked.get(), 9, "{what}");
                } else {
                    assert_stays_on(&what, &line, &surface, &map, &fit.unwrap());
                }
            }
        }
    }
}

/// The check takes 2.5, which is no sample. The map is asked there because the p-curve is
/// at the edge, and the error names the next sample. Away from the edge it is not asked.
#[test]
fn a_map_with_no_answer_between_samples_is_an_error_at_the_edge() {
    for across_u in [true, false] {
        for (edge, asked) in [(4.0, true), (3.0, false)] {
            let (line, surface) = line_across(across_u, (1.0, 4.0), [edge; 2]);
            for (across, along) in [
                (f64::NAN, 2.5),
                (f64::INFINITY, 2.5),
                (f64::NEG_INFINITY, 2.5),
                (edge, f64::NAN),
            ] {
                let map = |t: f64| match 2.0 < t && t < 3.0 {
                    true => place(across_u, across, along),
                    false => place(across_u, edge, t),
                };
                let fit = fit_pcurve(&line, &surface, Some(&map), limits(1e-3));
                if asked {
                    assert_eq!(fit, Err(FitError::NonFinitePoint { index: 3 }));
                } else {
                    assert!(fit.is_ok(), "{fit:?}");
                }
            }
        }
    }
}

/// A map that is wrong by far more than rounding, though by less than the tolerance,
/// is not mended.
#[test]
fn a_map_a_billionth_past_the_edge_is_still_an_error() {
    for (edge, width) in [(3.7, -5.0), (0.3, 5.0), (0.0, 5.0)] {
        let past = edge - 1e-9 * f64::signum(width);
        let curve = uneven_line(false, edge, (0.0, 1.0), [1.0; 4]);
        let surface = plane_that_ends(false, edge, width);
        let map = |t: f64| Point2::new(curve.evaluate(t).unwrap().x, past);
        let error = GeometryError::ParameterOutOfDomain {
            parameter: past,
            domain: surface.v_domain(),
        };
        assert_eq!(
            fit_pcurve(&curve, &surface, Some(&map), limits(1e-3)),
            Err(FitError::Geometry(error))
        );
    }
}

/// A path that rises to 0.1 under the edge at 4 has control values over it. They are
/// not past it by rounding, so they stay, and the p-curve is that of a surface that
/// goes on.
#[test]
fn control_points_outside_a_path_that_is_inside_are_not_moved() {
    let height = |t: f64| 3.9 - 0.2 * (t - 4.0) * (t - 4.0);
    // The middle control value of the parabola over [0, 8].
    let middle = 2.0 * height(4.0) - height(0.0);
    let curve = NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 8.0, 8.0, 8.0]).unwrap(),
        vec![
            Point3::new(0.0, height(0.0), 0.0),
            Point3::new(4.0, middle, 0.0),
            Point3::new(8.0, height(8.0), 0.0),
        ],
        vec![1.0; 3],
    )
    .unwrap();
    let map = |t: f64| Point2::new(t, height(t));
    let fit = |top: f64| {
        let surface = plane((-1.0, 9.0), (-1.0, top));
        fit_pcurve(&curve, &surface, Some(&map), limits(1e-6)).unwrap()
    };
    let near = fit(4.0);
    assert!(near.curve.control_points().iter().any(|p| p.v > 4.5));
    assert_eq!(near, fit(100.0));
}

// ---- across the seam of a cylinder ----

/// The oblique ellipse of the plan's oracle, from 5 rad on, so that it crosses the
/// seam of a cylinder over `[0, 2 pi]`. The p-curve is fitted on a cylinder that
/// starts where the ellipse does. It runs on past the seam, and a whole turn back it
/// is on the other cylinder.
#[test]
fn an_oblique_ellipse_across_the_seam_fits_on_a_cylinder_that_starts_with_it() {
    let r = 10.0;
    let heights = range(-20.0, 20.0);
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let over = |u: ParameterRange| Cylinder::new(upright(0.0), r, u, heights, fine).unwrap();
    let whole = over(ParameterRange::FULL_TURN);
    for (start, end) in [(5.0, 8.0), (5.0, 5.0 + TAU), (-1.0, 1.5)] {
        let domain = range(start, end);
        let edge = Oblique::new(r, 45.0, domain);
        let map = |t: f64| edge.path(t);
        for request in [1e-3, 1e-6] {
            let what = format!("from {start} to {end}, {request:e}");
            // The path is outside the domain that ends at the seam.
            assert!(
                matches!(
                    fit_pcurve(&edge.ellipse, &whole, Some(&map), limits(request)),
                    Err(FitError::Geometry(
                        GeometryError::ParameterOutOfDomain { .. }
                    ))
                ),
                "{what}"
            );
            let own = over(domain);
            let fit = fit_pcurve(&edge.ellipse, &own, Some(&map), limits(request))
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_promise(&what, request, &fit, edge.true_error(&fit));
            assert_stays_on(&what, &edge.ellipse, &own, &map, &fit);
            for t in checked_at(&edge.ellipse, &fit.curve) {
                let uv = fit.curve.point_at(t).unwrap();
                let back = whole.evaluate(uv.u.rem_euclid(TAU), uv.v).unwrap();
                let gap = (back - edge.ellipse.evaluate(t).unwrap()).length();
                assert!(gap <= fit.bound, "{what}: {gap:e} at {t}");
            }
        }
    }
}

/// Angles that jump back by a turn at the seam are no path for one p-curve. Nothing
/// joins them up again.
#[test]
fn a_map_that_jumps_at_the_seam_is_refused() {
    let edge = Oblique::new(10.0, 45.0, range(5.0, 8.0));
    let heights = range(-20.0, 20.0);
    let turn = ParameterRange::FULL_TURN;
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let whole = Cylinder::new(upright(0.0), 10.0, turn, heights, fine).unwrap();
    let map = |t: f64| Point2::new(t.rem_euclid(TAU), edge.path(t).v);
    let limits = limits(1e-3).with_max_samples(200);
    let fit = fit_pcurve(&edge.ellipse, &whole, Some(&map), limits);
    assert!(
        matches!(
            fit,
            Err(FitError::ToleranceNotMet { .. } | FitError::PcurveBoundNotMet { .. })
        ),
        "{fit:?}"
    );
}
