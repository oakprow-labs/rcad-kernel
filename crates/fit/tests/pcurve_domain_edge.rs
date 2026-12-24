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
//! What counts as past the edge by rounding only is `64 eps` for each unit of the
//! domain's end that is farther from 0. The case at that, one ulp under and one ulp
//! over are all here. The comparison is `<=`.

use crate::pcurve_boundaries::{plane, range, xy_frame};
use crate::pcurve_fit::{Oblique, Revolved, assert_promise, limits, true_error, upright};
use crate::support::Random;
use fit::{FitError, PcurveFit, fit_pcurve};
use geometry::{
    Curve, Curve2, Cylinder, Ellipse, GeometryError, Line, ParameterRange, Plane, Point2, Point3,
    Surface,
};
use numeric::Tolerance;
use nurbs::{AngleMap, KnotVector, MAX_DEGREE, NurbsCurve, NurbsCurve2, NurbsSurface};
use std::f64::consts::{PI, TAU};

// ---- helpers ----

fn bits(p: Point2) -> [u64; 2] {
    [p.u.to_bits(), p.v.to_bits()]
}

/// Where the geometric check of a body samples an edge: the ends of each piece
/// between two breaks of the curve or of the p-curve, and 15 points between them
/// (`Body::GEOMETRY_SAMPLES_PER_PIECE` steps).
fn checked_at(curve: &dyn Curve, pcurve: &NurbsCurve2) -> Vec<f64> {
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
fn assert_fits_along_the_edge(what: &str, curve: &NurbsCurve, surface: &Plane, degree: usize) {
    let map = |t: f64| {
        let p = curve.evaluate(t).unwrap();
        Point2::new(p.x, p.y)
    };
    let limits = limits(1e-2).with_degree(degree);
    let fit = fit_pcurve(curve, surface, Some(&map), limits)
        .unwrap_or_else(|error| panic!("{what}: {error}"));
    assert!(fit.bound <= 1e-2, "{what}");
    assert_stays_on(what, curve, surface, &map, &fit);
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

/// The straight edge of the plane `z = 0` from `a` to `b`, fitted at degree 1 with at
/// most `knots` interior knots, and the knots it has.
fn fit_straight(surface: &Plane, a: Point2, b: Point2, knots: usize) -> (Line, PcurveFit) {
    let [from, to] = [a, b].map(|p| Point3::new(p.u, p.v, 0.0));
    let line = Line::between(from, to, Tolerance::default()).unwrap();
    let map = straight(a, b, line.domain().end());
    let limits = limits(1e-6).with_degree(1).with_max_interior_knots(knots);
    let fit = fit_pcurve(&line, surface, Some(&map), limits).unwrap();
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

/// A straight p-curve of degree 1 has no control point between its ends that could be
/// moved inside, and blending two equal end values rounds. So it is given one, by a
/// knot in the middle.
#[test]
fn a_straight_p_curve_along_the_edge_is_given_a_point_to_hold_inside() {
    let mut random = Random::new(0x1e55);
    let mut pair = || {
        let start = random.between(-20.0, 20.0);
        (start, start + random.between(0.5, 30.0))
    };
    for _ in 0..200 {
        let (u, v) = (pair(), pair());
        let surface = plane(u, v);
        let corners = [(u.0, v.0), (u.1, v.0), (u.1, v.1), (u.0, v.1)];
        let corners = corners.map(|(u, v)| Point2::new(u, v));
        for i in 0..4 {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let (line, fit) = fit_straight(&surface, a, b, 1);
            let what = format!("side {i} of {u:?} by {v:?}");
            let map = straight(a, b, line.domain().end());
            assert_stays_on(&what, &line, &surface, &map, &fit);
            assert_eq!(fit.curve.breaks(), [line.domain().end() / 2.0], "{what}");
            assert!(fit.bound < 1e-11, "{what}: {}", fit.bound);
        }
    }
}

/// One that is away from the edge needs none, and neither does one at 0, which does
/// not round. The limit on knots comes first: without one there is no point to move.
#[test]
fn a_straight_p_curve_has_no_knot_that_it_does_not_need_or_may_not_have() {
    let surface = plane((0.0, 7.3), (-3.0, 25.4));
    let at = Point2::new;
    for (a, b, allowed) in [
        (at(1.0, 0.1), at(7.0, 25.0), 1),
        (at(7.3, 0.1), at(1.0, 25.4), 1),
        (at(0.0, 0.1), at(0.0, 25.0), 1),
        (at(7.3, 0.1), at(7.3, 25.0), 0),
    ] {
        let (_, fit) = fit_straight(&surface, a, b, allowed);
        assert_eq!(fit.curve.control_points(), [a, b]);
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
    match &fit {
        Ok(fit) => assert_stays_on(&what, &edge.ellipse, &surface, &map, fit),
        Err(error) => assert!(
            matches!(
                error,
                FitError::Geometry(GeometryError::ParameterOutOfDomain { .. })
            ),
            "{what}: {error}"
        ),
    }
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

/// Both would come back outside at a point that the check takes, which is no sample. More
/// samples put the first inside, but not the second.
#[test]
fn a_p_curve_outside_where_the_map_is_too_is_fitted_to_more_samples_or_refused() {
    let mended = fit_cut_past_the_edge((1.8, 2.9), 1e-4, 5);
    assert!(mended.is_ok(), "{mended:?}");
    let refused = fit_cut_past_the_edge((2.0, 1.7), 1e-4, 2);
    assert!(refused.is_err(), "{refused:?}");
}

// ---- past the edge ----

/// `S(u, v) = (2 u, 3 v, 0)`, so that a step in `u` counts double in space and one in
/// `v` three times.
fn stretched(u: (f64, f64), v: (f64, f64)) -> NurbsSurface {
    let knots = |(a, b)| KnotVector::new(1, vec![a, a, b, b]).unwrap();
    let corner = |u: f64, v: f64| Point3::new(2.0 * u, 3.0 * v, 0.0);
    let net = [(u.0, v.0), (u.0, v.1), (u.1, v.0), (u.1, v.1)].map(|(u, v)| corner(u, v));
    NurbsSurface::new(knots(u), knots(v), net.to_vec(), vec![1.0; 4]).unwrap()
}

/// The fit of a straight line whose ends are at `edge` in one coordinate, `u` if
/// `across_u` and else `v`, and at 0 and 8 in the other. The ends of the map are at
/// `mapped` instead of `edge`. The p-curve is of degree 1 without knots, so it is the
/// straight line between those. The samples are eighths of whole numbers, so nothing
/// rounds where a coordinate has a few digits to spare.
fn fit_past(
    across_u: bool,
    domain: (f64, f64),
    edge: [f64; 2],
    mapped: [f64; 2],
) -> Result<PcurveFit, FitError> {
    let place = |across: f64, along: f64| match across_u {
        true => Point2::new(across, along),
        false => Point2::new(along, across),
    };
    let whole = (0.0, 8.0);
    let surface = match across_u {
        true => stretched(domain, whole),
        false => stretched(whole, domain),
    };
    let ends = [place(edge[0], 0.0), place(edge[1], 8.0)];
    let curve = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 8.0, 8.0]).unwrap(),
        ends.map(|p| Point3::new(2.0 * p.u, 3.0 * p.v, 0.0))
            .to_vec(),
        vec![1.0; 2],
    )
    .unwrap();
    let map = |t: f64| place(mapped[0] + (mapped[1] - mapped[0]) * (t / 8.0), t);
    let limits = limits(1e-3).with_degree(1).with_max_interior_knots(0);
    let fit = fit_pcurve(&curve, &surface, Some(&map), limits)?;
    // The ends are as the map gave them, though they are past the edge.
    let points: Vec<[u64; 2]> = fit
        .curve
        .control_points()
        .iter()
        .copied()
        .map(bits)
        .collect();
    assert_eq!(points, [bits(map(0.0)), bits(map(8.0))]);
    Ok(fit)
}

/// The end of the domain that is farther from 0 is 4, or -4, in each of these, so
/// `64 eps` of it is `2^-44`, which is also exact beside 4. A point that far out is
/// taken on the edge, and one ulp further out it is an error (`<=`).
#[test]
fn a_map_past_the_edge_is_on_it_up_to_64_ulps() {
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
        for (across_u, rate) in [(true, 2.0), (false, 3.0)] {
            let fit = |mapped| fit_past(across_u, domain, [edge; 2], [mapped; 2]);
            let on_edge = fit(edge).unwrap();
            for mapped in [under, past] {
                // The bound counts the way from the edge, at the surface's speed.
                let raised = fit(mapped).unwrap().bound - on_edge.bound;
                let expected = rate * (mapped - edge).abs();
                assert!(
                    (raised / expected - 1.0).abs() < 1e-3,
                    "{edge} of {domain:?}: raised by {raised:e}, not {expected:e}"
                );
            }
            let error = GeometryError::ParameterOutOfDomain {
                parameter: over,
                domain: range(domain.0, domain.1),
            };
            assert_eq!(fit(over), Err(FitError::Geometry(error)));
        }
    }
}

/// The path ends at the edge at 4 and comes from 3, or the other way round, and the
/// map is `2^-44` past the edge at that end only. The p-curve is 7/8 as far off its
/// curve at the next sample, and no less is missed at the end itself.
#[test]
fn a_map_past_the_edge_at_one_end_raises_the_bound_there() {
    let past = 4.0 + 2.0_f64.powi(-44);
    for (edge, mapped) in [([3.0, 4.0], [3.0, past]), ([4.0, 3.0], [past, 3.0])] {
        for (across_u, rate) in [(true, 2.0), (false, 3.0)] {
            let fit = |mapped| fit_past(across_u, (0.0, 4.0), edge, mapped).unwrap().bound;
            let raised = (fit(mapped) - fit(edge)) / (rate * (past - 4.0));
            assert!((raised - 1.0).abs() < 1e-2, "{edge:?}: {raised}");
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
