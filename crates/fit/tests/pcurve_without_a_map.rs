//! `fit_pcurve` without a map, which works out `(u, v)` itself on a plane and on a
//! cylinder.
//!
//! Oracles:
//!
//! - the plan's: an oblique ellipse on a cylinder, whose exact path is `(t, A cos t)`;
//! - an arc of one polynomial piece that passes most of its way in a small part of its
//!   domain, against the angles of the points that it was made through;
//! - points made from chosen `(u, v)`, for straight edges and for curves on a plane.
//!
//! On a cylinder a point gives `u` only up to whole turns. The right ones keep the path in
//! one piece and inside the domain.

use crate::pcurve_boundaries::{OpaqueSurface, plane, range, tol, x_line};
use crate::pcurve_domain_edge::checked_at;
use crate::pcurve_fit::{Oblique, Revolved, assert_promise, limits, true_error, upright};
use crate::support::Random;
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, GeometryError, Line, ParameterRange, Plane, Point2,
    Point3, Surface, Vector3,
};
use nurbs::{KnotVector, MAX_DEGREE, NurbsCurve};
use rcad_fit::{FitError, PcurveFit, fit_pcurve, interpolate_curve};
use std::f64::consts::{PI, TAU};

// ---- helpers ----

const WHOLE: ParameterRange = ParameterRange::FULL_TURN;

fn cylinder(r: f64, u: ParameterRange, v: (f64, f64)) -> Cylinder {
    Cylinder::new(upright(0.0), r, u, range(v.0, v.1), tol()).unwrap()
}

fn fit(curve: &dyn Curve, surface: &dyn Surface, request: f64) -> Result<PcurveFit, FitError> {
    fit_pcurve(curve, surface, None, limits(request))
}

/// The `(u, v)` at the two ends.
fn ends(fit: &PcurveFit) -> [Point2; 2] {
    let points = fit.curve.control_points();
    [points[0], points[points.len() - 1]]
}

fn assert_near(what: &str, found: Point2, expected: Point2, most: f64) {
    let off = (found.u - expected.u)
        .abs()
        .max((found.v - expected.v).abs());
    assert!(off <= most, "{what}: {found:?}, not {expected:?}");
}

/// That the check of a body can evaluate the surface at every sample.
fn assert_inside(what: &str, curve: &dyn Curve, surface: &dyn Surface, fit: &PcurveFit) {
    for t in checked_at(curve, &fit.curve) {
        let uv = fit.curve.point_at(t).unwrap();
        if let Err(error) = surface.evaluate(uv.u, uv.v) {
            panic!("{what}: at {t}: {error}");
        }
    }
}

fn assert_outside(what: &str, fit: &Result<PcurveFit, FitError>) {
    assert!(
        matches!(
            fit,
            Err(FitError::Geometry(
                GeometryError::ParameterOutOfDomain { .. }
            ))
        ),
        "{what}: {fit:?}"
    );
}

/// The line from the point of `surface` at `a` to that at `b`.
fn chord(surface: &dyn Surface, a: Point2, b: Point2) -> Line {
    let [from, to] = [a, b].map(|p| surface.evaluate(p.u, p.v).unwrap());
    Line::between(from, to, tol()).unwrap()
}

/// `curve` turned round, so that it runs the other way over the same angles.
fn backwards(circle: &Circle) -> Circle {
    let (start, end) = (circle.domain().start(), circle.domain().end());
    let frame = circle.frame();
    let (sin, cos) = (start + end).sin_cos();
    let x = frame.x_axis() * cos + frame.y_axis() * sin;
    let frame = Frame::new(frame.origin(), frame.z_axis() * -1.0, x, tol()).unwrap();
    Circle::new(frame, circle.radius(), circle.domain(), tol()).unwrap()
}

// ---- on a cylinder ----

#[test]
fn an_oblique_ellipse_follows_its_exact_path() {
    for degrees in [30.0, 45.0, 60.0] {
        for domain in [WHOLE, range(0.4, 5.1), range(-2.0, 3.0)] {
            let edge = Oblique::new(10.0, degrees, domain);
            let surface = cylinder(10.0, domain, (-20.0, 20.0));
            for request in [1e-3, 1e-5, 1e-7] {
                let what = format!("{degrees} degrees over {domain:?}, {request:e}");
                let fit = fit(&edge.ellipse, &surface, request)
                    .unwrap_or_else(|error| panic!("{what}: {error}"));
                assert_promise(&what, request, &fit, edge.true_error(&fit));
                for t in checked_at(&edge.ellipse, &fit.curve) {
                    let uv = fit.curve.point_at(t).unwrap();
                    assert_near(&what, uv, edge.path(t), request);
                }
                let expected = [domain.start(), domain.end()].map(|t| edge.path(t));
                for (end, expected) in ends(&fit).into_iter().zip(expected) {
                    assert_near(&what, end, expected, 1e-14 * 20.0);
                }
            }
        }
    }
}

/// The path is on the turn of the domain, whichever that is, and through the angle where
/// `atan2` jumps from pi to -pi.
#[test]
fn the_path_is_on_the_turn_that_the_domain_has() {
    let circle = |a: f64, b: f64| Circle::new(upright(2.0), 10.0, range(a, b), tol()).unwrap();
    for turns in [-1303_i32, -2, -1, 0, 1, 7, 1302] {
        let shift = f64::from(turns) * TAU;
        for (from, to) in [(3.0, 3.4), (0.5, 6.0), (-0.3, 0.2), (-3.0, 3.0)] {
            let surface = cylinder(10.0, range(from + shift, to + shift), (0.0, 5.0));
            let (inner, outer) = (from + 0.01, to - 0.01);
            let arc = circle(inner, outer);
            for (arc, path) in [(arc, [inner, outer]), (backwards(&arc), [outer, inner])] {
                let what = format!("from {} to {}, {turns} turns on", path[0], path[1]);
                let fit = fit(&arc, &surface, 1e-6).unwrap();
                for (end, angle) in ends(&fit).into_iter().zip(path) {
                    assert_near(&what, end, Point2::new(angle + shift, 2.0), 1e-11);
                }
            }
        }
    }
}

/// Both ends of a whole turn are the same point. The way that the circle runs says at
/// which end of the domain the path starts, and the ends are exactly those of the domain.
#[test]
fn a_whole_turn_starts_at_the_end_of_the_domain_that_it_leaves() {
    for start in [0.0, 1.0, -PI, 5.5] {
        let turn = range(start, start + TAU);
        let surface = cylinder(10.0, turn, (0.0, 5.0));
        let circle = Circle::new(upright(2.0), 10.0, turn, tol()).unwrap();
        let (a, b) = (turn.start(), turn.end());
        for (circle, path) in [(circle, [a, b]), (backwards(&circle), [b, a])] {
            let fit = fit(&circle, &surface, 1e-6).unwrap();
            assert_eq!(ends(&fit).map(|p| p.u), path, "from {start}");
            assert_inside("a whole turn", &circle, &surface, &fit);
        }
    }
}

/// A line up the seam is on both ends of the domain, and gets the lower. Beside the seam
/// there is only one place for it.
#[test]
fn a_line_up_the_seam_is_at_the_start_of_the_domain() {
    let surface = cylinder(10.0, WHOLE, (0.0, 5.0));
    for (angle, expected) in [
        (0.0, 0.0),
        (TAU, 0.0),
        (1e-9, 1e-9),
        (-1e-9, TAU - 1e-9),
        (TAU - 1e-9, TAU - 1e-9),
    ] {
        let at = |z: f64| Point3::new(10.0 * angle.cos(), 10.0 * angle.sin(), z);
        let line = Line::between(at(1.0), at(4.0), tol()).unwrap();
        let fit = fit(&line, &surface, 1e-6).unwrap();
        for end in ends(&fit) {
            assert!((end.u - expected).abs() < 1e-14, "{angle}: {}", end.u);
        }
        assert_inside("a line up the seam", &line, &surface, &fit);
    }
}

/// The path of the plan's ellipse from 5 rad to 8 rad has no place on a cylinder that ends
/// at the seam between, in either direction. On one that starts with the path it runs on.
#[test]
fn a_path_across_the_seam_is_refused_unless_the_domain_goes_on() {
    for (start, end) in [(5.0, 8.0), (-1.0, 1.5), (5.0, 5.0 + TAU)] {
        let edge = Oblique::new(10.0, 45.0, range(start, end));
        let what = format!("from {start} to {end}");
        let heights = (-20.0, 20.0);
        assert_outside(
            &what,
            &fit(&edge.ellipse, &cylinder(10.0, WHOLE, heights), 1e-6),
        );
        let own = cylinder(10.0, range(start, end), heights);
        let fit = fit(&edge.ellipse, &own, 1e-6).unwrap();
        assert_promise(&what, 1e-6, &fit, edge.true_error(&fit));
        assert_eq!(ends(&fit).map(|p| p.u), [start, end]);
    }
}

/// An arc from 0.2 rad to 6.2 rad on the cylinder of radius 10, over `[0, 1]`, that goes
/// fast at first: `decay` is how fast it slows down. It is one polynomial through points at
/// Chebyshev's places, and so has no breaks that would put samples closer together. It is
/// off the cylinder by at most 0.04.
struct FastArc {
    decay: f64,
}

impl FastArc {
    const DEGREE: usize = 18;

    fn angle(&self, t: f64) -> f64 {
        0.2 + 6.0 * (-self.decay * t).exp_m1() / (-self.decay).exp_m1()
    }

    fn curve(&self) -> NurbsCurve {
        let mut t = [0.0; Self::DEGREE + 1];
        for (i, t) in t.iter_mut().enumerate() {
            *t = (1.0 - (PI * i as f64 / Self::DEGREE as f64).cos()) / 2.0;
        }
        let point = |a: f64| Point3::new(10.0 * a.cos(), 10.0 * a.sin(), 0.0);
        let points = t.map(|t| point(self.angle(t)));
        interpolate_curve(Self::DEGREE, &t, &points, &[], &[]).unwrap()
    }
}

/// The first two samples are at 0 and 1/8. From one to the other these go half a turn, a
/// little less, a little more, and up to 0.68 of a turn. The nearest way round would be a
/// step back for the last three, and out of the domain.
#[test]
fn an_arc_of_half_a_turn_or_more_between_two_samples_goes_the_right_way_round() {
    // Where 6 rad of it are half a turn at 1/8, but for the last digits.
    let half = 5.908102190044;
    for (decay, turns) in [
        (4.0, 0.3827),
        (half - 0.01, 0.4994),
        (half, 0.5),
        (half + 0.01, 0.5006),
        (8.0, 0.6038),
        (10.0, 0.6814),
    ] {
        let arc = FastArc { decay };
        let step = (arc.angle(0.125) - arc.angle(0.0)) / TAU;
        assert!((step - turns).abs() < 3e-4, "{decay}: {step}");
        let (curve, request) = (arc.curve(), 0.1);
        let surface = cylinder(10.0, WHOLE, (-1.0, 1.0));
        let fit = fit(&curve, &surface, request).unwrap_or_else(|error| panic!("{decay}: {error}"));
        let on_curve = |t: f64| {
            let p = curve.point_at(t).unwrap();
            [p.x, p.y, p.z]
        };
        let error = true_error(&fit, on_curve, |u, v| [10.0 * u.cos(), 10.0 * u.sin(), v]);
        assert!(
            error <= fit.bound && fit.bound <= request,
            "{decay}: {error:e}"
        );
        for t in checked_at(&curve, &fit.curve) {
            let uv = fit.curve.point_at(t).unwrap();
            assert_near("the arc", uv, Point2::new(arc.angle(t), 0.0), 1e-2);
        }
    }
}

/// The request is over the diameter, so that a p-curve that goes round the wrong way would
/// be as good as any other by its error.
#[test]
fn a_request_over_the_size_of_the_cylinder_does_not_change_the_way_round() {
    let arc = FastArc { decay: 10.0 };
    // Both ways round end at an end of this domain.
    let end = arc.angle(1.0);
    let surface = cylinder(10.0, range(end - TAU, end), (-1.0, 1.0));
    let fit = fit(&arc.curve(), &surface, 1e3).unwrap();
    for (end, t) in ends(&fit).into_iter().zip([0.0, 1.0]) {
        assert_near("the arc", end, Point2::new(arc.angle(t), 0.0), 1e-9);
    }
}

/// The line up the seam of a cylinder of radius 10, a cubic of 13 spans, with one bump to
/// `y` in the two control points from `first` on.
fn bumped(first: usize, y: f64) -> NurbsCurve {
    let inner = (1..13).map(f64::from);
    let knots = [0.0; 4].into_iter().chain(inner).chain([13.0; 4]);
    let knots = KnotVector::new(3, knots.collect()).unwrap();
    let points = (0..16).map(|i| {
        let aside = if i == first || i == first + 1 { y } else { 0.0 };
        Point3::new(10.0, aside, i as f64)
    });
    NurbsCurve::new(knots, points.collect(), vec![1.0; 16]).unwrap()
}

/// One quartic piece up the seam that dips below it twice, and is on it at both ends and in
/// the middle.
fn twice_dipped() -> NurbsCurve {
    let knots = KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap();
    let aside = [0.0, -0.25, 1.0 / 3.0, -0.25, 0.0];
    let points = (0..5).map(|i| Point3::new(10.0, aside[i], i as f64));
    NurbsCurve::new(knots, points.collect(), vec![1.0; 5]).unwrap()
}

/// The ends and the middles of the parts of these curves are on the seam, so the rest of the
/// curve has to say on which turn it is. Below the seam, it fits a turn higher only.
#[test]
fn a_path_that_leaves_the_seam_between_the_parts_is_on_the_side_that_it_goes_to() {
    let surface = cylinder(10.0, WHOLE, (-1.0, 41.0));
    let cases = [
        ("first half below", bumped(3, -0.1), TAU),
        ("first half above", bumped(3, 0.1), 0.0),
        ("middle below", bumped(7, -0.1), TAU),
        ("middle above", bumped(7, 0.1), 0.0),
        ("second half below", bumped(11, -0.1), TAU),
        ("second half above", bumped(11, 0.1), 0.0),
        ("twice in one piece", twice_dipped(), TAU),
    ];
    for (what, curve, u) in cases {
        let fit = fit(&curve, &surface, 1e-2).unwrap_or_else(|error| panic!("{what}: {error}"));
        assert!(fit.bound <= 1e-2, "{what}: {}", fit.bound);
        for end in ends(&fit) {
            assert!((end.u - u).abs() < 1e-12, "{what}: {end:?}, not {u}");
        }
        assert_inside(what, &curve, &surface, &fit);
    }
}

/// Such a curve is as far from the cylinder as its axis is, and has no angle there.
#[test]
fn a_curve_that_meets_the_axis_is_refused() {
    let surface = cylinder(10.0, WHOLE, (-5.0, 5.0));
    let at = |x: f64, y: f64| Point3::new(x, y, 1.0);
    for (from, to, meets) in [
        (at(-3.0, 0.0), at(5.0, 0.0), at(0.0, 0.0)),
        (at(0.0, 0.0), at(5.0, 5.0), at(0.0, 0.0)),
        (at(5.0, -5.0), at(0.0, 0.0), at(0.0, 0.0)),
    ] {
        let line = Line::between(from, to, tol()).unwrap();
        match fit(&line, &surface, 1e-3) {
            Err(FitError::Geometry(GeometryError::AmbiguousNearest { point })) => {
                assert!((point - meets).length() < 1e-12, "{point:?}");
            }
            other => panic!("{other:?}"),
        }
    }
}

/// Beside the axis the angle turns by nearly half a turn at once. It is still known, and
/// the error is that the line is far from the cylinder.
#[test]
fn a_line_that_passes_the_axis_closely_is_only_too_far_from_the_cylinder() {
    let surface = cylinder(10.0, WHOLE, (-5.0, 5.0));
    let from = Point3::new(8.0, 1e-9, 1.0);
    let line = Line::between(from, Point3::new(-7.0, 1e-9, 1.0), tol()).unwrap();
    let limits = limits(1e-3).with_max_samples(100);
    match fit_pcurve(&line, &surface, None, limits) {
        Err(FitError::PcurveBoundNotMet { bound, .. }) => assert!(bound > 9.0, "{bound}"),
        Err(FitError::ToleranceNotMet { .. }) => {}
        other => panic!("{other:?}"),
    }
}

// ---- on a plane ----

/// Each kind of curve in the plane of a skew frame, against the path that it was made from.
#[test]
fn each_kind_of_curve_on_a_plane_follows_its_exact_path() {
    let frame = Frame::new(
        Point3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 2.0, 2.0),
        Vector3::new(2.0, -1.0, 0.0),
        tol(),
    )
    .unwrap();
    let surface = Plane::new(frame, range(-20.0, 20.0), range(-20.0, 20.0), tol()).unwrap();
    let on_plane = |u: f64, v: f64| frame.origin() + frame.x_axis() * u + frame.y_axis() * v;
    // The other side up, so that the angle runs the other way.
    let down = Frame::new(
        on_plane(3.0, -2.0),
        frame.z_axis() * -1.0,
        frame.x_axis(),
        tol(),
    );
    let down = down.unwrap();

    let line = chord(&surface, Point2::new(-3.0, 1.0), Point2::new(1.0, 4.0));
    let circle = Circle::new(down, 5.0, range(0.3, 4.0), tol()).unwrap();
    let ellipse = Ellipse::new(down, 5.0, 3.0, WHOLE, tol()).unwrap();
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = [(0.0, 0.0), (2.0, 6.0), (8.0, 0.0)].map(|(u, v)| on_plane(u, v));
    let spline = NurbsCurve::new(knots, points.to_vec(), vec![1.0; 3]).unwrap();

    type Path<'a> = &'a dyn Fn(f64) -> [f64; 2];
    let paths: [(&dyn Curve, Path); 4] = [
        (&line, &|t| [-3.0 + 0.8 * t, 1.0 + 0.6 * t]),
        (&circle, &|t| [3.0 + 5.0 * t.cos(), -2.0 - 5.0 * t.sin()]),
        (&ellipse, &|t| [3.0 + 5.0 * t.cos(), -2.0 - 3.0 * t.sin()]),
        (&spline, &|t| [4.0 * t + 4.0 * t * t, 12.0 * t * (1.0 - t)]),
    ];
    for (case, (curve, path)) in paths.into_iter().enumerate() {
        for request in [1e-3, 1e-6] {
            let what = format!("curve {case}, {request:e}");
            let fit =
                fit(curve, &surface, request).unwrap_or_else(|error| panic!("{what}: {error}"));
            let flat = |t: f64| {
                let [u, v] = path(t);
                [u, v, 0.0]
            };
            let error = true_error(&fit, flat, |u, v| [u, v, 0.0]);
            assert!(error <= fit.bound && fit.bound <= request, "{what}");
            let domain = curve.domain();
            for (end, t) in ends(&fit).into_iter().zip([domain.start(), domain.end()]) {
                let [u, v] = path(t);
                assert_near(&what, end, Point2::new(u, v), 1e-13);
            }
        }
    }
}

// ---- along the edge of the domain, far from the origin ----

fn direction(random: &mut Random) -> Vector3 {
    let mut coordinate = || random.between(-1.0, 1.0);
    Vector3::new(coordinate(), coordinate(), coordinate())
}

/// A random frame up to `far` from the origin along each axis.
fn placed(random: &mut Random, far: f64) -> Frame {
    let origin = direction(random) * far;
    let (z, x) = (direction(random), direction(random));
    Frame::new(Point3::new(origin.x, origin.y, origin.z), z, x, tol()).unwrap()
}

/// The cubic between two points at an uneven speed, so that its p-curve needs knots.
fn uneven(a: Point3, b: Point3, random: &mut Random) -> NurbsCurve {
    let points = [0.0, 0.1, 0.4, 1.0].map(|share| a + (b - a) * share);
    let weights = [1.0, random.between(0.3, 2.3), random.between(0.3, 2.3), 1.0];
    let end = random.between(0.5, 6.5);
    let knots = KnotVector::new(3, [[0.0; 4], [end; 4]].concat()).unwrap();
    NurbsCurve::new(knots, points.to_vec(), weights.to_vec()).unwrap()
}

/// Fits `curve`, which runs from `a` to `b` in `(u, v)`, at each of `degrees`.
fn assert_fits(
    what: &str,
    curve: &dyn Curve,
    surface: &dyn Surface,
    [a, b]: [Point2; 2],
    degrees: &[usize],
) {
    for &degree in degrees {
        let what = format!("{what}, degree {degree}");
        // At degree 1 an uneven speed takes too many knots for more.
        let request = if degree == 1 { 1e-2 } else { 1e-6 };
        let fit = fit_pcurve(curve, surface, None, limits(request).with_degree(degree))
            .unwrap_or_else(|error| panic!("{what}: {error}"));
        assert_inside(&what, curve, surface, &fit);
        // Both are corners of the domain, so nothing is left of the rounding.
        assert_eq!(ends(&fit), [a, b], "{what}");
    }
}

/// The corners of the domain of `surface`, in order.
fn corners(surface: &dyn Surface) -> [Point2; 4] {
    let (u, v) = (surface.u_domain(), surface.v_domain());
    [
        Point2::new(u.start(), v.start()),
        Point2::new(u.end(), v.start()),
        Point2::new(u.end(), v.end()),
        Point2::new(u.start(), v.end()),
    ]
}

/// A point of these is off by up to some 1e-11 mm, which is a hundred times what counts as
/// rounding for the size of the face.
#[test]
fn the_sides_of_a_face_far_from_the_origin_are_on_the_edge_of_its_domain() {
    let mut random = Random::new(0xfa12);
    for case in 0..12 {
        let frame = placed(&mut random, 1e4);
        let mut width = |least: f64, most: f64| {
            let start = random.between(-20.0, 20.0);
            range(start, start + random.between(least, most))
        };
        let (u, v) = (width(1.0, 30.0), width(1.0, 30.0));
        let flat = Plane::new(frame, u, v, tol()).unwrap();
        let angles = width(0.3, 6.2);
        let round = Cylinder::new(frame, [0.5, 5.0, 40.0][case % 3], angles, v, tol()).unwrap();
        let surfaces: [&dyn Surface; 2] = [&flat, &round];
        for (surface, name) in surfaces.into_iter().zip(["plane", "cylinder"]) {
            let corners = corners(surface);
            for side in 0..4 {
                let ends = [corners[side], corners[(side + 1) % 4]];
                let what = format!("{name} {case}, side {side}");
                if name == "plane" || side % 2 == 1 {
                    let line = chord(surface, ends[0], ends[1]);
                    assert_fits(&what, &line, surface, ends, &[1, 3, 5]);
                    let [a, b] = ends.map(|p| surface.evaluate(p.u, p.v).unwrap());
                    let curve = uneven(a, b, &mut random);
                    assert_fits(&what, &curve, surface, ends, &[1, 3, 5]);
                } else {
                    let centre = frame.origin() + frame.z_axis() * ends[0].v;
                    let own = Frame::new(centre, frame.z_axis(), frame.x_axis(), tol()).unwrap();
                    let rim = Circle::new(own, round.radius(), angles, tol()).unwrap();
                    let rim = if side == 0 { rim } else { backwards(&rim) };
                    assert_fits(&what, &rim, surface, ends, &[1, 3, 5]);
                }
            }
        }
    }
}

#[test]
fn every_degree_fits_along_the_edge_of_a_domain_far_from_the_origin() {
    let mut random = Random::new(0x0d39);
    let all: Vec<usize> = (1..=MAX_DEGREE).collect();
    for side in 0..4 {
        let frame = placed(&mut random, 1e4);
        let surface = Plane::new(frame, range(0.3, 7.3), range(-5.0, 25.4), tol()).unwrap();
        let corners = corners(&surface);
        let ends = [corners[side], corners[(side + 1) % 4]];
        let [a, b] = ends.map(|p| surface.evaluate(p.u, p.v).unwrap());
        let curve = uneven(a, b, &mut random);
        assert_fits(&format!("side {side}"), &curve, &surface, ends, &all);
    }
}

/// The oblique ellipse that is lowest where the domain of a tilted cylinder starts. The
/// error of the fit and the rounding of the points both put the path outside there.
#[test]
fn a_path_that_touches_the_edge_of_a_domain_far_from_the_origin_stays_inside() {
    let mut random = Random::new(0x70cc);
    let r = 10.0;
    for case in 0..40 {
        let frame = placed(&mut random, 1e4);
        let (x, y, z) = (frame.x_axis(), frame.y_axis(), frame.z_axis());
        let (sin, cos) = random.between(0.2, 1.1).sin_cos();
        let (normal, long) = (z * cos + x * -sin, x * cos + z * sin);
        let tilted = Frame::new(frame.origin(), normal, long, tol()).unwrap();
        let arc = range(PI - random.between(0.3, 3.0), PI + random.between(0.3, 3.0));
        let ellipse = Ellipse::new(tilted, r / cos, r, arc, tol()).unwrap();
        let low = -r * sin / cos;
        let surface = Cylinder::new(frame, r, arc, range(low, 40.0), tol()).unwrap();
        // The y axis of the cut is the cylinder's, up to rounding.
        assert!((tilted.y_axis() - y).length() < 1e-14);
        for (degree, request) in [(3, 1e-3), (3, 1e-6), (5, 1e-6)] {
            let what = format!("case {case}, degree {degree}, {request:e}");
            let limits = limits(request).with_degree(degree);
            let fit = fit_pcurve(&ellipse, &surface, None, limits)
                .unwrap_or_else(|error| panic!("{what}: {error}"));
            assert_inside(&what, &ellipse, &surface, &fit);
            assert!(fit.bound <= request);
        }
    }
}

/// The line is past the edge at 4 by a little, over all of it. What counts as rounding for
/// it is `32 eps` of the terms that the points are added up from, `4 + 4`, and of the edge.
/// That is `384 eps`, 96 digits of 4 (`<=`). One digit more is a line that is outside.
#[test]
fn a_line_past_the_edge_by_more_than_rounding_is_outside() {
    let most = 384.0 * f64::EPSILON;
    let at = 4.0 + most;
    let surface = plane((-1.0, 5.0), (0.0, 4.0));
    let line = |across: f64| {
        let start = Point3::new(0.0, across, 0.0);
        Line::new(start, Vector3::new(1.0, 0.0, 0.0), range(0.0, 4.0), tol()).unwrap()
    };
    for past in [at.next_down(), at] {
        let line = line(past);
        let fit = fit(&line, &surface, 1e-6).unwrap();
        assert_eq!(ends(&fit).map(|p| p.v), [4.0; 2]);
        assert_inside("past by rounding", &line, &surface, &fit);
        // The line is that far from the plane's edge, and the bound says so.
        assert!(fit.bound >= past - 4.0, "{}", fit.bound);
    }
    let over = at.next_up();
    let error = GeometryError::ParameterOutOfDomain {
        parameter: over,
        domain: range(0.0, 4.0),
    };
    assert_eq!(
        fit(&line(over), &surface, 1e-6),
        Err(FitError::Geometry(error))
    );
}

/// Far from the origin more counts as rounding, but no more than the points can be off by.
/// These are past the edge by a billionth of a millimetre, four times that and more.
#[test]
fn an_edge_past_the_domain_far_from_the_origin_is_outside() {
    let mut random = Random::new(0x0075);
    for case in 0..40 {
        let frame = placed(&mut random, 1e4);
        let (u, v) = (range(0.5, 9.5), range(-3.0, 8.0));
        let wide = Plane::new(frame, range(0.0, 10.0), range(-4.0, 9.0), tol()).unwrap();
        let flat = Plane::new(frame, u, v, tol()).unwrap();
        let round = Cylinder::new(frame, 5.0, range(0.5, 6.5), v, tol()).unwrap();
        for past in [1e-9, 1e-6] {
            for (a, b) in [
                ((u.start() - past, -1.0), (u.start() - past, 5.0)),
                ((u.end() + past, -1.0), (u.end() + past, 5.0)),
                ((1.0, v.start() - past), (8.0, v.start() - past)),
                ((1.0, v.end() + past), (8.0, v.end() + past)),
                ((1.0, 1.0), (8.0, v.end() + past)),
            ] {
                let [a, b] = [a, b].map(|(u, v)| Point2::new(u, v));
                let line = chord(&wide, a, b);
                assert_outside(&format!("plane {case}"), &fit(&line, &flat, 1e-3));
            }
            let centre = frame.origin() + frame.z_axis() * (v.end() + past);
            let own = Frame::new(centre, frame.z_axis(), frame.x_axis(), tol()).unwrap();
            let rim = Circle::new(own, 5.0, range(1.0, 5.0), tol()).unwrap();
            assert_outside(&format!("cylinder {case}"), &fit(&rim, &round, 1e-3));
        }
    }
}

/// A path 1e-5 beside an edge at 0 is not on it, though the domain goes on to 1e9 and
/// rounding there is more than that.
#[test]
fn a_path_beside_an_edge_of_a_large_domain_is_not_taken_on_it() {
    let beside = 1e-5;
    let surface = plane((-1.0, 1e9), (0.0, 1e9));
    let start = Point3::new(0.0, beside, 0.0);
    let along = Vector3::new(1.0, 0.0, 0.0);
    let line = Line::new(start, along, range(0.0, 8.0), tol()).unwrap();
    let fit = fit(&line, &surface, 1e-6).unwrap();
    for p in fit.curve.control_points() {
        assert!((p.v - beside).abs() < 1e-18, "{}", p.v);
    }
}

// ---- the errors ----

/// There is no closed form for a spline surface. A surface of another kind has no bound
/// either, which comes first.
#[test]
fn a_spline_surface_still_needs_a_map() {
    let revolved = Revolved {
        radii: &[12.0, 8.0],
        heights: &[0.0, 4.0],
        end: 2.0,
    };
    let circle = revolved.circle_of(10.0, 2.0);
    let on_spline = fit(&circle, &revolved.surface(), 1e-3);
    assert_eq!(on_spline, Err(FitError::NoParameterMap));
    let unknown = OpaqueSurface(plane((-1.0, 9.0), (-1.0, 1.0)));
    assert_eq!(
        fit(&x_line(0.0, 8.0), &unknown, 1e-3),
        Err(FitError::UnsupportedSurface)
    );
}
