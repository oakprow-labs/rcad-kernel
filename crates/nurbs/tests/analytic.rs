//! Circles and lines as splines, and their p-curves on a plane.
//!
//! The oracles are the circle and the line themselves: distances from the
//! centre and the plane, and the analytic point at the mapped angle. A p-curve
//! is compared with its curve through the plane, at equal parameters.

use crate::arcs;

use arcs::{EPS, angle_size, arc, samples, standard_arcs, tilted};
use geometry::{
    Circle, Curve, Curve2, CurveDerivatives, Frame, Line, ParameterRange, Plane, Point2, Point3,
    Side, Surface, Vector3,
};
use numeric::Tolerance;
use rcad_nurbs::{AngleMap, MAX_KNOT, NurbsCurve, NurbsCurve2, NurbsError};
use shape_checks::check_curve;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);
const Z: Vector3 = Vector3::new(0.0, 0.0, 1.0);

fn frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, Tolerance::default()).unwrap()
}

/// The radius and how far the centre is from the model's origin: the scale
/// of the rounding in a point of the circle.
fn size(circle: &Circle) -> f64 {
    circle.radius() + (circle.frame().origin() - ORIGIN).length()
}

fn line(origin: Point3, start: f64, end: f64) -> Line {
    let domain = ParameterRange::new(start, end).unwrap();
    let direction = Vector3::new(1.0, -2.0, 0.5);
    Line::new(origin, direction, domain, Tolerance::default()).unwrap()
}

#[track_caller]
fn assert_within(actual: f64, limit: f64, what: &str) {
    assert!(actual <= limit, "{what}: {actual:e}, allowed {limit:e}");
}

#[test]
fn a_full_circle_is_the_textbook_one() {
    let circle = arc(frame(ORIGIN, Z, X), 1.0, 0.0, TAU);
    let curve = NurbsCurve::from_circle(&circle).unwrap();
    assert_eq!(curve.degree(), 2);
    let (q1, q2, q3) = (FRAC_PI_2, PI, 3.0 * FRAC_PI_2);
    assert_eq!(
        curve.knots().as_slice(),
        [0.0, 0.0, 0.0, q1, q1, q2, q2, q3, q3, TAU, TAU, TAU]
    );
    let expected = [
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    assert_eq!(curve.control_points().len(), 9);
    for (p, (x, y)) in curve.control_points().iter().zip(expected) {
        let off = (*p - Point3::new(x, y, 0.0)).length();
        assert_within(off, 4.0 * EPS, "control point");
    }
    assert_eq!(curve.weights().len(), 9);
    for (i, w) in curve.weights().iter().enumerate() {
        if i % 2 == 0 {
            assert_eq!(*w, 1.0);
        } else {
            assert_within((w - FRAC_1_SQRT_2).abs(), EPS, "weight");
        }
    }
}

#[test]
fn a_quarter_circle_is_one_arc() {
    let circle = arc(frame(ORIGIN, Z, X), 1.0, 0.0, FRAC_PI_2);
    let curve = NurbsCurve::from_circle(&circle).unwrap();
    let q = FRAC_PI_2;
    assert_eq!(curve.knots().as_slice(), [0.0, 0.0, 0.0, q, q, q]);
    assert_eq!(curve.control_points().len(), 3);
    for (p, (x, y)) in curve
        .control_points()
        .iter()
        .zip([(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)])
    {
        let off = (*p - Point3::new(x, y, 0.0)).length();
        assert_within(off, 4.0 * EPS, "control point");
    }
}

#[test]
fn every_point_is_on_the_circle_and_in_its_plane() {
    for circle in standard_arcs() {
        let curve = NurbsCurve::from_circle(&circle).unwrap();
        let limit = 8.0 * EPS * size(&circle);
        for t in samples(circle.domain()) {
            let arm = curve.point_at(t).unwrap() - circle.frame().origin();
            let off = (arm.length() - circle.radius()).abs();
            assert_within(off, limit, "radius");
            let height = arm.dot(circle.frame().z_axis()).abs();
            assert_within(height, limit, "height");
        }
    }
}

#[test]
fn the_point_at_t_is_the_circles_at_the_mapped_angle() {
    for circle in standard_arcs() {
        let curve = NurbsCurve::from_circle(&circle).unwrap();
        let map = AngleMap::from_circle(&circle);
        let domain = circle.domain();
        // The second term is the spacing of the angles themselves.
        let limit = 8.0 * EPS * (size(&circle) + circle.radius() * angle_size(domain));
        for t in samples(domain) {
            let expected = circle.evaluate(map.angle_at(t).unwrap()).unwrap();
            let off = (curve.point_at(t).unwrap() - expected).length();
            assert_within(off, limit, "point");
        }
    }
}

#[test]
fn joins_domain_and_breaks_are_exact() {
    for circle in standard_arcs() {
        let curve = NurbsCurve::from_circle(&circle).unwrap();
        let map = AngleMap::from_circle(&circle);
        let joins = map.joins();
        for &join in joins {
            assert_eq!(
                curve.point_at(join).unwrap(),
                circle.evaluate(join).unwrap()
            );
        }
        assert_eq!(curve.domain(), circle.domain());
        assert_eq!(curve.breaks(), joins[1..joins.len() - 1]);
    }
}

/// The speed, and the part of the second derivative along the curve.
fn speed_and_push(d: &CurveDerivatives) -> (f64, f64) {
    let (first, second) = (d.get(1).unwrap(), d.get(2).unwrap());
    let speed = first.length();
    (speed, second.dot(first) / speed)
}

#[test]
fn the_angle_is_once_differentiable_at_a_join_and_no_more() {
    // Four arcs over 5.8 rad. The curve's speed is R times the slope of the
    // angle map, and the part of C'' along it is R times the map's second
    // derivative.
    let radius = 3.0;
    let circle = arc(tilted(Point3::new(1.0, 2.0, 3.0)), radius, 0.2, 6.0);
    let curve = NurbsCurve::from_circle(&circle).unwrap();
    let h: f64 = 5.8 / 8.0;
    let speed = radius * h.sin() / h;
    let jump = radius * h.sin() * (1.0 - h.cos()) / (h * h);
    assert_eq!(curve.breaks().len(), 3);
    for at in curve.breaks() {
        for (side, push) in [(Side::Before, -jump), (Side::After, jump)] {
            let d = curve.derivatives_from(at, 2, side).unwrap();
            let (s, p) = speed_and_push(&d);
            assert_within((s - speed).abs(), 1e-13 * radius, "speed");
            assert_within((p - push).abs(), 1e-13 * radius, "second derivative");
        }
    }
}

#[test]
fn circles_meet_the_curve_contract() {
    for (radius, start, length) in [
        (1.0, 0.0, TAU),
        (1e-3, 0.2, 2.0),
        (1e4, -1.0, 1.0),
        (10.0, -3.0, 3.0 * FRAC_PI_2 + 0.1),
        (50.0, 8185.0, TAU),
    ] {
        let centre = Point3::new(radius, 0.0, 0.0);
        let circle = arc(tilted(centre), radius, start, start + length);
        check_curve(&NurbsCurve::from_circle(&circle).unwrap(), 6, radius);
    }
}

#[test]
fn a_line_keeps_its_points_at_the_same_parameters() {
    for origin in [Point3::new(0.0, 2.0, 3.0), Point3::new(1e6, 2.0, 3.0)] {
        for (s, e) in [(0.0, 10.0), (3.0, 3.1), (-MAX_KNOT, MAX_KNOT)] {
            let line = line(origin, s, e);
            let curve = NurbsCurve::from_line(&line).unwrap();
            assert_eq!(curve.degree(), 1);
            assert_eq!(curve.knots().as_slice(), [s, s, e, e]);
            assert_eq!(curve.weights(), [1.0, 1.0]);
            assert!(curve.breaks().is_empty());
            let reach = (origin - ORIGIN).length() + s.abs().max(e.abs());
            for u in samples(line.domain()) {
                let off = (curve.point_at(u).unwrap() - line.evaluate(u).unwrap()).length();
                assert_within(off, 4.0 * EPS * reach, "point");
            }
        }
    }
    let curve = NurbsCurve::from_line(&line(Point3::new(0.0, 2.0, 3.0), 0.0, 10.0)).unwrap();
    check_curve(&curve, 6, 1e-9);
}

#[test]
fn a_lines_domain_reaches_the_largest_knot_and_no_further() {
    let convert = |s, e| NurbsCurve::from_line(&line(ORIGIN, s, e));
    for max in [MAX_KNOT.next_down(), MAX_KNOT] {
        assert!(convert(0.0, max).is_ok());
        assert!(convert(-max, 0.0).is_ok());
    }
    // The knots are checked before the points are evaluated.
    let huge = Line::new(
        Point3::new(1.7e308, 0.0, 0.0),
        X,
        ParameterRange::new(0.0, 1e308).unwrap(),
        Tolerance::default(),
    )
    .unwrap();
    assert_eq!(
        NurbsCurve::from_line(&huge),
        Err(NurbsError::KnotOutOfRange {
            index: 2,
            value: 1e308
        })
    );
    let value = MAX_KNOT.next_up();
    assert_eq!(
        convert(0.0, value),
        Err(NurbsError::KnotOutOfRange { index: 2, value })
    );
    assert_eq!(
        convert(-value, 0.0),
        Err(NurbsError::KnotOutOfRange {
            index: 0,
            value: -value
        })
    );
}

#[test]
fn a_point_too_large_for_an_f64_is_an_overflow() {
    // The corners lie along the model's axes, sqrt(2) radii out.
    let turned = frame(ORIGIN, Z, Vector3::new(1.0, 1.0, 0.0));
    let fits = arc(turned, f64::MAX / 1.5, 0.0, TAU);
    assert!(NurbsCurve::from_circle(&fits).is_ok());
    // The radius is applied last, so a short arc of a huge circle converts.
    let short = arc(frame(ORIGIN, Z, X), f64::MAX / 1.5, 0.0, 0.5);
    assert!(NurbsCurve::from_circle(&short).is_ok());
    let circle = arc(turned, f64::MAX / 1.2, 0.0, TAU);
    for &join in AngleMap::from_circle(&circle).joins() {
        assert!(circle.evaluate(join).is_ok());
    }
    assert_eq!(NurbsCurve::from_circle(&circle), Err(NurbsError::Overflow));

    // An end of the arc itself.
    let far = frame(Point3::new(f64::MAX, 0.0, 0.0), Z, X);
    let circle = arc(far, f64::MAX / 2.0, 0.0, 1.0);
    assert_eq!(NurbsCurve::from_circle(&circle), Err(NurbsError::Overflow));
}

#[test]
fn a_line_at_the_largest_coordinates_converts() {
    // `f64::MAX` is only passed by a step of half its last place, 2^970, and
    // a line's knots stop at 2^20. So the end is always finite here, and the
    // largest coordinates convert.
    let domain = ParameterRange::new(0.0, MAX_KNOT).unwrap();
    let origin = Point3::new(f64::MAX, 0.0, 0.0);
    let line = Line::new(origin, X, domain, Tolerance::default()).unwrap();
    let curve = NurbsCurve::from_line(&line).unwrap();
    assert_eq!(curve.point_at(MAX_KNOT), Ok(origin));
}

#[test]
fn a_very_short_arc_at_the_largest_angle() {
    let max = ParameterRange::MAX_ANGLE;
    let radius = 1e8;
    let circle = arc(tilted(ORIGIN), radius, max.next_down(), max);
    let curve = NurbsCurve::from_circle(&circle).unwrap();
    let points = curve.control_points();
    assert_eq!(points.len(), 3);
    assert_eq!(points[0], circle.evaluate(max.next_down()).unwrap());
    assert_eq!(points[2], circle.evaluate(max).unwrap());
    // The corner is out by R (1 / cos h - 1), which is nothing for this h.
    for p in points {
        let off = ((*p - ORIGIN).length() - radius).abs();
        assert_within(off, 8.0 * EPS * radius, "radius");
    }
}

#[test]
fn the_same_shape_gives_the_same_spline() {
    for circle in standard_arcs() {
        assert_eq!(
            NurbsCurve::from_circle(&circle),
            NurbsCurve::from_circle(&circle)
        );
    }
}

/// The point of the plane with this frame at `q`, with no domain in the way.
fn plane_at(frame: &Frame, q: Point2) -> Point3 {
    frame.origin() + frame.x_axis() * q.u + frame.y_axis() * q.v
}

/// The same plane as `frame`, with its origin moved, its axes turned, and
/// facing the other way.
fn other_side(frame: &Frame) -> Frame {
    let origin = frame.origin() + frame.x_axis() * 10.0 + frame.y_axis() * -25.0;
    let z = frame.z_axis() * -1.0;
    self::frame(origin, z, Vector3::new(0.3, 1.0, 0.2))
}

/// Checks that the p-curve has the curve's knots and weights and, through the
/// plane, its points.
fn assert_agree(curve: &NurbsCurve, pcurve: &NurbsCurve2, frame: &Frame, size: f64) {
    assert_eq!(curve.knots(), pcurve.knots());
    assert_eq!(curve.weights(), pcurve.weights());
    for t in samples(curve.domain()) {
        let through = plane_at(frame, pcurve.point_at(t).unwrap());
        let off = (through - curve.point_at(t).unwrap()).length();
        assert_within(off, 8.0 * EPS * size, "p-curve");
    }
}

#[test]
fn a_circle_and_its_p_curve_agree_at_equal_parameters() {
    let tolerance = Tolerance::default();
    for circle in standard_arcs() {
        for plane in [*circle.frame(), other_side(circle.frame())] {
            let (curve, pcurve) =
                NurbsCurve::from_circle_on_plane(&circle, &plane, tolerance).unwrap();
            assert_eq!(NurbsCurve::from_circle(&circle).as_ref(), Ok(&curve));
            let apart = (plane.origin() - circle.frame().origin()).length();
            assert_agree(&curve, &pcurve, &plane, size(&circle) + apart);
        }
    }
}

#[test]
fn a_line_and_its_p_curve_agree_at_equal_parameters() {
    let tolerance = Tolerance::default();
    for origin in [ORIGIN, Point3::new(100.0, -30.0, 7.0)] {
        let own = tilted(origin);
        let direction = own.x_axis() + own.y_axis() * -2.0;
        let start = plane_at(&own, Point2::new(3.0, -2.0));
        for (s, e) in [(0.0, 10.0), (3.0, 3.1), (-MAX_KNOT, MAX_KNOT)] {
            let domain = ParameterRange::new(s, e).unwrap();
            let line = Line::new(start, direction, domain, tolerance).unwrap();
            for plane in [own, other_side(&own)] {
                let (curve, pcurve) =
                    NurbsCurve::from_line_on_plane(&line, &plane, tolerance).unwrap();
                assert_eq!(NurbsCurve::from_line(&line).as_ref(), Ok(&curve));
                let reach = (start - ORIGIN).length() + s.abs().max(e.abs());
                let apart = (plane.origin() - start).length();
                assert_agree(&curve, &pcurve, &plane, reach + apart);
            }
        }
    }
}

#[test]
fn a_p_curve_lies_on_a_real_plane() {
    let tolerance = Tolerance::default();
    let circle = arc(tilted(Point3::new(30.0, -4.0, 2.0)), 5.0, 0.0, TAU);
    // Only just wider than the circle.
    let side = ParameterRange::new(-5.0 - 1e-5, 5.0 + 1e-5).unwrap();
    let plane = Plane::new(*circle.frame(), side, side, tolerance).unwrap();
    let (curve, pcurve) =
        NurbsCurve::from_circle_on_plane(&circle, plane.frame(), tolerance).unwrap();
    for t in samples(circle.domain()) {
        let q = pcurve.point_at(t).unwrap();
        let off = (plane.evaluate(q.u, q.v).unwrap() - curve.point_at(t).unwrap()).length();
        assert_within(off, 8.0 * EPS * size(&circle), "p-curve");
    }
}

#[test]
fn a_p_curve_runs_clockwise_on_a_plane_facing_the_other_way() {
    let radius = 5.0;
    let own = tilted(ORIGIN);
    let circle = arc(own, radius, 0.0, TAU);
    let against = frame(ORIGIN, own.z_axis() * -1.0, own.x_axis());
    let joins = AngleMap::from_circle(&circle).joins()[..4].to_vec();
    for (plane, sign) in [(own, 1.0), (against, -1.0)] {
        let (_, pcurve) =
            NurbsCurve::from_circle_on_plane(&circle, &plane, Tolerance::default()).unwrap();
        // The square inside the circle, by the shoelace formula.
        let corners: Vec<Point2> = joins.iter().map(|&t| pcurve.point_at(t).unwrap()).collect();
        let area: f64 = (0..4)
            .map(|i| (corners[i], corners[(i + 1) % 4]))
            .map(|(p, q)| (p.u * q.v - q.u * p.v) / 2.0)
            .sum();
        let r2 = radius * radius;
        assert_within((area - sign * 2.0 * r2).abs(), 16.0 * EPS * r2, "area");
    }
}

#[test]
fn a_curve_must_be_nearer_the_plane_than_the_tolerance() {
    let tolerance = Tolerance::default();
    let limit = tolerance.linear();
    let plane = frame(ORIGIN, Z, X);
    // Parallel to the plane, so every control point is exactly `height` off it.
    let convert = |height: f64| {
        let centre = Point3::new(0.0, 0.0, height);
        let circle = arc(frame(centre, Z, X), 5.0, 0.0, TAU);
        let domain = ParameterRange::new(0.0, 5.0).unwrap();
        let line = Line::new(centre, X, domain, tolerance).unwrap();
        [
            NurbsCurve::from_circle_on_plane(&circle, &plane, tolerance),
            NurbsCurve::from_line_on_plane(&line, &plane, tolerance),
        ]
    };
    for sign in [1.0, -1.0] {
        for result in convert(sign * limit.next_down()) {
            assert!(result.is_ok(), "{result:?}");
        }
        for distance in [limit, limit.next_up()] {
            for result in convert(sign * distance) {
                assert_eq!(result, Err(NurbsError::NotOnPlane { index: 0, distance }));
            }
        }
    }
}

#[test]
fn every_control_point_is_tested_against_the_plane() {
    let tolerance = Tolerance::default();
    let line = Line::between(ORIGIN, Point3::new(3.0, 4.0, 1e-3), tolerance).unwrap();
    let result = NurbsCurve::from_line_on_plane(&line, &frame(ORIGIN, Z, X), tolerance);
    let Err(NurbsError::NotOnPlane { index: 1, distance }) = result else {
        panic!("{result:?}");
    };
    assert_within((distance - 1e-3).abs(), 4.0 * EPS * 5.0, "distance");
}

#[test]
fn a_corner_off_the_plane_is_refused_though_its_arc_is_not() {
    let tolerance = Tolerance::default();
    let plane = frame(ORIGIN, Z, X);
    // Tilted so that the quarter turn rises to `sqrt(2) g` in its middle, and
    // the corner over it to `2 g`.
    let tilted_by = |g: f64| {
        let z = Vector3::new(-g, -g, 1.0);
        arc(
            frame(ORIGIN, z, Vector3::new(1.0, 0.0, g)),
            1.0,
            0.0,
            FRAC_PI_2,
        )
    };
    assert!(NurbsCurve::from_circle_on_plane(&tilted_by(4e-6), &plane, tolerance).is_ok());

    let circle = tilted_by(6e-6);
    let result = NurbsCurve::from_circle_on_plane(&circle, &plane, tolerance);
    let Err(NurbsError::NotOnPlane { index: 1, distance }) = result else {
        panic!("{result:?}");
    };
    assert_within((distance - 1.2e-5).abs(), 1e-14, "corner height");
    let curve = NurbsCurve::from_circle(&circle).unwrap();
    let highest = samples(circle.domain())
        .map(|t| curve.point_at(t).unwrap().z.abs())
        .fold(0.0, f64::max);
    assert_within((highest - 2.0_f64.sqrt() * 6e-6).abs(), 1e-14, "arc height");
    assert!(highest < tolerance.linear());
}

#[test]
fn errors_come_in_the_documented_order() {
    let tolerance = Tolerance::default();
    let plane = frame(ORIGIN, Z, X);
    // Too long and off the plane.
    let value = MAX_KNOT.next_up();
    let domain = ParameterRange::new(0.0, value).unwrap();
    let line = Line::new(Point3::new(0.0, 0.0, 1.0), X, domain, tolerance).unwrap();
    assert_eq!(
        NurbsCurve::from_line_on_plane(&line, &plane, tolerance),
        Err(NurbsError::KnotOutOfRange { index: 2, value })
    );
    // Off the plane, and further from the frame's origin than an f64 holds.
    let domain = ParameterRange::new(0.0, 1.0).unwrap();
    let line = Line::new(Point3::new(1e308, 0.0, 1.0), X, domain, tolerance).unwrap();
    let far = frame(Point3::new(-1.7e308, 0.0, 0.0), Z, X);
    assert_eq!(
        NurbsCurve::from_line_on_plane(&line, &far, tolerance),
        Err(NurbsError::Overflow)
    );
    // Each of the three coordinates in the plane's frame can overflow alone.
    let domain = ParameterRange::new(0.0, 1.0).unwrap();
    let line = Line::new(Point3::new(1.5e308, 1.5e308, 0.0), X, domain, tolerance).unwrap();
    let u = frame(ORIGIN, Z, Vector3::new(1.0, 1.0, 0.0));
    let v = frame(ORIGIN, Z, Vector3::new(1.0, -1.0, 0.0));
    let height = frame(ORIGIN, Vector3::new(1.0, 1.0, 0.0), Z);
    for plane in [u, v, height] {
        assert_eq!(
            NurbsCurve::from_line_on_plane(&line, &plane, tolerance),
            Err(NurbsError::Overflow)
        );
    }
    // The circle's own overflow comes before its distance from the plane.
    let high = frame(Point3::new(0.0, 0.0, 1.0), Z, Vector3::new(1.0, 1.0, 0.0));
    let circle = arc(high, f64::MAX / 1.2, 0.0, TAU);
    assert_eq!(
        NurbsCurve::from_circle_on_plane(&circle, &plane, tolerance),
        Err(NurbsError::Overflow)
    );
}

#[test]
fn a_p_curve_has_its_curves_velocity() {
    for circle in standard_arcs() {
        let plane = other_side(circle.frame());
        let (curve, pcurve) =
            NurbsCurve::from_circle_on_plane(&circle, &plane, Tolerance::default()).unwrap();
        let apart = (plane.origin() - circle.frame().origin()).length();
        // Two quotient rules, on coordinates of this size.
        let limit = 24.0 * EPS * (size(&circle) + apart);
        let check = |t: f64, side: Side| {
            let velocity = curve.derivatives_from(t, 1, side).unwrap().get(1).unwrap();
            let flat = pcurve.derivatives_from(t, 1, side).unwrap().get(1).unwrap();
            let through = plane.x_axis() * flat.u + plane.y_axis() * flat.v;
            assert_within((through - velocity).length(), limit, "velocity");
        };
        let domain = circle.domain();
        for t in samples(domain).chain(curve.breaks()) {
            if t > domain.start() {
                check(t, Side::Before);
            }
            if t < domain.end() {
                check(t, Side::After);
            }
        }
    }
}

#[test]
fn not_on_plane_says_which_point_and_how_far() {
    let error = NurbsError::NotOnPlane {
        index: 7,
        distance: 0.25,
    };
    assert_eq!(
        error.to_string(),
        "control point 7 is 0.25 mm from the plane, not within the linear tolerance"
    );
}
