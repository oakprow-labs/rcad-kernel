use super::{ANGLE_SLACK, Pcurve, PcurveError, intersection_pcurve, without_rounding};
use fit::FitError;
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Plane, Point2, Point3, Surface,
    Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use std::f64::consts::{FRAC_1_SQRT_2, PI, TAU};

/// What the dense check allows over the reported error, which is 0 for a closed
/// form that rounds.
const ROUNDOFF: f64 = 1e-9;

/// The tilt of the oblique plane that cuts the ellipse.
const TILT: f64 = 0.6;

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, Tolerance::default()).unwrap()
}

fn axes(origin: Point3) -> Frame {
    frame(
        origin,
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    )
}

fn cylinder(origin: Point3, radius: f64, u: ParameterRange) -> Cylinder {
    let height = range(-3.0 * radius, 3.0 * radius);
    Cylinder::new(axes(origin), radius, u, height, Tolerance::default()).unwrap()
}

fn plane(frame: Frame, reach: f64) -> Plane {
    let side = range(-reach, reach);
    Plane::new(frame, side, side, Tolerance::default()).unwrap()
}

/// The frame of the plane through `origin` that is tilted by [`TILT`] about y,
/// turned over if `up` is -1.
fn oblique(origin: Point3, up: f64) -> Frame {
    let x = Vector3::new(TILT.cos(), 0.0, TILT.sin());
    let z = Vector3::new(-TILT.sin(), 0.0, TILT.cos());
    frame(origin, z * up, x)
}

/// Where that plane cuts the cylinder of `radius` about the z axis through
/// `origin`. At `t` the angle about the axis is `up * t`.
fn ellipse(origin: Point3, radius: f64, up: f64, domain: ParameterRange) -> Ellipse {
    let long = radius / TILT.cos();
    let tolerance = Tolerance::default();
    Ellipse::new(oblique(origin, up), long, radius, domain, tolerance).unwrap()
}

/// The same ellipse as the image of the unit circle's rational quadratic.
fn spline_ellipse(origin: Point3, radius: f64) -> NurbsCurve {
    let corners = [
        [1.0, 0.0],
        [1.0, 1.0],
        [0.0, 1.0],
        [-1.0, 1.0],
        [-1.0, 0.0],
        [-1.0, -1.0],
        [0.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    let points = corners.map(|[x, y]| {
        let offset = Vector3::new(x, y, TILT.tan() * x) * radius;
        origin + offset
    });
    let weights = (0..9).map(|i| if i % 2 == 0 { 1.0 } else { FRAC_1_SQRT_2 });
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    let knots = KnotVector::new(2, knots).unwrap();
    NurbsCurve::new(knots, points.to_vec(), weights.collect()).unwrap()
}

/// The point of a plane or a cylinder, also past the ends of its domain.
fn carrier(surface: &dyn Surface, uv: Point2) -> Point3 {
    let any = surface.as_any();
    if let Some(plane) = any.downcast_ref::<Plane>() {
        let f = plane.frame();
        f.origin() + f.x_axis() * uv.u + f.y_axis() * uv.v
    } else {
        let cylinder = any.downcast_ref::<Cylinder>().unwrap();
        let f = cylinder.frame();
        let round = f.x_axis() * uv.u.cos() + f.y_axis() * uv.u.sin();
        f.origin() + round * cylinder.radius() + f.z_axis() * uv.v
    }
}

fn along(domain: ParameterRange, count: u32) -> impl Iterator<Item = f64> {
    (0..=count).map(move |i| {
        let t = domain.start() + domain.length() * f64::from(i) / f64::from(count);
        t.min(domain.end())
    })
}

fn checked(curve: &dyn Curve, surface: &dyn Surface) -> Pcurve {
    let tolerance = Tolerance::default();
    let found = intersection_pcurve(curve, surface, tolerance).unwrap_or_else(|error| {
        panic!("no p-curve: {error:?}");
    });
    assert!(found.error <= tolerance.linear(), "{}", found.error);
    assert_eq!(found.curve.domain(), curve.domain());
    for t in along(curve.domain(), 2000) {
        let p = found.curve.evaluate(t).unwrap();
        let gap = (carrier(surface, p) - curve.evaluate(t).unwrap()).length();
        assert!(
            gap <= found.error + ROUNDOFF,
            "{gap} at {t}, {}",
            found.error
        );
    }
    found
}

/// Radii and places of the dense checks.
fn places() -> impl Iterator<Item = (f64, Point3)> {
    let near = Point3::new(0.0, 0.0, 0.0);
    let far = Point3::new(-5773.0, 5773.0, 5773.0);
    [1e-2, 1.0, 1e4]
        .into_iter()
        .flat_map(move |radius| [(radius, near), (radius, far)])
}

#[test]
fn every_pair_with_a_closed_form_is_exact() {
    let tolerance = Tolerance::default();
    let turn = ParameterRange::FULL_TURN;
    for (radius, at) in places() {
        let side = cylinder(at, radius, turn);
        let flat = plane(axes(at), 4.0 * radius);
        let across = Vector3::new(1.0, 0.0, 0.0);
        let line = Line::new(at, across, range(0.0, radius), tolerance).unwrap();
        let up = Vector3::new(0.0, 0.0, 1.0);
        let foot = at + Vector3::new(0.0, radius, 0.0);
        let ruling = Line::new(foot, up, range(-radius, radius), tolerance).unwrap();
        let rim = Circle::new(axes(at), radius, turn, tolerance).unwrap();
        let cut = ellipse(at, radius, 1.0, turn);
        let tilted = plane(oblique(at, 1.0), 4.0 * radius);
        let pairs: [(&dyn Curve, &dyn Surface); 5] = [
            (&line, &flat),
            (&ruling, &side),
            (&rim, &flat),
            (&rim, &side),
            (&cut, &tilted),
        ];
        for (curve, surface) in pairs {
            assert_eq!(checked(curve, surface).error, 0.0, "{radius} at {at:?}");
        }
    }
}

#[test]
fn every_pair_without_one_is_fitted() {
    for (radius, at) in places() {
        let side = cylinder(at, radius, ParameterRange::FULL_TURN);
        let tilted = plane(oblique(at, 1.0), 4.0 * radius);
        let cut = ellipse(at, radius, 1.0, ParameterRange::FULL_TURN);
        let spline = spline_ellipse(at, radius);
        checked(&cut, &side);
        checked(&spline, &side);
        checked(&spline, &tilted);
    }
}

#[test]
fn the_oblique_ellipse_on_the_cylinder_is_a_cosine() {
    let at = Point3::new(1.0, 2.0, 3.0);
    let radius = 10.0;
    let side = cylinder(at, radius, ParameterRange::FULL_TURN);
    let cut = ellipse(
        at + Vector3::new(0.0, 0.0, 4.0),
        radius,
        1.0,
        ParameterRange::FULL_TURN,
    );
    let found = checked(&cut, &side);
    let swing = radius * TILT.tan();
    for t in along(ParameterRange::FULL_TURN, 500) {
        let p = found.curve.evaluate(t).unwrap();
        assert!((p.u - t).abs() * radius < 1e-4, "{} at {t}", p.u);
        assert!(
            (p.v - (4.0 + swing * t.cos())).abs() < 1e-4,
            "{} at {t}",
            p.v
        );
    }
}

/// The path starts anywhere on the circle, runs either way, and goes on past
/// the end of the domain without a jump.
#[test]
fn a_whole_closed_curve_runs_on_across_the_seam_from_anywhere() {
    let at = Point3::new(0.0, 0.0, 0.0);
    let side = cylinder(at, 2.0, ParameterRange::FULL_TURN);
    for start in [-2.0, 0.0, 1.0, PI, 4.5] {
        for up in [1.0, -1.0] {
            let domain = range(start, start + TAU);
            let cut = ellipse(at, 2.0, up, domain);
            let found = checked(&cut, &side);
            let [from, to] = [domain.start(), domain.end()].map(|t| found.curve.evaluate(t));
            let (from, to) = (from.unwrap().u, to.unwrap().u);
            assert!((to - from - up * TAU).abs() < 1e-6, "{from} to {to}");
            let lowest = from.min(to);
            assert!(
                (-ANGLE_SLACK..TAU).contains(&lowest),
                "{start} {up}: {lowest}"
            );
        }
    }
}

/// An arc across the seam of the patch, or across a patch that straddles angle
/// 0, forwards and backwards.
#[test]
fn an_arc_across_the_seam_is_not_cut() {
    let at = Point3::new(0.0, 0.0, 0.0);
    let straddling = cylinder(at, 2.0, range(-0.5, 0.5));
    let whole = cylinder(at, 2.0, ParameterRange::FULL_TURN);
    for (side, lowest) in [(&straddling, -0.4), (&whole, TAU - 0.4)] {
        for up in [1.0, -1.0] {
            // The angle is `up * t`, between -0.4 and 0.4.
            let cut = ellipse(at, 2.0, up, range(-0.4, 0.4));
            let found = checked(&cut, side);
            let ends = [-0.4, 0.4].map(|t| found.curve.evaluate(t).unwrap().u);
            assert!((ends[1] - ends[0] - up * 0.8).abs() < 1e-5, "{ends:?}");
            assert!((ends[0].min(ends[1]) - lowest).abs() < 1e-5, "{ends:?}");
        }
    }
}

/// The ellipse from angle 0 starts at exactly 0.
#[test]
fn a_start_before_the_domain_by_rounding_is_in_it() {
    let at = Point3::new(0.0, 0.0, 0.0);
    let cut = ellipse(at, 2.0, 1.0, range(0.0, 1.0));
    for (start, turns) in [
        (ANGLE_SLACK.next_down(), 0.0),
        (ANGLE_SLACK, 0.0),
        (ANGLE_SLACK.next_up(), 1.0),
    ] {
        let side = cylinder(at, 2.0, range(start, start + 3.0));
        let found = checked(&cut, &side);
        let u = found.curve.evaluate(0.0).unwrap().u;
        assert!((u - turns * TAU).abs() < 1e-6, "{u} for {start}");
    }
}

/// The line is `gap` above the plane, exactly.
#[test]
fn a_closed_form_meets_the_tolerance_at_it_and_not_under_it() {
    let gap = 2.0_f64.powi(-20);
    let at = Point3::new(0.0, 0.0, 0.0);
    let flat = plane(axes(at), 4.0);
    let across = Vector3::new(1.0, 0.0, 0.0);
    let above = Point3::new(0.0, 0.0, gap);
    let line = Line::new(above, across, range(0.0, 1.0), Tolerance::default()).unwrap();
    let asked = |linear| {
        let tolerance = Tolerance::new(linear, 1e-11).unwrap();
        intersection_pcurve(&line, &flat, tolerance).map(|found| found.error)
    };
    assert_eq!(asked(gap), Ok(gap));
    assert_eq!(asked(gap.next_up()), Ok(gap));
    assert_eq!(
        asked(gap.next_down()),
        Err(PcurveError::OffSurface { error: gap })
    );
}

/// A circle that is `gap` outside the cylinder: the bound is the gap, up to the
/// share that sampling adds.
#[test]
fn a_circle_off_its_cylinder_reports_how_far() {
    let gap = 2.0_f64.powi(-20);
    let at = Point3::new(0.0, 0.0, 0.0);
    let side = cylinder(at, 1.0, ParameterRange::FULL_TURN);
    let turn = ParameterRange::FULL_TURN;
    let rim = Circle::new(axes(at), 1.0 + gap, turn, Tolerance::default()).unwrap();
    let found = checked(&rim, &side);
    assert!(
        found.error >= gap && found.error <= 1.01 * gap,
        "{}",
        found.error
    );
}

#[test]
fn a_fit_is_refused_under_its_error_and_accepted_over_it() {
    let gap = 1e-4;
    let at = Point3::new(0.0, 0.0, 0.0);
    let side = cylinder(at, 10.0, ParameterRange::FULL_TURN);
    let cut = ellipse(at, 10.0 + gap, 1.0, ParameterRange::FULL_TURN);
    let asked = |linear| {
        let tolerance = Tolerance::new(linear, 1e-11).unwrap();
        intersection_pcurve(&cut, &side, tolerance).map(|found| found.error)
    };
    // Off by `gap` to `gap / cos(TILT)`.
    assert!(matches!(asked(0.5 * gap), Err(PcurveError::Fit(_))));
    let over = asked(4.0 * gap).unwrap();
    assert!(over >= gap && over <= 4.0 * gap, "{over}");
}

/// Rounding is up to 64 EPSILON of the size (`<=`).
#[test]
fn a_bound_of_rounding_only_is_zero() {
    let size = 1024.0;
    let most = 64.0 * f64::EPSILON * size;
    assert_eq!(without_rounding(most.next_down(), size), 0.0);
    assert_eq!(without_rounding(most, size), 0.0);
    assert_eq!(without_rounding(most.next_up(), size), most.next_up());
}

#[test]
fn another_surface_is_refused() {
    let turn = ParameterRange::FULL_TURN;
    let at = Point3::new(0.0, 0.0, 0.0);
    let tolerance = Tolerance::default();
    let rim = Circle::new(axes(at), 1.0, turn, tolerance).unwrap();
    let side = cylinder(at, 1.0, turn);
    let ball = geometry::Sphere::new(axes(at), 1.0, turn, range(-1.0, 1.0), tolerance).unwrap();
    assert!(intersection_pcurve(&rim, &side, tolerance).is_ok());
    let error = intersection_pcurve(&rim, &ball, tolerance).err();
    assert_eq!(error, Some(FitError::UnsupportedSurface.into()));
}

/// Tolerances wide enough for the tilts of the tests below to have a closed
/// form.
fn loose() -> Tolerance {
    Tolerance::new(1e-3, 1e-3).unwrap()
}

/// The reported error and, from the test's own surface, the gap at `t`.
fn error_and_gap(curve: &dyn Curve, surface: &dyn Surface, t: f64) -> (f64, f64) {
    let found = intersection_pcurve(curve, surface, loose()).unwrap();
    let p = found.curve.evaluate(t).unwrap();
    let gap = (carrier(surface, p) - curve.evaluate(t).unwrap()).length();
    (found.error, gap)
}

/// The line leaves the plane, or the ruling of the cylinder, by `gap` at one
/// end only.
#[test]
fn a_tilted_line_reports_its_far_end() {
    let gap = 1e-4;
    let at = Point3::new(0.0, 0.0, 0.0);
    let flat = plane(axes(at), 4.0);
    let side = cylinder(at, 1.0, ParameterRange::FULL_TURN);
    let surfaces: [(&dyn Surface, Point3, Vector3, Vector3); 2] = [
        (
            &flat,
            at,
            Vector3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
        ),
        (
            &side,
            Point3::new(1.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
        ),
    ];
    for (surface, foot, on, off) in surfaces {
        for [first, last] in [[gap, 0.0], [0.0, gap]] {
            let from = foot + off * first;
            let step = on + off * (last - first);
            let length = step.length();
            let line = Line::new(from, step, range(0.0, length), loose()).unwrap();
            let worst_at = if first > last { 0.0 } else { length };
            let (error, hand) = error_and_gap(&line, surface, worst_at);
            assert!((hand - gap).abs() < 1e-12, "{hand}");
            assert!((error - gap).abs() < 1e-12, "{error} for {first} {last}");
        }
    }
}

/// The unit circle tilted so that it is farthest from the plane, or the
/// cylinder, halfway between two samples, where neither `|D'|` nor `|D''|`
/// alone is near the whole of `sqrt(|D'|^2 + |D''|^2)` at the last sample.
#[test]
fn a_peak_between_two_samples_is_under_the_error() {
    let gap: f64 = 1e-4;
    let peak = 8.5 * TAU / 64.0;
    let axis = Vector3::new((peak - PI / 2.0).cos(), (peak - PI / 2.0).sin(), 0.0);
    let (sin, cos) = (gap, (1.0 - gap * gap).sqrt());
    let tilted = |v: Vector3| v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos));
    let at = Point3::new(0.0, 0.0, 0.0);
    let turned = frame(
        at,
        tilted(Vector3::new(0.0, 0.0, 1.0)),
        tilted(Vector3::new(1.0, 0.0, 0.0)),
    );
    let rim = Circle::new(turned, 1.0, ParameterRange::FULL_TURN, loose()).unwrap();
    let flat = plane(axes(at), 4.0);
    let side = cylinder(at, 1.0, ParameterRange::FULL_TURN);
    for surface in [&flat as &dyn Surface, &side] {
        let (error, most) = error_and_gap(&rim, surface, peak);
        assert!((most - gap).abs() < 1e-8, "{most}");
        assert!(error >= most && error <= 1.01 * most, "{error} for {most}");
    }
}

/// An arc that ends where `sin t` and `cos t` are both far from 0, so that a
/// wrong derivative shows.
#[test]
fn an_exact_arc_that_stops_short_is_exact() {
    let at = Point3::new(0.0, 0.0, 0.0);
    let arc = range(0.0, 1.0);
    let rim = Circle::new(axes(at), 100.0, arc, Tolerance::default()).unwrap();
    let flat = plane(axes(at), 400.0);
    let side = cylinder(at, 100.0, ParameterRange::FULL_TURN);
    assert_eq!(checked(&rim, &flat).error, 0.0);
    assert_eq!(checked(&rim, &side).error, 0.0);
}

/// Rounding grows with the distance of the surface's frame from the world
/// origin, even where the curve is near the origin.
#[test]
fn a_frame_far_from_a_near_curve_rounds_to_zero() {
    let lean = Vector3::new(0.3, 0.5, 0.8).normalized().unwrap();
    let across = lean
        .cross(Vector3::new(1.0, 0.0, 0.0))
        .normalized()
        .unwrap();
    let at = Point3::new(0.0, 0.0, 0.0);
    let base = frame(at, lean, across);
    let away = base.x_axis() * 7345.678 + base.y_axis() * 8123.456;
    let flat = plane(frame(at + away, lean, across), 2e4);
    let turn = ParameterRange::FULL_TURN;
    let rim = Circle::new(base, 1.0, turn, Tolerance::default()).unwrap();
    assert_eq!(checked(&rim, &flat).error, 0.0);
}

/// Rounding grows with the distance of the curve's own centre from the world
/// origin, even where the arc and the surface's frame are at it.
#[test]
fn an_exact_arc_near_the_origin_with_a_far_centre_rounds_to_zero() {
    let tolerance = Tolerance::default();
    for radius in [100.0, 1e3, 1e4] {
        let centre = Point3::new(TILT.cos() * radius, 0.0, TILT.sin() * radius);
        let flat = plane(oblique(Point3::new(0.0, 0.0, 0.0), 1.0), 2.0 * radius);
        let arc = range(PI - 0.5 / radius, PI + 0.5 / radius);
        let rim = Circle::new(oblique(centre, 1.0), radius, arc, tolerance).unwrap();
        assert_eq!(checked(&rim, &flat).error, 0.0, "radius {radius}");
    }
}

/// Three quarters of a turn in a thousandth of the domain: only the breaks say
/// which way round the path goes.
#[test]
fn a_spline_that_rushes_round_is_followed_through_its_breaks() {
    let at = Point3::new(0.0, 0.0, 0.0);
    let even = spline_ellipse(at, 2.0);
    let ends = [100.0, 100.05, 100.1, 100.15];
    let mut knots = vec![0.0; 3];
    knots.extend(ends[..3].iter().flat_map(|&knot| [knot; 2]));
    knots.extend([ends[3]; 3]);
    let knots = KnotVector::new(2, knots).unwrap();
    let points = even.control_points().to_vec();
    let weights = even.weights().to_vec();
    let rushed = NurbsCurve::new(knots, points, weights).unwrap();
    let side = cylinder(at, 2.0, ParameterRange::FULL_TURN);
    let stand_in = super::stand_in(&rushed, &side, Tolerance::default()).unwrap();
    let u = stand_in.u_domain();
    assert!((u.start() + u.end() - TAU).abs() < 1e-9, "{u:?}");
}
