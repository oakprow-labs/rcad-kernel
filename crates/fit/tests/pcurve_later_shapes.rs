//! P-curves on a cone, a sphere and a torus: the bound on their error, and the
//! `(u, v)` that `fit_pcurve` works out without a map.
//!
//! Each case is one of those that have no closed form (task G4's table), and has
//! its exact path: a plane that cuts a cone obliquely, a small circle on a
//! sphere, and a Villarceau circle on a torus, on which `v = 2 pi - t`.

use crate::pcurve_boundaries::{range, tol};
use crate::pcurve_fit::{assert_promise, limits, upright};
use geometry::{
    Circle, Cone, Curve, Ellipse, Frame, GeometryError, Line, ParameterRange, Point2, Point3,
    Sphere, Surface, Torus, Vector3,
};
use nurbs::NurbsCurve2;
use rcad_fit::{FitError, PcurveFit, fit_pcurve, pcurve_error_bound};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const WHOLE: ParameterRange = ParameterRange::FULL_TURN;

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [z, x] = [z, x].map(|[x, y, z]| Vector3::new(x, y, z));
    let [a, b, c] = origin;
    Frame::new(Point3::new(a, b, c), z, x, tol()).unwrap()
}

fn fit(curve: &dyn Curve, surface: &dyn Surface, request: f64) -> Result<PcurveFit, FitError> {
    fit_pcurve(curve, surface, None, limits(request))
}

/// The largest distance between the curve and the surface at the p-curve, over
/// many parameters.
fn true_error(curve: &dyn Curve, surface: &dyn Surface, pcurve: &NurbsCurve2) -> f64 {
    let domain = curve.domain();
    let steps = 4000;
    (0..=steps)
        .map(|i| {
            let t = domain.start() + domain.length() * f64::from(i) / f64::from(steps);
            let t = t.min(domain.end());
            let uv = pcurve.point_at(t).unwrap();
            let on = surface.evaluate(uv.u, uv.v).unwrap();
            (on - curve.evaluate(t).unwrap()).length()
        })
        .fold(0.0, f64::max)
}

/// Fits at each request, holds the bound to the true error, and the p-curve to
/// `path` within `near` requests.
fn assert_follows(
    curve: &dyn Curve,
    surface: &dyn Surface,
    path: impl Fn(f64) -> Point2,
    near: f64,
) {
    let domain = curve.domain();
    for request in [1e-3, 1e-5, 1e-7] {
        let what = format!("over {domain:?}, {request:e}");
        let fit = fit(curve, surface, request).unwrap_or_else(|e| panic!("{what}: {e}"));
        assert_promise(&what, request, &fit, true_error(curve, surface, &fit.curve));
        for i in 1..50 {
            let t = domain.start() + domain.length() * f64::from(i) / 50.0;
            let (found, exact) = (fit.curve.point_at(t).unwrap(), path(t));
            let off = (found.u - exact.u).abs().max((found.v - exact.v).abs());
            assert!(
                off <= near * request,
                "{what} at {t}: {found:?}, not {exact:?}"
            );
        }
    }
}

// ---- cone ----

/// The cone of radius 4 at `v = 0` and this half angle, about the z axis.
fn cone(half_angle: f64, u: ParameterRange, v: (f64, f64)) -> Cone {
    Cone::new(upright(0.0), 4.0, half_angle, u, range(v.0, v.1), tol()).unwrap()
}

/// What the plane `z = 1 + k x` cuts from that cone. Its parameter is 0 where
/// the cone's `u` is.
fn cut_cone(half_angle: f64, k: f64, domain: ParameterRange) -> Ellipse {
    let slope = half_angle.tan();
    let at = |cos: f64| {
        let v = (1.0 + k * 4.0 * cos) / (1.0 - k * slope * cos);
        [cos * (4.0 + slope * v), v]
    };
    let ([x0, z0], [x1, z1]) = (at(1.0), at(-1.0));
    let [x, z] = [(x0 + x1) / 2.0, (z0 + z1) / 2.0];
    let along = (x0 - x).hypot(z0 - z);
    let across = ((4.0 + slope * z).powi(2) - x * x).sqrt();
    let place = frame([x, 0.0, z], [-k, 0.0, 1.0], [x0 - x, 0.0, z0 - z]);
    Ellipse::new(place, along, across, domain, tol()).unwrap()
}

#[test]
fn an_oblique_cut_of_a_cone_is_fitted_within_its_bound() {
    for (half_angle, k) in [(0.4, 0.3), (0.2, -0.5), (1.0, 0.2)] {
        for domain in [WHOLE, range(0.5, 4.0)] {
            let ellipse = cut_cone(half_angle, k, domain);
            let surface = cone(half_angle, WHOLE, (-2.0, 20.0));
            let path = |t: f64| {
                let p = ellipse.evaluate(t).unwrap();
                Point2::new(p.y.atan2(p.x).rem_euclid(TAU), p.z)
            };
            assert_follows(&ellipse, &surface, path, 1.0);
        }
    }
}

#[test]
fn a_ruling_to_the_apex_of_a_cone_keeps_its_angle() {
    let half_angle: f64 = 0.5;
    let apex = -4.0 / half_angle.tan();
    let surface = cone(half_angle, WHOLE, (apex, 3.0));
    let [from, to] = [apex, 3.0].map(|v| surface.evaluate(0.7, v).unwrap());
    for line in [
        Line::between(from, to, tol()).unwrap(),
        Line::between(to, from, tol()).unwrap(),
    ] {
        let fit = fit(&line, &surface, 1e-6).unwrap();
        assert!(true_error(&line, &surface, &fit.curve) <= fit.bound);
        for p in fit.curve.control_points() {
            assert!((p.u - 0.7).abs() < 1e-6, "{p:?}");
        }
    }
}

// ---- sphere ----

fn sphere(u: ParameterRange) -> Sphere {
    let latitude = range(-FRAC_PI_2, FRAC_PI_2);
    Sphere::new(upright(0.0), 5.0, u, latitude, tol()).unwrap()
}

/// The circle of the angular radius `size` about the direction tilted `tilt`
/// from the z axis towards x. Its parameter is 0 at its point nearest the north
/// pole.
fn on_sphere(tilt: f64, size: f64, domain: ParameterRange) -> Circle {
    let (sin, cos) = tilt.sin_cos();
    let centre = 5.0 * size.cos();
    let place = frame(
        [centre * sin, 0.0, centre * cos],
        [sin, 0.0, cos],
        [-cos, 0.0, sin],
    );
    Circle::new(place, 5.0 * size.sin(), domain, tol()).unwrap()
}

fn latitude_longitude(curve: &Circle, t: f64) -> Point2 {
    let p = curve.evaluate(t).unwrap();
    Point2::new(p.y.atan2(p.x), p.z.atan2(p.x.hypot(p.y)))
}

#[test]
fn a_small_circle_on_a_sphere_is_fitted_within_its_bound() {
    for (tilt, size) in [(1.2, 0.5), (FRAC_PI_2, 1.0), (2.0, 0.3)] {
        for domain in [WHOLE, range(0.5, 4.0)] {
            let circle = on_sphere(tilt, size, domain);
            let surface = sphere(range(-2.0, 2.0));
            assert_follows(&circle, &surface, |t| latitude_longitude(&circle, t), 1.0);
        }
    }
}

/// The circle leaves the pole, or arrives at it, with a `u` of a quarter turn:
/// the direction of its tangent there.
#[test]
fn a_path_that_ends_at_a_pole_of_a_sphere_takes_the_angle_it_leaves_with() {
    for (domain, at, u) in [
        (range(0.0, 2.0), 0.0, -FRAC_PI_2),
        (range(-2.0, 0.0), 0.0, FRAC_PI_2),
    ] {
        let circle = on_sphere(0.6, 0.6, domain);
        let surface = sphere(range(-2.0, 2.0));
        let fit = fit(&circle, &surface, 1e-6).unwrap();
        assert_promise(
            "pole",
            1e-6,
            &fit,
            true_error(&circle, &surface, &fit.curve),
        );
        let end = fit.curve.point_at(at).unwrap();
        assert!((end.u - u).abs() < 1e-6, "{end:?}");
        assert!((end.v - FRAC_PI_2).abs() < 1e-6, "{end:?}");
    }
}

#[test]
fn a_path_across_a_pole_of_a_sphere_has_no_angle() {
    let circle = on_sphere(0.6, 0.6, range(-1.0, 1.0));
    let found = fit(&circle, &sphere(range(-2.0, 2.0)), 1e-6);
    assert!(
        matches!(
            found,
            Err(FitError::Geometry(GeometryError::AmbiguousNearest { .. }))
        ),
        "{found:?}"
    );
}

// ---- torus ----

fn torus(v: ParameterRange) -> Torus {
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    Torus::new(place, 5.0, 2.0, WHOLE, v, tol()).unwrap()
}

/// The Villarceau circle of that torus that starts at its outer equator.
fn villarceau(domain: ParameterRange) -> Circle {
    let sin: f64 = 2.0 / 5.0;
    let cos = (1.0 - sin * sin).sqrt();
    let place = frame([0.0, 2.0, 0.0], [-sin, 0.0, cos], [0.0, 1.0, 0.0]);
    Circle::new(place, 5.0, domain, tol()).unwrap()
}

#[test]
fn a_villarceau_circle_goes_once_round_the_torus_both_ways() {
    let cos = (1.0 - 0.16_f64).sqrt();
    for domain in [WHOLE, range(2.5, 3.8), range(0.3, 5.9)] {
        let circle = villarceau(domain);
        let path = |t: f64| {
            let u = (5.0 * cos * t.sin()).atan2(2.0 + 5.0 * t.cos());
            Point2::new(u.rem_euclid(TAU), TAU - t)
        };
        assert_follows(&circle, &torus(WHOLE), path, 1.0);
    }
}

/// `v` is followed past the angle where `atan2` jumps, onto the turn that the
/// domain has.
#[test]
fn the_tube_angle_is_on_the_turn_that_the_domain_has() {
    let circle = villarceau(range(2.5, 3.8));
    for shift in [-TAU, 0.0, TAU] {
        let v = range(2.0 + shift, 4.0 + shift);
        let fit = fit(&circle, &torus(v), 1e-6).unwrap();
        let start = fit.curve.point_at(2.5).unwrap();
        assert!((start.v - (TAU - 2.5 + shift)).abs() < 1e-6, "{start:?}");
    }
}

#[test]
fn a_path_through_the_middle_of_the_tube_has_no_angle() {
    let line = Line::between(
        Point3::new(0.0, 4.0, 0.0),
        Point3::new(0.0, 6.0, 0.0),
        tol(),
    )
    .unwrap();
    let found = fit(&line, &torus(WHOLE), 1e-6);
    assert!(
        matches!(
            found,
            Err(FitError::Geometry(GeometryError::AmbiguousNearest { .. }))
        ),
        "{found:?}"
    );
}

// ---- the bound of a given p-curve ----

/// The p-curve of a fit, moved off by 0.01 in `v`: the bound is at least the
/// true error, and close to it.
#[test]
fn the_bound_of_a_p_curve_that_is_off_holds_the_true_error() {
    let cut = cut_cone(0.4, 0.3, WHOLE);
    let small = on_sphere(1.2, 0.5, WHOLE);
    let slant = villarceau(WHOLE);
    let cases: [(&dyn Curve, &dyn Surface); 3] = [
        (&cut, &cone(0.4, WHOLE, (-2.0, 20.0))),
        (&small, &sphere(range(-2.0, 2.0))),
        (&slant, &torus(WHOLE)),
    ];
    for (i, (curve, surface)) in cases.into_iter().enumerate() {
        let fit = fit(curve, surface, 1e-5).unwrap();
        // Towards the middle of the torus's domain, so as to stay in it.
        let lift = |p: &Point2| {
            let by = if i == 2 && p.v > PI { -0.01 } else { 0.01 };
            Point2::new(p.u, p.v + by)
        };
        let points = fit.curve.control_points().iter().map(lift).collect();
        let weights = fit.curve.weights().to_vec();
        let off = NurbsCurve2::new(fit.curve.knots().clone(), points, weights).unwrap();
        let domain = curve.domain();
        let samples: Vec<f64> = (0..2000)
            .map(|k| domain.start() + domain.length() * f64::from(k) / 2000.0)
            .collect();
        let bound = pcurve_error_bound(curve, surface, &off, &samples).unwrap();
        let error = true_error(curve, surface, &off);
        assert!(error > 1e-3, "{i}: {error:e}");
        assert!(
            error <= bound && bound <= 1.01 * error,
            "{i}: {error:e}, {bound:e}"
        );
        assert!(bound <= PI, "{i}: {bound:e}");
    }
}
