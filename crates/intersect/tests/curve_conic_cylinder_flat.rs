//! Circles and ellipses whose distance from a cylinder's axis is flat: a peak
//! or a dip where stationary points merge, and a cylinder that osculates the
//! curve and so crosses it with no slope. Expected values are closed forms or
//! come from `events`, which shares no code with the solver.

use crate::curve_conic_cylinder::{Stream, axis_cylinder, cylinder_of, from_axis};
use crate::curve_roots::{domain, expect_points, solve};
use crate::fixtures::{cylinder, frame};
use geometry::{Curve, Cylinder, Ellipse, Frame, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use rcad_intersect::Contact::{self, Tangent, Transversal};
use rcad_intersect::CurveSurfaceIntersection;
use std::f64::consts::{PI, TAU};

/// A tenth of the default, so that the flat stretches are short.
fn tol() -> Tolerance {
    Tolerance::new(1e-6, 1e-11).unwrap()
}

/// An ellipse square to the z axis with its centre at `(x, y)` and its x axis
/// along `along`.
fn level_ellipse(
    centre: [f64; 2],
    along: [f64; 2],
    radii: (f64, f64),
    d: ParameterRange,
) -> Ellipse {
    let f = frame(
        [centre[0], centre[1], 0.0],
        [0.0, 0.0, 1.0],
        [along[0], along[1], 0.0],
    );
    Ellipse::new(f, radii.0, radii.1, d, tol()).unwrap()
}

/// The centre of curvature of the ellipse `(a cos t, b sin t)` at `t`.
pub fn centre_of_curvature(a: f64, b: f64, t: f64) -> [f64; 2] {
    let e = a * a - b * b;
    [e / a * t.cos().powi(3), -e / b * t.sin().powi(3)]
}

/// The cylinder parallel to z about `at` through the point at `t` of the
/// ellipse `(a cos t, b sin t)`.
fn about(at: [f64; 2], a: f64, b: f64, t: f64) -> Cylinder {
    let radius = (a * t.cos() - at[0]).hypot(b * t.sin() - at[1]);
    axis_cylinder([at[0], at[1], 0.0], radius)
}

fn contacts(result: &CurveSurfaceIntersection) -> Vec<Contact> {
    result.points().iter().map(|p| p.contact).collect()
}

/// A stretch of a turn on which the curve is within the tolerance of the
/// cylinder at least once, between two points outside it. It is a crossing if
/// those are on opposite sides.
#[derive(Debug)]
struct Event {
    from: f64,
    to: f64,
    contact: Contact,
}

/// The events of one turn of `curve`, from samples of its distance and the
/// golden-section refinement of each extreme sample. None if an extreme is too
/// near the tolerance for its side of it to be certain.
fn events(curve: &dyn Curve, axis: &Frame, radius: f64) -> Option<Vec<Event>> {
    let linear = tol().linear();
    let base = curve.domain().start();
    let gap = |t: f64| {
        let t = base + (t - base).rem_euclid(TAU);
        from_axis(axis, curve.evaluate(t.min(curve.domain().end())).unwrap()) - radius
    };
    let steps = 2000;
    let step = TAU / steps as f64;
    let first = (0..steps).find(|&i| gap(base + i as f64 * step).abs() > 2.0 * linear)?;
    let at = |i: usize| base + (first + i) as f64 * step;
    let mut nodes: Vec<(f64, f64)> = (0..=steps).map(|i| (at(i), gap(at(i)))).collect();
    let samples = nodes.clone();
    for w in samples.windows(3) {
        let (before, here, after) = (w[0].1, w[1].1, w[2].1);
        let sign = if here >= before && here >= after {
            -1.0
        } else if here <= before && here <= after {
            1.0
        } else {
            continue;
        };
        let (mut lo, mut hi) = (w[0].0, w[2].0);
        let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
        for _ in 0..60 {
            let (p, q) = (hi - ratio * (hi - lo), lo + ratio * (hi - lo));
            if sign * gap(p) < sign * gap(q) {
                hi = q;
            } else {
                lo = p;
            }
        }
        let extreme = gap(0.5 * (lo + hi));
        if (extreme.abs() / linear - 1.0).abs() < 0.02 {
            return None;
        }
        nodes.push((0.5 * (lo + hi), extreme));
    }
    nodes.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut events = Vec::new();
    let (mut last, mut entered) = (nodes[0], false);
    for &(t, g) in &nodes[1..] {
        if g.abs() < linear {
            entered = true;
            continue;
        }
        let crosses = (g > 0.0) != (last.1 > 0.0);
        if crosses || entered {
            let contact = if crosses { Transversal } else { Tangent };
            let (from, to) = (last.0, t);
            events.push(Event { from, to, contact });
        }
        (last, entered) = ((t, g), false);
    }
    Some(events)
}

/// Checks a whole turn against `events`: one point for each, inside its
/// stretch, of its contact. Whether the case could be checked.
fn agrees_with_the_sampler(curve: &Ellipse, cylinder: &Cylinder) -> bool {
    let Some(events) = events(curve, cylinder.frame(), cylinder.radius()) else {
        return false;
    };
    let result = solve(curve, cylinder, tol());
    let points = result.points();
    let shown = || format!("{curve:?}\n{cylinder:?}\n{events:#?}\n{points:#?}");
    assert_eq!(points.len(), events.len(), "{}", shown());
    for event in &events {
        let inside = |t: f64| {
            [0.0, TAU]
                .iter()
                .any(|k| (event.from..=event.to).contains(&(t + k)))
        };
        let mut here = points.iter().filter(|p| inside(p.parameter));
        let only = here.next().unwrap_or_else(|| panic!("{}", shown()));
        assert!(here.next().is_none(), "{}", shown());
        assert_eq!(only.contact, event.contact, "{}", shown());
        let gap = from_axis(cylinder.frame(), only.point) - cylinder.radius();
        assert!(gap.abs() < tol().linear(), "{gap}: {}", shown());
    }
    true
}

#[test]
fn a_flat_top_far_from_the_cylinder_does_not_hide_its_two_crossings() {
    // About the axis the ellipse is `(-c + a cos t, b sin t)` with
    // `b^2 = a^2 + a c`, whose distance has a triple stationary point at PI.
    // The radius `hypot(c, b)` is reached at a quarter turn.
    let cases = [
        ([-27.0, 0.0], [1.0, 0.0], (9.0, 18.0), 27.0),
        ([-1.8, -2.4], [0.6, 0.8], (1.0, 2.0), 3.0),
    ];
    for (centre, along, radii, c) in cases {
        let ellipse = level_ellipse(centre, along, radii, domain(0.0, TAU));
        let cylinder = cylinder_of(f64::hypot(c, radii.1));
        let result = solve(&ellipse, &cylinder, tol());
        let expected = [(0.5 * PI, Transversal), (1.5 * PI, Transversal)];
        expect_points(&ellipse, &cylinder, &result, tol(), &expected);
    }
}

#[test]
fn every_whole_number_flat_top_is_crossed_twice() {
    for a in 1..=12_u32 {
        for b in a + 1..=5 * a {
            if (b * b - a * a) % a != 0 {
                continue;
            }
            let (c, a, b) = (f64::from((b * b - a * a) / a), f64::from(a), f64::from(b));
            let ellipse = level_ellipse([-c, 0.0], [1.0, 0.0], (a, b), domain(0.0, TAU));
            let cylinder = cylinder_of(c.hypot(b));
            let result = solve(&ellipse, &cylinder, tol());
            let expected = [(0.5 * PI, Transversal), (1.5 * PI, Transversal)];
            expect_points(&ellipse, &cylinder, &result, tol(), &expected);
        }
    }
}

#[test]
fn a_flat_touch_is_one_tangent_point_however_its_stationary_points_split() {
    for (c, a, b) in [(5.0, 4.0, 6.0), (8.0, 1.0, 3.0), (3.0, 1.0, 2.0)] {
        for split in [0.0, 1e-15, 1e-12, 1e-9, 1e-8, -1e-12, -1e-9, -1e-8] {
            let radii = (a, b * (1.0 + split));
            let ellipse = level_ellipse([-c, 0.0], [1.0, 0.0], radii, domain(0.0, TAU));
            let result = solve(&ellipse, &cylinder_of(a + c), tol());
            assert_eq!(contacts(&result), [Tangent], "{c} {split}: {result:?}");
            let at = result.points()[0].parameter;
            assert!((at - PI).abs() < 1e-3, "{c} {split}: {at}");
        }
    }
}

#[test]
fn a_cylinder_that_osculates_an_ellipse_crosses_it_once_there() {
    for (a, b, t, shrink) in [
        (3.0, 1.0, 0.8, 1e-6),
        (3.0, 1.0, 0.8, 0.0),
        (3.0, 1.0, 0.8, -1e-6),
        (
            8.738147087027349,
            4.548712045207031,
            0.7325290866445426,
            0.0,
        ),
    ] {
        let at = centre_of_curvature(a, b, t).map(|x| x * (1.0 - shrink));
        let cylinder = about(at, a, b, t);
        let ellipse = level_ellipse([0.0; 2], [1.0, 0.0], (a, b), domain(0.0, TAU));
        let result = solve(&ellipse, &cylinder, tol());
        assert_eq!(contacts(&result), [Transversal; 2], "{shrink}: {result:?}");
        let first = result.points()[0].parameter;
        // With `shrink` positive the curve crosses three times in the band,
        // 1.4e-3 apart, and `t` is the middle one.
        assert!((first - t).abs() < 1e-4, "{first} for {t}");
    }
}

#[test]
fn dips_that_share_a_band_are_one_touch_at_the_deepest() {
    // To first order the distance is `radius + (0.5 - cos t + p sin t +
    // cos 2t)` tolerances: dips near a quarter turn either way, joined
    // through the peak at 0 within the tolerance, and a peak of 2.5 at PI.
    // The shallower dip is nearer to the cylinder but the deeper is past it.
    let (linear, radius) = (tol().linear(), 5.0);
    let radii = (radius + 1.5 * linear, radius - 0.5 * linear);
    let cylinder = cylinder_of(radius);
    for p in [0.3, -0.3] {
        let centre = [-linear, p * linear];
        let ellipse = level_ellipse(centre, [1.0, 0.0], radii, domain(-PI, PI));
        let result = solve(&ellipse, &cylinder, tol());
        assert_eq!(contacts(&result), [Tangent], "{p}: {result:?}");
        let height = |t: f64| p * t.sin() - t.cos() + (2.0 * t).cos();
        let deepest = (-3000..=3000)
            .map(|i| f64::from(i) * 1e-3)
            .min_by(|a, b| height(*a).total_cmp(&height(*b)))
            .unwrap();
        let at = result.points()[0].parameter;
        assert!((at - deepest).abs() < 2e-3, "{p}: {at} for {deepest}");
    }
}

#[test]
fn a_touch_from_inside_is_where_the_curve_is_nearest_the_cylinder() {
    // With `s = -sin t` the squared distance from the axis is
    // `(c + a s)^2 + b^2 (1 - s^2)`, largest at `s = a c / (b^2 - a^2)`, just
    // either side of a quarter turn back. There the gap is about -1e-7. At the
    // quarter turn itself it dips to -6e-7, within the tolerance too.
    let (a, dip) = (0.5, 6e-7);
    let b = f64::sqrt(a * 1.001);
    let c = 1.0 - a - dip;
    let ellipse = level_ellipse([c, 0.0], [0.0, 1.0], (b, a), domain(-PI, PI));
    let result = solve(&ellipse, &cylinder_of(1.0), tol());
    assert_eq!(contacts(&result), [Tangent], "{result:?}");
    let off = (a * c / (b * b - a * a)).acos();
    assert!(off > 0.06, "{off}");
    let at = result.points()[0].parameter;
    let error = ((at + 0.5 * PI).abs() - off).abs();
    assert!(error < 1e-6, "{at} for {off} either side");
}

#[test]
fn peaks_that_share_a_band_are_one_touch_at_the_highest() {
    // `dips_that_share_a_band_are_one_touch_at_the_deepest` from inside: the
    // distance is `radius - (0.5 - cos t + p sin t + cos 2t)` tolerances. The
    // higher peak is past the cylinder, and farther from it than the other.
    let (linear, radius) = (tol().linear(), 5.0);
    let radii = (radius - 1.5 * linear, radius + 0.5 * linear);
    let cylinder = cylinder_of(radius);
    for p in [0.3, -0.3] {
        let centre = [linear, -p * linear];
        let ellipse = level_ellipse(centre, [1.0, 0.0], radii, domain(-PI, PI));
        let result = solve(&ellipse, &cylinder, tol());
        assert_eq!(contacts(&result), [Tangent], "{p}: {result:?}");
        let height = |t: f64| t.cos() - p * t.sin() - (2.0 * t).cos();
        let highest = (-3000..=3000)
            .map(|i| f64::from(i) * 1e-3)
            .max_by(|a, b| height(*a).total_cmp(&height(*b)))
            .unwrap();
        let at = result.points()[0].parameter;
        assert!((at - highest).abs() < 2e-3, "{p}: {at} for {highest}");
    }
}

#[test]
fn an_arc_that_starts_in_an_osculating_band_crosses_only_if_the_crossing_is_after_its_start() {
    let (a, b, t) = (3.0, 1.0, 0.8);
    let at = centre_of_curvature(a, b, t).map(|x| x * (1.0 - 1e-6));
    let cylinder = about(at, a, b, t);
    // The crossing is `t`; the roots beside it are about 1.4e-3 away, and the
    // band reaches about 1e-2 either way.
    for (start, contact) in [
        (t - 4e-3, Transversal),
        (t - 1e-3, Tangent),
        (t + 1e-3, Transversal),
        (t + 4e-3, Tangent),
    ] {
        let ellipse = level_ellipse([0.0; 2], [1.0, 0.0], (a, b), domain(start, start + 1.0));
        let result = solve(&ellipse, &cylinder, tol());
        expect_points(&ellipse, &cylinder, &result, tol(), &[(start, contact)]);
    }
    for (start, end) in [(t - 0.5, t - 0.1), (t + 0.1, t + 0.5)] {
        let ellipse = level_ellipse([0.0; 2], [1.0, 0.0], (a, b), domain(start, end));
        assert!(solve(&ellipse, &cylinder, tol()).is_empty());
    }
}

#[test]
fn a_whole_ellipse_that_starts_in_an_osculating_band_keeps_its_crossing_at_the_start() {
    let (a, b, t) = (3.0, 1.0, 0.8);
    for shrink in [1e-6, 0.0, -1e-6] {
        let at = centre_of_curvature(a, b, t).map(|x| x * (1.0 - shrink));
        let cylinder = about(at, a, b, t);
        for off in [-4e-3, -1e-3, 0.0, 1e-3, 4e-3] {
            let start = t + off;
            let ellipse = level_ellipse([0.0; 2], [1.0, 0.0], (a, b), domain(start, start + TAU));
            let result = solve(&ellipse, &cylinder, tol());
            assert_eq!(contacts(&result), [Transversal; 2], "{off}: {result:?}");
            assert_eq!(result.points()[0].parameter, start);
        }
    }
}

/// A random rigid placement: where the frame's x, y and z axes go.
pub fn placement(random: &mut Stream) -> Frame {
    loop {
        let origin = Point3::new(0.0, 0.0, 0.0) + random.vector() * 20.0;
        if let Ok(f) = Frame::new(origin, random.vector(), random.vector(), tol()) {
            return f;
        }
    }
}

/// The ellipse `(a cos t, b sin t)`, tilted about its x axis so that it has
/// those semi-axes as seen along the z axis of `f`, from `start`, and the
/// cylinder of `radius` parallel to that axis about `(at[0], at[1])`.
pub fn placed_pair(
    f: &Frame,
    (a, b): (f64, f64),
    (tilt, start): (f64, f64),
    at: [f64; 2],
    radius: f64,
) -> (Ellipse, Cylinder) {
    let normal: Vector3 = f.z_axis() * tilt.cos() - f.y_axis() * tilt.sin();
    let plane = Frame::new(f.origin(), normal, f.x_axis(), tol()).unwrap();
    let d = domain(start, start + TAU);
    let ellipse = Ellipse::new(plane, a, b / tilt.cos(), d, tol()).unwrap();
    let origin = f.origin() + f.x_axis() * at[0] + f.y_axis() * at[1];
    let about = Frame::new(origin, f.z_axis(), f.x_axis(), tol()).unwrap();
    let round = cylinder(about, radius, ParameterRange::FULL_TURN, (-1e4, 1e4));
    (ellipse, round)
}

/// Zero for half the calls, else up to `10^-3` with a random exponent down to
/// `10^-16`, of either sign.
pub fn nudge(random: &mut Stream) -> f64 {
    if random.next() > 0.0 {
        return 0.0;
    }
    let size = 10f64.powf(-9.5 + 6.5 * random.next());
    size.copysign(random.next())
}

const CASES: usize = 1500;

#[test]
fn random_flat_tops_agree_with_the_sampler() {
    let mut random = Stream(0x5851_F42D_4C95_7F2D);
    let mut checked = 0;
    for _ in 0..CASES {
        let (a, c) = (3.0 + 2.5 * random.next(), 10.0 + 9.5 * random.next());
        let b = (a * a + a * c).sqrt() * (1.0 + nudge(&mut random));
        let (tilt, start) = (random.next(), PI * random.next());
        let radius = if random.next() > 0.0 {
            a + c + 10.0 * tol().linear() * nudge(&mut random) / 1e-3
        } else {
            let t = PI * random.next();
            (a * t.cos() - c).hypot(b * t.sin())
        };
        let f = placement(&mut random);
        let (ellipse, round) = placed_pair(&f, (a, b), (tilt, start), [c, 0.0], radius);
        checked += usize::from(agrees_with_the_sampler(&ellipse, &round));
    }
    assert!(checked > CASES * 8 / 10, "{checked}");
}

#[test]
fn random_osculating_cylinders_agree_with_the_sampler() {
    let mut random = Stream(0x2545_F491_4F6C_DD1D);
    let mut checked = 0;
    for _ in 0..CASES {
        let (a, b) = (5.0 + 4.5 * random.next(), 5.0 + 4.5 * random.next());
        let t = PI * random.next();
        let scale = 1.0 + nudge(&mut random);
        let at = centre_of_curvature(a, b, t).map(|x| x * scale);
        let radius = (a * t.cos() - at[0]).hypot(b * t.sin() - at[1])
            + 3.0 * tol().linear() * nudge(&mut random) / 1e-3;
        if radius < 1e-2 {
            continue;
        }
        let start = if random.next() > 0.0 {
            t + 1e-2 * random.next()
        } else {
            PI * random.next()
        };
        let f = placement(&mut random);
        let (ellipse, round) = placed_pair(&f, (a, b), (random.next(), start), at, radius);
        checked += usize::from(agrees_with_the_sampler(&ellipse, &round));
    }
    assert!(checked > CASES * 8 / 10, "{checked}");
}

#[test]
fn random_ellipses_that_hug_the_cylinder_agree_with_the_sampler() {
    // The distance from the axis varies by a few tolerances over the turn, so
    // that peaks and dips share bands in every combination.
    let mut random = Stream(0x9E37_79B9_7F4A_7C15);
    let linear = tol().linear();
    let mut checked = 0;
    for _ in 0..CASES {
        let radius = 5.0 + 4.0 * random.next();
        let (a, b) = (
            radius + 4.0 * linear * random.next(),
            radius + 4.0 * linear * random.next(),
        );
        let at = [2.0 * linear * random.next(), 2.0 * linear * random.next()];
        let f = placement(&mut random);
        let placed = (random.next(), PI * random.next());
        let (ellipse, round) = placed_pair(&f, (a, b), placed, at, radius);
        checked += usize::from(agrees_with_the_sampler(&ellipse, &round));
    }
    assert!(checked > CASES * 6 / 10, "{checked}");
}
