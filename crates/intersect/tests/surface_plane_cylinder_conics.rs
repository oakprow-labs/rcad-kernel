//! A leaning plane with a cylinder: a circle or an ellipse, cut to both
//! patches, against closed forms worked out in the cylinder's angle.

use crate::fixtures::{cylinder, frame, plane, range, tol};
use crate::surface_common::{Rng, all_ends, assert_same_ends, checked, solve};
use crate::surface_moved_patches::motion;
use geometry::{Circle, Cylinder, Ellipse, ParameterRange, Plane, Point2, Point3, Surface};
use rcad_intersect::{Contact, IntersectionCurve, PointKind, SurfaceIntersection};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_4, PI, TAU};

pub const WIDE: (f64, f64) = (-5.0, 5.0);

/// The cylinder about the z axis, `u` over `turn`, z in `height`.
pub fn round_of(radius: f64, turn: ParameterRange, height: (f64, f64)) -> Cylinder {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, radius, turn, height)
}

/// The plane z = `z`, `u` along x and `v` along y.
pub fn level(z: f64, u: (f64, f64), v: (f64, f64)) -> Plane {
    plane(frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), u, v)
}

/// The plane z = `z0` - x tan(`angle`), `u` down its slope and `v` along y.
pub fn tilted(angle: f64, z0: f64, u: (f64, f64), v: (f64, f64)) -> Plane {
    let (sin, cos) = angle.sin_cos();
    let f = frame([0.0, 0.0, z0], [sin, 0.0, cos], [cos, 0.0, -sin]);
    plane(f, u, v)
}

/// The point at the angle `u` of the cylinder of radius `r` on the plane
/// z = `z0` - x tan(`angle`).
fn on_ellipse(r: f64, angle: f64, z0: f64, u: f64) -> Point3 {
    Point3::new(r * u.cos(), r * u.sin(), z0 - r * angle.tan() * u.cos())
}

fn on_circle(r: f64, z: f64, u: f64) -> [f64; 3] {
    [r * u.cos(), r * u.sin(), z]
}

pub fn samples(curve: &IntersectionCurve) -> Vec<Point3> {
    let domain = curve.curve.domain();
    (0..=64)
        .map(|i| {
            let t = domain.start() + domain.length() * f64::from(i) / 64.0;
            curve.curve.evaluate(t.min(domain.end())).unwrap()
        })
        .collect()
}

pub fn is_circle(curve: &IntersectionCurve) -> bool {
    curve.curve.as_any().is::<Circle>()
}

pub fn is_ellipse(curve: &IntersectionCurve) -> bool {
    curve.curve.as_any().is::<Ellipse>()
}

/// The one curve of a result that has no points.
pub fn only_curve(result: &SurfaceIntersection) -> &IntersectionCurve {
    assert!(result.points().is_empty(), "{result:?}");
    let [curve] = result.curves() else {
        panic!("{result:?}")
    };
    curve
}

/// The distance from `p` to the nearest curve or point of the result, found by
/// sampling each curve and closing in on the nearest sample.
pub fn distance_to(result: &SurfaceIntersection, p: Point3) -> f64 {
    let curves = result.curves().iter().map(|c| {
        let domain = c.curve.domain();
        let held = |t: f64| t.clamp(domain.start(), domain.end());
        let off = |t: f64| (c.curve.evaluate(t).unwrap() - p).length();
        let nearer = |a: &f64, b: &f64| off(*a).total_cmp(&off(*b));
        let mut step = domain.length() / 256.0;
        let samples = (0..=256).map(|i| held(domain.start() + step * f64::from(i)));
        let mut best = samples.min_by(nearer).unwrap();
        for _ in 0..60 {
            let around = [best - step, best, best + step].map(held);
            best = around.into_iter().min_by(nearer).unwrap();
            step /= 2.0;
        }
        off(best)
    });
    let points = result.points().iter().map(|q| (q.point - p).length());
    curves.chain(points).fold(f64::INFINITY, f64::min)
}

/// The open curves run between the points at these angles, and through the
/// point at the angle halfway between them.
fn expect_arcs(result: &SurfaceIntersection, at: impl Fn(f64) -> [f64; 3], arcs: &[(f64, f64)]) {
    assert!(result.points().is_empty(), "{result:?}");
    let point = |u| {
        let p = at(u);
        Point3::new(p[0], p[1], p[2])
    };
    let ends: Vec<[Point3; 2]> = arcs.iter().map(|&(a, b)| [point(a), point(b)]).collect();
    assert_same_ends(&all_ends(result), &ends, 1e-9);
    for &(a, b) in arcs {
        let middle = point((a + b) / 2.0);
        assert!(distance_to(result, middle) < 1e-9, "{middle:?}: {result:?}");
    }
    for curve in result.curves() {
        assert_eq!(curve.contact, Contact::Transversal);
        assert!(!curve.closed && curve.error < tol().linear(), "{curve:?}");
    }
}

#[test]
fn a_square_plane_cuts_a_circle() {
    let flat = level(1.0, WIDE, WIDE);
    let round = round_of(2.0, ParameterRange::FULL_TURN, (0.0, 3.0));
    for (first, second) in [
        (&flat as &dyn Surface, &round as &dyn Surface),
        (&round, &flat),
    ] {
        let result = checked(first, second);
        let curve = only_curve(&result);
        assert!(is_circle(curve));
        assert_eq!(
            (curve.closed, curve.contact, curve.error),
            (true, Contact::Transversal, 0.0)
        );
        assert_eq!(curve.curve.domain(), ParameterRange::FULL_TURN);
        for p in samples(curve) {
            assert!((p.x.hypot(p.y) - 2.0).abs() < 1e-12 && (p.z - 1.0).abs() < 1e-12);
        }
    }
}

#[test]
fn a_leaning_plane_cuts_an_ellipse_that_is_a_cosine_on_the_cylinder() {
    let round = round_of(2.0, ParameterRange::FULL_TURN, (-10.0, 10.0));
    for (angle, down) in [(0.5, false), (-0.5, false), (1.2, false), (0.5, true)] {
        let (sin, cos) = f64::sin_cos(angle);
        // The same plane, facing up or down.
        let side = if down { -1.0 } else { 1.0 };
        let f = frame(
            [0.0, 0.0, 1.5],
            [side * sin, 0.0, side * cos],
            [cos, 0.0, -sin],
        );
        let flat = plane(f, (-12.0, 12.0), WIDE);
        for (first, second) in [
            (&flat as &dyn Surface, &round as &dyn Surface),
            (&round, &flat),
        ] {
            let result = checked(first, second);
            let curve = only_curve(&result);
            assert!(is_ellipse(curve) && curve.closed, "{curve:?}");
            assert_eq!(curve.contact, Contact::Transversal);
            assert!(curve.error <= tol().linear(), "{}", curve.error);
            assert_eq!(curve.curve.domain(), ParameterRange::FULL_TURN);
            let on_round: &dyn Surface = &round;
            let pcurve = if std::ptr::addr_eq(second, on_round) {
                &curve.pcurve_second
            } else {
                &curve.pcurve_first
            };
            // v = v0 + A cos t, with v0 = 1.5 and A of the size r tan(angle).
            let amplitude = pcurve.evaluate(0.0).unwrap().v - 1.5;
            assert!((amplitude.abs() - 2.0 * angle.abs().tan()).abs() < 1e-5);
            for i in 0..=100 {
                let t = TAU * f64::from(i) / 100.0;
                let uv = pcurve.evaluate(t.min(TAU)).unwrap();
                let p = curve.curve.evaluate(t.min(TAU)).unwrap();
                assert!((uv.v - 1.5 - amplitude * t.cos()).abs() < 1e-5, "{t}");
                assert!(
                    (p - on_ellipse(2.0, angle, 1.5, uv.u)).length() < 1e-5,
                    "{t}"
                );
            }
        }
    }
}

#[test]
fn the_patch_of_the_plane_cuts_the_circle_and_the_ellipse_to_arcs() {
    let round = round_of(2.0, ParameterRange::FULL_TURN, (-10.0, 10.0));
    // x from 0 on both.
    let flat = level(1.0, (0.0, 5.0), WIDE);
    let leaning = tilted(0.5, 0.0, (0.0, 5.0), WIDE);
    let half = [(-FRAC_PI_2, FRAC_PI_2)];
    for (first, second) in [
        (&flat as &dyn Surface, &round as &dyn Surface),
        (&round, &flat),
    ] {
        expect_arcs(&checked(first, second), |u| on_circle(2.0, 1.0, u), &half);
    }
    let at = |u| {
        let p = on_ellipse(2.0, 0.5, 0.0, u);
        [p.x, p.y, p.z]
    };
    expect_arcs(&checked(&leaning, &round), at, &half);
}

#[test]
fn a_part_turn_keeps_the_arcs_inside_it() {
    let flat = level(1.0, WIDE, WIDE);
    let leaning = tilted(0.5, 0.0, WIDE, WIDE);
    for (turn, arc) in [
        ((0.0, FRAC_PI_2), (0.0, FRAC_PI_2)),
        ((3.0 * FRAC_PI_2, 5.0 * FRAC_PI_2), (-FRAC_PI_2, FRAC_PI_2)),
        ((-3.0 * PI, -2.0 * PI), (PI, TAU)),
        ((PI - 0.3, PI + 0.3), (PI - 0.3, PI + 0.3)),
        ((-0.5, 0.5), (-0.5, 0.5)),
    ] {
        let round = round_of(2.0, range(turn.0, turn.1), (-10.0, 10.0));
        expect_arcs(&checked(&flat, &round), |u| on_circle(2.0, 1.0, u), &[arc]);
        let at = |u| {
            let p = on_ellipse(2.0, 0.5, 0.0, u);
            [p.x, p.y, p.z]
        };
        expect_arcs(&checked(&round, &leaning), at, &[arc]);
    }
}

#[test]
fn the_heights_of_the_cylinder_cut_an_ellipse_to_two_arcs() {
    // x + z = 0, so that z = -2 cos u on the cylinder of radius 2.
    let flat = tilted(FRAC_PI_4, 0.0, WIDE, WIDE);
    let round = round_of(2.0, ParameterRange::FULL_TURN, (-1.0, 1.0));
    let at = |u: f64| {
        let p = on_ellipse(2.0, FRAC_PI_4, 0.0, u);
        [p.x, p.y, p.z]
    };
    let arcs = [
        (FRAC_PI_3, 2.0 * FRAC_PI_3),
        (4.0 * FRAC_PI_3, 5.0 * FRAC_PI_3),
    ];
    expect_arcs(&checked(&flat, &round), at, &arcs);
    expect_arcs(&checked(&round, &flat), at, &arcs);
}

/// The one isolated point of the result, with its parameters.
fn only_point(result: &SurfaceIntersection) -> (Point3, Point2, Point2) {
    assert!(result.curves().is_empty(), "{result:?}");
    let [point] = result.points() else {
        panic!("{result:?}")
    };
    assert_eq!(point.kind, PointKind::Isolated);
    (point.point, point.uv_first, point.uv_second)
}

#[test]
fn a_conic_that_only_touches_a_patch_gives_a_point() {
    let near = |a: Point2, u: f64, v: f64| (a.u - u).abs() < 1e-7 && (a.v - v).abs() < 1e-7;
    // The circle's largest x is where the patch of the plane starts.
    let flat = level(1.0, (2.0, 5.0), WIDE);
    let round = round_of(2.0, ParameterRange::FULL_TURN, (0.0, 3.0));
    let (point, on_flat, on_round) = only_point(&checked(&flat, &round));
    assert!((point - Point3::new(2.0, 0.0, 1.0)).length() < 1e-9);
    assert!(
        near(on_flat, 2.0, 0.0) && near(on_round, 0.0, 1.0),
        "{on_round:?}"
    );
    // The top of the ellipse, z = 2, is where the cylinder starts.
    let leaning = tilted(FRAC_PI_4, 0.0, (-12.0, 12.0), WIDE);
    let above = round_of(2.0, ParameterRange::FULL_TURN, (2.0, 5.0));
    let (point, on_round, _) = only_point(&checked(&above, &leaning));
    assert!((point - Point3::new(-2.0, 0.0, 2.0)).length() < 1e-7);
    assert!(near(on_round, PI, 2.0), "{on_round:?}");

    let pairs: [(&dyn Surface, &dyn Surface, Point3); 2] = [
        (&flat, &round, Point3::new(2.0, 0.0, 1.0)),
        (&leaning, &above, Point3::new(-2.0, 0.0, 2.0)),
    ];
    let mut rng = Rng::new(1321);
    for (first, second, at) in pairs {
        for case in 0..100 {
            let m = rng.motion();
            let (first, second) = (first.moved(&m).unwrap(), second.moved(&m).unwrap());
            let result = solve(first.as_ref(), second.as_ref(), tol());
            let (point, ..) = only_point(&result);
            let off = (point - m.apply_point(at).unwrap()).length();
            assert!(off < tol().linear(), "{case}: {off}");
        }
    }
}

#[test]
fn a_moved_cap_keeps_its_circle() {
    let mut rng = Rng::new(1322);
    for radius in [2.0, 1e4] {
        for turn in [ParameterRange::FULL_TURN, range(0.0, PI)] {
            let round = round_of(radius, turn, (0.0, 3.0));
            let reach = (-2.0 * radius, 2.0 * radius);
            let cap = level(3.0, reach, reach);
            for case in 0..100 {
                let m = rng.motion();
                let (cap, round) = (cap.moved(&m).unwrap(), round.moved(&m).unwrap());
                let result = solve(cap.as_ref(), round.as_ref(), tol());
                let curve = only_curve(&result);
                assert!(is_circle(curve), "{case}");
                assert_eq!(curve.closed, turn == ParameterRange::FULL_TURN, "{case}");
                let far = Point3::new(0.0, radius, 3.0);
                assert!(
                    distance_to(&result, m.apply_point(far).unwrap()) < tol().linear(),
                    "{case}: {result:?}"
                );
            }
        }
    }
}

/// A diagonal cut from one rim of a cylinder to the other: the ellipse is
/// inside the heights all round, touching both ends of them.
#[test]
fn a_cut_from_rim_to_rim_keeps_the_whole_ellipse_when_moved() {
    let height = 100.0 * 0.6_f64.tan();
    let round = round_of(100.0, ParameterRange::FULL_TURN, (-height, height));
    let flat = tilted(0.6, 0.0, (-200.0, 200.0), (-200.0, 200.0));
    let result = checked(&flat, &round);
    assert!(is_ellipse(only_curve(&result)));
    let mut rng = Rng::new(1323);
    for case in 0..25 {
        let m = rng.motion();
        let (flat, round) = (flat.moved(&m).unwrap(), round.moved(&m).unwrap());
        let result = solve(flat.as_ref(), round.as_ref(), tol());
        let curve = only_curve(&result);
        assert!(curve.closed && is_ellipse(curve), "{case}: {result:?}");
    }
}

/// Steep cuts from rim to rim: rounding leaves the ellipse past the heights by
/// far more than the fit of a p-curve takes for the end of a domain.
#[test]
fn a_steep_cut_from_rim_to_rim_keeps_the_whole_ellipse_when_moved() {
    let mut rng = Rng::new(1324);
    for (radius, height) in [(1.0, 500.0), (2.0, 1000.0)] {
        let round = round_of(radius, ParameterRange::FULL_TURN, (-height, height));
        // z = -x height / radius.
        let slope: f64 = height / radius;
        let f = frame([0.0; 3], [slope, 0.0, 1.0], [1.0, 0.0, -slope]);
        let along = (-2.0 * height, 2.0 * height);
        let flat = plane(f, along, (-2.0 * radius, 2.0 * radius));
        for case in 0..6 {
            // Little or no shift, so that a fit's own rounding is small too.
            let m = motion(&mut rng, 4 * case + case % 2);
            let (flat, round) = (flat.moved(&m).unwrap(), round.moved(&m).unwrap());
            let result = solve(flat.as_ref(), round.as_ref(), tol());
            let curve = only_curve(&result);
            assert!(curve.closed && is_ellipse(curve), "{radius} {case}");
            assert!(curve.error <= tol().linear(), "{}", curve.error);
            // The p-curve stays in the cylinder's domain and on the ellipse.
            let domain = curve.curve.domain();
            for i in 0..=1000 {
                let t = domain.start() + domain.length() * f64::from(i) / 1000.0;
                let t = t.min(domain.end());
                let uv = curve.pcurve_second.evaluate(t).unwrap();
                assert!(
                    round.v_domain().check(uv.v).is_ok(),
                    "{radius} {case}: {uv:?}"
                );
                let turns = (uv.u / TAU).floor() * TAU;
                let on = round.evaluate(uv.u - turns, uv.v).unwrap();
                let off = (on - curve.curve.evaluate(t).unwrap()).length();
                assert!(off <= curve.error + 1e-9, "{radius} {case} {t}: {off}");
            }
        }
    }
}

/// 100 km out the rounding is 4e-6 mm, under half of the tolerance: a plane
/// that goes that little past the heights is not cut there, and the p-curve
/// takes it as part of its error.
#[test]
fn an_ellipse_past_the_heights_by_the_rounding_far_out_is_not_cut() {
    let far = [0.0, 0.0, 1e8];
    let t = tol().linear();
    // x + z = 0 about that point, so that z goes 2 to each side of it.
    let (sin, cos) = FRAC_PI_4.sin_cos();
    let flat = plane(frame(far, [sin, 0.0, cos], [cos, 0.0, -sin]), WIDE, WIDE);
    let axis = frame(far, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for (share, closed) in [(0.3, true), (0.45, false)] {
        let heights = (-10.0, 2.0 - share * t);
        let round = cylinder(axis, 2.0, ParameterRange::FULL_TURN, heights);
        let result = solve(&flat, &round, tol());
        let curve = only_curve(&result);
        assert_eq!(curve.closed, closed, "{share}: {result:?}");
        assert!(curve.error <= t, "{share}: {}", curve.error);
        let domain = curve.curve.domain();
        for i in 0..=1000 {
            let at = domain.start() + domain.length() * f64::from(i) / 1000.0;
            let uv = curve.pcurve_second.evaluate(at.min(domain.end())).unwrap();
            assert!(round.v_domain().check(uv.v).is_ok(), "{share}: {uv:?}");
        }
    }
}
