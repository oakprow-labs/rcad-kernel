//! Two cylinders where every ruling of the thinner meets the wider: two closed
//! curves. The oracle is the quadratic in the height along each ruling, worked
//! out here from the surfaces in model coordinates, and for axes at right
//! angles its square root.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, frame, range, tol};
use crate::support::{CheckOptions, check_intersection};
use crate::surface_common::{Rng, checked, solve};
use crate::surface_cylinder_sweeps::moved;
use crate::surface_cylinders::{FULL, both_ways, upright};
use crate::surface_plane_cylinder_conics::distance_to;
use geometry::{Cylinder, Point3, Surface};
use intersect::{Contact, IntersectError, SurfaceIntersection, intersect_surfaces};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, TAU};

/// The cylinder of radius `radius` whose axis makes `angle` with z in the xz
/// plane and passes through `(0, apart, 0)`, between `-reach` and `reach`.
fn slanted(radius: f64, angle: f64, apart: f64, reach: f64) -> Cylinder {
    let (sin, cos) = angle.sin_cos();
    let f = frame([0.0, apart, 0.0], [sin, 0.0, cos], [cos, 0.0, -sin]);
    cylinder(f, radius, FULL, (-reach, reach))
}

/// The two points of the ruling of `a` at `u` that are on the surface of `b`,
/// the lower height first: the roots of `|d|^2 - (d.z)^2 = s^2` with `d` from
/// the origin of `b`, which is a quadratic in the height.
fn on_ruling(a: &Cylinder, b: &Cylinder, u: f64) -> Option<[Point3; 2]> {
    let (one, two) = (a.frame(), b.frame());
    let out = one.x_axis() * u.cos() + one.y_axis() * u.sin();
    let foot = one.origin() + out * a.radius();
    let (d, up, z) = (foot - two.origin(), one.z_axis(), two.z_axis());
    let half = d.dot(up) - d.dot(z) * up.dot(z);
    let square = 1.0 - up.dot(z).powi(2);
    let rest = d.dot(d) - d.dot(z).powi(2) - b.radius() * b.radius();
    let under = half * half - square * rest;
    (under >= 0.0).then(|| [-1.0, 1.0].map(|k| foot + up * ((k * under.sqrt() - half) / square)))
}

/// Whether `point` is inside the turn and heights of `patch` by `margin`, or
/// outside by no more than it if it is negative.
fn inside(patch: &Cylinder, point: Point3, margin: f64) -> bool {
    let f = patch.frame();
    let d = point - f.origin();
    let height = d.dot(f.z_axis());
    let angle = d.dot(f.y_axis()).atan2(d.dot(f.x_axis()));
    let (turn, heights) = (patch.u_domain(), patch.v_domain());
    let past = (angle - turn.start() - margin).rem_euclid(TAU);
    let turned = turn.length() >= TAU || past <= turn.length() - 2.0 * margin;
    turned && height >= heights.start() + margin && height <= heights.end() - margin
}

/// Every point of the rulings of `a` that is inside both patches is within the
/// tolerance of the result.
fn expect_all_rulings(a: &Cylinder, b: &Cylinder, result: &SurfaceIntersection, within: f64) {
    for i in 0..90 {
        let u = TAU * f64::from(i) / 90.0 + 0.01;
        let found = on_ruling(a, b, u).expect("every ruling meets the other");
        for p in found {
            if inside(a, p, 1e-6) && inside(b, p, 1e-6) {
                let off = distance_to(result, p);
                assert!(off < within, "{u}: {p:?} is {off} from the result");
            }
        }
    }
}

/// Every curve is within its stated error of both surfaces, at many points.
fn expect_on_both(a: &Cylinder, b: &Cylinder, result: &SurfaceIntersection) {
    for curve in result.curves() {
        assert!(curve.error <= tol().linear(), "{}", curve.error);
        let domain = curve.curve.domain();
        for i in 0..=4000 {
            let t = domain.start() + domain.length() * f64::from(i) / 4000.0;
            let p = curve.curve.evaluate(t.min(domain.end())).unwrap();
            for c in [a, b] {
                let d = p - c.frame().origin();
                let off = d.cross(c.frame().z_axis()).length() - c.radius();
                assert!(
                    off.abs() <= curve.error + 1e-11,
                    "{t}: {off} {}",
                    curve.error
                );
            }
        }
    }
}

/// The result is two closed curves of crossing surfaces and nothing else.
fn expect_two_loops(result: &SurfaceIntersection) {
    assert_eq!(result.curves().len(), 2, "{result:?}");
    assert!(result.points().is_empty(), "{result:?}");
    for curve in result.curves() {
        assert!(curve.closed, "{result:?}");
        assert_eq!(curve.contact, Contact::Transversal);
    }
}

/// The curves of two results at the same parameters are the same points.
fn expect_same_curves(one: &SurfaceIntersection, two: &SurfaceIntersection) {
    assert_eq!(one.curves().len(), two.curves().len());
    for (x, y) in one.curves().iter().zip(two.curves()) {
        assert_eq!(x.curve.domain(), y.curve.domain());
        let domain = x.curve.domain();
        for i in 0..=100 {
            let t = domain.start() + domain.length() * f64::from(i) / 100.0;
            let t = t.min(domain.end());
            assert_eq!(x.curve.evaluate(t).unwrap(), y.curve.evaluate(t).unwrap());
        }
    }
}

#[test]
fn axes_at_right_angles_cross_in_the_two_curves_of_the_square_root() {
    // The wider lies along x, `apart` along y: a point of the thinner at angle
    // `t` meets it at the heights `±sqrt(s^2 - (r sin t - apart)^2)`.
    for (radius, other, apart) in [(1.0, 2.0, 0.0), (1.0, 2.0, 0.5), (3.0, 7.0, -2.0)] {
        let a = upright(0.0, 0.0, radius, FULL, (-10.0, 10.0));
        let b = slanted(other, FRAC_PI_2, apart, 10.0);
        let results = both_ways(&a, &b).map(|(first, second)| checked(first, second));
        expect_same_curves(&results[0], &results[1]);
        for result in &results {
            expect_two_loops(result);
            expect_on_both(&a, &b, result);
            for i in 0..90 {
                let t = TAU * f64::from(i) / 90.0 + 0.01;
                let height = (other * other - (radius * t.sin() - apart).powi(2)).sqrt();
                for z in [height, -height] {
                    let p = Point3::new(radius * t.cos(), radius * t.sin(), z);
                    assert!(distance_to(result, p) < tol().linear(), "{radius} {t}");
                }
            }
        }
    }
}

#[test]
fn skew_axes_at_any_angle_follow_the_quadratic_on_each_ruling() {
    for (radius, other, angle, apart) in [
        (1.0, 3.0, FRAC_PI_3, 1.0),
        (2.0, 2.5, 1.2, 0.25),
        (1.0, 3.0, 0.3, -1.5),
        (5.0, 9.0, 0.05, 2.0),
        (1.0, 3.0, FRAC_PI_3, 0.0),
    ] {
        let reach = 2.0 * (radius + other) / angle.sin();
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, apart, reach);
        let results = both_ways(&a, &b).map(|(first, second)| checked(first, second));
        expect_same_curves(&results[0], &results[1]);
        for result in &results {
            expect_two_loops(result);
            expect_on_both(&a, &b, result);
            expect_all_rulings(&a, &b, result, tol().linear());
        }
    }
}

#[test]
fn radii_from_a_hundredth_of_a_millimetre_to_ten_metres() {
    for (radius, other, angle, apart) in [
        (1e-2, 5e-2, FRAC_PI_3, 0.01),
        (1e-2, 1e4, FRAC_PI_2, 300.0),
        (500.0, 1000.0, FRAC_PI_3, 100.0),
        (2000.0, 1e4, 1.4, 1500.0),
    ] {
        let reach = 2.0 * (radius + other) / angle.sin();
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, apart, reach);
        for (first, second) in both_ways(&a, &b) {
            let result = solve(first, second, tol());
            expect_two_loops(&result);
            expect_on_both(&a, &b, &result);
            expect_all_rulings(&a, &b, &result, tol().linear());
        }
    }
}

#[test]
fn moving_both_cylinders_moves_the_curves() {
    let a = upright(0.0, 0.0, 2.0, FULL, (-20.0, 20.0));
    let b = slanted(3.0, FRAC_PI_3, 0.5, 20.0);
    let still = checked(&a, &b);
    let mut rng = Rng::new(1501);
    for case in 0..8 {
        let motion = rng.motion();
        let (p, q) = (moved(&a, &motion), moved(&b, &motion));
        let result = solve(&p, &q, tol());
        expect_two_loops(&result);
        check_intersection(&p, &q, &result, tol(), &CheckOptions::default());
        for curve in still.curves() {
            let domain = curve.curve.domain();
            for i in 0..=40 {
                let t = domain.start() + domain.length() * f64::from(i) / 40.0;
                let at = curve.curve.evaluate(t.min(domain.end())).unwrap();
                let at = motion.apply_point(at).unwrap();
                let off = distance_to(&result, at);
                assert!(off < tol().linear(), "{case}: {off}");
            }
        }
    }
}

#[test]
fn the_farthest_ruling_is_judged_against_the_tolerance_inside_the_wider() {
    // The ruling of the thinner farthest from the other axis is `apart + 1`
    // from it, and the wider has radius 2: the two curves need that to be the
    // tolerance or more inside (`<=`).
    let step = BINARY / 1024.0;
    let a = upright(0.0, 0.0, 1.0, FULL, (-10.0, 10.0));
    for (short, two) in [
        (BINARY + step, true),
        (BINARY, true),
        (BINARY - step, false),
    ] {
        let b = slanted(2.0, FRAC_PI_2, 1.0 - short, 10.0);
        for (first, second) in both_ways(&a, &b) {
            let result = intersect_surfaces(first, second, binary_tol());
            if two {
                let result = result.unwrap();
                expect_two_loops(&result);
                check_intersection(
                    first,
                    second,
                    &result,
                    binary_tol(),
                    &CheckOptions::default(),
                );
            } else {
                assert!(result.is_err(), "{short}: {result:?}");
            }
        }
    }
}

#[test]
fn a_thinner_cylinder_that_barely_stays_inside_keeps_two_curves() {
    // The two curves come within `2 sqrt(2 s g) / sin a` of each other, with
    // `g` the margin, and turn there within `sqrt(2 g / r)` radians.
    for (radius, other, angle) in [(1.0, 2.0, FRAC_PI_2), (1000.0, 2000.0, 1.0)] {
        let margin = 2.0 * tol().linear();
        let reach = 3.0 * other / angle.sin();
        let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
        let b = slanted(other, angle, other - radius - margin, reach);
        for (first, second) in both_ways(&a, &b) {
            let result = solve(first, second, tol());
            expect_two_loops(&result);
            expect_on_both(&a, &b, &result);
            expect_all_rulings(&a, &b, &result, 2.0 * tol().linear());
        }
    }
}

#[test]
fn cylinders_the_tolerance_or_more_apart_do_not_meet() {
    let step = BINARY / 1024.0;
    let a = upright(0.0, 0.0, 1.0, FULL, (-10.0, 10.0));
    for (gap, empty) in [
        (BINARY + step, true),
        (BINARY, true),
        (BINARY - step, false),
    ] {
        let b = slanted(2.0, FRAC_PI_2, 3.0 + gap, 10.0);
        for (first, second) in both_ways(&a, &b) {
            let result = intersect_surfaces(first, second, binary_tol());
            match result {
                Ok(found) if empty => assert!(found.is_empty(), "{found:?}"),
                Err(IntersectError::UnsupportedSurface) if !empty => {}
                other => panic!("{gap}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_cylinder_thinner_than_the_tolerance_is_refused() {
    let a = upright(0.0, 0.0, 0.5 * BINARY, FULL, (-1.0, 1.0));
    let b = slanted(2.0, FRAC_PI_2, 0.0, 10.0);
    for (first, second) in both_ways(&a, &b) {
        assert_eq!(
            intersect_surfaces(first, second, binary_tol()).unwrap_err(),
            IntersectError::UnsupportedSurface
        );
    }
}

#[test]
fn the_curves_are_cut_to_both_turns_and_heights() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let part = |turn, height| cylinder(f, 1.0, turn, height);
    let base = slanted(2.0, FRAC_PI_3, 0.5, 20.0);
    let g = *base.frame();
    let cases = [
        // A part of the thinner's turn, across the seam of its angle.
        (part(range(-1.0, 1.5), (-10.0, 10.0)), base),
        // A part of its heights, which the curves enter and leave.
        (part(FULL, (1.5, 2.5)), base),
        // A part of the wider's turn and of its heights.
        (
            part(FULL, (-10.0, 10.0)),
            cylinder(g, 2.0, range(0.5, 2.5), (-20.0, 20.0)),
        ),
        (
            part(FULL, (-10.0, 10.0)),
            cylinder(g, 2.0, FULL, (0.5, 1.5)),
        ),
        (
            part(range(0.5, 4.0), (-2.0, 3.0)),
            cylinder(g, 2.0, range(-2.0, 2.0), (-1.0, 2.0)),
        ),
    ];
    for (a, b) in cases {
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            assert!(!result.curves().is_empty(), "{result:?}");
            assert!(result.curves().iter().all(|c| !c.closed), "{result:?}");
            expect_on_both(&a, &b, &result);
            expect_all_rulings(&a, &b, &result, tol().linear());
            for curve in result.curves() {
                let domain = curve.curve.domain();
                for i in 0..=200 {
                    let t = domain.start() + domain.length() * f64::from(i) / 200.0;
                    let p = curve.curve.evaluate(t.min(domain.end())).unwrap();
                    assert!(inside(&a, p, -1e-5) && inside(&b, p, -1e-5), "{t}: {p:?}");
                }
            }
        }
    }
}

#[test]
fn a_rim_that_a_curve_only_grazes_holds_points_or_short_arcs() {
    // At right angles with the axes 0.5 apart, the upper curve is highest, 2
    // up, where `sin t = 0.5`: at two angles.
    let b = slanted(2.0, FRAC_PI_2, 0.5, 10.0);
    for (rim, curves, points) in [(2.0 - 1e-3, 2, 0), (2.0, 0, 2), (2.0 + 1e-3, 0, 0)] {
        let a = upright(0.0, 0.0, 1.0, FULL, (rim, 5.0));
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            assert_eq!(result.curves().len(), curves, "{rim}: {result:?}");
            assert_eq!(result.points().len(), points, "{rim}: {result:?}");
            for found in result.points() {
                assert!((found.point.z - 2.0).abs() < 1e-9, "{result:?}");
                assert!((found.point.y - 0.5).abs() < 1e-7, "{result:?}");
            }
        }
    }
}
