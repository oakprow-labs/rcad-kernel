//! Circles and ellipses with a cylinder. Each root is chosen first and the
//! curve or the cylinder built through it; the boundaries use a power-of-two
//! tolerance, so that a gap of exactly the tolerance is exact.

use crate::curve_roots::{binary_tol, domain, expect_points, solve, vector};
use crate::fixtures::{cylinder, frame, range, tol};
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, GeometryError, ParameterRange, Point3, Vector3,
};
use numeric::Tolerance;
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::{CurveSurfaceIntersection, IntersectError, intersect_curve_surface};
use std::f64::consts::{PI, TAU};

const DOMAINS: [(f64, f64); 5] = [
    (0.0, TAU),
    (-PI, PI),
    (4.0 * PI, 6.0 * PI),
    (3.0, 3.0 + TAU),
    (0.4, 2.9),
];

/// The distance of `p` from the axis of `frame`.
pub fn from_axis(frame: &Frame, p: Point3) -> f64 {
    let v = p - frame.origin();
    (v - frame.z_axis() * v.dot(frame.z_axis())).length()
}

/// The parameters in `d` where `curve` is `radius` from the axis of `frame`,
/// found by sampling the signed distance and bisecting every sign change, a
/// zero counting as negative. It shares no code with the solver.
fn sampled_roots(curve: &dyn Curve, frame: &Frame, radius: f64, d: ParameterRange) -> Vec<f64> {
    let h = |t: f64| from_axis(frame, curve.evaluate(t).unwrap()) - radius;
    let steps = 20000;
    let at = |i: usize| (d.start() + (d.end() - d.start()) * i as f64 / steps as f64).min(d.end());
    let mut roots = Vec::new();
    for i in 0..steps {
        let (mut lo, mut hi) = (at(i), at(i + 1));
        if (h(lo) > 0.0) != (h(hi) > 0.0) {
            let rising = h(hi) > 0.0;
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if (h(mid) > 0.0) == rising {
                    hi = mid;
                } else {
                    lo = mid;
                }
            }
            roots.push(0.5 * (lo + hi));
        }
    }
    roots
}

/// A cylinder whose axis has the direction `axis` and passes `shift` times
/// `axis x (a - b)` from the middle of the curve's points at `s` and `t`,
/// which makes both of them lie on it.
fn through(curve: &dyn Curve, s: f64, t: f64, axis: Vector3, shift: f64) -> Cylinder {
    let (a, b) = (curve.evaluate(s).unwrap(), curve.evaluate(t).unwrap());
    let w = axis.normalized().unwrap();
    let origin = a + (b - a) * 0.5 + w.cross(a - b) * shift;
    let f = Frame::new(origin, w, a - origin, tol()).unwrap();
    let radius = from_axis(&f, a);
    assert!((from_axis(&f, b) - radius).abs() < 1e-12);
    cylinder(f, radius, ParameterRange::FULL_TURN, (-1e3, 1e3))
}

fn general_frame() -> Frame {
    frame([1.0, -2.0, 3.0], [0.3, 0.5, 0.8], [1.0, 0.0, 0.0])
}

fn circle_on(d: ParameterRange) -> Circle {
    Circle::new(general_frame(), 5.0, d, tol()).unwrap()
}

fn ellipse_on(d: ParameterRange) -> Ellipse {
    Ellipse::new(general_frame(), 7.0, 3.0, d, tol()).unwrap()
}

#[test]
fn a_cylinder_built_through_two_chosen_points_of_a_conic_meets_it_there() {
    let cases = [
        (0.3, 1.9, vector([0.0, 0.0, 1.0]), 0.7),
        (1.0, 4.0, vector([1.0, 0.2, -0.3]), -0.4),
        (0.5, 5.5, vector([-0.4, 0.9, 0.5]), 2.0),
        (2.0, 2.2, vector([0.1, 0.1, 1.0]), 1.0),
    ];
    for (start, end) in DOMAINS {
        let d = domain(start, end);
        for (s, t, axis, shift) in cases {
            let (s, t) = (
                start + s * (end - start) / 6.0,
                start + t * (end - start) / 6.0,
            );
            for curve in [&circle_on(d) as &dyn Curve, &ellipse_on(d)] {
                let cylinder = through(curve, s, t, axis, shift);
                let radius = cylinder.radius();
                let found = sampled_roots(curve, cylinder.frame(), radius, d);
                for chosen in [s, t] {
                    assert!(found.iter().any(|r| (r - chosen).abs() < 1e-6), "{chosen}");
                }
                let expected: Vec<_> = found.iter().map(|&r| (r, Transversal)).collect();
                let result = solve(curve, &cylinder, tol());
                expect_points(curve, &cylinder, &result, tol(), &expected);
            }
        }
    }
}

/// An ellipse about the origin of `at`, with its plane tilted by `tilt`
/// about the x axis, so that along the cylinder's z axis it has the semi-axes
/// `a` along x and `b` along y.
fn centred(a: f64, b: f64, tilt: f64, at: [f64; 3], d: ParameterRange) -> Ellipse {
    let z = [0.0, -tilt.sin(), tilt.cos()];
    let f = frame(at, z, [1.0, 0.0, 0.0]);
    Ellipse::new(f, a, b / tilt.cos(), d, tol()).unwrap()
}

/// The unit-axis cylinder about the z axis through `at` that the centred
/// ellipse with semi-axes `a` and `b` meets at `+-t0` and `PI +- t0`.
fn centred_cylinder(a: f64, b: f64, t0: f64, at: [f64; 3]) -> Cylinder {
    let radius = ((a * t0.cos()).powi(2) + (b * t0.sin()).powi(2)).sqrt();
    let f = frame(at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, radius, ParameterRange::FULL_TURN, (-1e7, 1e7))
}

/// `[t0, PI - t0, PI + t0, TAU - t0]` and their turns that are inside
/// `(start, end)`, in order.
fn four_roots(t0: f64, start: f64, end: f64) -> Vec<f64> {
    let mut roots = Vec::new();
    for turn in -4..=4 {
        for base in [t0, PI - t0, PI + t0, TAU - t0] {
            let t = base + TAU * turn as f64;
            if t > start && t < end {
                roots.push(t);
            }
        }
    }
    roots.sort_by(f64::total_cmp);
    roots
}

fn transversal(roots: &[f64]) -> Vec<(f64, rcad_intersect::Contact)> {
    roots.iter().map(|&t| (t, Transversal)).collect()
}

#[test]
fn an_ellipse_across_a_cylinder_meets_it_four_times_where_it_was_built_to() {
    let at = [0.0; 3];
    for (a, b) in [
        (3.0, 1.0),
        (1000.0, 1.0),
        (1048576.0, 524288.0),
        (1.0, 0.002),
    ] {
        for t0 in [0.3, 0.7, 1.4, 1.55] {
            let cylinder = centred_cylinder(a, b, t0, at);
            for (start, end) in DOMAINS {
                let d = domain(start, end);
                let expected = transversal(&four_roots(t0, start, end));
                let ellipse = centred(a, b, 0.6, at, d);
                let result = solve(&ellipse, &cylinder, tol());
                if expected.is_empty() {
                    assert!(result.is_empty());
                } else {
                    expect_points(&ellipse, &cylinder, &result, tol(), &expected);
                }
                if a > 2.0 {
                    let circle = Circle::new(
                        frame(at, [0.0, -(0.6f64).sin(), (0.6f64).cos()], [1.0, 0.0, 0.0]),
                        a,
                        d,
                        tol(),
                    )
                    .unwrap();
                    let cylinder = centred_cylinder(a, a * 0.6f64.cos(), t0, at);
                    let result = solve(&circle, &cylinder, tol());
                    if expected.is_empty() {
                        assert!(result.is_empty());
                    } else {
                        expect_points(&circle, &cylinder, &result, tol(), &expected);
                    }
                }
            }
        }
    }
}

#[test]
fn the_four_roots_hold_a_million_millimetres_from_the_origin() {
    for at in [[1e6, 0.0, 0.0], [-1e6, 1e6, 1e6]] {
        for t0 in [0.3, 1.4] {
            let cylinder = centred_cylinder(3.0, 1.0, t0, at);
            let ellipse = centred(3.0, 1.0, 0.6, at, domain(0.0, TAU));
            let expected = transversal(&four_roots(t0, 0.0, TAU));
            let result = solve(&ellipse, &cylinder, tol());
            expect_points(&ellipse, &cylinder, &result, tol(), &expected);
        }
    }
}

#[test]
fn a_root_exactly_at_the_end_of_an_arc_is_kept() {
    let (a, b, t0): (f64, f64, f64) = (3.0, 1.0, 0.7);
    let cylinder = centred_cylinder(a, b, t0, [0.0; 3]);
    for (start, end, roots) in [
        (t0, PI - t0, vec![t0, PI - t0]),
        (t0, 3.0, vec![t0, PI - t0]),
        (2.0, PI + t0, vec![PI - t0, PI + t0]),
        (-t0, t0, vec![-t0, t0]),
    ] {
        let ellipse = centred(a, b, 0.6, [0.0; 3], domain(start, end));
        let result = solve(&ellipse, &cylinder, tol());
        expect_points(&ellipse, &cylinder, &result, tol(), &transversal(&roots));
    }
}

#[test]
fn a_root_at_the_seam_of_a_whole_ellipse_is_one_point_at_the_start() {
    let (a, b, t0): (f64, f64, f64) = (3.0, 1.0, 0.7);
    let cylinder = centred_cylinder(a, b, t0, [0.0; 3]);
    let ellipse = centred(a, b, 0.6, [0.0; 3], domain(t0, t0 + TAU));
    let roots = [t0, PI - t0, PI + t0, TAU - t0];
    let result = solve(&ellipse, &cylinder, tol());
    expect_points(&ellipse, &cylinder, &result, tol(), &transversal(&roots));
    let ellipse = centred(a, b, 0.6, [0.0; 3], domain(-t0, TAU - t0));
    let roots = [-t0, t0, PI - t0, PI + t0];
    let result = solve(&ellipse, &cylinder, tol());
    expect_points(&ellipse, &cylinder, &result, tol(), &transversal(&roots));
}

/// A circle of radius `rho` in the plane z = 0 whose centre is `c` from the
/// axis of the cylinders of this section, along x.
pub fn offset_circle(c: f64, rho: f64, at: [f64; 3], d: ParameterRange, tol: Tolerance) -> Circle {
    let centre = [at[0] + c, at[1], at[2]];
    let f = frame(centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    Circle::new(f, rho, d, tol).unwrap()
}

pub fn axis_cylinder(at: [f64; 3], radius: f64) -> Cylinder {
    let f = frame(at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, radius, ParameterRange::FULL_TURN, (-10.0, 10.0))
}

/// What a circle of radius `rho` centred `c` from the axis does with a
/// cylinder of radius `radius`: its distance from the axis is least, `m`,
/// where `t = PI`, and greatest, `c + rho`, where `t = 0`; and
/// `d^2 = c^2 + rho^2 + 2 c rho cos t`.
pub fn half_angle(from: f64, to: f64, c: f64, rho: f64) -> f64 {
    2.0 * ((to - from) * (to + from) / (4.0 * c * rho)).sqrt().asin()
}

/// The dip and the peak of a circle against cylinders whose radii differ from
/// its nearest and farthest approach by the gaps around the tolerance.
fn check_the_touch_boundaries(c: f64, rho: f64, at: [f64; 3], t: Tolerance) {
    let (near, far) = ((c - rho).abs(), c + rho);
    let tol = t.linear();
    let under = tol * (1.0 - 1.0 / 1024.0);
    let over = tol * (1.0 + 1.0 / 1024.0);
    let whole = domain(0.0, TAU);
    let circle = offset_circle(c, rho, at, whole, t);
    for (gap, expected) in [
        (tol, 2),
        (over, 2),
        (2.0 * tol, 2),
        (under, 1),
        (0.0, 1),
        (-under, 1),
        (-tol, 0),
        (-over, 0),
    ] {
        let radius = near + gap;
        let cylinder = axis_cylinder(at, radius);
        let result = solve(&circle, &cylinder, t);
        let a = half_angle(near, radius, c, rho);
        let roots = match expected {
            2 => vec![(PI - a, Transversal), (PI + a, Transversal)],
            1 => vec![(PI, Tangent)],
            _ => vec![],
        };
        if roots.is_empty() {
            assert!(result.is_empty(), "near, gap {gap}: {result:?}");
        } else {
            expect_points(&circle, &cylinder, &result, t, &roots);
        }
        let radius = far - gap;
        let cylinder = axis_cylinder(at, radius);
        let result = solve(&circle, &cylinder, t);
        let a = half_angle(radius, far, c, rho);
        let roots = match expected {
            2 => vec![(a, Transversal), (TAU - a, Transversal)],
            1 => vec![(0.0, Tangent)],
            _ => vec![],
        };
        if roots.is_empty() {
            assert!(result.is_empty(), "far, gap {gap}: {result:?}");
        } else {
            expect_points(&circle, &cylinder, &result, t, &roots);
        }
    }
}

#[test]
fn two_roots_merge_into_one_touch_at_the_tolerance() {
    check_the_touch_boundaries(2.0, 3.0, [0.0; 3], binary_tol());
}

#[test]
fn the_touch_boundaries_hold_for_a_circle_as_small_as_the_tolerance() {
    let t = binary_tol();
    check_the_touch_boundaries(5.0 * t.linear(), 9.0 * t.linear(), [0.0; 3], t);
}

#[test]
fn the_touch_boundaries_hold_a_million_millimetres_from_the_origin() {
    for at in [[1e6, 0.0, 0.0], [-1e6, 1e6, -1e6]] {
        check_the_touch_boundaries(2.0, 3.0, at, binary_tol());
    }
}

#[test]
fn the_touch_boundaries_hold_for_a_circle_of_a_million_millimetres_radius() {
    let t = Tolerance::new(1.0 / 131072.0, 1e-11).unwrap();
    for at in [[0.0; 3], [1e6, 0.0, 0.0]] {
        check_the_touch_boundaries(1048576.0, 1048577.0, at, t);
    }
}

#[test]
fn a_touch_in_the_domain_is_one_point_and_one_outside_it_is_not_reported() {
    let t = binary_tol();
    let cylinder = cylinder_of(5.0 - 0.5 * t.linear());
    for (start, end, expected) in [
        (-1.0, 1.0, true),
        (0.0, 1.0, true),
        (-1.0, 0.0, true),
        (0.0, TAU, true),
        (0.1, 1.0, false),
        (-1.0, -0.1, false),
    ] {
        let circle = offset_circle(2.0, 3.0, [0.0; 3], domain(start, end), t);
        let result = solve(&circle, &cylinder, t);
        if expected {
            expect_points(&circle, &cylinder, &result, t, &[(0.0, Tangent)]);
        } else {
            assert!(result.is_empty(), "{start} {end}: {result:?}");
        }
    }
    let circle = offset_circle(2.0, 3.0, [0.0; 3], domain(0.0, 3.0), t);
    assert!(solve(&circle, &cylinder_of(1.0 - 2.0 * t.linear()), t).is_empty());
}

#[test]
fn an_arc_that_starts_between_a_touch_and_its_root_keeps_the_root_s_contact_at_its_end() {
    let t = binary_tol();
    let cylinder = cylinder_of(5.0 - 0.5 * t.linear());
    for (start, end, at) in [(0.01, 1.0, 0.01), (-1.0, -0.01, -0.01)] {
        let circle = offset_circle(2.0, 3.0, [0.0; 3], domain(start, end), t);
        let result = solve(&circle, &cylinder, t);
        expect_points(&circle, &cylinder, &result, t, &[(at, Transversal)]);
    }
}

#[test]
fn a_distance_from_the_axis_too_large_to_hold_is_a_geometry_error_though_the_sums_are_not() {
    let far = frame([1.5e308, 1.5e308, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = Circle::new(far, 0.01, ParameterRange::FULL_TURN, tol()).unwrap();
    let result = intersect_curve_surface(&circle, &cylinder_of(1.0), tol());
    assert_eq!(
        result.unwrap_err(),
        IntersectError::Geometry(GeometryError::Overflow)
    );
}

#[test]
fn a_stationary_point_of_higher_order_is_still_a_peak_or_a_touch() {
    // About the axis the ellipse is `(-5 + 4 cos t, 6 sin t)`: its distance
    // squared is `61 - 40 cos t - 20 cos^2 t`, whose slope has a triple zero
    // at PI, where the distance is greatest, 9.
    let t = binary_tol();
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let at = Point3::new(-5.0, 0.0, 0.0);
    let f = Frame::new(at, f.z_axis(), f.x_axis(), tol()).unwrap();
    let ellipse = Ellipse::new(f, 4.0, 6.0, domain(0.0, TAU), tol()).unwrap();
    for t0 in [0.4_f64, 1.5, 2.5] {
        let radius = (61.0 - 40.0 * t0.cos() - 20.0 * t0.cos().powi(2)).sqrt();
        let cylinder = cylinder_of(radius);
        let result = solve(&ellipse, &cylinder, t);
        expect_points(
            &ellipse,
            &cylinder,
            &result,
            t,
            &transversal(&[t0, TAU - t0]),
        );
    }
    // A zero of order three is found to the cube root of the rounding, about
    // 1e-5, which is as good as the touch needs: the point is on the cylinder.
    let cylinder = cylinder_of(9.0 - 0.5 * t.linear());
    let result = solve(&ellipse, &cylinder, t);
    let [only] = result.points() else {
        panic!("{result:?}");
    };
    assert_eq!(only.contact, Tangent);
    assert!((only.parameter - PI).abs() < 1e-4, "{}", only.parameter);
}

pub fn cylinder_of(radius: f64) -> Cylinder {
    axis_cylinder([0.0; 3], radius)
}

#[test]
fn a_root_outside_the_cylinder_patch_is_dropped() {
    let (a, b, t0): (f64, f64, f64) = (3.0, 1.0, 0.7);
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let radius = ((a * t0.cos()).powi(2) + (b * t0.sin()).powi(2)).sqrt();
    let upper = cylinder(f, radius, ParameterRange::FULL_TURN, (0.0, 10.0));
    let ellipse = centred(a, b, 0.6, [0.0; 3], domain(-PI, PI));
    let result = solve(&ellipse, &upper, tol());
    let expected = transversal(&[t0, PI - t0]);
    expect_points(&ellipse, &upper, &result, tol(), &expected);
    let half = cylinder(f, radius, range(0.0, PI), (-10.0, 10.0));
    let result = solve(&ellipse, &half, tol());
    expect_points(&ellipse, &half, &result, tol(), &expected);
}

#[test]
fn a_circle_square_to_the_axis_and_centred_on_it_lies_in_the_cylinder_or_misses_it() {
    let t = binary_tol();
    let circle = offset_circle(0.0, 2.0, [0.0; 3], ParameterRange::FULL_TURN, t);
    for gap in [0.0, 0.5 * t.linear(), -0.5 * t.linear()] {
        let result = solve(&circle, &cylinder_of(2.0 + gap), t);
        let CurveSurfaceIntersection::LiesIn { deviation, .. } = result else {
            panic!("{gap}: {result:?}");
        };
        assert!((deviation - gap.abs()).abs() < 1e-12, "{deviation}");
    }
    for gap in [1.0, -1.0, 1.0 / 1024.0, -1.0 / 1024.0, 1.0 / 1024.0 + 1e-9] {
        let result = solve(&circle, &cylinder_of(2.0 + gap), t);
        assert!(result.is_empty(), "{gap}: {result:?}");
    }
}

/// The plane cut of the cylinder of radius `radius` about the z axis that is
/// tilted by `tilt` about x: an ellipse, in the cylinder.
fn plane_cut(radius: f64, tilt: f64, d: ParameterRange) -> Ellipse {
    let f = frame([0.0; 3], [0.0, -tilt.sin(), tilt.cos()], [1.0, 0.0, 0.0]);
    Ellipse::new(f, radius, radius / tilt.cos(), d, tol()).unwrap()
}

#[test]
fn an_ellipse_cut_from_the_cylinder_by_a_plane_lies_in_it() {
    let linear = tol().linear();
    for (start, end) in DOMAINS {
        let ellipse = plane_cut(3.0, 0.6, domain(start, end));
        let result = solve(&ellipse, &cylinder_of(3.0), tol());
        let CurveSurfaceIntersection::LiesIn { deviation, .. } = result else {
            panic!("{result:?}");
        };
        assert!(deviation < 1e-12, "{deviation}");
        let result = solve(&ellipse, &cylinder_of(3.0 + 0.99 * linear), tol());
        let CurveSurfaceIntersection::LiesIn { deviation, .. } = result else {
            panic!("{result:?}");
        };
        assert!((deviation - 0.99 * linear).abs() < 1e-12, "{deviation}");
        for radius in [3.0 + 1.01 * linear, 3.0 - 1.01 * linear] {
            let result = solve(&ellipse, &cylinder_of(radius), tol());
            assert!(result.is_empty(), "{radius}: {result:?}");
        }
    }
}

#[test]
fn a_circle_tilted_from_square_by_less_than_the_tolerance_lies_in_the_cylinder() {
    let linear = tol().linear();
    let circle_tilted = |tilt: f64| {
        let f = frame([0.0; 3], [0.0, -tilt.sin(), tilt.cos()], [1.0, 0.0, 0.0]);
        Circle::new(f, 1.0, ParameterRange::FULL_TURN, tol()).unwrap()
    };
    let result = solve(&circle_tilted(1e-6), &cylinder_of(1.0), tol());
    assert!(matches!(result, CurveSurfaceIntersection::LiesIn { .. }));
    let tilt_for = |sag: f64| (1.0 - sag).acos();
    let under = solve(
        &circle_tilted(tilt_for(0.99 * linear)),
        &cylinder_of(1.0),
        tol(),
    );
    let CurveSurfaceIntersection::LiesIn { deviation, .. } = under else {
        panic!("{under:?}");
    };
    assert!((deviation - 0.99 * linear).abs() < 1e-9, "{deviation}");
    let circle = circle_tilted(tilt_for(1.01 * linear));
    let over = solve(&circle, &cylinder_of(1.0), tol());
    expect_points(
        &circle,
        &cylinder_of(1.0),
        &over,
        tol(),
        &[(0.0, Tangent), (PI, Tangent)],
    );
}

/// A circle of radius `rho` in the plane `y = offset`, its centre `c` from
/// the z axis along x: seen along the axis a segment, `offset` from it.
fn parallel_circle(c: f64, offset: f64, rho: f64, d: ParameterRange) -> Circle {
    let f = frame([c, offset, 0.0], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    Circle::new(f, rho, d, tol()).unwrap()
}

#[test]
fn a_circle_in_a_plane_parallel_to_the_axis_meets_the_cylinder_where_it_was_built_to() {
    for offset in [0.0, 0.5, 2.0] {
        for (c, rho, t1) in [
            (1.0, 4.0, 0.9),
            (-2.0, 3.0, 2.0),
            (0.0, 2.0, 1.0),
            (3.0, 1.5, 0.4),
        ] {
            let radius = (c + rho * f64::cos(t1)).hypot(offset);
            let d = domain(0.0, TAU);
            let circle = parallel_circle(c, offset, rho, d);
            let cylinder = cylinder_of(radius);
            let found = sampled_roots(&circle, cylinder.frame(), radius, d);
            for chosen in [t1, TAU - t1] {
                assert!(found.iter().any(|r| (r - chosen).abs() < 1e-6), "{chosen}");
            }
            let expected: Vec<_> = found.iter().map(|&r| (r, Transversal)).collect();
            let result = solve(&circle, &cylinder, tol());
            expect_points(&circle, &cylinder, &result, tol(), &expected);
        }
    }
}

#[test]
fn a_circle_in_a_plane_through_the_axis_touches_and_crosses_where_it_was_built_to() {
    let circle = parallel_circle(1.0, 0.0, 2.0, domain(0.0, TAU));
    let cylinder = cylinder_of(3.0);
    let result = solve(&circle, &cylinder, tol());
    expect_points(&circle, &cylinder, &result, tol(), &[(0.0, Tangent)]);
    let cylinder = cylinder_of(1.0);
    let result = solve(&circle, &cylinder, tol());
    let expected = [
        (0.5 * PI, Transversal),
        (PI, Tangent),
        (1.5 * PI, Transversal),
    ];
    expect_points(&circle, &cylinder, &result, tol(), &expected);
}

#[test]
fn a_distance_too_large_to_measure_is_a_geometry_error() {
    let far = frame([1e308, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = Circle::new(far, 1.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let cylinder = cylinder_of(1.0);
    let result = intersect_curve_surface(&circle, &cylinder, tol());
    assert_eq!(
        result.unwrap_err(),
        IntersectError::Geometry(GeometryError::Overflow)
    );
}

/// A reproducible stream of numbers in `[-1, 1)`.
pub struct Stream(pub u64);

impl Stream {
    pub fn next(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 52) as f64 - 1.0
    }

    pub fn vector(&mut self) -> Vector3 {
        Vector3::new(self.next(), self.next(), self.next())
    }
}

/// Whether the distance from the axis has a stationary point within three
/// tolerances of `radius`, or an end of the domain is within two, where the
/// rules about merging and ends make the answer differ from the sampled one.
fn is_borderline(curve: &dyn Curve, frame: &Frame, radius: f64, d: ParameterRange) -> bool {
    let steps = 20000;
    let gap = |i: usize| {
        let t = (d.start() + (d.end() - d.start()) * i as f64 / steps as f64).min(d.end());
        from_axis(frame, curve.evaluate(t).unwrap()) - radius
    };
    let wide = 3.0 * tol().linear();
    let values: Vec<f64> = (0..=steps).map(gap).collect();
    let ends = values[0].abs() < wide || values[steps].abs() < wide;
    let turns = values.windows(3).any(|w| {
        let (a, b, c) = (w[0], w[1], w[2]);
        ((b > a && b >= c) || (b < a && b <= c)) && b.abs() < wide
    });
    ends || turns
}

#[test]
fn random_circles_and_ellipses_meet_random_cylinders_where_a_sampler_finds_them() {
    let mut random = Stream(0x9E37_79B9_7F4A_7C15);
    let mut checked = 0;
    for _ in 0..400 {
        let frame = Frame::new(
            Point3::new(
                5.0 * random.next(),
                5.0 * random.next(),
                5.0 * random.next(),
            ),
            random.vector(),
            random.vector(),
            tol(),
        );
        let Ok(frame) = frame else { continue };
        let start = 3.0 * random.next();
        let length = if random.next() > 0.0 {
            TAU
        } else {
            0.5 + 2.0 * (random.next() + 1.0)
        };
        let d = domain(start, start + length);
        let x_radius = 6.0 + 5.0 * random.next();
        let y_radius = if random.next() > 0.0 {
            x_radius
        } else {
            6.0 + 5.0 * random.next()
        };
        let ellipse = Ellipse::new(frame, x_radius, y_radius, d, tol()).unwrap();
        let (s, t) = (
            start + 0.5 * (random.next() + 1.0) * length,
            start + 0.5 * (random.next() + 1.0) * length,
        );
        let axis = random.vector();
        let Ok(_) = axis.normalized() else { continue };
        let cylinder = through(&ellipse, s, t, axis, 3.0 * random.next());
        let radius = cylinder.radius();
        if is_borderline(&ellipse, cylinder.frame(), radius, d) {
            continue;
        }
        let found = sampled_roots(&ellipse, cylinder.frame(), radius, d);
        let expected: Vec<_> = found.iter().map(|&r| (r, Transversal)).collect();
        let result = solve(&ellipse, &cylinder, tol());
        if expected.is_empty() {
            assert!(result.is_empty(), "{result:?}");
        } else {
            expect_points(&ellipse, &cylinder, &result, tol(), &expected);
        }
        checked += 1;
    }
    assert!(checked > 300, "{checked}");
}
