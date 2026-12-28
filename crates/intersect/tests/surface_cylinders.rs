//! Two cylinders with a closed form: one axis, parallel axes, or equal radii
//! and axes that meet. Lines are placed by right triangles worked out by hand,
//! and ellipses by where each ruling of one cylinder meets the other.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, cylinder_cylinder_lens, frame, range, tol};
use crate::surface_common::{all_ends, assert_same_ends, checked, expect_lines, solve};
use crate::surface_plane_cylinder_conics::{distance_to, samples};
use geometry::{Cylinder, Ellipse, GeometryError, Line, ParameterRange, Point3, Surface};
use rcad_intersect::{
    Contact, Facing, IntersectError, PointKind, SurfaceIntersection, intersect_surfaces,
};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6, PI, TAU};

pub const FULL: ParameterRange = ParameterRange::FULL_TURN;

/// The cylinder of radius `radius` about the upright axis through `(x, y)`.
pub fn upright(x: f64, y: f64, radius: f64, turn: ParameterRange, height: (f64, f64)) -> Cylinder {
    let f = frame([x, y, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, radius, turn, height)
}

/// Two full cylinders, about the z axis and about the upright axis `apart`
/// along x.
fn pair(radius: f64, other: f64, apart: f64) -> (Cylinder, Cylinder) {
    (
        upright(0.0, 0.0, radius, FULL, (0.0, 3.0)),
        upright(apart, 0.0, other, FULL, (-1.0, 5.0)),
    )
}

fn upright_line(x: f64, y: f64, from: f64, to: f64) -> [[f64; 3]; 2] {
    [[x, y, from], [x, y, to]]
}

fn point(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn contacts(result: &SurfaceIntersection) -> Vec<Contact> {
    result.curves().iter().map(|c| c.contact).collect()
}

pub fn both_ways<'a>(a: &'a Cylinder, b: &'a Cylinder) -> [(&'a Cylinder, &'a Cylinder); 2] {
    [(a, b), (b, a)]
}

#[test]
fn parallel_axes_cross_in_two_lines_at_the_corners_of_the_lens() {
    // Radii, the distance of the centres, a corner of the lens and the cosine
    // of its angle between the normals.
    let cases = [
        (3.0, 4.0, 5.0, 1.8, 2.4, 0.0),
        (2.0, 2.0, 2.0, 1.0, 3.0_f64.sqrt(), 0.5),
        (5.0, 3.0, 4.0, 4.0, 3.0, 0.6),
        (3.0, 5.0, 4.0, 0.0, 3.0, 0.6),
    ];
    for (radius, other, apart, x, y, corner) in cases {
        let (a, b) = pair(radius, other, apart);
        let expected = [upright_line(x, y, 0.0, 3.0), upright_line(x, -y, 0.0, 3.0)];
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            expect_lines(&result, &expected);
            assert_eq!(contacts(&result), [Contact::Transversal; 2]);
            for curve in result.curves() {
                assert!(curve.curve.as_any().is::<Line>());
                assert!(curve.error == 0.0 && !curve.closed, "{curve:?}");
                let middle = curve.curve.domain();
                let middle = middle.start() + middle.length() / 2.0;
                let normal = |surface: &Cylinder, pcurve: &dyn geometry::Curve2| {
                    let uv = pcurve.evaluate(middle).unwrap();
                    surface.normal(uv.u.rem_euclid(TAU), uv.v).unwrap()
                };
                let one = normal(first, curve.pcurve_first.as_ref());
                let two = normal(second, curve.pcurve_second.as_ref());
                assert!((one.dot(two) - corner).abs() < 1e-12, "{radius} {other}");
            }
        }
    }
}

#[test]
fn parallel_axes_of_radii_too_large_to_square_are_a_typed_error() {
    // Circles of one radius with centres that far apart cross. The half chord
    // is a product of `sqrt(3)` radius squared, finite up to 1.018e154.
    let at = |radius: f64| {
        let a = upright(0.0, 0.0, radius, FULL, (-1.0, 1.0));
        let b = upright(radius, 0.0, radius, FULL, (-1.0, 1.0));
        both_ways(&a, &b).map(|(first, second)| intersect_surfaces(first, second, tol()))
    };
    for found in at(1.01e154) {
        assert_eq!(found.unwrap().curves().len(), 2);
    }
    let overflow = IntersectError::Geometry(GeometryError::Overflow);
    for radius in [1.02e154, 1.34e154, 1.5e154] {
        for found in at(radius) {
            assert_eq!(found.unwrap_err(), overflow, "{radius:e}");
        }
    }
    // A thin one across the surface of one so large.
    let a = upright(0.0, 0.0, 1.4e154, FULL, (-1.0, 1.0));
    let b = upright(1.4e154, 0.0, 1e150, FULL, (-1.0, 1.0));
    for (first, second) in both_ways(&a, &b) {
        assert_eq!(
            intersect_surfaces(first, second, tol()).unwrap_err(),
            overflow
        );
    }
}

#[test]
fn parallel_axes_touch_along_one_line() {
    // Outside each other, the second inside the first, the first inside the
    // second.
    for (radius, other, apart, at) in [
        (2.0, 3.0, 5.0, 2.0),
        (3.0, 2.0, 1.0, 3.0),
        (2.0, 3.0, 1.0, -2.0),
    ] {
        let (a, b) = pair(radius, other, apart);
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            expect_lines(&result, &[upright_line(at, 0.0, 0.0, 3.0)]);
            assert_eq!(contacts(&result), [Contact::Tangent]);
        }
    }
}

#[test]
fn parallel_axes_apart_or_one_inside_the_other_are_nothing() {
    for (radius, other, apart) in [
        (2.0, 3.0, 6.0),
        (3.0, 1.0, 0.5),
        (1.0, 3.0, 0.5),
        (3.0, 1.0, 0.0),
    ] {
        let (a, b) = pair(radius, other, apart);
        for (first, second) in both_ways(&a, &b) {
            assert!(
                checked(first, second).is_empty(),
                "{radius} {other} {apart}"
            );
        }
    }
}

/// The expected contacts for a gap between the circles of the cross-section,
/// negative where they cross, just under, at and just over the tolerance.
fn by_gap() -> [(f64, &'static [Contact]); 6] {
    let step = BINARY / 1024.0;
    [
        (BINARY + step, &[]),
        (BINARY, &[]),
        (BINARY - step, &[Contact::Tangent]),
        (step - BINARY, &[Contact::Tangent]),
        (-BINARY, &[Contact::Transversal; 2]),
        (-BINARY - step, &[Contact::Transversal; 2]),
    ]
}

#[test]
fn the_centres_against_the_sum_and_the_difference_of_the_radii() {
    for (gap, expected) in by_gap() {
        for (radius, other, apart) in [
            (2.0, 3.0, 5.0 + gap),
            (3.0, 1.0, 2.0 - gap),
            (1.0, 3.0, 2.0 - gap),
        ] {
            let (a, b) = pair(radius, other, apart);
            for (first, second) in both_ways(&a, &b) {
                let result = solve(first, second, binary_tol());
                assert_eq!(contacts(&result), expected, "{radius} {apart}: {result:?}");
            }
        }
    }
}

fn expect_one_surface(result: &SurfaceIntersection, expected: f64) {
    let SurfaceIntersection::Coincident {
        facing, deviation, ..
    } = result
    else {
        panic!("{result:?}")
    };
    assert_eq!(*facing, Facing::Same);
    assert!(
        (deviation - expected).abs() < 1e-12,
        "{deviation} {expected}"
    );
}

#[test]
fn one_axis_is_the_same_surface_or_nothing() {
    let step = BINARY / 1024.0;
    for difference in [0.0, BINARY - step, BINARY, BINARY + step] {
        for radius in [2.0 - difference, 2.0 + difference] {
            let (a, b) = pair(2.0, radius, 0.0);
            for (first, second) in both_ways(&a, &b) {
                let result = solve(first, second, binary_tol());
                if difference < BINARY {
                    expect_one_surface(&result, difference);
                } else {
                    assert!(result.is_empty(), "{radius}: {result:?}");
                }
            }
        }
    }
}

#[test]
fn one_surface_however_its_axis_runs_and_wherever_its_patches_are() {
    let a = upright(0.0, 0.0, 2.0, FULL, (0.0, 3.0));
    let f = frame([0.0, 0.0, 1.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]);
    let turned = cylinder(f, 2.0, range(0.5, 1.5), (-1.0, 1.0));
    let above = upright(0.0, 0.0, 2.0, range(0.0, 1.0), (7.0, 9.0));
    for other in [&a, &turned, &above] {
        // The checker reads the facing at the nearest point of the second
        // patch, so the part patch goes first.
        expect_one_surface(&checked(other, &a), 0.0);
        expect_one_surface(&solve(&a, other, tol()), 0.0);
    }
    for angle in [1e-12, 1e-11, 1e-10] {
        let (sin, cos) = f64::sin_cos(angle);
        let f = frame([0.0; 3], [sin, 0.0, cos], [0.0, 1.0, 0.0]);
        let leaning = cylinder(f, 2.0, FULL, (0.0, 3.0));
        for (first, second) in both_ways(&a, &leaning) {
            let result = checked(first, second);
            assert!(
                matches!(result, SurfaceIntersection::Coincident { .. }),
                "{angle}: {result:?}"
            );
        }
    }
}

#[test]
fn one_axis_is_judged_by_the_distance_over_the_patch() {
    // The other axis is off to the side of a narrow strip, which it moves
    // along itself far more than out of its surface.
    let apart = 5.0 * BINARY;
    let half: f64 = 1e-3;
    let strip = upright(0.0, 0.0, 2.0, range(-half, half), (0.0, 3.0));
    let other = upright(0.0, apart, 2.0, FULL, (0.0, 3.0));
    let farthest = (0..=1000)
        .map(|i| {
            let u = -half + 2.0 * half * f64::from(i) / 1000.0;
            ((2.0 * u.cos()).hypot(2.0 * u.sin() - apart) - 2.0).abs()
        })
        .fold(0.0, f64::max);
    assert!(farthest < BINARY);
    for (first, second) in both_ways(&strip, &other) {
        let result = solve(first, second, binary_tol());
        let SurfaceIntersection::Coincident { deviation, .. } = result else {
            panic!("{result:?}")
        };
        assert!(
            (deviation - farthest).abs() < 1e-9,
            "{deviation} {farthest}"
        );
    }
    let whole = upright(0.0, 0.0, 2.0, FULL, (0.0, 3.0));
    for (first, second) in both_ways(&whole, &other) {
        assert_eq!(solve(first, second, binary_tol()).curves().len(), 2);
    }
}

/// The cylinder of radius 2 about an axis through `(2, 0, 0)` that leans
/// `angle` from the z axis, towards `(x, y)`.
fn leaning(angle: f64, x: f64, y: f64, height: f64) -> Cylinder {
    let (sin, cos) = angle.sin_cos();
    let f = frame([2.0, 0.0, 0.0], [sin * x, sin * y, cos], [y, -x, 0.0]);
    cylinder(f, 2.0, FULL, (0.0, height))
}

#[test]
fn a_tilt_under_the_tolerance_over_the_patches_is_parallel() {
    let y = 3.0_f64.sqrt();
    for angle in [1e-12, 1e-11, 1e-10] {
        for (to_x, to_y) in [(1.0, 0.0), (0.0, 1.0)] {
            let a = upright(0.0, 0.0, 2.0, FULL, (0.0, 3.0));
            let b = leaning(angle, to_x, to_y, 3.0);
            for (first, second) in both_ways(&a, &b) {
                let result = checked(first, second);
                let expected = [
                    upright_line(1.0, y, 0.0, 3.0),
                    upright_line(1.0, -y, 0.0, 3.0),
                ];
                let expected: Vec<[Point3; 2]> = expected.iter().map(|l| l.map(point)).collect();
                assert_same_ends(&all_ends(&result), &expected, 1e-8);
                assert!(
                    result
                        .curves()
                        .iter()
                        .all(|c| c.curve.as_any().is::<Line>())
                );
            }
        }
    }
}

#[test]
fn a_tilt_is_judged_over_the_height_of_the_patches() {
    let angle = 1e-5;
    let height = tol().linear() / angle;
    let a = upright(0.0, 0.0, 2.0, FULL, (-10.0, 10.0));
    for (share, parallel) in [(0.999, true), (1.001, false)] {
        // Towards x the axes meet, far off; towards y they pass 2 mm apart.
        for (to_x, to_y) in [(1.0, 0.0), (0.0, 1.0)] {
            let b = leaning(angle, to_x, to_y, height * share);
            for (first, second) in both_ways(&a, &b) {
                let found = solve(first, second, tol());
                assert_eq!(found.curves().len(), 2, "{share}: {found:?}");
                for curve in found.curves() {
                    assert_eq!(curve.curve.as_any().is::<Line>(), parallel);
                    assert!(curve.error <= tol().linear());
                }
            }
        }
    }
}

/// The cylinders of radius `radius` and `other` whose axes are `angle` apart
/// in the xz plane, the second's moved `miss` along y.
fn crossed(radius: f64, other: f64, angle: f64, miss: f64) -> (Cylinder, Cylinder) {
    let (sin, cos) = angle.sin_cos();
    let half = angle / 2.0;
    let reach = 2.0 * radius.max(other) * (half.tan() + 1.0 / half.tan());
    let a = upright(0.0, 0.0, radius, FULL, (-reach, reach));
    let f = frame([0.0, miss, 0.0], [sin, 0.0, cos], [cos, 0.0, -sin]);
    (a, cylinder(f, other, FULL, (-reach, reach)))
}

/// Where the ruling at the angle `u` of the upright cylinder of radius
/// `radius` meets one of the same radius at `angle` to it, through the origin.
fn on_ellipses(radius: f64, angle: f64, u: f64) -> [Point3; 2] {
    let half = angle / 2.0;
    [1.0 / half.tan(), -half.tan()]
        .map(|k| Point3::new(radius * u.cos(), radius * u.sin(), radius * u.cos() * k))
}

/// The points are crossings at these places, each on two curves, at the
/// parameters it names.
fn expect_crossings(result: &SurfaceIntersection, at: &[[f64; 3]]) {
    assert_eq!(result.points().len(), at.len(), "{result:?}");
    for &expected in at {
        let near = |p: Point3| (p - point(expected)).length() < 1e-9;
        let found = result.points().iter().find(|q| near(q.point));
        let found = found.unwrap_or_else(|| panic!("{expected:?}: {result:?}"));
        assert_eq!(found.kind, PointKind::Crossing);
        let [one, two] = found.on_curves[..] else {
            panic!("{found:?}")
        };
        assert_ne!(one.curve, two.curve);
        for on in [one, two] {
            let curve = &result.curves()[on.curve].curve;
            assert!(near(curve.evaluate(on.parameter).unwrap()), "{found:?}");
        }
    }
}

#[test]
fn equal_radii_with_axes_that_meet_cross_in_two_ellipses() {
    for angle in [FRAC_PI_6, FRAC_PI_3, 1.2, FRAC_PI_2, 2.0 * FRAC_PI_3, 3.0] {
        let (a, b) = crossed(2.0, 2.0, angle, 0.0);
        for (first, second) in both_ways(&a, &b) {
            let result = checked(first, second);
            assert_eq!(result.curves().len(), 2, "{angle}: {result:?}");
            for curve in result.curves() {
                assert!(curve.curve.as_any().is::<Ellipse>() && curve.closed);
                assert_eq!(curve.contact, Contact::Transversal);
            }
            expect_crossings(&result, &[[0.0, 2.0, 0.0], [0.0, -2.0, 0.0]]);
            for i in 0..=72 {
                let u = TAU * f64::from(i) / 72.0;
                for p in on_ellipses(2.0, angle, u) {
                    assert!(distance_to(&result, p) < 1e-9, "{angle} {u}: {p:?}");
                }
            }
        }
    }
}

#[test]
fn the_ellipses_cross_at_the_corner_angles_of_the_lens() {
    for angle in [FRAC_PI_3, FRAC_PI_2, 2.0] {
        let (a, b) = crossed(2.0, 2.0, angle, 0.0);
        let result = solve(&a, &b, tol());
        let half = angle / 2.0;
        for crossing in result.points() {
            // Round the upright cylinder, `v` climbs at these two slopes at
            // the corner, and in space the two ellipses are square to each
            // other there.
            let side = crossing.point.y.signum();
            let mut slopes = Vec::new();
            let mut tangents = Vec::new();
            for on in &crossing.on_curves {
                let curve = &result.curves()[on.curve];
                let d = curve.pcurve_first.derivatives(on.parameter, 1).unwrap();
                let d = d.get(1).unwrap();
                slopes.push(side * d.v / (2.0 * d.u));
                let d = curve.curve.derivatives(on.parameter, 1).unwrap();
                tangents.push(d.get(1).unwrap().normalized().unwrap());
            }
            slopes.sort_by(f64::total_cmp);
            let expected = [-1.0 / half.tan(), half.tan()];
            for (slope, expected) in slopes.iter().zip(expected) {
                assert!((slope - expected).abs() < 1e-3, "{angle}: {slopes:?}");
            }
            assert!(tangents[0].dot(tangents[1]).abs() < 1e-12, "{angle}");
        }
    }
}

#[test]
fn the_lens_is_the_one_worked_out_for_the_checker() {
    let case = cylinder_cylinder_lens();
    for result in [
        checked(case.first.as_ref(), case.second.as_ref()),
        checked(case.second.as_ref(), case.first.as_ref()),
    ] {
        assert_eq!(result.curves().len(), 2);
        expect_crossings(&result, &[[0.0, 2.0, 0.0], [0.0, -2.0, 0.0]]);
        for curve in case.result.curves() {
            for p in samples(curve) {
                assert!(distance_to(&result, p) < 1e-9, "{p:?}: {result:?}");
            }
        }
    }
}

fn expect_unsupported(a: &Cylinder, b: &Cylinder, t: numeric::Tolerance) {
    for (first, second) in both_ways(a, b) {
        assert_eq!(
            intersect_surfaces(first, second, t).unwrap_err(),
            IntersectError::UnsupportedSurface
        );
    }
}

#[test]
fn radii_that_differ_by_the_tolerance_are_not_equal() {
    let step = BINARY / 1024.0;
    for difference in [BINARY - step, BINARY, BINARY + step] {
        for other in [2.0 - difference, 2.0 + difference] {
            let (a, b) = crossed(2.0, other, FRAC_PI_2, 0.0);
            if difference < BINARY {
                for (first, second) in both_ways(&a, &b) {
                    let result = solve(first, second, binary_tol());
                    assert_eq!(result.curves().len(), 2, "{result:?}");
                    assert_eq!(result.points().len(), 2, "{result:?}");
                    for curve in result.curves() {
                        assert!(curve.error <= BINARY, "{}", curve.error);
                    }
                }
            } else {
                // The thinner passes right through the wider.
                for (first, second) in both_ways(&a, &b) {
                    let result = solve(first, second, binary_tol());
                    assert_eq!(result.curves().len(), 2, "{result:?}");
                    assert!(result.points().is_empty(), "{result:?}");
                    for curve in result.curves() {
                        assert!(curve.closed && curve.error <= BINARY, "{curve:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn axes_that_miss_by_the_tolerance_do_not_meet() {
    let step = BINARY / 1024.0;
    for miss in [BINARY - step, BINARY, BINARY + step] {
        for side in [1.0, -1.0] {
            let (a, b) = crossed(2.0, 2.0, FRAC_PI_2, side * miss);
            if miss < BINARY {
                for (first, second) in both_ways(&a, &b) {
                    let result = solve(first, second, binary_tol());
                    assert_eq!(result.curves().len(), 2, "{result:?}");
                    // The ellipses cross halfway between the two axes.
                    expect_crossings(
                        &result,
                        &[
                            [0.0, side * miss / 2.0 + 2.0, 0.0],
                            [0.0, side * miss / 2.0 - 2.0, 0.0],
                        ],
                    );
                    for curve in result.curves() {
                        assert!(curve.error <= BINARY, "{}", curve.error);
                    }
                }
            } else {
                // One loop, which nearly crosses itself.
                for (first, second) in both_ways(&a, &b) {
                    let result = solve(first, second, binary_tol());
                    assert_eq!(result.curves().len(), 1, "{result:?}");
                    assert!(result.points().is_empty(), "{result:?}");
                    let curve = &result.curves()[0];
                    assert!(curve.closed && curve.error <= BINARY, "{curve:?}");
                }
            }
        }
    }
}

#[test]
fn arcs_stay_in_both_turns_where_the_axes_only_nearly_meet() {
    // The ellipses are centred halfway between the axes and have the mean
    // radius, so that the angle about either axis is not quite their own.
    let miss = 0.9 * BINARY;
    let turn = range(0.3, 2.0);
    for other in [2.0, 2.0 - 0.9 * BINARY, 2.0 + 0.9 * BINARY] {
        let (a, b) = crossed(2.0, other, FRAC_PI_3, miss);
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let a = cylinder(f, 2.0, turn, (a.v_domain().start(), a.v_domain().end()));
        for (first, second) in both_ways(&a, &b) {
            let result = solve(first, second, binary_tol());
            assert_eq!(result.curves().len(), 2, "{result:?}");
            for curve in result.curves() {
                for p in samples(curve) {
                    let angle = p.y.atan2(p.x);
                    assert!(angle > 0.3 - 1e-12 && angle < 2.0 + 1e-12, "{angle}");
                }
            }
        }
        // The same for the second axis' own turn.
        let (a, b) = crossed(2.0, other, FRAC_PI_3, miss);
        let f = *b.frame();
        let b = cylinder(f, other, turn, (b.v_domain().start(), b.v_domain().end()));
        for (first, second) in both_ways(&a, &b) {
            let result = solve(first, second, binary_tol());
            assert!(!result.curves().is_empty(), "{result:?}");
            for curve in result.curves() {
                for p in samples(curve) {
                    let offset = p - f.origin();
                    let angle = offset.dot(f.y_axis()).atan2(offset.dot(f.x_axis()));
                    assert!(angle > 0.3 - 1e-12 && angle < 2.0 + 1e-12, "{angle}");
                }
            }
        }
    }
}

#[test]
fn a_pair_without_a_closed_form_is_an_error() {
    // Axes that pass, where the thinner cylinder does not reach right through
    // the wider: one loop, and an error where the two touch.
    for (other, miss, touch) in [
        (2.0, 1.0, None),
        (1.0, 2.0, None),
        (3.0, 1.5, None),
        (3.0, 1.0, Some(-2.0)),
        (1.0, 3.0, Some(2.0)),
    ] {
        let (a, b) = crossed(2.0, other, FRAC_PI_3, miss);
        for (first, second) in both_ways(&a, &b) {
            match (intersect_surfaces(first, second, tol()), touch) {
                (Ok(result), None) => assert_eq!(result.curves().len(), 1, "{result:?}"),
                (Err(IntersectError::SingularIntersection { point: at, .. }), Some(y)) => {
                    assert!((at - point([0.0, y, 0.0])).length() < 1e-12, "{at:?}");
                }
                (other, _) => panic!("{miss}: {other:?}"),
            }
        }
    }
    let (a, b) = crossed(0.5 * BINARY, 0.5 * BINARY, FRAC_PI_3, 0.0);
    expect_unsupported(&a, &b, binary_tol());
}

#[test]
fn an_ellipse_too_long_to_place_is_refused() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let a = cylinder(f, 2.0, FULL, (-1e5, 1e5));
    let (sin, cos) = f64::sin_cos(1e-9);
    let f = frame([0.0; 3], [sin, 0.0, cos], [0.0, 1.0, 0.0]);
    let b = cylinder(f, 2.0, FULL, (-1e5, 1e5));
    let refused = intersect_surfaces(&a, &b, tol()).unwrap_err();
    assert!(
        matches!(refused, IntersectError::ToleranceNotMet { .. }),
        "{refused:?}"
    );
}

#[test]
fn lines_are_cut_to_both_turns_and_both_heights() {
    let a = |turn, height| upright(0.0, 0.0, 3.0, turn, height);
    let b = |turn, height| upright(5.0, 0.0, 4.0, turn, height);
    let upper = |from, to| upright_line(1.8, 2.4, from, to);
    let lower = |from, to| upright_line(1.8, -2.4, from, to);
    let cases = [
        (
            a(range(0.0, PI), (0.0, 3.0)),
            b(FULL, (0.0, 3.0)),
            vec![upper(0.0, 3.0)],
        ),
        (
            a(FULL, (0.0, 3.0)),
            b(range(PI, TAU), (0.0, 3.0)),
            vec![lower(0.0, 3.0)],
        ),
        (
            a(range(0.0, PI), (0.0, 3.0)),
            b(range(PI, TAU), (0.0, 3.0)),
            vec![],
        ),
        (
            a(FULL, (0.0, 3.0)),
            b(FULL, (2.0, 5.0)),
            vec![upper(2.0, 3.0), lower(2.0, 3.0)],
        ),
    ];
    for (a, b, expected) in &cases {
        for (first, second) in both_ways(a, b) {
            expect_lines(&checked(first, second), expected);
        }
    }
    let above = b(FULL, (3.5, 5.0));
    assert!(checked(&a(FULL, (0.0, 3.0)), &above).is_empty());
    // Patches that meet at one height share a point of each line.
    for (first, second) in both_ways(&a(FULL, (0.0, 3.0)), &b(FULL, (3.0, 5.0))) {
        let result = checked(first, second);
        assert!(result.curves().is_empty() && result.points().len() == 2);
        for found in result.points() {
            assert_eq!(found.kind, PointKind::Isolated);
            let y = 2.4 * found.point.y.signum();
            assert!((found.point - Point3::new(1.8, y, 3.0)).length() < 1e-9);
        }
    }
}

#[test]
fn a_line_is_cut_to_the_second_turn_about_the_second_axis() {
    // The line at `y = 2.4` is at `pi - atan(3 / 4)`, about 2.5, round the
    // second axis, and at about 0.9 round the first.
    let a = upright(0.0, 0.0, 3.0, FULL, (0.0, 3.0));
    for (turn, expected) in [
        (range(2.0, 3.0), vec![upright_line(1.8, 2.4, 0.0, 3.0)]),
        (range(0.5, 2.0), vec![]),
    ] {
        let b = upright(5.0, 0.0, 4.0, turn, (0.0, 3.0));
        for (first, second) in both_ways(&a, &b) {
            expect_lines(&checked(first, second), &expected);
        }
    }
}

/// The lens of radius 2 at right angles, with the upright cylinder's patch.
fn cut_lens(turn: ParameterRange, height: (f64, f64)) -> SurfaceIntersection {
    let a = upright(0.0, 0.0, 2.0, turn, height);
    let (_, b) = crossed(2.0, 2.0, FRAC_PI_2, 0.0);
    let result = checked(&a, &b);
    let swapped = checked(&b, &a);
    assert_eq!(swapped.curves().len(), result.curves().len());
    assert_same_ends(&all_ends(&swapped), &all_ends(&result), 1e-12);
    assert_eq!(swapped.points().len(), result.points().len());
    result
}

#[test]
fn ellipses_are_cut_to_both_patches() {
    // Half a turn keeps half of each ellipse and one crossing.
    let half = cut_lens(range(0.0, PI), (-3.0, 3.0));
    assert_eq!(half.curves().len(), 2, "{half:?}");
    expect_crossings(&half, &[[0.0, 2.0, 0.0]]);
    assert!(half.curves().iter().all(|c| !c.closed));
    // The upper half ends both arcs on the crossings.
    let upper = cut_lens(FULL, (0.0, 3.0));
    assert_eq!(upper.curves().len(), 2, "{upper:?}");
    expect_crossings(&upper, &[[0.0, 2.0, 0.0], [0.0, -2.0, 0.0]]);
    let expected = [[0.0, 2.0, 0.0], [0.0, -2.0, 0.0]].map(point);
    assert_same_ends(&all_ends(&upper), &[expected, expected], 1e-9);
    // A corner of the patch at a crossing keeps one arc through it, and a
    // lone point of the other ellipse on it says nothing.
    let corner = cut_lens(range(FRAC_PI_2, PI), (0.0, 3.0));
    assert_eq!(corner.curves().len(), 1, "{corner:?}");
    assert!(corner.points().is_empty(), "{corner:?}");
    let expected = [[0.0, 2.0, 0.0], [-2.0, 0.0, 2.0]].map(point);
    assert_same_ends(&all_ends(&corner), &[expected], 1e-9);
}

#[test]
fn an_ellipse_that_only_reaches_a_patch_is_a_point() {
    let result = cut_lens(FULL, (2.0, 3.0));
    assert!(result.curves().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 2, "{result:?}");
    for found in result.points() {
        assert_eq!(found.kind, PointKind::Isolated);
        let x = 2.0 * found.point.x.signum();
        assert!((found.point - Point3::new(x, 0.0, 2.0)).length() < 1e-9);
    }
}

#[test]
fn an_ellipse_that_enters_a_patch_by_rounding_alone_is_a_point() {
    // 8 m out the shapes round by more than this rim is below the top of the
    // ellipses, though the arcs above it are longer than the tolerance.
    let out = [8192.0, 8192.0, 0.0];
    let f = frame(out, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let a = cylinder(f, 2.0, FULL, (2.0 - 4e-11, 3.0));
    let f = frame(out, [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]);
    let b = cylinder(f, 2.0, FULL, (-9.0, 9.0));
    for (first, second) in both_ways(&a, &b) {
        let result = checked(first, second);
        assert!(result.curves().is_empty(), "{result:?}");
        assert_eq!(result.points().len(), 2, "{result:?}");
    }
}

#[test]
fn a_turn_a_few_ulps_short_of_whole_loses_nothing() {
    let turn = range(8.0 * f64::EPSILON, TAU);
    let a = upright(0.0, 0.0, 2.0, turn, (0.0, 3.0));
    let b = upright(5.0, 0.0, 3.0, FULL, (0.0, 3.0));
    expect_lines(&checked(&a, &b), &[upright_line(2.0, 0.0, 0.0, 3.0)]);
    let result = cut_lens(range(0.0, TAU - 8.0 * f64::EPSILON), (-3.0, 3.0));
    assert_eq!(result.curves().len(), 2, "{result:?}");
    assert!(result.curves().iter().all(|c| c.closed), "{result:?}");
    expect_crossings(&result, &[[0.0, 2.0, 0.0], [0.0, -2.0, 0.0]]);
}

#[test]
fn a_thin_cylinder_through_the_wall_of_a_large_one() {
    let a = upright(0.0, 0.0, 1e4, FULL, (0.0, 3.0));
    let b = upright(1e4, 0.0, 1e-2, FULL, (0.0, 3.0));
    // x = (d^2 + r^2 - s^2) / 2d, with d = r.
    let x = 1e4 - 1e-4 / 2e4;
    let y = 1e-2 * (1.0 - 1e-4 / 4e8_f64).sqrt();
    for (first, second) in both_ways(&a, &b) {
        let result = solve(first, second, tol());
        let expected = [upright_line(x, y, 0.0, 3.0), upright_line(x, -y, 0.0, 3.0)];
        let expected: Vec<[Point3; 2]> = expected.iter().map(|l| l.map(point)).collect();
        assert_same_ends(&all_ends(&result), &expected, 1e-9);
    }
}

#[test]
fn ellipses_of_very_small_and_very_large_cylinders() {
    for radius in [1e-2, 1e3] {
        let (a, b) = crossed(radius, radius, FRAC_PI_3, 0.0);
        let result = solve(&a, &b, tol());
        assert_eq!(result.curves().len(), 2, "{radius}: {result:?}");
        expect_crossings(&result, &[[0.0, radius, 0.0], [0.0, -radius, 0.0]]);
        for i in 0..=72 {
            let u = TAU * f64::from(i) / 72.0;
            for p in on_ellipses(radius, FRAC_PI_3, u) {
                assert!(distance_to(&result, p) < 1e-8, "{radius} {u}: {p:?}");
            }
        }
        for curve in result.curves() {
            assert!(curve.error <= tol().linear(), "{}", curve.error);
        }
    }
}
