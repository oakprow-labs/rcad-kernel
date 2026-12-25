//! A plane along the axis of a cylinder: two lines, one touching line or
//! nothing, solved by hand in the cylinder's cross-section.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, frame, plane, range, tol};
use crate::surface_common::{Rng, all_ends, assert_same_ends, checked, ends, expect_lines, solve};
use geometry::{Cylinder, ParameterRange, Plane, Point3, Surface};
use intersect::{Contact, IntersectError, SurfaceIntersection, intersect_surfaces};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// The cylinder of radius 2 about the z axis, `u` over `turn`, z in `height`.
fn upright(turn: ParameterRange, height: (f64, f64)) -> Cylinder {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, 2.0, turn, height)
}

fn full() -> Cylinder {
    upright(ParameterRange::FULL_TURN, (0.0, 3.0))
}

/// The plane x = `at` turned by `angle` about the line x = `at`, z = 1.5.
fn wall_tilted(at: f64, angle: f64) -> Plane {
    let (sin, cos) = angle.sin_cos();
    let f = frame([at, 0.0, 1.5], [cos, 0.0, sin], [0.0, 1.0, 0.0]);
    plane(f, (-5.0, 5.0), (-5.0, 5.0))
}

fn wall(at: f64) -> Plane {
    wall_tilted(at, 0.0)
}

/// The upright segment over the point `(x, y)`.
fn upright_line(x: f64, y: f64, from: f64, to: f64) -> [[f64; 3]; 2] {
    [[x, y, from], [x, y, to]]
}

fn contacts(result: &SurfaceIntersection) -> Vec<Contact> {
    result.curves().iter().map(|c| c.contact).collect()
}

#[test]
fn a_plane_nearer_the_axis_than_the_radius_cuts_two_lines() {
    let y = 3.0_f64.sqrt();
    let expected = [
        upright_line(1.0, y, 0.0, 3.0),
        upright_line(1.0, -y, 0.0, 3.0),
    ];
    for (first, second) in [
        (&wall(1.0) as &dyn Surface, &full() as &dyn Surface),
        (&full(), &wall(1.0)),
    ] {
        let result = checked(first, second);
        expect_lines(&result, &expected);
        assert_eq!(contacts(&result), [Contact::Transversal; 2]);
        assert!(result.curves().iter().all(|c| c.error == 0.0 && !c.closed));
    }
}

#[test]
fn a_plane_at_the_radius_touches_along_one_line() {
    for at in [2.0, -2.0] {
        let result = checked(&wall(at), &full());
        expect_lines(&result, &[upright_line(at, 0.0, 0.0, 3.0)]);
        assert_eq!(contacts(&result), [Contact::Tangent]);
    }
}

#[test]
fn a_plane_further_than_the_radius_misses() {
    assert!(checked(&wall(2.5), &full()).is_empty());
    assert!(checked(&wall(-2.5), &full()).is_empty());
}

#[test]
fn touching_is_less_than_the_tolerance_from_the_radius_either_way() {
    let step = BINARY / 1024.0;
    for (gap, expected) in [
        (BINARY + step, &[][..]),
        (BINARY, &[]),
        (BINARY - step, &[Contact::Tangent]),
        (step - BINARY, &[Contact::Tangent]),
        (-BINARY, &[Contact::Transversal; 2]),
        (-BINARY - step, &[Contact::Transversal; 2]),
    ] {
        for side in [1.0, -1.0] {
            let result = solve(&wall(side * (2.0 + gap)), &full(), binary_tol());
            assert_eq!(contacts(&result), expected, "{gap} {side}: {result:?}");
        }
    }
}

#[test]
fn the_lines_are_cut_to_where_both_patches_reach() {
    let tall = upright(ParameterRange::FULL_TURN, (-10.0, 10.0));
    // The wall's z is from -3.5 to 6.5.
    let y = 3.0_f64.sqrt();
    expect_lines(
        &checked(&wall(1.0), &tall),
        &[
            upright_line(1.0, y, -3.5, 6.5),
            upright_line(1.0, -y, -3.5, 6.5),
        ],
    );
    let above = upright(ParameterRange::FULL_TURN, (7.0, 9.0));
    assert!(checked(&wall(1.0), &above).is_empty());
}

#[test]
fn a_part_turn_keeps_the_lines_inside_it() {
    let y = 3.0_f64.sqrt();
    let upper = [upright_line(1.0, y, 0.0, 3.0)];
    let lower = [upright_line(1.0, -y, 0.0, 3.0)];
    for (turn, expected) in [
        (range(0.0, PI), &upper[..]),
        (range(PI, TAU), &lower),
        (range(TAU, 3.0 * PI), &upper),
        (range(-FRAC_PI_2, 0.0), &lower),
        (range(-0.5, 0.5), &[]),
    ] {
        let round = upright(turn, (0.0, 3.0));
        expect_lines(&checked(&wall(1.0), &round), expected);
    }
    // A line along an edge of the turn is inside it.
    let edge = upright(range(0.0, FRAC_PI_2), (0.0, 3.0));
    expect_lines(
        &checked(&wall(2.0), &edge),
        &[upright_line(2.0, 0.0, 0.0, 3.0)],
    );
}

#[test]
fn a_tilt_under_the_tolerance_over_the_height_is_along_the_axis() {
    for angle in [1e-12, 1e-11, 1e-10] {
        for (at, lines) in [(1.0, 2), (2.0, 1), (2.5, 0)] {
            let result = checked(&wall_tilted(at, angle), &full());
            assert_eq!(result.curves().len(), lines, "{angle} {at}: {result:?}");
        }
    }
    // A touch that is off by both a gap and a tilt stays within the tolerance.
    let result = checked(&wall_tilted(2.0 + 9e-6, 3e-6), &full());
    assert_eq!(contacts(&result), [Contact::Tangent], "{result:?}");
    assert!(result.curves()[0].error < tol().linear());
}

#[test]
fn a_tilt_is_judged_over_the_height_of_the_cylinder() {
    for angle in [1e-10, 1e-5] {
        let height = tol().linear() / angle;
        for (share, along) in [(0.999, true), (1.001, false)] {
            let round = upright(ParameterRange::FULL_TURN, (0.0, height * share));
            let result = intersect_surfaces(&wall_tilted(1.0, angle), &round, tol());
            match result {
                Ok(found) if along => assert_eq!(found.curves().len(), 2, "{found:?}"),
                // An ellipse, which is not solved yet.
                Err(IntersectError::UnsupportedSurface) if !along => {}
                other => panic!("{angle} {share}: {other:?}"),
            }
        }
    }
}

#[test]
fn random_cylinders_keep_their_lines_when_swapped_and_when_moved() {
    let mut rng = Rng::new(1305);
    for case in 0..300 {
        let radius = 10.0_f64.powf(rng.between(-2.0, 4.0));
        // Two lines, the touching line, or nothing, in turn.
        let angle = rng.between(0.4, PI - 0.4);
        let (at, lines) = match case % 3 {
            0 => (radius * angle.cos(), 2),
            1 => (radius, 1),
            _ => (radius * 1.01 + 0.01, 0),
        };
        let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let round = cylinder(f, radius, ParameterRange::FULL_TURN, (-40.0, 60.0));
        let half = 2.0 * radius + 1.0;
        let f = frame([at, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let flat = plane(f, (-half, half), (-50.0, 50.0));
        let motion = rng.motion();
        let (round, flat) = (round.moved(&motion).unwrap(), flat.moved(&motion).unwrap());
        let across = if lines == 2 {
            radius * angle.sin()
        } else {
            0.0
        };
        let expected: Vec<[Point3; 2]> = [1.0, -1.0]
            .iter()
            .take(lines)
            .map(|side| {
                [-40.0, 50.0].map(|z| {
                    motion
                        .apply_point(Point3::new(at, side * across, z))
                        .unwrap()
                })
            })
            .collect();
        let result = solve(flat.as_ref(), round.as_ref(), tol());
        assert_same_ends(&all_ends(&result), &expected, tol().linear());
        for curve in result.curves() {
            assert!(curve.error < tol().linear(), "{case}: {}", curve.error);
            let [a, b] = ends(curve);
            assert!((a - b).length() > 1.0, "{case}");
        }
        let swapped = solve(round.as_ref(), flat.as_ref(), tol());
        assert_same_ends(&all_ends(&swapped), &expected, tol().linear());
    }
}
