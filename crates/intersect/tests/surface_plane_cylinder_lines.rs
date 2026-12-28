//! A plane along the axis of a cylinder: two lines, one touching line or
//! nothing, solved by hand in the cylinder's cross-section.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, frame, plane, range, tol};
use crate::support::{CheckOptions, Violation, intersection_violations};
use crate::surface_common::{Rng, all_ends, assert_same_ends, checked, ends, expect_lines, solve};
use geometry::{Cylinder, Line, ParameterRange, Plane, Point3, Surface};
use rcad_intersect::{Contact, IntersectError, SurfaceIntersection, intersect_surfaces};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_6, PI, TAU};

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
                // Two lines, or two arcs of an ellipse.
                Ok(found) if along || angle > 1e-10 => {
                    assert_eq!(found.curves().len(), 2, "{found:?}");
                    for curve in found.curves() {
                        assert_eq!(curve.curve.as_any().is::<Line>(), along, "{found:?}");
                    }
                }
                // An ellipse 4e10 mm long, whose points round by the tolerance.
                Err(IntersectError::ToleranceNotMet { .. }) if !along => {}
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

/// The plane x = `at` for y in `across`, z from 0 to 3.
fn wall_across(at: f64, across: (f64, f64)) -> Plane {
    let f = frame([at, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    plane(f, across, (0.0, 3.0))
}

fn round_of(radius: f64, turn: ParameterRange) -> Cylinder {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, radius, turn, (0.0, 3.0))
}

/// Where the plane x = `radius - deep` crosses the cylinder about z: its x,
/// half the distance between the two lines, and the angle of the upper one.
fn shallow(radius: f64, deep: f64) -> (f64, f64, f64) {
    let at = radius - deep;
    let half = ((radius - at) * (radius + at)).sqrt();
    (at, half, half.atan2(at))
}

/// Both orders give the one line, and the checker passes it.
fn expect_one_line(flat: &Plane, round: &Cylinder, line: [[f64; 3]; 2], contact: Contact) {
    for (first, second) in [(flat as &dyn Surface, round as &dyn Surface), (round, flat)] {
        let result = checked(first, second);
        assert!(result.points().is_empty(), "{result:?}");
        assert_same_ends(
            &all_ends(&result),
            &[line.map(|p| Point3::new(p[0], p[1], p[2]))],
            tol().linear(),
        );
        assert_eq!(contacts(&result), [contact], "{result:?}");
    }
}

#[test]
fn a_shallow_cut_keeps_a_shared_edge_beside_the_touching_line() {
    for radius in [2.0, 100.0, 1e4] {
        for share in [0.5, 0.999, 1.001] {
            let (at, half, angle) = shallow(radius, share * tol().linear());
            let round = round_of(radius, range(angle, angle + 1.0));
            let flat = wall_across(at, (half, 2.0 * radius));
            let line = upright_line(at, half, 0.0, 3.0);
            expect_one_line(&flat, &round, line, Contact::Transversal);
        }
    }
}

#[test]
fn a_shallow_cut_keeps_a_crossing_when_the_turn_leaves_out_the_touching_line() {
    for radius in [2.0, 100.0, 1e4] {
        for share in [0.5, 0.999, 1.001] {
            let (at, half, angle) = shallow(radius, share * tol().linear());
            for from in [0.7, 0.01] {
                let round = round_of(radius, range(from * angle, from * angle + 1.0));
                let flat = wall_across(at, (-radius, 2.0 * radius));
                let line = upright_line(at, half, 0.0, 3.0);
                expect_one_line(&flat, &round, line, Contact::Transversal);
            }
        }
    }
}

/// The plane x = `at`, turned in itself so that its edge runs from
/// `y = start` at z = 0 downwards by `slope` for each millimetre of z, or,
/// `mirrored`, from z = 3 upwards.
fn slanted_edge(at: f64, start: f64, slope: f64, mirrored: bool) -> Plane {
    let (sin, cos) = slope.atan().sin_cos();
    let (z, rise) = if mirrored { (3.0, -sin) } else { (0.0, sin) };
    let f = frame([at, 0.0, z], [1.0, 0.0, 0.0], [0.0, cos, rise]);
    plane(f, (start * cos, 5.0), (-5.0, 5.0))
}

#[test]
fn a_touching_line_that_stops_short_of_a_crossing_gives_way_to_it() {
    // Small enough that the crossings are within the checker's reach of the
    // touching line.
    let (at, half, _) = shallow(2.0, 0.5 * tol().linear());
    let round = round_of(2.0, ParameterRange::FULL_TURN);
    let slope = half / 4.0;
    // The touching line starts at z = `short`, the upper crossing at z = 0.
    for (short, expected, from, y) in [
        (1.5, Contact::Transversal, 0.0, half),
        (1.001 * tol().linear(), Contact::Transversal, 0.0, half),
        (
            0.999 * tol().linear(),
            Contact::Tangent,
            0.999 * tol().linear(),
            0.0,
        ),
    ] {
        let x = if y == 0.0 { (at + 2.0) / 2.0 } else { at };
        for mirrored in [false, true] {
            let flat = slanted_edge(at, slope * short, slope, mirrored);
            let (low, high) = if mirrored {
                (0.0, 3.0 - from)
            } else {
                (from, 3.0)
            };
            expect_one_line(&flat, &round, upright_line(x, y, low, high), expected);
        }
    }
}

#[test]
fn crossings_under_the_tolerance_from_the_touching_line_are_that_line() {
    for (share, found) in [(0.999, 0), (1.001, 1)] {
        // Each crossing is `share` of the tolerance to one side.
        let deep = (share * tol().linear()).powi(2) / 4.0;
        let (at, half, angle) = shallow(2.0, deep);
        let round = round_of(2.0, range(angle / 2.0, 1.0));
        let flat = wall_across(at, (-4.0, 4.0));
        let result = solve(&flat, &round, tol());
        assert_eq!(result.curves().len(), found, "{share} {half}: {result:?}");
    }
}

#[test]
fn a_leaning_short_cylinder_is_judged_by_its_distance_in_the_cross_section() {
    let height = 1.5 * tol().linear();
    let lean: f64 = 0.4;
    let slope = (1.0 - lean * lean).sqrt();
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let round = cylinder(f, 2.0, ParameterRange::FULL_TURN, (0.0, height));
    for side in [1.0, -1.0] {
        let origin = [side * 2.0, 0.0, height / 2.0];
        let f = frame(origin, [side * slope, 0.0, lean], [0.0, 1.0, 0.0]);
        let flat = plane(f, (-5.0, 5.0), (-5.0, 5.0));
        let line = upright_line(side * 2.0, 0.0, 0.0, height);
        expect_one_line(&flat, &round, line, Contact::Tangent);
    }
}

#[test]
fn the_turn_allows_the_rounding_of_a_line_divided_by_the_radius() {
    // About 4e-10 mm of rounding on a radius of 1e4 is no angle of 1e-10.
    let round = round_of(1e4, range(1e-10, 1.0));
    assert!(solve(&wall_across(1e4, (-5.0, 5.0)), &round, tol()).is_empty());
    // About 1e-13 mm of rounding on a radius of 0.01 is an angle of 1e-11.
    let round = round_of(0.01, range(5e-12, 1.0));
    let line = upright_line(0.01, 0.0, 0.0, 3.0);
    expect_one_line(
        &wall_across(0.01, (-5.0, 5.0)),
        &round,
        line,
        Contact::Tangent,
    );
}

// The checker asks for the crossing lines once they are further from the
// touching line than its own reach, 0.01 mm, however shallow the cut.
#[test]
fn the_checker_rejects_the_touching_line_of_a_wide_shallow_cut() {
    let (at, _, _) = shallow(1e4, 0.5 * tol().linear());
    let round = round_of(1e4, ParameterRange::FULL_TURN);
    let flat = wall_across(at, (-1.0, 1.0));
    let result = solve(&flat, &round, tol());
    assert_eq!(contacts(&result), [Contact::Tangent], "{result:?}");
    let options = CheckOptions::default();
    let found = intersection_violations(&flat, &round, &result, tol(), &options);
    assert!(
        matches!(found.first(), Some(Violation::BranchMissing { .. })),
        "{found:?}"
    );
}

#[test]
fn one_crossing_that_the_touching_line_misses_brings_both() {
    let (at, half, _) = shallow(2.0, 0.5 * tol().linear());
    let round = round_of(2.0, ParameterRange::FULL_TURN);
    // The upper crossing starts at z = 0, the touching line at z = 1 and the
    // lower crossing at z = 2.
    let flat = slanted_edge(at, half, half, false);
    let result = checked(&flat, &round);
    let lines = [
        upright_line(at, half, 0.0, 3.0),
        upright_line(at, -half, 2.0, 3.0),
    ]
    .map(|l| l.map(|p| Point3::new(p[0], p[1], p[2])));
    assert_same_ends(&all_ends(&result), &lines, tol().linear());
    assert_eq!(contacts(&result), [Contact::Transversal; 2]);
}

#[test]
fn the_touching_line_is_halfway_between_the_plane_and_the_cylinder() {
    let gap = 0.8 * tol().linear();
    for gap in [gap, -gap] {
        // Narrow, so that no crossing line is inside the plane's patch.
        let flat = wall_across(2.0 + gap, (-1e-3, 1e-3));
        let result = solve(&flat, &round_of(2.0, ParameterRange::FULL_TURN), tol());
        let line = upright_line(2.0 + gap / 2.0, 0.0, 0.0, 3.0);
        let line = line.map(|p| Point3::new(p[0], p[1], p[2]));
        assert_same_ends(&all_ends(&result), &[line], 1e-12);
    }
}

/// A plane square to the x axis, a cut `deep` into the cylinder of radius
/// 1024 about the z axis. The patch of the plane is turned by 30 degrees in
/// itself, and is shorter than the cylinder, so that the lines of the cut end
/// a long way from the touching line.
///
/// The numbers are chosen so that every sum is exact: the plane's distance
/// from the origin and its largest parameter, the cylinder's distance from
/// the origin, its radius and its largest height are 1024 - `deep`, 8,
/// `lift`, 1024 and 24 + `lift` + `deep`. Their sum, `size`, is
/// 2080 + 2 `lift`, and `64 eps * size` is the `deep` to try: 65 * 2^-41
/// with no `lift`, and 69 * 2^-41 with a `lift` of 64.
fn deep_in(deep: f64, lift: f64) -> (Plane, Cylinder) {
    let (sin, cos) = f64::sin_cos(FRAC_PI_6);
    let f = frame([1024.0 - deep, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, cos, sin]);
    let flat = plane(f, (-8.0, 8.0), (-8.0, 8.0));
    let f = frame([0.0, 0.0, lift], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let height = 24.0 + lift + deep;
    let round = cylinder(f, 1024.0, ParameterRange::FULL_TURN, (-height, height));
    (flat, round)
}

// A cut is a cut if it is deeper than `64 eps * size` (`>`): the distance of
// a tangent plane from the axis is only that well known, and a moved
// tangent plane is a cut that deep or less by rounding alone.
#[test]
fn a_cut_is_none_unless_it_is_deeper_than_the_rounding() {
    let step = 2.0_f64.powi(-43);
    for (lift, units) in [(0.0, 65.0), (64.0, 69.0)] {
        let rounding = units * 2.0_f64.powi(-41);
        for (deep, expected) in [
            (rounding - step, &[Contact::Tangent][..]),
            (rounding, &[Contact::Tangent]),
            (rounding + step, &[Contact::Transversal; 2]),
        ] {
            let (flat, round) = deep_in(deep, lift);
            for (first, second) in [
                (&flat as &dyn Surface, &round as &dyn Surface),
                (&round, &flat),
            ] {
                let result = solve(first, second, tol());
                assert_eq!(contacts(&result), expected, "{lift} {deep}: {result:?}");
            }
        }
    }
}

#[test]
fn a_cut_no_deeper_than_the_rounding_is_nothing_beside_the_touching_line() {
    let rounding = 65.0 * 2.0_f64.powi(-41);
    let step = 2.0_f64.powi(-43);
    for (deep, expected) in [
        (rounding - step, &[][..]),
        (rounding, &[]),
        (rounding + step, &[Contact::Transversal]),
    ] {
        let (_, round) = deep_in(deep, 0.0);
        // The patch holds one line of the cut, and not the touching line.
        let (at, half, _) = shallow(1024.0, deep);
        let f = frame([at, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let flat = plane(f, (half / 2.0, 8.0), (-8.0, 8.0));
        for (first, second) in [
            (&flat as &dyn Surface, &round as &dyn Surface),
            (&round, &flat),
        ] {
            let result = solve(first, second, tol());
            assert_eq!(contacts(&result), expected, "{deep}: {result:?}");
        }
    }
}
