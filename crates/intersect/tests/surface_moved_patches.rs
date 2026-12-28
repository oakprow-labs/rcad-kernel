//! Lines and points on the edges of patches, moved rigidly: rounding must not
//! lose or shorten them.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, frame, plane, range, tol};
use crate::support::{CheckOptions, Violation, intersection_violations};
use crate::surface_common::{Rng, all_ends, assert_same_ends, checked, expect_lines, solve};
use geometry::{Cylinder, Ellipse, Plane, Point2, Point3, RigidTransform, Surface};
use rcad_intersect::{Contact, IntersectError, PointKind, SurfaceIntersection, intersect_surfaces};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_3, FRAC_PI_6, PI, TAU};

const UP: [f64; 3] = [0.0, 0.0, 1.0];
const X: [f64; 3] = [1.0, 0.0, 0.0];

/// The cylinder about the z axis, `u` over `turn`, z in `height`.
fn upright(radius: f64, turn: (f64, f64), height: (f64, f64)) -> Cylinder {
    cylinder(
        frame([0.0; 3], UP, X),
        radius,
        range(turn.0, turn.1),
        height,
    )
}

/// The plane y = `at` for x in `across`, z in `height`.
fn across_y(at: f64, across: (f64, f64), height: (f64, f64)) -> Plane {
    plane(frame([0.0, at, 0.0], [0.0, -1.0, 0.0], X), across, height)
}

/// The plane x = `at` for y in `across`, z in `height`.
fn across_x(at: f64, across: (f64, f64), height: (f64, f64)) -> Plane {
    plane(frame([at, 0.0, 0.0], X, [0.0, 1.0, 0.0]), across, height)
}

/// Upright segments over the points `(x, y)`.
fn lines(feet: &[(f64, f64)], from: f64, to: f64) -> Vec<[[f64; 3]; 2]> {
    feet.iter()
        .map(|&(x, y)| [[x, y, from], [x, y, to]])
        .collect()
}

/// A random motion, one in four of them without a shift and one in four with
/// a shift of 1 m.
pub fn motion(rng: &mut Rng, case: usize) -> RigidTransform {
    let full = rng.motion();
    let share = [0.0, 0.1, 1.0, 1.0][case % 4];
    let f = full.frame();
    let o = (f.origin() - Point3::new(0.0, 0.0, 0.0)) * share;
    let (z, x) = (f.z_axis(), f.x_axis());
    RigidTransform::new(frame([o.x, o.y, o.z], [z.x, z.y, z.z], [x.x, x.y, x.z]))
}

fn moved_point(m: &RigidTransform, p: [f64; 3]) -> Point3 {
    m.apply_point(Point3::new(p[0], p[1], p[2])).unwrap()
}

/// Both surfaces moved give the moved lines, in both orders.
fn keeps_lines_when_moved(
    flat: &Plane,
    round: &dyn Surface,
    expected: &[[[f64; 3]; 2]],
    seed: u64,
) {
    let mut rng = Rng::new(seed);
    for case in 0..400 {
        let m = motion(&mut rng, case);
        let (flat, round) = (flat.moved(&m).unwrap(), round.moved(&m).unwrap());
        let moved: Vec<[Point3; 2]> = expected
            .iter()
            .map(|l| l.map(|p| moved_point(&m, p)))
            .collect();
        for result in [
            solve(flat.as_ref(), round.as_ref(), tol()),
            solve(round.as_ref(), flat.as_ref(), tol()),
        ] {
            assert!(result.points().is_empty(), "{case}: {result:?}");
            assert_same_ends(&all_ends(&result), &moved, tol().linear());
            for curve in result.curves() {
                assert!(curve.error < tol().linear(), "{case}: {}", curve.error);
            }
        }
    }
}

#[test]
fn a_half_cylinder_closed_by_its_flat_keeps_both_lines() {
    for (seed, r) in [(1, 0.01), (2, 1.0), (3, 500.0)] {
        for turn in [(0.0, PI), (-PI, 0.0), (PI, TAU)] {
            let flat = across_y(0.0, (-r, r), (0.0, 5.0));
            let expected = lines(&[(r, 0.0), (-r, 0.0)], 0.0, 5.0);
            keeps_lines_when_moved(&flat, &upright(r, turn, (0.0, 5.0)), &expected, seed);
        }
    }
}

#[test]
fn a_quarter_cylinder_keeps_the_line_on_each_of_its_flats() {
    for (seed, r) in [(4, 0.01), (5, 2.0)] {
        let round = upright(r, (0.0, FRAC_PI_2), (0.0, 5.0));
        let one = across_y(0.0, (0.0, r), (0.0, 5.0));
        keeps_lines_when_moved(&one, &round, &lines(&[(r, 0.0)], 0.0, 5.0), seed);
        let other = across_x(0.0, (0.0, r), (0.0, 5.0));
        keeps_lines_when_moved(&other, &round, &lines(&[(0.0, r)], 0.0, 5.0), seed);
    }
}

/// A plane near the side of the cylinder cuts it where the lines are poorly
/// determined: both are on edges of the turn and of the patch.
#[test]
fn a_shallow_cut_keeps_both_lines_on_the_edges() {
    for (seed, r, a) in [(6, 0.01, 0.05), (7, 1.0, 0.01), (8, 300.0, 1e-3)] {
        let (sin, cos) = f64::sin_cos(a);
        let flat = across_y(r * cos, (-r * sin, r * sin), (0.0, 5.0));
        let round = upright(r, (FRAC_PI_2 - a, FRAC_PI_2 + a), (0.0, 5.0));
        let expected = lines(&[(r * sin, r * cos), (-r * sin, r * cos)], 0.0, 5.0);
        keeps_lines_when_moved(&flat, &round, &expected, seed);
    }
}

/// The flat holds one crossing of a cut less than the tolerance deep, on an
/// edge it shares with the turn, and not the touching line.
#[test]
fn a_cut_under_the_tolerance_keeps_its_shared_edge() {
    for (seed, r) in [(9, 2.0), (10, 100.0), (11, 1e4)] {
        let at = r - 0.5 * tol().linear();
        let half = ((r - at) * (r + at)).sqrt();
        let angle = f64::atan2(half, at);
        let round = upright(r, (angle, angle + 1.0), (0.0, 3.0));
        let flat = across_x(at, (half, 2.0 * r), (0.0, 3.0));
        keeps_lines_when_moved(&flat, &round, &lines(&[(at, half)], 0.0, 3.0), seed);
    }
}

/// The plane x = `side * r`, tangent to the cylinder of radius `r` about z,
/// its patch turned by 30 degrees in itself so that its edges slant across
/// the touching line.
fn tangent_and_turned(side: f64, r: f64) -> (Plane, Cylinder) {
    let (sin, cos) = f64::sin_cos(FRAC_PI_6);
    let at = [side * r, 0.0, 0.0];
    let flat = plane(
        frame(at, [side, 0.0, 0.0], [0.0, cos, sin]),
        (-10.0, 10.0),
        (-10.0, 10.0),
    );
    let middle = if side > 0.0 { 0.0 } else { PI };
    (
        flat,
        upright(r, (middle - 3.0, middle + 3.0), (-50.0, 50.0)),
    )
}

/// Rounding alone puts the distance of a tangent plane from the axis a few
/// ulps off the radius, which on a large radius is a cut whose lines are tens
/// of times the tolerance apart: it is no cut, and the touching line is the
/// result however the patch is turned.
#[test]
fn a_tangent_plane_turned_in_itself_keeps_its_touching_line_when_moved() {
    let reach = 10.0 / FRAC_PI_6.cos();
    for (seed, r) in [(16, 2.0), (17, 100.0), (18, 1e3), (19, 1e4)] {
        for side in [1.0, -1.0] {
            let (flat, round) = tangent_and_turned(side, r);
            let mut rng = Rng::new(seed);
            for case in 0..400 {
                let m = motion(&mut rng, case);
                let (flat, round) = (flat.moved(&m).unwrap(), round.moved(&m).unwrap());
                let expected = [[side * r, 0.0, -reach], [side * r, 0.0, reach]];
                let moved = [expected.map(|p| moved_point(&m, p))];
                for result in [
                    solve(flat.as_ref(), round.as_ref(), tol()),
                    solve(round.as_ref(), flat.as_ref(), tol()),
                ] {
                    let found: Vec<_> = result.curves().iter().map(|c| c.contact).collect();
                    assert_eq!(found, [Contact::Tangent], "{r} {side} {case}: {result:?}");
                    assert_same_ends(&all_ends(&result), &moved, tol().linear());
                }
            }
        }
    }
}

#[test]
fn a_line_just_past_the_turn_or_the_patch_is_not_found() {
    let round = upright(1.0, (1e-10, PI), (0.0, 5.0));
    let flat = across_y(0.0, (-1.0, 1.0), (0.0, 5.0));
    expect_lines(
        &solve(&flat, &round, tol()),
        &lines(&[(-1.0, 0.0)], 0.0, 5.0),
    );
    let half = upright(1.0, (0.0, PI), (0.0, 5.0));
    let short = across_y(0.0, (-1.0 + 1e-10, 1.0), (0.0, 5.0));
    expect_lines(
        &solve(&short, &half, tol()),
        &lines(&[(1.0, 0.0)], 0.0, 5.0),
    );
}

#[test]
fn patches_that_share_an_edge_at_a_small_angle_keep_all_of_it() {
    for (seed, angle) in [(9, 1e-2), (10, 1e-3), (11, 1e-4), (12, 1e-5)] {
        let (sin, cos) = f64::sin_cos(angle);
        let flat = plane(frame([0.0; 3], UP, X), (0.0, 10.0), (-10.0, 10.0));
        let slope = plane(
            frame([0.0; 3], [-sin, 0.0, cos], [cos, 0.0, sin]),
            (0.0, 10.0),
            (-10.0, 10.0),
        );
        let edge = [[0.0, -10.0, 0.0], [0.0, 10.0, 0.0]];
        keeps_lines_when_moved(&flat, &slope, &[edge], seed);
    }
}

/// The one isolated point of the result.
fn only_point(result: &SurfaceIntersection) -> (Point3, Point2, Point2) {
    assert!(result.curves().is_empty(), "{result:?}");
    let [point] = result.points() else {
        panic!("{result:?}")
    };
    assert_eq!(point.kind, PointKind::Isolated);
    (point.point, point.uv_first, point.uv_second)
}

#[test]
fn moved_patches_that_meet_at_a_corner_keep_their_point() {
    let flat = plane(frame([0.0; 3], UP, X), (-10.0, 10.0), (-10.0, 0.0));
    let wall = across_x(0.0, (0.0, 10.0), (-10.0, 10.0));
    let round = upright(2.0, (0.0, FRAC_PI_3), (0.0, 3.0));
    let above = across_x(1.0, (3.0_f64.sqrt(), 5.0), (3.0, 8.0));
    let pairs: [(&dyn Surface, &dyn Surface, [f64; 3]); 2] = [
        (&flat, &wall, [0.0; 3]),
        (&above, &round, [1.0, 3.0_f64.sqrt(), 3.0]),
    ];
    let mut rng = Rng::new(13);
    for (first, second, at) in pairs {
        for case in 0..400 {
            let m = motion(&mut rng, case);
            let (first, second) = (first.moved(&m).unwrap(), second.moved(&m).unwrap());
            let result = solve(first.as_ref(), second.as_ref(), tol());
            let (point, ..) = only_point(&result);
            let off = (point - moved_point(&m, at)).length();
            assert!(off < tol().linear(), "{case}: {off}");
        }
    }
}

fn near(a: Point2, b: (f64, f64)) -> bool {
    (a.u - b.0).abs() < 1e-9 && (a.v - b.1).abs() < 1e-9
}

#[test]
fn an_isolated_point_on_a_cylinder_has_the_parameters_of_both_surfaces() {
    let y = 3.0_f64.sqrt();
    // The wall starts at z = 3, where the cylinder ends.
    let wall = across_x(1.0, (-5.0, 5.0), (3.0, 8.0));
    for (turn, u, side) in [
        ((0.0, PI), FRAC_PI_3, y),
        ((-PI, 0.0), -FRAC_PI_3, -y),
        ((TAU, 3.0 * PI), TAU + FRAC_PI_3, y),
    ] {
        let round = upright(2.0, turn, (0.0, 3.0));
        let (point, on_wall, on_round) = only_point(&checked(&wall, &round));
        assert!((point - Point3::new(1.0, side, 3.0)).length() < 1e-9);
        assert!(near(on_wall, (side, 3.0)), "{on_wall:?}");
        assert!(near(on_round, (u, 3.0)), "{on_round:?}");
        let (_, on_round, on_wall) = only_point(&checked(&round, &wall));
        assert!(near(on_wall, (side, 3.0)), "{on_wall:?}");
        assert!(near(on_round, (u, 3.0)), "{on_round:?}");
    }
}

/// The point is on the edge of the turn, where the angle of a moved point can
/// come out on either side of it, and on a small cylinder by far more than
/// the angle itself rounds.
#[test]
fn a_moved_isolated_point_on_the_edge_of_the_turn_keeps_its_angle() {
    let r = 0.01;
    let wall = across_x(-r, (-5.0, 5.0), (3.0, 8.0));
    for (turn, u) in [((-PI, 0.0), -PI), ((0.0, PI), PI)] {
        let round = upright(r, turn, (0.0, 3.0));
        let mut rng = Rng::new(14);
        for case in 0..400 {
            let m = motion(&mut rng, case);
            let (wall, round) = (wall.moved(&m).unwrap(), round.moved(&m).unwrap());
            let (.., on_round) = only_point(&solve(wall.as_ref(), round.as_ref(), tol()));
            assert!(near(on_round, (u, 3.0)), "{case}: {on_round:?}");
        }
    }
}

#[test]
fn an_isolated_point_is_in_the_middle_of_its_short_piece() {
    let overlap = BINARY / 2.0;
    let wall = across_x(1.0, (-5.0, 5.0), (3.0 - overlap, 8.0));
    let round = upright(2.0, (0.0, PI), (0.0, 3.0));
    let (point, ..) = only_point(&solve(&wall, &round, binary_tol()));
    assert!((point.z - (3.0 - overlap / 2.0)).abs() < 1e-12, "{point:?}");
}

// Part 1's clamp: the lines are inside both patches by rounding alone, and the
// parameters of their points are still in the domains.
#[test]
fn a_point_at_the_end_of_the_cylinder_keeps_a_height_inside_it() {
    let wall = plane(
        frame([1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 0.0),
    );
    let round = upright(2.0, (0.0, TAU), (1e-13, 3.0));
    let result = solve(&wall, &round, tol());
    assert_eq!(result.points().len(), 2, "{result:?}");
    for point in result.points() {
        assert!((point.point.z - 5e-14).abs() < 1e-20, "{point:?}");
        assert_eq!(point.uv_first.v, 0.0, "{point:?}");
        assert_eq!(point.uv_second.v, 1e-13, "{point:?}");
    }
}

/// A wall that leans by less than the tolerance over the height: the lines
/// are on the cylinder and off the wall, so only the wall's p-curve has an
/// error.
#[test]
fn the_error_of_a_curve_is_the_larger_of_the_two_surfaces() {
    let (sin, cos) = f64::sin_cos(3e-6);
    let wall = plane(
        frame([1.0, 0.0, 1.5], [cos, 0.0, sin], [0.0, 1.0, 0.0]),
        (-5.0, 5.0),
        (-5.0, 5.0),
    );
    let round = upright(2.0, (0.0, TAU), (0.0, 3.0));
    for result in [checked(&wall, &round), checked(&round, &wall)] {
        assert_eq!(result.curves().len(), 2, "{result:?}");
        for curve in result.curves() {
            assert!((curve.error - 4.5e-6).abs() < 1e-8, "{}", curve.error);
        }
    }
}

#[test]
fn a_cylinder_shorter_than_the_tolerance_is_an_error() {
    let t = binary_tol();
    let ring = |height: f64| upright(2.0, (0.0, TAU), (0.0, height));
    let tilted = |angle: f64| {
        let (sin, cos) = f64::sin_cos(angle);
        plane(
            frame([0.0; 3], [-sin, 0.0, cos], [cos, 0.0, sin]),
            (-5.0, 5.0),
            (-5.0, 5.0),
        )
    };
    let refused = |angle: f64, height: f64| {
        let result = intersect_surfaces(&tilted(angle), &ring(height), t);
        assert_eq!(
            result.unwrap_err(),
            IntersectError::UnsupportedSurface,
            "{angle} {height}"
        );
    };
    refused(FRAC_PI_2, BINARY * (1.0 - 1e-9));
    refused(FRAC_PI_2, BINARY / 2.0);
    // A plane nearer to square than to the axis cuts a short ring all the
    // same.
    for angle in [0.0, 1e-9, 0.3] {
        for height in [BINARY * (1.0 - 1e-9), BINARY / 2.0] {
            let result = solve(&tilted(angle), &ring(height), t);
            assert!(!result.is_empty(), "{angle} {height}: {result:?}");
        }
    }
    // A plane that holds the axis direction is along a cylinder of any height
    // from the tolerance up.
    for height in [BINARY, BINARY * (1.0 + 1e-9)] {
        let result = solve(&tilted(FRAC_PI_2), &ring(height), t);
        assert!(!result.is_empty(), "{height}: {result:?}");
    }
    // It leans more than it lies along, though by less than the tolerance:
    // an ellipse, not lines.
    let angle = 50.0_f64.to_radians() + FRAC_PI_2;
    let result = solve(&tilted(angle), &ring(BINARY * 1.1), t);
    assert!(!result.curves().is_empty(), "{result:?}");
    for curve in result.curves() {
        assert!(curve.curve.as_any().is::<Ellipse>(), "{result:?}");
    }
}

/// The P5-11 checker measures a coincidence over the first patch, and this
/// function accepts either patch: with the large one first they disagree.
#[test]
fn the_checker_rejects_a_coincidence_judged_on_the_second_patch() {
    let (sin, cos) = f64::sin_cos(1e-6);
    let small = plane(
        frame([0.0; 3], [-sin, 0.0, cos], [0.0, 1.0, 0.0]),
        (-1.0, 1.0),
        (-1.0, 1.0),
    );
    let large = plane(frame([0.0; 3], UP, X), (-1e3, 1e3), (-1e3, 1e3));
    checked(&small, &large);
    let result = solve(&large, &small, tol());
    let options = CheckOptions::default();
    let found = intersection_violations(&large, &small, &result, tol(), &options);
    assert!(
        matches!(found[..], [Violation::FalseCoincident { .. }]),
        "{found:?}"
    );
}

/// Rounding tilts moved parallel planes against each other, so that their
/// carriers cross very far off.
#[test]
fn moved_parallel_planes_stay_apart() {
    let flat = |z: f64| plane(frame([0.0, 0.0, z], UP, X), (-10.0, 10.0), (-10.0, 10.0));
    let mut rng = Rng::new(15);
    for gap in [1.5 * tol().linear(), 1e-3, 1.0] {
        for case in 0..400 {
            let m = motion(&mut rng, case);
            let (one, two) = (flat(0.0).moved(&m).unwrap(), flat(gap).moved(&m).unwrap());
            let result = solve(one.as_ref(), two.as_ref(), tol());
            assert!(result.is_empty(), "{gap} {case}: {result:?}");
        }
    }
}

/// Far off and at a small angle, the rounding of the line is large, but never
/// taken to be more than the tolerance.
#[test]
fn the_allowance_for_a_shallow_crossing_far_off_is_at_most_the_tolerance() {
    let (sin, cos) = f64::sin_cos(1e-5);
    let at = [1e4, 0.0, 0.0];
    let flat = plane(frame(at, UP, X), (0.0, 10.0), (-10.0, 10.0));
    for (short, count) in [(0.0, 1), (1.5 * tol().linear(), 0)] {
        let slope = plane(
            frame(at, [-sin, 0.0, cos], [cos, 0.0, sin]),
            (short, 10.0),
            (-10.0, 10.0),
        );
        let result = solve(&flat, &slope, tol());
        assert_eq!(result.curves().len(), count, "{short}: {result:?}");
    }
}

#[test]
fn the_rounding_of_a_line_comes_from_whichever_patch_reaches_furthest() {
    // The line is 5e-10 past the end of a patch that starts 2e5 away.
    let at = 1.0 + 5e-10;
    let long = across_y(0.0, (-2e5, 1.0), (0.0, 3.0));
    let near = across_x(at, (-5.0, 5.0), (0.0, 3.0));
    for (first, second) in [(&long, &near), (&near, &long)] {
        expect_lines(&checked(first, second), &lines(&[(at, 0.0)], 0.0, 3.0));
    }
}
