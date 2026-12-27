//! A plane with a plane. Each line is solved by hand from the two plane
//! equations, and the boundaries say which side of the tolerance they are on.

use crate::curve_roots::{BINARY, binary_tol};
use crate::fixtures::{cylinder, frame, plane, range, tol};
use crate::surface_common::{Rng, all_ends, assert_same_ends, checked, expect_lines, solve};
use geometry::{ParameterRange, Plane, Point3, Sphere, Surface, Vector3};
use intersect::{
    Contact, Facing, IntersectError, PointKind, SurfaceIntersection, intersect_surfaces,
};

const WIDE: (f64, f64) = (-10.0, 10.0);

/// The plane z = `height`, with `u` along x and `v` along y.
fn level(height: f64, u: (f64, f64), v: (f64, f64)) -> Plane {
    plane(
        frame([0.0, 0.0, height], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        u,
        v,
    )
}

/// The plane x = `at`, with `u` along y and `v` along z.
fn wall(at: f64, u: (f64, f64), v: (f64, f64)) -> Plane {
    plane(
        frame([at, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        u,
        v,
    )
}

/// The plane z = 0 turned by `angle` about the y axis, `half` wide each way.
fn tilted(angle: f64, half: f64) -> Plane {
    let (sin, cos) = angle.sin_cos();
    plane(
        frame([0.0; 3], [-sin, 0.0, cos], [0.0, 1.0, 0.0]),
        (-half, half),
        (-half, half),
    )
}

fn coincidence(first: &Plane, second: &Plane) -> (Facing, f64) {
    match checked(first, second) {
        SurfaceIntersection::Coincident {
            facing, deviation, ..
        } => (facing, deviation),
        other => panic!("not coincident: {other:?}"),
    }
}

#[test]
fn two_perpendicular_planes_meet_in_a_line() {
    let (first, second) = (level(0.0, WIDE, WIDE), wall(0.0, WIDE, WIDE));
    let result = checked(&first, &second);
    expect_lines(&result, &[[[0.0, -10.0, 0.0], [0.0, 10.0, 0.0]]]);
    let curve = &result.curves()[0];
    assert_eq!((curve.closed, curve.contact), (false, Contact::Transversal));
    assert_eq!(curve.error, 0.0);
}

#[test]
fn the_line_is_cut_to_where_both_patches_reach() {
    // x + z = 3 meets z = 0 in x = 3; its `u` is y.
    let slope = plane(
        frame([3.0, 0.0, 0.0], [1.0, 0.0, 1.0], [0.0, 1.0, 0.0]),
        (-4.0, 20.0),
        (-30.0, 30.0),
    );
    let flat = level(0.0, WIDE, WIDE);
    let expected = [[[3.0, -4.0, 0.0], [3.0, 10.0, 0.0]]];
    expect_lines(&checked(&flat, &slope), &expected);
    expect_lines(&checked(&slope, &flat), &expected);
}

#[test]
fn a_line_outside_either_patch_is_nothing() {
    let flat = level(0.0, WIDE, WIDE);
    assert!(checked(&flat, &wall(11.0, WIDE, WIDE)).is_empty());
    assert!(checked(&flat, &wall(0.0, (11.0, 20.0), WIDE)).is_empty());
    assert!(checked(&flat, &wall(0.0, WIDE, (1.0, 10.0))).is_empty());
}

#[test]
fn a_line_along_the_edges_of_both_patches_is_found() {
    let flat = level(0.0, (0.0, 10.0), WIDE);
    let upright = wall(0.0, WIDE, (0.0, 10.0));
    expect_lines(
        &checked(&flat, &upright),
        &[[[0.0, -10.0, 0.0], [0.0, 10.0, 0.0]]],
    );
}

#[test]
fn patches_that_meet_at_a_corner_alone_give_an_isolated_point() {
    let flat = level(0.0, WIDE, (-10.0, 0.0));
    let upright = wall(0.0, (0.0, 10.0), WIDE);
    let result = checked(&flat, &upright);
    assert!(result.curves().is_empty(), "{result:?}");
    let [point] = result.points() else {
        panic!("{result:?}")
    };
    assert_eq!(point.kind, PointKind::Isolated);
    assert!((point.point - Point3::new(0.0, 0.0, 0.0)).length() < 1e-12);
}

#[test]
fn an_isolated_point_has_parameters_inside_the_domains() {
    // The patches miss by less than the rounding, so that the middle of what
    // they share is just outside both.
    let flat = level(0.0, WIDE, (-10.0, 0.0));
    let upright = wall(0.0, (1e-13, 10.0), WIDE);
    let result = solve(&flat, &upright, tol());
    let [point] = result.points() else {
        panic!("{result:?}")
    };
    assert_eq!(point.uv_first.v, 0.0);
    assert_eq!(point.uv_second.u, 1e-13);
}

#[test]
fn a_shared_piece_shorter_than_the_tolerance_is_a_point() {
    let flat = level(0.0, WIDE, (-10.0, 0.0));
    for (overlap, curves) in [(2.0 * BINARY, 1), (BINARY, 1), (BINARY / 2.0, 0)] {
        let upright = wall(0.0, (-overlap, 10.0), WIDE);
        let result = solve(&flat, &upright, binary_tol());
        assert_eq!(result.curves().len(), curves, "{overlap}: {result:?}");
        assert_eq!(result.points().len(), 1 - curves, "{overlap}: {result:?}");
    }
}

#[test]
fn one_plane_twice_is_coincident_with_its_facing() {
    let flat = level(0.0, WIDE, WIDE);
    assert_eq!(coincidence(&flat, &flat), (Facing::Same, 0.0));
    let flipped = plane(
        frame([1.0, 2.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]),
        WIDE,
        WIDE,
    );
    assert_eq!(coincidence(&flat, &flipped), (Facing::Opposite, 0.0));
}

#[test]
fn coplanar_patches_that_miss_each_other_are_still_one_surface() {
    let far = level(0.0, (100.0, 120.0), WIDE);
    assert_eq!(coincidence(&level(0.0, WIDE, WIDE), &far).0, Facing::Same);
}

#[test]
fn parallel_planes_are_one_only_when_less_than_the_tolerance_apart() {
    let t = binary_tol();
    let flat = level(0.0, WIDE, WIDE);
    for (height, same) in [
        (BINARY * (1.0 - 1e-9), true),
        (BINARY, false),
        (BINARY * (1.0 + 1e-9), false),
        (1.0, false),
    ] {
        for height in [height, -height] {
            let result = solve(&flat, &level(height, WIDE, WIDE), t);
            match result {
                SurfaceIntersection::Coincident { deviation, .. } if same => {
                    assert_eq!(deviation, height.abs());
                }
                SurfaceIntersection::Empty if !same => {}
                other => panic!("{height}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_tilt_counts_by_the_gap_it_opens_across_the_patches() {
    let flat = level(0.0, WIDE, WIDE);
    for angle in [1e-12, 1e-11, 1e-10] {
        let (facing, deviation) = coincidence(&flat, &tilted(angle, 10.0));
        assert_eq!(facing, Facing::Same, "{angle}");
        assert!(
            (deviation - 10.0 * angle).abs() <= 1e-3 * deviation,
            "{angle}"
        );
    }
    // 1e-5 rad over 10 mm is 1e-4 mm: the line along y.
    let result = checked(&flat, &tilted(1e-5, 10.0));
    let along_y = [[[0.0, -10.0, 0.0], [0.0, 10.0, 0.0]]];
    assert_eq!(result.curves().len(), 1, "{result:?}");
    let found = all_ends(&result);
    let expected = along_y.map(|l| l.map(|p| Point3::new(p[0], p[1], p[2])));
    assert_same_ends(&found, &expected, 1e-6);
}

#[test]
fn each_tilt_is_a_line_or_one_plane_on_the_two_sides_of_the_tolerance() {
    for angle in [1e-12, 1e-11, 1e-10, 1e-5] {
        // The half width at which the gap at the edge is the tolerance.
        let edge = tol().linear() / angle;
        for (half, lines) in [(edge * 0.999, 0), (edge * 1.001, 1)] {
            let (first, second) = (
                tilted(angle, half),
                level(0.0, (-half, half), (-half, half)),
            );
            for result in [solve(&first, &second, tol()), solve(&second, &first, tol())] {
                assert_eq!(result.curves().len(), lines, "{angle} {half}: {result:?}");
                let same = matches!(result, SurfaceIntersection::Coincident { .. });
                assert_eq!(same, lines == 0, "{angle} {half}: {result:?}");
            }
        }
    }
}

#[test]
fn a_small_patch_within_the_tolerance_of_a_large_plane_is_on_it() {
    // 1e-6 rad over 1 mm is 1e-6 mm, over 1 m it is 1e-3 mm.
    let (small, large) = (tilted(1e-6, 1.0), level(0.0, (-1e3, 1e3), (-1e3, 1e3)));
    for (first, second) in [(&small, &large), (&large, &small)] {
        match solve(first, second, tol()) {
            SurfaceIntersection::Coincident { deviation, .. } => {
                assert!(deviation < tol().linear(), "{deviation}");
            }
            other => panic!("{other:?}"),
        }
    }
}

#[test]
fn a_surface_that_is_not_covered_yet_is_an_error() {
    let flat = level(0.0, WIDE, WIDE);
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let round = cylinder(f, 2.0, ParameterRange::FULL_TURN, WIDE);
    let ball = Sphere::new(f, 2.0, ParameterRange::FULL_TURN, range(-1.0, 1.0), tol()).unwrap();
    // Its axis passes beside the other's, and it only dips into it.
    let f = frame([0.0, 2.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let across = cylinder(f, 1.0, ParameterRange::FULL_TURN, WIDE);
    let pairs: [(&dyn Surface, &dyn Surface); 3] =
        [(&flat, &ball), (&ball, &flat), (&round, &across)];
    for (first, second) in pairs {
        assert_eq!(
            intersect_surfaces(first, second, tol()).unwrap_err(),
            IntersectError::UnsupportedSurface
        );
    }
}

/// A plane with a random normal through `p`, its frame's origin away from
/// `p` in the plane, and its patch holding `p` well inside.
fn through(rng: &mut Rng, p: Point3) -> (Plane, Vector3) {
    let normal = rng.direction();
    let x = normal.cross(rng.direction()).normalized().unwrap();
    let y = normal.cross(x);
    let (a, b) = (rng.between(-50.0, 50.0), rng.between(-50.0, 50.0));
    let origin = p - x * a - y * b;
    let f = frame(
        [origin.x, origin.y, origin.z],
        [normal.x, normal.y, normal.z],
        [x.x, x.y, x.z],
    );
    let patch = plane(f, (a - 20.0, a + 30.0), (b - 40.0, b + 10.0));
    (patch, normal)
}

#[test]
fn random_pairs_keep_their_line_when_swapped_and_when_moved() {
    let mut rng = Rng::new(513);
    for case in 0..300 {
        let p = Point3::new(0.0, 0.0, 0.0) + rng.direction() * rng.between(0.0, 1e4);
        let (first, n1) = through(&mut rng, p);
        let (second, n2) = through(&mut rng, p);
        if n1.cross(n2).length() < 0.05 {
            continue;
        }
        let result = solve(&first, &second, tol());
        let [curve] = result.curves() else {
            panic!("{case}: {result:?}")
        };
        let segments = all_ends(&result);
        for end in segments[0] {
            assert!((end - p).dot(n1).abs() < tol().linear(), "{case}");
            assert!((end - p).dot(n2).abs() < tol().linear(), "{case}");
        }
        // The point the planes were built through is on the segment.
        let [a, b] = segments[0];
        let along = (b - a).normalized().unwrap();
        let t = (p - a).dot(along);
        assert!(t > 0.0 && t < (b - a).length(), "{case}: {t}");
        assert!((p - a - along * t).length() < tol().linear(), "{case}");
        assert!(curve.error < tol().linear(), "{case}: {}", curve.error);
        let swapped = solve(&second, &first, tol());
        assert_same_ends(&all_ends(&swapped), &segments, tol().linear());
        let motion = rng.motion();
        let (one, two) = (
            first.moved(&motion).unwrap(),
            second.moved(&motion).unwrap(),
        );
        let moved: Vec<_> = segments
            .iter()
            .map(|s| s.map(|q| motion.apply_point(q).unwrap()))
            .collect();
        let found = solve(one.as_ref(), two.as_ref(), tol());
        assert_same_ends(&all_ends(&found), &moved, tol().linear());
    }
}

/// How far a p-curve is outside the plane's domain at its ends.
fn outside(pcurve: &dyn geometry::Curve2, patch: &Plane) -> f64 {
    let (u, v) = (patch.u_domain(), patch.v_domain());
    let past = |x: f64, domain: ParameterRange| (domain.start() - x).max(x - domain.end());
    let domain = pcurve.domain();
    [domain.start(), domain.end()]
        .into_iter()
        .map(|t| {
            let at = pcurve.evaluate(t).unwrap();
            past(at.u, u).max(past(at.v, v)).max(0.0)
        })
        .fold(0.0, f64::max)
}

/// Planes this near to parallel cross at a line that rounding moves by the
/// tolerance, and the line may drift by as much again along an edge that it
/// starts that near: it is found up to the tolerance from the edge (`<`), and
/// at the other end it is outside the patch by up to twice the tolerance.
#[test]
fn a_line_along_an_edge_is_outside_the_patch_by_at_most_twice_the_tolerance() {
    let t = tol().linear();
    let (sin, cos) = (2e-9_f64).sin_cos();
    // The second patch is turned in itself, so that its edge runs across the
    // line by 4.9e-6 over each 1e4 mm.
    let (turn_sin, turn_cos) = (4.9e-10_f64).sin_cos();
    let first = level(0.0, (-1e4, 1e4), (-1e4, 1e4));
    let slanted = |start: f64| {
        let x = [cos * turn_cos, turn_sin, sin * turn_cos];
        let f = frame([0.0; 3], [-sin, 0.0, cos], x);
        plane(f, (start, 1e4), (-1e4, 1e4))
    };
    let reached = |share: f64| solve(&first, &slanted(share * t), tol());
    assert!(reached(1.0001).is_empty());
    let found = reached(0.9999);
    let [curve] = found.curves() else {
        panic!("{found:?}")
    };
    let patches = [&first, &slanted(0.9999 * t)];
    let past = outside(curve.pcurve_first.as_ref(), patches[0])
        .max(outside(curve.pcurve_second.as_ref(), patches[1]));
    assert!(past > t && past <= 2.0 * t, "{}", past / t);
}
