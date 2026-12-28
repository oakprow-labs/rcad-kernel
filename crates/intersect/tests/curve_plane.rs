//! Lines, circles and ellipses with a plane. Each root is chosen first and
//! the curve or the plane built through it; the boundaries use a
//! power-of-two tolerance, so that a gap of exactly the tolerance is exact.

use crate::curve_roots::{
    BINARY, JUST_OVER, JUST_UNDER, binary_tol, expect_points, level_plane, point, solve, vector,
};
use crate::fixtures::{frame, plane, range, tol};
use geometry::{GeometryError, Line, Plane, Point3, Surface, Vector3};
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::{CurveSurfaceIntersection, IntersectError, intersect_curve_surface};

fn unit(v: [f64; 3]) -> Vector3 {
    vector(v).normalized().unwrap()
}

/// The line through `target` that is at parameter `at` there, over `from..to`.
fn line_through(target: Point3, direction: [f64; 3], at: f64, from: f64, to: f64) -> Line {
    let d = unit(direction);
    Line::new(target - d * at, d, range(from, to), tol()).unwrap()
}

fn line_on_x_axis_height(height: f64, from: f64, to: f64) -> Line {
    let origin = point([0.0, 0.0, height]);
    Line::new(origin, vector([1.0, 0.0, 0.0]), range(from, to), tol()).unwrap()
}

fn vertical(from: f64, to: f64) -> Line {
    Line::new(
        point([0.0; 3]),
        vector([0.0, 0.0, 1.0]),
        range(from, to),
        tol(),
    )
    .unwrap()
}

fn tilted_planes() -> Vec<Plane> {
    [
        ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]),
        ([0.2, -0.4, 1.0], [1.0, 0.0, 0.0], [1.0, 2.0, 3.0]),
        ([1.0, 1.0, -0.1], [0.0, 0.0, 1.0], [-3.0, 0.5, 2.0]),
    ]
    .map(|(z, x, o)| plane(frame(o, z, x), (-20.0, 20.0), (-20.0, 20.0)))
    .into()
}

#[test]
fn a_line_through_a_chosen_point_of_a_plane_crosses_at_its_parameter() {
    for plane in tilted_planes() {
        for (uv, direction, at) in [
            ((0.5, -1.0), [0.1, 0.2, 1.0], 0.25),
            ((3.0, 2.0), [1.0, 1.0, 0.5], 3.5),
            ((-2.0, 4.0), [0.0, 0.3, -1.0], -2.0),
        ] {
            let target = plane.evaluate(uv.0, uv.1).unwrap();
            let line = line_through(target, direction, at, -5.0, 5.0);
            let result = solve(&line, &plane, tol());
            expect_points(&line, &plane, &result, tol(), &[(at, Transversal)]);
            let found = &result.points()[0];
            assert!((found.uv.u - uv.0).abs() < 1e-9 && (found.uv.v - uv.1).abs() < 1e-9);
        }
    }
}

#[test]
fn a_line_whose_root_is_past_its_domain_misses() {
    let plane = level_plane(0.0, 10.0);
    let line = line_through(point([1.0, 1.0, 0.0]), [0.0, 0.0, 1.0], 6.0, -5.0, 5.0);
    assert!(solve(&line, &plane, tol()).is_empty());
    let line = line_through(point([1.0, 1.0, 0.0]), [0.0, 0.0, 1.0], -6.0, -5.0, 5.0);
    assert!(solve(&line, &plane, tol()).is_empty());
}

#[test]
fn a_root_exactly_at_either_end_of_a_line_is_kept_once() {
    let plane = level_plane(0.0, 10.0);
    for (from, to, at) in [(0.0, 1.0, 0.0), (-1.0, 0.0, 0.0), (-1.0, 3.0, 3.0)] {
        let line = line_through(point([2.0, 3.0, 0.0]), [0.0, 0.0, 1.0], at, from, to);
        let result = solve(&line, &plane, tol());
        expect_points(&line, &plane, &result, tol(), &[(at, Transversal)]);
    }
}

#[test]
fn an_end_of_a_line_under_the_tolerance_from_the_plane_is_a_touch_not_a_crossing() {
    let plane = level_plane(0.0, 10.0);
    let t = binary_tol();
    let start = vertical(JUST_UNDER, 1.0);
    expect_points(
        &start,
        &plane,
        &solve(&start, &plane, t),
        t,
        &[(JUST_UNDER, Tangent)],
    );
    let end = vertical(-1.0, -JUST_UNDER);
    expect_points(
        &end,
        &plane,
        &solve(&end, &plane, t),
        t,
        &[(-JUST_UNDER, Tangent)],
    );
}

#[test]
fn a_shallow_line_starting_near_the_plane_meets_it_once_at_its_start() {
    let plane = level_plane(0.0, 10.0);
    let t = binary_tol();
    let slope = vector([1.0, 0.0, -1.0 / 16.0]).normalized().unwrap();
    let start = point([0.0, 0.0, 0.5 * BINARY]);
    let line = Line::new(start, slope, range(0.0, 1.0), tol()).unwrap();
    let result = solve(&line, &plane, t);
    expect_points(&line, &plane, &result, t, &[(0.0, Transversal)]);
    let root = 0.5 * BINARY * (1.0f64 + 1.0 / 256.0).sqrt() * 16.0;
    assert!(
        root > 4.0 * t.linear(),
        "the crossing is well apart from the start"
    );
}

#[test]
fn an_end_of_a_line_exactly_the_tolerance_from_the_plane_is_not() {
    let plane = level_plane(0.0, 10.0);
    let t = binary_tol();
    assert!(solve(&vertical(BINARY, 1.0), &plane, t).is_empty());
    assert!(solve(&vertical(-1.0, -BINARY), &plane, t).is_empty());
    assert!(solve(&vertical(JUST_OVER, 1.0), &plane, t).is_empty());
}

#[test]
fn an_end_under_the_tolerance_and_a_root_just_inside_make_one_point() {
    let plane = level_plane(0.0, 10.0);
    let t = binary_tol();
    let line = vertical(-1.0, JUST_UNDER);
    let result = solve(&line, &plane, t);
    expect_points(&line, &plane, &result, t, &[(JUST_UNDER, Transversal)]);
}

#[test]
fn a_root_beyond_the_tolerance_from_the_end_stays_apart_from_it() {
    let plane = level_plane(0.0, 10.0);
    let t = binary_tol();
    let line = vertical(-1.0, JUST_OVER);
    let result = solve(&line, &plane, t);
    expect_points(&line, &plane, &result, t, &[(0.0, Transversal)]);
}

#[test]
fn a_line_parallel_to_a_plane_under_the_tolerance_lies_in_it() {
    let plane = level_plane(0.0, 10.0);
    let t = binary_tol();
    for height in [0.0, JUST_UNDER, -JUST_UNDER] {
        let line = line_on_x_axis_height(height, -2.0, 2.0);
        let result = solve(&line, &plane, t);
        assert_eq!(result, CurveSurfaceIntersection::lies_in(height.abs()));
    }
}

#[test]
fn a_line_parallel_to_a_plane_by_the_tolerance_or_more_misses() {
    let plane = level_plane(0.0, 10.0);
    let t = binary_tol();
    for height in [BINARY, -BINARY, JUST_OVER, 5.0] {
        assert!(solve(&line_on_x_axis_height(height, -2.0, 2.0), &plane, t).is_empty());
    }
}

#[test]
fn a_line_in_a_plane_outside_its_patch_still_lies_in_the_carrier() {
    let plane = plane(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (0.0, 1.0),
        (0.0, 1.0),
    );
    let line = Line::new(
        point([10.0, 10.0, 0.0]),
        vector([1.0, 0.0, 0.0]),
        range(0.0, 5.0),
        tol(),
    )
    .unwrap();
    assert_eq!(
        solve(&line, &plane, tol()),
        CurveSurfaceIntersection::lies_in(0.0)
    );
}

#[test]
fn a_sloped_line_lies_in_the_plane_if_both_ends_are_under_the_tolerance() {
    let plane = level_plane(0.0, 10.0);
    let slope = |rise: f64| {
        let d = unit([1.0, 0.0, rise]);
        Line::new(point([0.0; 3]), d, range(0.0, 1.0), tol()).unwrap()
    };
    let t = tol();
    let line = slope(0.5 * t.linear());
    let CurveSurfaceIntersection::LiesIn { deviation, .. } = solve(&line, &plane, t) else {
        panic!("a line within the tolerance of the plane lies in it");
    };
    assert!((deviation - 0.5 * t.linear()).abs() < 1e-12, "{deviation}");
    let line = slope(2.0 * t.linear());
    expect_points(
        &line,
        &plane,
        &solve(&line, &plane, t),
        t,
        &[(0.0, Transversal)],
    );
}

#[test]
fn a_root_outside_the_patch_is_dropped_and_one_within_the_tolerance_is_clamped() {
    let plane = plane(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        (0.0, 1.0),
        (0.0, 1.0),
    );
    let t = binary_tol();
    let at = |x: f64| {
        let line = Line::new(
            point([x, 0.5, -1.0]),
            vector([0.0, 0.0, 1.0]),
            range(0.0, 2.0),
            t,
        );
        let line = line.unwrap();
        let result = solve(&line, &plane, t);
        (line, result)
    };
    let (line, inside) = at(1.0 + JUST_UNDER);
    expect_points(&line, &plane, &inside, t, &[(1.0, Transversal)]);
    assert_eq!(inside.points()[0].uv.u, 1.0);
    assert!(at(1.0 + BINARY).1.is_empty());
    assert!(at(1.0 + JUST_OVER).1.is_empty());
    assert!(at(-0.5).1.is_empty());
    let (line, inside) = at(1.0);
    expect_points(&line, &plane, &inside, t, &[(1.0, Transversal)]);
}

#[test]
fn a_plane_too_far_to_measure_is_a_geometry_error() {
    let far = plane(
        frame([-1e308, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
        (-1.0, 1.0),
        (-1.0, 1.0),
    );
    let line = Line::new(
        point([1e308, 0.0, 0.0]),
        vector([0.0, 0.0, 1.0]),
        range(0.0, 1.0),
        tol(),
    );
    let result = intersect_curve_surface(&line.unwrap(), &far, tol());
    assert_eq!(
        result.unwrap_err(),
        IntersectError::Geometry(GeometryError::Overflow)
    );
}

#[test]
fn a_tolerance_wider_than_the_default_widens_every_rule() {
    let wide = numeric::Tolerance::new(0.1, 1e-11).unwrap();
    let plane = level_plane(0.0, 10.0);
    let line = line_on_x_axis_height(0.05, -2.0, 2.0);
    assert_eq!(
        solve(&line, &plane, wide),
        CurveSurfaceIntersection::lies_in(0.05)
    );
    assert!(solve(&line, &plane, tol()).is_empty());
}
