//! Lines with a cylinder. The roots are chosen first, as two points of the
//! cylinder that the line is built through; the boundaries use a
//! power-of-two tolerance.

use crate::curve_roots::{
    BINARY, JUST_OVER, JUST_UNDER, binary_tol, expect_points, point, solve, vector,
};
use crate::fixtures::{cylinder, frame, range, tol};
use geometry::{Cylinder, Line, ParameterRange, Surface};
use numeric::Tolerance;
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::CurveSurfaceIntersection;
use std::f64::consts::{PI, TAU};

/// The unit cylinder about the z axis, 20 mm tall.
fn unit_cylinder() -> Cylinder {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, 1.0, ParameterRange::FULL_TURN, (-10.0, 10.0))
}

/// The line `x = m` in the xy plane, along y, over `-2..2`.
fn across(m: f64) -> Line {
    Line::new(
        point([m, 0.0, 0.0]),
        vector([0.0, 1.0, 0.0]),
        range(-2.0, 2.0),
        tol(),
    )
    .unwrap()
}

fn tilted_cylinder() -> Cylinder {
    let f = frame([1.0, -2.0, 0.5], [0.3, 0.5, 0.8], [1.0, 0.0, 0.0]);
    cylinder(f, 3.0, ParameterRange::FULL_TURN, (-20.0, 20.0))
}

#[test]
fn a_line_through_two_chosen_points_of_a_cylinder_crosses_at_them() {
    let cylinder = tilted_cylinder();
    for ((u1, v1), (u2, v2)) in [
        ((0.3, -2.0), (2.5, 3.0)),
        ((1.0, 1.0), (4.0, 1.0)),
        ((5.5, -3.0), (0.2, 4.0)),
        ((0.0, 0.0), (PI, 0.5)),
    ] {
        let first = cylinder.evaluate(u1, v1).unwrap();
        let second = cylinder.evaluate(u2, v2).unwrap();
        let length = (second - first).length();
        let direction = (second - first).normalized().unwrap();
        let line = Line::new(first, direction, range(-1.0, length + 1.0), tol()).unwrap();
        let result = solve(&line, &cylinder, tol());
        let expected = [(0.0, Transversal), (length, Transversal)];
        expect_points(&line, &cylinder, &result, tol(), &expected);
    }
}

#[test]
fn only_the_roots_inside_the_line_s_domain_are_kept() {
    let cylinder = tilted_cylinder();
    let first = cylinder.evaluate(1.0, 1.0).unwrap();
    let second = cylinder.evaluate(4.0, 1.0).unwrap();
    let length = (second - first).length();
    let direction = (second - first).normalized().unwrap();
    for (from, to, expected) in [
        (-1.0, length / 2.0, vec![0.0]),
        (length / 2.0, length + 1.0, vec![length]),
        (0.0, length, vec![0.0, length]),
        (-1.0, 0.0, vec![0.0]),
        (length, length + 1.0, vec![length]),
        (-3.0, -1.0, vec![]),
    ] {
        let line = Line::new(first, direction, range(from, to), tol()).unwrap();
        let result = solve(&line, &cylinder, tol());
        let expected: Vec<_> = expected.into_iter().map(|t| (t, Transversal)).collect();
        if expected.is_empty() {
            assert!(result.is_empty());
        } else {
            expect_points(&line, &cylinder, &result, tol(), &expected);
        }
    }
}

#[test]
fn a_line_grazing_a_cylinder_touches_it_where_it_was_built_to() {
    let cylinder = tilted_cylinder();
    for (u, v, climb) in [(0.4, 1.0, 0.0), (2.0, -3.0, 0.7), (5.0, 2.0, -1.5)] {
        let on = cylinder.evaluate(u, v).unwrap();
        let slope = cylinder.derivatives(u, v, 1).unwrap().get(1, 0).unwrap();
        let axis = cylinder.frame().z_axis();
        let direction = (slope.normalized().unwrap() + axis * climb)
            .normalized()
            .unwrap();
        let line = Line::new(on, direction, range(-1.0, 1.0), tol()).unwrap();
        let result = solve(&line, &cylinder, tol());
        expect_points(&line, &cylinder, &result, tol(), &[(0.0, Tangent)]);
    }
}

#[test]
fn a_line_inside_by_the_tolerance_crosses_twice_and_by_less_touches_once() {
    let cylinder = unit_cylinder();
    let t = binary_tol();
    let half = (BINARY * (2.0 - BINARY)).sqrt();
    let result = solve(&across(1.0 - BINARY), &cylinder, t);
    let expected = [(-half, Transversal), (half, Transversal)];
    expect_points(&across(1.0 - BINARY), &cylinder, &result, t, &expected);
    let line = across(1.0 - JUST_OVER);
    assert_eq!(solve(&line, &cylinder, t).points().len(), 2);
    for m in [1.0 - JUST_UNDER, 1.0, 1.0 + JUST_UNDER] {
        let result = solve(&across(m), &cylinder, t);
        expect_points(&across(m), &cylinder, &result, t, &[(0.0, Tangent)]);
    }
}

#[test]
fn a_line_outside_by_the_tolerance_or_more_misses() {
    let cylinder = unit_cylinder();
    let t = binary_tol();
    for m in [1.0 + BINARY, 1.0 + JUST_OVER, 1.5, -1.0 - BINARY] {
        assert!(solve(&across(m), &cylinder, t).is_empty(), "{m}");
    }
}

#[test]
fn a_line_along_a_ruling_lies_in_the_cylinder_to_within_the_tolerance() {
    let cylinder = unit_cylinder();
    let t = binary_tol();
    let ruling = |m: f64| {
        Line::new(
            point([m, 0.0, 0.0]),
            vector([0.0, 0.0, 1.0]),
            range(-3.0, 3.0),
            tol(),
        )
        .unwrap()
    };
    assert_eq!(
        solve(&ruling(1.0), &cylinder, t),
        CurveSurfaceIntersection::lies_in(0.0)
    );
    for m in [1.0 + JUST_UNDER, 1.0 - JUST_UNDER] {
        let CurveSurfaceIntersection::LiesIn { deviation, .. } = solve(&ruling(m), &cylinder, t)
        else {
            panic!("{m}");
        };
        assert!((deviation - JUST_UNDER).abs() < 1e-12, "{deviation}");
    }
    for m in [1.0 + BINARY, 1.0 - BINARY, 1.0 + JUST_OVER, 1.5, 0.5] {
        assert!(solve(&ruling(m), &cylinder, t).is_empty(), "{m}");
    }
}

#[test]
fn a_line_nearly_along_a_ruling_lies_in_it_until_it_drifts_by_the_tolerance() {
    let cylinder = unit_cylinder();
    let slanted = |lean: f64| {
        let d = vector([0.0, lean, 1.0]).normalized().unwrap();
        Line::new(point([1.0, 0.0, 0.0]), d, range(-1.0, 1.0), tol()).unwrap()
    };
    let CurveSurfaceIntersection::LiesIn { deviation, .. } =
        solve(&slanted(1e-3), &cylinder, tol())
    else {
        panic!("a drift of 5e-7 is under the tolerance");
    };
    assert!((deviation - 5e-7).abs() < 1e-9, "{deviation}");
    let line = slanted(1e-2);
    let result = solve(&line, &cylinder, tol());
    expect_points(&line, &cylinder, &result, tol(), &[(0.0, Tangent)]);
}

#[test]
fn a_line_starting_under_the_tolerance_from_the_wall_reports_its_start_in_place_of_the_root() {
    let cylinder = unit_cylinder();
    let t = binary_tol();
    let radial = |from: f64| {
        Line::new(
            point([0.0; 3]),
            vector([1.0, 0.0, 0.0]),
            range(from, 3.0),
            tol(),
        )
        .unwrap()
    };
    let line = radial(1.0 - BINARY);
    expect_points(
        &line,
        &cylinder,
        &solve(&line, &cylinder, t),
        t,
        &[(1.0, Transversal)],
    );
    let line = radial(1.0 - JUST_OVER);
    expect_points(
        &line,
        &cylinder,
        &solve(&line, &cylinder, t),
        t,
        &[(1.0, Transversal)],
    );
    let from = 1.0 - JUST_UNDER;
    let line = radial(from);
    expect_points(
        &line,
        &cylinder,
        &solve(&line, &cylinder, t),
        t,
        &[(from, Transversal)],
    );
}

#[test]
fn a_root_outside_the_patch_is_dropped_and_one_on_the_far_side_of_the_seam_is_found() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let patch = cylinder(f, 1.0, range(5.0, 7.0), (0.0, 1.0));
    let through = |u: f64, v: f64| {
        let p = point([u.cos(), u.sin(), v]);
        let d = vector([u.cos(), u.sin(), 0.0]);
        Line::new(p - d * 0.5, d, range(0.0, 1.0), tol()).unwrap()
    };
    let line = through(6.5, 0.5);
    let result = solve(&line, &patch, tol());
    expect_points(&line, &patch, &result, tol(), &[(0.5, Transversal)]);
    assert!((result.points()[0].uv.u - 6.5).abs() < 1e-9);
    let line = through(6.5 - TAU, 0.5);
    assert_eq!(solve(&line, &patch, tol()).points().len(), 1);
    assert!(solve(&through(4.0, 0.5), &patch, tol()).is_empty());
    assert!(solve(&through(6.5, 1.5), &patch, tol()).is_empty());
    assert!(solve(&through(6.5, -0.5), &patch, tol()).is_empty());
}

#[test]
fn a_slanted_line_is_in_the_cylinder_only_if_it_stays_under_the_tolerance_from_it() {
    let cylinder = unit_cylinder();
    let t = binary_tol();
    let outward = |to: f64| {
        Line::new(
            point([0.0; 3]),
            vector([1.0, 0.0, 0.0]),
            range(1.0, to),
            tol(),
        )
        .unwrap()
    };
    let near = outward(1.0 + JUST_UNDER);
    let result = solve(&near, &cylinder, t);
    assert_eq!(result, CurveSurfaceIntersection::lies_in(JUST_UNDER));
    let exact = outward(1.0 + BINARY);
    expect_points(
        &exact,
        &cylinder,
        &solve(&exact, &cylinder, t),
        t,
        &[(1.0, Transversal)],
    );
}

/// The unit cylinder about the z axis through `at`.
fn unit_cylinder_at(at: [f64; 3]) -> Cylinder {
    let f = frame(at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cylinder(f, 1.0, ParameterRange::FULL_TURN, (-10.0, 10.0))
}

/// The line along y that is `m` from the axis of `unit_cylinder_at(at)`.
fn across_at(at: [f64; 3], m: f64) -> Line {
    Line::new(
        point([at[0] + m, at[1], at[2]]),
        vector([0.0, 1.0, 0.0]),
        range(-2.0, 2.0),
        tol(),
    )
    .unwrap()
}

#[test]
fn the_boundaries_hold_a_million_millimetres_from_the_origin() {
    let t = binary_tol();
    for at in [[0.0; 3], [1e6; 3], [-1e6, 1e6, 0.0]] {
        let cylinder = unit_cylinder_at(at);
        let half = (BINARY * (2.0 - BINARY)).sqrt();
        let line = across_at(at, 1.0 - BINARY);
        let expected = [(-half, Transversal), (half, Transversal)];
        expect_points(&line, &cylinder, &solve(&line, &cylinder, t), t, &expected);
        for m in [1.0 - JUST_UNDER, 1.0, 1.0 + JUST_UNDER] {
            let line = across_at(at, m);
            let result = solve(&line, &cylinder, t);
            expect_points(&line, &cylinder, &result, t, &[(0.0, Tangent)]);
        }
        for m in [1.0 + BINARY, 1.0 + JUST_OVER] {
            assert!(
                solve(&across_at(at, m), &cylinder, t).is_empty(),
                "{at:?} {m}"
            );
        }
        let ruling = Line::new(
            point([at[0] + 1.0 + JUST_UNDER, at[1], at[2]]),
            vector([0.0, 0.0, 1.0]),
            range(-3.0, 3.0),
            tol(),
        )
        .unwrap();
        let result = solve(&ruling, &cylinder, t);
        assert_eq!(result, CurveSurfaceIntersection::lies_in(JUST_UNDER));
    }
}

#[test]
fn a_line_through_the_axis_of_a_cylinder_just_over_the_tolerance_wide_crosses_the_wall_twice() {
    let radius = 1.5 * tol().linear();
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let thin = cylinder(f, radius, ParameterRange::FULL_TURN, (-10.0, 10.0));
    let line = across(0.0);
    let result = solve(&line, &thin, tol());
    let expected = [(-radius, Transversal), (radius, Transversal)];
    expect_points(&line, &thin, &result, tol(), &expected);
}

#[test]
fn a_cylinder_of_a_million_millimetres_radius_merges_a_shallow_dip_into_one_touch() {
    let radius = 1048576.0;
    let t = Tolerance::new(1.0 / 131072.0, 1e-11).unwrap();
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let wide = cylinder(f, radius, ParameterRange::FULL_TURN, (-10.0, 10.0));
    let at = |reach: f64| {
        Line::new(
            point([radius - reach, 0.0, 0.0]),
            vector([0.0, 1.0, 0.0]),
            range(-20.0, 20.0),
            tol(),
        )
        .unwrap()
    };
    let linear = t.linear();
    let line = at(linear);
    let half = (linear * (2.0 * radius - linear)).sqrt();
    assert!((half - 4.0).abs() < 1e-9, "{half}");
    let expected = [(-half, Transversal), (half, Transversal)];
    expect_points(&line, &wide, &solve(&line, &wide, t), t, &expected);
    let under = linear - 1.0 / 134217728.0;
    let line = at(under);
    expect_points(&line, &wide, &solve(&line, &wide, t), t, &[(0.0, Tangent)]);
    let line = at(0.0);
    expect_points(&line, &wide, &solve(&line, &wide, t), t, &[(0.0, Tangent)]);
}

fn tilted_cylinder_wide() -> Cylinder {
    let f = frame([1.0, -2.0, 0.5], [0.3, 0.5, 0.8], [1.0, 0.0, 0.0]);
    cylinder(f, 3.0, ParameterRange::FULL_TURN, (-20.0, 20.0))
}

#[test]
fn a_line_at_almost_no_angle_to_a_tilted_axis_is_judged_by_how_far_it_drifts() {
    let cylinder = tilted_cylinder_wide();
    let axis = cylinder.frame().z_axis();
    let on = cylinder.evaluate(0.7, 0.0).unwrap();
    let away = on - cylinder.frame().origin();
    let outward = (away - axis * away.dot(axis)).normalized().unwrap();
    let length = 10.0;
    for (angle, drift) in [(0.0, 0.0), (1e-15, 1e-14), (1e-9, 1e-8)] {
        let direction = (axis * f64::cos(angle) + outward * f64::sin(angle))
            .normalized()
            .unwrap();
        let line = Line::new(on, direction, range(-length, length), tol()).unwrap();
        let result = solve(&line, &cylinder, tol());
        let CurveSurfaceIntersection::LiesIn { deviation, .. } = result else {
            panic!("a drift of {drift} is under the tolerance: {result:?}");
        };
        assert!((deviation - drift).abs() < 1e-12, "{angle}: {deviation}");
    }
}
