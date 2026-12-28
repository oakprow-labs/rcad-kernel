//! Splines that meet a cylinder about the z axis. The curve's distance from the
//! axis is chosen first; the boundaries use a power-of-two tolerance, so that a
//! gap of exactly the tolerance is exact.

use crate::curve_conic_cylinder::{cylinder_of, half_angle, offset_circle};
use crate::curve_roots::{
    BINARY, JUST_OVER, JUST_UNDER, below, binary_tol, domain, expect_points, point, solve, vector,
};
use crate::curve_spline_plane::graph_over;
use crate::fixtures::{cylinder, frame, plane, range, tol};
use crate::splines::Twin;
use geometry::{Circle, Cylinder, GeometryError, Line, ParameterRange, Surface};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use rcad_intersect::Contact::{self, Tangent, Transversal};
use rcad_intersect::{CurveSurfaceIntersection, IntersectError, intersect_curve_surface};
use std::f64::consts::{FRAC_PI_2, PI, SQRT_2, TAU};

const T: f64 = BINARY;

fn weighted(inner: &[f64], points: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    let flat = graph_over([0.0, 1.0], inner, &vec![0.0; points.len()], weights);
    let points = points.iter().map(|&p| point(p)).collect();
    NurbsCurve::new(flat.knots().clone(), points, weights.to_vec()).unwrap()
}

fn spline(inner: &[f64], points: &[[f64; 3]]) -> NurbsCurve {
    weighted(inner, points, &vec![1.0; points.len()])
}

/// Checks `curve` as it is and from its other end.
fn expect(curve: &NurbsCurve, on: &Cylinder, tolerance: Tolerance, at: &[(f64, Contact)]) {
    let ends = curve.domain().start() + curve.domain().end();
    let back: Vec<_> = at.iter().rev().map(|&(t, c)| (ends - t, c)).collect();
    for (curve, at) in [
        (curve.clone(), at.to_vec()),
        (curve.reversed().unwrap(), back),
    ] {
        let result = solve(&curve, on, tolerance);
        if at.is_empty() {
            assert!(result.is_empty(), "{result:?} for {curve:?}");
        } else {
            expect_points(&curve, on, &result, tolerance, &at);
        }
    }
}

fn deviation(curve: &NurbsCurve, on: &Cylinder) -> f64 {
    match solve(curve, on, binary_tol()) {
        CurveSurfaceIntersection::LiesIn { deviation, .. } => deviation,
        other => panic!("{other:?} for {curve:?}"),
    }
}

/// A cylinder that may be thinner than the tolerance.
fn thin(radius: f64) -> Cylinder {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let height = range(-10.0, 10.0);
    Cylinder::new(f, radius, ParameterRange::FULL_TURN, height, fine).unwrap()
}

#[test]
fn a_line_through_the_axis_crosses_the_wall_twice() {
    let ends = [[-2.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    let wall = cylinder_of(1.0);
    for g in [1.0, 3.0, 0.25] {
        let line = weighted(&[], &ends, &[1.0, g]);
        let roots = [1.0 / (1.0 + 3.0 * g), 3.0 / (3.0 + g)].map(|t| (t, Transversal));
        expect(&line, &wall, binary_tol(), &roots);
        let on_the_axis = 1.0 / (1.0 + g);
        for knot in [on_the_axis, 0.3] {
            let cut = line.insert_knot(knot, 1).unwrap();
            expect(&cut, &wall, binary_tol(), &roots);
        }
    }
}

/// The parabola `(x, x^2 + c)` for `x` from -1 to 1 has the squared distance
/// `x^4 + (1 + 2 c) x^2 + c^2` from the axis. `c` and the radius put four roots
/// where they were chosen.
#[test]
fn a_parabola_crosses_the_wall_at_four_chosen_points() {
    for (near, far) in [(0.25_f64, 0.5), (0.1, 0.9), (0.6, 0.61)] {
        let (sum, product) = (near * near + far * far, (near * far).powi(2));
        let c = -0.5 * (1.0 + sum);
        let wall = cylinder_of((c * c - product).sqrt());
        let points = [
            [-1.0, 1.0 + c, 0.0],
            [0.0, c - 1.0, 0.0],
            [1.0, 1.0 + c, 0.0],
        ];
        for g in [1.0, 2.0, 0.25] {
            let curve = weighted(&[], &points, &[1.0, g, g * g]);
            let at = [-far, -near, near, far].map(|x| {
                let u = 0.5 * (x + 1.0);
                (u / (u + g * (1.0 - u)), Transversal)
            });
            expect(&curve, &wall, tol(), &at);
        }
    }
}

/// `check_the_touch_boundaries` of the circles, for the same circles as splines:
/// `gap` is how far the circle reaches past the wall.
fn check_the_touch_boundaries(c: f64, rho: f64, at: [f64; 3], t: Tolerance) {
    let whole = offset_circle(c, rho, at, domain(0.0, TAU), t);
    let circle = Twin::circle(whole);
    let (near, far) = ((c - rho).abs(), c + rho);
    let over = t.linear() * (1.0 + 1.0 / 1024.0);
    let under = t.linear() * (1.0 - 1.0 / 1024.0);
    for (gap, points) in [
        (2.0 * t.linear(), 2),
        (over, 2),
        (t.linear(), 2),
        (under, 1),
        (0.0, 1),
        (-under, 1),
        (-t.linear(), 0),
        (-over, 0),
    ] {
        let dip = half_angle(near, near + gap, c, rho);
        let peak = half_angle(far - gap, far, c, rho);
        for (radius, touch, apart) in [
            (near + gap, PI, [PI - dip, PI + dip]),
            (far - gap, 0.0, [peak, TAU - peak]),
        ] {
            let on = |angle: f64, contact| (circle.parameter(angle), contact);
            let expected = match points {
                2 => apart.map(|angle| on(angle, Transversal)).to_vec(),
                1 => vec![on(touch, Tangent)],
                _ => vec![],
            };
            let f = frame(at, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let wall = cylinder(f, radius, ParameterRange::FULL_TURN, (-10.0, 10.0));
            let result = solve(&circle.spline, &wall, t);
            if expected.is_empty() {
                assert!(result.is_empty(), "{radius}, {gap}: {result:?}");
            } else {
                expect_points(&circle.spline, &wall, &result, t, &expected);
            }
        }
    }
}

#[test]
fn two_roots_of_a_circle_merge_into_one_touch_at_the_tolerance() {
    check_the_touch_boundaries(2.0, 3.0, [0.0; 3], binary_tol());
    check_the_touch_boundaries(5.0 * T, 9.0 * T, [0.0; 3], binary_tol());
}

#[test]
fn the_touch_boundaries_hold_a_million_millimetres_from_the_origin() {
    for at in [[1e6, 0.0, 0.0], [-1e6, 1e6, -1e6]] {
        check_the_touch_boundaries(2.0, 3.0, at, binary_tol());
    }
}

/// The nearest point of the circle is 1 mm from the axis, and the furthest
/// 2 km.
#[test]
fn the_touch_boundaries_hold_for_a_circle_of_a_million_millimetres_radius() {
    let t = Tolerance::new(1.0 / 131072.0, 1e-11).unwrap();
    for at in [[0.0; 3], [1e6, 0.0, 0.0]] {
        check_the_touch_boundaries(1048576.0, 1048577.0, at, t);
    }
}

#[test]
fn a_quarter_circle_about_the_axis_lies_in_the_wall_or_misses_it() {
    let quarter = |radius: f64| {
        let f = frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let arc = Circle::new(f, radius, range(0.0, FRAC_PI_2), tol()).unwrap();
        NurbsCurve::from_circle(&arc).unwrap()
    };
    let wall = cylinder_of(1.0);
    for by in [0.0, 0.9 * T, -0.9 * T, JUST_UNDER, -JUST_UNDER] {
        let found = deviation(&quarter(1.0 + by), &wall);
        assert!((found - by.abs()).abs() < 1e-15, "{found} for {by}");
    }
    for by in [T, -T, JUST_OVER, -JUST_OVER, 1.1 * T, -1.1 * T, 0.5] {
        expect(&quarter(1.0 + by), &wall, binary_tol(), &[]);
    }
}

/// The curve is in a plane through the axis, `out` from the wall:
/// `1.5 T t (1 - t)^2` is largest at 1/3, which no halving meets.
#[test]
fn the_deviation_is_the_largest_distance_on_either_side_of_the_wall() {
    let wall = cylinder_of(1.0);
    let largest = 0.5 * T * 4.0 / 9.0;
    for side in [1.0, -1.0] {
        let out = [0.0, 0.5 * T, 0.0, 0.0].map(|h| 1.0 + side * h);
        let points = [0, 1, 2, 3].map(|i| [out[i], 0.0, i as f64]);
        let found = deviation(&spline(&[], &points), &wall);
        assert!((found - largest).abs() < 1e-15, "{found} for {largest}");
    }
}

/// The line goes past the axis at the distance `m`, at 1/2, over 2 mm.
fn past_the_axis(m: f64) -> NurbsCurve {
    spline(&[], &[[-1.0, m, 0.0], [1.0, m, 0.0]])
}

/// Checks that a line `m` from the axis gives the error of the same `Line`: the
/// first of its points on the wall is `x` along it and too near the axis for
/// a parameter there.
fn expect_no_parameter(radius: f64, m: f64, x: f64) {
    let (from, along) = (point([-1.0, m, 0.0]), vector([1.0, 0.0, 0.0]));
    let line = Line::new(from, along, range(0.0, 2.0), tol()).unwrap();
    let exact = intersect_curve_surface(&line, &thin(radius), binary_tol());
    let point = point([x, m, 0.0]);
    let error = IntersectError::Geometry(GeometryError::AmbiguousNearest { point });
    assert_eq!(exact, Err(error), "{radius}, {m}");
    let found = intersect_curve_surface(&past_the_axis(m), &thin(radius), binary_tol());
    assert_eq!(found, exact, "{radius}, {m}");
}

#[test]
fn a_cylinder_thinner_than_the_tolerance_is_only_ever_touched() {
    let touch = [(0.5, Tangent)];
    for (radius, m, at) in [
        (0.25 * T, 1.125 * T, &touch[..]),
        (0.75 * T, 1.125 * T, &touch),
        (T, 1.125 * T, &touch),
        (0.75 * T, 0.75 * T + JUST_UNDER, &touch),
        (0.75 * T, 1.75 * T, &[]),
    ] {
        for curve in [
            past_the_axis(m),
            past_the_axis(m).insert_knot(0.5, 1).unwrap(),
            past_the_axis(m).insert_knot(0.3, 1).unwrap(),
        ] {
            expect(&curve, &thin(radius), binary_tol(), at);
        }
    }
    for radius in [0.25 * T, 0.75 * T, below(T), T] {
        expect_no_parameter(radius, 0.5 * T, 0.0);
    }
}

/// The wall is `radius` from the axis, so a line through the axis is that far
/// past it: two crossings from the tolerance on, and one touch under it.
#[test]
fn a_line_through_the_axis_crosses_a_wall_that_is_exactly_the_tolerance_away() {
    let slightly = T * (1.0 + 1.0 / 1048576.0);
    for radius in [slightly, JUST_OVER, 2.0 * T] {
        let at = [0.5 - 0.5 * radius, 0.5 + 0.5 * radius].map(|t| (t, Transversal));
        expect(&past_the_axis(0.0), &thin(radius), binary_tol(), &at);
        let further = spline(&[], &[[-1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
        let at = [(1.0 - radius) / 3.0, (1.0 + radius) / 3.0].map(|t| (t, Transversal));
        expect(&further, &thin(radius), binary_tol(), &at);
    }
    expect_no_parameter(T, 0.0, -T);
    expect_no_parameter(below(T), 0.0, 0.0);
    // The axis is at 9/16 of the line: halving it comes to other points of the
    // band first.
    let line = spline(&[], &[[-4.5 * T, 0.0, 0.0], [3.5 * T, 0.0, 0.0]]);
    let found = intersect_curve_surface(&line, &thin(T), binary_tol());
    let point = point([-T, 0.0, 0.0]);
    let error = IntersectError::Geometry(GeometryError::AmbiguousNearest { point });
    assert_eq!(found, Err(error));
}

/// With a wall 1.5 tolerances from the axis and a line half of one from it, the
/// line is exactly one past the wall.
#[test]
fn a_dip_in_a_thin_cylinder_is_judged_at_exactly_the_tolerance() {
    let half = 0.5 * SQRT_2 * T;
    let apart = [(0.5 - half, Transversal), (0.5 + half, Transversal)];
    expect(
        &past_the_axis(0.5 * T),
        &thin(1.5 * T),
        binary_tol(),
        &apart,
    );
    expect_no_parameter(1.5 * T, (0.5 * T).next_up(), 0.0);
}

/// No point of the wall is a tolerance from the axis.
#[test]
fn a_curve_through_the_axis_of_a_thin_cylinder_lies_in_it() {
    for (reach, radius) in [(1.0, 0.5), (1.25, 0.75), (0.5, 0.75)] {
        let line = spline(&[], &[[-reach * T, 0.0, 0.0], [reach * T, 0.0, 0.0]]);
        let largest = f64::max(radius, reach - radius) * T;
        assert_eq!(deviation(&line, &thin(radius * T)), largest);
    }
}

/// The parabola `(x, m + 1e-6 x^2)`, over 1e6 mm, goes past the axis at `m`.
#[test]
fn a_curve_a_million_times_the_size_of_the_cylinder_is_judged_as_any_other() {
    let (from, to, bend) = (-3e5, 7e5, 1e-6);
    let wall = cylinder_of(1.0);
    let linear = tol().linear();
    for (by, points) in [(1.5, 0), (0.5, 1), (-0.5, 1), (-1.5, 2)] {
        let m = 1.0 + by * linear;
        let height = |a: f64, b: f64| m + bend * a * b;
        let middle = 0.5 * (from + to);
        let curve = spline(
            &[],
            &[
                [from, height(from, from), 0.0],
                [middle, height(from, to), 0.0],
                [to, height(to, to), 0.0],
            ],
        );
        let half = ((1.0 - m * m) / (1.0 + 2.0 * m * bend)).max(0.0).sqrt() / (to - from);
        let at = match points {
            0 => vec![],
            1 => vec![(0.3, Tangent)],
            _ => vec![(0.3 - half, Transversal), (0.3 + half, Transversal)],
        };
        expect(&curve, &wall, tol(), &at);
        expect(&curve.insert_knot(0.3, 2).unwrap(), &wall, tol(), &at);
    }
}

#[test]
fn a_crossing_on_the_seam_of_the_cylinder_is_one_point_and_one_off_the_patch_is_none() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let across = spline(&[], &[[-2.0, 0.0, 0.0], [2.0, 0.0, 0.0]]);
    let both = [(0.25, Transversal), (0.75, Transversal)];
    expect(&across, &cylinder_of(1.0), binary_tol(), &both);
    let half = cylinder(f, 1.0, range(FRAC_PI_2, PI + 1.0), (-1.0, 1.0));
    expect(&across, &half, binary_tol(), &both[..1]);
    let above = cylinder(f, 1.0, ParameterRange::FULL_TURN, (1.0, 2.0));
    expect(&across, &above, binary_tol(), &[]);
}

/// A piece along the wall between two outside it, or between one outside and
/// one inside.
#[test]
fn a_piece_along_the_wall_is_one_point_of_the_way_the_curve_goes_on() {
    let wall = cylinder_of(1.0);
    let on = [[1.0, 0.0, 1.0], [1.0, 0.0, 2.0]];
    for (last, contact) in [(2.0, Tangent), (0.5, Transversal)] {
        let points = [[2.0, 0.0, 0.0], on[0], on[1], [last, 0.0, 3.0]];
        let result = solve(&spline(&[0.3, 0.6], &points), &wall, binary_tol());
        let points = result.points();
        assert_eq!(points.len(), 1, "{result:?}");
        assert_eq!(points[0].contact, contact);
        assert!((0.3..=0.6).contains(&points[0].parameter));
    }
}

/// The control point `i` of `t^power` at `degree`.
fn along(i: usize, power: usize, degree: usize) -> f64 {
    let choose = |n: usize| (0..power).fold(1.0, |all, j| all * (n as f64 - j as f64));
    choose(i) / choose(degree)
}

/// The curve of `degree` that leaves the wall of radius 1 at its start, where
/// its distance from the axis grows like the parameter to `power`.
fn leaving(power: i32, degree: usize) -> NurbsCurve {
    let along = |i: usize, k: usize| along(i, k, degree);
    let points = (0..=degree).map(|i| {
        let [t, square] = [1, 2].map(|k| along(i, k));
        match power {
            1 => [1.0 + t, 0.0, 0.0],
            2 => [1.0, t, 0.0],
            3 => [1.0 - 0.5 * square + 0.25 * along(i, 3), t, 0.0],
            _ => [1.0 - 0.5 * square, t, 0.0],
        }
    });
    spline(&[], &points.collect::<Vec<_>>())
}

#[test]
fn an_end_on_the_wall_crosses_it_if_the_curve_leaves_like_an_odd_power() {
    let wall = cylinder_of(1.0);
    for power in 1..=4 {
        let contact = [Tangent, Transversal][power as usize % 2];
        for degree in (power as usize).min(3)..=25 {
            let curve = leaving(power, degree);
            expect(&curve, &wall, binary_tol(), &[(0.0, contact)]);
        }
    }
}

#[test]
fn an_end_beside_the_wall_crosses_it_if_the_curve_is_past_it_or_goes_through() {
    let wall = cylinder_of(1.0);
    for (from, to, contact) in [
        (1.0, 2.0, Transversal),
        (1.0, 0.5, Transversal),
        (1.0 + 0.5 * T, 2.0, Tangent),
        (1.0 + 0.5 * T, 0.5, Transversal),
        (1.0 - 0.5 * T, 2.0, Transversal),
        (1.0 - 0.5 * T, 0.5, Tangent),
        (1.0 + JUST_UNDER, 2.0, Tangent),
        (1.0 - JUST_UNDER, 0.5, Tangent),
    ] {
        let line = spline(&[], &[[from, 0.0, 0.0], [to, 0.0, 0.0]]);
        expect(&line, &wall, binary_tol(), &[(0.0, contact)]);
    }
    for (from, to) in [(1.0 + T, 2.0), (1.0 - T, 0.5)] {
        let line = spline(&[], &[[from, 0.0, 0.0], [to, 0.0, 0.0]]);
        expect(&line, &wall, binary_tol(), &[]);
    }
}

/// A curve of `degree` that starts half a tolerance inside a wall of radius 10,
/// `up` mm up its axis, and goes 1 mm further up. The control point `i` is
/// `out(i)` further from the axis than the first.
fn from_inside(degree: usize, up: f64, out: impl Fn(usize) -> f64) -> NurbsCurve {
    let start = 10.0 - 0.5 * tol().linear();
    let points = (0..=degree).map(|i| [start + out(i), 0.0, up + along(i, 1, degree)]);
    spline(&[], &points.collect::<Vec<_>>())
}

/// Checks that `curve`, from `from_inside`, has one point, at the end where it
/// starts: with the wall, and with the plane that touches the wall there.
fn expect_at_the_start(curve: &NurbsCurve, contact: Contact, about: &str) {
    let axis = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let wall = cylinder(axis, 10.0, ParameterRange::FULL_TURN, (-2e6, 2e6));
    let beside = frame([10.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let beside = plane(beside, (-2e6, 2e6), (-1.0, 1.0));
    let surfaces: [(&dyn Surface, _); 2] = [(&wall, "wall"), (&beside, "plane")];
    let back = curve.reversed().unwrap();
    let ends = [(curve, 0.0), (&back, 1.0)];
    for ((on, name), (curve, end)) in surfaces.into_iter().flat_map(|s| ends.map(|e| (s, e))) {
        let result = solve(curve, on, tol());
        let [found] = result.points() else {
            panic!("{name}, {about}: {result:?}");
        };
        let found = (found.contact, found.parameter);
        assert_eq!(found, (contact, end), "{name}, {about}");
    }
}

/// The first control point moves by the length over the degree, which is as
/// far over its rounding as it is at degree 1, or nearly.
#[test]
fn a_line_written_at_any_degree_crosses_a_wall_it_starts_just_past() {
    for degree in 1..=25 {
        for up in [0.0, 1e2, 1e3, 1e4, 1e5, 1e6] {
            for by in [1.6, 2.0, 5.0, 10.0, 60.0, 600.0, 1e5] {
                let out = |i| by * tol().linear() * along(i, 1, degree);
                let line = from_inside(degree, up, out);
                let about = format!("degree {degree}, {up} up, {by} out");
                expect_at_the_start(&line, Transversal, &about);
            }
        }
    }
}

/// `t^8` moves the point after its first by nine times as much, which may be over
/// the rounding when that of the first is not.
#[test]
fn a_curve_level_just_past_a_wall_crosses_it_there_only_if_it_leaves_like_an_odd_power() {
    let check = |power: usize, degree: usize, by: f64| {
        let out = |i| by * tol().linear() * along(i, power, degree);
        let contact = [Tangent, Transversal][power % 2];
        let about = format!("t^{power} at degree {degree}, {by} out");
        expect_at_the_start(&from_inside(degree, 1e3, out), contact, &about);
    };
    for power in 2..=8 {
        for degree in power..=25 {
            check(power, degree, 500.0);
        }
    }
    for degree in 3..=25 {
        check(3, degree, 10.0);
    }
}

/// On a short first piece the slope can be less than the rounding when the bend is
/// not. The next piece shows both.
#[test]
fn a_slope_lost_in_the_rounding_of_a_short_first_piece_is_found_on_the_next() {
    for degree in [2, 3, 5, 8, 13] {
        let out = |i| 0.001 * along(i, 1, degree) + along(i, 2, degree);
        let whole = from_inside(degree, 1e6, out);
        for k in 0..80 {
            let knot = 0.5 * 1.3f64.powi(-k);
            let cut = whole.insert_knot(knot, degree).unwrap();
            let about = format!("degree {degree}, a knot at {knot}");
            expect_at_the_start(&cut, Transversal, &about);
        }
    }
}

/// The curve is the same however the knots cut it, 1000 mm from the origin of
/// the cylinder.
#[test]
fn knots_near_an_end_do_not_change_its_contact_with_the_wall() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let wall = cylinder(f, 1.0, ParameterRange::FULL_TURN, (-2e3, 2e3));
    for power in 1..=4 {
        let contact = [Tangent, Transversal][power as usize % 2];
        for degree in 3..=5 {
            let points = leaving(power, degree);
            let points = points.control_points().iter().map(|p| [p.x, p.y, 1e3]);
            let whole = spline(&[], &points.collect::<Vec<_>>());
            for k in 1..=12 {
                let knot = 10f64.powi(-k);
                let cut = whole.insert_knot(knot, 1).unwrap();
                let cut = cut.insert_knot(4.0 * knot, degree).unwrap();
                expect(&cut, &wall, binary_tol(), &[(0.0, contact)]);
            }
        }
    }
}

/// Its squared distance from the axis is `9 s^2 (2 - 4 s)` with `s = t (1 - t)`,
/// and grows up to `t = 1/2`.
#[test]
fn a_closed_curve_that_starts_and_ends_on_the_axis_crosses_the_wall_twice() {
    let points = [[0.0; 3], [1.0, 1.0, 0.0], [1.0, -1.0, 0.0], [0.0; 3]];
    let s = 3.0 / 16.0;
    let wall = cylinder_of(3.0 * s * (2.0_f64 - 4.0 * s).sqrt());
    let at = [(0.25, Transversal), (0.75, Transversal)];
    expect(&spline(&[], &points), &wall, tol(), &at);
}

/// The ends are the tolerance apart, less a little, along the wall and not
/// across it: the last quarter would be a sixth of that off it if one end were
/// moved to the other.
#[test]
fn an_arc_just_short_of_a_turn_lies_in_the_wall_as_far_as_its_points_do() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let short = range(0.0, TAU - 0.9 * T);
    let wall = cylinder_of(1.0);
    for by in [JUST_UNDER, -JUST_UNDER, 0.0] {
        let arc = Circle::new(f, 1.0 + by, short, tol()).unwrap();
        let found = deviation(&NurbsCurve::from_circle(&arc).unwrap(), &wall);
        assert!((found - by.abs()).abs() < 1e-14, "{found} for {by}");
    }
}

/// The two ends differ by rounding, which may put one of them in the band and
/// not the other.
#[test]
fn a_seam_at_exactly_the_tolerance_from_the_wall_gives_the_contacts_of_the_circle() {
    let mut only_one = 0;
    for i in 0..500 {
        let start = 0.0123 * f64::from(i) - 3.0;
        let turn = domain(start, start + TAU);
        let circle = Twin::circle(offset_circle(2.0, 3.0, [0.0; 3], turn, binary_tol()));
        let points = circle.spline.control_points();
        let ends = [points[0], points[points.len() - 1]].map(|p| p.x.hypot(p.y));
        for radius in ends.into_iter().flat_map(|d| [d - T, d + T]) {
            if radius < 1.0 + 2.0 * T || radius > 5.0 - 2.0 * T {
                continue;
            }
            let wall = cylinder_of(radius);
            let is_in = ends.map(|d| (d - radius).abs() < T);
            only_one += usize::from(is_in[0] != is_in[1]);
            let contacts = |result: CurveSurfaceIntersection| {
                let points = result.points().iter();
                points.map(|p| p.contact).collect::<Vec<_>>()
            };
            let exact = contacts(solve(&*circle.curve, &wall, binary_tol()));
            let found = contacts(solve(&circle.spline, &wall, binary_tol()));
            assert_eq!(found, exact, "from {start}, at {radius}");
        }
    }
    assert!(only_one > 0);
}

/// The solver squares distances.
#[test]
fn a_spline_whose_squared_distance_overflows_is_a_geometry_error() {
    let overflow = IntersectError::Geometry(GeometryError::Overflow);
    let limit = f64::MAX.sqrt();
    let line = |x: f64| spline(&[], &[[x, 0.0, 0.0], [x, 1.0, 0.0]]);
    let wall = cylinder_of(1.0);
    assert!(solve(&line(limit * (1.0 - 1e-15)), &wall, tol()).is_empty());
    for x in [limit * (1.0 + 1e-15), 1e200] {
        let result = intersect_curve_surface(&line(x), &wall, tol());
        assert_eq!(result.unwrap_err(), overflow);
    }
}

#[test]
fn weights_a_factor_of_2_to_the_500_apart_are_solved_with_a_cylinder_too() {
    let small = 2f64.powi(-500);
    let points = [[2.0, 0.0, 0.0], [0.5, 0.0, 0.0], [2.0, 0.0, 0.0]];
    for (small, fits) in [(small, true), (small.next_down(), false)] {
        let curve = weighted(&[], &points, &[1.0, small, 1.0]);
        let result = intersect_curve_surface(&curve, &cylinder_of(1.0), tol());
        assert_eq!(result.is_ok_and(|found| found.is_empty()), fits);
    }
}
