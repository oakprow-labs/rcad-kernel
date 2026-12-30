//! Two ellipses that are not one, on the plane `z = 0` and on a cylinder.
//! Where they meet is chosen first, or solved on paper: the equations of two
//! ellipses about one centre are linear in `x^2` and `y^2`, and two sections
//! of a cylinder are at one height where a cosine says.

use crate::curve_curve_support::{
    binary, can, cut, floor, only_overlaps, only_points, oval, solve,
};
use crate::curve_roots::{BINARY, JUST_OVER, JUST_UNDER};
use crate::fixtures::{frame, range, tol};
use geometry::{Circle, Curve, Ellipse, ParameterRange, Surface};
use numeric::Tolerance;
use rcad_intersect::Contact::{Tangent, Transversal};
use rcad_intersect::{Contact, IntersectError, intersect_curve_curve};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// An ellipse of `z = 0` about `(x, y)`, turned by `turn`, with radii `radii`
/// and the parameters of `domain`.
fn ellipse((x, y): (f64, f64), turn: f64, radii: (f64, f64), domain: (f64, f64)) -> Ellipse {
    let (sin, cos) = turn.sin_cos();
    let f = frame([x, y, 0.0], [0.0, 0.0, 1.0], [cos, sin, 0.0]);
    Ellipse::new(f, radii.0, radii.1, range(domain.0, domain.1), tol()).unwrap()
}

fn whole((x, y): (f64, f64), turn: f64, radii: (f64, f64)) -> Ellipse {
    ellipse((x, y), turn, radii, (0.0, TAU))
}

fn nothing(a: &dyn Curve, b: &dyn Curve, on: &dyn Surface, tolerance: Tolerance) {
    let result = solve(a, b, on, tolerance);
    assert!(result.is_empty(), "{result:?}");
}

/// The four crossings of the ellipse of radii `(a, b)` with that of `(c, d)`,
/// both about the origin along the axes, as parameters on each.
fn about_one_centre((a, b): (f64, f64), (c, d): (f64, f64)) -> [(f64, f64, Contact); 4] {
    let det = 1.0 / (a * a * d * d) - 1.0 / (b * b * c * c);
    let x = ((1.0 / (d * d) - 1.0 / (b * b)) / det).sqrt();
    let y = ((1.0 / (a * a) - 1.0 / (c * c)) / det).sqrt();
    [(x, y), (-x, y), (-x, -y), (x, -y)].map(|(x, y)| {
        let at = |a: f64, b: f64| (y / b).atan2(x / a);
        (at(a, b), at(c, d), Transversal)
    })
}

#[test]
fn two_ellipses_about_one_centre_cross_where_their_equations_agree() {
    let result = solve(
        &oval([1.0, 0.0, 0.0], 8.0, 4.0),
        &oval([1.0, 0.0, 0.0], 5.0, 6.0),
        &floor(),
        binary(),
    );
    only_points(&result, &about_one_centre((8.0, 4.0), (5.0, 6.0)));
    nothing(
        &oval([1.0, 0.0, 0.0], 8.0, 4.0),
        &oval([1.0, 0.0, 0.0], 6.0, 3.0),
        &floor(),
        binary(),
    );
}

/// The second touches the first at `(4, 0)` from inside it at one end, and
/// the other two places solve `35 x = 76`.
#[test]
fn two_ellipses_touch_at_one_place_and_cross_at_two() {
    let first = whole((0.0, 0.0), 0.0, (4.0, 2.0));
    let second = whole((3.0, 0.0), 0.0, (1.0, 3.0));
    let x: f64 = 76.0 / 35.0;
    let t = (x / 4.0).acos();
    let u = (x - 3.0).acos();
    let result = solve(&first, &second, &floor(), binary());
    only_points(
        &result,
        &[
            (0.0, 0.0, Tangent),
            (t, u, Transversal),
            (TAU - t, TAU - u, Transversal),
        ],
    );
}

#[test]
fn ellipses_end_to_end_touch_under_the_tolerance() {
    let first = whole((0.0, 0.0), 0.0, (4.0, 2.0));
    let at = |gap: f64| whole((8.0 + gap, 0.0), 0.0, (4.0, 2.0));
    for gap in [0.0, JUST_UNDER, -JUST_UNDER] {
        let result = solve(&first, &at(gap), &floor(), binary());
        only_points(&result, &[(0.0, PI, Tangent)]);
    }
    nothing(&first, &at(BINARY), &floor(), binary());
    nothing(&first, &at(JUST_OVER), &floor(), binary());
    for gap in [-JUST_OVER, -0.5] {
        let x: f64 = (8.0 + gap) / 2.0;
        let t = (x / 4.0).acos();
        let result = solve(&first, &at(gap), &floor(), binary());
        only_points(
            &result,
            &[(t, PI - t, Transversal), (TAU - t, PI + t, Transversal)],
        );
    }
}

/// The radii differ by `e`, so no place of either is further than `e` from
/// the other, and the vertices are that far: with `e` under the tolerance they
/// run together all round, though the radii and `e` allow up to 1.4 of it.
#[test]
fn ellipses_nearer_than_the_tolerance_all_round_run_together() {
    let first = oval([1.0, 0.0, 0.0], 8.0, 4.0);
    for e in [0.75 * BINARY, JUST_UNDER] {
        let second = oval([1.0, 0.0, 0.0], 8.0 + e, 4.0 - e);
        let result = solve(&first, &second, &floor(), binary());
        only_overlaps(&result, &[((0.0, TAU), (0.0, TAU), true)]);
    }
    let e = JUST_OVER;
    let second = oval([1.0, 0.0, 0.0], 8.0 + e, 4.0 - e);
    let result = solve(&first, &second, &floor(), binary());
    only_points(&result, &about_one_centre((8.0, 4.0), (8.0 + e, 4.0 - e)));
}

#[test]
fn ellipses_turned_by_a_small_angle_cross_on_the_bisectors() {
    let turn: f64 = 0.01;
    let first = whole((0.0, 0.0), 0.0, (4.0, 2.0));
    let second = whole((0.0, 0.0), turn, (4.0, 2.0));
    let on = |angle: f64| (4.0 * angle.sin()).atan2(2.0 * angle.cos());
    let expected: Vec<_> = (0..4)
        .map(|k| {
            let angle = turn / 2.0 + f64::from(k) * FRAC_PI_2;
            (on(angle), on(angle - turn), Transversal)
        })
        .collect();
    let result = solve(&first, &second, &floor(), binary());
    only_points(&result, &expected);
}

/// Very flat and at right angles: the four crossings are close together, and
/// stay four even closer than the tolerance, as each is on its own pass of the
/// one through the other.
#[test]
fn flat_ellipses_at_right_angles_cross_four_times_close_together() {
    for (size, at) in [(1.0, (0.0, 0.0)), (1000.0, (3.0e6, -2.0e6))] {
        for flat in [0.01, 0.4 * BINARY] {
            let first = whole(at, 0.0, (4.0 * size, flat));
            let second = whole(at, 0.0, (flat, 4.0 * size));
            let expected = about_one_centre((4.0 * size, flat), (flat, 4.0 * size));
            let result = solve(&first, &second, &floor(), binary());
            only_points(&result, &expected);
        }
    }
}

/// A short arc of one ellipse beside a larger one that is nearer than the
/// tolerance: it is a stretch if its ends are the tolerance apart or more.
/// The tolerance is taken from the arc, so that both sides of it are exact.
#[test]
fn an_overlap_as_long_as_the_tolerance_is_a_stretch() {
    let half = 1.0 / 4096.0;
    let arc = ellipse((0.0, 0.0), 0.0, (8.0, 4.0), (-half, half));
    let ends = [arc.evaluate(-half).unwrap(), arc.evaluate(half).unwrap()];
    // The largest tolerance that the ends are apart by or more, told as the
    // solver tells it and not by a rounded length.
    let apart = |t: f64| !ends[0].coincides_with(ends[1], Tolerance::new(t, 1e-11).unwrap());
    let mut length = (ends[1] - ends[0]).length();
    while !apart(length) {
        length = length.next_down();
    }
    while apart(length.next_up()) {
        length = length.next_up();
    }
    // The seam of the larger one is kept off the arc: it would cut the stretch.
    let wider = |tolerance: f64| {
        let e = 0.75 * tolerance;
        ellipse((0.0, 0.0), 0.0, (8.0 + e, 4.0 + e), (1.0, 1.0 + TAU))
    };
    for (tolerance, is_stretch) in [
        (length.next_down(), true),
        (length, true),
        (length.next_up(), false),
    ] {
        let within = Tolerance::new(tolerance, 1e-11).unwrap();
        let result = solve(&arc, &wider(tolerance), &floor(), within);
        let what = format!("{is_stretch} {result:?}");
        assert_eq!(result.overlaps().len(), usize::from(is_stretch), "{what}");
        assert_eq!(result.points().len(), usize::from(!is_stretch), "{what}");
        if let [stretch] = result.overlaps() {
            assert_eq!(stretch.range_first, arc.domain(), "{what}");
        }
    }
}

#[test]
fn arcs_of_two_ellipses_that_end_where_they_cross_meet_there_once() {
    let x: f64 = 3.0;
    let t = (x / 4.0).acos();
    let first = ellipse((0.0, 0.0), 0.0, (4.0, 2.0), (0.0, t));
    let second = ellipse((6.0, 0.0), 0.0, (4.0, 2.0), (PI - t, PI));
    let result = solve(&first, &second, &floor(), binary());
    only_points(&result, &[(t, PI - t, Transversal)]);
}

/// The seam moves and nothing else does.
#[test]
fn two_ellipses_meet_alike_wherever_their_seams_are() {
    let expected = about_one_centre((8.0, 4.0), (5.0, 6.0));
    for seam in [0.0, 1.0, expected[0].0, expected[1].0, PI, -2.0] {
        let first = ellipse((0.0, 0.0), 0.0, (8.0, 4.0), (seam, seam + TAU));
        let second = ellipse((0.0, 0.0), 0.0, (5.0, 6.0), (-seam, TAU - seam));
        let result = solve(&first, &second, &floor(), binary());
        assert_eq!(result.points().len(), 4, "{seam} {result:?}");
        for (a, b, contact) in expected {
            let found = result.points().iter().any(|p| {
                let same = |x: f64, y: f64| ((x - y + PI).rem_euclid(TAU) - PI).abs() < 1e-9;
                same(p.parameter_first, a) && same(p.parameter_second, b) && p.contact == contact
            });
            assert!(found, "{seam} {result:?}");
        }
    }
}

/// The second is turned and moved so that they cross three times about angle 0,
/// within the tolerance of each other all the way between, and once at angle pi.
/// The one point of the three is the middle one, wherever the seams are.
#[test]
fn of_three_crossings_in_one_part_the_middle_one_is_the_point() {
    let apart = 3.0 * BINARY;
    let first = |seam: f64| ellipse((0.0, 0.0), 0.0, (8.0, 7.0), (seam, seam + TAU));
    let second = |seam: f64| {
        let centre = (0.0, -apart * 0.6_f64.cos());
        ellipse(centre, apart / 2.0, (8.0, 7.0), (seam, seam + TAU))
    };
    for seam in [0.0, 0.1, -0.1, 0.25, -0.25, 1.0, 2.0, PI, -2.0] {
        let result = solve(&first(seam), &second(0.7 * seam), &floor(), binary());
        assert_eq!(result.points().len(), 2, "{seam} {result:?}");
        for angle in [0.0, PI] {
            let found = result.points().iter().any(|p| {
                let off = (p.parameter_first - angle + PI).rem_euclid(TAU) - PI;
                off.abs() < 0.05 && p.contact == Transversal
            });
            assert!(found, "{angle} {seam} {result:?}");
        }
    }
}

/// To first order in their differences, the second is further out than the first
/// by `k sin(t) (1 - cos(t - beside)) - dip`: the two cross just past angle 0,
/// and at `beside` the first gets past the second by `dip` only and comes back.
/// Both are in one part. The crossing is solved for with the second's equation.
#[test]
fn a_slight_graze_beside_a_crossing_does_not_move_the_point() {
    let within = Tolerance::new(1e-7, 1e-11).unwrap();
    let (k, beside) = (20.0 * within.linear(), 0.5_f64);
    let dip = within.linear() / 2000.0;
    let turn = beside / 2.0 - FRAC_PI_2 / 2.0;
    let first = whole((0.0, 0.0), turn, (8.0 - k / 4.0, 8.0 + k / 4.0));
    let out = 8.0 - k * beside.sin() / 2.0 - dip;
    let second = whole((0.0, k), turn, (out + k / 4.0, out - k / 4.0));
    // How far the point of the first at angle `t` is outside the second.
    let outside = |t: f64| {
        let p = first.evaluate(t - turn).unwrap() - second.frame().origin();
        let (a, b) = (second.x_radius(), second.y_radius());
        let (x, y) = (
            p.dot(second.frame().x_axis()),
            p.dot(second.frame().y_axis()),
        );
        -((x / a).hypot(y / b) - 1.0) * (x * x + y * y).sqrt()
    };
    let least = (-200..=200)
        .map(|i| outside(beside + f64::from(i) * 1e-4))
        .fold(f64::INFINITY, f64::min);
    assert!(
        least < 0.0 && least > -within.linear() / 1024.0,
        "{least:e} {dip:e}"
    );
    let (mut low, mut high) = (-0.1, 0.1);
    assert!(outside(low) < 0.0 && outside(high) > 0.0);
    for _ in 0..100 {
        let middle = 0.5 * (low + high);
        if outside(middle) < 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    let result = solve(&first, &second, &floor(), within);
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 2, "{result:?}");
    for (angle, near) in [(low, 1e-3), (PI, 0.05)] {
        let found = result.points().iter().any(|p| {
            let off = (p.parameter_first + turn - angle + PI).rem_euclid(TAU) - PI;
            off.abs() < near && p.contact == Transversal
        });
        assert!(found, "{angle} {result:?}");
    }
}

/// Sections a shift apart along the axis touch where they are steep: the
/// nearest places are about the shift over `sqrt(1 + 10^2)` apart.
#[test]
fn steep_sections_touch_under_the_tolerance() {
    let reach = 101.0_f64.sqrt() * BINARY;
    let first = cut(4.0, 10.0);
    let result = solve(&first, &cut(4.0 + 0.999 * reach, 10.0), &can(), binary());
    assert_eq!(result.points().len(), 2, "{result:?}");
    nothing(&first, &cut(4.0 + 1.001 * reach, 10.0), &can(), binary());
}

#[test]
fn arcs_that_end_where_two_ellipses_touch_meet_under_the_tolerance() {
    let first = ellipse((0.0, 0.0), 0.0, (4.0, 2.0), (-1.0, 0.0));
    let at = |gap: f64| ellipse((8.0 + gap, 0.0), 0.0, (4.0, 2.0), (PI, PI + 1.0));
    for gap in [0.0, JUST_UNDER] {
        let result = solve(&first, &at(gap), &floor(), binary());
        only_points(&result, &[(0.0, PI, Tangent)]);
    }
    nothing(&first, &at(BINARY), &floor(), binary());
    nothing(&first, &at(JUST_OVER), &floor(), binary());
}

/// Ellipses of 40 m that run 15 times the tolerance apart, which is 1.5e-4 mm.
#[test]
fn what_takes_too_long_to_settle_is_refused() {
    let tolerance = Tolerance::new(1e-5, 1e-11).unwrap();
    let first = whole((0.0, 0.0), 0.0, (4e4, 2e4));
    let second = whole((0.0, 0.0), 0.0, (4e4 + 1.5e-4, 2e4 - 1.5e-4));
    let result = intersect_curve_curve(&first, &second, &floor(), tolerance);
    assert!(
        matches!(result, Err(IntersectError::BudgetExceeded { .. })),
        "{result:?}"
    );
}

/// Apart by `rise` along the axis and `tilt` more towards angle 0, at slope
/// 10: the second stays within the tolerance of the first's plane all round,
/// and they are at one height where `rise + 8 tilt cos t = 0`.
#[test]
fn steep_sections_cross_where_their_heights_agree() {
    let (rise, tilt) = (BINARY, 3.0 * BINARY / 8.0);
    let result = solve(
        &cut(4.0, 10.0),
        &cut(4.0 + rise, 10.0 + tilt),
        &can(),
        binary(),
    );
    let t = (-1.0_f64 / 3.0).acos();
    only_points(
        &result,
        &[(t, t, Transversal), (TAU - t, TAU - t, Transversal)],
    );
}

/// Moved along the axis by 2 of the tolerance, at slope 10, or by 1.05 of it
/// at slope 0.5: the planes are nearer than it, and the curves only where they
/// are steep.
#[test]
fn sections_moved_along_the_axis_touch_where_they_are_steep() {
    for (slope, rise) in [(10.0, 2.0 * BINARY), (0.5, 1.05 * BINARY)] {
        let first = cut(4.0, slope);
        let result = solve(&first, &cut(4.0 + rise, slope), &can(), binary());
        assert!(result.overlaps().is_empty(), "{result:?}");
        assert_eq!(result.points().len(), 2, "{slope} {result:?}");
        for (p, angle) in result.points().iter().zip([FRAC_PI_2, 3.0 * FRAC_PI_2]) {
            assert!((p.parameter_first - angle).abs() < 0.01, "{result:?}");
            assert_eq!(p.contact, Tangent, "{result:?}");
        }
    }
}

/// The cylinder of radius 1e4 about the z axis.
fn tank() -> geometry::Cylinder {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let along = range(-50.0, 50.0);
    geometry::Cylinder::new(f, 1e4, ParameterRange::FULL_TURN, along, tol()).unwrap()
}

fn milli() -> Tolerance {
    Tolerance::new(1e-3, 1e-11).unwrap()
}

/// A circle of the plane that touches the tank at angle 0, about `(y, 0)` of
/// it: the parameter goes from the direction of growing angle towards the axis
/// of the tank.
fn loop_at(y: f64, radius: f64) -> Circle {
    let f = frame([1e4, y, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    Circle::new(f, radius, ParameterRange::FULL_TURN, milli()).unwrap()
}

/// Loops of radius 2 are within the tolerance of the tank, and do not go
/// round it.
#[test]
fn loops_on_a_cylinder_meet_as_circles_of_its_tangent_plane_do() {
    let at = |apart: f64| loop_at(apart / 2.0, 2.0);
    let first = |apart: f64| loop_at(-apart / 2.0, 2.0);
    let t = 0.75_f64.acos();
    let result = solve(&first(3.0), &at(3.0), &tank(), milli());
    only_points(
        &result,
        &[(t, PI - t, Transversal), (TAU - t, PI + t, Transversal)],
    );
    let result = solve(&first(4.0), &at(4.0), &tank(), milli());
    only_points(&result, &[(0.0, PI, Tangent)]);
    nothing(&first(4.0 + 2e-3), &at(4.0 + 2e-3), &tank(), milli());
    nothing(&loop_at(0.0, 2.0), &loop_at(0.0, 1.0), &tank(), milli());
}

/// The level circle of the tank is at the height of the loop's centre, and
/// crosses it where the loop is 2 along the tank to either side.
#[test]
fn a_loop_on_a_cylinder_crosses_the_ring_through_its_centre() {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ring = Circle::new(f, 1e4, ParameterRange::FULL_TURN, milli()).unwrap();
    let angle = (2.0_f64 / 1e4).atan();
    let result = solve(&loop_at(0.0, 2.0), &ring, &tank(), milli());
    only_points(
        &result,
        &[(0.0, angle, Transversal), (PI, TAU - angle, Transversal)],
    );
}

#[test]
fn a_kind_of_curve_that_is_not_solved_is_still_refused_beside_an_ellipse() {
    let other =
        crate::fixtures::UnevaluableCurve(std::sync::Arc::new(oval([1.0, 0.0, 0.0], 8.0, 4.0)));
    let error = intersect_curve_curve(&other, &oval([0.0, 1.0, 0.0], 8.0, 4.0), &floor(), tol());
    assert_eq!(error.unwrap_err(), IntersectError::UnsupportedCurve);
}
