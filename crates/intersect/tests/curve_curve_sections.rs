//! Sections of a cylinder that are nearly one another, and curves that lie on
//! it without going round its axis.
//!
//! Two sections differ in height by a chosen function of the angle, and their
//! distance there is that height difference over the slope of the section, so
//! the places asked for are worked out from the heights alone.

use crate::curve_curve_support::{
    binary, can, circle, cut, floor, only_points as at_parameters, segment, solve,
};
use crate::curve_roots::BINARY;
use crate::fixtures::{frame, range, tol};
use geometry::{Circle, Curve, Cylinder, Ellipse, ParameterRange};
use numeric::Tolerance;
use rcad_intersect::Contact::{self, Tangent, Transversal};
use rcad_intersect::{CurveCurveIntersection, CurveCurvePoint};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const SEAMS: [f64; 4] = [0.0, 1.0, PI, -2.0];

/// The cylinder of `radius` about the z axis.
fn drum(radius: f64) -> Cylinder {
    let f = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    Cylinder::new(
        f,
        radius,
        ParameterRange::FULL_TURN,
        range(-50.0, 50.0),
        tol(),
    )
    .unwrap()
}

/// The points of that cylinder at height `height + slope * x`, with the seam at
/// the angle `seam`. The parameter is the angle about the axis.
fn section(radius: f64, height: f64, slope: f64, seam: f64) -> Ellipse {
    section_about(radius, [0.0, 0.0, height], slope, seam)
}

/// As `section`, about `centre`, which may be off the axis.
fn section_about(radius: f64, centre: [f64; 3], slope: f64, seam: f64) -> Ellipse {
    let f = frame(centre, [-slope, 0.0, 1.0], [1.0, 0.0, slope]);
    let long = radius * slope.hypot(1.0);
    Ellipse::new(f, long, radius, range(seam, seam + TAU), tol()).unwrap()
}

/// Points only, one at each angle about the axis in `angles`, to within
/// `within` on each curve.
fn at_angles(result: &CurveCurveIntersection, angles: &[f64], contact: Contact, within: f64) {
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), angles.len(), "{result:?}");
    let near = |a: f64, b: f64| {
        let d = (a - b).rem_euclid(TAU);
        d.min(TAU - d) < within
    };
    for &angle in angles {
        let found = result.points().iter().any(|p| {
            near(p.parameter_first, angle)
                && near(p.parameter_second, angle)
                && p.contact == contact
        });
        assert!(found, "{result:?} lacks {angle}");
    }
}

/// The heights differ by `a - b cos` of the angle, times the tolerance: the
/// curves cross where it is zero, and are more than the tolerance apart at both
/// places where they are level, at angles 0 and pi.
#[test]
fn near_equal_sections_that_part_between_their_crossings_cross_twice() {
    let t = tol().linear();
    for (radius, slope, a, b) in [
        (100.0, 10.0, 1.0, 9.7),
        (100.0, 1.0, 0.35, 1.65),
        (8.0, 1.0, 0.35, 1.65),
        (8.0, 2.0, 0.5, 2.1),
        (8.0, 3.0, 0.7, 2.7),
        (8.0, 10.0, 1.0, 9.7),
    ] {
        let crossing = f64::acos(a / b);
        for seam in SEAMS {
            let first = section(radius, 0.0, slope, seam);
            let second = section(radius, a * t, slope - b * t / radius, seam);
            let result = solve(&first, &second, &drum(radius), tol());
            at_angles(&result, &[crossing, -crossing], Transversal, 1e-6);
        }
    }
}

/// The heights differ by `8 - 4 cos` of the angle, times the tolerance, and so
/// never agree. At slope 10 the curves are still under the tolerance apart
/// where they are steep, and over it where they are level.
#[test]
fn sections_that_come_near_only_where_they_are_steep_touch_there() {
    let apart = |angle: f64| (8.0 - 4.0 * angle.cos()) / (10.0 * angle.sin()).hypot(1.0);
    let (mut low, mut high) = (0.2, FRAC_PI_2);
    for _ in 0..100 {
        let third = (high - low) / 3.0;
        if apart(low + third) < apart(high - third) {
            high -= third;
        } else {
            low += third;
        }
    }
    assert!(apart(low) < 0.75 && apart(0.0) > 3.0 && apart(PI) > 3.0);
    for seam in SEAMS {
        let first = section(8.0, 0.0, 10.0, seam);
        let second = section(8.0, 8.0 * BINARY, 10.0 - 4.0 * BINARY / 8.0, seam);
        let result = solve(&first, &second, &can(), binary());
        at_angles(&result, &[low, -low], Tangent, 1e-2);
    }
}

/// As above, with the sideways offsets putting the curves no more than 1.0045
/// of the tolerance apart, at an angle away from where the heights turn. A
/// section about `c` is at height `h + slope (x - c_x)`, and at an angle whose
/// unit vector is `u` its radius is `8 + c.u`: the angles here and below are
/// those at which the two heights are then one.
#[test]
fn sections_off_the_axis_that_part_barely_over_the_tolerance_keep_two_points() {
    let (sin, cos) = 1.01915_f64.sin_cos();
    let off = 0.45 * BINARY;
    let first = section_about(8.0, [off * cos, off * sin, 0.0], 0.5, 0.0);
    let second = section_about(
        8.0,
        [-off * cos, -off * sin, 0.15585 * BINARY],
        0.5 - 0.78949 * BINARY / 8.0,
        0.0,
    );
    let result = solve(&first, &second, &can(), binary());
    assert_eq!(result.points().len(), 2, "{result:?}");
    for (p, angle) in result.points().iter().zip([1.2462, 5.3784]) {
        assert!((p.parameter_first - angle).abs() < 0.01, "{result:?}");
    }
}

/// The sideways offsets move the angle where the curves are furthest apart, to
/// 1.027 of the tolerance, away from where the heights turn: it is found only
/// by closing in on it.
#[test]
fn sections_off_the_axis_that_part_between_the_turns_keep_two_points() {
    let (sin, cos) = (-1.38_f64).sin_cos();
    let off = 0.23 * BINARY;
    let first = section_about(8.0, [off * cos, off * sin, 0.0], 1.4, 0.0);
    // Above the first by `(0.72 - 1.66 cos(angle + 0.11)) * BINARY`.
    let (gx, gy) = (
        1.4 - 1.66 * BINARY * 0.11_f64.cos() / 8.0,
        1.66 * BINARY * 0.11_f64.sin() / 8.0,
    );
    let slope = gx.hypot(gy);
    let f = frame(
        [-off * cos, -off * sin, 0.72 * BINARY],
        [-gx, -gy, 1.0],
        [gx, gy, slope * slope],
    );
    let long = 8.0 * slope.hypot(1.0);
    let second = Ellipse::new(f, long, 8.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let result = solve(&first, &second, &can(), binary());
    at_angles(&result, &[0.7437, 5.0083], Transversal, 1e-2);
}

/// Two sections about centres 0.45 of the tolerance off the axis to opposite
/// sides. Their heights leave them under the tolerance apart between the two
/// crossings on one way round, and the sideways offset puts them over it at an
/// angle away from where the heights differ most.
#[test]
fn sections_off_the_axis_part_where_the_offsets_put_them() {
    let (sin, cos) = 1.208_f64.sin_cos();
    let off = 0.45 * BINARY;
    let first = section_about(8.0, [off * cos, off * sin, 0.0], 1.0, 0.0);
    let second = section_about(
        8.0,
        [-off * cos, -off * sin, 0.1499 * BINARY],
        1.0 - 0.9746 * BINARY / 8.0,
        0.0,
    );
    let result = solve(&first, &second, &can(), binary());
    assert_eq!(result.points().len(), 2, "{result:?}");
    for (p, angle) in result.points().iter().zip([1.3170, 5.5378]) {
        assert!((p.parameter_first - angle).abs() < 0.01, "{result:?}");
        assert_eq!(p.contact, Transversal, "{result:?}");
    }
}

/// The heights differ by `6.1 - 5 cos` of the angle, times the tolerance. At
/// slope 10 the curves are under the tolerance apart on either side of angle 0,
/// and 1.1 of it apart there, on a part under a tenth of a radian wide.
#[test]
fn a_narrow_parting_where_two_sections_are_level_keeps_two_points() {
    for seam in SEAMS {
        let first = section(8.0, 0.0, 10.0, seam);
        let second = section(8.0, 6.1 * BINARY, 10.0 - 5.0 * BINARY / 8.0, seam);
        let result = solve(&first, &second, &can(), binary());
        at_angles(&result, &[0.596, -0.596], Tangent, 1e-2);
    }
}

/// The same at slope 100, where the part over the tolerance is a hundredth of a
/// radian wide, and samples of a turn pass it by.
#[test]
fn a_parting_narrower_than_the_samples_of_a_turn_keeps_two_points() {
    for seam in SEAMS {
        let first = section(8.0, 0.0, 100.0, seam);
        let second = section(8.0, 51.1 * BINARY, 100.0 - 50.0 * BINARY / 8.0, seam);
        let result = solve(&first, &second, &can(), binary());
        assert!(result.overlaps().is_empty(), "{result:?}");
        assert_eq!(result.points().len(), 2, "{result:?}");
        assert!(
            result.points().iter().all(|p| p.contact == Tangent),
            "{result:?}"
        );
    }
}

/// Heights that differ by `large + 1.1 - large cos` of the angle, times the
/// tolerance, leave steep curves 1.1 of it apart at angle 0 and nearest at about
/// `sqrt(2.2 / large)` to either side of it: two places closer together than a
/// sample step.
#[test]
fn two_nearest_places_closer_than_the_samples_are_both_found() {
    for (slope, large, aside, within) in [
        (1990.0, 1000.0, 0.047, 1e-2),
        (250.0, 12000.0, 0.0123, 1e-3),
        (300.0, 8000.0, 0.0159, 1e-3),
    ] {
        for seam in [0.04, 1.0] {
            let first = section(8.0, 0.0, slope, seam);
            let less = slope - large * BINARY / 8.0;
            let second = section(8.0, (large + 1.1) * BINARY, less, seam);
            let result = solve(&first, &second, &can(), binary());
            at_angles(&result, &[aside, -aside], Tangent, within);
        }
    }
}

/// The second section is not quite round, nor about the axis: the two together
/// put it up to 0.9 of the tolerance off the cylinder. Two parts of one steep
/// side, from 7 to 43.5 degrees and from 90 to 134.75, are under the tolerance
/// from the first, found a quarter of a degree at a time.
#[test]
fn a_section_that_is_not_round_comes_near_a_round_one_twice_on_a_steep_side() {
    let wide = 300_f64.hypot(1.0);
    let (x, y) = (300.0, -0.15 * wide * BINARY / 8.0);
    let slope = f64::hypot(x, y);
    let aside = -0.3 * BINARY;
    let centre = [aside, 0.0, 0.95 * wide * BINARY + x * aside];
    let f = frame(centre, [-x, -y, 1.0], [x, y, slope * slope]);
    let (long, short) = (8.0 - 0.6 * BINARY, 8.0 + 0.6 * BINARY);
    let whole = ParameterRange::FULL_TURN;
    let oval = Ellipse::new(f, long * slope.hypot(1.0), short, whole, tol()).unwrap();
    for seam in SEAMS {
        let result = solve(&section(8.0, 0.0, x, seam), &oval, &can(), binary());
        assert!(result.overlaps().is_empty(), "{result:?}");
        assert_eq!(result.points().len(), 2, "{result:?}");
        for (from, to) in [(7.0, 43.5), (90.0, 134.75)] {
            let inside = |p: &CurveCurvePoint| {
                let angle = p.point.y.atan2(p.point.x).to_degrees();
                (from..to).contains(&angle) && p.contact == Tangent
            };
            assert!(result.points().iter().any(inside), "{from} {result:?}");
        }
    }
}

/// Sections about centres off the axis to opposite sides, along x. Their
/// heights differ by `0.8 - 0.3 cos` of the angle, times the tolerance, so
/// they never cross, and by their sideways offsets too they are over the
/// tolerance apart at angle 0 and near only well to either side of it.
#[test]
fn sections_off_the_axis_come_near_away_from_where_their_heights_do() {
    let off = 0.475 * BINARY;
    let first = section_about(8.0, [off, 0.0, 0.0], 0.1, 0.0);
    let second = section_about(
        8.0,
        [-off, 0.0, 0.8 * BINARY],
        0.1 - 0.3 * BINARY / 8.0,
        0.0,
    );
    let result = solve(&first, &second, &can(), binary());
    at_angles(&result, &[1.2545, 5.0287], Tangent, 1e-2);
}

/// A circle or an ellipse in a plane beside the cylinder of `radius` at angle
/// 0, about the point at height `height`, turned by `tilt` out of that plane.
fn flat(
    radius: f64,
    (y, height): (f64, f64),
    (long, short): (f64, f64),
    tilt: f64,
    tolerance: Tolerance,
) -> Box<dyn Curve> {
    let f = frame([radius, y, height], [1.0, 0.0, tilt], [0.0, 1.0, 0.0]);
    let whole = ParameterRange::FULL_TURN;
    if long == short {
        Box::new(Circle::new(f, long, whole, tolerance).unwrap())
    } else {
        Box::new(Ellipse::new(f, long, short, whole, tolerance).unwrap())
    }
}

/// Crossings only, at these parameters of the two curves, in both orders. Each
/// parameter is held to its own bound, as an angle of a large curve is small.
fn cross_at(
    (a, b): (&dyn Curve, &dyn Curve),
    on: &Cylinder,
    tolerance: Tolerance,
    expected: &[(f64, f64)],
    (within_a, within_b): (f64, f64),
) {
    let result = solve(a, b, on, tolerance);
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), expected.len(), "{result:?}");
    let near = |a: f64, b: f64, within: f64| ((a - b + PI).rem_euclid(TAU) - PI).abs() < within;
    for &(t, u) in expected {
        let found = result.points().iter().any(|p| {
            near(p.parameter_first, t, within_a)
                && near(p.parameter_second, u, within_b)
                && p.contact == Transversal
        });
        assert!(found, "{result:?} lacks {t} {u}");
    }
}

/// Where the loop of `flat` about `(y, 0)` passes through the height of the
/// section of `radius` whose heights are `rise + slope * radius * (cos - 1)`:
/// the parameter of the loop and the angle about the axis, beside `from`.
fn through_section(
    radius: f64,
    y: f64,
    (long, short): (f64, f64),
    tilt: f64,
    (rise, slope): (f64, f64),
    from: f64,
) -> (f64, f64) {
    let lean = tilt.hypot(1.0);
    let angle = |s: f64| (y + long * s.cos()).atan2(radius - short * s.sin() * tilt / lean);
    let above = |s: f64| {
        let half = (0.5 * angle(s)).sin();
        short * s.sin() / lean - rise + 2.0 * slope * radius * half * half
    };
    let (mut low, mut high) = (from - 0.5, from + 0.5);
    let below = above(low) < 0.0;
    assert_ne!(below, above(high) < 0.0);
    for _ in 0..100 {
        let middle = 0.5 * (low + high);
        if (above(middle) < 0.0) == below {
            low = middle;
        } else {
            high = middle;
        }
    }
    (low, angle(low))
}

/// A small loop beside a large cylinder lies on it within the tolerance, at
/// any turn about its own normal. It does not go round the axis. The loops here
/// are all of one plane through `(radius, 0, 0)`, so two of them meet where
/// their equations in it agree. A loop crosses the level circle at its two
/// points of height 0, and a section where its height is that of the section.
#[test]
fn loops_that_do_not_go_round_the_axis_meet_where_their_equations_agree() {
    for (radius, tolerance, size) in [(8.0, binary(), 0.1), (1e4, tol(), 0.0447)] {
        let on = drum(radius);
        let z = 0.0;
        let through_centre = section(radius, z - 0.3 * radius, 0.3, 0.0);
        let level = circle([0.0, 0.0, z], [1.0, 0.0, 0.0], radius, (0.0, TAU));
        let within = (1e-6, 1e-6 * size / radius);
        for tilt in [0.0, 1e-4 * size, -1e-4 * size] {
            let round = flat(radius, (0.0, z), (size, size), tilt, tolerance);
            let oval = flat(radius, (0.0, z), (size, size / 2.0), tilt, tolerance);
            let small = flat(
                radius,
                (0.5 * size, z),
                (0.6 * size, 0.6 * size),
                tilt,
                tolerance,
            );
            let across = flat(radius, (0.3 * size, z), (0.5 * size, size), tilt, tolerance);
            for (loop_, short) in [(&round, size), (&oval, size / 2.0)] {
                let sloped = [0.0, PI]
                    .map(|s| through_section(radius, 0.0, (size, short), tilt, (0.0, 0.3), s));
                let pair: (&dyn Curve, &dyn Curve) = (&**loop_, &through_centre);
                // The loop is off the cylinder, so the point of it nearest one
                // of the section is not quite the one square to the surface
                // from it: by under 1e-7 mm here, 2e-6 of the loop's parameter.
                cross_at(pair, &on, tolerance, &sloped, (1e-5, within.1));
                let aside = (size / radius).atan();
                let pair: (&dyn Curve, &dyn Curve) = (&**loop_, &level);
                cross_at(pair, &on, tolerance, &[(0.0, aside), (PI, -aside)], within);
            }

            // In units of `size`, along the plane and up it.
            let (other, apart) = (0.6_f64, 0.5_f64);
            let x = (1.0 - other * other + apart * apart) / (2.0 * apart);
            let y = (1.0 - x * x).sqrt();
            let expected = [y, -y].map(|y| (y.atan2(x), y.atan2(x - apart)));
            let loose = (1e-6, 1e-6);
            cross_at((&*round, &*small), &on, tolerance, &expected, loose);

            // `x^2 + 4 y^2 = 1` and `4 (x - 0.3)^2 + y^2 = 1`.
            let (a, b, c) = (15.0_f64, -9.6_f64, -1.56_f64);
            let spread = (b * b - 4.0 * a * c).sqrt();
            let expected: Vec<_> = [-spread, spread]
                .into_iter()
                .flat_map(|root| {
                    let x = (-b + root) / (2.0 * a);
                    let y = 0.5 * (1.0 - x * x).sqrt();
                    [y, -y].map(|y| ((2.0 * y).atan2(x), y.atan2((x - 0.3) / 0.5)))
                })
                .collect();
            cross_at((&*oval, &*across), &on, tolerance, &expected, loose);
        }
    }
}

/// Two loops that lean opposite ways, and so lie in two planes, cross twice.
#[test]
fn loops_that_lean_apart_cross_twice() {
    let radius = 1e4;
    let on = drum(radius);
    let coarse = Tolerance::new(1e-3, 1e-11).unwrap();
    let aside = 3.0_f64.sqrt();
    for tilt in [3e-4, -3e-4] {
        let left = flat(radius, (-aside, 0.0), (2.0, 2.0), tilt, coarse);
        let right = flat(radius, (aside, 0.0), (2.0, 2.0), -tilt, coarse);
        let expected = [(PI / 6.0, 5.0 * PI / 6.0), (-PI / 6.0, -5.0 * PI / 6.0)];
        cross_at((&*left, &*right), &on, coarse, &expected, (1e-6, 1e-6));
    }
}

/// The loop reaches two tolerances above and below its centre, and the circle
/// is half way up from the centre, so they cross where the sine of the loop's
/// parameter is a half. At the top of the loop they part by exactly the
/// tolerance, which counts as apart.
#[test]
fn a_flat_loop_beside_a_level_circle_crosses_it_twice() {
    let (radius, long, short, height) = (1e4, 2.0, 0.002, 0.001);
    let on = drum(radius);
    let coarse = Tolerance::new(1e-3, 1e-11).unwrap();
    let loop_ = flat(radius, (0.0, 0.0), (long, short), 0.0, coarse);
    let level = circle([0.0, 0.0, height], [1.0, 0.0, 0.0], radius, (0.0, TAU));
    let expected = [PI / 6.0, 5.0 * PI / 6.0].map(|s| (s, (long * s.cos() / radius).atan()));
    let pair: (&dyn Curve, &dyn Curve) = (&*loop_, &level);
    cross_at(pair, &on, coarse, &expected, (1e-6, 1e-10));
}

/// A cylinder only three tolerances in radius, and a tall loop beside its axis,
/// less than four of the radius that points at the axis from it, as seen along
/// the axis. The loop is at height 0 at the two ends of its x radius.
#[test]
fn a_loop_close_beside_the_axis_of_a_thin_cylinder_crosses_a_level_circle_twice() {
    let coarse = Tolerance::new(1e-3, 1e-11).unwrap();
    let (radius, inside, long, short) = (3e-3, 1e-4, 1.4e-3, 8e-3);
    let on = drum(radius);
    let out = radius - inside;
    let f = frame([out, 0.0, 0.0], [1.0, 0.0, 0.1], [0.0, 1.0, 0.0]);
    let loop_ = Ellipse::new(f, long, short, ParameterRange::FULL_TURN, coarse).unwrap();
    let level = circle([0.0; 3], [1.0, 0.0, 0.0], radius, (0.0, TAU));
    let aside = (long / out).atan();
    let expected = [(0.0, aside), (PI, -aside)];
    cross_at((&loop_, &level), &on, coarse, &expected, (1e-9, 1e-9));
}

/// The section passes over the centre of the loop at 0.8 of the loop's height
/// there. The loop leans either way out of the plane that touches the cylinder.
#[test]
fn a_section_near_the_top_of_a_tilted_loop_crosses_it_twice() {
    let (radius, slope) = (1e4, 0.3);
    let on = drum(radius);
    let coarse = Tolerance::new(1e-3, 1e-11).unwrap();
    let up = 0.8_f64.asin();
    for (long, short) in [(2.0, 1.0), (1.0, 2.0)] {
        let rise = 0.8 * short;
        let sloped = section(radius, rise - slope * radius, slope, 0.0);
        for steep in [1e-9, 1e-7, 1e-5, 1e-4, 3e-4] {
            for tilt in [steep, -steep] {
                let loop_ = flat(radius, (0.0, 0.0), (long, short), tilt, coarse);
                let expected = [up, PI - up].map(|s| {
                    let size = (long, short);
                    through_section(radius, 0.0, size, tilt, (rise, slope), s)
                });
                let pair: (&dyn Curve, &dyn Curve) = (&*loop_, &sloped);
                cross_at(pair, &on, coarse, &expected, (1e-5, 1e-10));
            }
        }
    }
}

#[test]
fn a_loop_runs_along_itself_and_meets_a_line() {
    let on = drum(8.0);
    let round = flat(8.0, (0.0, 0.0), (0.1, 0.1), 0.0, binary());
    let result = solve(&*round, &*round, &on, binary());
    assert_eq!(result.points().len(), 0, "{result:?}");
    assert_eq!(result.overlaps().len(), 1, "{result:?}");
    let across = segment([8.0, -0.12, 0.0], [8.0, 0.12, 0.0]);
    let result = solve(&across, &*round, &on, binary());
    assert_eq!(result.points().len(), 2, "{result:?}");
    assert!(
        result.points().iter().all(|p| p.contact == Transversal),
        "{result:?}"
    );
}

/// A segment 0.5 of the tolerance inside the top of a circle crosses it twice,
/// close enough to be one touch. One that ends between the two has one of them.
#[test]
fn a_contact_counts_the_crossings_the_curves_reach() {
    let height = 8.0 - 0.5 * BINARY;
    let up = circle([0.0; 3], [1.0, 0.0, 0.0], 8.0, (0.0, TAU));
    let whole = segment([-1.0, height, 0.0], [1.0, height, 0.0]);
    let result = solve(&whole, &up, &floor(), binary());
    at_parameters(&result, &[(1.0, FRAC_PI_2, Tangent)]);
    let half = segment([-1.0, height, 0.0], [0.0, height, 0.0]);
    let result = solve(&half, &up, &floor(), binary());
    at_parameters(&result, &[(1.0, FRAC_PI_2, Transversal)]);
}

/// Arcs of two sections that cross shallowly run together along the whole of
/// the shorter part, though the whole ellipses are not one.
#[test]
fn short_arcs_of_two_ellipses_have_a_stretch() {
    let arc = |slope: f64| {
        let e = cut(4.0, slope);
        Ellipse::new(
            *e.frame(),
            e.x_radius(),
            e.y_radius(),
            range(FRAC_PI_2 - 0.005, FRAC_PI_2 + 0.005),
            tol(),
        )
        .unwrap()
    };
    let result = solve(&arc(0.5), &arc(0.5002), &can(), binary());
    assert_eq!(result.points().len(), 0, "{result:?}");
    assert_eq!(result.overlaps().len(), 1, "{result:?}");
}

/// Two whole circles 1.5 of the tolerance apart are within it about angles
/// pi/2 and -pi/2. Their seams are both inside the first of those parts, a
/// chord of far more than the tolerance apart, and bound no stretch.
#[test]
fn the_seams_of_two_whole_curves_bound_no_stretch() {
    let turned =
        |x: f64, seam: f64| circle([x, 0.0, 0.0], [1.0, 0.0, 0.0], 8.0, (seam, seam + TAU));
    let first = turned(0.0, 1.4);
    let second = turned(1.5 * BINARY, 1.7);
    let result = solve(&first, &second, &floor(), binary());
    let angle = f64::acos(1.5 * BINARY / 16.0);
    assert!(result.overlaps().is_empty(), "{result:?}");
    assert_eq!(result.points().len(), 2, "{result:?}");
    for (p, expected) in result.points().iter().zip([angle, TAU - angle]) {
        assert!((p.parameter_first - expected).abs() < 0.01, "{result:?}");
        assert_eq!(p.contact, Transversal, "{result:?}");
    }
}

/// The section of the cylinder of `radius` about the z axis at heights `height`
/// and the `rise` along x and y times those coordinates, with its normal up or
/// down.
fn leaning(radius: f64, height: f64, (x, y): (f64, f64), up: f64) -> Ellipse {
    let slope = x.hypot(y);
    let normal = [-x * up, -y * up, up];
    let f = frame([0.0, 0.0, height], normal, [x, y, slope * slope]);
    let long = radius * slope.hypot(1.0);
    Ellipse::new(f, long, radius, ParameterRange::FULL_TURN, tol()).unwrap()
}

/// The first section is on the cylinder and the second is off it by a share of
/// the tolerance. They are at one height at the angle chosen and at one other,
/// and there they cross, however steep they are.
#[test]
fn steep_sections_cross_where_one_is_off_the_cylinder() {
    let along = |slope: f64, angle: f64| (slope * angle.cos(), slope * angle.sin());
    let up = |(x, y): (f64, f64), angle: f64| x * angle.cos() + y * angle.sin();
    for (first, second, chosen) in [
        (along(3.0, 0.0), along(2.0, 1.0), 1.5),
        (along(1.2, 0.4), along(1.0, -0.9), 0.9),
        (along(10.0, 0.0), along(5.0, 2.5), 0.9),
        (along(10.0, 0.0), along(-10.0, 0.0), 2.6),
        (along(100.0, 0.3), along(100.0, 1.4), 1.5),
        (along(1000.0, 0.0), along(700.0, 0.2), 0.9),
        (along(1000.0, 0.0), along(0.5, 2.0), 2.6),
        (along(1000.0, 0.0), along(1000.0, 1.5), 1.5),
    ] {
        for (share, facing) in [
            (0.0, -1.0),
            (0.28, 1.0),
            (0.72, 1.0),
            (0.99, -1.0),
            (-0.49, 1.0),
            (-0.99, -1.0),
        ] {
            let radius = 8.0 + share * tol().linear();
            // The heights differ by `apart` and a constant: as much at the
            // angle chosen as at its mirror image about the angle where that
            // turns.
            let apart = |t: f64| 8.0 * up(first, t) - radius * up(second, t);
            let turn = apart(FRAC_PI_2).atan2(apart(0.0));
            let on = leaning(8.0, -apart(chosen), first, 1.0);
            let off = leaning(radius, 0.0, second, facing);
            let result = solve(&on, &off, &drum(8.0), tol());
            let what = format!("{first:?} {second:?} {share} {result:?}");
            assert!(result.overlaps().is_empty(), "{what}");
            assert_eq!(result.points().len(), 2, "{what}");
            for angle in [chosen, 2.0 * turn - chosen] {
                let found = result.points().iter().find(|p| {
                    let aside = p.point.y.atan2(p.point.x) - angle;
                    aside.sin().abs() < 1e-4 && aside.cos() > 0.0
                });
                let contact = found.map(|p| p.contact);
                assert_eq!(contact, Some(Transversal), "{angle}: {what}");
            }
        }
    }
}

/// The sections rise by 1 along x and along the angle `turn`. Their heights
/// differ by `16 sin(turn / 2)` mm times the cosine of the angle from
/// `middle`, less what leaves `parting` of the tolerance between them there.
/// The crossings are about 0.003 radians apart, much less than a sample step,
/// and the seam of the first, which is followed, is between them or far off.
#[test]
fn sections_that_part_between_crossings_closer_than_the_samples_cross_twice() {
    let within = tol().linear();
    for turn in [FRAC_PI_2, 1.4, 2.5] {
        let middle = 0.5 * (turn - PI);
        let most = 16.0 * (0.5 * turn).sin();
        for (parting, contact) in [(0.99, Tangent), (1.01, Transversal)] {
            let level = most - parting * within * middle.sin().hypot(1.0);
            let aside = (level / most).acos();
            let second = leaning(8.0, level, (turn.cos(), turn.sin()), 1.0);
            for seam in [middle + TAU, middle + TAU + 0.3 * aside, 3.0] {
                let first = section(8.0, 0.0, 1.0, seam);
                let result = solve(&first, &second, &can(), tol());
                let angle = |p: &CurveCurvePoint| (p.point.y.atan2(p.point.x) - middle).sin();
                let mut found: Vec<f64> = result.points().iter().map(angle).collect();
                found.sort_by(f64::total_cmp);
                let expected = if parting < 1.0 {
                    vec![0.0]
                } else {
                    vec![-aside, aside]
                };
                let what = format!("{turn} {parting} {seam} {result:?}");
                assert_eq!(found.len(), expected.len(), "{what}");
                for (found, expected) in found.iter().zip(expected) {
                    assert!((found - expected).abs() < 1e-5, "{what}");
                }
                assert!(
                    result.points().iter().all(|p| p.contact == contact),
                    "{what}"
                );
            }
        }
    }
}
