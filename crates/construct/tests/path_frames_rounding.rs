//! Frames where the step that carries them is only rounding: a parameter an ulp
//! or so past a sample, breaks an ulp apart, a bend smaller than the tolerance.

use crate::path_frames_support::{
    Custom, DISTANCES, angle, assert_frame, check_every_rule, helix, in_plane, integrated_by,
    on_plane, p, place, tol, v,
};
use geometry::{Circle, Curve, Frame, Line, ParameterRange, Point3, Vector3};
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{FrameRule, PathFrames};

fn arc(distance: f64) -> Circle {
    let frame = Frame::new(place(distance), v(1.0, 2.0, 2.0), v(2.0, 1.0, -2.0), tol()).unwrap();
    Circle::new(frame, 10.0, ParameterRange::new(0.3, 4.0).unwrap(), tol()).unwrap()
}

fn line(distance: f64) -> Line {
    Line::new(
        place(distance),
        v(2.0, 3.0, 6.0),
        ParameterRange::new(0.0, 12.0).unwrap(),
        tol(),
    )
    .unwrap()
}

fn spline_with_knots(distance: f64, interior: [f64; 4]) -> NurbsCurve {
    let o = place(distance);
    let points = (0..8)
        .map(|i| {
            let t = f64::from(i);
            p(
                o.x + 3.0 * t.cos(),
                o.y + 3.0 * t.sin(),
                o.z + 1.5 * t + 0.1 * t * t,
            )
        })
        .collect();
    let mut knots = vec![0.0; 4];
    knots.extend(interior);
    knots.extend([5.0; 4]);
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, vec![1.0; 8]).unwrap()
}

#[test]
fn a_helix_has_its_frame_on_either_side_of_every_sample() {
    for distance in DISTANCES {
        check_every_rule(
            &helix(distance),
            &format!("helix at {distance}"),
            true,
            1e-8,
        );
    }
}

#[test]
fn an_arc_has_its_frame_on_either_side_of_every_sample() {
    for distance in DISTANCES {
        check_every_rule(&arc(distance), &format!("arc at {distance}"), true, 1e-8);
    }
}

#[test]
fn a_line_has_its_frame_on_either_side_of_every_sample() {
    for distance in DISTANCES {
        check_every_rule(&line(distance), &format!("line at {distance}"), false, 1e-8);
    }
}

#[test]
fn a_spline_has_its_frame_on_either_side_of_every_sample() {
    for distance in DISTANCES {
        let spline = spline_with_knots(distance, [1.0, 2.0, 3.0, 4.0]);
        check_every_rule(&spline, &format!("spline at {distance}"), true, 1e-7);
    }
}

/// Two knots a few ulps apart leave a piece whose steps are only rounding, so
/// the samples after it are carried across such steps.
#[test]
fn samples_carried_across_breaks_ulps_apart_stay_right() {
    for distance in DISTANCES {
        for gap in [1u64, 4, 16, 1000] {
            let near = f64::from_bits(2.0f64.to_bits() + gap);
            let spline = spline_with_knots(distance, [1.0, 2.0, near, 4.0]);
            let what = format!("knots {gap} ulps apart at {distance}");
            check_every_rule(&spline, &what, false, 1e-7);
        }
    }
}

/// Two straight legs of 14 mm in a tilted plane, the second turned by `degrees`
/// at `corner`, with the double knot there split by `gap` ulps. The path so goes
/// round the corner over less than the rounding of its points.
fn split_corner(corner: Point3, degrees: f64, gap: u64) -> NurbsCurve {
    let (s, c) = degrees.to_radians().sin_cos();
    let points = [
        in_plane(-14.0, 0.0, 0.0),
        in_plane(-7.0, 0.0, 0.0),
        Vector3::ZERO,
        in_plane(7.0 * c, 7.0 * s, 0.0),
        in_plane(14.0 * c, 14.0 * s, 0.0),
    ];
    let near = f64::from_bits(1.0f64.to_bits() + gap);
    let knots = vec![0.0, 0.0, 0.0, 1.0, near, 2.0, 2.0, 2.0];
    let points = points.map(|offset| corner + offset).to_vec();
    NurbsCurve::new(KnotVector::new(2, knots).unwrap(), points, vec![1.0; 5]).unwrap()
}

/// A plane path turns the frame with the tangent only, also round a corner whose
/// chords are rounding: none of them may twist the frames after it.
#[test]
fn a_plane_corner_between_knots_ulps_apart_keeps_the_frames_after_it() {
    let start = v(0.3, -1.0, 0.2);
    let normal = in_plane(0.0, 0.0, 1.0);
    let rule = FrameRule::RotationMinimising { start };
    for distance in DISTANCES {
        for corner in [place(distance), place(distance) + in_plane(14.0, 0.0, 0.0)] {
            for degrees in [60.0, 90.0, 120.0] {
                for gap in 1..=40 {
                    let path = split_corner(corner, degrees, gap);
                    let frames = PathFrames::new(&path, rule, tol()).unwrap();
                    let what = format!("{degrees} degrees, {gap} ulps, at {corner:?}");
                    for &u in frames.samples().iter().chain(&[0.5, 1.5]) {
                        let x = on_plane(&path, normal, start, u);
                        assert_frame(&frames.frame_at(u).unwrap(), &path, u, x, 1e-9, &what);
                    }
                }
            }
        }
    }
}

/// Between tangents at most a tenth apart a chord that is only rounding is still
/// used where it lies along them, and turns the frame by up to a tenth of a tenth.
/// So a corner that is gone round in steps this small is good to that for each.
#[test]
fn a_plane_corner_in_small_steps_is_off_by_at_most_a_hundredth_for_each() {
    let start = v(0.3, -1.0, 0.2);
    let normal = in_plane(0.0, 0.0, 1.0);
    let rule = FrameRule::RotationMinimising { start };
    for distance in DISTANCES {
        for degrees in [1.0, 5.0, 5.7, 10.0, 20.0, 25.0, 30.0] {
            for gap in 1..=40 {
                let corner = place(distance) + in_plane(14.0, 0.0, 0.0);
                let path = split_corner(corner, degrees, gap);
                let frames = PathFrames::new(&path, rule, tol()).unwrap();
                let near = path.breaks()[1];
                let samples = frames.samples().iter();
                let steps = samples.filter(|&&u| 1.0 < u && u <= near).count();
                let x = on_plane(&path, normal, start, 1.5);
                let what = format!("{degrees} degrees, {gap} ulps, at {distance}");
                let bound = 0.01 * steps as f64;
                assert_frame(&frames.frame_at(1.5).unwrap(), &path, 1.5, x, bound, &what);
            }
        }
    }
}

/// Straight back at such a corner no plane says which way to turn, and `x` stays.
#[test]
fn a_path_straight_back_between_knots_ulps_apart_keeps_x() {
    let start = v(0.3, -1.0, 0.2);
    let rule = FrameRule::RotationMinimising { start };
    for distance in [0.0, 100.0] {
        let path = split_corner(place(distance), 180.0, 1);
        let frames = PathFrames::new(&path, rule, tol()).unwrap();
        let [before, after] = [0.5, 1.5].map(|u| frames.frame_at(u).unwrap());
        assert!(angle(before.z_axis(), after.z_axis()) > 3.0, "{distance}");
        let off = angle(before.x_axis(), after.x_axis());
        assert!(off < 1e-9, "{distance}: {off:e}");
    }
}

/// A bend of radius 4.5e-7, under the linear tolerance, where the tangent turns
/// by more than a right angle within a step no longer than the tolerance.
fn bend_local(u: f64, k: usize) -> Vector3 {
    match k {
        0 => v(10.0 * u * u, 3e-3 * u, 10.0 * u * u * u),
        1 => v(20.0 * u, 3e-3, 30.0 * u * u),
        2 => v(20.0, 0.0, 60.0 * u),
        3 => v(0.0, 0.0, 60.0),
        _ => v(0.0, 0.0, 0.0),
    }
}

#[test]
fn a_bend_smaller_than_the_tolerance_keeps_the_frames_after_it() {
    let start = v(0.3, -1.0, 0.2);
    for distance in DISTANCES {
        let path = Custom {
            origin: place(distance),
            domain: ParameterRange::new(-1.0, 1.1).unwrap(),
            local: bend_local,
        };
        let rule = FrameRule::RotationMinimising { start };
        let frames = PathFrames::new(&path, rule, tol()).unwrap();
        let asked = vec![-1.0, -0.5, -0.01, 0.01, 0.5, 1.0];
        let expected = integrated_by(&path, start, &asked, |u| (u.abs() + 1.5e-4) / 400.0);
        for (&u, x) in asked.iter().zip(expected) {
            let what = format!("bend at {distance}");
            assert_frame(&frames.frame_at(u).unwrap(), &path, u, x, 1e-2, &what);
        }
    }
}
