//! Frames where the step that carries them is only rounding: a parameter an ulp
//! or so past a sample, breaks an ulp apart, a bend smaller than the tolerance.

use crate::path_frames_support::{
    Custom, DISTANCES, assert_frame, check_every_rule, helix, integrated_by, p, place, tol, v,
};
use construct::{FrameRule, PathFrames};
use geometry::{Circle, Frame, Line, ParameterRange, Vector3};
use nurbs::{KnotVector, NurbsCurve};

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
