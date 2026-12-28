//! Sweeps that a frame turned by a step without a direction refused as stalled.

use crate::path_frames_support::{
    Custom, DISTANCES, Local, crossing_local, helix, in_plane, place, tol, v, viviani,
};
use fit::FitTolerance;
use geometry::{Circle, Curve, ParameterRange, Vector3};
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{FrameRule, PathFrames, SweepLimits, sweep};
use std::f64::consts::TAU;

/// Plane paths that cross their own start, which were refused as stalled.
#[test]
fn a_path_that_crosses_itself_sweeps() {
    let limits = SweepLimits::new(FitTolerance::new(1e-3).unwrap());
    let rule = FrameRule::RotationMinimising {
        start: v(0.2, 0.9, 0.3),
    };
    let paths: [(u32, Local); 3] = [
        (96, flat_local::<9>),
        (118, flat_local::<6>),
        (147, flat_local::<3>),
    ];
    let mut refused = Vec::new();
    for (degrees, local) in paths {
        for distance in [0.0, 100.0] {
            let path = Custom {
                origin: place(distance),
                domain: ParameterRange::new(-1.0, 15.0).unwrap(),
                local,
            };
            let frames = PathFrames::new(&path, rule, tol()).unwrap();
            let start = frames.frame_at(-1.0).unwrap();
            let circle = Circle::new(start, 0.01, ParameterRange::FULL_TURN, tol()).unwrap();
            if let Err(error) = sweep(&[profile_of(&circle)], &path, rule, limits, tol()) {
                refused.push((degrees, distance, error));
            }
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
}

/// [`crossing_local`] in the xy plane.
fn flat_local<const TENTHS: u32>(u: f64, k: usize) -> Vector3 {
    let tilted = crossing_local::<TENTHS>(u, k);
    let axis = |x, y| tilted.dot(in_plane(x, y, 0.0));
    v(axis(1.0, 0.0), axis(0.0, 1.0), 0.0)
}

/// The path passes parameters where the chord from the last sample is square to
/// the tangents, deep inside a step.
#[test]
fn a_thin_profile_sweeps_along_vivianis_curve() {
    let limits = SweepLimits::new(FitTolerance::new(1e-3).unwrap());
    let rule = FrameRule::RotationMinimising {
        start: v(0.3, -1.0, 0.2),
    };
    let mut refused = Vec::new();
    for distance in DISTANCES {
        let path = Custom {
            origin: place(distance),
            domain: ParameterRange::new(0.0, 5.2 * TAU).unwrap(),
            local: viviani,
        };
        let frames = PathFrames::new(&path, rule, tol()).unwrap();
        let start = frames.frame_at(0.0).unwrap();
        let circle = Circle::new(start, 0.05, ParameterRange::FULL_TURN, tol()).unwrap();
        if let Err(error) = sweep(&[profile_of(&circle)], &path, rule, limits, tol()) {
            refused.push((distance, error));
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
}

/// Helices of under a turn far from the origin, which were refused as stalled.
#[test]
fn a_helix_sweeps_as_well_far_from_the_origin_as_at_it() {
    let limits = SweepLimits::new(FitTolerance::new(1e-4).unwrap());
    let rule = FrameRule::RotationMinimising {
        start: v(0.3, -1.0, 0.2),
    };
    let mut refused = Vec::new();
    for distance in DISTANCES {
        for k in 0..40 {
            let mut path = helix(distance);
            let turns = 0.3 + 0.0171 * f64::from(k);
            path.domain = ParameterRange::new(0.0, turns * TAU).unwrap();
            let frames = PathFrames::new(&path, rule, tol()).unwrap();
            let start = frames.frame_at(0.0).unwrap();
            let circle = Circle::new(start, 1.0, ParameterRange::FULL_TURN, tol()).unwrap();
            let profile = [profile_of(&circle)];
            if let Err(error) = sweep(&profile, &path, rule, limits, tol()) {
                refused.push((distance, k, error));
            }
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
}

/// An open cubic through the plane of the circle, on four of its points.
fn profile_of(circle: &Circle) -> NurbsCurve {
    let points = [0.0, 0.25, 0.5, 0.75]
        .map(|f| circle.evaluate(f * TAU).unwrap())
        .to_vec();
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        points,
        vec![1.0; 4],
    )
    .unwrap()
}
