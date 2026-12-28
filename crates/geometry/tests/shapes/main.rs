//! Behavioural tests for everything that implements `Curve` or `Surface`.
//!
//! The `shape-checks` crate holds the checks every implementor must pass;
//! the modules here run them and add what is specific to each shape.

mod angle_bound;
mod circle;
mod coincidence;
mod cone;
mod curve2;
mod cylinder;
mod ellipse;
mod ellipse2;
mod fixtures;
mod frame;
mod line;
mod overflow;
mod plane;
mod sphere;
mod sphere_new;
mod torus;
mod torus_box;
mod torus_new;

use numeric::Tolerance;
use rcad_geometry::{Frame, GeometryError, ParameterRange, Point3, Vector3};
use std::f64::consts::{PI, TAU};

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

/// A frame aligned with no model axis, away from the origin.
fn tilted_frame() -> Frame {
    Frame::new(
        Point3::new(10.0, -20.0, 30.0),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap()
}

/// Model axes at the origin.
fn world_frame() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap()
}

/// NaN and infinity on each axis in turn.
fn non_finite_points() -> Vec<Point3> {
    [f64::NAN, f64::INFINITY, f64::NEG_INFINITY]
        .into_iter()
        .flat_map(|bad| {
            [
                Point3::new(bad, 0.0, 0.0),
                Point3::new(0.0, bad, 0.0),
                Point3::new(0.0, 0.0, bad),
            ]
        })
        .collect()
}

/// Extents on the other side of these linear tolerances than of the default,
/// so a constructor that ignored its argument would give the wrong answer.
/// Each is (extent, tolerance, whether the extent is long enough).
fn custom_tolerance_cases() -> [(f64, Tolerance, bool); 2] {
    let angular = Tolerance::default().angular();
    [
        (1e-3, Tolerance::new(1e-2, angular).unwrap(), false),
        (1e-7, Tolerance::new(1e-9, angular).unwrap(), true),
    ]
}

fn invalid_radii() -> [f64; 5] {
    [
        -1.0,
        -f64::MIN_POSITIVE,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ]
}

/// A full turn from any start must be accepted however `start + TAU` rounds,
/// and the next float above it rejected.
fn assert_turn_limit(build: impl Fn(ParameterRange) -> Result<(), GeometryError>) {
    assert_eq!(build(ParameterRange::FULL_TURN), Ok(()));
    assert_eq!(build(range(-PI, PI)), Ok(()));
    for i in -50..50 {
        let start = f64::from(i) * 0.37;
        let end = start + TAU;
        assert_eq!(build(range(start, end.next_down())), Ok(()), "{start}");
        assert_eq!(build(range(start, end)), Ok(()), "{start}");
        let domain = range(start, end.next_up());
        assert_eq!(
            build(domain),
            Err(GeometryError::ExceedsFullTurn { domain }),
            "{start}"
        );
    }
}
