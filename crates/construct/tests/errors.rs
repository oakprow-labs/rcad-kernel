//! The order of the checks, and that the three functions agree on the ones they
//! share: direction first, then length, then what is particular to the profile.

use crate::common;

use common::*;
use geometry::{GeometryError, Vector3};
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{ConstructError, Extrusion, extrude_circle, extrude_line, extrude_spline};
use std::f64::consts::FRAC_PI_2;

type Extruder = fn(Vector3, f64) -> Result<Extrusion, ConstructError>;

fn along_x_line(direction: Vector3, length: f64) -> Result<Extrusion, ConstructError> {
    let line = geometry::Line::between(p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0), tolerance()).unwrap();
    extrude_line(&line, direction, length, tolerance())
}

fn unit_circle(direction: Vector3, length: f64) -> Result<Extrusion, ConstructError> {
    let circle = circle(
        frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        1.0,
        range(0.0, FRAC_PI_2),
    );
    extrude_circle(&circle, direction, length, tolerance())
}

fn straight_spline(direction: Vector3, length: f64) -> Result<Extrusion, ConstructError> {
    let curve = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 4.0, 4.0]).unwrap(),
        vec![p(0.0, 0.0, 0.0), p(4.0, 0.0, 0.0)],
        vec![1.0, 1.0],
    )
    .unwrap();
    extrude_spline(&curve, direction, length, tolerance())
}

const ALL: [(&str, Extruder); 3] = [
    ("line", along_x_line),
    ("circle", unit_circle),
    ("spline", straight_spline),
];

/// A direction every profile above is happy with: along neither its line nor
/// its plane.
fn good() -> Vector3 {
    v(0.0, 0.5, 1.0)
}

#[test]
fn a_direction_with_no_direction_is_refused_first() {
    let bad = [
        v(0.0, 0.0, 0.0),
        v(f64::NAN, 0.0, 1.0),
        v(f64::INFINITY, 0.0, 1.0),
        v(0.0, f64::NEG_INFINITY, 0.0),
    ];
    for (name, extrude) in ALL {
        for direction in bad {
            // The length is bad too: the direction is reported.
            assert_eq!(
                extrude(direction, f64::NAN),
                Err(ConstructError::Geometry(GeometryError::InvalidDirection)),
                "{name} {direction:?}"
            );
        }
    }
}

#[test]
fn a_length_that_is_not_a_positive_finite_number_is_refused_second() {
    for (name, extrude) in ALL {
        for length in [
            0.0,
            -0.0,
            -1.0,
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::MIN,
        ] {
            match extrude(good(), length) {
                Err(ConstructError::InvalidLength { length: got }) => {
                    assert!(got == length || (got.is_nan() && length.is_nan()), "{name}");
                }
                other => panic!("{name} {length}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_length_under_the_linear_tolerance_is_refused_before_the_direction_is_judged() {
    // Along the line, along the plane and along the spline's own line, with a
    // length too short: the length is what is reported.
    let tiny = 1e-6;
    let along = [
        ("line", along_x_line as Extruder, v(1.0, 0.0, 0.0)),
        ("circle", unit_circle as Extruder, v(1.0, 0.0, 0.0)),
        ("spline", straight_spline as Extruder, v(1.0, 0.0, 0.0)),
    ];
    for (name, extrude, direction) in along {
        assert_eq!(
            extrude(direction, tiny),
            Err(ConstructError::Geometry(
                GeometryError::ExtentBelowTolerance { extent: tiny }
            )),
            "{name}"
        );
    }
}

#[test]
fn an_unusable_direction_is_what_is_reported_once_the_length_is_good() {
    let along = [
        ("line", along_x_line as Extruder, v(1.0, 0.0, 0.0)),
        ("circle", unit_circle as Extruder, v(0.3, -0.2, 0.0)),
        ("spline", straight_spline as Extruder, v(-1.0, 0.0, 0.0)),
    ];
    for (name, extrude, direction) in along {
        assert_eq!(
            extrude(direction, 2.0),
            Err(ConstructError::DirectionInProfilePlane),
            "{name}"
        );
    }
}

#[test]
fn the_good_direction_works_for_all_three() {
    for (name, extrude) in ALL {
        assert!(extrude(good(), 2.0).is_ok(), "{name}");
    }
}

#[test]
fn errors_print_and_are_errors() {
    let errors = [
        ConstructError::InvalidLength { length: -1.0 },
        ConstructError::DirectionInProfilePlane,
        ConstructError::Geometry(GeometryError::InvalidDirection),
        ConstructError::Nurbs(nurbs::NurbsError::Overflow),
    ];
    for error in errors {
        assert!(!error.to_string().is_empty());
        let _: &dyn std::error::Error = &error;
    }
    assert!(
        ConstructError::InvalidLength { length: -1.0 }
            .to_string()
            .contains("-1")
    );
    assert_eq!(
        ConstructError::from(GeometryError::InvalidDirection),
        ConstructError::Geometry(GeometryError::InvalidDirection)
    );
    assert_eq!(
        ConstructError::from(nurbs::NurbsError::Overflow),
        ConstructError::Nurbs(nurbs::NurbsError::Overflow)
    );
}
