//! `ConstructError::Frame`: the one wrapper variant for the frame errors a
//! sweep meets, and `FrameError` as a type that may grow.

use geometry::GeometryError;
use rcad_construct::{ConstructError, FrameError};

fn all() -> [FrameError; 5] {
    [
        FrameError::Crease {
            parameter: 0.5,
            angle: 1.0,
        },
        FrameError::NoCurvature { parameter: 0.5 },
        FrameError::DirectionAlongTangent { parameter: 0.5 },
        FrameError::TooManySteps { limit: 3 },
        FrameError::Geometry(GeometryError::Overflow),
    ]
}

#[test]
fn a_frame_error_converts_into_the_wrapper_variant() {
    for error in all() {
        assert_eq!(ConstructError::from(error), ConstructError::Frame(error));
    }
}

#[test]
fn the_wrapper_shows_the_frame_error_unchanged() {
    for error in all() {
        assert_eq!(ConstructError::Frame(error).to_string(), error.to_string());
    }
}

#[test]
fn a_frame_error_can_be_matched_with_a_wildcard() {
    // `FrameError` is `#[non_exhaustive]`: an outside match needs the last arm.
    for error in all() {
        let kind = match error {
            FrameError::Crease { .. } => 0,
            FrameError::NoCurvature { .. } => 1,
            FrameError::DirectionAlongTangent { .. } => 2,
            FrameError::TooManySteps { .. } => 3,
            FrameError::Geometry(_) => 4,
            _ => 5,
        };
        assert!(kind < 5);
    }
}

#[test]
fn limits_are_made_from_a_tolerance_and_grown_with_setters() {
    use fit::FitTolerance;
    use rcad_construct::SweepLimits;
    let tolerance = FitTolerance::new(1e-4).unwrap();
    let base = SweepLimits::new(tolerance);
    assert_eq!(base.tolerance, tolerance);
    let more = base.with_max_added_sections(7);
    assert_eq!(more.max_added_sections, 7);
    assert_eq!(more.tolerance, tolerance);
    assert_ne!(base, more);
}

#[test]
fn the_tolerance_not_met_error_says_what_was_reached() {
    use rcad_construct::SweepStop;
    let text = ConstructError::SweepToleranceNotMet {
        reason: SweepStop::Budget,
        achieved: 0.5,
        tolerance: 0.25,
        sections: 9,
    }
    .to_string();
    for part in ["0.5", "0.25", "9"] {
        assert!(text.contains(part), "{text}");
    }
}
