//! Behavioural tests for the record of a `Torus`: the round trip, the order
//! in which a record is checked on rebuilding, and the tolerance it is
//! judged with.

use geometry::{Frame, GeometryError, ParameterRange, Point3, Surface, Torus, Vector3};
use numeric::Tolerance;
use rcad_records::{FrameRecord, RangeRecord, RecordError, SurfaceRecord};
use std::f64::consts::{FRAC_PI_2, TAU};
use std::sync::Arc;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

/// A frame off the origin and tilted, so no axis lines up with the world's.
fn frame() -> Frame {
    let origin = Point3::new(1.0, -2.0, 3.0);
    let z = Vector3::new(1.0, 1.0, 1.0);
    Frame::new(origin, z, Vector3::new(1.0, 0.0, 0.0), tolerance()).unwrap()
}

fn torus() -> Torus {
    Torus::new(
        frame(),
        5.0,
        3.0,
        range(0.5, 4.0),
        range(-1.0, 3.0),
        tolerance(),
    )
    .unwrap()
}

fn frame_record() -> FrameRecord {
    FrameRecord {
        origin: Point3::new(0.0, 0.0, 0.0),
        z_axis: Vector3::new(0.0, 0.0, 1.0),
        x_axis: Vector3::new(1.0, 0.0, 0.0),
    }
}

fn whole() -> RangeRecord {
    RangeRecord {
        start: 0.0,
        end: TAU,
    }
}

fn torus_record(major_radius: f64, minor_radius: f64) -> SurfaceRecord {
    SurfaceRecord::Torus {
        frame: frame_record(),
        major_radius,
        minor_radius,
        u_domain: whole(),
        v_domain: whole(),
    }
}

fn error(record: SurfaceRecord, tolerance: Tolerance) -> Option<RecordError> {
    record.build(tolerance).err()
}

#[test]
fn a_record_of_a_torus_names_what_built_it() {
    let Some(SurfaceRecord::Torus {
        frame: f,
        major_radius,
        minor_radius,
        u_domain,
        v_domain,
    }) = SurfaceRecord::of(&torus())
    else {
        panic!("a torus has a torus record");
    };
    assert_eq!(major_radius, 5.0);
    assert_eq!(minor_radius, 3.0);
    assert_eq!((u_domain.start, u_domain.end), (0.5, 4.0));
    assert_eq!((v_domain.start, v_domain.end), (-1.0, 3.0));
    assert_eq!(f, FrameRecord::from(torus().frame()));
}

#[test]
fn a_torus_behind_a_trait_object_is_recognised() {
    let surface: Arc<dyn Surface + Send + Sync> = Arc::new(torus());
    assert!(matches!(
        SurfaceRecord::of(&*surface),
        Some(SurfaceRecord::Torus { .. })
    ));
}

#[test]
fn a_torus_rebuilds_equal_from_its_record() {
    let original = torus();
    let rebuilt = SurfaceRecord::of(&original)
        .unwrap()
        .build(tolerance())
        .unwrap();
    let again = rebuilt.as_any().downcast_ref::<Torus>().unwrap();
    assert_eq!(*again, original);
    assert_eq!(again.major_radius(), 5.0);
    assert_eq!(again.minor_radius(), 3.0);
}

#[test]
fn a_whole_torus_rebuilds_equal() {
    let original = Torus::new(
        frame(),
        2.0,
        1.5,
        ParameterRange::FULL_TURN,
        ParameterRange::FULL_TURN,
        Tolerance::new(1e-5, tolerance().angular()).unwrap(),
    )
    .unwrap();
    let rebuilt = SurfaceRecord::of(&original)
        .unwrap()
        .build(tolerance())
        .unwrap();
    assert_eq!(rebuilt.as_any().downcast_ref::<Torus>(), Some(&original));
}

#[test]
fn a_torus_record_is_built_frame_first_then_u_then_v_then_the_shape() {
    let bad_frame = FrameRecord {
        z_axis: Vector3::new(1.0, 0.0, 0.0),
        ..frame_record()
    };
    // Reversed ranges: two different errors, told apart by their values.
    let bad_u = RangeRecord {
        start: 2.0,
        end: 1.0,
    };
    let bad_v = RangeRecord {
        start: 5.0,
        end: 4.0,
    };
    let record = |frame, u_domain, v_domain, major_radius, minor_radius| SurfaceRecord::Torus {
        frame,
        major_radius,
        minor_radius,
        u_domain,
        v_domain,
    };
    // Each alone, so that none of the orderings below is vacuous.
    assert_eq!(
        error(record(bad_frame, whole(), whole(), 3.0, 1.0), tolerance()),
        Some(RecordError::Geometry(GeometryError::ParallelAxes))
    );
    assert_eq!(
        error(
            record(frame_record(), bad_u, whole(), 3.0, 1.0),
            tolerance()
        ),
        Some(RecordError::Geometry(
            GeometryError::InvalidParameterRange {
                start: 2.0,
                end: 1.0
            }
        ))
    );
    assert_eq!(
        error(
            record(frame_record(), whole(), bad_v, 3.0, 1.0),
            tolerance()
        ),
        Some(RecordError::Geometry(
            GeometryError::InvalidParameterRange {
                start: 5.0,
                end: 4.0
            }
        ))
    );
    assert_eq!(
        error(
            record(frame_record(), whole(), whole(), 1.0, 1.0),
            tolerance()
        ),
        Some(RecordError::Geometry(GeometryError::TorusReachesAxis {
            distance: 0.0
        }))
    );
    // Frame before u, v and shape.
    assert_eq!(
        error(record(bad_frame, bad_u, bad_v, 1.0, 1.0), tolerance()),
        Some(RecordError::Geometry(GeometryError::ParallelAxes))
    );
    // u before v and shape.
    assert_eq!(
        error(record(frame_record(), bad_u, bad_v, 1.0, 1.0), tolerance()),
        Some(RecordError::Geometry(
            GeometryError::InvalidParameterRange {
                start: 2.0,
                end: 1.0
            }
        ))
    );
    // v before the shape: even a range that is only too long for a torus
    // (a shape rule) in u does not come before a bad v range.
    let long_u = RangeRecord {
        start: 0.0,
        end: 7.0,
    };
    assert_eq!(
        error(record(frame_record(), long_u, bad_v, 1.0, 1.0), tolerance()),
        Some(RecordError::Geometry(
            GeometryError::InvalidParameterRange {
                start: 5.0,
                end: 4.0
            }
        ))
    );
    assert_eq!(
        error(
            record(frame_record(), whole(), bad_v, -1.0, 1.0),
            tolerance()
        ),
        Some(RecordError::Geometry(
            GeometryError::InvalidParameterRange {
                start: 5.0,
                end: 4.0
            }
        ))
    );
    // And the shape's own rules report as the constructor does.
    assert!(matches!(
        error(
            record(frame_record(), whole(), whole(), -1.0, 1.0),
            tolerance()
        ),
        Some(RecordError::Geometry(GeometryError::InvalidRadius { .. }))
    ));
}

#[test]
fn a_torus_record_is_refused_at_the_tolerance_it_is_built_with() {
    // R - r = 0.5 exactly: the axis rule is `<=`, as in the constructor.
    let record = torus_record(2.0, 1.5);
    let at = |linear: f64| Tolerance::new(linear, tolerance().angular()).unwrap();
    assert!(record.build(tolerance()).is_ok());
    assert!(record.build(at(0.5_f64.next_down())).is_ok());
    for linear in [0.5, 0.5_f64.next_up()] {
        assert_eq!(
            error(record.clone(), at(linear)),
            Some(RecordError::Geometry(GeometryError::TorusReachesAxis {
                distance: 0.5
            })),
            "{linear}"
        );
    }
}

#[test]
fn a_torus_record_touching_its_axis_is_refused_at_the_default_tolerance() {
    assert_eq!(
        error(torus_record(1.0, 1.0), tolerance()),
        Some(RecordError::Geometry(GeometryError::TorusReachesAxis {
            distance: 0.0
        }))
    );
    // On an outer domain a minor radius equal to the major is accepted.
    let outer = SurfaceRecord::Torus {
        frame: frame_record(),
        major_radius: 1.0,
        minor_radius: 1.0,
        u_domain: whole(),
        v_domain: RangeRecord {
            start: -FRAC_PI_2,
            end: FRAC_PI_2,
        },
    };
    assert!(outer.build(tolerance()).is_ok());
}

#[cfg(feature = "serde")]
mod json {
    use super::*;

    fn round_trip(record: &SurfaceRecord) -> SurfaceRecord {
        let text = serde_json::to_string(record).unwrap();
        serde_json::from_str(&text).unwrap()
    }

    /// Every float of the record, by bits, so that `-0.0` and `0.0` differ.
    fn bits(record: &SurfaceRecord) -> Vec<u64> {
        let SurfaceRecord::Torus {
            frame,
            major_radius,
            minor_radius,
            u_domain,
            v_domain,
        } = record
        else {
            panic!("a torus record");
        };
        [
            frame.origin.x,
            frame.origin.y,
            frame.origin.z,
            frame.z_axis.x,
            frame.z_axis.y,
            frame.z_axis.z,
            frame.x_axis.x,
            frame.x_axis.y,
            frame.x_axis.z,
            *major_radius,
            *minor_radius,
            u_domain.start,
            u_domain.end,
            v_domain.start,
            v_domain.end,
        ]
        .into_iter()
        .map(f64::to_bits)
        .collect()
    }

    #[test]
    fn a_torus_record_survives_json_exactly() {
        let frame = FrameRecord {
            origin: Point3::new(0.1, -0.0, 1e-300),
            z_axis: Vector3::new(1.0 / 3.0, f64::MIN_POSITIVE, 1.0),
            x_axis: Vector3::new(1.0, 0.0, 0.0),
        };
        let domain = RangeRecord {
            start: -FRAC_PI_2 - 1e-9,
            end: TAU,
        };
        let cases = [
            (-0.0, 1e-300),
            (3.0_f64.next_up(), 3.0),
            (1e-300, f64::MAX),
            (0.1, 3.0_f64.next_down()),
        ];
        for (major_radius, minor_radius) in cases {
            for (u_domain, v_domain) in [(domain, domain), (whole(), domain), (domain, whole())] {
                let record = SurfaceRecord::Torus {
                    frame,
                    major_radius,
                    minor_radius,
                    u_domain,
                    v_domain,
                };
                let back = round_trip(&record);
                assert_eq!(back, record);
                assert_eq!(bits(&back), bits(&record), "{major_radius} {minor_radius}");
            }
        }
    }

    #[test]
    fn a_torus_record_names_its_kind_and_keeps_its_fields_in_order() {
        let text = serde_json::to_string(&torus_record(2.0, 0.5)).unwrap();
        assert!(text.starts_with(r#"{"kind":"Torus","frame":{"#), "{text}");
        let at = |key: &str| text.find(key).unwrap_or_else(|| panic!("{key} in {text}"));
        assert!(at(r#""frame""#) < at(r#""major_radius":2.0"#));
        assert!(at(r#""major_radius""#) < at(r#""minor_radius":0.5"#));
        assert!(at(r#""minor_radius""#) < at(r#""u_domain""#));
        assert!(at(r#""u_domain""#) < at(r#""v_domain""#));
    }

    #[test]
    fn a_torus_record_with_negative_zero_keeps_its_sign_in_the_text() {
        let text = serde_json::to_string(&torus_record(-0.0, 1.0)).unwrap();
        assert!(text.contains(r#""major_radius":-0.0"#), "{text}");
    }

    #[test]
    fn a_torus_record_reads_from_text_written_by_hand() {
        let text = r#"{"kind":"Torus",
            "frame":{"origin":{"x":0.0,"y":0.0,"z":0.0},
                     "z_axis":{"x":0.0,"y":0.0,"z":1.0},
                     "x_axis":{"x":1.0,"y":0.0,"z":0.0}},
            "major_radius":2.0,"minor_radius":0.5,
            "u_domain":{"start":0.0,"end":6.283185307179586},
            "v_domain":{"start":0.0,"end":6.283185307179586}}"#;
        let record: SurfaceRecord = serde_json::from_str(text).unwrap();
        assert_eq!(record, torus_record(2.0, 0.5));
    }

    #[test]
    fn a_torus_rebuilt_from_json_is_equal() {
        let original = torus();
        let text = serde_json::to_string(&SurfaceRecord::of(&original).unwrap()).unwrap();
        let record: SurfaceRecord = serde_json::from_str(&text).unwrap();
        let rebuilt = record.build(tolerance()).unwrap();
        assert_eq!(rebuilt.as_any().downcast_ref::<Torus>(), Some(&original));
    }
}
