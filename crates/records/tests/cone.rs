//! Behavioural tests for the record of a `Cone`.

use geometry::{Cone, Frame, GeometryError, ParameterRange, Point3, Surface, Vector3};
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

fn cone() -> Cone {
    Cone::new(
        frame(),
        2.5,
        0.6,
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

fn cone_record(radius: f64, half_angle: f64) -> SurfaceRecord {
    SurfaceRecord::Cone {
        frame: frame_record(),
        radius,
        half_angle,
        u_domain: RangeRecord {
            start: 0.0,
            end: TAU,
        },
        v_domain: RangeRecord {
            start: 0.0,
            end: 1.0,
        },
    }
}

#[test]
fn a_record_of_a_cone_names_what_built_it() {
    let Some(SurfaceRecord::Cone {
        frame: f,
        radius,
        half_angle,
        u_domain,
        v_domain,
    }) = SurfaceRecord::of(&cone())
    else {
        panic!("a cone has a cone record");
    };
    assert_eq!(radius, 2.5);
    assert_eq!(half_angle, 0.6);
    assert_eq!((u_domain.start, u_domain.end), (0.5, 4.0));
    assert_eq!((v_domain.start, v_domain.end), (-1.0, 3.0));
    assert_eq!(f, FrameRecord::from(cone().frame()));
}

#[test]
fn a_cone_rebuilds_from_its_record() {
    let original = cone();
    let record = SurfaceRecord::of(&original).unwrap();
    let rebuilt = record.build(tolerance()).unwrap();
    assert_eq!(
        (rebuilt.u_domain(), rebuilt.v_domain()),
        (original.u_domain(), original.v_domain())
    );
    let again = rebuilt.as_any().downcast_ref::<Cone>().unwrap();
    assert_eq!(again.radius(), 2.5);
    assert_eq!(again.half_angle(), 0.6);
    for i in 0..=8 {
        for j in 0..=8 {
            let u = 0.5 + 3.5 * f64::from(i) / 8.0;
            let v = -1.0 + 4.0 * f64::from(j) / 8.0;
            let gap = original.evaluate(u.min(4.0), v.min(3.0)).unwrap()
                - rebuilt.evaluate(u.min(4.0), v.min(3.0)).unwrap();
            assert!(tolerance().is_zero(gap.length()), "({u}, {v})");
        }
    }
}

#[test]
fn a_cone_behind_a_trait_object_is_recognised() {
    let surface: Arc<dyn Surface + Send + Sync> = Arc::new(cone());
    assert!(matches!(
        SurfaceRecord::of(&*surface),
        Some(SurfaceRecord::Cone { .. })
    ));
}

#[test]
fn a_cone_record_breaking_a_constructor_rule_is_refused() {
    let error = |record: SurfaceRecord| record.build(tolerance()).err();
    assert_eq!(
        error(cone_record(1.0, 0.0)),
        Some(RecordError::Geometry(GeometryError::ConeIsCylinder {
            half_angle: 0.0
        }))
    );
    assert_eq!(
        error(cone_record(1.0, FRAC_PI_2)),
        Some(RecordError::Geometry(GeometryError::ConeIsPlane {
            half_angle: FRAC_PI_2
        }))
    );
    assert_eq!(
        error(cone_record(1.0, -1.0)),
        Some(RecordError::Geometry(GeometryError::InvalidHalfAngle {
            half_angle: -1.0
        }))
    );
    assert!(matches!(
        error(cone_record(-1.0, 0.5)),
        Some(RecordError::Geometry(GeometryError::InvalidRadius { .. }))
    ));
}

#[test]
fn a_cone_record_is_built_frame_first_then_domains_then_shape() {
    let bad_frame = FrameRecord {
        z_axis: Vector3::new(1.0, 0.0, 0.0),
        ..frame_record()
    };
    let nan = RangeRecord {
        start: 0.0,
        end: f64::NAN,
    };
    let ok = RangeRecord {
        start: 0.0,
        end: 1.0,
    };
    // A bad frame comes before a bad range and a bad half-angle.
    let record = SurfaceRecord::Cone {
        frame: bad_frame,
        radius: 1.0,
        half_angle: 0.0,
        u_domain: nan,
        v_domain: ok,
    };
    assert_eq!(
        record.build(tolerance()).err(),
        Some(RecordError::Geometry(GeometryError::ParallelAxes))
    );
    // A bad range comes before a bad half-angle.
    let record = SurfaceRecord::Cone {
        frame: frame_record(),
        radius: 1.0,
        half_angle: 0.0,
        u_domain: nan,
        v_domain: ok,
    };
    assert!(matches!(
        record.build(tolerance()).err(),
        Some(RecordError::Geometry(
            GeometryError::InvalidParameterRange { .. }
        ))
    ));
}

#[test]
fn a_cone_record_is_judged_with_the_tolerance_it_is_built_with() {
    // A half-angle of 0.1 rad is a cone to the default tolerance and a
    // cylinder to one with an angular tolerance of 0.2.
    let loose = Tolerance::new(1e-5, 0.2).unwrap();
    let record = cone_record(1.0, 0.1);
    assert!(record.build(tolerance()).is_ok());
    assert_eq!(
        record.build(loose).err(),
        Some(RecordError::Geometry(GeometryError::ConeIsCylinder {
            half_angle: 0.1
        }))
    );
}

#[cfg(feature = "serde")]
mod json {
    use super::*;

    fn round_trip(record: &SurfaceRecord) -> SurfaceRecord {
        let text = serde_json::to_string(record).unwrap();
        serde_json::from_str(&text).unwrap()
    }

    #[test]
    fn a_cone_record_survives_json_exactly() {
        let frame = FrameRecord {
            origin: Point3::new(0.1, -0.0, 1e-300),
            z_axis: Vector3::new(1.0 / 3.0, f64::MIN_POSITIVE, 1.0),
            x_axis: Vector3::new(1.0, 0.0, 0.0),
        };
        let domain = RangeRecord {
            start: -0.3,
            end: TAU,
        };
        for (radius, half_angle) in [(1e-3, 0.1_f64.next_up()), (0.0, FRAC_PI_2 - 1e-9)] {
            let record = SurfaceRecord::Cone {
                frame,
                radius,
                half_angle,
                u_domain: domain,
                v_domain: domain,
            };
            assert_eq!(round_trip(&record), record);
        }
    }

    #[test]
    fn a_cone_record_names_its_kind_and_keeps_its_fields_in_order() {
        let text = serde_json::to_string(&cone_record(2.0, 0.5)).unwrap();
        assert!(text.starts_with(r#"{"kind":"Cone","frame":{"#), "{text}");
        let at = |key: &str| text.find(key).unwrap_or_else(|| panic!("{key} in {text}"));
        assert!(at(r#""radius":2.0"#) < at(r#""half_angle":0.5"#));
        assert!(at(r#""half_angle""#) < at(r#""u_domain""#));
        assert!(at(r#""u_domain""#) < at(r#""v_domain""#));
    }

    #[test]
    fn a_cone_record_reads_from_text_written_by_hand() {
        let text = r#"{"kind":"Cone",
            "frame":{"origin":{"x":0.0,"y":0.0,"z":0.0},
                     "z_axis":{"x":0.0,"y":0.0,"z":1.0},
                     "x_axis":{"x":1.0,"y":0.0,"z":0.0}},
            "radius":2.0,"half_angle":0.5,
            "u_domain":{"start":0.0,"end":6.283185307179586},
            "v_domain":{"start":0.0,"end":1.0}}"#;
        let record: SurfaceRecord = serde_json::from_str(text).unwrap();
        assert_eq!(record, cone_record(2.0, 0.5));
    }
}
