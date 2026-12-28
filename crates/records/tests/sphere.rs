//! Behavioural tests for the record of a `Sphere`: the round trip, the order
//! in which a record is checked on rebuilding, and the tolerance it is
//! judged with.

use geometry::{Frame, GeometryError, ParameterRange, Point3, Sphere, Surface, Vector3};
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

fn sphere() -> Sphere {
    Sphere::new(frame(), 2.5, range(0.5, 4.0), range(-1.0, 0.7), tolerance()).unwrap()
}

fn frame_record() -> FrameRecord {
    FrameRecord {
        origin: Point3::new(0.0, 0.0, 0.0),
        z_axis: Vector3::new(0.0, 0.0, 1.0),
        x_axis: Vector3::new(1.0, 0.0, 0.0),
    }
}

fn whole_u() -> RangeRecord {
    RangeRecord {
        start: 0.0,
        end: TAU,
    }
}

fn whole_v() -> RangeRecord {
    RangeRecord {
        start: -FRAC_PI_2,
        end: FRAC_PI_2,
    }
}

fn sphere_record(radius: f64) -> SurfaceRecord {
    SurfaceRecord::Sphere {
        frame: frame_record(),
        radius,
        u_domain: whole_u(),
        v_domain: whole_v(),
    }
}

fn error(record: SurfaceRecord, tolerance: Tolerance) -> Option<RecordError> {
    record.build(tolerance).err()
}

#[test]
fn a_record_of_a_sphere_names_what_built_it() {
    let Some(SurfaceRecord::Sphere {
        frame: f,
        radius,
        u_domain,
        v_domain,
    }) = SurfaceRecord::of(&sphere())
    else {
        panic!("a sphere has a sphere record");
    };
    assert_eq!(radius, 2.5);
    assert_eq!((u_domain.start, u_domain.end), (0.5, 4.0));
    assert_eq!((v_domain.start, v_domain.end), (-1.0, 0.7));
    assert_eq!(f, FrameRecord::from(sphere().frame()));
}

#[test]
fn a_sphere_behind_a_trait_object_is_recognised() {
    let surface: Arc<dyn Surface + Send + Sync> = Arc::new(sphere());
    assert!(matches!(
        SurfaceRecord::of(&*surface),
        Some(SurfaceRecord::Sphere { .. })
    ));
}

#[test]
fn a_sphere_rebuilds_equal_from_its_record() {
    let original = sphere();
    let rebuilt = SurfaceRecord::of(&original)
        .unwrap()
        .build(tolerance())
        .unwrap();
    let again = rebuilt.as_any().downcast_ref::<Sphere>().unwrap();
    assert_eq!(*again, original);
    assert_eq!(again.radius(), 2.5);
}

#[test]
fn a_whole_sphere_rebuilds_equal() {
    let original = Sphere::new(
        frame(),
        2.0,
        ParameterRange::FULL_TURN,
        range(-FRAC_PI_2, FRAC_PI_2),
        tolerance(),
    )
    .unwrap();
    let rebuilt = SurfaceRecord::of(&original)
        .unwrap()
        .build(tolerance())
        .unwrap();
    assert_eq!(rebuilt.as_any().downcast_ref::<Sphere>(), Some(&original));
}

#[test]
fn a_sphere_record_is_built_frame_first_then_u_then_v_then_the_shape() {
    let bad_frame = FrameRecord {
        z_axis: Vector3::new(1.0, 0.0, 0.0),
        ..frame_record()
    };
    let bad_u = RangeRecord {
        start: 2.0,
        end: 1.0,
    };
    let bad_v = RangeRecord {
        start: 5.0,
        end: 4.0,
    };
    let record = |frame, u_domain, v_domain, radius| SurfaceRecord::Sphere {
        frame,
        radius,
        u_domain,
        v_domain,
    };
    let bad_frame_error = Some(RecordError::Geometry(GeometryError::ParallelAxes));
    let bad_u_error = Some(RecordError::Geometry(
        GeometryError::InvalidParameterRange {
            start: 2.0,
            end: 1.0,
        },
    ));
    let bad_v_error = Some(RecordError::Geometry(
        GeometryError::InvalidParameterRange {
            start: 5.0,
            end: 4.0,
        },
    ));
    // Each alone, so that none of the orderings below is vacuous.
    assert_eq!(
        error(record(bad_frame, whole_u(), whole_v(), 1.0), tolerance()),
        bad_frame_error
    );
    assert_eq!(
        error(record(frame_record(), bad_u, whole_v(), 1.0), tolerance()),
        bad_u_error
    );
    assert_eq!(
        error(record(frame_record(), whole_u(), bad_v, 1.0), tolerance()),
        bad_v_error
    );
    // Frame before u, v and shape.
    assert_eq!(
        error(record(bad_frame, bad_u, bad_v, -1.0), tolerance()),
        bad_frame_error
    );
    // u before v and shape.
    assert_eq!(
        error(record(frame_record(), bad_u, bad_v, -1.0), tolerance()),
        bad_u_error
    );
    // v before the shape: a latitude past the pole is a shape rule, and does
    // not come before a bad v range.
    assert_eq!(
        error(record(frame_record(), whole_u(), bad_v, -1.0), tolerance()),
        bad_v_error
    );
    // And the shape's own rules report as the constructor does.
    assert!(matches!(
        error(
            record(frame_record(), whole_u(), whole_v(), -1.0),
            tolerance()
        ),
        Some(RecordError::Geometry(GeometryError::InvalidRadius { .. }))
    ));
    let past_pole = RangeRecord {
        start: 0.0,
        end: FRAC_PI_2.next_up(),
    };
    assert!(matches!(
        error(
            record(frame_record(), whole_u(), past_pole, 1.0),
            tolerance()
        ),
        Some(RecordError::Geometry(
            GeometryError::LatitudeOutOfRange { .. }
        ))
    ));
}

#[test]
fn a_sphere_record_is_refused_at_the_tolerance_it_is_built_with() {
    // The radius is refused when it is at or below the linear tolerance: `<=`.
    let record = sphere_record(1e-3);
    let at = |linear: f64| Tolerance::new(linear, tolerance().angular()).unwrap();
    assert!(record.build(tolerance()).is_ok());
    assert!(record.build(at(1e-3)).is_err());
    assert!(record.build(at(1e-3_f64.next_down())).is_ok());
    assert!(record.build(at(1e-3_f64.next_up())).is_err());
}

#[test]
fn a_sphere_record_with_its_widest_circle_at_the_tolerance_is_refused() {
    // On a band above the equator the widest circle is R cos(v) at the lower
    // end; the rule is `<=`, as in the constructor.
    let band = |tolerance: f64| {
        let record = SurfaceRecord::Sphere {
            frame: frame_record(),
            radius: 1.0,
            u_domain: whole_u(),
            v_domain: RangeRecord {
                start: 0.2,
                end: 1.5,
            },
        };
        let tolerance = Tolerance::new(tolerance, Tolerance::default().angular()).unwrap();
        record.build(tolerance)
    };
    let widest = 0.2_f64.cos();
    assert!(band(widest.next_down()).is_ok());
    for linear in [widest, widest.next_up()] {
        assert!(matches!(
            band(linear),
            Err(RecordError::Geometry(
                GeometryError::ExtentBelowTolerance { .. }
            ))
        ));
    }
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
        let SurfaceRecord::Sphere {
            frame,
            radius,
            u_domain,
            v_domain,
        } = record
        else {
            panic!("a sphere record");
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
            *radius,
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
    fn a_sphere_record_survives_json_exactly() {
        let frame = FrameRecord {
            origin: Point3::new(0.1, -0.0, 1e-300),
            z_axis: Vector3::new(1.0 / 3.0, f64::MIN_POSITIVE, 1.0),
            x_axis: Vector3::new(1.0, 0.0, 0.0),
        };
        let domain = RangeRecord {
            start: -FRAC_PI_2 - 1e-9,
            end: TAU,
        };
        for radius in [-0.0, 1e-300, 3.0_f64.next_up(), 0.1, f64::MAX] {
            for (u_domain, v_domain) in [(domain, domain), (whole_u(), domain), (domain, whole_v())]
            {
                let record = SurfaceRecord::Sphere {
                    frame,
                    radius,
                    u_domain,
                    v_domain,
                };
                let back = round_trip(&record);
                assert_eq!(back, record);
                assert_eq!(bits(&back), bits(&record), "{radius}");
            }
        }
    }

    #[test]
    fn a_sphere_record_names_its_kind_and_keeps_its_fields_in_order() {
        let text = serde_json::to_string(&sphere_record(2.0)).unwrap();
        assert!(text.starts_with(r#"{"kind":"Sphere","frame":{"#), "{text}");
        let at = |key: &str| text.find(key).unwrap_or_else(|| panic!("{key} in {text}"));
        assert!(at(r#""frame""#) < at(r#""radius":2.0"#));
        assert!(at(r#""radius""#) < at(r#""u_domain""#));
        assert!(at(r#""u_domain""#) < at(r#""v_domain""#));
    }

    #[test]
    fn a_sphere_record_with_negative_zero_keeps_its_sign_in_the_text() {
        let text = serde_json::to_string(&sphere_record(-0.0)).unwrap();
        assert!(text.contains(r#""radius":-0.0"#), "{text}");
    }

    #[test]
    fn a_sphere_record_reads_from_text_written_by_hand() {
        let text = r#"{"kind":"Sphere",
            "frame":{"origin":{"x":0.0,"y":0.0,"z":0.0},
                     "z_axis":{"x":0.0,"y":0.0,"z":1.0},
                     "x_axis":{"x":1.0,"y":0.0,"z":0.0}},
            "radius":2.0,
            "u_domain":{"start":0.0,"end":6.283185307179586},
            "v_domain":{"start":-1.5707963267948966,"end":1.5707963267948966}}"#;
        let record: SurfaceRecord = serde_json::from_str(text).unwrap();
        assert_eq!(record, sphere_record(2.0));
    }

    #[test]
    fn a_sphere_rebuilt_from_json_is_equal() {
        let original = sphere();
        let text = serde_json::to_string(&SurfaceRecord::of(&original).unwrap()).unwrap();
        let record: SurfaceRecord = serde_json::from_str(&text).unwrap();
        let rebuilt = record.build(tolerance()).unwrap();
        assert_eq!(rebuilt.as_any().downcast_ref::<Sphere>(), Some(&original));
    }
}
