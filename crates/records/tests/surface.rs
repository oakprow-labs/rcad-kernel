//! Behavioural tests for the record of `NurbsSurface`: its two knot vectors,
//! its net and its weights come back bit for bit, in the order the
//! constructor takes them, with `v` running fastest.
//!
//! Expected values are the input arrays written in the tests, never a result
//! of the code.

use geometry::{Point3, Surface};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsError, NurbsSurface};
use rcad_records::{KnotVectorRecord, RecordError, SurfaceRecord};
use std::sync::Arc;

/// A surface as the test writes it: plain arrays.
struct Input {
    u_degree: usize,
    u_knots: Vec<f64>,
    v_degree: usize,
    v_knots: Vec<f64>,
    points: Vec<[f64; 3]>,
    weights: Vec<f64>,
}

/// Coordinates that are hard to keep: signed zero, tiny, huge, inexact.
const PALETTE: [f64; 8] = [
    -0.0,
    1e-300,
    -1e300,
    0.1,
    1.0 / 3.0,
    -2.5,
    f64::MIN_POSITIVE,
    7.0,
];

const WEIGHTS: [f64; 5] = [5e-324, f64::MAX, 1.0 / 3.0, 2.225073858507201e-308, 0.1];

/// Control points that all differ, so that a swapped order shows.
fn distinct_points(count: usize) -> Vec<[f64; 3]> {
    (0..count)
        .map(|k| {
            [
                k as f64 + 0.1,
                PALETTE[k % PALETTE.len()],
                PALETTE[(3 * k + 1) % PALETTE.len()],
            ]
        })
        .collect()
}

/// Degrees (2, 1) and a 5 by 3 net, with awkward knots in `u`.
fn awkward() -> Input {
    Input {
        u_degree: 2,
        u_knots: vec![-0.0, -0.0, 0.0, 0.25, 0.1 + 0.2, 1.7, 1.7, 1.7],
        v_degree: 1,
        v_knots: vec![0.0, 0.0, 0.5, 1.0, 1.0],
        points: distinct_points(15),
        weights: (0..15).map(|k| WEIGHTS[k % 5]).collect(),
    }
}

/// Degrees (1, 1) and a 2 by 2 net.
fn smallest() -> Input {
    Input {
        u_degree: 1,
        u_knots: vec![0.0, 0.0, 2.0, 2.0],
        v_degree: 1,
        v_knots: vec![-1.0, -1.0, 4.0, 4.0],
        points: distinct_points(4),
        weights: vec![0.1, 4.0, 1.0, 2.0],
    }
}

/// Degrees (25, 2): the highest degree, with the fewest knots for it.
fn highest() -> Input {
    let mut u_knots = vec![-3.0; 26];
    u_knots.extend(vec![0.1 + 0.2; 26]);
    Input {
        u_degree: 25,
        u_knots,
        v_degree: 2,
        v_knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        points: distinct_points(78),
        weights: (0..78).map(|k| 0.5 + k as f64 / 7.0).collect(),
    }
}

fn inputs() -> Vec<Input> {
    vec![awkward(), smallest(), highest()]
}

impl Input {
    fn net(&self) -> Vec<Point3> {
        self.points
            .iter()
            .map(|c| Point3::new(c[0], c[1], c[2]))
            .collect()
    }

    fn surface(&self) -> NurbsSurface {
        NurbsSurface::new(
            KnotVector::new(self.u_degree, self.u_knots.clone()).unwrap(),
            KnotVector::new(self.v_degree, self.v_knots.clone()).unwrap(),
            self.net(),
            self.weights.clone(),
        )
        .unwrap()
    }

    fn record(&self) -> SurfaceRecord {
        SurfaceRecord::NurbsSurface {
            u_knots: KnotVectorRecord {
                degree: self.u_degree,
                values: self.u_knots.clone(),
            },
            v_knots: KnotVectorRecord {
                degree: self.v_degree,
                values: self.v_knots.clone(),
            },
            control_points: self.net(),
            weights: self.weights.clone(),
        }
    }
}

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

fn point_bits(points: &[Point3]) -> Vec<[u64; 3]> {
    points
        .iter()
        .map(|p| [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()])
        .collect()
}

fn given_bits(points: &[[f64; 3]]) -> Vec<[u64; 3]> {
    points.iter().map(|c| c.map(f64::to_bits)).collect()
}

/// `surface` has the input's knots, points and weights, bit for bit.
fn assert_is(surface: &NurbsSurface, input: &Input) {
    assert_eq!(surface.u_knots().degree(), input.u_degree);
    assert_eq!(surface.v_knots().degree(), input.v_degree);
    assert_eq!(bits(surface.u_knots().as_slice()), bits(&input.u_knots));
    assert_eq!(bits(surface.v_knots().as_slice()), bits(&input.v_knots));
    assert_eq!(
        point_bits(surface.control_points()),
        given_bits(&input.points)
    );
    assert_eq!(bits(surface.weights()), bits(&input.weights));
}

/// The fields of `record` are the input's, bit for bit.
fn assert_record_is(record: &SurfaceRecord, input: &Input) {
    let SurfaceRecord::NurbsSurface {
        u_knots,
        v_knots,
        control_points,
        weights,
    } = record
    else {
        panic!("not a spline record: {record:?}");
    };
    assert_eq!(u_knots.degree, input.u_degree);
    assert_eq!(v_knots.degree, input.v_degree);
    assert_eq!(bits(&u_knots.values), bits(&input.u_knots));
    assert_eq!(bits(&v_knots.values), bits(&input.v_knots));
    assert_eq!(point_bits(control_points), given_bits(&input.points));
    assert_eq!(bits(weights), bits(&input.weights));
}

fn rebuilt(record: &SurfaceRecord) -> Result<Arc<dyn Surface + Send + Sync>, RecordError> {
    record.build(tolerance())
}

fn built_surface(record: &SurfaceRecord) -> NurbsSurface {
    let built = rebuilt(record).unwrap();
    built
        .as_any()
        .downcast_ref::<NurbsSurface>()
        .expect("built a spline")
        .clone()
}

// Rebuilt bit for bit.

#[test]
fn a_nurbs_surface_rebuilds_bit_for_bit() {
    for input in inputs() {
        let record = SurfaceRecord::of(&input.surface()).expect("a spline has a record");
        assert_is(&built_surface(&record), &input);
    }
}

#[test]
fn a_nurbs_surface_is_recognised_behind_a_surface_object() {
    for input in inputs() {
        let object: Arc<dyn Surface + Send + Sync> = Arc::new(input.surface());
        let record = SurfaceRecord::of(&*object).expect("a spline has a record");
        assert_record_is(&record, &input);
        assert_eq!(record, input.record());
    }
}

// Refused as the constructor refuses.

/// The error of the awkward record after `change`.
fn error_after(change: impl Fn(&mut SurfaceRecord)) -> Option<NurbsError> {
    let mut record = awkward().record();
    change(&mut record);
    match rebuilt(&record).err()? {
        RecordError::Nurbs(error) => Some(error),
        other => panic!("expected a spline error, got {other:?}"),
    }
}

fn parts(record: &mut SurfaceRecord) -> (&mut KnotVectorRecord, &mut KnotVectorRecord) {
    match record {
        SurfaceRecord::NurbsSurface {
            u_knots, v_knots, ..
        } => (u_knots, v_knots),
        other => panic!("not a spline record: {other:?}"),
    }
}

fn lists(record: &mut SurfaceRecord) -> (&mut Vec<Point3>, &mut Vec<f64>) {
    match record {
        SurfaceRecord::NurbsSurface {
            control_points,
            weights,
            ..
        } => (control_points, weights),
        other => panic!("not a spline record: {other:?}"),
    }
}

#[test]
fn a_net_of_the_wrong_size_is_refused() {
    // The net is 5 by 3: 15.
    assert_eq!(error_after(|_| {}), None);
    for found in [14, 16] {
        assert_eq!(
            error_after(|r| {
                let (points, _) = lists(r);
                points.resize(found, Point3::new(0.0, 0.0, 0.0));
            }),
            Some(NurbsError::ControlPointCountMismatch {
                expected: 15,
                found
            })
        );
        assert_eq!(
            error_after(|r| lists(r).1.resize(found, 1.0)),
            Some(NurbsError::WeightCountMismatch {
                expected: 15,
                found
            })
        );
    }
}

#[test]
fn a_bad_weight_or_point_is_named_by_its_index() {
    assert_eq!(
        error_after(|r| lists(r).1[7] = 0.0),
        Some(NurbsError::InvalidWeight {
            index: 7,
            weight: 0.0
        })
    );
    assert_eq!(
        error_after(|r| lists(r).0[11].z = f64::NAN),
        Some(NurbsError::NonFinitePoint { index: 11 })
    );
}

#[test]
fn bad_knots_are_refused_in_u_before_v() {
    assert_eq!(
        error_after(|r| parts(r).0.degree = 0),
        Some(NurbsError::InvalidDegree { degree: 0 })
    );
    assert_eq!(
        error_after(|r| parts(r).1.degree = 26),
        Some(NurbsError::InvalidDegree { degree: 26 })
    );
    // Both bad: the error of `u`.
    assert_eq!(
        error_after(|r| {
            let (u, v) = parts(r);
            u.degree = 0;
            v.degree = 26;
        }),
        Some(NurbsError::InvalidDegree { degree: 0 })
    );
    // Bad knots before a bad count and a bad weight.
    assert_eq!(
        error_after(|r| {
            parts(r).1.degree = 26;
            lists(r).0.truncate(14);
            lists(r).1[0] = 0.0;
        }),
        Some(NurbsError::InvalidDegree { degree: 26 })
    );
}

#[test]
fn unclamped_knots_are_refused_not_clamped() {
    assert_eq!(
        error_after(|r| parts(r).0.values = vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]),
        Some(NurbsError::NotClamped)
    );
}

#[test]
fn the_tolerance_does_not_matter() {
    let mut input = smallest();
    input.u_knots = vec![0.0, 0.0, 1e-9, 1e-9];
    let record = input.record();
    for linear in [Tolerance::default().linear(), 1.0] {
        let tolerance = Tolerance::new(linear, Tolerance::default().angular()).unwrap();
        assert_is(
            record
                .build(tolerance)
                .unwrap()
                .as_any()
                .downcast_ref()
                .unwrap(),
            &input,
        );
    }
}

// The order of the net.

#[test]
fn a_net_of_3_by_5_is_not_the_net_of_5_by_3() {
    let wide = awkward();
    // The same lists of 15 points and weights, with the knots exchanged.
    let tall = Input {
        u_degree: wide.v_degree,
        u_knots: wide.v_knots.clone(),
        v_degree: wide.u_degree,
        v_knots: wide.u_knots.clone(),
        points: wide.points.clone(),
        weights: wide.weights.clone(),
    };
    // Only the product of the counts is checked, so both build.
    let (a, b) = (built_surface(&wide.record()), built_surface(&tall.record()));
    assert_ne!(a, b);
    assert_ne!(wide.record(), tall.record());
    assert_eq!(a.u_knots().control_point_count(), 5);
    assert_eq!(b.u_knots().control_point_count(), 3);
    // The record says which is which.
    assert_record_is(&SurfaceRecord::of(&a).unwrap(), &wide);
    assert_record_is(&SurfaceRecord::of(&b).unwrap(), &tall);
}

// JSON.

#[cfg(feature = "serde")]
mod json {
    use super::*;

    fn text(record: &SurfaceRecord) -> String {
        serde_json::to_string(record).unwrap()
    }

    #[test]
    fn a_nurbs_surface_survives_json_bit_for_bit() {
        for input in inputs() {
            let read: SurfaceRecord = serde_json::from_str(&text(&input.record())).unwrap();
            assert_record_is(&read, &input);
            assert_is(&built_surface(&read), &input);
        }
    }

    const SURFACE: &str = r#"{"kind":"NurbsSurface","u_knots":{"degree":1,"values":[0.0,0.0,2.0,2.0]},"v_knots":{"degree":1,"values":[0.0,0.0,1.0,1.0]},"control_points":[{"x":0.0,"y":0.0,"z":0.0},{"x":0.0,"y":1.0,"z":0.0},{"x":2.0,"y":0.0,"z":0.0},{"x":2.0,"y":1.0,"z":0.0}],"weights":[1.0,1.0,1.0,1.0]}"#;

    /// The surface of `SURFACE`: `v` runs fastest.
    fn unit_patch() -> SurfaceRecord {
        Input {
            u_degree: 1,
            u_knots: vec![0.0, 0.0, 2.0, 2.0],
            v_degree: 1,
            v_knots: vec![0.0, 0.0, 1.0, 1.0],
            points: vec![
                [0.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [2.0, 0.0, 0.0],
                [2.0, 1.0, 0.0],
            ],
            weights: vec![1.0; 4],
        }
        .record()
    }

    #[test]
    fn the_json_of_a_nurbs_surface_is_fixed() {
        let record = unit_patch();
        assert_eq!(text(&record), SURFACE);
        assert_eq!(
            serde_json::from_str::<SurfaceRecord>(SURFACE).unwrap(),
            record
        );
    }

    #[test]
    fn integers_read_as_reals() {
        let text = r#"{"kind":"NurbsSurface","u_knots":{"degree":1,"values":[0,0,2,2]},"v_knots":{"degree":1,"values":[0,0,1,1]},"control_points":[{"x":0,"y":0,"z":0},{"x":0,"y":1,"z":0},{"x":2,"y":0,"z":0},{"x":2,"y":1,"z":0}],"weights":[1,1,1,1]}"#;
        assert_eq!(
            serde_json::from_str::<SurfaceRecord>(text).unwrap(),
            unit_patch()
        );
    }

    #[test]
    fn json_that_is_not_a_surface_record_is_not_read() {
        let bad = [
            SURFACE.replace(r#""degree":1"#, r#""degree":-1"#),
            SURFACE.replace(r#""degree":1"#, r#""degree":1.5"#),
            SURFACE.replace(r#","weights":[1.0,1.0,1.0,1.0]"#, ""),
            SURFACE.replace(r#""u_knots""#, r#""knots""#),
            SURFACE.replace("NurbsSurface", "NoSuchSurface"),
            SURFACE.replace(
                r#""weights":[1.0,1.0,1.0,1.0]"#,
                r#""weights":[1.0,null,1.0,1.0]"#,
            ),
        ];
        for text in bad {
            assert!(
                serde_json::from_str::<SurfaceRecord>(&text).is_err(),
                "{text} was read"
            );
        }
    }
}
