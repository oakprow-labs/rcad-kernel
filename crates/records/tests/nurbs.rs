//! Behavioural tests for the records of splines: `NurbsCurve` and
//! `NurbsCurve2` are saved with their knots, points and weights, and come
//! back bit for bit.
//!
//! Both shapes go through the same tests, by the `Kind` trait. Expected values
//! are the input arrays written in the tests, never a result of the code.

use geometry::{Curve, Curve2, GeometryError, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, MAX_KNOT, NurbsCurve, NurbsCurve2, NurbsError};
use rcad_records::{Curve2Record, CurveRecord, KnotVectorRecord, RangeRecord, RecordError};
use std::fmt::Debug;
use std::sync::Arc;

/// What differs between a curve and a p-curve.
trait Kind {
    type Point: Copy + Debug;
    type Spline: 'static;
    type Rec: Clone + PartialEq + Debug;
    type Dyn: ?Sized;
    const N: usize;

    fn point(c: &[f64]) -> Self::Point;
    fn coords(p: &Self::Point) -> Vec<f64>;
    fn spline(
        knots: KnotVector,
        points: Vec<Self::Point>,
        weights: Vec<f64>,
    ) -> Result<Self::Spline, NurbsError>;
    /// Degree, knots, coordinates of the points, weights.
    fn parts(s: &Self::Spline) -> (usize, Vec<f64>, Vec<Vec<f64>>, Vec<f64>);
    fn record(k: KnotVectorRecord, p: Vec<Self::Point>, w: Vec<f64>) -> Self::Rec;
    /// The knots, points and weights of a spline record, or `None`.
    fn fields(r: &Self::Rec) -> Option<(KnotVectorRecord, Vec<Self::Point>, Vec<f64>)>;
    fn of(s: &Self::Spline) -> Option<Self::Rec>;
    fn of_dyn(s: &Self::Dyn) -> Option<Self::Rec>;
    fn build(r: &Self::Rec, tolerance: Tolerance) -> Result<Arc<Self::Dyn>, RecordError>;
    fn downcast(s: &Self::Dyn) -> Option<&Self::Spline>;
}

struct D3;
struct D2;

impl Kind for D3 {
    type Point = Point3;
    type Spline = NurbsCurve;
    type Rec = CurveRecord;
    type Dyn = dyn Curve + Send + Sync;
    const N: usize = 3;

    fn point(c: &[f64]) -> Point3 {
        Point3::new(c[0], c[1], c[2])
    }
    fn coords(p: &Point3) -> Vec<f64> {
        vec![p.x, p.y, p.z]
    }
    fn spline(k: KnotVector, p: Vec<Point3>, w: Vec<f64>) -> Result<NurbsCurve, NurbsError> {
        NurbsCurve::new(k, p, w)
    }
    fn parts(s: &NurbsCurve) -> (usize, Vec<f64>, Vec<Vec<f64>>, Vec<f64>) {
        (
            s.knots().degree(),
            s.knots().as_slice().to_vec(),
            s.control_points().iter().map(Self::coords).collect(),
            s.weights().to_vec(),
        )
    }
    fn record(
        knots: KnotVectorRecord,
        control_points: Vec<Point3>,
        weights: Vec<f64>,
    ) -> CurveRecord {
        CurveRecord::NurbsCurve {
            knots,
            control_points,
            weights,
        }
    }
    fn fields(r: &CurveRecord) -> Option<(KnotVectorRecord, Vec<Point3>, Vec<f64>)> {
        match r {
            CurveRecord::NurbsCurve {
                knots,
                control_points,
                weights,
            } => Some((knots.clone(), control_points.clone(), weights.clone())),
            _ => None,
        }
    }
    fn of(s: &NurbsCurve) -> Option<CurveRecord> {
        CurveRecord::of(s)
    }
    fn of_dyn(s: &(dyn Curve + Send + Sync)) -> Option<CurveRecord> {
        CurveRecord::of(s)
    }
    fn build(
        r: &CurveRecord,
        tolerance: Tolerance,
    ) -> Result<Arc<dyn Curve + Send + Sync>, RecordError> {
        r.build(tolerance)
    }
    fn downcast(s: &(dyn Curve + Send + Sync)) -> Option<&NurbsCurve> {
        s.as_any().downcast_ref()
    }
}

impl Kind for D2 {
    type Point = Point2;
    type Spline = NurbsCurve2;
    type Rec = Curve2Record;
    type Dyn = dyn Curve2 + Send + Sync;
    const N: usize = 2;

    fn point(c: &[f64]) -> Point2 {
        Point2::new(c[0], c[1])
    }
    fn coords(p: &Point2) -> Vec<f64> {
        vec![p.u, p.v]
    }
    fn spline(k: KnotVector, p: Vec<Point2>, w: Vec<f64>) -> Result<NurbsCurve2, NurbsError> {
        NurbsCurve2::new(k, p, w)
    }
    fn parts(s: &NurbsCurve2) -> (usize, Vec<f64>, Vec<Vec<f64>>, Vec<f64>) {
        (
            s.knots().degree(),
            s.knots().as_slice().to_vec(),
            s.control_points().iter().map(Self::coords).collect(),
            s.weights().to_vec(),
        )
    }
    fn record(
        knots: KnotVectorRecord,
        control_points: Vec<Point2>,
        weights: Vec<f64>,
    ) -> Curve2Record {
        Curve2Record::NurbsCurve2 {
            knots,
            control_points,
            weights,
        }
    }
    fn fields(r: &Curve2Record) -> Option<(KnotVectorRecord, Vec<Point2>, Vec<f64>)> {
        match r {
            Curve2Record::NurbsCurve2 {
                knots,
                control_points,
                weights,
            } => Some((knots.clone(), control_points.clone(), weights.clone())),
            _ => None,
        }
    }
    fn of(s: &NurbsCurve2) -> Option<Curve2Record> {
        Curve2Record::of(s)
    }
    fn of_dyn(s: &(dyn Curve2 + Send + Sync)) -> Option<Curve2Record> {
        Curve2Record::of(s)
    }
    fn build(
        r: &Curve2Record,
        tolerance: Tolerance,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, RecordError> {
        r.build(tolerance)
    }
    fn downcast(s: &(dyn Curve2 + Send + Sync)) -> Option<&NurbsCurve2> {
        s.as_any().downcast_ref()
    }
}

fn tolerance() -> Tolerance {
    Tolerance::default()
}

/// A spline as the test writes it: plain arrays.
struct Input {
    degree: usize,
    knots: Vec<f64>,
    points: Vec<Vec<f64>>,
    weights: Vec<f64>,
}

impl Input {
    fn points<K: Kind>(&self) -> Vec<K::Point> {
        self.points.iter().map(|c| K::point(c)).collect()
    }

    fn spline<K: Kind>(&self) -> K::Spline {
        let knots = KnotVector::new(self.degree, self.knots.clone()).unwrap();
        K::spline(knots, self.points::<K>(), self.weights.clone()).unwrap()
    }

    fn record<K: Kind>(&self) -> K::Rec {
        let knots = KnotVectorRecord {
            degree: self.degree,
            values: self.knots.clone(),
        };
        K::record(knots, self.points::<K>(), self.weights.clone())
    }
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

fn awkward_points(count: usize, n: usize) -> Vec<Vec<f64>> {
    (0..count)
        .map(|i| {
            (0..n)
                .map(|j| PALETTE[(i * n + j) % PALETTE.len()])
                .collect()
        })
        .collect()
}

/// Degree 2, with signed zeros, an inexact knot and weights from the
/// smallest subnormal to the largest finite number.
fn awkward(n: usize) -> Input {
    Input {
        degree: 2,
        knots: vec![-0.0, -0.0, 0.0, 0.25, 0.1 + 0.2, 1.7, 1.7, 1.7],
        points: awkward_points(5, n),
        weights: vec![5e-324, f64::MAX, 1.0 / 3.0, 2.225073858507201e-308, 0.1],
    }
}

/// Degree 1 with the fewest knots: one segment.
fn linear(n: usize) -> Input {
    Input {
        degree: 1,
        knots: vec![0.0, 0.0, 2.0, 2.0],
        points: awkward_points(2, n),
        weights: vec![0.1, 4.0],
    }
}

/// The highest degree, with the fewest knots for it: 26 points.
fn highest(n: usize) -> Input {
    let mut knots = vec![-3.0; 26];
    knots.extend(vec![0.1 + 0.2; 26]);
    Input {
        degree: 25,
        knots,
        points: awkward_points(26, n),
        weights: (0..26).map(|i| 0.5 + i as f64 / 7.0).collect(),
    }
}

fn inputs(n: usize) -> Vec<Input> {
    vec![awkward(n), linear(n), highest(n)]
}

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

fn point_bits(points: &[Vec<f64>]) -> Vec<Vec<u64>> {
    points.iter().map(|p| bits(p)).collect()
}

/// `spline` has the input's degree, knots, points and weights, bit for bit.
fn assert_is<K: Kind>(spline: &K::Spline, input: &Input) {
    let (degree, knots, points, weights) = K::parts(spline);
    assert_eq!(degree, input.degree);
    assert_eq!(bits(&knots), bits(&input.knots));
    assert_eq!(point_bits(&points), point_bits(&input.points));
    assert_eq!(bits(&weights), bits(&input.weights));
}

/// The fields of `record` are the input's, bit for bit.
fn assert_record_is<K: Kind>(record: &K::Rec, input: &Input) {
    let (knots, points, weights) = K::fields(record).expect("a spline record");
    assert_eq!(knots.degree, input.degree);
    assert_eq!(bits(&knots.values), bits(&input.knots));
    let coords: Vec<Vec<f64>> = points.iter().map(K::coords).collect();
    assert_eq!(point_bits(&coords), point_bits(&input.points));
    assert_eq!(bits(&weights), bits(&input.weights));
}

// Rebuilt bit for bit.

fn rebuilds_bit_for_bit<K: Kind>() {
    for input in inputs(K::N) {
        let spline = input.spline::<K>();
        let record = K::of(&spline).expect("a spline has a record");
        let built = K::build(&record, tolerance()).unwrap();
        let again = K::downcast(&built).expect("built a spline");
        assert_is::<K>(again, &input);
    }
}

#[test]
fn a_nurbs_curve_rebuilds_bit_for_bit() {
    rebuilds_bit_for_bit::<D3>();
}

#[test]
fn a_nurbs_curve2_rebuilds_bit_for_bit() {
    rebuilds_bit_for_bit::<D2>();
}

// Recognised behind a trait object.

fn is_recognised_behind_dyn<K: Kind>() {
    for input in inputs(K::N) {
        let boxed: Arc<K::Dyn> = K::build(&input.record::<K>(), tolerance()).unwrap();
        let record = K::of_dyn(&*boxed).expect("a spline behind a trait object has a record");
        assert_record_is::<K>(&record, &input);
    }
}

#[test]
fn a_nurbs_curve_is_recognised_behind_a_curve_object() {
    is_recognised_behind_dyn::<D3>();
}

#[test]
fn a_nurbs_curve2_is_recognised_behind_a_curve2_object() {
    is_recognised_behind_dyn::<D2>();
}

// Refused as the constructors refuse.

/// The error of a valid record, of degree 2 with three points, after `change`.
fn error_after<K: Kind>(
    change: impl Fn(&mut KnotVectorRecord, &mut Vec<K::Point>, &mut Vec<f64>),
) -> Option<NurbsError> {
    let mut knots = KnotVectorRecord {
        degree: 2,
        values: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
    };
    let mut points = vec![K::point(&vec![0.5; K::N]); 3];
    let mut weights = vec![1.0, 2.0, 3.0];
    change(&mut knots, &mut points, &mut weights);
    match K::build(&K::record(knots, points, weights), tolerance()).err()? {
        RecordError::Nurbs(error) => Some(error),
        other => panic!("expected a spline error, got {other:?}"),
    }
}

/// The error of a record on these knots, with as many points and weights as
/// they call for.
fn error_on<K: Kind>(degree: usize, values: &[f64]) -> Option<NurbsError> {
    let count = values.len() - degree - 1;
    error_after::<K>(|k, p, w| {
        k.degree = degree;
        k.values = values.to_vec();
        p.resize(count, p[0]);
        w.resize(count, 1.0);
    })
}

/// `count` times 0, then `count` times 1.
fn two_ends(count: usize) -> Vec<f64> {
    [vec![0.0; count], vec![1.0; count]].concat()
}

/// A point whose last coordinate is NaN.
fn nan_point<K: Kind>() -> K::Point {
    let mut c = vec![0.0; K::N];
    c[K::N - 1] = f64::NAN;
    K::point(&c)
}

fn bad_knots_are_refused<K: Kind>() {
    assert_eq!(error_on::<K>(2, &two_ends(3)), None);
    assert_eq!(
        error_on::<K>(0, &two_ends(1)),
        Some(NurbsError::InvalidDegree { degree: 0 })
    );
    assert_eq!(error_on::<K>(1, &two_ends(2)), None);
    assert_eq!(error_on::<K>(25, &two_ends(26)), None);
    assert_eq!(
        error_on::<K>(26, &two_ends(27)),
        Some(NurbsError::InvalidDegree { degree: 26 })
    );

    let up_to = |m: f64| [0.0, 0.0, 0.0, m, m, m];
    assert_eq!(error_on::<K>(2, &up_to(MAX_KNOT)), None);
    let value = MAX_KNOT.next_up();
    assert_eq!(
        error_on::<K>(2, &up_to(value)),
        Some(NurbsError::KnotOutOfRange { index: 3, value })
    );

    assert_eq!(
        error_on::<K>(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]),
        None
    );
    assert_eq!(
        error_on::<K>(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0]),
        Some(NurbsError::InteriorMultiplicityTooHigh {
            knot: 0.5,
            multiplicity: 3,
            max: 2
        })
    );

    // Unclamped knots are refused, not clamped: that would change the lists.
    assert_eq!(
        error_on::<K>(2, &[0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0]),
        Some(NurbsError::NotClamped)
    );
    // An end that is one ulp from clamped.
    let after = 0.0_f64.next_up();
    assert_eq!(
        error_on::<K>(2, &[0.0, 0.0, after, 1.0, 1.0, 1.0]),
        Some(NurbsError::NotClamped)
    );
}

fn bad_points_and_weights_are_refused<K: Kind>() {
    for found in [2, 4] {
        assert_eq!(
            error_after::<K>(|_, p, _| p.resize(found, p[0])),
            Some(NurbsError::ControlPointCountMismatch { expected: 3, found })
        );
        assert_eq!(
            error_after::<K>(|_, _, w| w.resize(found, 1.0)),
            Some(NurbsError::WeightCountMismatch { expected: 3, found })
        );
    }

    for weight in [5e-324, f64::MAX] {
        assert_eq!(error_after::<K>(|_, _, w| w[1] = weight), None);
    }
    for weight in [0.0, -5e-324, f64::INFINITY] {
        assert_eq!(
            error_after::<K>(|_, _, w| w[1] = weight),
            Some(NurbsError::InvalidWeight { index: 1, weight })
        );
    }

    assert_eq!(
        error_after::<K>(|_, p, _| p[2] = nan_point::<K>()),
        Some(NurbsError::NonFinitePoint { index: 2 })
    );
}

/// The knots are checked first, then the points and weights.
fn bad_knots_are_named_before_the_rest<K: Kind>() {
    assert_eq!(
        error_after::<K>(|k, p, w| {
            k.degree = 0;
            p.truncate(2);
            w[1] = 0.0;
        }),
        Some(NurbsError::InvalidDegree { degree: 0 })
    );
}

#[test]
fn a_nurbs_curve_record_breaking_a_constructor_rule_is_refused() {
    bad_knots_are_refused::<D3>();
    bad_points_and_weights_are_refused::<D3>();
    bad_knots_are_named_before_the_rest::<D3>();
}

#[test]
fn a_nurbs_curve2_record_breaking_a_constructor_rule_is_refused() {
    bad_knots_are_refused::<D2>();
    bad_points_and_weights_are_refused::<D2>();
    bad_knots_are_named_before_the_rest::<D2>();
}

// The tolerance does not matter.

fn a_tiny_spline_builds<K: Kind>() {
    let tiny = Input {
        degree: 1,
        knots: vec![0.0, 0.0, 1.0, 1.0],
        points: vec![vec![0.0; K::N], {
            let mut c = vec![0.0; K::N];
            c[0] = 1e-9;
            c
        }],
        weights: vec![1.0, 1.0],
    };
    let record = tiny.record::<K>();
    for linear in [Tolerance::default().linear(), 1.0] {
        let tolerance = Tolerance::new(linear, Tolerance::default().angular()).unwrap();
        let built = K::build(&record, tolerance).unwrap();
        assert_is::<K>(K::downcast(&built).unwrap(), &tiny);
    }
}

#[test]
fn a_nurbs_curve_one_nanometre_long_builds_at_any_tolerance() {
    a_tiny_spline_builds::<D3>();
}

#[test]
fn a_nurbs_curve2_one_nanometre_long_builds_at_any_tolerance() {
    a_tiny_spline_builds::<D2>();
}

// An analytic shape's error is still itself.

#[test]
fn an_analytic_record_error_is_still_a_geometry_error() {
    let line = CurveRecord::Line {
        origin: Point3::new(0.0, 0.0, 0.0),
        direction: Vector3::new(0.0, 0.0, 0.0),
        domain: RangeRecord {
            start: 0.0,
            end: 1.0,
        },
    };
    assert_eq!(
        line.build(tolerance()).err(),
        Some(RecordError::Geometry(GeometryError::InvalidDirection))
    );
    let line2 = Curve2Record::Line2 {
        origin: Point2::new(0.0, 0.0),
        velocity: Vector2::new(0.0, 0.0),
        domain: RangeRecord {
            start: 0.0,
            end: 1.0,
        },
    };
    assert_eq!(
        line2.build(tolerance()).err(),
        Some(RecordError::Geometry(GeometryError::InvalidDirection))
    );
}

#[test]
fn a_record_error_displays_as_the_error_inside() {
    let geometry = GeometryError::InvalidDirection;
    assert_eq!(
        RecordError::Geometry(geometry).to_string(),
        geometry.to_string()
    );
    let spline = NurbsError::InvalidWeight {
        index: 1,
        weight: 0.0,
    };
    assert_eq!(RecordError::Nurbs(spline).to_string(), spline.to_string());
    assert_eq!(RecordError::from(geometry), RecordError::Geometry(geometry));
    assert_eq!(RecordError::from(spline), RecordError::Nurbs(spline));
    let _: &dyn std::error::Error = &RecordError::Nurbs(spline);
}

#[test]
fn a_knot_vector_record_holds_the_degree_and_every_knot() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let record = KnotVectorRecord::from(&knots);
    assert_eq!(record.degree, 2);
    assert_eq!(
        bits(&record.values),
        bits(&[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0])
    );
}

// JSON.

#[cfg(feature = "serde")]
mod json {
    use super::*;

    fn text<T: serde::Serialize>(record: &T) -> String {
        serde_json::to_string(record).unwrap()
    }

    // Bit for bit through text.
    fn survives_json<K: Kind>()
    where
        K::Rec: serde::Serialize + serde::de::DeserializeOwned,
    {
        for input in inputs(K::N) {
            let record = input.record::<K>();
            let read: K::Rec = serde_json::from_str(&text(&record)).unwrap();
            assert_record_is::<K>(&read, &input);
            let built = K::build(&read, tolerance()).unwrap();
            assert_is::<K>(K::downcast(&built).unwrap(), &input);
        }
    }

    #[test]
    fn a_nurbs_curve_survives_json_bit_for_bit() {
        survives_json::<D3>();
    }

    #[test]
    fn a_nurbs_curve2_survives_json_bit_for_bit() {
        survives_json::<D2>();
    }

    // The layout is fixed.

    const CURVE: &str = r#"{"kind":"NurbsCurve","knots":{"degree":1,"values":[0.0,0.0,2.0,2.0]},"control_points":[{"x":0.0,"y":0.0,"z":0.0},{"x":2.0,"y":0.0,"z":0.0}],"weights":[1.0,1.0]}"#;
    const PCURVE: &str = r#"{"kind":"NurbsCurve2","knots":{"degree":1,"values":[0.0,0.0,2.0,2.0]},"control_points":[{"u":0.0,"v":0.0},{"u":2.0,"v":0.0}],"weights":[1.0,1.0]}"#;

    fn unit_line<K: Kind>() -> K::Rec {
        let mut end = vec![0.0; K::N];
        end[0] = 2.0;
        let input = Input {
            degree: 1,
            knots: vec![0.0, 0.0, 2.0, 2.0],
            points: vec![vec![0.0; K::N], end],
            weights: vec![1.0, 1.0],
        };
        input.record::<K>()
    }

    #[test]
    fn the_json_of_a_nurbs_curve_is_fixed() {
        let record = unit_line::<D3>();
        assert_eq!(text(&record), CURVE);
        assert_eq!(serde_json::from_str::<CurveRecord>(CURVE).unwrap(), record);
    }

    #[test]
    fn the_json_of_a_nurbs_curve2_is_fixed() {
        let record = unit_line::<D2>();
        assert_eq!(text(&record), PCURVE);
        assert_eq!(
            serde_json::from_str::<Curve2Record>(PCURVE).unwrap(),
            record
        );
    }

    #[test]
    fn integers_read_as_reals() {
        let curve = r#"{"kind":"NurbsCurve","knots":{"degree":1,"values":[0,0,2,2]},"control_points":[{"x":0,"y":0,"z":0},{"x":2,"y":0,"z":0}],"weights":[1,1]}"#;
        assert_eq!(
            serde_json::from_str::<CurveRecord>(curve).unwrap(),
            unit_line::<D3>()
        );
        let pcurve = r#"{"kind":"NurbsCurve2","knots":{"degree":1,"values":[0,0,2,2]},"control_points":[{"u":0,"v":0},{"u":2,"v":0}],"weights":[1,1]}"#;
        assert_eq!(
            serde_json::from_str::<Curve2Record>(pcurve).unwrap(),
            unit_line::<D2>()
        );
    }

    // JSON that is not a record.

    #[test]
    fn json_that_is_not_a_spline_record_is_not_read() {
        let bad = [
            CURVE.replace(r#""degree":1"#, r#""degree":-1"#),
            CURVE.replace(r#""degree":1"#, r#""degree":1.5"#),
            CURVE.replace(r#","weights":[1.0,1.0]"#, ""),
            CURVE.replace("NurbsCurve", "NoSuchCurve"),
            CURVE.replace(r#""weights":[1.0,1.0]"#, r#""weights":[1.0,null]"#),
        ];
        for text in bad {
            assert!(
                serde_json::from_str::<CurveRecord>(&text).is_err(),
                "{text} was read"
            );
        }
        let bad = [
            PCURVE.replace(r#""degree":1"#, r#""degree":-1"#),
            PCURVE.replace(r#""degree":1"#, r#""degree":1.5"#),
            PCURVE.replace(r#","weights":[1.0,1.0]"#, ""),
            PCURVE.replace("NurbsCurve2", "NoSuchCurve"),
            PCURVE.replace(r#""weights":[1.0,1.0]"#, r#""weights":[1.0,null]"#),
        ];
        for text in bad {
            assert!(
                serde_json::from_str::<Curve2Record>(&text).is_err(),
                "{text} was read"
            );
        }
    }
}
