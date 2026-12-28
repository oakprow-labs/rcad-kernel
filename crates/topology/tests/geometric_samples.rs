//! S3a: where `Body::validate_geometry` samples an edge, through the public
//! API only, with spy shapes that record every parameter they are evaluated
//! at.
//!
//! The body is the pillow of `geometric_edges.rs`: a square of side 2 mm in
//! the plane `z = 0`, `S(u, v) = (u, v, 0)`, with a face on each side. Side 0
//! runs from `(1, 1)` to `(3, 1)` with parameter `[0, 2]`; its curve or one of
//! its p-curves is replaced by a spy around the honest line.
//!
//! The samples of a piece `[s, e]` are `s + (e - s) * (i / 16)` for
//! `i = 0..=16`, the ends exact. With the pieces used here every sample is an
//! exact binary fraction, so they are compared bit for bit.

use geometry::{
    BoundingBox, Curve, Curve2, Curve2Derivatives, CurveDerivatives, Frame, GeometryError, Line,
    Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, Entity, Face, GeometricError, HalfEdge, Handle, IdSource, Misfit,
    MisfitKind,
};
use std::any::Any;
use std::sync::{Arc, Mutex};

// ---------------------------------------------------------------- spies

/// What a spy does besides recording: report `breaks`, fail at `fail_at`, and
/// move its point by `bump` (in y, or v) at exactly `bump_at`.
#[derive(Default)]
struct Plan {
    breaks: Vec<f64>,
    fail_at: Option<f64>,
    bump_at: Option<f64>,
    bump: f64,
}

/// A p-curve that is a `Line2`, but records where it is evaluated.
struct Spy2 {
    line: Line2,
    plan: Plan,
    log: Arc<Mutex<Vec<f64>>>,
}

impl Curve2 for Spy2 {
    fn domain(&self) -> ParameterRange {
        self.line.domain()
    }
    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.log.lock().unwrap().push(t);
        if self.plan.fail_at == Some(t) {
            return Err(GeometryError::Overflow);
        }
        let p = self.line.evaluate(t)?;
        if self.plan.bump_at == Some(t) {
            return Ok(Point2::new(p.u, p.v + self.plan.bump));
        }
        Ok(p)
    }
    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        self.line.derivatives(t, order)
    }
    fn breaks(&self) -> Vec<f64> {
        self.plan.breaks.clone()
    }
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
    ) -> Result<std::sync::Arc<dyn Curve2 + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// A curve that is a `Line`, but records where it is evaluated.
struct Spy3 {
    line: Line,
    plan: Plan,
    log: Arc<Mutex<Vec<f64>>>,
}

impl Curve for Spy3 {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("not moved in this test")
    }
    fn domain(&self) -> ParameterRange {
        self.line.domain()
    }
    fn evaluate(&self, t: f64) -> Result<Point3, GeometryError> {
        self.log.lock().unwrap().push(t);
        if self.plan.fail_at == Some(t) {
            return Err(GeometryError::Overflow);
        }
        let p = self.line.evaluate(t)?;
        if self.plan.bump_at == Some(t) {
            return Ok(Point3::new(p.x, p.y + self.plan.bump, p.z));
        }
        Ok(p)
    }
    fn derivatives(&self, t: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.line.derivatives(t, order)
    }
    fn breaks(&self) -> Vec<f64> {
        self.plan.breaks.clone()
    }
    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.line.bounding_box()
    }
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

// ---------------------------------------------------------------- pillow

fn session() -> Tolerance {
    Tolerance::new(2f64.powi(-12), 1e-11).unwrap()
}

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let t = Tolerance::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let side = ParameterRange::new(0.0, 4.0).unwrap();
    Arc::new(Plane::new(frame, side, side, t).unwrap())
}

const CORNERS: [(f64, f64); 4] = [(1.0, 1.0), (3.0, 1.0), (3.0, 3.0), (1.0, 3.0)];

fn line3(a: (f64, f64), b: (f64, f64)) -> Line {
    let at = |p: (f64, f64)| Point3::new(p.0, p.1, 0.0);
    Line::between(at(a), at(b), Tolerance::default()).unwrap()
}

/// The p-curve of the side from `a` to `b`, with the side's length as its
/// parameter, as the line's.
fn line2(a: (f64, f64), b: (f64, f64)) -> Line2 {
    let length = (b.0 - a.0).abs() + (b.1 - a.1).abs();
    let velocity = Vector2::new((b.0 - a.0) / length, (b.1 - a.1) / length);
    let domain = ParameterRange::new(0.0, length).unwrap();
    Line2::new(Point2::new(a.0, a.1), velocity, domain).unwrap()
}

/// Which shape of side 0 is the spy.
#[derive(Clone, Copy)]
enum Spied {
    Curve,
    Along,
}

struct Pillow {
    body: Body,
    /// Side 0's halfedges: the one running with its curve, then its twin.
    side0: [Handle<HalfEdge>; 2],
    log: Arc<Mutex<Vec<f64>>>,
}

fn pillow(spied: Spied, plan: Plan) -> Pillow {
    let log = Arc::new(Mutex::new(Vec::new()));
    let mut plan = Some(plan);
    let sides: Vec<EdgeGeometry> = (0..4)
        .map(|i| {
            let (a, b) = (CORNERS[i], CORNERS[(i + 1) % 4]);
            let mut geometry = EdgeGeometry {
                curve: Arc::new(line3(a, b)),
                along: Arc::new(line2(a, b)),
                against: Arc::new(line2(a, b)),
            };
            if i == 0 {
                let plan = plan.take().unwrap();
                match spied {
                    Spied::Curve => {
                        geometry.curve = Arc::new(Spy3 {
                            line: line3(a, b),
                            plan,
                            log: log.clone(),
                        })
                    }
                    Spied::Along => {
                        geometry.along = Arc::new(Spy2 {
                            line: line2(a, b),
                            plan,
                            log: log.clone(),
                        })
                    }
                }
            }
            geometry
        })
        .collect();
    let at = |p: (f64, f64)| Point3::new(p.0, p.1, 0.0);
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(at(CORNERS[0]), plane())
        .unwrap();
    // It encloses nothing, which a solid may not (S9).
    body.set_kind(rcad_topology::BodyKind::Sheet);
    let mut sides = sides.into_iter();
    let mut last = Corner::LoneVertex(lone);
    let mut along = Vec::new();
    for i in 0..3 {
        let made = body
            .make_edge_vertex(last, at(CORNERS[i + 1]), sides.next().unwrap())
            .unwrap();
        last = Corner::Before(twin_of(&body, made));
        along.push(made);
    }
    let closing = sides.next().unwrap();
    let made = body
        .make_edge_face(last, Corner::Before(along[0]), closing, None)
        .unwrap();
    let other = face_of(&body, twin_of(&body, made));
    body.set_face_sense(other, false).unwrap();
    let side0 = [along[0], twin_of(&body, along[0])];
    Pillow { body, side0, log }
}

fn twin_of(body: &Body, h: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(h).unwrap().twin()
}

fn face_of(body: &Body, h: Handle<HalfEdge>) -> Handle<Face> {
    let bound = body.halfedges().get(h).unwrap().parent_loop().unwrap();
    body.loops().get(bound).unwrap().face()
}

/// Of side 0's halfedges, the one stored first: the order the checks take.
fn first_of_side0(p: &Pillow) -> Handle<HalfEdge> {
    p.body
        .halfedges()
        .iter()
        .map(|(h, _)| h)
        .find(|h| p.side0.contains(h))
        .unwrap()
}

/// Runs the check with an empty log, and gives the answer and what the
/// geometry checks evaluated: the log less what `validate`, which runs first,
/// evaluates on its own.
fn run(p: &Pillow) -> (Result<(), GeometricError>, Vec<f64>) {
    p.log.lock().unwrap().clear();
    assert_eq!(p.body.validate(session()), Ok(()));
    let by_validate = p.log.lock().unwrap().len();
    p.log.lock().unwrap().clear();
    let answer = p.body.validate_geometry(session());
    let log = p.log.lock().unwrap().clone();
    assert!(log.len() >= by_validate, "{log:?}");
    (answer, log[by_validate..].to_vec())
}

/// The samples of the pieces between consecutive `cuts`, each cut once.
fn samples(cuts: &[f64]) -> Vec<f64> {
    let mut out = vec![cuts[0]];
    for w in cuts.windows(2) {
        let (s, e) = (w[0], w[1]);
        for i in 1..16 {
            out.push(s + (e - s) * (f64::from(i) / 16.0));
        }
        out.push(e);
    }
    out
}

fn misfit(kind: MisfitKind, h: Handle<HalfEdge>, distance: f64, parameter: f64) -> GeometricError {
    GeometricError::Misfit(Misfit {
        kind,
        entity: Entity::HalfEdge(h),
        distance,
        parameter,
    })
}

// ---------------------------------------------------------------- tests

/// The p-curve's domain check walks its samples in order: 17 for a smooth
/// edge, the ends exact. (A check after it may evaluate the p-curve again,
/// so only the first 17 are its samples.)
#[test]
fn a_smooth_pcurve_is_sampled_at_seventeen_points_in_order() {
    let p = pillow(Spied::Along, Plan::default());
    let (answer, log) = run(&p);
    assert_eq!(answer, Ok(()));
    let want = samples(&[0.0, 2.0]);
    assert_eq!(want.len(), 17);
    assert!(log.len() >= 17, "{log:?}");
    assert_eq!(log[..17], want[..]);
    assert_eq!(log[0].to_bits(), 0.0f64.to_bits());
    assert_eq!(log[16].to_bits(), 2.0f64.to_bits());
}

/// The p-curve's breaks cut the edge into pieces of 16 steps each. A break
/// given twice is one cut; a break at or beyond either end of the domain is
/// none. Each break is sampled once.
#[test]
fn the_pcurves_breaks_cut_pieces_once_each() {
    let plan = Plan {
        breaks: vec![1.25, 0.5, 0.5, 0.0, 2.0, 3.0, -1.0],
        ..Plan::default()
    };
    let p = pillow(Spied::Along, plan);
    let (answer, log) = run(&p);
    assert_eq!(answer, Ok(()));
    let want = samples(&[0.0, 0.5, 1.25, 2.0]);
    assert_eq!(want.len(), 49);
    assert_eq!(log[..49], want[..]);
    assert!(log[..49].windows(2).all(|w| w[0] < w[1]), "{log:?}");
}

/// The curve's breaks cut the pieces too, for both halfedges of the edge:
/// check 4 evaluates the curve at each sample of each halfedge in turn.
#[test]
fn the_curves_breaks_cut_pieces_too() {
    let plan = Plan {
        breaks: vec![1.0],
        ..Plan::default()
    };
    let p = pillow(Spied::Curve, plan);
    let (answer, log) = run(&p);
    assert_eq!(answer, Ok(()));
    let want = samples(&[0.0, 1.0, 2.0]);
    assert_eq!(want.len(), 33);
    // Check 3 evaluates the curve at its two ends, then check 4 at every
    // sample, once for each halfedge.
    let mut expected = vec![0.0, 2.0];
    expected.extend_from_slice(&want);
    expected.extend_from_slice(&want);
    assert_eq!(log[..expected.len()], expected[..]);
}

/// A p-curve off at one sample is found there, with its distance.
#[test]
fn a_pcurve_off_at_one_interior_sample_is_found_at_it() {
    let plan = Plan {
        bump_at: Some(0.125),
        bump: 0.5,
        ..Plan::default()
    };
    let p = pillow(Spied::Along, plan);
    let (answer, _) = run(&p);
    assert_eq!(
        answer,
        Err(misfit(MisfitKind::PcurveOffCurve, p.side0[0], 0.5, 0.125))
    );
}

/// The documented limit: a p-curve off only between two samples passes.
#[test]
fn a_pcurve_off_only_between_samples_is_missed() {
    let plan = Plan {
        bump_at: Some(0.0625),
        bump: 0.5,
        ..Plan::default()
    };
    let p = pillow(Spied::Along, plan);
    let (answer, log) = run(&p);
    assert_eq!(answer, Ok(()));
    assert!(!log.contains(&0.0625));
}

/// A p-curve that cannot be evaluated at a sample is `NotEvaluable` there,
/// with an infinite distance.
#[test]
fn a_pcurve_that_fails_at_a_sample_is_not_evaluable() {
    let plan = Plan {
        fail_at: Some(0.125),
        ..Plan::default()
    };
    let p = pillow(Spied::Along, plan);
    let (answer, _) = run(&p);
    assert_eq!(
        answer,
        Err(misfit(
            MisfitKind::NotEvaluable,
            p.side0[0],
            f64::INFINITY,
            0.125
        ))
    );
}

/// A curve that cannot be evaluated at an interior sample is `NotEvaluable`
/// at the first halfedge of the edge in storage, from check 4.
#[test]
fn a_curve_that_fails_at_a_sample_is_not_evaluable() {
    let plan = Plan {
        fail_at: Some(1.5),
        ..Plan::default()
    };
    let p = pillow(Spied::Curve, plan);
    let (answer, _) = run(&p);
    assert_eq!(
        answer,
        Err(misfit(
            MisfitKind::NotEvaluable,
            first_of_side0(&p),
            f64::INFINITY,
            1.5
        ))
    );
}
