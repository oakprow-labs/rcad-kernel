//! Behavioural tests for `Body::transform` (task G2), on the bodies of the
//! `test-bodies` crate and on small bodies with a shape that cannot be moved.
//!
//! Oracles:
//! - every pairwise distance between vertices is unchanged within a bound
//!   derived from PR-202's `32 eps M` per moved point, `M = |o| + |p|`;
//! - `validate()` and `validate_geometry()` pass after the move;
//! - whole-millimetre moves and quarter turns give exact coordinates;
//! - the identity gives the record back bit for bit (through `Debug`);
//! - structure, IDs, kind, tolerances and p-curves are the record's own;
//! - a failing move leaves every position and shape as it was.
//!
//! Written before the implementation, against a stub.

use geometry::{
    BoundingBox, Curve, CurveDerivatives, Frame, GeometryError, Line, Line2, ParameterRange, Plane,
    Point2, Point3, RigidTransform, Surface, SurfaceDerivatives, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{Body, BodyKind, BodyRecord, Corner, EdgeGeometry, IdSource, TopologyError};
use std::any::Any;
use std::sync::Arc;
use test_bodies::{BlindHole, block, block_with_blind_hole, cylinder, world};

const EPS: f64 = f64::EPSILON;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x[0], x[1], x[2]),
        tolerance(),
    )
    .unwrap()
}

fn rigid(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(origin, z, x))
}

fn translation(t: [f64; 3]) -> RigidTransform {
    rigid(t, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// A turn about no axis in particular, and a translation that is not whole.
fn skew() -> RigidTransform {
    rigid([123.25, -45.5, 7.75], [1.0, 2.0, 2.0], [2.0, -2.0, 1.0])
}

/// A placement that is not along the model's axes.
fn skew_placement() -> Frame {
    frame([3.5, -1.25, 2.0], [2.0, 3.0, 6.0], [3.0, -6.0, 2.0])
}

const HOLE: BlindHole = BlindHole {
    centre: [6.0, 3.0],
    radius: 2.0,
    depth: 3.0,
};

/// A block (lines and planes), a cylinder (a seam, circles and p-curves on a
/// curved surface) and a block with a blind hole (inner loops), at the
/// model's axes and at a skew placement.
fn bodies() -> Vec<(&'static str, Body)> {
    let t = tolerance();
    let skewed = skew_placement();
    vec![
        ("block", block([2.0, 3.0, 5.0], &world(), t).unwrap().body),
        (
            "skew block",
            block([2.0, 3.0, 5.0], &skewed, t).unwrap().body,
        ),
        ("cylinder", cylinder(2.0, 3.0, &world(), t).unwrap().body),
        (
            "skew cylinder",
            cylinder(2.0, 3.0, &skewed, t).unwrap().body,
        ),
        (
            "blind hole",
            block_with_blind_hole([10.0, 8.0, 5.0], HOLE, &world(), t)
                .unwrap()
                .body,
        ),
    ]
}

fn positions(body: &Body) -> Vec<Point3> {
    body.vertices().iter().map(|(_, v)| v.position()).collect()
}

fn length(p: Point3) -> f64 {
    (p.x * p.x + p.y * p.y + p.z * p.z).sqrt()
}

fn distance(a: Point3, b: Point3) -> f64 {
    (b - a).length()
}

fn moved(transform: &RigidTransform, p: Point3) -> Point3 {
    transform.apply_point(p).unwrap()
}

#[test]
fn pairwise_distances_are_kept() {
    for transform in [skew(), translation([1e3, -2e3, 5e2])] {
        let o = length(transform.frame().origin());
        for (name, mut body) in bodies() {
            let before = positions(&body);
            body.transform(&transform, tolerance()).unwrap();
            let after = positions(&body);
            assert_eq!(before.len(), after.len(), "{name}");
            for i in 0..before.len() {
                for j in i + 1..before.len() {
                    let (a, b) = (before[i], before[j]);
                    let d = distance(a, b);
                    // Each moved point is within 32 eps (|o| + |p|) of the
                    // exact one (PR-202), and each distance is computed with
                    // a relative error of at most 4 eps.
                    let bound = 32.0 * EPS * (2.0 * o + length(a) + length(b)) + 8.0 * EPS * d;
                    let error = (distance(after[i], after[j]) - d).abs();
                    assert!(error <= bound, "{name}: {i}-{j} off by {error} > {bound}");
                }
            }
        }
    }
}

#[test]
fn moved_bodies_are_valid() {
    let t = tolerance();
    for transform in [skew(), translation([1e3, -2e3, 5e2])] {
        for (name, mut body) in bodies() {
            body.transform(&transform, t).unwrap();
            assert_eq!(body.validate(t), Ok(()), "{name}");
            assert_eq!(body.validate_geometry(t), Ok(()), "{name}");
        }
    }
}

#[test]
fn every_vertex_curve_and_surface_is_moved() {
    let transform = skew();
    let o = length(transform.frame().origin());
    for (name, mut body) in bodies() {
        let vertices: Vec<_> = body.vertices().iter().map(|(_, v)| v.position()).collect();
        let curves: Vec<_> = body
            .edges()
            .iter()
            .map(|(_, e)| {
                let u = e.curve().domain().start();
                (u, e.curve().evaluate(u).unwrap())
            })
            .collect();
        let surfaces: Vec<_> = body
            .faces()
            .iter()
            .map(|(_, f)| {
                let (u, v) = (f.surface().u_domain().start(), f.surface().v_domain().end());
                (u, v, f.surface().evaluate(u, v).unwrap())
            })
            .collect();
        body.transform(&transform, tolerance()).unwrap();
        let close = |p: Point3, q: Point3| {
            let bound = 64.0 * EPS * (o + length(p));
            assert!(distance(moved(&transform, p), q) <= bound, "{name}: {p:?}");
        };
        for (p, (_, v)) in vertices.into_iter().zip(body.vertices().iter()) {
            close(p, v.position());
        }
        for ((u, p), (_, e)) in curves.into_iter().zip(body.edges().iter()) {
            close(p, e.curve().evaluate(u).unwrap());
        }
        for ((u, v, p), (_, f)) in surfaces.into_iter().zip(body.faces().iter()) {
            close(p, f.surface().evaluate(u, v).unwrap());
        }
    }
}

#[test]
fn a_block_moved_by_whole_millimetres_lands_exactly() {
    let t = tolerance();
    let mut body = block([2.0, 3.0, 5.0], &world(), t).unwrap().body;
    let before = positions(&body);
    body.transform(&translation([10.0, -20.0, 30.0]), t)
        .unwrap();
    let after = positions(&body);
    for (p, q) in before.into_iter().zip(after) {
        assert_eq!(q, Point3::new(p.x + 10.0, p.y - 20.0, p.z + 30.0));
    }
    assert_eq!(body.validate(t), Ok(()));
    assert_eq!(body.validate_geometry(t), Ok(()));
}

/// A quarter turn about each axis, as `(z axis, x axis)` of its frame and
/// the exact image of `(x, y, z)`.
type Turn = ([f64; 3], [f64; 3], fn(Point3) -> Point3);

const QUARTER_TURNS: [Turn; 3] = [
    // About x: y goes to z, z to -y.
    ([0.0, -1.0, 0.0], [1.0, 0.0, 0.0], |p| {
        Point3::new(p.x, -p.z, p.y)
    }),
    // About y: z goes to x, x to -z.
    ([1.0, 0.0, 0.0], [0.0, 0.0, -1.0], |p| {
        Point3::new(p.z, p.y, -p.x)
    }),
    // About z: x goes to y, y to -x.
    ([0.0, 0.0, 1.0], [0.0, 1.0, 0.0], |p| {
        Point3::new(-p.y, p.x, p.z)
    }),
];

#[test]
fn a_quarter_turn_about_each_axis_lands_exactly() {
    let t = tolerance();
    for (axis, (z, x, image)) in QUARTER_TURNS.into_iter().enumerate() {
        for (name, body) in [
            ("block", block([2.0, 3.0, 5.0], &world(), t).unwrap().body),
            ("cylinder", cylinder(2.0, 3.0, &world(), t).unwrap().body),
        ] {
            let mut body = body;
            let before = positions(&body);
            body.transform(&rigid([0.0; 3], z, x), t).unwrap();
            for (p, q) in before.into_iter().zip(positions(&body)) {
                assert_eq!(q, image(p), "{name} about axis {axis}");
            }
            assert_eq!(body.validate(t), Ok(()), "{name} about axis {axis}");
            assert_eq!(
                body.validate_geometry(t),
                Ok(()),
                "{name} about axis {axis}"
            );
        }
    }
}

#[test]
fn the_identity_leaves_the_record_bit_for_bit() {
    for (name, mut body) in bodies() {
        let before = format!("{:?}", body.record().unwrap());
        body.transform(&RigidTransform::IDENTITY, tolerance())
            .unwrap();
        assert_eq!(format!("{:?}", body.record().unwrap()), before, "{name}");
    }
}

/// Everything in a record but the positions, curves and surfaces.
fn without_geometry(record: &BodyRecord) -> String {
    let vertices: Vec<_> = record
        .vertices
        .iter()
        .map(|v| (v.id, v.outgoing, v.tolerance))
        .collect();
    let edges: Vec<_> = record
        .edges
        .iter()
        .map(|e| (e.id, e.halfedge, e.tolerance))
        .collect();
    let faces: Vec<_> = record
        .faces
        .iter()
        .map(|f| (f.id, f.shell, f.outer, f.inner.clone(), f.same_sense))
        .collect();
    format!(
        "{:?} {:?} {vertices:?} {:?} {edges:?} {:?} {faces:?} {:?}",
        record.last_id, record.kind, record.halfedges, record.loops, record.shells
    )
}

#[test]
fn structure_ids_kind_tolerances_and_pcurves_are_kept() {
    let t = tolerance();
    for (name, mut body) in bodies() {
        body.set_kind(BodyKind::Sheet);
        let vertex = body.vertices().iter().nth(1).unwrap().0;
        body.set_vertex_tolerance(vertex, Some(3e-5)).unwrap();
        let edge = body.edges().iter().nth(2).unwrap().0;
        body.set_edge_tolerance(edge, Some(4e-5)).unwrap();
        let handles = |body: &Body| {
            format!(
                "{:?} {:?} {:?} {:?} {:?} {:?}",
                body.vertices().iter().map(|(h, _)| h).collect::<Vec<_>>(),
                body.halfedges().iter().map(|(h, _)| h).collect::<Vec<_>>(),
                body.edges().iter().map(|(h, _)| h).collect::<Vec<_>>(),
                body.loops().iter().map(|(h, _)| h).collect::<Vec<_>>(),
                body.faces().iter().map(|(h, _)| h).collect::<Vec<_>>(),
                body.shells().iter().map(|(h, _)| h).collect::<Vec<_>>(),
            )
        };
        let before = body.record().unwrap();
        let before_handles = handles(&body);

        body.transform(&skew(), t).unwrap();

        let after = body.record().unwrap();
        assert_eq!(
            without_geometry(&after),
            without_geometry(&before),
            "{name}"
        );
        assert_eq!(handles(&body), before_handles, "{name}");
        assert_eq!(body.kind(), BodyKind::Sheet, "{name}");
        assert_eq!(body.vertices().get(vertex).unwrap().tolerance(), Some(3e-5));
        assert_eq!(body.edges().get(edge).unwrap().tolerance(), Some(4e-5));
        // The p-curves are in the halfedge records, bit for bit.
        assert_eq!(
            format!("{:?}", after.halfedges),
            format!("{:?}", before.halfedges),
            "{name}"
        );
        assert_ne!(after.vertices, before.vertices, "{name}");
        assert_ne!(after.edges, before.edges, "{name}");
        assert_ne!(after.faces, before.faces, "{name}");
    }
}

#[test]
fn an_empty_body_moves() {
    let mut body = Body::new(IdSource::new());
    assert_eq!(body.transform(&skew(), tolerance()), Ok(()));
    assert_eq!(body.vertices().len(), 0);
}

/// A line that refuses to move, as a shape too large to move would.
struct StuckLine(Line);

impl Curve for StuckLine {
    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.0.evaluate(u)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.0.derivatives(u, order)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.0.bounding_box()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(&self, _: &RigidTransform) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        Err(GeometryError::Overflow)
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// A plane that refuses to move.
struct StuckPlane(Plane);

impl Surface for StuckPlane {
    fn u_domain(&self) -> ParameterRange {
        self.0.u_domain()
    }

    fn v_domain(&self) -> ParameterRange {
        self.0.v_domain()
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.0.evaluate(u, v)
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.0.derivatives(u, v, order)
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        self.0.normal(u, v)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.0.bounding_box()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(&self, _: &RigidTransform) -> Result<Arc<dyn Surface + Send + Sync>, GeometryError> {
        Err(GeometryError::Overflow)
    }
}

fn plane() -> Plane {
    let side = ParameterRange::new(-10.0, 10.0).unwrap();
    Plane::new(
        frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        side,
        side,
        tolerance(),
    )
    .unwrap()
}

fn edge(a: Point3, b: Point3, stuck: bool) -> EdgeGeometry {
    let line = Line::between(a, b, tolerance()).unwrap();
    let length = (b - a).length();
    let direction = Vector2::new((b.x - a.x) / length, (b.y - a.y) / length);
    let pcurve = Arc::new(
        Line2::new(
            Point2::new(a.x, a.y),
            direction,
            ParameterRange::new(0.0, length).unwrap(),
        )
        .unwrap(),
    );
    let curve: Arc<dyn Curve + Send + Sync> = if stuck {
        Arc::new(StuckLine(line))
    } else {
        Arc::new(line)
    };
    EdgeGeometry {
        curve,
        along: pcurve.clone(),
        against: pcurve,
    }
}

/// A face on `surface` with a chain of two edges from the origin; the second
/// edge's curve is stuck if `stuck_curve`. Built in that order, so a vertex,
/// a curve and the surface come before the stuck curve, and vertices and a
/// curve before a stuck surface.
fn chain(surface: Arc<dyn Surface + Send + Sync>, stuck_curve: bool) -> Body {
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
    ];
    let mut body = Body::new(IdSource::new());
    let face = body.make_vertex_face_shell(points[0], surface).unwrap();
    let first = body
        .make_edge_vertex(
            Corner::LoneVertex(face),
            points[1],
            edge(points[0], points[1], false),
        )
        .unwrap();
    let twin = body.halfedges().get(first).unwrap().twin();
    body.make_edge_vertex(
        Corner::Before(twin),
        points[2],
        edge(points[1], points[2], stuck_curve),
    )
    .unwrap();
    body
}

/// Every position, and each curve and surface at a few parameters, as bits.
fn snapshot(body: &Body) -> Vec<u64> {
    let mut bits = Vec::new();
    let mut push = |p: Point3| bits.extend([p.x, p.y, p.z].map(f64::to_bits));
    for (_, vertex) in body.vertices().iter() {
        push(vertex.position());
    }
    for (_, edge) in body.edges().iter() {
        let domain = edge.curve().domain();
        for u in [domain.start(), domain.end()] {
            push(edge.curve().evaluate(u).unwrap());
        }
    }
    for (_, face) in body.faces().iter() {
        let surface = face.surface();
        for (u, v) in [(0.0, 0.0), (1.5, -2.5)] {
            push(surface.evaluate(u, v).unwrap());
        }
    }
    bits
}

#[test]
fn a_curve_that_cannot_move_leaves_the_body_unchanged() {
    let mut body = chain(Arc::new(plane()), true);
    let before = snapshot(&body);
    assert_eq!(
        body.transform(&skew(), tolerance()),
        Err(TopologyError::TooFarFromOrigin)
    );
    assert_eq!(snapshot(&body), before);
}

#[test]
fn a_surface_that_cannot_move_leaves_the_body_unchanged() {
    let mut body = chain(Arc::new(StuckPlane(plane())), false);
    let before = snapshot(&body);
    assert_eq!(
        body.transform(&skew(), tolerance()),
        Err(TopologyError::TooFarFromOrigin)
    );
    assert_eq!(snapshot(&body), before);
}

#[test]
fn faces_on_one_surface_stay_on_one_surface() {
    // The blind hole's faces each have their own surface; a split face shares
    // its surface with the face it came from. Here two faces share one plane.
    let t = tolerance();
    let surface: Arc<dyn Surface + Send + Sync> = Arc::new(plane());
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(corners[0], surface).unwrap();
    let first = body
        .make_edge_vertex(
            Corner::LoneVertex(outer),
            corners[1],
            edge(corners[0], corners[1], false),
        )
        .unwrap();
    let mut last = first;
    for i in 1..3 {
        let twin = body.halfedges().get(last).unwrap().twin();
        last = body
            .make_edge_vertex(
                Corner::Before(twin),
                corners[i + 1],
                edge(corners[i], corners[i + 1], false),
            )
            .unwrap();
    }
    let twin = body.halfedges().get(last).unwrap().twin();
    body.make_edge_face(
        Corner::Before(twin),
        Corner::Before(first),
        edge(corners[3], corners[0], false),
        None,
    )
    .unwrap();
    let shared = |body: &Body| {
        let surfaces: Vec<_> = body
            .faces()
            .iter()
            .map(|(_, f)| f.surface() as *const _ as *const ())
            .collect();
        assert_eq!(surfaces.len(), 2);
        surfaces[0] == surfaces[1]
    };
    assert!(shared(&body));
    body.transform(&skew(), t).unwrap();
    assert!(shared(&body));
}
