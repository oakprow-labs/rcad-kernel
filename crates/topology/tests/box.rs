//! Task 12: a box built with the Euler operators alone, on real line and plane
//! geometry. The first proof that the operators, the geometry and validation
//! compose.
//!
//! Every halfedge is given its p-curve on the plane of the face it ends up
//! on, worked out from the box's geometry, not from the operators. So when
//! the operators put a halfedge on a face other than the one the geometry
//! says, the p-curve check below fails.

use geometry::{
    Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, FaceGeometry, HalfEdge, Handle, IdSource, Loop, LoopBoundary,
};
use std::sync::Arc;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

/// An axis-aligned box from `min`, `size` long along each axis.
#[derive(Clone, Copy)]
struct Spec {
    min: Point3,
    size: [f64; 3],
}

impl Spec {
    fn coordinate(&self, axis: usize, high: bool) -> f64 {
        let low = [self.min.x, self.min.y, self.min.z][axis];
        if high { low + self.size[axis] } else { low }
    }

    /// Corners 0 to 3 go round the bottom, anticlockwise seen from above;
    /// corner `i + 4` is above corner `i`.
    fn corner(&self, index: usize) -> Point3 {
        let x = matches!(index % 4, 1 | 2);
        let y = matches!(index % 4, 2 | 3);
        let z = index >= 4;
        Point3::new(
            self.coordinate(0, x),
            self.coordinate(1, y),
            self.coordinate(2, z),
        )
    }

    fn centre(&self) -> Point3 {
        let half = |axis: usize| self.size[axis] / 2.0;
        self.min + Vector3::new(half(0), half(1), half(2))
    }
}

/// One of the six faces: the side `high` or not of `axis`.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Side {
    axis: usize,
    high: bool,
}

const SIDES: [Side; 6] = [
    Side {
        axis: 0,
        high: false,
    },
    Side {
        axis: 0,
        high: true,
    },
    Side {
        axis: 1,
        high: false,
    },
    Side {
        axis: 1,
        high: true,
    },
    Side {
        axis: 2,
        high: false,
    },
    Side {
        axis: 2,
        high: true,
    },
];

fn unit(axis: usize) -> Vector3 {
    let mut v = [0.0; 3];
    v[axis] = 1.0;
    Vector3::new(v[0], v[1], v[2])
}

fn coordinate(point: Point3, axis: usize) -> f64 {
    [point.x, point.y, point.z][axis]
}

impl Side {
    /// Points out of the box.
    fn normal(self) -> Vector3 {
        if self.high {
            unit(self.axis)
        } else {
            unit(self.axis) * -1.0
        }
    }

    fn contains(self, spec: &Spec, point: Point3) -> bool {
        coordinate(point, self.axis) == spec.coordinate(self.axis, self.high)
    }

    fn centre(self, spec: &Spec) -> Point3 {
        spec.centre() + self.normal() * (spec.size[self.axis] / 2.0)
    }

    /// The face's plane, centred on it, with its normal out of the box.
    fn plane(self, spec: &Spec) -> Plane {
        let x = unit((self.axis + 1) % 3);
        let frame = Frame::new(self.centre(spec), self.normal(), x, tolerance()).unwrap();
        let reach = spec.size.iter().copied().fold(0.0, f64::max);
        let range = ParameterRange::new(-reach, reach).unwrap();
        Plane::new(frame, range, range, tolerance()).unwrap()
    }

    /// Where `point` is on [`plane`](Self::plane).
    fn uv(self, spec: &Spec, point: Point3) -> Point2 {
        let x = unit((self.axis + 1) % 3);
        let y = self.normal().cross(x);
        let offset = point - self.centre(spec);
        Point2::new(offset.dot(x), offset.dot(y))
    }
}

/// The face a halfedge from `from` to `to` belongs on: the one of the two
/// through both points that has the box on its left, seen from outside, so
/// that loops wind anticlockwise about the outward normal.
fn side_of(spec: &Spec, from: Point3, to: Point3) -> Side {
    let mut sides = SIDES
        .into_iter()
        .filter(|side| side.contains(spec, from) && side.contains(spec, to))
        .filter(|side| side.normal().cross(to - from).dot(side.centre(spec) - from) > 0.0);
    let side = sides.next().unwrap();
    assert!(sides.next().is_none());
    side
}

/// The p-curve on `side` of the line from `start` to `end`, with the line's
/// parameter.
fn pcurve(spec: &Spec, side: Side, start: Point3, end: Point3) -> Arc<dyn Curve2 + Send + Sync> {
    let line = Line::between(start, end, tolerance()).unwrap();
    let (a, b) = (side.uv(spec, start), side.uv(spec, end));
    let length = line.domain().length();
    let velocity = Vector2::new((b.u - a.u) / length, (b.v - a.v) / length);
    Arc::new(Line2::new(a, velocity, line.domain()).unwrap())
}

/// The edge from `from` to `to`, each side with its p-curve on its own face.
fn edge(spec: &Spec, from: Point3, to: Point3) -> EdgeGeometry {
    EdgeGeometry {
        curve: Arc::new(Line::between(from, to, tolerance()).unwrap()),
        along: pcurve(spec, side_of(spec, from, to), from, to),
        against: pcurve(spec, side_of(spec, to, from), from, to),
    }
}

fn position(body: &Body, halfedge: Handle<HalfEdge>) -> Point3 {
    let origin = body.halfedges().get(halfedge).unwrap().origin();
    body.vertices().get(origin).unwrap().position()
}

fn next(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().next()
}

/// The halfedges of `bound`, following `next`.
fn halfedges(body: &Body, bound: Handle<Loop>) -> Vec<Handle<HalfEdge>> {
    let LoopBoundary::HalfEdges(first) = body.loops().get(bound).unwrap().boundary() else {
        panic!("loop has no edges");
    };
    let mut all = vec![first];
    let mut at = next(body, first);
    while at != first {
        all.push(at);
        at = next(body, at);
    }
    all
}

/// The corner of `bound` at `point`, which it must visit once.
fn corner(body: &Body, bound: Handle<Loop>, point: Point3) -> Corner {
    let mut leaving = halfedges(body, bound)
        .into_iter()
        .filter(|&h| position(body, h) == point);
    let found = leaving.next().unwrap();
    assert!(
        leaving.next().is_none(),
        "loop visits {point:?} more than once"
    );
    Corner::Before(found)
}

/// The ends of the curve of `halfedge`'s edge, in the curve's direction.
fn curve_ends(body: &Body, halfedge: Handle<HalfEdge>) -> (Point3, Point3) {
    let edge = body.halfedges().get(halfedge).unwrap().edge();
    let along = body.edges().get(edge).unwrap().halfedge();
    let back = body.halfedges().get(along).unwrap().twin();
    (position(body, along), position(body, back))
}

fn check(body: &Body) {
    assert_eq!(body.validate_structure(tolerance()), Ok(()));
}

/// Splits `bound` with an edge from `from` to `to`. The new face is the part
/// from `to` round to `from`, which must be the face the new edge's first
/// halfedge belongs on.
fn split(body: &mut Body, spec: &Spec, bound: Handle<Loop>, from: Point3, to: Point3) {
    let side = side_of(spec, from, to);
    let (start, end) = (corner(body, bound, from), corner(body, bound, to));
    let (Corner::Before(start_halfedge), Corner::Before(mut at)) = (start, end) else {
        unreachable!()
    };
    let mut pcurves = Vec::new();
    while at != start_halfedge {
        let (a, b) = curve_ends(body, at);
        pcurves.push(pcurve(spec, side, a, b));
        at = next(body, at);
    }
    let face = FaceGeometry {
        surface: Arc::new(side.plane(spec)),
        pcurves,
    };
    body.make_edge_face(start, end, edge(spec, from, to), Some(face))
        .unwrap();
    check(body);
}

/// Builds the box with the operators alone, checking the body after each.
///
/// The bottom is a path of three edges closed by a fourth into its own face.
/// What is left is raised by four vertical edges, and the top edges cut off
/// one side face each. The face that remains is the top.
fn build(spec: &Spec) -> Body {
    let c = |i| spec.corner(i);
    let top = Side {
        axis: 2,
        high: true,
    };
    let mut body = Body::new(IdSource::new());
    let rest = body
        .make_vertex_face_shell(c(0), Arc::new(top.plane(spec)))
        .unwrap();
    check(&body);

    let mut at = Corner::LoneVertex(rest);
    for i in 0..3 {
        let made = body.make_edge_vertex(at, c(i + 1), edge(spec, c(i), c(i + 1)));
        let twin = body.halfedges().get(made.unwrap()).unwrap().twin();
        at = Corner::Before(twin);
        check(&body);
    }
    split(&mut body, spec, rest, c(0), c(3));

    for i in 0..4 {
        let at = corner(&body, rest, c(i));
        body.make_edge_vertex(at, c(i + 4), edge(spec, c(i), c(i + 4)))
            .unwrap();
        check(&body);
    }
    for i in 0..4 {
        let (from, to) = (c((i + 1) % 4 + 4), c(i + 4));
        split(&mut body, spec, rest, from, to);
    }
    body
}

/// Everything task 12 asks of a finished box.
fn check_box(body: &Body, spec: &Spec) {
    check(body);
    assert_eq!(body.vertices().len(), 8);
    assert_eq!(body.edges().len(), 12);
    assert_eq!(body.halfedges().len(), 24);
    assert_eq!(body.faces().len(), 6);
    assert_eq!(body.loops().len(), 6);
    assert_eq!(body.shells().len(), 1);

    let mut seen = Vec::new();
    for (_, face) in body.faces().iter() {
        assert!(face.inner_loops().is_empty());
        let bound = halfedges(body, face.outer_loop());
        assert_eq!(bound.len(), 4);
        let points: Vec<_> = bound.iter().map(|&h| position(body, h)).collect();

        // The face is one side of the box, and its surface faces out.
        let side = side_of(spec, points[0], points[1]);
        assert!(points.iter().all(|&p| side.contains(spec, p)));
        assert!(!seen.contains(&side));
        seen.push(side);
        let normal = face.surface().normal(0.0, 0.0).unwrap();
        assert_eq!(normal, side.normal());

        // Its loop winds anticlockwise about that normal.
        let mut area = Vector3::new(0.0, 0.0, 0.0);
        for i in 0..4 {
            let a = points[i] - points[0];
            let b = points[(i + 1) % 4] - points[0];
            area = area + a.cross(b);
        }
        assert!(area.dot(normal) > 0.0, "{side:?} winds clockwise");

        // Each p-curve follows its edge's curve on this face's surface, with
        // the curve's parameter.
        for &h in &bound {
            let halfedge = body.halfedges().get(h).unwrap();
            let curve = body.edges().get(halfedge.edge()).unwrap().curve();
            let pcurve = halfedge.pcurve().unwrap();
            assert_eq!(pcurve.domain(), curve.domain());
            let domain = curve.domain();
            let middle = (domain.start() + domain.end()) / 2.0;
            for t in [domain.start(), middle, domain.end()] {
                let p = pcurve.evaluate(t).unwrap();
                let on_surface = face.surface().evaluate(p.u, p.v).unwrap();
                let gap = (on_surface - curve.evaluate(t).unwrap()).length();
                assert!(tolerance().is_zero(gap), "{side:?}: off by {gap}");
            }
        }
    }

    // Each edge's curve runs from its own halfedge's vertex to its twin's.
    for (_, edge) in body.edges().iter() {
        let along = edge.halfedge();
        let back = body.halfedges().get(along).unwrap().twin();
        let domain = edge.curve().domain();
        assert_eq!(
            edge.curve().evaluate(domain.start()),
            Ok(position(body, along))
        );
        let end = edge.curve().evaluate(domain.end()).unwrap();
        assert!(tolerance().is_zero((end - position(body, back)).length()));
    }
}

const UNIT: Spec = Spec {
    min: Point3::new(0.0, 0.0, 0.0),
    size: [1.0, 1.0, 1.0],
};

#[test]
fn a_unit_box_is_built_by_the_operators() {
    check_box(&build(&UNIT), &UNIT);
}

// Not a cube, away from the origin, and across the model size range: from
// a few hundred tolerances wide to a metre, where rounding is largest.
#[test]
fn boxes_of_other_sizes_and_places_are_built() {
    let specs = [
        Spec {
            min: Point3::new(1000.0, -500.0, 250.0),
            size: [300.0, 20.0, 0.5],
        },
        Spec {
            min: Point3::new(-0.25, 0.125, 3.0),
            size: [0.002, 0.003, 0.005],
        },
        Spec {
            min: Point3::new(-500.0, -500.0, -500.0),
            size: [1000.0, 1000.0, 1000.0],
        },
    ];
    for spec in &specs {
        check_box(&build(spec), spec);
    }
}

#[test]
fn a_box_survives_saving_and_loading() {
    let body = build(&UNIT);
    let saved = body.record().unwrap();
    let loaded = Body::from_record(&saved, IdSource::new(), tolerance()).unwrap();
    check_box(&loaded, &UNIT);
}

#[cfg(feature = "serde")]
#[test]
fn a_box_survives_json() {
    let spec = Spec {
        min: Point3::new(1000.0, -500.0, 250.0),
        size: [300.0, 20.0, 0.5],
    };
    let saved = build(&spec).record().unwrap();
    let text = serde_json::to_string(&saved).unwrap();
    let read: rcad_topology::BodyRecord = serde_json::from_str(&text).unwrap();
    assert_eq!(read, saved);
    let loaded = Body::from_record(&read, IdSource::new(), tolerance()).unwrap();
    check_box(&loaded, &spec);

    // Same entities under the same IDs, linked the same way.
    let again = loaded.record().unwrap();
    assert_eq!(again.vertices, saved.vertices);
    assert_eq!(again.halfedges, saved.halfedges);
    assert_eq!(again.loops, saved.loops);
    assert_eq!(again.shells, saved.shells);
}

// Task 20: every face of the box has its outward normal out, so the box
// passes the winding check with the senses it was built with.
#[test]
fn a_box_winds_outward() {
    for spec in [
        &UNIT,
        &Spec {
            min: Point3::new(1000.0, -500.0, 250.0),
            size: [300.0, 20.0, 0.5],
        },
    ] {
        let body = build(spec);
        assert!(body.faces().iter().all(|(_, face)| face.same_sense()));
        assert_eq!(body.validate(tolerance()), Ok(()));
    }
}
