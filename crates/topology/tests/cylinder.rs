//! Task 13: a cylinder built with the Euler operators alone. Two planar caps,
//! one cylindrical side, two circular edges and a seam: the first body on
//! curved geometry, and the first with an edge that has its face on both
//! sides.
//!
//! As for the box, every p-curve is worked out from the geometry, so one the
//! operators put on the wrong side fails the checks.

use geometry::{
    Circle, Circle2, Curve, Cylinder, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3,
    Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, FaceGeometry, HalfEdge, Handle, IdSource, LoopBoundary,
};
use records::CurveRecord;
use std::f64::consts::TAU;
use std::sync::Arc;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

/// A cylinder standing on the circle about `base`, square to `axis`, of
/// `radius`, `height` tall. The seam is on the side `towards`.
#[derive(Clone, Copy)]
struct Spec {
    base: Point3,
    axis: Vector3,
    towards: Vector3,
    radius: f64,
    height: f64,
}

impl Spec {
    /// The cylinder's own frame, at the centre of its base.
    fn frame(&self) -> Frame {
        Frame::new(self.base, self.axis, self.towards, tolerance()).unwrap()
    }

    fn axis(&self) -> Vector3 {
        self.frame().z_axis()
    }

    fn x(&self) -> Vector3 {
        self.frame().x_axis()
    }

    fn top_centre(&self) -> Point3 {
        self.base + self.axis() * self.height
    }

    /// Where the seam meets the base and the top.
    fn seam(&self) -> (Point3, Point3) {
        let bottom = self.base + self.x() * self.radius;
        (bottom, bottom + self.axis() * self.height)
    }

    fn centre(&self) -> Point3 {
        self.base + self.axis() * (self.height / 2.0)
    }

    /// A frame at `origin` facing `normal`, with the cylinder's `x`.
    fn facing(&self, origin: Point3, normal: Vector3) -> Frame {
        Frame::new(origin, normal, self.x(), tolerance()).unwrap()
    }

    /// The plane of a cap, at its centre and facing out.
    fn cap(&self, top: bool) -> Arc<dyn Surface + Send + Sync> {
        let (origin, normal) = match top {
            true => (self.top_centre(), self.axis()),
            false => (self.base, self.axis() * -1.0),
        };
        let reach = ParameterRange::new(-2.0 * self.radius, 2.0 * self.radius).unwrap();
        let plane = Plane::new(self.facing(origin, normal), reach, reach, tolerance());
        Arc::new(plane.unwrap())
    }

    fn side(&self) -> Arc<dyn Surface + Send + Sync> {
        let height = ParameterRange::new(0.0, self.height).unwrap();
        let turn = ParameterRange::FULL_TURN;
        let cylinder = Cylinder::new(self.frame(), self.radius, turn, height, tolerance());
        Arc::new(cylinder.unwrap())
    }

    /// The circle round a cap. Each runs anticlockwise about the cap's
    /// outward normal, which is the way the cap's own halfedge goes.
    ///
    /// On the cap's plane, whose frame has the same `x` and normal, it is the
    /// circle from `(radius, 0)` anticlockwise. On the side, the top runs
    /// with `u` and the bottom against it, from a whole turn back to zero.
    fn rim(&self, top: bool) -> EdgeGeometry {
        let (origin, normal) = match top {
            true => (self.top_centre(), self.axis()),
            false => (self.base, self.axis() * -1.0),
        };
        let frame = self.facing(origin, normal);
        let turn = ParameterRange::FULL_TURN;
        let circle = Circle::new(frame, self.radius, turn, tolerance()).unwrap();
        let start = Vector2::new(self.radius, 0.0);
        let on_cap = Circle2::new(
            Point2::new(0.0, 0.0),
            start,
            Winding::CounterClockwise,
            turn,
        );
        let on_side = match top {
            true => Line2::new(Point2::new(0.0, self.height), Vector2::new(1.0, 0.0), turn),
            false => Line2::new(Point2::new(TAU, 0.0), Vector2::new(-1.0, 0.0), turn),
        };
        EdgeGeometry {
            curve: Arc::new(circle),
            along: Arc::new(on_cap.unwrap()),
            against: Arc::new(on_side.unwrap()),
        }
    }

    /// The seam, running up. Going up, the side is on its left at the end of
    /// the turn; coming down, at its start.
    fn seam_edge(&self) -> EdgeGeometry {
        let (bottom, top) = self.seam();
        let line = Line::between(bottom, top, tolerance()).unwrap();
        let domain = line.domain();
        let up = Vector2::new(0.0, 1.0);
        let at = |u| Arc::new(Line2::new(Point2::new(u, 0.0), up, domain).unwrap());
        EdgeGeometry {
            curve: Arc::new(line),
            along: at(TAU),
            against: at(0.0),
        }
    }
}

fn check(body: &Body) {
    assert_eq!(body.validate_structure(tolerance()), Ok(()));
}

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
}

/// Builds the cylinder with the operators alone, checking the body after
/// each.
///
/// The first face is the side. A closed edge round its lone vertex cuts off
/// the bottom cap, the seam climbs from there, and a second closed edge at
/// the top of the seam cuts off the top cap.
fn build(spec: &Spec) -> Body {
    let (bottom, top) = spec.seam();
    let mut body = Body::new(IdSource::new());
    let side = body.make_vertex_face_shell(bottom, spec.side()).unwrap();
    check(&body);

    let cap = |top| FaceGeometry {
        surface: spec.cap(top),
        pcurves: Vec::new(),
    };
    let lone = Corner::LoneVertex(side);
    let base = body
        .make_edge_face(lone, lone, spec.rim(false), Some(cap(false)))
        .unwrap();
    check(&body);

    // The side's halfedge of the base rim starts at the bottom of the seam.
    let up = body
        .make_edge_vertex(Corner::Before(twin(&body, base)), top, spec.seam_edge())
        .unwrap();
    check(&body);

    let at_top = Corner::Before(twin(&body, up));
    body.make_edge_face(at_top, at_top, spec.rim(true), Some(cap(true)))
        .unwrap();
    check(&body);
    body
}

/// The halfedges of a loop, following `next`.
fn cycle(body: &Body, first: Handle<HalfEdge>) -> Vec<Handle<HalfEdge>> {
    let mut all = vec![first];
    loop {
        let next = body.halfedges().get(all[all.len() - 1]).unwrap().next();
        if next == first {
            return all;
        }
        all.push(next);
    }
}

/// Points along a halfedge's p-curve, in the direction the halfedge runs.
fn trace(body: &Body, halfedge: Handle<HalfEdge>, steps: usize) -> Vec<Point2> {
    let h = body.halfedges().get(halfedge).unwrap();
    let edge = body.edges().get(h.edge()).unwrap();
    let domain = h.pcurve().unwrap().domain();
    let forward = edge.halfedge() == halfedge;
    (0..steps)
        .map(|i| {
            let s = i as f64 / steps as f64;
            let s = if forward { s } else { 1.0 - s };
            let t = domain.start() + s * domain.length();
            h.pcurve().unwrap().evaluate(t).unwrap()
        })
        .collect()
}

/// Everything task 13 asks of a finished cylinder.
fn check_cylinder(body: &Body, spec: &Spec) {
    check(body);
    assert_eq!(body.vertices().len(), 2);
    assert_eq!(body.edges().len(), 3);
    assert_eq!(body.halfedges().len(), 6);
    assert_eq!(body.faces().len(), 3);
    assert_eq!(body.loops().len(), 3);
    assert_eq!(body.shells().len(), 1);

    let mut loop_sizes = Vec::new();
    for (_, face) in body.faces().iter() {
        assert!(face.inner_loops().is_empty());
        let bound = body.loops().get(face.outer_loop()).unwrap();
        let LoopBoundary::HalfEdges(first) = bound.boundary() else {
            panic!("a face of the cylinder has no edges");
        };
        let halfedges = cycle(body, first);
        loop_sizes.push(halfedges.len());
        let surface = face.surface();

        // The loop winds anticlockwise in the surface's (u, v), which is
        // anticlockwise about its normal.
        let path: Vec<Point2> = halfedges.iter().flat_map(|&h| trace(body, h, 64)).collect();
        let area: f64 = (0..path.len())
            .map(|i| {
                let (a, b) = (path[i], path[(i + 1) % path.len()]);
                a.u * b.v - b.u * a.v
            })
            .sum();
        assert!(area > 0.0, "loop winds clockwise");

        // And that normal points out of the solid.
        let p = path[path.len() / 3];
        let normal = surface.normal(p.u, p.v).unwrap();
        let out = surface.evaluate(p.u, p.v).unwrap() - spec.centre();
        assert!(normal.dot(out) > 0.0, "surface faces in");

        // Each p-curve follows its edge's curve on this face's surface, with
        // the curve's parameter.
        for &h in &halfedges {
            let halfedge = body.halfedges().get(h).unwrap();
            let curve = body.edges().get(halfedge.edge()).unwrap().curve();
            assert_eq!(halfedge.pcurve().unwrap().domain(), curve.domain());
            let domain = curve.domain();
            for i in 0..=16 {
                let t = domain.start() + domain.length() * i as f64 / 16.0;
                let p = halfedge.pcurve().unwrap().evaluate(t).unwrap();
                let gap = surface.evaluate(p.u, p.v).unwrap() - curve.evaluate(t).unwrap();
                assert!(tolerance().is_zero(gap.length()), "off by {}", gap.length());
            }
        }
    }
    // Each cap is bounded by its rim alone; the side by both rims and both
    // sides of the seam.
    loop_sizes.sort();
    assert_eq!(loop_sizes, [1, 1, 4]);

    // The seam has the side on both its sides, at either end of the turn.
    let seam = body
        .edges()
        .iter()
        .find(|(_, edge)| {
            CurveRecord::of(edge.curve()).is_some_and(|r| matches!(r, CurveRecord::Line { .. }))
        })
        .map(|(_, edge)| edge.halfedge())
        .unwrap();
    let faces: Vec<_> = [seam, twin(body, seam)]
        .iter()
        .map(|&h| {
            let bound = body.halfedges().get(h).unwrap().parent_loop().unwrap();
            body.loops().get(bound).unwrap().face()
        })
        .collect();
    assert_eq!(faces[0], faces[1]);
    let u = |h| {
        body.halfedges()
            .get(h)
            .unwrap()
            .pcurve()
            .unwrap()
            .evaluate(0.0)
            .unwrap()
            .u
    };
    assert_eq!((u(seam), u(twin(body, seam))), (TAU, 0.0));

    // Each edge's curve runs from its own halfedge's vertex to its twin's.
    for (_, edge) in body.edges().iter() {
        let position = |h| {
            let origin = body.halfedges().get(h).unwrap().origin();
            body.vertices().get(origin).unwrap().position()
        };
        let domain = edge.curve().domain();
        for (t, h) in [
            (domain.start(), edge.halfedge()),
            (domain.end(), twin(body, edge.halfedge())),
        ] {
            let gap = edge.curve().evaluate(t).unwrap() - position(h);
            assert!(tolerance().is_zero(gap.length()));
        }
    }
}

const UPRIGHT: Spec = Spec {
    base: Point3::new(0.0, 0.0, 0.0),
    axis: Vector3::new(0.0, 0.0, 1.0),
    towards: Vector3::new(1.0, 0.0, 0.0),
    radius: 1.0,
    height: 2.0,
};

#[test]
fn an_upright_cylinder_is_built_by_the_operators() {
    check_cylinder(&build(&UPRIGHT), &UPRIGHT);
}

// Tilted, away from the origin, flat and tall, and across the model size
// range. The axis and seam direction are not unit or square to each other:
// the frame makes them so.
#[test]
fn cylinders_of_other_sizes_and_places_are_built() {
    let specs = [
        Spec {
            base: Point3::new(100.0, -50.0, 20.0),
            axis: Vector3::new(1.0, 1.0, 1.0),
            towards: Vector3::new(1.0, -1.0, 0.5),
            radius: 5.0,
            height: 0.5,
        },
        Spec {
            base: Point3::new(-0.25, 0.125, 3.0),
            axis: Vector3::new(0.0, -1.0, 0.0),
            towards: Vector3::new(0.0, 0.0, 1.0),
            radius: 0.002,
            height: 0.03,
        },
        Spec {
            base: Point3::new(-500.0, 0.0, -500.0),
            axis: Vector3::new(0.0, 0.0, 1.0),
            towards: Vector3::new(1.0, 0.0, 0.0),
            radius: 500.0,
            height: 1000.0,
        },
    ];
    for spec in &specs {
        check_cylinder(&build(spec), spec);
    }
}

#[test]
fn a_cylinder_survives_saving_and_loading() {
    let saved = build(&UPRIGHT).record().unwrap();
    let loaded = Body::from_record(&saved, IdSource::new(), tolerance()).unwrap();
    check_cylinder(&loaded, &UPRIGHT);
}

#[cfg(feature = "serde")]
#[test]
fn a_cylinder_survives_json() {
    let saved = build(&UPRIGHT).record().unwrap();
    let text = serde_json::to_string(&saved).unwrap();
    let read: rcad_topology::BodyRecord = serde_json::from_str(&text).unwrap();
    assert_eq!(read, saved);
    let loaded = Body::from_record(&read, IdSource::new(), tolerance()).unwrap();
    check_cylinder(&loaded, &UPRIGHT);

    // Same entities under the same IDs, linked the same way.
    let again = loaded.record().unwrap();
    assert_eq!(again.vertices, saved.vertices);
    assert_eq!(again.halfedges, saved.halfedges);
    assert_eq!(again.loops, saved.loops);
    assert_eq!(again.shells, saved.shells);
}

// Task 20: the caps' circles are judged by the way they turn, and the side's
// loop by its rectangle in (u, v).
#[test]
fn a_cylinder_winds_outward() {
    let body = build(&UPRIGHT);
    assert!(body.faces().iter().all(|(_, face)| face.same_sense()));
    assert_eq!(body.validate(tolerance()), Ok(()));
}
