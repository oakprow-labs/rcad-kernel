//! `Body::validate_geometry`, the loop check of S3b (consecutive p-curves
//! meet), at its boundaries. Written before the code, through the public API
//! only.
//!
//! The rule: at each corner `(h, h.next)` of a loop, the scaled gap `g =
//! |S_u du + S_v dv|`, with `(du, dv)` from the end of `h`'s p-curve to the
//! start of `next`'s, is under the tolerance, strictly (`g < tol`, decided
//! exactly on the computed vector, as `coincident` decides). The tolerance is
//! the larger of the corner vertex's and
//! both edges' effective tolerances (a stored value at or below the session's
//! acts as the session's).
//!
//! The shapes are exact. The session is `s = 2^-12`. The surface is a plane
//! with origin 0 and unit axes (`S(u, v) = (u, v, 0)`, so `g` is the distance
//! in the plane), or a bilinear patch `S(u, v) = (u / U, v, 0)` with `U` a
//! power of two, so `|S_u| = 1 / U` exactly and the gap in `u` of `s U` scales
//! to `s` with no rounding. Corners sit near 1, where the ulp is `2^-52`, so
//! `g = s`, `s - 2^-52` and `s + 2^-52` are all representable, and each is
//! produced as a sum `a + b` of a gap `a` behind the corner and `b` in front
//! (the ends of the two curves, each within the vertex's reach, so that
//! nothing but the loop check can fault). Values were worked out with Python
//! `Fraction`s; for example with `s = 2^-12`:
//!
//! | what                         | value                               |
//! |------------------------------|-------------------------------------|
//! | `a = b = s / 2`              | `2^-13`, so `g = s = 2^-12`         |
//! | `b = s/2 - 2^-52`            | `1 - b = 1 - 2^-13 + 2^-52`, exact   |
//! | `g` just under, over         | `s - 2^-52`, `s + 2^-52`            |
//!
//! Mutations these tests must catch, and the test that catches each:
//! - `<=` for `<`: every `g == tol` row;
//! - the gap taken in parameter units, not scaled by `S_u`:
//!   `scaled_*` (`U = 1/4` and `U = 4` each go the wrong way);
//! - the tolerance from the session only, the vertex only, either edge only,
//!   the smaller, or the sum: `tolerance_*`;
//! - the tolerance of an entity that is not at the corner:
//!   `a_loose_entity_elsewhere_*`;
//! - loops not in storage order, corners not from the first halfedge, the
//!   closing corner left out, a loop of one halfedge skipped: `order_*`,
//!   `a_loop_of_one_halfedge_*`;
//! - the check run before the edge checks: `order_*_after_*`.

use geometry::{
    Circle, Circle2, Curve, Curve2, Curve2Derivatives, Frame, GeometryError, Line, Line2,
    ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsSurface};
use rcad_topology::{
    Body, Corner, Edge, EdgeGeometry, Entity, GeometricError, HalfEdge, Handle, IdSource,
    LoopBoundary, Misfit, MisfitKind,
};
use std::any::Any;
use std::sync::Arc;
// ===================================================================== builder
//
// A "pillow": one square of side 1 with corners V0 (0,0), V1 (1,0), V2 (1,1),
// V3 (0,1) in the plane z = 0, and two faces on the same surface, one on each
// side of the loop. Built with the Euler operators alone (MVFS, three MEV, one
// MEF), so the only geometry that is not right is what a test puts there.
//
//   e0: V0 -> V1, e1: V1 -> V2, e2: V2 -> V3, e3: V0 -> V3 (as MEF runs it).
//
// Each edge's curve is a line between two points (`Spec::ends`), which are the
// vertices' positions unless a test moves them. `h[i]` is the halfedge of edge
// `i` running the way its curve runs (`along`); its twin runs against.

type Pc = Arc<dyn Curve2 + Send + Sync>;

#[derive(Clone)]
struct Spec {
    pos: [[f64; 3]; 4],
    /// Where each edge's curve starts and ends, if not at its vertices.
    ends: [Option<([f64; 3], [f64; 3])>; 4],
    /// The start of edge 0's parameter (its domain is `[shift, shift + 1]`).
    shift: f64,
    along: [Option<Pc>; 4],
    against: [Option<Pc>; 4],
    vertex_tol: [Option<f64>; 4],
    edge_tol: [Option<f64>; 4],
    surface: Arc<dyn Surface + Send + Sync>,
    /// `u = x * ux` on the surface (1 for the plane).
    ux: f64,
}

fn frame() -> Frame {
    let t = Tolerance::default();
    let (z, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    Frame::new(Point3::new(0.0, 0.0, 0.0), z, x, t).unwrap()
}

/// `S(u, v) = (u, v, 0)` with the given domains.
fn plane(u: (f64, f64), v: (f64, f64)) -> Arc<dyn Surface + Send + Sync> {
    let r = |(a, b): (f64, f64)| ParameterRange::new(a, b).unwrap();
    Arc::new(Plane::new(frame(), r(u), r(v), Tolerance::default()).unwrap())
}

/// A bilinear patch, `S(u, v) = (u / big_u, v, 0)` on `[0, 2 big_u] x [0, 2]`:
/// `|S_u| = 1 / big_u` and `|S_v| = 1`, both exact for `big_u` a power of two.
fn bilinear(big_u: f64) -> Arc<dyn Surface + Send + Sync> {
    let knots = |end: f64| KnotVector::new(1, vec![0.0, 0.0, end, end]).unwrap();
    // The net, control point (i, j) at i * nv + j.
    let points = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, 2.0, 0.0),
        Point3::new(2.0, 0.0, 0.0),
        Point3::new(2.0, 2.0, 0.0),
    ];
    Arc::new(NurbsSurface::new(knots(2.0 * big_u), knots(2.0), points, vec![1.0; 4]).unwrap())
}

impl Spec {
    /// The square on a roomy plane, `[-2, 2]` both ways.
    fn roomy() -> Spec {
        Spec::on(plane((-2.0, 2.0), (-2.0, 2.0)), 1.0)
    }

    fn on(surface: Arc<dyn Surface + Send + Sync>, ux: f64) -> Spec {
        Spec {
            pos: [
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 1.0, 0.0],
                [0.0, 1.0, 0.0],
            ],
            ends: [None; 4],
            shift: 0.0,
            along: [None, None, None, None],
            against: [None, None, None, None],
            vertex_tol: [None; 4],
            edge_tol: [None; 4],
            surface,
            ux,
        }
    }

    /// The corners an edge runs between, as indices of `pos`.
    fn between(i: usize) -> (usize, usize) {
        [(0, 1), (1, 2), (2, 3), (0, 3)][i]
    }

    fn curve_ends(&self, i: usize) -> ([f64; 3], [f64; 3]) {
        self.ends[i].unwrap_or_else(|| {
            let (a, b) = Spec::between(i);
            (self.pos[a], self.pos[b])
        })
    }

    /// Edge `i`'s curve: a line from its start to its end, by arc length.
    fn line(&self, i: usize) -> Line {
        let (a, b) = self.curve_ends(i);
        let d = Vector3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2]);
        let start = if i == 0 { self.shift } else { 0.0 };
        let origin = if i == 0 {
            // Exact for the axis-aligned edge 0.
            Point3::new(a[0] - d.normalized().unwrap().x * start, a[1], a[2])
        } else {
            Point3::new(a[0], a[1], a[2])
        };
        let domain = ParameterRange::new(start, start + d.length()).unwrap();
        Line::new(origin, d, domain, Tolerance::default()).unwrap()
    }

    /// The p-curve a correct body has for edge `i`: the curve's own path, in
    /// the surface's (u, v), with the curve's parameter.
    fn nominal(&self, i: usize) -> Pc {
        let line = self.line(i);
        let (a, _) = self.curve_ends(i);
        let dir = line
            .derivatives(line.domain().start(), 1)
            .unwrap()
            .get(1)
            .unwrap();
        let start = line.domain().start();
        let velocity = Vector2::new(dir.x * self.ux, dir.y);
        let origin = Point2::new(
            a[0] * self.ux - velocity.u * start,
            a[1] - velocity.v * start,
        );
        Arc::new(Line2::new(origin, velocity, line.domain()).unwrap())
    }
}

/// A body built from a spec, with the handles tests need.
struct Built {
    body: Body,
    /// The halfedge of each edge running with its curve.
    h: [Handle<HalfEdge>; 4],
    /// Its twin.
    t: [Handle<HalfEdge>; 4],
    e: [Handle<Edge>; 4],
}

fn build(spec: &Spec) -> Built {
    let geometry = |i: usize| EdgeGeometry {
        curve: Arc::new(spec.line(i)),
        along: spec.along[i].clone().unwrap_or_else(|| spec.nominal(i)),
        against: spec.against[i].clone().unwrap_or_else(|| spec.nominal(i)),
    };
    let point = |p: [f64; 3]| Point3::new(p[0], p[1], p[2]);
    let mut body = Body::new(IdSource::new());
    let rest = body
        .make_vertex_face_shell(point(spec.pos[0]), spec.surface.clone())
        .unwrap();
    // It encloses nothing, which a solid may not (S9).
    body.set_kind(rcad_topology::BodyKind::Sheet);
    let twin = |body: &Body, h| body.halfedges().get(h).unwrap().twin();
    let h0 = body
        .make_edge_vertex(Corner::LoneVertex(rest), point(spec.pos[1]), geometry(0))
        .unwrap();
    let t0 = twin(&body, h0);
    let h1 = body
        .make_edge_vertex(Corner::Before(t0), point(spec.pos[2]), geometry(1))
        .unwrap();
    let t1 = twin(&body, h1);
    let h2 = body
        .make_edge_vertex(Corner::Before(t1), point(spec.pos[3]), geometry(2))
        .unwrap();
    let t2 = twin(&body, h2);
    let h3 = body
        .make_edge_face(Corner::Before(h0), Corner::Before(t2), geometry(3), None)
        .unwrap();
    let t3 = twin(&body, h3);
    // The new face, on the other side of the loop, winds clockwise.
    let other = body.halfedges().get(h3).unwrap().parent_loop().unwrap();
    let face = body.loops().get(other).unwrap().face();
    body.set_face_sense(face, false).unwrap();

    let h = [h0, h1, h2, h3];
    let t = [t0, t1, t2, t3];
    let e = h.map(|x| body.halfedges().get(x).unwrap().edge());
    let v = [
        body.halfedges().get(h0).unwrap().origin(),
        body.halfedges().get(h1).unwrap().origin(),
        body.halfedges().get(h2).unwrap().origin(),
        body.halfedges().get(t2).unwrap().origin(),
    ];
    for i in 0..4 {
        assert_eq!(body.edges().get(e[i]).unwrap().halfedge(), h[i]);
        if let Some(x) = spec.vertex_tol[i] {
            body.set_vertex_tolerance(v[i], Some(x)).unwrap();
        }
        if let Some(x) = spec.edge_tol[i] {
            body.set_edge_tolerance(e[i], Some(x)).unwrap();
        }
    }
    Built { body, h, t, e }
}

// ------------------------------------------------------------ test p-curves

/// A line in (u, v) that is off by a fixed amount at chosen parameters, which
/// must be exact sample parameters. Not a `Line2`, so a loop made of it is
/// not wound by the structure check (which is what the checks under test
/// are for).
#[derive(Clone)]
struct Bumped {
    inner: Pc,
    /// `(t, (du, dv))`: at exactly `t` the point is moved by `(du, dv)`.
    at: Vec<(f64, (f64, f64))>,
}

impl Curve2 for Bumped {
    fn domain(&self) -> ParameterRange {
        self.inner.domain()
    }
    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        let p = self.inner.evaluate(t)?;
        let moved = self.at.iter().find(|(x, _)| *x == t).map(|(_, d)| *d);
        Ok(match moved {
            Some((du, dv)) => Point2::new(p.u + du, p.v + dv),
            None => p,
        })
    }
    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        self.inner.derivatives(t, order)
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

/// The nominal p-curve of the unit-length `edge` with its end moved by
/// `(du, dv)` (and its start where it was). Exact for powers of two.
fn end_moved(spec: &Spec, edge: usize, du: f64, dv: f64) -> Pc {
    let nominal = spec.nominal(edge);
    let line = nominal.as_any().downcast_ref::<Line2>().unwrap();
    let (o, v) = (line.origin(), line.velocity());
    assert_eq!(line.domain().length(), 1.0);
    let moved = Vector2::new(v.u + du, v.v + dv);
    Arc::new(Line2::new(o, moved, line.domain()).unwrap())
}

/// The same with its start moved by `(du, dv)` (and its end where it was).
fn start_moved(spec: &Spec, edge: usize, du: f64, dv: f64) -> Pc {
    let nominal = spec.nominal(edge);
    let line = nominal.as_any().downcast_ref::<Line2>().unwrap();
    let (o, v) = (line.origin(), line.velocity());
    assert_eq!(line.domain().length(), 1.0);
    let origin = Point2::new(o.u + du, o.v + dv);
    Arc::new(Line2::new(origin, Vector2::new(v.u - du, v.v - dv), line.domain()).unwrap())
}

/// The nominal p-curve of `edge`, moved by `(du, dv)` all along.
fn moved(spec: &Spec, edge: usize, du: f64, dv: f64) -> Pc {
    let nominal = spec.nominal(edge);
    let line = nominal.as_any().downcast_ref::<Line2>().unwrap();
    let o = line.origin();
    Arc::new(
        Line2::new(
            Point2::new(o.u + du, o.v + dv),
            line.velocity(),
            line.domain(),
        )
        .unwrap(),
    )
}

/// The nominal p-curve of `edge` with another domain.
fn redomained(spec: &Spec, edge: usize, domain: ParameterRange) -> Pc {
    let nominal = spec.nominal(edge);
    let line = nominal.as_any().downcast_ref::<Line2>().unwrap();
    Arc::new(Line2::new(line.origin(), line.velocity(), domain).unwrap())
}

/// The session's linear tolerance, `2^-12` mm, exactly.
const S: f64 = 1.0 / 4096.0;
/// The ulp of 1.
const EPS: f64 = 1.0 / 4503599627370496.0; // 2^-52

fn session() -> Tolerance {
    Tolerance::new(S, Tolerance::default().angular()).unwrap()
}

fn prev(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}
fn next(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

/// The fault, if the body has one.
fn check(b: &Built) -> Result<(), GeometricError> {
    b.body.validate_geometry(session())
}

fn misfit(r: Result<(), GeometricError>) -> Misfit {
    match r {
        Err(GeometricError::Misfit(m)) => m,
        other => panic!("expected a misfit, got {other:?}"),
    }
}

fn fault(
    kind: MisfitKind,
    entity: Entity,
    distance: f64,
    parameter: f64,
) -> Result<(), GeometricError> {
    Err(GeometricError::Misfit(Misfit {
        kind,
        entity,
        distance,
        parameter,
    }))
}

// ------------------------------------------------------------- the closed edge

/// A disc: one vertex at `(x, 0, 0)`, one closed edge whose curve is the unit
/// circle about the origin (it starts at `(1, 0, 0)`), and two faces on the
/// roomy plane. Returns the body, the halfedge running with the circle, and
/// the edge.
fn disc(
    x: f64,
    vertex_tol: Option<f64>,
    along: Option<Pc>,
) -> (Body, Handle<HalfEdge>, Handle<Edge>) {
    let plane = plane((-2.0, 2.0), (-2.0, 2.0));
    let turn = ParameterRange::FULL_TURN;
    let circle = Circle::new(frame(), 1.0, turn, Tolerance::default()).unwrap();
    let start = Vector2::new(1.0, 0.0);
    let round = Circle2::new(
        Point2::new(0.0, 0.0),
        start,
        Winding::CounterClockwise,
        turn,
    )
    .unwrap();
    let round: Pc = Arc::new(round);
    let along = along.unwrap_or_else(|| round.clone());
    let mut body = Body::new(IdSource::new());
    let rest = body
        .make_vertex_face_shell(Point3::new(x, 0.0, 0.0), plane)
        .unwrap();
    // It encloses nothing, which a solid may not (S9).
    body.set_kind(rcad_topology::BodyKind::Sheet);
    let h = body
        .make_edge_face(
            Corner::LoneVertex(rest),
            Corner::LoneVertex(rest),
            EdgeGeometry {
                curve: Arc::new(circle),
                along,
                against: round,
            },
            None,
        )
        .unwrap();
    let edge = body.halfedges().get(h).unwrap().edge();
    // The old face is left with the halfedge that runs against the circle.
    let old = body.loops().get(rest).unwrap().face();
    body.set_face_sense(old, false).unwrap();
    if let Some(t) = vertex_tol {
        let v = body.halfedges().get(h).unwrap().origin();
        body.set_vertex_tolerance(v, Some(t)).unwrap();
    }
    (body, h, edge)
}

// ------------------------------------------------------------------- helpers

/// The result of a gap `g` at corner V1 (between `h0`, ending, and `h1`,
/// starting): the first fault of the first loop.
fn apart(b: &Built, distance: f64, parameter: f64) -> Result<(), GeometricError> {
    fault(
        MisfitKind::PcurvesApart,
        Entity::HalfEdge(b.h[0]),
        distance,
        parameter,
    )
}

/// The three tolerances at corner V1: the vertex's, edge 0's and edge 1's.
#[derive(Clone, Copy)]
struct Stored {
    vertex: Option<f64>,
    e0: Option<f64>,
    e1: Option<f64>,
}

/// A gap at V1 of `a + b`: edge 0's curve ends `a` past the vertex and edge
/// 1's starts `b` short of it, both in x, and the p-curves follow their
/// curves. On the surface `surface` with `u = x * ux`.
fn corner(
    a: f64,
    b: f64,
    stored: Stored,
    surface: Arc<dyn Surface + Send + Sync>,
    ux: f64,
) -> Built {
    let mut spec = Spec::on(surface, ux);
    spec.ends[0] = Some(([0.0, 0.0, 0.0], [1.0 + a, 0.0, 0.0]));
    spec.ends[1] = Some(([1.0 - b, 0.0, 0.0], [1.0, 1.0, 0.0]));
    spec.vertex_tol[1] = stored.vertex;
    spec.edge_tol[0] = stored.e0;
    spec.edge_tol[1] = stored.e1;
    build(&spec)
}

fn on_plane(a: f64, b: f64, stored: Stored) -> Built {
    corner(a, b, stored, plane((-2.0, 2.0), (-2.0, 2.0)), 1.0)
}

const NOTHING: Stored = Stored {
    vertex: None,
    e0: None,
    e1: None,
};

/// The three rows of a threshold `T` reached as `a + b`: at `T` fails, `b`
/// one ulp smaller passes, `b` one ulp larger fails. `make` builds the body.
fn around(name: &str, t: f64, a: f64, b: f64, make: &dyn Fn(f64, f64) -> Built) {
    assert_eq!(a + b, t, "{name}: the row is set up wrong");
    let at = make(a, b);
    assert_eq!(check(&at), apart(&at, t, 1.0 + a), "{name}: at");
    assert_eq!(check(&make(a, b - EPS)), Ok(()), "{name}: under");
    let over = make(a, b + EPS);
    assert_eq!(check(&over), apart(&over, t + EPS, 1.0 + a), "{name}: over");
}

// ----------------------------------------------------------------- the gap

#[test]
fn a_gap_of_the_session_tolerance_on_a_unit_plane_fails() {
    // g = s fails (strict), s - 2^-52 passes, s + 2^-52 fails.
    around("plane", S, S / 2.0, S / 2.0, &|a, b| {
        on_plane(a, b, NOTHING)
    });
}

#[test]
fn a_correct_loop_has_no_gap() {
    assert_eq!(check(&on_plane(0.0, 0.0, NOTHING)), Ok(()));
}

#[test]
fn a_gap_on_the_other_side_is_the_same() {
    // The p-curve of edge 0 ends short of the corner and edge 1's starts
    // past it, so du is positive; the size is what counts.
    let at = on_plane(-S / 2.0, -S / 2.0, NOTHING);
    assert_eq!(check(&at), apart(&at, S, 1.0 - S / 2.0));
    assert_eq!(check(&on_plane(-S / 2.0, -S / 2.0 + EPS, NOTHING)), Ok(()));
}

// -------------------------------------------------------------------- scaled

#[test]
fn scaled_by_a_surface_that_stretches_u() {
    // U = 1/4: |S_u| = 4, so a gap g in space is g / 4 in u. In parameter
    // units the gap at the threshold is 4 times too small to reach s.
    around("stretch", S, S / 2.0, S / 2.0, &|a, b| {
        corner(a, b, NOTHING, bilinear(0.25), 0.25)
    });
}

#[test]
fn scaled_by_a_surface_that_shrinks_u() {
    // U = 4: |S_u| = 1/4, so the gap in u is 4 g: in parameter units the
    // gap just under the threshold is already over s.
    around("shrink", S, S / 2.0, S / 2.0, &|a, b| {
        corner(a, b, NOTHING, bilinear(4.0), 4.0)
    });
}

#[test]
fn scaled_the_tolerance_sources_work_on_the_patch_too() {
    let four = Stored {
        vertex: Some(4.0 * S),
        e0: None,
        e1: None,
    };
    for (u, ux) in [(0.25, 0.25), (4.0, 4.0)] {
        around("patch vertex 4s", 4.0 * S, 2.0 * S, 2.0 * S, &|a, b| {
            corner(a, b, four, bilinear(u), ux)
        });
    }
}

#[test]
fn scaled_the_patch_derivatives_are_exact() {
    // The oracle of the two tests above: |S_u| is 4 and 1/4 exactly.
    for (u, speed) in [(0.25, 4.0), (4.0, 0.25)] {
        let d = bilinear(u).derivatives(u, 0.5, 1).unwrap();
        assert_eq!(d.get(1, 0).unwrap().length(), speed);
        assert_eq!(d.get(0, 1).unwrap().length(), 1.0);
    }
}

// ----------------------------------------------------------------- tolerance

#[test]
fn tolerance_from_the_vertex_alone() {
    // The vertex stores 4s, both edges the session's s: a = b = 2s (each
    // within the vertex's reach, so no other check faults).
    let stored = Stored {
        vertex: Some(4.0 * S),
        ..NOTHING
    };
    around("vertex", 4.0 * S, 2.0 * S, 2.0 * S, &|a, b| {
        on_plane(a, b, stored)
    });
}

#[test]
fn tolerance_from_the_first_edge_alone() {
    // Edge 0 stores 4s. Edge 1 and the vertex are at s, so b is under s and
    // a is the rest.
    let stored = Stored {
        e0: Some(4.0 * S),
        ..NOTHING
    };
    around("e0", 4.0 * S, 3.5 * S, 0.5 * S, &|a, b| {
        on_plane(a, b, stored)
    });
}

#[test]
fn tolerance_from_the_second_edge_alone() {
    let stored = Stored {
        e1: Some(4.0 * S),
        ..NOTHING
    };
    around("e1", 4.0 * S, 0.5 * S, 3.5 * S, &|a, b| {
        on_plane(a, b, stored)
    });
}

#[test]
fn tolerance_is_the_larger_of_the_three_not_their_sum() {
    // Vertex and edge 0 both store 4s: the tolerance is 4s, not 8s.
    let stored = Stored {
        vertex: Some(4.0 * S),
        e0: Some(4.0 * S),
        e1: None,
    };
    around("vertex and e0", 4.0 * S, 2.0 * S, 2.0 * S, &|a, b| {
        on_plane(a, b, stored)
    });
    // 5s is between the larger and the sum.
    let over = on_plane(2.5 * S, 2.5 * S, stored);
    assert_eq!(check(&over), apart(&over, 5.0 * S, 1.0 + 2.5 * S));
}

#[test]
fn tolerance_with_all_three_different_is_the_largest() {
    // 2s, 4s, 3s: the largest is 4s. a < max(2s, 4s), b < max(2s, 3s).
    let stored = Stored {
        vertex: Some(2.0 * S),
        e0: Some(4.0 * S),
        e1: Some(3.0 * S),
    };
    around("2s 4s 3s", 4.0 * S, 2.5 * S, 1.5 * S, &|a, b| {
        on_plane(a, b, stored)
    });
    let stored = Stored {
        vertex: Some(4.0 * S),
        e0: Some(2.0 * S),
        e1: Some(3.0 * S),
    };
    around("4s 2s 3s", 4.0 * S, 2.0 * S, 2.0 * S, &|a, b| {
        on_plane(a, b, stored)
    });
    let stored = Stored {
        vertex: Some(3.0 * S),
        e0: Some(2.0 * S),
        e1: Some(4.0 * S),
    };
    around("3s 2s 4s", 4.0 * S, 1.5 * S, 2.5 * S, &|a, b| {
        on_plane(a, b, stored)
    });
}

#[test]
fn tolerance_a_stored_value_at_or_below_the_session_acts_as_the_session() {
    // s / 2 and prev(s) stored on all three: the tolerance is s, so g = s
    // fails and s - 2^-52 passes. Read as given, the second would fail.
    for x in [S / 2.0, prev(S), S] {
        let all = Stored {
            vertex: Some(x),
            e0: Some(x),
            e1: Some(x),
        };
        around("stored below", S, S / 2.0, S / 2.0, &|a, b| {
            on_plane(a, b, all)
        });
    }
}

#[test]
fn tolerance_a_stored_value_just_above_the_session_widens_it() {
    // next(s) on the vertex: g = s now passes.
    let wide = Stored {
        vertex: Some(next(S)),
        ..NOTHING
    };
    assert_eq!(check(&on_plane(S / 2.0, S / 2.0, wide)), Ok(()));
}

#[test]
fn a_loose_entity_elsewhere_does_not_widen_the_corner() {
    // Everything but V1 and edges 0 and 1 stores 4s: the gap at V1 of s
    // still fails.
    let mut spec = Spec::roomy();
    spec.ends[0] = Some(([0.0, 0.0, 0.0], [1.0 + S / 2.0, 0.0, 0.0]));
    spec.ends[1] = Some(([1.0 - S / 2.0, 0.0, 0.0], [1.0, 1.0, 0.0]));
    for i in [0, 2, 3] {
        spec.vertex_tol[i] = Some(4.0 * S);
    }
    for i in [2, 3] {
        spec.edge_tol[i] = Some(4.0 * S);
    }
    let b = build(&spec);
    assert_eq!(check(&b), apart(&b, S, 1.0 + S / 2.0));
}

// --------------------------------------------------------------------- order

/// A plane `[0, 2] x [0, 1]`: room to the right of the square, and its other
/// three sides on the boundary.
fn wide() -> Spec {
    Spec::on(plane((0.0, 2.0), (0.0, 1.0)), 1.0)
}

/// A p-curve gap of `S` at one corner: the end of the halfedge before it
/// moved by `-S / 2` along the loop's direction in x or y, the start of the
/// halfedge after it by `+S / 2`. Each p-curve is within `S / 2` of its curve.
///
/// `corner` is the vertex index: 0..4.
fn split_gap(spec: &mut Spec, corner: usize, half: f64) {
    // The halfedges of loop 0 (`along` of edges 0, 1, 2, `against` of 3) and
    // of loop 1 (`along` of edge 3, `against` of 2, 1, 0) meeting there.
    match corner {
        // V0: (t3, h0) in loop 0; (t0, h3) in loop 1.
        0 => {
            spec.against[3] = Some(start_moved(spec, 3, -half, 0.0));
            spec.along[0] = Some(start_moved(spec, 0, half, 0.0));
        }
        // V1: (h0, h1) in loop 0; (t1, t0) in loop 1.
        1 => {
            spec.along[0] = Some(end_moved(spec, 0, half, 0.0));
            spec.along[1] = Some(start_moved(spec, 1, -half, 0.0));
        }
        // V3: (h2, t3) in loop 0, the closing corner.
        3 => {
            spec.along[2] = Some(end_moved(spec, 2, -half, 0.0));
            spec.against[3] = Some(end_moved(spec, 3, half, 0.0));
        }
        _ => unreachable!(),
    }
}

/// The corner order of loop 0, as the Euler operators leave it: the loop
/// starts at `t3`, so the corners are (t3, h0) at V0, (h0, h1) at V1,
/// (h1, h2) at V2, (h2, t3) at V3, the last back to the first halfedge.
fn first_loop_starts_at_t3(b: &Built) {
    let first = b.body.loops().iter().next().unwrap().1;
    assert_eq!(first.boundary(), LoopBoundary::HalfEdges(b.t[3]));
    assert_eq!(
        b.body.halfedges().get(b.h[0]).unwrap().parent_loop(),
        Some(b.body.loops().iter().next().unwrap().0)
    );
}

#[test]
fn order_the_first_corner_is_the_first_halfedge_with_its_next() {
    let mut spec = Spec::roomy();
    split_gap(&mut spec, 0, S / 2.0);
    let b = build(&spec);
    first_loop_starts_at_t3(&b);
    assert_eq!(
        check(&b),
        fault(MisfitKind::PcurvesApart, Entity::HalfEdge(b.t[3]), S, 0.0)
    );
}

#[test]
fn order_the_closing_corner_back_to_the_first_halfedge_is_checked() {
    let mut spec = Spec::roomy();
    split_gap(&mut spec, 3, S / 2.0);
    let b = build(&spec);
    first_loop_starts_at_t3(&b);
    // The end of h2 (edge 2's parameter 1), then the start of t3.
    assert_eq!(
        check(&b),
        fault(MisfitKind::PcurvesApart, Entity::HalfEdge(b.h[2]), S, 1.0)
    );
}

#[test]
fn order_corners_go_from_the_first_halfedge_not_from_the_closing_one() {
    // Faults at V1 and at the closing corner: V1's comes first.
    let mut spec = Spec::roomy();
    split_gap(&mut spec, 1, S / 2.0);
    split_gap(&mut spec, 3, S / 2.0);
    let b = build(&spec);
    assert_eq!(check(&b), apart(&b, S, 1.0));
    // Faults at the first corner and the closing one: the first. Edge 3's
    // halfedge in loop 0 is part of both, so its p-curve has both ends moved.
    let mut spec = Spec::roomy();
    split_gap(&mut spec, 0, S / 2.0);
    split_gap(&mut spec, 3, S / 2.0);
    let line = *spec.nominal(3).as_any().downcast_ref::<Line2>().unwrap();
    let origin = Point2::new(line.origin().u - S / 2.0, line.origin().v);
    let velocity = Vector2::new(S, line.velocity().v);
    spec.against[3] = Some(Arc::new(
        Line2::new(origin, velocity, line.domain()).unwrap(),
    ));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(MisfitKind::PcurvesApart, Entity::HalfEdge(b.t[3]), S, 0.0)
    );
}

#[test]
fn order_loops_in_storage_order_the_second_when_the_first_is_right() {
    // The gap at V1 of loop 1 only (the halfedges against edges 0 and 1):
    // (t1, t0). End of t1 is the start of edge 1's parameter, 0.
    let mut spec = Spec::roomy();
    spec.against[0] = Some(end_moved(&spec, 0, S / 2.0, 0.0));
    spec.against[1] = Some(start_moved(&spec, 1, -S / 2.0, 0.0));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(MisfitKind::PcurvesApart, Entity::HalfEdge(b.t[1]), S, 0.0)
    );
}

#[test]
fn order_loops_in_storage_order_the_first_wins_over_a_worse_second() {
    // Loop 0 has a gap of 1.5 s and loop 1 one of s: loop 0's is reported.
    let mut spec = Spec::roomy();
    spec.along[0] = Some(end_moved(&spec, 0, 0.75 * S, 0.0));
    spec.along[1] = Some(start_moved(&spec, 1, -0.75 * S, 0.0));
    spec.against[0] = Some(end_moved(&spec, 0, S / 2.0, 0.0));
    spec.against[1] = Some(start_moved(&spec, 1, -S / 2.0, 0.0));
    let b = build(&spec);
    first_loop_starts_at_t3(&b);
    assert_eq!(check(&b), apart(&b, 1.5 * S, 1.0));
    // And the other way round: loop 0 at s, loop 1 at 1.5 s: still loop 0.
    let mut spec = Spec::roomy();
    spec.against[0] = Some(end_moved(&spec, 0, 0.75 * S, 0.0));
    spec.against[1] = Some(start_moved(&spec, 1, -0.75 * S, 0.0));
    spec.along[0] = Some(end_moved(&spec, 0, S / 2.0, 0.0));
    spec.along[1] = Some(start_moved(&spec, 1, -S / 2.0, 0.0));
    let b = build(&spec);
    assert_eq!(check(&b), apart(&b, S, 1.0));
}

#[test]
fn a_loop_of_one_halfedge_is_a_corner_with_itself() {
    // A disc: edge a closed circle. Its p-curve ends where it starts, to
    // within the rounding of cos and sin at 2 pi.
    let (body, _, _) = disc(1.0, None, None);
    assert_eq!(body.validate_geometry(session()), Ok(()));
    // The p-curve's start is moved by -s/2 and its end by +s/2, each within
    // the edge's tolerance of the circle, so the edge checks pass; the gap is
    // s (to 1e-27 relative: the y gap is 2.4e-16, which `f64` cannot add to
    // s), so the loop fails.
    let round = Circle2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(1.0, 0.0),
        Winding::CounterClockwise,
        ParameterRange::FULL_TURN,
    )
    .unwrap();
    let end = ParameterRange::FULL_TURN.end();
    let along: Pc = Arc::new(Bumped {
        inner: Arc::new(round),
        at: vec![(0.0, (-S / 2.0, 0.0)), (end, (S / 2.0, 0.0))],
    });
    let (body, h, _) = disc(1.0, None, Some(along));
    let m = misfit(body.validate_geometry(session()));
    assert_eq!(
        (m.kind, m.entity, m.parameter),
        (MisfitKind::PcurvesApart, Entity::HalfEdge(h), end)
    );
    assert_eq!(m.distance, S);
}

#[test]
fn order_loop_faults_come_after_every_edge_fault() {
    // A gap at V1 and then each kind of edge fault in turn, elsewhere, in
    // later halfedges and edges.
    let gap = |spec: &mut Spec| split_gap(spec, 1, S / 2.0);
    let apart_alone = {
        let mut spec = wide();
        gap(&mut spec);
        let b = build(&spec);
        assert_eq!(misfit(check(&b)).kind, MisfitKind::PcurvesApart);
        b
    };
    drop(apart_alone);

    // PcurveOffCurve on the last edge's p-curve.
    let mut spec = wide();
    gap(&mut spec);
    spec.along[3] = Some(moved(&spec, 3, 2.0 * S, 0.0));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(b.h[3]),
            2.0 * S,
            0.0
        )
    );

    // VertexOffCurve at the last vertex: V3 is 2s short of edge 2's end.
    let mut spec = wide();
    gap(&mut spec);
    spec.pos[3] = [0.0, 1.0 - 2.0 * S, 0.0];
    spec.ends[2] = Some(([1.0, 1.0, 0.0], [0.0, 1.0, 0.0]));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::VertexOffCurve,
            Entity::Edge(b.e[2]),
            2.0 * S,
            1.0
        )
    );

    // PcurveOutsideSurface on the last edge (u one ulp below 0).
    let mut spec = wide();
    gap(&mut spec);
    spec.along[3] = Some(moved(&spec, 3, -EPS, 0.0));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOutsideSurface,
            Entity::HalfEdge(b.h[3]),
            EPS,
            0.0
        )
    );

    // PcurveRange on the last edge's p-curve, one ulp short at the end.
    let mut spec = wide();
    gap(&mut spec);
    let end = spec.line(3).domain().end();
    spec.along[3] = Some(redomained(
        &spec,
        3,
        ParameterRange::new(0.0, prev(end)).unwrap(),
    ));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveRange,
            Entity::HalfEdge(b.h[3]),
            end - prev(end),
            end
        )
    );
}

#[test]
fn order_a_structure_fault_comes_before_a_gap() {
    let mut spec = Spec::roomy();
    split_gap(&mut spec, 1, S / 2.0);
    spec.vertex_tol[2] = Some(next(10.0 * S));
    let b = build(&spec);
    let expected = b.body.validate(session()).unwrap_err();
    assert_eq!(check(&b), Err(GeometricError::Structure(expected)));
}
