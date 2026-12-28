//! `Body::validate_geometry`, the edge checks of S3a, at their boundaries.
//! Written before the code, through the public API only.
//!
//! Every distance below is an exact binary fraction, so the answer to "is it
//! under the tolerance" is known without rounding:
//!
//! - the session is `s = 2^-12` (bits `0x3f30000000000000`); `prev(s)` and
//!   `next(s)` are the floats just below and above it, `s -+ 2^-65`;
//! - the shapes are a plane with origin 0 and unit axes, so `S(u, v) = (u, v,
//!   0)`, and lines along the axes, so a curve's point is exact;
//! - a coordinate near 1 has an ulp of `2^-52`, so `1 + s - 2^-52` and
//!   `1 + s + 2^-52` are the neighbours of `1 + s`, each a distance from 1 of
//!   `s -+ 2^-52` exactly. The values were worked out with Python `Fraction`s, and
//!   the constants are asserted against the arithmetic in
//!   `the_constants_are_what_they_are_said_to_be`:
//!
//!   | value        | hex bits             |
//!   |--------------|----------------------|
//!   | `s`          | `0x3f30000000000000` |
//!   | `prev(s)`    | `0x3f2fffffffffffff` |
//!   | `next(s)`    | `0x3f30000000000001` |
//!   | `1 + s`      | `0x3ff0010000000000` |
//!   | `1 + s - e`  | `0x3ff000ffffffffff` |
//!   | `1 + s + e`  | `0x3ff0010000000001` |
//!   | `10 s`       | `0x3f64000000000000` |
//!   | `1 - s`      | `0x3feffe0000000000` |
//!   | `1 - s + e/2`| `0x3feffe0000000001` |
//!
//! The rules under test, all strict (`<`, so exactly at the tolerance is a
//! fault):
//!
//! - a vertex against the end of its edge's curve: at the larger of the
//!   vertex's and the edge's effective tolerances; a stored value at or below
//!   the session's acts as the session's;
//! - a p-curve against the curve: at the edge's effective tolerance only,
//!   plus the allowance for rounding, `a = 64 * 2^-52 = 2^-46` for a curve
//!   whose coordinates are at most 1 (see `geometric_rounding.rs`);
//! - a p-curve's range must equal the curve's, exactly;
//! - a p-curve must stay in the surface's domain, ends included;
//! - the order of faults.
//!
//! Mutations these tests must catch, and the test that catches each:
//! - `<=` for `<` in either comparison: every `x == T` row;
//! - the vertex's tolerance not read, or the edge's not read:
//!   `vertex_end_*` (both orders);
//! - the smaller, or the sum, of the two tolerances for the larger: the
//!   `vertex_2s_edge_s` style rows use a tolerance of `2s` on one side only,
//!   so the smaller would give `s`; the sum is caught by
//!   `the_larger_of_the_two_is_used_not_their_sum` (a stored value on each);
//! - a stored value below the session's read as given:
//!   `a_stored_value_below_the_session_acts_as_the_session`;
//! - a vertex's stored value widening the p-curve check:
//!   `pcurve_*_vertex_*`;
//! - `<` for `<=` in the range or the domain, or a tolerance in parameter
//!   space: `range_*`, `domain_*`;
//! - the checks in another order, the last fault instead of the first:
//!   `order_*`.

use geometry::{
    Circle, Circle2, Curve, Curve2, Curve2Derivatives, Frame, GeometryError, Line, Line2,
    ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsSurface};
use rcad_topology::{
    Body, Corner, Edge, EdgeGeometry, Entity, Fault, GeometricError, HalfEdge, Handle, IdSource,
    Misfit, MisfitKind, ValidationError, Vertex,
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
    /// The square on the plane `[0, 1] x [0, 1]`.
    fn unit() -> Spec {
        Spec::on(plane((0.0, 1.0), (0.0, 1.0)), 1.0)
    }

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
    v: [Handle<Vertex>; 4],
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
    Built { body, h, t, e, v }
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

fn bumped(spec: &Spec, edge: usize, at: &[(f64, (f64, f64))]) -> Pc {
    Arc::new(Bumped {
        inner: spec.nominal(edge),
        at: at.to_vec(),
    })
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
/// The allowance for rounding in the check of the surface at a p-curve, at a
/// curve whose coordinates are at most 1: `64 * 2^-52 = 2^-46`.
const A: f64 = 64.0 * EPS;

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

/// One vertex offset case: which vertex, how far, what each stores.
struct Case {
    /// Stored tolerance of the vertex at the end being checked.
    vertex: Option<f64>,
    /// Stored tolerance of the edge.
    edge: Option<f64>,
}

/// Edge 0 with its end vertex (V1) at `1 + x` while the curve ends at 1.
fn end_offset(x: f64, case: &Case) -> Built {
    let mut spec = Spec::roomy();
    spec.pos[1] = [1.0 + x, 0.0, 0.0];
    spec.ends[0] = Some(([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]));
    spec.vertex_tol[1] = case.vertex;
    spec.edge_tol[0] = case.edge;
    build(&spec)
}

/// Edge 0 with its start vertex (V0) at `x` while the curve starts at 0.
fn start_offset(x: f64, case: &Case) -> Built {
    let mut spec = Spec::roomy();
    spec.pos[0] = [x, 0.0, 0.0];
    spec.ends[0] = Some(([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]));
    spec.vertex_tol[0] = case.vertex;
    spec.edge_tol[0] = case.edge;
    build(&spec)
}

fn off_end(b: &Built, distance: f64) -> Result<(), GeometricError> {
    fault(
        MisfitKind::VertexOffCurve,
        Entity::Edge(b.e[0]),
        distance,
        1.0,
    )
}

fn off_start(b: &Built, distance: f64) -> Result<(), GeometricError> {
    fault(
        MisfitKind::VertexOffCurve,
        Entity::Edge(b.e[0]),
        distance,
        0.0,
    )
}

/// The cases of the brief: what is stored on each side and the tolerance that
/// results (`max(s, stored)`, where `prev(s)` acts as `s`).
fn cases() -> Vec<(&'static str, Case, f64)> {
    let c = |vertex, edge| Case { vertex, edge };
    vec![
        ("none", c(None, None), S),
        ("vertex 2s", c(Some(2.0 * S), None), 2.0 * S),
        ("edge 2s", c(None, Some(2.0 * S)), 2.0 * S),
        ("vertex s", c(Some(S), None), S),
        ("edge s", c(None, Some(S)), S),
        ("vertex prev(s)", c(Some(prev(S)), None), S),
        ("edge prev(s)", c(None, Some(prev(S))), S),
        // Both sides stored below the session's: neither may be read as given.
        ("both prev(s)", c(Some(prev(S)), Some(prev(S))), S),
        ("both s/2", c(Some(S / 2.0), Some(S / 2.0)), S),
        ("vertex next(s)", c(Some(next(S)), None), next(S)),
        ("edge next(s)", c(None, Some(next(S))), next(S)),
    ]
}

// ------------------------------------------------------------------ constants

#[test]
fn the_constants_are_what_they_are_said_to_be() {
    assert_eq!(S.to_bits(), 0x3f30_0000_0000_0000);
    assert_eq!(prev(S).to_bits(), 0x3f2f_ffff_ffff_ffff);
    assert_eq!(next(S).to_bits(), 0x3f30_0000_0000_0001);
    assert_eq!((1.0 + S).to_bits(), 0x3ff0_0100_0000_0000);
    assert_eq!((1.0 + S - EPS).to_bits(), 0x3ff0_00ff_ffff_ffff);
    assert_eq!((1.0 + S + EPS).to_bits(), 0x3ff0_0100_0000_0001);
    assert_eq!((10.0 * S).to_bits(), 0x3f64_0000_0000_0000);
    assert_eq!((1.0 - S).to_bits(), 0x3fef_fe00_0000_0000);
    assert_eq!((1.0 - S + EPS / 2.0).to_bits(), 0x3fef_fe00_0000_0001);
    // The ulp of 1.
    assert_eq!(next(1.0) - 1.0, EPS);
    assert_eq!(2.0 - prev(2.0), EPS);
}

#[test]
fn a_correct_body_passes_on_every_surface_used_here() {
    for spec in [
        Spec::unit(),
        Spec::roomy(),
        Spec::on(bilinear(0.25), 0.25),
        Spec::on(bilinear(4.0), 4.0),
    ] {
        assert_eq!(check(&build(&spec)), Ok(()));
    }
}

// ------------------------------------------------------ vertex against curve

#[test]
fn vertex_end_at_the_tolerance_fails_one_ulp_under_passes_one_over_fails() {
    // The vertex is `T` from the curve's end, near 1 (ulp 2^-52): `T` fails
    // (strict), `T - 2^-52` passes, `T + 2^-52` fails. For `T = s` these
    // are the positions `1 + s`, `1 + s - e`, `1 + s + e` of the table.
    for (name, case, t) in cases() {
        // Near 1 only offsets that are a multiple of 2^-52 exist: `next(s)`
        // is not one (it is tested at the start vertex, below).
        if (1.0 + t) - 1.0 != t {
            continue;
        }
        let at = end_offset(t, &case);
        assert_eq!(check(&at), off_end(&at, t), "{name}: at");
        let under = end_offset(t - EPS, &case);
        assert_eq!(check(&under), Ok(()), "{name}: under");
        let over = end_offset(t + EPS, &case);
        assert_eq!(check(&over), off_end(&over, t + EPS), "{name}: over");
    }
}

#[test]
fn vertex_end_in_the_plain_case_is_the_table_positions() {
    // The same rows with the positions written out, not computed.
    let none = Case {
        vertex: None,
        edge: None,
    };
    let at = end_offset(f64::from_bits(0x3ff0_0100_0000_0000) - 1.0, &none);
    assert_eq!(
        at.body.vertices().get(at.v[1]).unwrap().position().x,
        1.0 + S
    );
    assert_eq!(check(&at), off_end(&at, S));
    let under = end_offset(f64::from_bits(0x3ff0_00ff_ffff_ffff) - 1.0, &none);
    assert_eq!(check(&under), Ok(()));
    let over = end_offset(f64::from_bits(0x3ff0_0100_0000_0001) - 1.0, &none);
    assert_eq!(check(&over), off_end(&over, S + EPS));
}

#[test]
fn vertex_start_at_the_tolerance_fails_the_floats_either_side_decide() {
    // Near 0 the neighbours of `T` are the next floats: `prev(T)` passes and
    // `next(T)` fails. This is where a stored `prev(s)` read as given (and
    // not as the session's `s`) would fail `prev(s)`.
    for (name, case, t) in cases() {
        let at = start_offset(t, &case);
        assert_eq!(check(&at), off_start(&at, t), "{name}: at");
        let under = start_offset(prev(t), &case);
        assert_eq!(check(&under), Ok(()), "{name}: under");
        let over = start_offset(next(t), &case);
        assert_eq!(check(&over), off_start(&over, next(t)), "{name}: over");
    }
}

#[test]
fn a_stored_value_below_the_session_acts_as_the_session() {
    // `prev(s)` stored: a vertex `prev(s)` away passes (the tolerance is `s`),
    // `s` away fails. Read as given, the first would fail.
    for case in [
        Case {
            vertex: Some(prev(S)),
            edge: None,
        },
        Case {
            vertex: None,
            edge: Some(prev(S)),
        },
        Case {
            vertex: Some(S),
            edge: None,
        },
        Case {
            vertex: None,
            edge: Some(S),
        },
    ] {
        assert_eq!(check(&start_offset(prev(S), &case)), Ok(()));
        let at = start_offset(S, &case);
        assert_eq!(check(&at), off_start(&at, S));
    }
}

#[test]
fn a_stored_value_one_ulp_above_the_session_widens_by_that_ulp() {
    // `next(s)` stored: `s` away passes, which it does not with nothing
    // stored.
    let wide = Case {
        vertex: Some(next(S)),
        edge: None,
    };
    assert_eq!(check(&start_offset(S, &wide)), Ok(()));
    let none = Case {
        vertex: None,
        edge: None,
    };
    let at = start_offset(S, &none);
    assert_eq!(check(&at), off_start(&at, S));
}

#[test]
fn the_larger_of_the_two_is_used_not_their_sum() {
    // Vertex and edge both store 2s: the tolerance is 2s. A sum would be 4s.
    let both = Case {
        vertex: Some(2.0 * S),
        edge: Some(2.0 * S),
    };
    let at = end_offset(2.0 * S, &both);
    assert_eq!(check(&at), off_end(&at, 2.0 * S));
    assert_eq!(check(&end_offset(2.0 * S - EPS, &both)), Ok(()));
    // 3s: between the larger (2s) and the sum (4s).
    let over = end_offset(3.0 * S, &both);
    assert_eq!(check(&over), off_end(&over, 3.0 * S));
    // Different values: 2s and 3s, so the larger is 3s, the smaller 2s.
    let mixed = Case {
        vertex: Some(2.0 * S),
        edge: Some(3.0 * S),
    };
    assert_eq!(check(&end_offset(3.0 * S - EPS, &mixed)), Ok(()));
    let at = end_offset(3.0 * S, &mixed);
    assert_eq!(check(&at), off_end(&at, 3.0 * S));
    let swapped = Case {
        vertex: Some(3.0 * S),
        edge: Some(2.0 * S),
    };
    assert_eq!(check(&end_offset(3.0 * S - EPS, &swapped)), Ok(()));
    let at = end_offset(3.0 * S, &swapped);
    assert_eq!(check(&at), off_end(&at, 3.0 * S));
}

#[test]
fn the_offset_below_the_curve_end_is_measured_the_same() {
    // 1 - s: exactly s away, on the other side. `1 - s + 2^-53` is one float
    // nearer (the ulp below 1 is 2^-53).
    let none = Case {
        vertex: None,
        edge: None,
    };
    let at = end_offset(-S, &none);
    assert_eq!(
        at.body.vertices().get(at.v[1]).unwrap().position().x,
        1.0 - S
    );
    assert_eq!(check(&at), off_end(&at, S));
    let under = end_offset(-S + EPS / 2.0, &none);
    assert_eq!(
        under
            .body
            .vertices()
            .get(under.v[1])
            .unwrap()
            .position()
            .x
            .to_bits(),
        0x3fef_fe00_0000_0001
    );
    assert_eq!(check(&under), Ok(()));
    let over = end_offset(-S - EPS / 2.0, &none);
    assert_eq!(check(&over), off_end(&over, S + EPS / 2.0));
}

#[test]
fn a_vertex_off_the_curve_in_y_or_z_is_measured_in_three_dimensions() {
    // Offsets in two axes: (s/2, s/2 * sqrt(3)) has length s only in reals,
    // so use an axis each way with exact squares instead: 3-4-5 scaled by
    // s/5 is not exact either. Take one axis at a time at the boundary.
    for axis in [1, 2] {
        let mut spec = Spec::roomy();
        spec.pos[1][axis] = S;
        spec.ends[0] = Some(([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]));
        let at = build(&spec);
        assert_eq!(check(&at), off_end(&at, S), "axis {axis}");
        spec.pos[1][axis] = prev(S);
        assert_eq!(check(&build(&spec)), Ok(()), "axis {axis}");
    }
}

// ------------------------------------------------------------- growth limit

#[test]
fn an_edge_stored_at_the_growth_limit_reaches_the_geometry_checks() {
    // 10s is allowed by `validate`, and then it is the tolerance: 9s away
    // passes and 10s away fails (strict), which shows the check ran.
    let limit = Case {
        vertex: None,
        edge: Some(10.0 * S),
    };
    assert_eq!(check(&end_offset(0.0, &limit)), Ok(()));
    assert_eq!(check(&end_offset(9.0 * S, &limit)), Ok(()));
    let at = end_offset(10.0 * S, &limit);
    assert_eq!(check(&at), off_end(&at, 10.0 * S));
    let vertex = Case {
        vertex: Some(10.0 * S),
        edge: None,
    };
    assert_eq!(check(&end_offset(9.0 * S, &vertex)), Ok(()));
    let at = end_offset(10.0 * S, &vertex);
    assert_eq!(check(&at), off_end(&at, 10.0 * S));
}

#[test]
fn one_step_above_the_growth_limit_is_a_structure_fault_before_any_misfit() {
    let t = session();
    let too_loose = next(10.0 * S);
    // An edge, with a misfit present (the vertex 20s away).
    let edge = Case {
        vertex: None,
        edge: Some(too_loose),
    };
    let b = end_offset(20.0 * S, &edge);
    let expected = ValidationError {
        fault: Fault::ToleranceTooLoose,
        entity: Entity::Edge(b.e[0]),
    };
    assert_eq!(b.body.validate(t), Err(expected));
    assert_eq!(check(&b), Err(GeometricError::Structure(expected)));
    // A vertex.
    let vertex = Case {
        vertex: Some(too_loose),
        edge: None,
    };
    let b = end_offset(20.0 * S, &vertex);
    let expected = ValidationError {
        fault: Fault::ToleranceTooLoose,
        entity: Entity::Vertex(b.v[1]),
    };
    assert_eq!(check(&b), Err(GeometricError::Structure(expected)));
}

#[test]
fn a_structure_fault_comes_before_a_range_fault_too() {
    // The p-curve's range is wrong and the edge's stored value is over the
    // limit: the structure fault is the answer.
    let mut spec = Spec::roomy();
    spec.along[0] = Some(redomained(
        &spec,
        0,
        ParameterRange::new(next(0.0), 1.0).unwrap(),
    ));
    spec.edge_tol[0] = Some(next(10.0 * S));
    let b = build(&spec);
    let expected = b.body.validate(session()).unwrap_err();
    assert_eq!(expected.fault, Fault::ToleranceTooLoose);
    assert_eq!(check(&b), Err(GeometricError::Structure(expected)));
}

// ------------------------------------------------------ p-curve against curve

/// The nominal p-curve of `edge`, whose domain starts at 0, with its end moved
/// by `dv` in v and its start where it was.
fn end_moved(spec: &Spec, edge: usize, dv: f64) -> Pc {
    let nominal = spec.nominal(edge);
    let line = nominal.as_any().downcast_ref::<Line2>().unwrap();
    let (velocity, domain) = (line.velocity(), line.domain());
    let turned = Vector2::new(velocity.u, velocity.v + dv / domain.end());
    Arc::new(Line2::new(line.origin(), turned, domain).unwrap())
}

/// Edge 2 (along y = 1, from (1,1) to (0,1)) with its p-curve moved by
/// `shift` in v, on the roomy plane. `stored` is `(i, is_vertex, value)`: the
/// stored tolerance of vertex or edge `i`. The p-curves that meet it in its
/// loop, edge 1's along and edge 3's against, have their ends at V2 and V3
/// moved by `shift` too, but by no more than `S / 2`, so that the corners stay
/// closed to within their tolerances while those p-curves stay inside `S`.
fn shifted(shift: f64, stored: &[(usize, bool, f64)]) -> Built {
    let mut spec = Spec::roomy();
    spec.along[2] = Some(moved(&spec, 2, 0.0, shift));
    let meet = shift.clamp(-S / 2.0, S / 2.0);
    spec.along[1] = Some(end_moved(&spec, 1, meet));
    spec.against[3] = Some(end_moved(&spec, 3, meet));
    for &(i, is_vertex, x) in stored {
        if is_vertex {
            spec.vertex_tol[i] = Some(x);
        } else {
            spec.edge_tol[i] = Some(x);
        }
    }
    build(&spec)
}

fn off_curve(b: &Built, distance: f64) -> Result<(), GeometricError> {
    fault(
        MisfitKind::PcurveOffCurve,
        Entity::HalfEdge(b.h[2]),
        distance,
        0.0,
    )
}

#[test]
fn pcurve_shift_of_the_session_tolerance_fails_just_under_passes_just_over_fails() {
    // The shift is applied to v = 1 (ulp 2^-52): `1 + s + a` fails (the
    // distance between S(p(t)) and C(t) is exactly s plus the allowance, and
    // strict), `1 + s + a - e` passes.
    let at = shifted(S + A, &[]);
    assert_eq!(check(&at), off_curve(&at, S + A));
    assert_eq!(check(&shifted(S + A - EPS, &[])), Ok(()));
    let over = shifted(S + A + EPS, &[]);
    assert_eq!(check(&over), off_curve(&over, S + A + EPS));
}

#[test]
fn pcurve_shift_below_the_curve_is_measured_the_same() {
    let at = shifted(-(S + A), &[]);
    assert_eq!(check(&at), off_curve(&at, S + A));
    assert_eq!(check(&shifted(-(S + A) + EPS / 2.0, &[])), Ok(()));
}

#[test]
fn pcurve_edge_storing_4s_moves_the_threshold_to_4s() {
    let edge = [(2, false, 4.0 * S)];
    let at = shifted(4.0 * S + A, &edge);
    assert_eq!(check(&at), off_curve(&at, 4.0 * S + A));
    assert_eq!(check(&shifted(4.0 * S + A - EPS, &edge)), Ok(()));
    // Well inside what the stored value allows and the session does not.
    assert_eq!(check(&shifted(2.0 * S, &edge)), Ok(()));
    let over = shifted(4.0 * S + A + EPS, &edge);
    assert_eq!(check(&over), off_curve(&over, 4.0 * S + A + EPS));
}

#[test]
fn pcurve_vertex_storing_4s_does_not_widen_the_check() {
    // Either end of the edge, and the other two vertices, store 4s: a shift
    // of 2s still fails, since only the edge's own tolerance counts.
    for vertex in 0..4 {
        let b = shifted(2.0 * S, &[(vertex, true, 4.0 * S)]);
        assert_eq!(check(&b), off_curve(&b, 2.0 * S), "vertex {vertex}");
    }
    // The same with every vertex loose.
    let all: Vec<_> = (0..4).map(|i| (i, true, 4.0 * S)).collect();
    let b = shifted(2.0 * S, &all);
    assert_eq!(check(&b), off_curve(&b, 2.0 * S));
    // The same shift at the session's own edge tolerance, just under.
    assert_eq!(check(&shifted(S - EPS, &all)), Ok(()));
}

#[test]
fn pcurve_neighbouring_edges_storing_4s_do_not_widen_the_check() {
    // Edges 1 and 3 share a vertex with edge 2; edge 0 does not.
    for edge in 0..4 {
        if edge == 2 {
            continue;
        }
        let b = shifted(2.0 * S, &[(edge, false, 4.0 * S)]);
        assert_eq!(check(&b), off_curve(&b, 2.0 * S), "edge {edge}");
    }
}

// --------------------------------------------------------------------- range

fn with_shift(shift: f64) -> Spec {
    let mut spec = Spec::roomy();
    spec.shift = shift;
    spec
}

fn bad_range(h: Handle<HalfEdge>, distance: f64, parameter: f64) -> Result<(), GeometricError> {
    fault(
        MisfitKind::PcurveRange,
        Entity::HalfEdge(h),
        distance,
        parameter,
    )
}

#[test]
fn range_start_one_ulp_later_fails_with_the_start_and_the_ulp() {
    // The curve's domain is [1, 2] (ulp 2^-52 at both ends).
    let mut spec = with_shift(1.0);
    spec.along[0] = Some(redomained(
        &spec,
        0,
        ParameterRange::new(next(1.0), 2.0).unwrap(),
    ));
    let b = build(&spec);
    assert_eq!(check(&b), bad_range(b.h[0], EPS, 1.0));
}

#[test]
fn range_start_one_ulp_earlier_fails_too() {
    // The range is not allowed to be wider either. prev(1) is 2^-53 below.
    let mut spec = with_shift(1.0);
    spec.along[0] = Some(redomained(
        &spec,
        0,
        ParameterRange::new(prev(1.0), 2.0).unwrap(),
    ));
    let b = build(&spec);
    assert_eq!(check(&b), bad_range(b.h[0], EPS / 2.0, 1.0));
}

#[test]
fn range_end_one_ulp_earlier_fails_with_the_end_and_the_ulp() {
    let mut spec = with_shift(1.0);
    spec.along[0] = Some(redomained(
        &spec,
        0,
        ParameterRange::new(1.0, prev(2.0)).unwrap(),
    ));
    let b = build(&spec);
    assert_eq!(check(&b), bad_range(b.h[0], EPS, 2.0));
}

#[test]
fn range_end_one_ulp_later_fails_too() {
    // next(2) is 2^-51 above.
    let mut spec = with_shift(1.0);
    spec.along[0] = Some(redomained(
        &spec,
        0,
        ParameterRange::new(1.0, next(2.0)).unwrap(),
    ));
    let b = build(&spec);
    assert_eq!(check(&b), bad_range(b.h[0], 2.0 * EPS, 2.0));
}

#[test]
fn range_both_ends_wrong_reports_the_start() {
    let mut spec = with_shift(1.0);
    spec.along[0] = Some(redomained(
        &spec,
        0,
        ParameterRange::new(next(1.0), prev(2.0)).unwrap(),
    ));
    let b = build(&spec);
    assert_eq!(check(&b), bad_range(b.h[0], EPS, 1.0));
}

#[test]
fn range_on_the_halfedge_against_the_curve_is_checked_too() {
    let mut spec = with_shift(1.0);
    spec.against[0] = Some(redomained(
        &spec,
        0,
        ParameterRange::new(1.0, prev(2.0)).unwrap(),
    ));
    let b = build(&spec);
    assert_eq!(check(&b), bad_range(b.t[0], EPS, 2.0));
}

#[test]
fn range_negative_zero_against_zero_passes_both_ways() {
    // `-0.0 == 0.0`: the p-curve starts at -0.0 and the curve at 0.0, then
    // the other way round.
    let mut spec = Spec::unit();
    spec.along[0] = Some(redomained(
        &spec,
        0,
        ParameterRange::new(-0.0, 1.0).unwrap(),
    ));
    assert_eq!(check(&build(&spec)), Ok(()));
    let mut spec = Spec::unit();
    spec.shift = -0.0;
    assert!(spec.line(0).domain().start().is_sign_negative());
    spec.along[0] = Some(redomained(&spec, 0, ParameterRange::new(0.0, 1.0).unwrap()));
    assert_eq!(check(&build(&spec)), Ok(()));
}

// -------------------------------------------------------------------- domain

#[test]
fn domain_a_pcurve_ending_exactly_on_the_u_end_passes() {
    // The unit plane is [0, 1] x [0, 1]: edge 0 ends at u = 1, edge 1 runs
    // along it, edge 2 starts on it, edge 3 is at u = 0 and edge 2 at v = 1.
    assert_eq!(check(&build(&Spec::unit())), Ok(()));
}

#[test]
fn domain_one_ulp_past_the_u_end_fails_at_the_sample_with_the_excess() {
    let mut spec = Spec::unit();
    let domain = spec.line(0).domain();
    let beyond = Line2::new(Point2::new(0.0, 0.0), Vector2::new(1.0 + EPS, 0.0), domain).unwrap();
    spec.along[0] = Some(Arc::new(beyond));
    let b = build(&spec);
    // The samples before the end stay inside: 15/16 of 1 + e is under 1.
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOutsideSurface,
            Entity::HalfEdge(b.h[0]),
            EPS,
            1.0
        )
    );
}

#[test]
fn domain_one_unit_below_the_u_start_fails_with_the_smallest_excess() {
    // -5e-324 against a start of 0.
    let tiny = f64::from_bits(1);
    let mut spec = Spec::unit();
    spec.along[3] = Some(moved(&spec, 3, -tiny, 0.0));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOutsideSurface,
            Entity::HalfEdge(b.h[3]),
            tiny,
            0.0
        )
    );
}

#[test]
fn domain_negative_zero_at_the_start_is_inside() {
    let mut spec = Spec::unit();
    let domain = spec.line(3).domain();
    let line = Line2::new(Point2::new(-0.0, 0.0), Vector2::new(0.0, 1.0), domain).unwrap();
    spec.along[3] = Some(Arc::new(line));
    assert_eq!(check(&build(&spec)), Ok(()));
}

#[test]
fn domain_one_ulp_past_the_v_end_fails_with_the_excess() {
    let mut spec = Spec::unit();
    spec.along[2] = Some(moved(&spec, 2, 0.0, EPS));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOutsideSurface,
            Entity::HalfEdge(b.h[2]),
            EPS,
            0.0
        )
    );
}

#[test]
fn domain_the_distance_is_the_larger_of_the_u_and_v_excess() {
    for (du, dv) in [(EPS, 2.0 * EPS), (2.0 * EPS, EPS)] {
        let mut spec = Spec::unit();
        spec.along[2] = Some(moved(&spec, 2, du, dv));
        let b = build(&spec);
        assert_eq!(
            check(&b),
            fault(
                MisfitKind::PcurveOutsideSurface,
                Entity::HalfEdge(b.h[2]),
                2.0 * EPS,
                0.0
            ),
            "{du:e} {dv:e}"
        );
    }
}

#[test]
fn domain_the_first_sample_outside_wins_over_a_worse_later_one() {
    // At t = 1/4 the point is 1/4 past u = 1, at t = 3/4 it is 3/4 past.
    let mut spec = Spec::unit();
    spec.along[0] = Some(bumped(&spec, 0, &[(0.25, (1.0, 0.0)), (0.75, (1.0, 0.0))]));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOutsideSurface,
            Entity::HalfEdge(b.h[0]),
            0.25,
            0.25
        )
    );
}

// ------------------------------------------------- the first failing sample

#[test]
fn along_an_edge_the_first_failing_sample_wins_over_a_worse_later_one() {
    // 2s off at t = 1/4, 3s off at t = 3/4: the first, with its distance.
    let mut spec = Spec::unit();
    spec.along[0] = Some(bumped(
        &spec,
        0,
        &[(0.25, (0.0, 2.0 * S)), (0.75, (0.0, 3.0 * S))],
    ));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(b.h[0]),
            2.0 * S,
            0.25
        )
    );
}

#[test]
fn along_an_edge_a_sample_just_under_is_skipped_for_a_later_one_at_the_tolerance() {
    let mut spec = Spec::unit();
    spec.along[0] = Some(bumped(
        &spec,
        0,
        &[(0.25, (0.0, S + A - EPS)), (0.75, (0.0, S + A))],
    ));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(b.h[0]),
            S + A,
            0.75
        )
    );
}

#[test]
fn along_an_edge_the_end_sample_is_checked() {
    // Only the last sample (t = 1) is off.
    let mut spec = Spec::unit();
    spec.along[0] = Some(bumped(&spec, 0, &[(1.0, (0.0, S + A))]));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(b.h[0]),
            S + A,
            1.0
        )
    );
}

// ---------------------------------------------------------------------- order

/// The four faults, one on each of four edges, in the order of the phases.
/// `mask[i]` says whether fault `i` is present.
///
/// 0. a range fault on edge 1's p-curve;
/// 1. a p-curve outside the surface on edge 2;
/// 2. a vertex off a curve end: V1 is `2s` short of edge 0's end;
/// 3. a p-curve off its curve on edge 3 by `2s`.
fn four_faults(mask: [bool; 4]) -> Built {
    let mut spec = Spec::unit();
    if mask[2] {
        spec.pos[1] = [1.0 - 2.0 * S, 0.0, 0.0];
        spec.ends[0] = Some(([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]));
    }
    if mask[0] {
        let end = spec.line(1).domain().end();
        spec.along[1] = Some(redomained(
            &spec,
            1,
            ParameterRange::new(0.0, prev(end)).unwrap(),
        ));
    }
    if mask[1] {
        spec.along[2] = Some(moved(&spec, 2, 0.0, EPS));
    }
    if mask[3] {
        spec.along[3] = Some(moved(&spec, 3, 2.0 * S, 0.0));
    }
    build(&spec)
}

#[test]
fn order_by_phase_range_then_surface_then_vertex_then_pcurve() {
    let b = four_faults([true; 4]);
    let end = b.body.edges().get(b.e[1]).unwrap().curve().domain().end();
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveRange,
            Entity::HalfEdge(b.h[1]),
            end - prev(end),
            end
        )
    );
    let b = four_faults([false, true, true, true]);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOutsideSurface,
            Entity::HalfEdge(b.h[2]),
            EPS,
            0.0
        )
    );
    let b = four_faults([false, false, true, true]);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::VertexOffCurve,
            Entity::Edge(b.e[0]),
            2.0 * S,
            1.0
        )
    );
    let b = four_faults([false, false, false, true]);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(b.h[3]),
            2.0 * S,
            0.0
        )
    );
    assert_eq!(check(&four_faults([false; 4])), Ok(()));
}

#[test]
fn order_the_phase_wins_over_an_earlier_edge() {
    // The vertex fault is on edge 0, the first edge, and the range fault on
    // edge 1: the range is still first.
    let b = four_faults([true, false, true, false]);
    assert_eq!(misfit(check(&b)).kind, MisfitKind::PcurveRange);
    // And a p-curve fault on edge 0 against a vertex fault on edge 2.
    let mut spec = Spec::unit();
    spec.along[0] = Some(moved(&spec, 0, 0.0, 2.0 * S));
    spec.pos[3] = [0.0, 1.0 - 2.0 * S, 0.0];
    spec.ends[2] = Some(([1.0, 1.0, 0.0], [0.0, 1.0, 0.0]));
    let b = build(&spec);
    assert_eq!(misfit(check(&b)).kind, MisfitKind::VertexOffCurve);
    assert_eq!(misfit(check(&b)).entity, Entity::Edge(b.e[2]));
}

/// Whichever of `a` and `b` is earlier in the body's halfedge storage.
fn earlier(body: &Body, a: Handle<HalfEdge>, b: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges()
        .iter()
        .map(|(h, _)| h)
        .find(|&h| h == a || h == b)
        .unwrap()
}

#[test]
fn order_within_a_phase_the_earliest_halfedge_in_storage_wins() {
    // Range faults on both halfedges of edge 0: storage is h0, then t0.
    let mut spec = with_shift(1.0);
    let short = ParameterRange::new(1.0, prev(2.0)).unwrap();
    spec.along[0] = Some(redomained(&spec, 0, short));
    spec.against[0] = Some(redomained(&spec, 0, short));
    let b = build(&spec);
    let first = earlier(&b.body, b.h[0], b.t[0]);
    assert_eq!(first, b.h[0]);
    assert_eq!(misfit(check(&b)).entity, Entity::HalfEdge(first));

    // A p-curve fault on the halfedge against edge 0 and on the one along
    // edge 1: the first stored is t0, though edge 0's own halfedge is not
    // faulty.
    let mut spec = Spec::unit();
    spec.against[0] = Some(moved(&spec, 0, 0.0, 2.0 * S));
    spec.along[1] = Some(moved(&spec, 1, -2.0 * S, 0.0));
    let b = build(&spec);
    let first = earlier(&b.body, b.t[0], b.h[1]);
    assert_eq!(first, b.t[0]);
    assert_eq!(misfit(check(&b)).entity, Entity::HalfEdge(first));

    // The same the other way round: edge 1's against and edge 2's along.
    let mut spec = Spec::unit();
    spec.against[1] = Some(moved(&spec, 1, -2.0 * S, 0.0));
    spec.along[2] = Some(moved(&spec, 2, 0.0, -2.0 * S));
    let b = build(&spec);
    let first = earlier(&b.body, b.t[1], b.h[2]);
    assert_eq!(first, b.t[1]);
    assert_eq!(misfit(check(&b)).entity, Entity::HalfEdge(first));

    // Outside the surface: edge 2's p-curve (v past 1) and edge 3's (u below
    // 0); edge 2's halfedge is stored first.
    let mut spec = Spec::unit();
    spec.along[3] = Some(moved(&spec, 3, -EPS, 0.0));
    spec.along[2] = Some(moved(&spec, 2, 0.0, EPS));
    let b = build(&spec);
    let first = earlier(&b.body, b.h[2], b.h[3]);
    assert_eq!(first, b.h[2]);
    assert_eq!(misfit(check(&b)).entity, Entity::HalfEdge(first));
}

#[test]
fn order_within_the_vertex_phase_the_earliest_edge_wins() {
    // V1 (end of edge 0) and V3 (end of edge 2) both off.
    let mut spec = Spec::roomy();
    spec.pos[1] = [1.0 - 2.0 * S, 0.0, 0.0];
    spec.pos[3] = [0.0, 1.0 - 2.0 * S, 0.0];
    spec.ends[0] = Some(([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]));
    spec.ends[2] = Some(([1.0, 1.0, 0.0], [0.0, 1.0, 0.0]));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::VertexOffCurve,
            Entity::Edge(b.e[0]),
            2.0 * S,
            1.0
        )
    );
    // With edge 0 right, edge 2's is reported.
    spec.pos[1] = [1.0, 0.0, 0.0];
    spec.ends[0] = None;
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
}

#[test]
fn order_within_an_edge_the_start_vertex_before_the_end_vertex() {
    let mut spec = Spec::roomy();
    spec.pos[0] = [2.0 * S, 0.0, 0.0];
    spec.pos[1] = [1.0 - 4.0 * S, 0.0, 0.0];
    spec.ends[0] = Some(([0.0, 0.0, 0.0], [1.0, 0.0, 0.0]));
    let b = build(&spec);
    assert_eq!(
        check(&b),
        fault(
            MisfitKind::VertexOffCurve,
            Entity::Edge(b.e[0]),
            2.0 * S,
            0.0
        )
    );
}

#[test]
fn order_a_closed_edge_is_checked_at_its_start_before_its_end() {
    // The vertex is 2s from the circle's start, and, to within 1e-15, from
    // its end: both fail, and the start is the one reported.
    let (body, _, edge) = disc(1.0 + 2.0 * S, None, None);
    assert_eq!(body.validate(session()), Ok(()));
    assert_eq!(
        body.validate_geometry(session()),
        fault(MisfitKind::VertexOffCurve, Entity::Edge(edge), 2.0 * S, 0.0)
    );
    // On the circle, it passes.
    let (body, _, _) = disc(1.0, None, None);
    assert_eq!(body.validate_geometry(session()), Ok(()));
}

#[test]
fn order_a_closed_edge_at_a_loose_vertex_passes_at_both_ends() {
    let (body, _, _) = disc(1.0 + 2.0 * S - EPS, Some(2.0 * S), None);
    assert_eq!(body.validate_geometry(session()), Ok(()));
    let (body, _, edge) = disc(1.0 + 2.0 * S, Some(2.0 * S), None);
    assert_eq!(
        body.validate_geometry(session()),
        fault(MisfitKind::VertexOffCurve, Entity::Edge(edge), 2.0 * S, 0.0)
    );
}
