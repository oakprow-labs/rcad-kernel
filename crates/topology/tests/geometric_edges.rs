//! S3a: `Body::validate_geometry`, the checks on edges, through the public API
//! only. Written before the code.
//!
//! The geometry check asks what `validate()` leaves out: whether the curves,
//! p-curves, surfaces and vertices of a body fit one another. The checks run in
//! this order, each over the whole body before the next: p-curve range, p-curve
//! inside the surface's domain, vertices at curve ends, surface at the p-curve
//! against the curve. The first fault comes back, and `validate()` runs first.
//!
//! Bodies here are "pillows": a square of side 2 mm in the plane `z = 0`, with
//! `S(u, v) = (u, v, 0)` and a face on each side, built with the Euler
//! operators from the parts a test chooses. A test spoils one part (moves a
//! vertex, shifts a p-curve) by a distance it knows. Positions are powers of
//! two, so every distance below is exact in `f64`:
//!
//! - the square has its low corner at `(1, 1)` with a session tolerance of
//!   `2^-12` mm, or at `(2^19, 2^19)` with `2^-16`, the dynamic range the
//!   kernel is meant for;
//! - the displacement `(0.75, 1.0)` is `1.25` long (3-4-5 scaled by 1/4), and
//!   `sqrt` of the exactly representable `1.5625` is exact.
//!
//! The cylinder oracle is the plan's: a p-curve moved by `delta` in `u` on a
//! cylinder of radius `r` is a chord `2 r sin(delta / 2)` from the curve. For
//! `r = 2` and `delta = 0.5` that is 0.9896158370180917 (Python's
//! `2*2*math.sin(0.25)`), compared to relative 1e-12.
//!
//! Which thresholds are `<` and which `<=`, the sampling, and the dynamic range
//! are in `geometric_edges_boundaries.rs`.

use geometry::{
    Circle, Cylinder, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2,
    Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, Edge, EdgeGeometry, Entity, Face, Fault, HalfEdge, Handle, IdSource,
    ValidationError,
};
use rcad_topology::{GeometricError, Misfit, MisfitKind};
use std::f64::consts::PI;
use std::sync::Arc;
use test_bodies::{BlindHole, block, block_with_blind_hole, cylinder, half_cylinder, world};

// ---------------------------------------------------------------- helpers

type SharedSurface = Arc<dyn Surface + Send + Sync>;

const ANGULAR: f64 = 1e-11;

/// A session whose linear tolerance is `2^exponent` mm, so that every
/// comparison below is between exact binary numbers.
fn session(exponent: i32) -> Tolerance {
    Tolerance::new(2f64.powi(exponent), ANGULAR).unwrap()
}

/// The plane with origin 0 and unit axes along x and y, so that
/// `S(u, v) = (u, v, 0)` exactly, over `[low, high]` in both parameters.
fn plane(low: f64, high: f64) -> SharedSurface {
    let t = Tolerance::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let side = ParameterRange::new(low, high).unwrap();
    Arc::new(Plane::new(frame, side, side, t).unwrap())
}

fn pt(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

/// The length of the side of every square below, in mm.
const SIDE: f64 = 2.0;

/// The p-curve of a straight, axis-parallel side from `a` to `b`, moved by
/// `shift` in (u, v). Its parameter is the length of the side, as the
/// parameter of the 3D line is, so both are exact for a power of two.
fn pline(a: (f64, f64), b: (f64, f64), shift: (f64, f64)) -> Arc<Line2> {
    let length = (b.0 - a.0).abs() + (b.1 - a.1).abs();
    let velocity = Vector2::new((b.0 - a.0) / length, (b.1 - a.1) / length);
    let domain = ParameterRange::new(0.0, length).unwrap();
    let origin = Point2::new(a.0 + shift.0, a.1 + shift.1);
    Arc::new(Line2::new(origin, velocity, domain).unwrap())
}

fn straight(a: (f64, f64), b: (f64, f64)) -> EdgeGeometry {
    let line = Line::between(pt(a.0, a.1), pt(b.0, b.1), Tolerance::default()).unwrap();
    EdgeGeometry {
        curve: Arc::new(line),
        along: pline(a, b, (0.0, 0.0)),
        against: pline(a, b, (0.0, 0.0)),
    }
}

/// What a square body is made of, before it is assembled, so that a test can
/// change one part and leave the rest honest.
struct Parts {
    corners: [(f64, f64); 4],
    surface: SharedSurface,
    positions: Vec<Point3>,
    sides: Vec<EdgeGeometry>,
}

impl Parts {
    /// A square of side `SIDE` with its low corner at `(x0, x0)`, whose
    /// vertices, curves and p-curves all agree, on `surface`.
    fn new(x0: f64, surface: SharedSurface) -> Self {
        let x1 = x0 + SIDE;
        let corners = [(x0, x0), (x1, x0), (x1, x1), (x0, x1)];
        Self {
            corners,
            surface,
            positions: corners.iter().map(|&(x, y)| pt(x, y)).collect(),
            sides: (0..4)
                .map(|i| straight(corners[i], corners[(i + 1) % 4]))
                .collect(),
        }
    }

    fn ends(&self, side: usize) -> ((f64, f64), (f64, f64)) {
        (self.corners[side], self.corners[(side + 1) % 4])
    }

    /// Moves the p-curve of the halfedge running with side `side`'s curve.
    fn shift_along(&mut self, side: usize, shift: (f64, f64)) {
        let (a, b) = self.ends(side);
        self.sides[side].along = pline(a, b, shift);
    }

    /// Moves the p-curve of the halfedge running against it.
    fn shift_against(&mut self, side: usize, shift: (f64, f64)) {
        let (a, b) = self.ends(side);
        self.sides[side].against = pline(a, b, shift);
    }
}

/// A body of two faces on one surface, bounded by the same four edges: the
/// face whose loop runs with the curves, and the face whose loop runs against
/// them.
struct Pillow {
    body: Body,
    /// The halfedge of side `i` that runs with its curve.
    along: Vec<Handle<HalfEdge>>,
    /// The halfedge of side `i` that runs against its curve.
    against: Vec<Handle<HalfEdge>>,
}

impl Pillow {
    fn edge(&self, side: usize) -> Handle<Edge> {
        self.body.halfedges().get(self.along[side]).unwrap().edge()
    }
}

fn assemble(parts: Parts) -> Pillow {
    let Parts {
        surface,
        positions,
        mut sides,
        ..
    } = parts;
    let mut body = Body::new(IdSource::new());
    let lone = body.make_vertex_face_shell(positions[0], surface).unwrap();
    // It encloses nothing, which a solid may not (S9).
    body.set_kind(rcad_topology::BodyKind::Sheet);
    let closing = sides.pop().unwrap();
    let mut last = Corner::LoneVertex(lone);
    let mut along = Vec::new();
    for (i, geometry) in sides.into_iter().enumerate() {
        let made = body
            .make_edge_vertex(last, positions[i + 1], geometry)
            .unwrap();
        last = Corner::Before(twin_of(&body, made));
        along.push(made);
    }
    let first = Corner::Before(along[0]);
    let made = body.make_edge_face(last, first, closing, None).unwrap();
    along.push(made);
    // The face that runs against the curves winds clockwise in (u, v).
    let other = face_of(&body, twin_of(&body, made));
    body.set_face_sense(other, false).unwrap();
    let against = along.iter().map(|&h| twin_of(&body, h)).collect();
    Pillow {
        body,
        along,
        against,
    }
}

fn twin_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
}

fn face_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Face> {
    let bound = body
        .halfedges()
        .get(halfedge)
        .unwrap()
        .parent_loop()
        .unwrap();
    body.loops().get(bound).unwrap().face()
}

/// Of `candidates`, the halfedge that is stored first in the body: the order
/// the checks go through them.
fn stored_first(body: &Body, candidates: &[Handle<HalfEdge>]) -> Handle<HalfEdge> {
    body.halfedges()
        .iter()
        .map(|(h, _)| h)
        .find(|h| candidates.contains(h))
        .unwrap()
}

fn misfit(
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

/// The two ranges every spoiled-by-a-distance case is run at: the session
/// tolerance as a power of two, and the low corner of the square.
const RANGES: [(i32, f64); 2] = [(-12, 1.0), (-16, 524_288.0)];

/// A plane that holds the square of every range with room to spare.
fn wide(x0: f64) -> SharedSurface {
    plane(x0 - 1.0, x0 + SIDE + 1.0)
}

fn honest(x0: f64) -> Pillow {
    assemble(Parts::new(x0, wide(x0)))
}

// ---------------------------------------------------------------- happy path

#[test]
fn the_sample_count_is_sixteen_steps() {
    assert_eq!(Body::GEOMETRY_SAMPLES_PER_PIECE, 16);
}

#[test]
fn the_test_bodies_pass() {
    let t = Tolerance::default();
    let placed = Frame::new(
        Point3::new(1000.0, -500.0, 20.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(0.6, 0.8, 0.0),
        t,
    )
    .unwrap();
    for (name, frame) in [("world", world()), ("placed", placed)] {
        let hole = BlindHole {
            centre: [2.0, 2.0],
            radius: 0.5,
            depth: 1.0,
        };
        let bodies = [
            ("block", block([2.0, 3.0, 4.0], &frame, t)),
            ("cylinder", cylinder(2.0, 3.0, &frame, t)),
            (
                "block with a blind hole",
                block_with_blind_hole([4.0, 4.0, 3.0], hole, &frame, t),
            ),
            ("half cylinder", half_cylinder(2.0, 3.0, &frame, t)),
        ];
        for (what, built) in bodies {
            let body = built.unwrap().body;
            assert_eq!(body.validate_geometry(t), Ok(()), "{what} at {name}");
        }
    }
}

#[cfg(feature = "serde")]
mod fixtures {
    use super::*;
    use rcad_topology::BodyRecord;
    use std::path::PathBuf;

    // Every JSON fixture, so one added later is checked too: the box, the
    // cylinder and the sheets.
    #[test]
    fn every_json_fixture_passes() {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("examples/data");
        let mut seen = 0;
        for entry in std::fs::read_dir(&dir).unwrap() {
            let path = entry.unwrap().path();
            if path.extension().is_none_or(|e| e != "json") {
                continue;
            }
            let text = std::fs::read_to_string(&path).unwrap();
            let record: BodyRecord = serde_json::from_str(&text).unwrap();
            let t = Tolerance::default();
            let mut body = Body::from_record(&record, IdSource::new(), t).unwrap();
            // The same square from both sides, saved as a solid, encloses
            // nothing (S9). As a sheet it passes.
            let name = path.file_stem().unwrap().to_str().unwrap();
            if name.starts_with("two_sided") {
                let found = body.validate_geometry(t);
                let expected = matches!(found, Err(GeometricError::ShellUndecided { .. }));
                assert!(expected, "{found:?}");
                body.set_kind(rcad_topology::BodyKind::Sheet);
            }
            assert_eq!(body.validate_geometry(t), Ok(()), "{}", path.display());
            seen += 1;
        }
        assert!(seen >= 4, "the box, cylinder and two sheets");
    }
}

#[test]
fn an_honest_square_passes_at_both_ranges() {
    for (exponent, x0) in RANGES {
        let body = honest(x0).body;
        assert_eq!(body.validate_geometry(session(exponent)), Ok(()), "{x0}");
    }
}

// ---------------------------------------------------------------- oracle 1

// A vertex moved by (0.75, 1.0) is 1.25 mm off the end of its curve. The fault
// names the first edge in storage with that vertex at an end: the vertex of
// corner `i` starts side `i` and ends side `i - 1`, so it is the end of side 0
// for corner 1, side 1 for corner 2, side 2 for corner 3, and the start of
// side 0 for corner 0. `parameter` is the curve's start or end.
#[test]
fn a_moved_vertex_names_its_edge_the_end_and_the_distance() {
    // (corner, edge, start or end of the curve)
    let cases = [(0, 0, false), (1, 0, true), (2, 1, true), (3, 2, true)];
    for (exponent, x0) in RANGES {
        for (corner, side, at_end) in cases {
            let mut parts = Parts::new(x0, wide(x0));
            let (x, y) = parts.corners[corner];
            parts.positions[corner] = pt(x + 0.75, y + 1.0);
            let pillow = assemble(parts);
            let parameter = if at_end { SIDE } else { 0.0 };
            assert_eq!(
                pillow.body.validate_geometry(session(exponent)),
                misfit(
                    MisfitKind::VertexOffCurve,
                    Entity::Edge(pillow.edge(side)),
                    1.25,
                    parameter
                ),
                "corner {corner} at {x0}"
            );
        }
    }
}

// The distance is the whole 3D distance, so a move out of the plane counts.
#[test]
fn a_vertex_moved_off_the_plane_is_off_by_the_whole_distance() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.positions[1] = Point3::new(3.0, 1.0, 0.5);
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::VertexOffCurve,
            Entity::Edge(pillow.edge(0)),
            0.5,
            SIDE
        )
    );
}

// Of two moved vertices the one on the edge stored first is reported.
#[test]
fn the_first_edge_in_storage_with_a_moved_vertex_is_named() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.positions[3] = pt(1.0, 3.5);
    parts.positions[2] = pt(3.5, 3.0);
    let pillow = assemble(parts);
    // Corner 2 ends side 1, which is stored before side 2 where corner 3 ends.
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::VertexOffCurve,
            Entity::Edge(pillow.edge(1)),
            0.5,
            SIDE
        )
    );
}

// ---------------------------------------------------------------- oracle 2

// Side 0 runs along +x. Its p-curve moved 0.5 in v is 0.5 mm off the curve at
// every sample, so the first one, the start, is the one reported, on the
// halfedge that carries the p-curve and only that one.
#[test]
fn a_pcurve_moved_in_v_is_off_by_the_shift_at_the_first_sample() {
    for (exponent, x0) in RANGES {
        let mut parts = Parts::new(x0, wide(x0));
        parts.shift_along(0, (0.0, 0.5));
        let pillow = assemble(parts);
        assert_eq!(
            pillow.body.validate_geometry(session(exponent)),
            misfit(
                MisfitKind::PcurveOffCurve,
                Entity::HalfEdge(pillow.along[0]),
                0.5,
                0.0
            ),
            "{x0}"
        );
    }
}

#[test]
fn the_halfedge_running_against_its_curve_is_named_when_its_pcurve_is_off() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.shift_against(1, (0.25, 0.0));
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(pillow.against[1]),
            0.25,
            0.0
        )
    );
}

// A shift along the side's own direction is the same distance.
#[test]
fn a_pcurve_moved_along_its_curve_is_off_by_the_shift() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.shift_along(1, (0.0, 0.25));
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(pillow.along[1]),
            0.25,
            0.0
        )
    );
}

// A p-curve that drifts from its curve: velocity (1, k) puts it `k t` from the
// curve at parameter `t`. The samples of [0, 2] are `i / 8`. The limit is the
// session tolerance 2^-6 plus the allowance for rounding, 64 * 2^-52 times the
// curve's largest coordinate, 1.25 at t = 0.25: `2^-6 + 5 * 2^-48`. With
// `k = 4` times that, the distance is under the limit for i = 0 and 1, and
// equal to it for i = 2 (t = 0.25), which is the first fault: `<` makes equal
// a fault.
#[test]
fn the_first_failing_sample_is_the_one_reported() {
    let limit = 2f64.powi(-6) + 5.0 * 2f64.powi(-48);
    let mut parts = Parts::new(1.0, wide(1.0));
    let domain = ParameterRange::new(0.0, SIDE).unwrap();
    let drift = Line2::new(
        Point2::new(1.0, 1.0),
        Vector2::new(1.0, 4.0 * limit),
        domain,
    )
    .unwrap();
    parts.sides[0].along = Arc::new(drift);
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-6)),
        misfit(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(pillow.along[0]),
            limit,
            0.25
        )
    );
}

// ---------------------------------------------------------------- oracle 3

const RADIUS: f64 = 2.0;
const HEIGHT: f64 = 1.0;

/// Half a cylinder's side as a pillow: the bottom arc, the line up at -x, the
/// top arc back, and the line down at +x, all on the cylinder of radius 2 about
/// the z axis, with `u` the angle. The p-curve of the bottom arc, on the halfedge
/// that runs with the curve, is moved by `shift` in `u`.
fn cylinder_parts(shift: f64) -> Parts {
    let t = Tolerance::default();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let axis = Vector3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(origin, axis, Vector3::new(1.0, 0.0, 0.0), t).unwrap();
    let half = ParameterRange::new(0.0, PI).unwrap();
    let up = ParameterRange::new(0.0, HEIGHT).unwrap();
    let surface = Cylinder::new(
        frame,
        RADIUS,
        ParameterRange::new(-1.0, PI + 1.0).unwrap(),
        ParameterRange::new(-1.0, HEIGHT + 1.0).unwrap(),
        t,
    )
    .unwrap();
    // The top arc runs from -x to +x, so its circle turns the other way: its
    // axis points down and its x axis to -x, which makes its y axis +y.
    let top = Frame::new(
        Point3::new(0.0, 0.0, HEIGHT),
        Vector3::new(0.0, 0.0, -1.0),
        Vector3::new(-1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let uv = Point2::new;
    let line2 = |from: Point2, velocity: (f64, f64), domain| {
        Arc::new(Line2::new(from, Vector2::new(velocity.0, velocity.1), domain).unwrap())
    };
    let point = |x: f64, z: f64| Point3::new(x, 0.0, z);
    let side = |from: Point3, to: Point3| Line::between(from, to, t).unwrap();
    let rim = |circle: Circle, from: Point2, velocity: (f64, f64), moved: f64| EdgeGeometry {
        curve: Arc::new(circle),
        along: line2(Point2::new(from.u + moved, from.v), velocity, half),
        against: line2(from, velocity, half),
    };
    let wall = |curve: Line, from: Point2, velocity: (f64, f64)| EdgeGeometry {
        curve: Arc::new(curve),
        along: line2(from, velocity, up),
        against: line2(from, velocity, up),
    };
    let sides = vec![
        rim(
            Circle::new(frame, RADIUS, half, t).unwrap(),
            uv(0.0, 0.0),
            (1.0, 0.0),
            shift,
        ),
        wall(
            side(point(-RADIUS, 0.0), point(-RADIUS, HEIGHT)),
            uv(PI, 0.0),
            (0.0, 1.0),
        ),
        rim(
            Circle::new(top, RADIUS, half, t).unwrap(),
            uv(PI, HEIGHT),
            (-1.0, 0.0),
            0.0,
        ),
        wall(
            side(point(RADIUS, HEIGHT), point(RADIUS, 0.0)),
            uv(0.0, HEIGHT),
            (0.0, -1.0),
        ),
    ];
    Parts {
        corners: [(0.0, 0.0); 4],
        surface: Arc::new(surface),
        positions: vec![
            point(RADIUS, 0.0),
            point(-RADIUS, 0.0),
            point(-RADIUS, HEIGHT),
            point(RADIUS, HEIGHT),
        ],
        sides,
    }
}

#[test]
fn the_cylinder_pillow_is_honest_before_it_is_spoiled() {
    let body = assemble(cylinder_parts(0.0)).body;
    assert_eq!(body.validate(Tolerance::default()), Ok(()));
    assert_eq!(body.validate_geometry(Tolerance::default()), Ok(()));
}

// 2 r sin(delta / 2) with r = 2 and delta = 0.5: 0.9896158370180917, from
// Python's math.sin. The distance is the same at every sample, so the first is
// reported.
#[test]
fn a_pcurve_moved_in_u_on_a_cylinder_is_a_chord_away() {
    let pillow = assemble(cylinder_parts(0.5));
    let found = pillow.body.validate_geometry(Tolerance::default());
    let Err(GeometricError::Misfit(found)) = found else {
        panic!("a misfit, not {found:?}");
    };
    assert_eq!(found.kind, MisfitKind::PcurveOffCurve);
    assert_eq!(found.entity, Entity::HalfEdge(pillow.along[0]));
    assert_eq!(found.parameter, 0.0);
    let expected = 0.989_615_837_018_091_7_f64;
    assert!(
        (found.distance - expected).abs() <= 1e-12 * expected,
        "{} against {expected}",
        found.distance
    );
}

// The chord grows with delta: 2 r sin(delta / 2) for r = 2 at a delta of 2^-3
// is 0.24986990..., from Python.
#[test]
fn the_chord_follows_the_formula_for_another_shift() {
    let pillow = assemble(cylinder_parts(0.125));
    let found = pillow.body.validate_geometry(Tolerance::default());
    let Err(GeometricError::Misfit(found)) = found else {
        panic!("a misfit, not {found:?}");
    };
    let expected = 2.0 * RADIUS * (0.125_f64 / 2.0).sin();
    assert_eq!(found.kind, MisfitKind::PcurveOffCurve);
    assert!((found.distance - expected).abs() <= 1e-12 * expected);
}

// ---------------------------------------------------------------- p-curve range

fn with_domain(parts: &mut Parts, side: usize, start: f64, end: f64) {
    let (a, b) = parts.ends(side);
    let length = (b.0 - a.0).abs() + (b.1 - a.1).abs();
    let velocity = Vector2::new((b.0 - a.0) / length, (b.1 - a.1) / length);
    let domain = ParameterRange::new(start, end).unwrap();
    let origin = Point2::new(a.0, a.1);
    parts.sides[side].along = Arc::new(Line2::new(origin, velocity, domain).unwrap());
}

// The edge's curve has the parameters [0, 2]. A p-curve over [0, 2.25] has the
// wrong end: the fault is at the edge's end, by 0.25 parameter units.
#[test]
fn a_pcurve_with_the_wrong_end_is_a_range_fault_at_the_end() {
    let mut parts = Parts::new(1.0, wide(1.0));
    with_domain(&mut parts, 1, 0.0, 2.25);
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveRange,
            Entity::HalfEdge(pillow.along[1]),
            0.25,
            SIDE
        )
    );
}

#[test]
fn a_pcurve_with_the_wrong_start_is_a_range_fault_at_the_start() {
    let mut parts = Parts::new(1.0, wide(1.0));
    with_domain(&mut parts, 1, 0.125, 2.0);
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveRange,
            Entity::HalfEdge(pillow.along[1]),
            0.125,
            0.0
        )
    );
}

// When both ends differ the start is the one named.
#[test]
fn when_both_ends_differ_the_start_is_named() {
    let mut parts = Parts::new(1.0, wide(1.0));
    with_domain(&mut parts, 2, -0.5, 3.0);
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveRange,
            Entity::HalfEdge(pillow.along[2]),
            0.5,
            0.0
        )
    );
}

// Equal by value: -0.0 is 0.0.
#[test]
fn a_negative_zero_start_is_the_same_range() {
    let mut parts = Parts::new(1.0, wide(1.0));
    with_domain(&mut parts, 0, -0.0, 2.0);
    let pillow = assemble(parts);
    assert_eq!(pillow.body.validate_geometry(session(-12)), Ok(()));
}

// ---------------------------------------------------------------- p-curve in the domain

// The surface is exactly the square, so the p-curves lie on its boundary and
// pass (the domain is inclusive).
fn snug(x0: f64) -> SharedSurface {
    plane(x0, x0 + SIDE)
}

#[test]
fn pcurves_on_the_boundary_of_the_surface_are_inside_it() {
    for (exponent, x0) in RANGES {
        let body = assemble(Parts::new(x0, snug(x0))).body;
        assert_eq!(body.validate_geometry(session(exponent)), Ok(()), "{x0}");
    }
}

// Side 0's p-curve moved 0.25 down in v leaves the snug square at every
// sample, by 0.25 in v. It is also 0.25 off the curve, but the domain is
// checked first, and the fault is at the first sample.
#[test]
fn a_pcurve_outside_the_surface_names_the_first_sample_and_the_excess() {
    let mut parts = Parts::new(1.0, snug(1.0));
    parts.shift_along(0, (0.0, -0.25));
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveOutsideSurface,
            Entity::HalfEdge(pillow.along[0]),
            0.25,
            0.0
        )
    );
}

// Velocity (1.125, 0) over [0, 2] reaches u = 3.25 on a surface that ends at 3.
// The samples are i / 8, and u = 1 + 1.125 i / 8 first passes 3 at i = 15
// (t = 1.875, u = 3.109375, 0.109375 over).
#[test]
fn only_the_samples_beyond_the_edge_of_the_surface_are_faults() {
    let mut parts = Parts::new(1.0, snug(1.0));
    let domain = ParameterRange::new(0.0, SIDE).unwrap();
    let fast = Line2::new(Point2::new(1.0, 1.0), Vector2::new(1.125, 0.0), domain).unwrap();
    parts.sides[0].along = Arc::new(fast);
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveOutsideSurface,
            Entity::HalfEdge(pillow.along[0]),
            0.109375,
            1.875
        )
    );
}

// The distance is the larger of the excess in u and in v. With velocity
// (2.25, 2.125) the first sample outside is t = 1 (u = 3.25, v = 3.125): 0.25
// in u and 0.125 in v. With the speeds the other way round the v excess is
// the larger.
#[test]
fn the_distance_outside_is_the_larger_excess() {
    for (velocity, excess) in [((2.25, 2.125), 0.25), ((2.125, 2.25), 0.25)] {
        let mut parts = Parts::new(1.0, snug(1.0));
        let domain = ParameterRange::new(0.0, SIDE).unwrap();
        let v = Vector2::new(velocity.0, velocity.1);
        let drift = Line2::new(Point2::new(1.0, 1.0), v, domain).unwrap();
        parts.sides[0].along = Arc::new(drift);
        let pillow = assemble(parts);
        assert_eq!(
            pillow.body.validate_geometry(session(-12)),
            misfit(
                MisfitKind::PcurveOutsideSurface,
                Entity::HalfEdge(pillow.along[0]),
                excess,
                1.0
            ),
            "{velocity:?}"
        );
    }
}

// ---------------------------------------------------------------- order

// Each check runs over every entity before the next. In each case the fault of
// the later check is on an earlier edge, and the earlier check is still the
// one reported.
#[test]
fn the_range_check_runs_before_the_domain_check() {
    let mut parts = Parts::new(1.0, snug(1.0));
    parts.shift_along(0, (0.0, -0.25));
    with_domain(&mut parts, 2, 0.0, 2.5);
    let pillow = assemble(parts);
    let found = pillow.body.validate_geometry(session(-12));
    assert_eq!(
        found,
        misfit(
            MisfitKind::PcurveRange,
            Entity::HalfEdge(pillow.along[2]),
            0.5,
            SIDE
        )
    );
}

#[test]
fn the_domain_check_runs_before_the_vertex_check() {
    let mut parts = Parts::new(1.0, snug(1.0));
    parts.positions[1] = pt(3.0, 1.5);
    parts.shift_along(2, (0.0, 0.25));
    let pillow = assemble(parts);
    // Side 2 runs along y = 3 from x = 3 to x = 1; moved up it leaves the
    // surface, which ends at 3.
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveOutsideSurface,
            Entity::HalfEdge(pillow.along[2]),
            0.25,
            0.0
        )
    );
}

#[test]
fn the_vertex_check_runs_before_the_p_curve_against_curve_check() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.shift_along(0, (0.0, 0.5));
    parts.positions[3] = pt(1.0, 3.5);
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::VertexOffCurve,
            Entity::Edge(pillow.edge(2)),
            0.5,
            SIDE
        )
    );
}

// Two p-curves off their curves: the halfedge stored first is named, whichever
// edge it is on. The two halfedges of side 0 are stored before those of side 1.
#[test]
fn of_two_misfits_of_one_check_the_first_stored_is_reported() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.shift_along(1, (0.5, 0.0));
    parts.shift_against(0, (0.0, 0.25));
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(pillow.against[0]),
            0.25,
            0.0
        )
    );
}

#[test]
fn of_two_halfedges_on_one_edge_the_first_stored_is_reported() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.shift_along(2, (0.0, 0.5));
    parts.shift_against(2, (0.0, 0.5));
    let pillow = assemble(parts);
    let first = stored_first(&pillow.body, &[pillow.along[2], pillow.against[2]]);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(first),
            0.5,
            0.0
        )
    );
}

// ---------------------------------------------------------------- free halfedges

// A free halfedge has no p-curve, so there is nothing to check on it. Side
// 1's p-curve on the face that runs against the curves is far off, but that
// face is removed, and what is left is honest.
#[test]
fn free_halfedges_are_not_checked() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.shift_against(1, (0.0, 0.75));
    let mut pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurveOffCurve,
            Entity::HalfEdge(pillow.against[1]),
            0.75,
            0.0
        )
    );
    let other = face_of(&pillow.body, pillow.against[0]);
    pillow.body.remove_face(other).unwrap();
    pillow.body.set_kind(rcad_topology::BodyKind::Sheet);
    assert_eq!(pillow.body.validate(session(-12)), Ok(()));
    assert_eq!(pillow.body.validate_geometry(session(-12)), Ok(()));
}

// ---------------------------------------------------------------- structure first

fn loosened(x0: f64) -> Pillow {
    let mut pillow = honest(x0);
    let vertex = pillow
        .body
        .halfedges()
        .get(pillow.along[0])
        .unwrap()
        .origin();
    // Over the growth limit of ten times the session tolerance.
    pillow
        .body
        .set_vertex_tolerance(vertex, Some(11.0 * 2f64.powi(-12)))
        .unwrap();
    pillow
}

fn structure_fault(body: &Body, t: Tolerance) -> ValidationError {
    body.validate(t).expect_err("the body is malformed")
}

#[test]
fn a_structure_fault_comes_back_as_it_is() {
    let pillow = loosened(1.0);
    let t = session(-12);
    let fault = structure_fault(&pillow.body, t);
    assert_eq!(fault.fault, Fault::ToleranceTooLoose);
    assert_eq!(
        pillow.body.validate_geometry(t),
        Err(GeometricError::Structure(fault))
    );
}

// The geometry is also spoiled, three ways, and is not looked at.
#[test]
fn structure_is_checked_before_geometry() {
    let mut parts = Parts::new(1.0, snug(1.0));
    parts.positions[2] = pt(3.0, 4.0);
    parts.shift_along(0, (0.0, -0.5));
    with_domain(&mut parts, 1, 0.0, 3.0);
    let mut pillow = assemble(parts);
    let t = session(-12);
    // Without the structure fault the geometry is refused.
    assert!(matches!(
        pillow.body.validate_geometry(t),
        Err(GeometricError::Misfit(_))
    ));
    let vertex = pillow
        .body
        .halfedges()
        .get(pillow.along[0])
        .unwrap()
        .origin();
    pillow
        .body
        .set_vertex_tolerance(vertex, Some(11.0 * 2f64.powi(-12)))
        .unwrap();
    let fault = structure_fault(&pillow.body, t);
    assert_eq!(
        pillow.body.validate_geometry(t),
        Err(GeometricError::Structure(fault))
    );
}

// A loop that winds the wrong way for its face's sense, with spoiled geometry.
#[test]
fn a_wrong_winding_is_a_structure_fault_whatever_the_geometry() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.positions[1] = pt(3.5, 1.0);
    let mut pillow = assemble(parts);
    let other = face_of(&pillow.body, pillow.against[0]);
    pillow.body.set_face_sense(other, true).unwrap();
    let t = session(-12);
    let fault = structure_fault(&pillow.body, t);
    assert_eq!(fault.fault, Fault::WrongLoopWinding);
    assert_eq!(
        pillow.body.validate_geometry(t),
        Err(GeometricError::Structure(fault))
    );
}

// ---------------------------------------------------------------- properties

// A body that passes the geometry check passes `validate()`: the check runs it
// first, so there is no way round.
#[test]
fn passing_the_geometry_check_implies_passing_validate() {
    let t = session(-12);
    let mut bodies = vec![honest(1.0).body, loosened(1.0).body];
    let mut wrong_sense = honest(1.0);
    let other = face_of(&wrong_sense.body, wrong_sense.against[0]);
    wrong_sense.body.set_face_sense(other, true).unwrap();
    let wrong_sense = wrong_sense.body;
    bodies.push(wrong_sense);
    bodies.push(assemble(cylinder_parts(0.5)).body);
    for body in &bodies {
        if body.validate_geometry(t).is_ok() {
            assert_eq!(body.validate(t), Ok(()));
        }
    }
}

#[test]
fn two_calls_give_the_same_answer() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.shift_along(2, (0.0, 0.5));
    parts.positions[1] = pt(3.0, 1.75);
    let body = assemble(parts).body;
    let t = session(-12);
    let first = body.validate_geometry(t);
    assert!(first.is_err());
    assert_eq!(body.validate_geometry(t), first);
    assert_eq!(body.validate_geometry(t), first);
}

// ---------------------------------------------------------------- the error type

#[test]
fn a_validation_error_converts_and_displays_the_same() {
    let pillow = loosened(1.0);
    let fault = structure_fault(&pillow.body, session(-12));
    let error = GeometricError::from(fault);
    assert_eq!(error, GeometricError::Structure(fault));
    assert_eq!(error.to_string(), fault.to_string());
}

#[test]
fn a_misfit_displays_what_and_where() {
    let mut parts = Parts::new(1.0, wide(1.0));
    parts.positions[1] = pt(3.75, 2.0);
    let pillow = assemble(parts);
    let error = pillow.body.validate_geometry(session(-12)).unwrap_err();
    let text = error.to_string();
    assert!(!text.is_empty());
    // The distance, 1.25 mm, is in the message.
    assert!(text.contains("1.25"), "{text}");
}

#[test]
fn the_error_is_an_error() {
    fn is_error<E: std::error::Error>() {}
    is_error::<GeometricError>();
}
