//! S3b: `Body::validate_geometry` on loops, through the public API only.
//! Written before the code.
//!
//! The loop check runs after the edge checks. It walks every loop that has
//! edges, from the halfedge its boundary names, and at each corner `(h, next)`
//! compares where `h`'s p-curve ends with where `next`'s begins, in `(u, v)`:
//!
//! - `h` ends at `p(b)` if it runs with its edge's curve, and at `p(a)` if it
//!   runs against it. `next` begins at `p(a)` or `p(b)` the other way round.
//! - The gap is scaled by the surface's speed there, `|S_u du + S_v dv|`, and
//!   must be strictly under the larger of the effective tolerances of the
//!   vertex at the corner and of the two edges.
//! - A fault names `HalfEdge(h)`, the parameter is `h`'s edge parameter at the
//!   end of `h` (`b` or `a`), the distance is the scaled gap.
//!
//! On a plane a gap that the edge checks pass is under the tolerance in each
//! p-curve, so a loop fault with them passing needs two p-curves that each
//! miss by under a tolerance in opposite directions: that is how the gaps below
//! are made, `d` up for one side and `d` down for the next, giving `2 d`. The
//! other way to get one is a surface that comes back on itself, where the 3D
//! points agree and the `(u, v)` ones do not: a cylinder's seam, and the top
//! arc of a half cylinder with the wrong sense (docs/enhancements.md, "An arc
//! with the wrong sense is accepted"), which is a full turn out.
//!
//! The thresholds are in `geometric_loops_boundaries.rs`.

use geometry::{
    Circle, Circle2, Cylinder, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface,
    Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, Entity, Face, HalfEdge, Handle, IdSource, Loop, LoopBoundary,
};
use rcad_topology::{GeometricError, Misfit, MisfitKind};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;
use test_bodies::{BlindHole, block_with_blind_hole, cylinder, half_cylinder, world};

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

const RANGES: [(i32, f64); 2] = [(-12, 1.0), (-16, 524_288.0)];

fn wide(x0: f64) -> SharedSurface {
    plane(x0 - 1.0, x0 + SIDE + 1.0)
}

fn halfedges_of(body: &Body, bound: Handle<Loop>) -> Vec<Handle<HalfEdge>> {
    let LoopBoundary::HalfEdges(first) = body.loops().get(bound).unwrap().boundary() else {
        panic!("a loop with edges");
    };
    let mut found = vec![first];
    let mut at = body.halfedges().get(first).unwrap().next();
    while at != first {
        found.push(at);
        at = body.halfedges().get(at).unwrap().next();
    }
    found
}

fn loop_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Loop> {
    body.halfedges()
        .get(halfedge)
        .unwrap()
        .parent_loop()
        .unwrap()
}

/// Of the loops of `candidates`, the one stored first, and the pairs that are
/// in it, in the order a walk from the loop's first halfedge reaches them.
fn first_loop_first_halfedge(
    body: &Body,
    candidates: &[(Handle<HalfEdge>, f64)],
) -> (Handle<HalfEdge>, f64) {
    let bound = body
        .loops()
        .iter()
        .map(|(l, _)| l)
        .find(|&l| candidates.iter().any(|&(h, _)| loop_of(body, h) == l))
        .unwrap();
    let walk = halfedges_of(body, bound);
    *walk
        .iter()
        .find_map(|h| candidates.iter().find(|(c, _)| c == h))
        .unwrap()
}

/// Two sides' p-curves that each miss their curve by `d`, in opposite
/// directions, so that they are `2 d` apart where they meet at corner 1: side 0
/// moved up in v by `d` and side 1 down by `d`, on the halfedges that run with
/// their curves. `d` must be under the tolerance for the edge checks to pass.
fn gap_along(parts: &mut Parts, d: f64) {
    parts.shift_along(0, (0.0, d));
    parts.shift_along(1, (0.0, -d));
}

/// The same at corner 1 on the face that runs against the curves: the
/// loop goes side 1 then side 0 there, so side 1's end is its start.
fn gap_against(parts: &mut Parts, d: f64) {
    parts.shift_against(1, (0.0, -d));
    parts.shift_against(0, (0.0, d));
}

// ---------------------------------------------------------------- loops that close

#[test]
fn a_closed_loop_of_straight_pcurves_passes() {
    for (exponent, x0) in RANGES {
        let body = assemble(Parts::new(x0, wide(x0))).body;
        assert_eq!(body.validate_geometry(session(exponent)), Ok(()), "{x0}");
    }
}

// A gap under the tolerance is not a fault: `2 d` with `d = s / 4` is `s / 2`.
#[test]
fn a_gap_well_under_the_tolerance_passes() {
    for (exponent, x0) in RANGES {
        let s = 2f64.powi(exponent);
        let mut parts = Parts::new(x0, wide(x0));
        gap_along(&mut parts, s / 4.0);
        let body = assemble(parts).body;
        assert_eq!(body.validate_geometry(session(exponent)), Ok(()), "{x0}");
    }
}

/// A disc of radius `r` in the plane: one closed edge, a circle, with one
/// halfedge on each face. Each loop is one halfedge whose next is itself.
fn disc(r: f64) -> Body {
    let t = Tolerance::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let turn = ParameterRange::FULL_TURN;
    let curve = Circle::new(frame, r, turn, t).unwrap();
    let pcurve = Arc::new(
        Circle2::new(
            Point2::new(0.0, 0.0),
            Vector2::new(r, 0.0),
            Winding::CounterClockwise,
            turn,
        )
        .unwrap(),
    );
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(pt(r, 0.0), plane(-4.0, 4.0))
        .unwrap();
    // It encloses nothing, which a solid may not (S9).
    body.set_kind(rcad_topology::BodyKind::Sheet);
    let geometry = EdgeGeometry {
        curve: Arc::new(curve),
        along: pcurve.clone(),
        against: pcurve,
    };
    let made = body
        .make_edge_face(
            Corner::LoneVertex(lone),
            Corner::LoneVertex(lone),
            geometry,
            None,
        )
        .unwrap();
    // The new face winds anticlockwise; the old one, on the other side, not.
    let old = face_of(&body, twin_of(&body, made));
    body.set_face_sense(old, false).unwrap();
    body
}

#[test]
fn a_loop_of_one_circular_halfedge_passes() {
    let body = disc(2.0);
    let t = Tolerance::default();
    assert_eq!(body.validate(t), Ok(()));
    // Each loop is one halfedge, whose next is itself.
    for (bound, _) in body.loops().iter() {
        assert_eq!(halfedges_of(&body, bound).len(), 1);
    }
    assert_eq!(body.validate_geometry(t), Ok(()));
}

// Cylinders go round once, so their loops use the seam twice: the p-curves at
// the ends of the turn are 2 pi apart in u and 0 apart in space, and the loop
// is closed, because each end meets the p-curve of the seam on its own side.
#[test]
fn loops_along_a_cylinders_seam_pass() {
    let t = Tolerance::default();
    let hole = BlindHole {
        centre: [2.0, 2.0],
        radius: 0.5,
        depth: 1.0,
    };
    let bodies = [
        ("cylinder", cylinder(2.0, 3.0, &world(), t)),
        ("half cylinder", half_cylinder(2.0, 3.0, &world(), t)),
        (
            "block with a blind hole",
            block_with_blind_hole([4.0, 4.0, 3.0], hole, &world(), t),
        ),
    ];
    for (what, built) in bodies {
        assert_eq!(built.unwrap().body.validate_geometry(t), Ok(()), "{what}");
    }
}

// ---------------------------------------------------------------- the wrong arc

const RADIUS: f64 = 2.0;
const HEIGHT: f64 = 1.0;

/// Half the side of a cylinder, as a pillow of two faces on the cylinder of
/// radius 2 about the z axis, `u` the angle over `[0, 2 pi]`:
///
/// - side 0, the bottom arc from +x to -x, `u` from 0 to pi;
/// - side 1, the line up at -x;
/// - side 2, the top arc, from -x to +x, and
/// - side 3, the line down at +x.
///
/// With `right_sense`, the top arc runs the right way round, from `u = pi`
/// down to 0, as a clockwise circle. Without it it is the other arc between
/// the same two vertices: anticlockwise from `u = pi` up to `2 pi`, through
/// -y. Its p-curve is made from that arc, so it agrees with it (the edge
/// checks pass) and ends a full turn from where the line down starts.
fn half_side(right_sense: bool) -> Parts {
    let t = Tolerance::default();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let frame = Frame::new(
        origin,
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let surface = Cylinder::new(
        frame,
        RADIUS,
        ParameterRange::FULL_TURN,
        ParameterRange::new(0.0, HEIGHT).unwrap(),
        t,
    )
    .unwrap();
    let half = ParameterRange::new(0.0, PI).unwrap();
    let up = ParameterRange::new(0.0, HEIGHT).unwrap();
    let line2 = |from: (f64, f64), velocity: (f64, f64), domain| {
        Arc::new(
            Line2::new(
                Point2::new(from.0, from.1),
                Vector2::new(velocity.0, velocity.1),
                domain,
            )
            .unwrap(),
        )
    };
    let point = |x: f64, z: f64| Point3::new(x, 0.0, z);
    let wall = |from: Point3, to: Point3, start: (f64, f64), velocity: (f64, f64)| EdgeGeometry {
        curve: Arc::new(Line::between(from, to, t).unwrap()),
        along: line2(start, velocity, up),
        against: line2(start, velocity, up),
    };
    let bottom = EdgeGeometry {
        curve: Arc::new(Circle::new(frame, RADIUS, half, t).unwrap()),
        along: line2((0.0, 0.0), (1.0, 0.0), half),
        against: line2((0.0, 0.0), (1.0, 0.0), half),
    };
    let top = if right_sense {
        let down = Frame::new(
            Point3::new(0.0, 0.0, HEIGHT),
            Vector3::new(0.0, 0.0, -1.0),
            Vector3::new(-1.0, 0.0, 0.0),
            t,
        )
        .unwrap();
        EdgeGeometry {
            curve: Arc::new(Circle::new(down, RADIUS, half, t).unwrap()),
            along: line2((PI, HEIGHT), (-1.0, 0.0), half),
            against: line2((PI, HEIGHT), (-1.0, 0.0), half),
        }
    } else {
        let high = Frame::new(
            Point3::new(0.0, 0.0, HEIGHT),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
            t,
        )
        .unwrap();
        let other_half = ParameterRange::new(PI, TAU).unwrap();
        EdgeGeometry {
            curve: Arc::new(Circle::new(high, RADIUS, other_half, t).unwrap()),
            along: line2((0.0, HEIGHT), (1.0, 0.0), other_half),
            against: line2((0.0, HEIGHT), (1.0, 0.0), other_half),
        }
    };
    Parts {
        corners: [(0.0, 0.0); 4],
        surface: Arc::new(surface),
        positions: vec![
            point(RADIUS, 0.0),
            point(-RADIUS, 0.0),
            point(-RADIUS, HEIGHT),
            point(RADIUS, HEIGHT),
        ],
        sides: vec![
            bottom,
            wall(
                point(-RADIUS, 0.0),
                point(-RADIUS, HEIGHT),
                (PI, 0.0),
                (0.0, 1.0),
            ),
            top,
            wall(
                point(RADIUS, HEIGHT),
                point(RADIUS, 0.0),
                (0.0, HEIGHT),
                (0.0, -1.0),
            ),
        ],
    }
}

fn distance_of(found: Result<(), GeometricError>) -> Misfit {
    match found {
        Err(GeometricError::Misfit(m)) => m,
        other => panic!("a misfit, not {other:?}"),
    }
}

#[test]
fn the_half_side_with_the_right_arc_passes() {
    let pillow = assemble(half_side(true));
    let t = Tolerance::default();
    assert_eq!(pillow.body.validate(t), Ok(()));
    assert_eq!(pillow.body.validate_geometry(t), Ok(()));
}

// The edges all agree with the geometry: only the loop is wrong.
#[test]
fn the_wrong_arc_passes_every_edge_check() {
    let pillow = assemble(half_side(false));
    let t = Tolerance::default();
    assert_eq!(pillow.body.validate(t), Ok(()));
    let found = distance_of(pillow.body.validate_geometry(t));
    assert_eq!(found.kind, MisfitKind::PcurvesApart);
}

// With only the face that runs with the curves left, the fault is at the end of
// the top arc, at its edge's parameter b = 2 pi, a full turn from the start of
// the line down. The gap is 2 pi r in 3D units: the speed of the cylinder in u
// is its radius.
#[test]
fn the_wrong_arc_is_a_full_turn_apart_at_the_end_of_the_arc() {
    let mut pillow = assemble(half_side(false));
    let other = face_of(&pillow.body, pillow.against[0]);
    pillow.body.remove_face(other).unwrap();
    pillow.body.set_kind(rcad_topology::BodyKind::Sheet);
    let t = Tolerance::default();
    assert_eq!(pillow.body.validate(t), Ok(()));
    let found = distance_of(pillow.body.validate_geometry(t));
    assert_eq!(found.kind, MisfitKind::PcurvesApart);
    assert_eq!(found.entity, Entity::HalfEdge(pillow.along[2]));
    assert_eq!(found.parameter, TAU);
    let expected = TAU * RADIUS;
    assert!(
        (found.distance - expected).abs() <= 1e-9 * expected,
        "{} against {expected}",
        found.distance
    );
}

// With only the face that runs against the curves left, the walk goes the
// other way round, and the fault is where the line down ends and the top arc
// begins: the halfedge is the line's, which runs against its curve, so the
// parameter is the start of the line's edge.
#[test]
fn the_wrong_arc_seen_from_the_other_face_names_the_halfedge_before_it() {
    let mut pillow = assemble(half_side(false));
    let ordered = face_of(&pillow.body, pillow.along[0]);
    pillow.body.remove_face(ordered).unwrap();
    pillow.body.set_kind(rcad_topology::BodyKind::Sheet);
    let t = Tolerance::default();
    assert_eq!(pillow.body.validate(t), Ok(()));
    let found = distance_of(pillow.body.validate_geometry(t));
    assert_eq!(found.kind, MisfitKind::PcurvesApart);
    assert_eq!(found.entity, Entity::HalfEdge(pillow.against[3]));
    assert_eq!(found.parameter, 0.0);
    let expected = TAU * RADIUS;
    assert!((found.distance - expected).abs() <= 1e-9 * expected);
}

// With both faces, both loops are wrong, and the first loop in storage is the
// one reported.
#[test]
fn of_two_wrong_loops_the_first_stored_is_reported() {
    let pillow = assemble(half_side(false));
    let (halfedge, parameter) = first_loop_first_halfedge(
        &pillow.body,
        &[(pillow.along[2], TAU), (pillow.against[3], 0.0)],
    );
    let found = distance_of(pillow.body.validate_geometry(Tolerance::default()));
    assert_eq!(found.kind, MisfitKind::PcurvesApart);
    assert_eq!(found.entity, Entity::HalfEdge(halfedge));
    assert_eq!(found.parameter, parameter);
}

// ---------------------------------------------------------------- scaled by the radius

/// The half side with the right arc, its bottom arc's p-curve (on the face
/// that runs with the curves) starting `g` along in `u` and still ending at
/// `pi`. The corner before it, where the line down ends at `(0, 0)`, is `g`
/// apart in `u`. The cylinder's speed in `u` is its radius, exactly at
/// `u = 0`, so the gap is `r g`: exact for powers of two. The chord to the
/// shifted start, `2 r sin(g / 2)`, is just under `r g`, so the edge checks,
/// which measure the chord at the edge's tolerance, pass when `r g` is at the
/// tolerance.
fn arc_started_late(g: f64) -> Pillow {
    let mut parts = half_side(true);
    let late = Line2::new(
        Point2::new(g, 0.0),
        Vector2::new((PI - g) / PI, 0.0),
        ParameterRange::new(0.0, PI).unwrap(),
    )
    .unwrap();
    parts.sides[0].along = Arc::new(late);
    assemble(parts)
}

#[test]
fn the_cylinders_speed_in_u_is_its_radius_exactly_at_the_seam() {
    let d = half_side(true).surface.derivatives(0.0, 0.0, 1).unwrap();
    assert_eq!(d.get(1, 0).unwrap(), Vector3::new(0.0, RADIUS, 0.0));
    assert_eq!(d.get(0, 1).unwrap(), Vector3::new(0.0, 0.0, 1.0));
}

// The session is s = 2^-12 and r = 2, so g = s / 2 gives a gap of r g = s:
// at the tolerance, a fault. One ulp of s under passes; one over fails. Taken
// in parameter units the gap would be s / 2 and pass; taken as the chord it
// would be under s and pass.
#[test]
fn a_gap_in_u_on_a_cylinder_is_scaled_by_the_radius_at_under_and_over() {
    let s = 2f64.powi(-12);
    let prev = f64::from_bits(s.to_bits() - 1);
    let next = f64::from_bits(s.to_bits() + 1);
    let chord = 2.0 * RADIUS * (s / RADIUS / 2.0).sin();
    assert!(chord < s, "the chord {chord} must pass the edge checks");
    for (gap, fails) in [(s, true), (prev, false), (next, true)] {
        let pillow = arc_started_late(gap / RADIUS);
        assert_eq!(pillow.body.validate(session(-12)), Ok(()));
        let found = pillow.body.validate_geometry(session(-12));
        if fails {
            assert_eq!(
                found,
                misfit(
                    MisfitKind::PcurvesApart,
                    Entity::HalfEdge(pillow.along[3]),
                    gap,
                    HEIGHT
                ),
                "{gap}"
            );
        } else {
            assert_eq!(found, Ok(()), "{gap}");
        }
    }
}

// ---------------------------------------------------------------- which halfedge, which end

// Corner 1 of the loop that runs with the curves: side 0 ends there, so `h` is
// side 0's halfedge, which runs with its curve, and the parameter is its end,
// `b = 2`. The gap is `2 d`, and `d` is under the tolerance, so the edge checks
// pass.
#[test]
fn a_halfedge_running_with_its_curve_names_the_curves_end() {
    for (exponent, x0) in RANGES {
        let d = 0.75 * 2f64.powi(exponent);
        let mut parts = Parts::new(x0, wide(x0));
        gap_along(&mut parts, d);
        let pillow = assemble(parts);
        assert_eq!(
            pillow.body.validate_geometry(session(exponent)),
            misfit(
                MisfitKind::PcurvesApart,
                Entity::HalfEdge(pillow.along[0]),
                2.0 * d,
                SIDE
            ),
            "{x0}"
        );
    }
}

// On the face that runs against the curves the loop goes side 1 then side 0
// at corner 1. `h` is side 1's halfedge, which runs against its curve, so its
// end is the curve's start, `a = 0`.
#[test]
fn a_halfedge_running_against_its_curve_names_the_curves_start() {
    for (exponent, x0) in RANGES {
        let d = 0.75 * 2f64.powi(exponent);
        let mut parts = Parts::new(x0, wide(x0));
        gap_against(&mut parts, d);
        let pillow = assemble(parts);
        assert_eq!(
            pillow.body.validate_geometry(session(exponent)),
            misfit(
                MisfitKind::PcurvesApart,
                Entity::HalfEdge(pillow.against[1]),
                2.0 * d,
                0.0
            ),
            "{x0}"
        );
    }
}

// The last corner of a loop, from the last halfedge back to the first, is
// checked too: the gap at corner 0, between side 3 and side 0 (side 3 ends at
// corner 0; its p-curve is moved up along itself, side 0's down).
#[test]
fn the_corner_from_the_last_halfedge_back_to_the_first_is_checked() {
    let s = 2f64.powi(-12);
    let d = 0.75 * s;
    let mut parts = Parts::new(1.0, wide(1.0));
    // Side 3 runs down x = 1 from y = 3 to y = 1; moved in u by d, it ends at
    // (1 + d, 1). Side 0 starts at (1 - d, 1).
    parts.shift_along(3, (d, 0.0));
    parts.shift_along(0, (-d, 0.0));
    let pillow = assemble(parts);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurvesApart,
            Entity::HalfEdge(pillow.along[3]),
            2.0 * d,
            SIDE
        )
    );
}

// The first fault met walking from the loop's first halfedge is the one
// reported. The shifts below make every corner of the loop a gap of `2 d`
// (side 0 up and side 1 down at corner 1; side 1 down and side 2 up at corner
// 2; side 2 up and side 3 down along itself at corner 3; side 3 down and side 0
// up at corner 0), so the answer is whichever halfedge the walk reaches first.
#[test]
fn the_first_corner_of_a_walk_from_the_loops_first_halfedge_is_reported() {
    let s = 2f64.powi(-12);
    let d = 0.75 * s;
    let mut parts = Parts::new(1.0, wide(1.0));
    gap_along(&mut parts, d);
    parts.shift_along(2, (0.0, d));
    parts.shift_along(3, (0.0, -d));
    let pillow = assemble(parts);
    let candidates: Vec<_> = pillow.along.iter().map(|&h| (h, SIDE)).collect();
    let (halfedge, parameter) = first_loop_first_halfedge(&pillow.body, &candidates);
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurvesApart,
            Entity::HalfEdge(halfedge),
            2.0 * d,
            parameter
        )
    );
}

// Two loops with gaps: the loop stored first is reported.
#[test]
fn the_first_loop_in_storage_is_reported() {
    let d = 0.75 * 2f64.powi(-12);
    let mut parts = Parts::new(1.0, wide(1.0));
    gap_along(&mut parts, d);
    gap_against(&mut parts, d);
    let pillow = assemble(parts);
    let (halfedge, parameter) = first_loop_first_halfedge(
        &pillow.body,
        &[(pillow.along[0], SIDE), (pillow.against[1], 0.0)],
    );
    assert_eq!(
        pillow.body.validate_geometry(session(-12)),
        misfit(
            MisfitKind::PcurvesApart,
            Entity::HalfEdge(halfedge),
            2.0 * d,
            parameter
        )
    );
}

// ---------------------------------------------------------------- order

// The loop check is the last: a fault of an edge check is reported even when
// the loop fault is on an earlier loop.
#[test]
fn a_loop_fault_does_not_hide_an_edge_fault() {
    let s = 2f64.powi(-12);
    let d = 0.75 * s;
    let mut parts = Parts::new(1.0, wide(1.0));
    gap_along(&mut parts, d);
    // Side 3's p-curve is 2 s off its curve: a fault of the edge check.
    parts.shift_along(3, (2.0 * s, 0.0));
    let pillow = assemble(parts);
    let found = distance_of(pillow.body.validate_geometry(session(-12)));
    assert_eq!(found.kind, MisfitKind::PcurveOffCurve);
    assert_eq!(found.entity, Entity::HalfEdge(pillow.along[3]));
    // And a vertex off its curve comes before a loop fault too.
    let mut parts = Parts::new(1.0, wide(1.0));
    gap_along(&mut parts, d);
    parts.positions[2] = pt(3.0, 3.5);
    let pillow = assemble(parts);
    let found = distance_of(pillow.body.validate_geometry(session(-12)));
    assert_eq!(found.kind, MisfitKind::VertexOffCurve);
}

// ---------------------------------------------------------------- what is not a loop

// A loop of free halfedges has no p-curves and is not looked at; a gap on the
// face that was removed goes with it.
#[test]
fn free_halfedges_have_no_corners_to_check() {
    let d = 0.75 * 2f64.powi(-12);
    let mut parts = Parts::new(1.0, wide(1.0));
    gap_against(&mut parts, d);
    let mut pillow = assemble(parts);
    assert!(pillow.body.validate_geometry(session(-12)).is_err());
    let other = face_of(&pillow.body, pillow.against[0]);
    pillow.body.remove_face(other).unwrap();
    pillow.body.set_kind(rcad_topology::BodyKind::Sheet);
    assert_eq!(pillow.body.validate_geometry(session(-12)), Ok(()));
}

// A loop that is a lone vertex has no corners.
#[test]
fn a_lone_vertex_has_no_corners() {
    let mut body = Body::new(IdSource::new());
    body.make_vertex_face_shell(pt(1.0, 1.0), wide(1.0))
        .unwrap();
    body.set_kind(rcad_topology::BodyKind::Sheet);
    let t = session(-12);
    assert_eq!(body.validate(t), Ok(()));
    assert_eq!(body.validate_geometry(t), Ok(()));
}

// ---------------------------------------------------------------- properties

#[test]
fn passing_still_implies_validate_and_the_answer_is_the_same_twice() {
    let d = 0.75 * 2f64.powi(-12);
    let mut spoiled = Parts::new(1.0, wide(1.0));
    gap_along(&mut spoiled, d);
    let bodies = [
        (assemble(Parts::new(1.0, wide(1.0))).body, session(-12)),
        (assemble(spoiled).body, session(-12)),
        (assemble(half_side(false)).body, Tolerance::default()),
        (assemble(half_side(true)).body, Tolerance::default()),
    ];
    for (body, t) in &bodies {
        let first = body.validate_geometry(*t);
        assert_eq!(body.validate_geometry(*t), first);
        if first.is_ok() {
            assert_eq!(body.validate(*t), Ok(()));
        }
    }
}
