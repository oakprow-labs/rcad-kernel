//! Task 20: `validate()` checks which way each loop winds in
//! its face's (u, v) space, given the face's sense.
//!
//! Bodies here are flat "pillows": a polygon in the plane `z = 0` whose
//! interior is one face and whose exterior is another, so one of them winds
//! clockwise in (u, v) whatever order the corners come in. That one is the
//! face that must have its sense set to `false`.

use geometry::{
    Circle, Circle2, Curve2, Curve2Derivatives, Ellipse, Ellipse2, Frame, GeometryError, Line,
    Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, Entity, Face, Fault, HalfEdge, Handle, IdSource, LoadError, Loop,
    LoopBoundary, ValidationError,
};
use records::RecordError;
use std::sync::Arc;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    );
    let side = ParameterRange::new(-100.0, 100.0).unwrap();
    Arc::new(Plane::new(frame.unwrap(), side, side, tolerance()).unwrap())
}

/// The straight p-curve from `a` to `b`, with parameter 0 to 1. Unlike
/// `Line2` it returns `a` and `b` exactly at its ends, so that tests that
/// depend on the last bit of a coordinate control it.
///
/// `records` recognises a shape by downcasting, so a `Segment2` presents a
/// `Line2` through `as_any` to be seen as straight, as `validate` needs. That
/// line only stands in for the type: a zero-length segment gets a unit
/// velocity, since a `Line2` cannot have none, and nothing here is saved.
struct Segment2 {
    a: Point2,
    b: Point2,
    stand_in: Line2,
}

impl Segment2 {
    fn new(a: Point2, b: Point2) -> Self {
        let velocity = Vector2::new(b.u - a.u, b.v - a.v);
        let velocity = if velocity == Vector2::ZERO {
            Vector2::new(1.0, 0.0)
        } else {
            velocity
        };
        let domain = ParameterRange::new(0.0, 1.0).unwrap();
        let stand_in = Line2::new(a, velocity, domain).unwrap();
        Self { a, b, stand_in }
    }

    fn velocity(&self) -> Vector2 {
        Vector2::new(self.b.u - self.a.u, self.b.v - self.a.v)
    }
}

impl Curve2 for Segment2 {
    fn as_any(&self) -> &dyn std::any::Any {
        &self.stand_in
    }

    fn domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 1.0).unwrap()
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.domain().check(t)?;
        Ok(if t == 0.0 {
            self.a
        } else if t == 1.0 {
            self.b
        } else {
            self.a + self.velocity() * t
        })
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        let point = self.evaluate(t)?;
        let velocity = self.velocity();
        Curve2Derivatives::from_fn(point, order, |k| match k {
            1 => velocity,
            _ => Vector2::ZERO,
        })
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
    ) -> Result<std::sync::Arc<dyn Curve2 + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

fn uv(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

fn point3(p: Point2) -> Point3 {
    Point3::new(p.u, p.v, 0.0)
}

/// A straight edge in the plane `z = 0`, with `(u, v) = (x, y)` on both
/// sides. A zero-length one gets a curve elsewhere, since a line cannot have
/// no length; `validate` does not compare curves with p-curves.
fn segment(from: Point2, to: Point2) -> EdgeGeometry {
    let (a, b) = if from == to {
        (Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 0.0))
    } else {
        (point3(from), point3(to))
    };
    let pcurve = Arc::new(Segment2::new(from, to));
    EdgeGeometry {
        curve: Arc::new(Line::between(a, b, tolerance()).unwrap()),
        along: pcurve.clone(),
        against: pcurve,
    }
}

fn twin(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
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

fn outer_of(body: &Body, face: Handle<Face>) -> Handle<Loop> {
    body.faces().get(face).unwrap().outer_loop()
}

fn first_halfedge(body: &Body, bound: Handle<Loop>) -> Handle<HalfEdge> {
    match body.loops().get(bound).unwrap().boundary() {
        LoopBoundary::HalfEdges(halfedge) => halfedge,
        LoopBoundary::Vertex(_) => panic!("a loop with edges"),
    }
}

fn start_of(body: &Body, halfedge: Handle<HalfEdge>) -> Point2 {
    let vertex = body.halfedges().get(halfedge).unwrap().origin();
    let p = body.vertices().get(vertex).unwrap().position();
    uv(p.x, p.y)
}

fn fault(fault: Fault, bound: Handle<Loop>) -> Result<(), ValidationError> {
    let entity = Entity::Loop(bound);
    Err(ValidationError { fault, entity })
}

fn wrong_winding(bound: Handle<Loop>) -> Result<(), ValidationError> {
    fault(Fault::WrongLoopWinding, bound)
}

/// A pillow with corners in the given order. Returns the body, the face whose
/// loop runs through the corners in that order, and the face whose loop runs
/// the other way. Both start with the sense `true`.
fn pillow(corners: &[Point2]) -> (Body, Handle<Face>, Handle<Face>) {
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(point3(corners[0]), plane())
        .unwrap();
    let mut last = Corner::LoneVertex(lone);
    let mut sides = Vec::new();
    for pair in corners.windows(2) {
        let geometry = segment(pair[0], pair[1]);
        let made = body
            .make_edge_vertex(last, point3(pair[1]), geometry)
            .unwrap();
        last = Corner::Before(twin(&body, made));
        sides.push(made);
    }
    let closing = segment(*corners.last().unwrap(), corners[0]);
    let first = Corner::Before(sides[0]);
    let made = body.make_edge_face(last, first, closing, None).unwrap();
    let ordered = face_of(&body, made);
    let other = face_of(&body, twin(&body, made));
    (body, ordered, other)
}

const SQUARE: [(f64, f64); 4] = [(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)];

/// The corners of a square, anticlockwise unless `reversed`.
fn square(reversed: bool) -> Vec<Point2> {
    let mut corners: Vec<_> = SQUARE.iter().map(|&(x, y)| uv(x, y)).collect();
    if reversed {
        corners.reverse();
    }
    corners
}

#[test]
fn a_pillow_is_valid_when_its_clockwise_face_has_sense_false() {
    let (mut body, anticlockwise, clockwise) = pillow(&square(false));
    body.set_face_sense(clockwise, false).unwrap();
    assert_eq!(body.validate(tolerance()), Ok(()));
    assert!(body.faces().get(anticlockwise).unwrap().same_sense());
    assert!(!body.faces().get(clockwise).unwrap().same_sense());
}

#[test]
fn a_clockwise_outer_loop_with_sense_true_is_refused() {
    let (body, _, clockwise) = pillow(&square(false));
    let expected = wrong_winding(outer_of(&body, clockwise));
    assert_eq!(body.validate(tolerance()), expected);
}

// The corners the other way round: the faces swap roles.
#[test]
fn reversing_the_corners_swaps_which_face_is_wrong() {
    let (mut body, ordered, other) = pillow(&square(true));
    let expected = wrong_winding(outer_of(&body, ordered));
    assert_eq!(body.validate(tolerance()), expected);
    body.set_face_sense(ordered, false).unwrap();
    assert_eq!(body.validate(tolerance()), Ok(()));
    assert!(body.faces().get(other).unwrap().same_sense());
}

// Sense false and a loop that winds anticlockwise is as wrong as sense true
// and a clockwise one.
#[test]
fn an_anticlockwise_outer_loop_with_sense_false_is_refused() {
    let (mut body, anticlockwise, clockwise) = pillow(&square(false));
    body.set_face_sense(clockwise, false).unwrap();
    body.set_face_sense(anticlockwise, false).unwrap();
    let expected = wrong_winding(outer_of(&body, anticlockwise));
    assert_eq!(body.validate(tolerance()), expected);
}

#[test]
fn the_sense_of_a_face_can_be_set_back() {
    let (mut body, _, clockwise) = pillow(&square(false));
    body.set_face_sense(clockwise, false).unwrap();
    assert_eq!(body.validate(tolerance()), Ok(()));
    body.set_face_sense(clockwise, true).unwrap();
    assert!(body.faces().get(clockwise).unwrap().same_sense());
    let expected = wrong_winding(outer_of(&body, clockwise));
    assert_eq!(body.validate(tolerance()), expected);
}

// Not convex, so that most corners turn the way opposite to the winding. The
// rule looks only at the lowest corner, and still gets it right.
#[test]
fn a_concave_loop_is_judged_right() {
    let l_shape: Vec<_> = [
        (0.0, 0.0),
        (4.0, 0.0),
        (4.0, 1.0),
        (1.0, 1.0),
        (1.0, 4.0),
        (0.0, 4.0),
    ]
    .iter()
    .map(|&(x, y)| uv(x, y))
    .collect();
    let mut reversed = l_shape.clone();
    reversed.reverse();
    // And a shape whose lowest corner is a reflex-looking dent: a "V" notch
    // at the bottom, with the lowest corners at the tips.
    let notch: Vec<_> = [(0.0, 0.0), (2.0, 3.0), (4.0, 0.0), (4.0, 5.0), (0.0, 5.0)]
        .iter()
        .map(|&(x, y)| uv(x, y))
        .collect();
    let mut notch_reversed = notch.clone();
    notch_reversed.reverse();
    for (order, ordered_is_anticlockwise) in [
        (l_shape, true),
        (reversed, false),
        (notch, true),
        (notch_reversed, false),
    ] {
        let (mut body, ordered, other) = pillow(&order);
        let wrong = if ordered_is_anticlockwise {
            other
        } else {
            ordered
        };
        assert_eq!(
            body.validate(tolerance()),
            wrong_winding(outer_of(&body, wrong)),
            "{order:?}"
        );
        body.set_face_sense(wrong, false).unwrap();
        assert_eq!(body.validate(tolerance()), Ok(()), "{order:?}");
    }
}

// Two corners are at the lowest v. The one with the lower u is the extreme
// corner; the other turns the same way here, but only because the first one
// is the start of the flat bottom. Every starting corner gives one answer.
#[test]
fn the_corner_a_loop_starts_at_does_not_matter() {
    for shift in 0..4 {
        let mut corners = square(false);
        corners.rotate_left(shift);
        let (mut body, _, clockwise) = pillow(&corners);
        body.set_face_sense(clockwise, false).unwrap();
        assert_eq!(body.validate(tolerance()), Ok(()), "{shift}");
    }
}

// A zero-length edge repeats a vertex, here at the lowest corner and at its
// neighbour. The next different vertex decides the turn.
#[test]
fn a_repeated_vertex_does_not_hide_the_winding() {
    let mut corners = square(false);
    corners.insert(1, corners[0]);
    corners.insert(0, corners[3]);
    corners.push(corners[0]);
    let (mut body, _, clockwise) = pillow(&corners);
    let expected = wrong_winding(outer_of(&body, clockwise));
    assert_eq!(body.validate(tolerance()), expected);
    body.set_face_sense(clockwise, false).unwrap();
    assert_eq!(body.validate(tolerance()), Ok(()));
}

// A loop that goes out and straight back encloses nothing, so it has no
// winding. Both faces of this pillow are such loops.
#[test]
fn a_loop_with_no_area_is_degenerate() {
    let corners = [uv(0.0, 0.0), uv(1.0, 0.0), uv(2.0, 0.0)];
    let (body, _, _) = pillow(&corners);
    let found = body.validate(tolerance()).unwrap_err();
    assert_eq!(found.fault, Fault::DegenerateLoop);
    assert_eq!(body.validate_structure(tolerance()), Ok(()));
}

// The structure check has no say about winding.
#[test]
fn validate_structure_does_not_look_at_winding() {
    let (body, _, _) = pillow(&square(false));
    assert_eq!(body.validate_structure(tolerance()), Ok(()));
    assert!(body.validate(tolerance()).is_err());
}

/// 2^-53, the gap between neighbours of 0.5.
const U: f64 = 1.0 / 9007199254740992.0;

// For a = (0.5 + k U, 0.5 + j U), b = (12, 12), c = (24, 24), the exact
// determinant of a, b, c is 12 (j - k) U, so the triangle turns anticlockwise
// exactly when j > k. In plain `f64` the sign is often wrong or lost: the
// subtractions round, and 12 U is below the rounding of the products. a is
// the lowest vertex, so its turn decides the winding.
#[test]
fn a_sliver_one_ulp_off_a_line_is_judged_exactly() {
    let naive =
        |a: Point2, b: Point2, c: Point2| (b.u - a.u) * (c.v - a.v) - (b.v - a.v) * (c.u - a.u);
    let mut naive_wrong = 0;
    for k in 0..6 {
        for j in 0..6 {
            if j == k {
                continue;
            }
            let a = uv(0.5 + k as f64 * U, 0.5 + j as f64 * U);
            let (b, c) = (uv(12.0, 12.0), uv(24.0, 24.0));
            let anticlockwise = j > k;
            if (naive(a, b, c) > 0.0) != anticlockwise {
                naive_wrong += 1;
            }
            let (mut body, ordered, other) = pillow(&[a, b, c]);
            let (right, wrong) = if anticlockwise {
                (ordered, other)
            } else {
                (other, ordered)
            };
            assert_eq!(
                body.validate(tolerance()),
                wrong_winding(outer_of(&body, wrong)),
                "{k} {j}"
            );
            body.set_face_sense(wrong, false).unwrap();
            assert_eq!(body.validate(tolerance()), Ok(()), "{k} {j}");
            assert!(body.faces().get(right).unwrap().same_sense());
        }
    }
    // The test means something only if plain `f64` fails on some of these.
    assert!(naive_wrong > 0);
}

// Holes.

/// A square pillow with a triangular hole in the face whose loop runs through
/// the corners in the order given: first a ring of three edges, whose other
/// side makes a face of its own, then a bridge to the square, cut again to
/// leave the ring as a hole.
struct Holed {
    body: Body,
    /// The face with the hole, the face on the far side of the square, and
    /// the face inside the hole.
    face: Handle<Face>,
    far: Handle<Face>,
    patch: Handle<Face>,
    hole: Handle<Loop>,
}

fn holed(reversed: bool, ring: [Point2; 3]) -> Holed {
    let (mut body, face, far) = pillow(&square(reversed));
    let corner = first_halfedge(&body, outer_of(&body, face));
    let from = start_of(&body, corner);
    let bridge = segment(from, ring[0]);
    let bridge = body
        .make_edge_vertex(Corner::Before(corner), point3(ring[0]), bridge)
        .unwrap();
    let at = Corner::Before(twin(&body, bridge));
    let first = segment(ring[0], ring[1]);
    let first = body.make_edge_vertex(at, point3(ring[1]), first).unwrap();
    let at = Corner::Before(twin(&body, first));
    let second = segment(ring[1], ring[2]);
    let second = body.make_edge_vertex(at, point3(ring[2]), second).unwrap();
    // Closing the ring makes the triangle a face; the other side of the ring
    // stays with the bridge, and the hole comes from cutting that off.
    let (from, to) = (Corner::Before(twin(&body, second)), Corner::Before(first));
    let closing = segment(ring[2], ring[0]);
    let closing = body.make_edge_face(from, to, closing, None).unwrap();
    let patch = face_of(&body, closing);
    let hole = body.kill_edge_make_hole(bridge).unwrap();
    assert_eq!(body.faces().get(face).unwrap().inner_loops(), &[hole]);
    Holed {
        body,
        face,
        far,
        patch,
        hole,
    }
}

fn triangle(anticlockwise: bool) -> [Point2; 3] {
    let mut corners = [uv(1.0, 1.0), uv(2.0, 1.0), uv(1.5, 2.0)];
    if !anticlockwise {
        corners.reverse();
    }
    corners
}

// The ring as made is the other side of an anticlockwise patch, so the hole
// runs clockwise: right in a face with sense true.
#[test]
fn a_hole_wound_clockwise_is_right() {
    let mut h = holed(false, triangle(true));
    h.body.set_face_sense(h.far, false).unwrap();
    assert_eq!(h.body.validate(tolerance()), Ok(()));
}

#[test]
fn a_hole_wound_anticlockwise_is_refused() {
    let mut h = holed(false, triangle(false));
    h.body.set_face_sense(h.far, false).unwrap();
    // The patch is clockwise here, so its sense is false.
    h.body.set_face_sense(h.patch, false).unwrap();
    assert_eq!(h.body.validate(tolerance()), wrong_winding(h.hole));
}

// With sense false the roles swap: the outer loop runs clockwise and the
// hole anticlockwise.
#[test]
fn a_face_with_sense_false_wants_its_hole_anticlockwise() {
    let mut h = holed(true, triangle(false));
    h.body.set_face_sense(h.face, false).unwrap();
    h.body.set_face_sense(h.patch, false).unwrap();
    assert_eq!(h.body.validate(tolerance()), Ok(()));
    // The same face with its sense back to true: the outer loop is the
    // first one checked.
    h.body.set_face_sense(h.face, true).unwrap();
    let outer = outer_of(&h.body, h.face);
    assert_eq!(h.body.validate(tolerance()), wrong_winding(outer));
    // And with only the hole the wrong way, so that it is the one reported.
    let mut h = holed(true, triangle(true));
    h.body.set_face_sense(h.face, false).unwrap();
    assert_eq!(h.body.validate(tolerance()), wrong_winding(h.hole));
}

// A face made by splitting another has the sense of the one it split.
#[test]
fn splitting_a_face_keeps_its_sense() {
    let (mut body, anticlockwise, clockwise) = pillow(&square(false));
    body.set_face_sense(clockwise, false).unwrap();
    for (face, sense) in [(clockwise, false), (anticlockwise, true)] {
        let first = first_halfedge(&body, outer_of(&body, face));
        let second = body.halfedges().get(first).unwrap().next();
        let third = body.halfedges().get(second).unwrap().next();
        let diagonal = segment(start_of(&body, first), start_of(&body, third));
        let (from, to) = (Corner::Before(first), Corner::Before(third));
        let made = body.make_edge_face(from, to, diagonal, None).unwrap();
        let new_face = face_of(&body, made);
        assert_ne!(new_face, face);
        assert_eq!(body.faces().get(new_face).unwrap().same_sense(), sense);
        assert_eq!(body.faces().get(face).unwrap().same_sense(), sense);
        assert_eq!(body.validate(tolerance()), Ok(()));
    }
}

#[test]
fn a_new_face_has_sense_true() {
    let mut body = Body::new(IdSource::new());
    let bound = body
        .make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane())
        .unwrap();
    let face = body.loops().get(bound).unwrap().face();
    assert!(body.faces().get(face).unwrap().same_sense());
}

#[test]
fn setting_the_sense_of_a_removed_face_is_refused() {
    let mut body = Body::new(IdSource::new());
    let bound = body
        .make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane())
        .unwrap();
    let face = body.loops().get(bound).unwrap().face();
    body.kill_vertex_face_shell(bound).unwrap();
    assert_eq!(
        body.set_face_sense(face, false),
        Err(rcad_topology::TopologyError::StaleHandle)
    );
}

// A pillow is a body with a face on each side of one plane, so it is wound
// right only with the back face reversed.
#[test]
fn a_pillow_needs_its_back_face_reversed() {
    let (mut body, _, back) = pillow(&square(false));
    assert!(body.validate(tolerance()).is_err());
    body.set_face_sense(back, false).unwrap();
    assert_eq!(body.validate(tolerance()), Ok(()));
}

/// A `-0.0` sorts below `0.0` by `total_cmp`, but it is the same height. A
/// collinear corner on the bottom edge with v = `-0.0` must not be taken for
/// the lowest corner, where the turn is straight and the loop would read as
/// having no area. Found by the phase 2 stress test.
#[test]
fn negative_zero_does_not_pick_a_collinear_corner() {
    let bottom = [
        [(0.0, 0.0), (2.0, -0.0), (4.0, 0.0)],
        [(0.0, -0.0), (2.0, -0.0), (4.0, -0.0)],
        [(0.0, -0.0), (2.0, 0.0), (4.0, -0.0)],
    ];
    for row in bottom {
        let mut corners: Vec<_> = row.iter().map(|&(x, y)| uv(x, y)).collect();
        corners.extend([uv(4.0, 4.0), uv(0.0, 4.0)]);
        for reversed in [false, true] {
            let mut corners = corners.clone();
            if reversed {
                corners.reverse();
            }
            for start in 0..corners.len() {
                let mut turned = corners.clone();
                turned.rotate_left(start);
                let (mut body, ordered, other) = pillow(&turned);
                let clockwise = if reversed { ordered } else { other };
                body.set_face_sense(clockwise, false).unwrap();
                assert_eq!(
                    body.validate(tolerance()),
                    Ok(()),
                    "{row:?} reversed {reversed} start {start}"
                );
            }
        }
    }
}

/// A disk: one circular edge in the plane, the inside one face and the outside
/// another. One face's loop runs along the edge and the other's against it,
/// so their windings are opposite whichever way the circle turns, and exactly
/// one face needs sense `false`.
#[test]
fn a_circle_walked_against_its_edge_winds_the_other_way() {
    for winding in [Winding::CounterClockwise, Winding::Clockwise] {
        let geometry = || {
            let turn = ParameterRange::FULL_TURN;
            let frame = Frame::new(
                Point3::new(0.0, 0.0, 0.0),
                Vector3::new(0.0, 0.0, 1.0),
                Vector3::new(1.0, 0.0, 0.0),
                tolerance(),
            )
            .unwrap();
            let circle = Circle::new(frame, 2.0, turn, tolerance()).unwrap();
            let pcurve = Arc::new(
                Circle2::new(uv(0.0, 0.0), Vector2::new(2.0, 0.0), winding, turn).unwrap(),
            );
            EdgeGeometry {
                curve: Arc::new(circle),
                along: pcurve.clone(),
                against: pcurve,
            }
        };
        let build = || {
            let mut body = Body::new(IdSource::new());
            let lone = body
                .make_vertex_face_shell(Point3::new(2.0, 0.0, 0.0), plane())
                .unwrap();
            let lone = Corner::LoneVertex(lone);
            let made = body.make_edge_face(lone, lone, geometry(), None).unwrap();
            let faces = (face_of(&body, made), face_of(&body, twin(&body, made)));
            (body, faces)
        };
        let (body, _) = build();
        assert!(
            body.validate(tolerance()).is_err(),
            "{winding:?}: both senses true"
        );
        let mut valid = 0;
        for flip in [0, 1] {
            let (mut body, (a, b)) = build();
            body.set_face_sense([a, b][flip], false).unwrap();
            if body.validate(tolerance()).is_ok() {
                valid += 1;
            }
        }
        assert_eq!(valid, 1, "{winding:?}: exactly one face is reversed");
    }
}

/// The disk above, with the face named: the one whose loop runs along an
/// anticlockwise circle, or against a clockwise one, winds anticlockwise.
#[test]
fn a_circle_says_which_of_its_faces_is_reversed() {
    for winding in [Winding::CounterClockwise, Winding::Clockwise] {
        let turn = ParameterRange::FULL_TURN;
        let circle = arc(winding, turn);
        let mut body = Body::new(IdSource::new());
        let lone = body
            .make_vertex_face_shell(Point3::new(2.0, 0.0, 0.0), plane())
            .unwrap();
        let lone = Corner::LoneVertex(lone);
        let along = body.make_edge_face(lone, lone, circle, None).unwrap();
        let against = twin(&body, along);
        let clockwise = match winding {
            Winding::CounterClockwise => face_of(&body, against),
            Winding::Clockwise => face_of(&body, along),
        };
        assert_eq!(
            body.validate(tolerance()),
            wrong_winding(outer_of(&body, clockwise)),
            "{winding:?}"
        );
        body.set_face_sense(clockwise, false).unwrap();
        assert_eq!(body.validate(tolerance()), Ok(()), "{winding:?}");
    }
}

/// An arc of radius 2 about the origin, from angle 0, over `domain`.
fn arc(winding: Winding, domain: ParameterRange) -> EdgeGeometry {
    let up = match winding {
        Winding::CounterClockwise => 1.0,
        Winding::Clockwise => -1.0,
    };
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, up),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    )
    .unwrap();
    let pcurve =
        Arc::new(Circle2::new(uv(0.0, 0.0), Vector2::new(2.0, 0.0), winding, domain).unwrap());
    EdgeGeometry {
        curve: Arc::new(Circle::new(frame, 2.0, domain, tolerance()).unwrap()),
        along: pcurve.clone(),
        against: pcurve,
    }
}

// A loop of lines and arcs is judged by its signed area. A half disk winds as
// its arc turns for the face of the arc's halfedge, and the other way for the
// other face, so each face passes only with the sense that says so; the first
// face in the arena with the wrong one is reported.
fn assert_half_disk_is_judged(
    mut body: Body,
    curved: Handle<HalfEdge>,
    made: Handle<HalfEdge>,
    turn: Winding,
    what: &str,
) {
    let faces = [face_of(&body, made), face_of(&body, twin(&body, made))];
    let opposite = match turn {
        Winding::CounterClockwise => Winding::Clockwise,
        Winding::Clockwise => Winding::CounterClockwise,
    };
    let turns = [
        (face_of(&body, curved), turn),
        (face_of(&body, twin(&body, curved)), opposite),
    ];
    for senses in [[true, true], [true, false], [false, true], [false, false]] {
        for (face, sense) in faces.into_iter().zip(senses) {
            body.set_face_sense(face, sense).unwrap();
        }
        let wrong = body.faces().iter().find_map(|(handle, face)| {
            let (_, turn) = turns.into_iter().find(|&(f, _)| f == handle).unwrap();
            let wanted = if face.same_sense() {
                Winding::CounterClockwise
            } else {
                Winding::Clockwise
            };
            (turn != wanted).then(|| face.outer_loop())
        });
        let expected = match wrong {
            Some(bound) => wrong_winding(bound),
            None => Ok(()),
        };
        assert_eq!(body.validate(tolerance()), expected, "{what} {senses:?}");
    }
}

#[test]
fn a_loop_of_an_arc_and_a_line_is_judged() {
    for winding in [Winding::CounterClockwise, Winding::Clockwise] {
        let half = ParameterRange::new(0.0, std::f64::consts::PI).unwrap();
        let (start, end) = (uv(2.0, 0.0), uv(-2.0, 0.0));
        let mut body = Body::new(IdSource::new());
        let lone = body.make_vertex_face_shell(point3(start), plane()).unwrap();
        let lone = Corner::LoneVertex(lone);
        let curved = body
            .make_edge_vertex(lone, point3(end), arc(winding, half))
            .unwrap();
        let (from, to) = (Corner::Before(twin(&body, curved)), Corner::Before(curved));
        let made = body
            .make_edge_face(from, to, segment(end, start), None)
            .unwrap();
        assert_half_disk_is_judged(body, curved, made, winding, &format!("{winding:?}"));
    }
}

// The closing edge runs against the loop that the other three run along. The
// corner between the first and last edges is the one that decides: without
// it, the other three turn the other way.
#[test]
fn a_loop_of_edges_in_both_directions_is_judged_right() {
    let corners = [uv(0.0, 0.0), uv(4.0, 1.0), uv(1.0, 1.0), uv(1.0, 4.0)];
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(point3(corners[0]), plane())
        .unwrap();
    let mut last = Corner::LoneVertex(lone);
    let mut sides = Vec::new();
    for pair in corners.windows(2) {
        let made = body
            .make_edge_vertex(last, point3(pair[1]), segment(pair[0], pair[1]))
            .unwrap();
        last = Corner::Before(twin(&body, made));
        sides.push(made);
    }
    let closing = segment(corners[0], corners[3]);
    let first = Corner::Before(sides[0]);
    let made = body.make_edge_face(first, last, closing, None).unwrap();
    let clockwise = face_of(&body, made);
    let anticlockwise = face_of(&body, twin(&body, made));
    assert_eq!(face_of(&body, sides[0]), anticlockwise);
    assert_eq!(
        body.validate(tolerance()),
        wrong_winding(outer_of(&body, clockwise))
    );
    body.set_face_sense(clockwise, false).unwrap();
    assert_eq!(body.validate(tolerance()), Ok(()));
}

/// Cuts a second triangular hole in the face of `h`, as [`holed`] cut the
/// first. Returns it and the face inside it.
fn second_hole(h: &mut Holed, ring: [Point2; 3]) -> (Handle<Loop>, Handle<Face>) {
    let body = &mut h.body;
    let corner = first_halfedge(body, outer_of(body, h.face));
    let bridge = segment(start_of(body, corner), ring[0]);
    let bridge = body
        .make_edge_vertex(Corner::Before(corner), point3(ring[0]), bridge)
        .unwrap();
    let at = Corner::Before(twin(body, bridge));
    let first = body
        .make_edge_vertex(at, point3(ring[1]), segment(ring[0], ring[1]))
        .unwrap();
    let at = Corner::Before(twin(body, first));
    let second = body
        .make_edge_vertex(at, point3(ring[2]), segment(ring[1], ring[2]))
        .unwrap();
    let (from, to) = (Corner::Before(twin(body, second)), Corner::Before(first));
    let closing = body
        .make_edge_face(from, to, segment(ring[2], ring[0]), None)
        .unwrap();
    let patch = face_of(body, closing);
    let hole = body.kill_edge_make_hole(bridge).unwrap();
    assert_eq!(
        body.faces().get(h.face).unwrap().inner_loops(),
        &[h.hole, hole]
    );
    (hole, patch)
}

// Every hole is judged as a hole, not only the first.
#[test]
fn a_second_hole_is_judged_like_the_first() {
    let shifted = |anticlockwise| triangle(anticlockwise).map(|p| uv(p.u + 1.5, p.v + 1.0));
    let mut h = holed(false, triangle(true));
    h.body.set_face_sense(h.far, false).unwrap();
    second_hole(&mut h, shifted(true));
    assert_eq!(h.body.validate(tolerance()), Ok(()));

    let mut h = holed(false, triangle(true));
    h.body.set_face_sense(h.far, false).unwrap();
    let (hole, patch) = second_hole(&mut h, shifted(false));
    h.body.set_face_sense(patch, false).unwrap();
    assert_eq!(h.body.validate(tolerance()), wrong_winding(hole));
}

/// A disk bounded by one edge whose p-curve is the full-turn ellipse
/// `centre 0 + cos(t) * start + sin(t) * quarter`. The 3D curve is an
/// ellipse in the plane `z = 0` for every row: `validate` compares neither
/// curves nor vertices with p-curves. Returns the body and the two faces,
/// the one whose loop runs along the edge first.
fn ellipse_disk(start: Vector2, quarter: Vector2) -> (Body, Handle<Face>, Handle<Face>) {
    let turn = ParameterRange::FULL_TURN;
    let pcurve = Arc::new(Ellipse2::new(uv(0.0, 0.0), start, quarter, turn, tolerance()).unwrap());
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    )
    .unwrap();
    let geometry = EdgeGeometry {
        curve: Arc::new(Ellipse::new(frame, 3.0, 2.0, turn, tolerance()).unwrap()),
        along: pcurve.clone(),
        against: pcurve,
    };
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(Point3::new(3.0, 0.0, 0.0), plane())
        .unwrap();
    let lone = Corner::LoneVertex(lone);
    let made = body.make_edge_face(lone, lone, geometry, None).unwrap();
    let (along, against) = (face_of(&body, made), face_of(&body, twin(&body, made)));
    (body, along, against)
}

/// The direction each row turns, by the sign of
/// `start.u * quarter.v - start.v * quarter.u`, worked out by hand.
fn ellipse_rows() -> Vec<(Vector2, Vector2, Winding)> {
    let (anti, clock) = (Winding::CounterClockwise, Winding::Clockwise);
    let v = Vector2::new;
    vec![
        (v(2.0, 0.0), v(0.0, 1.0), anti),
        (v(2.0, 0.0), v(0.0, -1.0), clock),
        // The cross product is 1e-10, which is not zero.
        (v(1.0, 1.0), v(1.0, 1.0 + 1e-10), anti),
        (v(1.0, 1.0 + 1e-10), v(1.0, 1.0), clock),
        // Nearly opposite, and the cross product is -1e-10.
        (v(1.0, 1.0), v(-1.0, -1.0 - 1e-10), clock),
        // The product of components underflows to zero.
        (v(1e-200, 0.0), v(0.0, 1e-200), anti),
        (v(0.0, 1e-200), v(1e-200, 0.0), clock),
        // Both products of components overflow, so their difference is NaN.
        (v(1e200, 1e200), v(1e200, 2e200), anti),
        (v(1e200, 2e200), v(1e200, 1e200), clock),
    ]
}

/// A face's loop runs along the edge or against it, so its winding is that of
/// the ellipse or the reverse. The one that comes out clockwise is the one
/// that must have sense `false`.
#[test]
fn an_ellipse_says_which_of_its_faces_is_reversed() {
    for (start, quarter, winding) in ellipse_rows() {
        let (mut body, along, against) = ellipse_disk(start, quarter);
        let clockwise = match winding {
            Winding::CounterClockwise => against,
            Winding::Clockwise => along,
        };
        assert_eq!(
            body.validate(tolerance()),
            wrong_winding(outer_of(&body, clockwise)),
            "{start:?} {quarter:?}"
        );
        body.set_face_sense(clockwise, false).unwrap();
        assert_eq!(body.validate(tolerance()), Ok(()), "{start:?} {quarter:?}");
    }
}

// An arc and a line together are judged, as for a circle.
#[test]
fn a_loop_of_half_an_ellipse_and_a_line_is_judged() {
    for sign in [1.0, -1.0] {
        let half = ParameterRange::new(0.0, std::f64::consts::PI).unwrap();
        let (start, end) = (uv(2.0, 0.0), uv(-2.0, 0.0));
        let frame = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vector3::new(0.0, 0.0, sign),
            Vector3::new(1.0, 0.0, 0.0),
            tolerance(),
        )
        .unwrap();
        let quarter = Vector2::new(0.0, 1.5 * sign);
        let pcurve = Arc::new(
            Ellipse2::new(
                uv(0.0, 0.0),
                Vector2::new(2.0, 0.0),
                quarter,
                half,
                tolerance(),
            )
            .unwrap(),
        );
        let arc = EdgeGeometry {
            curve: Arc::new(Ellipse::new(frame, 2.0, 1.5, half, tolerance()).unwrap()),
            along: pcurve.clone(),
            against: pcurve,
        };
        let mut body = Body::new(IdSource::new());
        let lone = body.make_vertex_face_shell(point3(start), plane()).unwrap();
        let lone = Corner::LoneVertex(lone);
        let curved = body.make_edge_vertex(lone, point3(end), arc).unwrap();
        let (from, to) = (Corner::Before(twin(&body, curved)), Corner::Before(curved));
        let made = body
            .make_edge_face(from, to, segment(end, start), None)
            .unwrap();
        let turn = if sign > 0.0 {
            Winding::CounterClockwise
        } else {
            Winding::Clockwise
        };
        assert_half_disk_is_judged(body, curved, made, turn, &format!("{sign}"));
    }
}

// What is saved is what was validated: the first disk, with its wrong face
// reversed, is the same body after saving and loading.
#[test]
fn a_disk_bounded_by_an_ellipse_survives_saving_and_loading() {
    let (start, quarter) = (Vector2::new(2.0, 0.0), Vector2::new(0.0, 1.0));
    let (mut body, _, against) = ellipse_disk(start, quarter);
    body.set_face_sense(against, false).unwrap();
    assert_eq!(body.validate(tolerance()), Ok(()));
    let saved = body.record().unwrap();
    let loaded = Body::from_record(&saved, IdSource::new(), tolerance()).unwrap();
    assert_eq!(loaded.validate(tolerance()), Ok(()));
    assert_eq!(loaded.record().unwrap(), saved);
}

// `from_record` builds the p-curves with the tolerance it is given. Vectors
// 1e-9 rad apart pass the default angular tolerance, 1e-11, and are parallel
// by 1e-6.
#[test]
fn loading_an_ellipse_disk_uses_the_callers_tolerance() {
    let (start, quarter) = (Vector2::new(1.0, 0.0), Vector2::new(1.0, 1e-9));
    let (body, _, _) = ellipse_disk(start, quarter);
    let saved = body.record().unwrap();
    assert!(Body::from_record(&saved, IdSource::new(), tolerance()).is_ok());
    let coarse = Tolerance::new(tolerance().linear(), 1e-6).unwrap();
    assert_eq!(
        Body::from_record(&saved, IdSource::new(), coarse).err(),
        Some(LoadError::Geometry(RecordError::Geometry(
            GeometryError::ParallelAxes
        )))
    );
}
