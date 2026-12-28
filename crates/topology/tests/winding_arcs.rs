//! S8a: `validate()` judges a loop of lines, arcs and ellipse arcs by its
//! signed area, with a bound on rounding, where it used to skip it.
//!
//! Each shape is built as a flat pillow in the plane `z = 0` from pieces
//! joined end to end, so the face that runs along the pieces winds as the
//! shape does (`ordered`) and the other face winds the opposite way.

use geometry::{
    Circle, Circle2, Ellipse, Ellipse2, Frame, Line, ParameterRange, Plane, Point2, Point3,
    Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, Entity, Face, Fault, HalfEdge, Handle, IdSource, ValidationError,
};
use std::f64::consts::{PI, TAU};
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
    let side = ParameterRange::new(-1e12, 1e12).unwrap();
    Arc::new(Plane::new(frame.unwrap(), side, side, tolerance()).unwrap())
}

fn uv(u: f64, v: f64) -> Point2 {
    Point2::new(u, v)
}

fn point3(p: Point2) -> Point3 {
    Point3::new(p.u, p.v, 0.0)
}

/// One piece of a loop, from where the last one ended to `to`.
#[derive(Clone, Copy)]
enum Piece {
    Line(Point2),
    /// An arc about `centre`, turning as `winding` says. A circle through `to`
    /// and the start; the sweep is the angle it takes to get there.
    Arc(Point2, Winding, Point2),
    /// Half an ellipse with the given semi-axes, from the start to `to`,
    /// which is the opposite end of its first axis.
    HalfEllipse(Point2, Vector2, Winding, Point2),
}

fn angle(from: Vector2, to: Vector2, winding: Winding) -> f64 {
    let turn = (from.u * to.v - from.v * to.u).atan2(from.u * to.u + from.v * to.v);
    let turn = match winding {
        Winding::CounterClockwise => turn,
        Winding::Clockwise => -turn,
    };
    if turn <= 0.0 { turn + TAU } else { turn }
}

fn edge(from: Point2, piece: Piece) -> (Point2, EdgeGeometry) {
    match piece {
        Piece::Line(to) => {
            let pcurve = Arc::new(
                geometry::Line2::new(
                    from,
                    Vector2::new(to.u - from.u, to.v - from.v),
                    ParameterRange::new(0.0, 1.0).unwrap(),
                )
                .unwrap(),
            );
            let curve = Line::between(point3(from), point3(to), tolerance()).unwrap();
            let geometry = EdgeGeometry {
                curve: Arc::new(curve),
                along: pcurve.clone(),
                against: pcurve,
            };
            (to, geometry)
        }
        Piece::Arc(centre, winding, to) => {
            let start = Vector2::new(from.u - centre.u, from.v - centre.v);
            let end = Vector2::new(to.u - centre.u, to.v - centre.v);
            let radius = start.u.hypot(start.v);
            let domain = ParameterRange::new(0.0, angle(start, end, winding)).unwrap();
            let up = if winding == Winding::CounterClockwise {
                1.0
            } else {
                -1.0
            };
            let frame = Frame::new(
                point3(centre),
                Vector3::new(0.0, 0.0, up),
                Vector3::new(start.u, start.v, 0.0),
                tolerance(),
            )
            .unwrap();
            let pcurve = Arc::new(Circle2::new(centre, start, winding, domain).unwrap());
            let geometry = EdgeGeometry {
                curve: Arc::new(Circle::new(frame, radius, domain, tolerance()).unwrap()),
                along: pcurve.clone(),
                against: pcurve,
            };
            (to, geometry)
        }
        Piece::HalfEllipse(centre, axes, winding, to) => {
            let up = if winding == Winding::CounterClockwise {
                1.0
            } else {
                -1.0
            };
            let start = Vector2::new(from.u - centre.u, from.v - centre.v);
            let direction = Vector2::new(start.u / axes.u, start.v / axes.u);
            let quarter = Vector2::new(-direction.v * axes.v * up, direction.u * axes.v * up);
            let domain = ParameterRange::new(0.0, PI).unwrap();
            let frame = Frame::new(
                point3(centre),
                Vector3::new(0.0, 0.0, up),
                Vector3::new(start.u, start.v, 0.0),
                tolerance(),
            )
            .unwrap();
            let pcurve =
                Arc::new(Ellipse2::new(centre, start, quarter, domain, tolerance()).unwrap());
            let curve = Ellipse::new(frame, axes.u, axes.v, domain, tolerance()).unwrap();
            let geometry = EdgeGeometry {
                curve: Arc::new(curve),
                along: pcurve.clone(),
                against: pcurve,
            };
            (to, geometry)
        }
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

/// The body of `pieces` from `first`, the last piece ending at `first`, and
/// the faces that run along it and against it.
fn pillow(first: Point2, pieces: &[Piece]) -> (Body, Handle<Face>, Handle<Face>) {
    let mut body = Body::new(IdSource::new());
    let lone = body.make_vertex_face_shell(point3(first), plane()).unwrap();
    let mut last = Corner::LoneVertex(lone);
    let mut at = first;
    let mut firsts = None;
    for (index, &piece) in pieces.iter().enumerate() {
        let (to, geometry) = edge(at, piece);
        if index + 1 == pieces.len() {
            let made = body
                .make_edge_face(last, firsts.unwrap(), geometry, None)
                .unwrap();
            let (ordered, other) = (face_of(&body, made), face_of(&body, twin(&body, made)));
            return (body, ordered, other);
        }
        let made = body.make_edge_vertex(last, point3(to), geometry).unwrap();
        firsts.get_or_insert(Corner::Before(made));
        last = Corner::Before(twin(&body, made));
        at = to;
    }
    unreachable!("a loop has pieces")
}

fn fault(fault: Fault, bound: Handle<rcad_topology::Loop>) -> Result<(), ValidationError> {
    Err(ValidationError {
        fault,
        entity: Entity::Loop(bound),
    })
}

/// The shape is judged: right with each face's sense matching its winding,
/// and `WrongLoopWinding` on the face that runs along the pieces when only
/// its sense is flipped. `ccw` says which way the pieces wind in (u, v).
fn assert_judged(first: Point2, pieces: &[Piece], ccw: bool, what: &str) {
    let (mut body, ordered, other) = pillow(first, pieces);
    body.set_face_sense(ordered, ccw).unwrap();
    body.set_face_sense(other, !ccw).unwrap();
    assert_eq!(body.validate(tolerance()), Ok(()), "{what}");
    body.set_face_sense(ordered, !ccw).unwrap();
    let bound = body.faces().get(ordered).unwrap().outer_loop();
    assert_eq!(
        body.validate(tolerance()),
        fault(Fault::WrongLoopWinding, bound),
        "{what}: wrong sense"
    );
}

use Winding::{Clockwise, CounterClockwise};

fn slot(reversed: bool) -> (Point2, Vec<Piece>) {
    let (a, b, c, d) = (uv(-2.0, -1.0), uv(2.0, -1.0), uv(2.0, 1.0), uv(-2.0, 1.0));
    let (right, left) = (uv(2.0, 0.0), uv(-2.0, 0.0));
    if reversed {
        let pieces = vec![
            Piece::Arc(left, Clockwise, d),
            Piece::Line(c),
            Piece::Arc(right, Clockwise, b),
            Piece::Line(a),
        ];
        (a, pieces)
    } else {
        let pieces = vec![
            Piece::Line(b),
            Piece::Arc(right, CounterClockwise, c),
            Piece::Line(d),
            Piece::Arc(left, CounterClockwise, a),
        ];
        (a, pieces)
    }
}

#[test]
fn a_slot_is_judged_either_way_round() {
    for reversed in [false, true] {
        let (first, pieces) = slot(reversed);
        assert_judged(first, &pieces, !reversed, &format!("slot {reversed}"));
    }
}

#[test]
fn a_half_disc_is_judged_either_way_round() {
    let (left, right) = (uv(-2.0, 0.0), uv(2.0, 0.0));
    let ccw = [
        Piece::Arc(uv(0.0, 0.0), CounterClockwise, left),
        Piece::Line(right),
    ];
    assert_judged(right, &ccw, true, "half disc");
    let cw = [
        Piece::Line(left),
        Piece::Arc(uv(0.0, 0.0), Clockwise, right),
    ];
    assert_judged(right, &cw, false, "half disc reversed");
}

// Replacing each arc by its chord leaves a polygon of two corners with no
// area, so only the arcs decide.
#[test]
fn a_disc_of_two_half_circles_is_judged_either_way_round() {
    let (left, right) = (uv(-2.0, 0.0), uv(2.0, 0.0));
    let centre = uv(0.0, 0.0);
    let ccw = [
        Piece::Arc(centre, CounterClockwise, left),
        Piece::Arc(centre, CounterClockwise, right),
    ];
    assert_judged(right, &ccw, true, "disc");
    let cw = [
        Piece::Arc(centre, Clockwise, left),
        Piece::Arc(centre, Clockwise, right),
    ];
    assert_judged(right, &cw, false, "disc reversed");
}

fn lens(reversed: bool) -> (Point2, Vec<Piece>) {
    let height = 3f64.sqrt();
    let (p, q) = (uv(-1.0, 0.0), uv(1.0, 0.0));
    let (below, above) = (uv(0.0, height), uv(0.0, -height));
    if reversed {
        let pieces = vec![
            Piece::Arc(above, Clockwise, q),
            Piece::Arc(below, Clockwise, p),
        ];
        (p, pieces)
    } else {
        let pieces = vec![
            Piece::Arc(below, CounterClockwise, q),
            Piece::Arc(above, CounterClockwise, p),
        ];
        (p, pieces)
    }
}

#[test]
fn a_lens_is_judged_either_way_round() {
    for reversed in [false, true] {
        let (first, pieces) = lens(reversed);
        assert_judged(first, &pieces, !reversed, &format!("lens {reversed}"));
    }
}

// The region inside a circle about the origin and outside one about (1, 0),
// both of radius 2, which meet at x = 0.5.
#[test]
fn a_crescent_is_judged_either_way_round() {
    let y = (4.0f64 - 0.25).sqrt();
    let (top, bottom) = (uv(0.5, y), uv(0.5, -y));
    let (outer, inner) = (uv(0.0, 0.0), uv(1.0, 0.0));
    let ccw = [
        Piece::Arc(outer, CounterClockwise, bottom),
        Piece::Arc(inner, Clockwise, top),
    ];
    assert_judged(top, &ccw, true, "crescent");
    let cw = [
        Piece::Arc(inner, CounterClockwise, bottom),
        Piece::Arc(outer, Clockwise, top),
    ];
    assert_judged(top, &cw, false, "crescent reversed");
}

#[test]
fn a_rounded_rectangle_is_judged_either_way_round() {
    // 4 by 2, corners of radius 0.5.
    let ccw = [
        Piece::Line(uv(3.5, 0.0)),
        Piece::Arc(uv(3.5, 0.5), CounterClockwise, uv(4.0, 0.5)),
        Piece::Line(uv(4.0, 1.5)),
        Piece::Arc(uv(3.5, 1.5), CounterClockwise, uv(3.5, 2.0)),
        Piece::Line(uv(0.5, 2.0)),
        Piece::Arc(uv(0.5, 1.5), CounterClockwise, uv(0.0, 1.5)),
        Piece::Line(uv(0.0, 0.5)),
        Piece::Arc(uv(0.5, 0.5), CounterClockwise, uv(0.5, 0.0)),
    ];
    assert_judged(uv(0.5, 0.0), &ccw, true, "rounded rectangle");
    let cw = [
        Piece::Arc(uv(0.5, 0.5), Clockwise, uv(0.0, 0.5)),
        Piece::Line(uv(0.0, 1.5)),
        Piece::Arc(uv(0.5, 1.5), Clockwise, uv(0.5, 2.0)),
        Piece::Line(uv(3.5, 2.0)),
        Piece::Arc(uv(3.5, 1.5), Clockwise, uv(4.0, 1.5)),
        Piece::Line(uv(4.0, 0.5)),
        Piece::Arc(uv(3.5, 0.5), Clockwise, uv(3.5, 0.0)),
        Piece::Line(uv(0.5, 0.0)),
    ];
    assert_judged(uv(0.5, 0.0), &cw, false, "rounded rectangle reversed");
}

#[test]
fn a_loop_far_from_the_origin_is_judged() {
    let shift = |p: Point2| uv(p.u + 1e6, p.v - 3e5);
    let (first, pieces) = slot(false);
    let moved: Vec<_> = pieces
        .iter()
        .map(|&piece| match piece {
            Piece::Line(to) => Piece::Line(shift(to)),
            Piece::Arc(c, w, to) => Piece::Arc(shift(c), w, shift(to)),
            piece => piece,
        })
        .collect();
    assert_judged(shift(first), &moved, true, "moved slot");
}

#[test]
fn a_half_ellipse_and_a_line_are_judged() {
    let (left, right) = (uv(-3.0, 0.0), uv(3.0, 0.0));
    let axes = Vector2::new(3.0, 1.0);
    let ccw = [
        Piece::HalfEllipse(uv(0.0, 0.0), axes, CounterClockwise, left),
        Piece::Line(right),
    ];
    assert_judged(right, &ccw, true, "half ellipse");
    let cw = [
        Piece::Line(left),
        Piece::HalfEllipse(uv(0.0, 0.0), axes, Clockwise, right),
    ];
    assert_judged(right, &cw, false, "half ellipse reversed");
}

// An arc out and the same arc back, with no line: the area cancels to zero,
// which is no larger than its bound.
#[test]
fn an_arc_out_and_back_is_too_thin() {
    let (centre, p, q) = (uv(0.0, 0.0), uv(2.0, 0.0), uv(0.0, 2.0));
    let pieces = [
        Piece::Arc(centre, CounterClockwise, q),
        Piece::Arc(centre, Clockwise, p),
    ];
    let (body, _, _) = pillow(p, &pieces);
    // Both faces are as thin; the first in the arena is reported.
    let bound = body.faces().iter().next().unwrap().1.outer_loop();
    assert_eq!(body.validate(tolerance()), fault(Fault::LoopTooThin, bound));
}

fn thin_lens(radius: f64) -> Body {
    // Two arcs of the given radius over the chord from (-1, 0) to (1, 0),
    // bulging apart: the area is about 4 / (3 radius).
    let h = (radius * radius - 1.0).sqrt();
    let (p, q) = (uv(-1.0, 0.0), uv(1.0, 0.0));
    let pieces = [
        Piece::Arc(uv(0.0, h), CounterClockwise, q),
        Piece::Arc(uv(0.0, -h), CounterClockwise, p),
    ];
    let (mut body, ordered, other) = pillow(p, &pieces);
    body.set_face_sense(ordered, true).unwrap();
    body.set_face_sense(other, false).unwrap();
    body
}

// As the lens thins, it is judged, then refused: it is never judged the wrong
// way, and the change from one to the other happens once.
#[test]
fn a_lens_thinner_than_its_bound_is_refused_not_misjudged() {
    let mut refused = false;
    let mut radius = 1e3;
    while radius <= 1e12 {
        let body = thin_lens(radius);
        let found = body.validate(tolerance());
        if found.is_ok() {
            assert!(!refused, "judged again at radius {radius:e}");
        } else {
            let first = body.faces().iter().next().unwrap().1.outer_loop();
            assert_eq!(found, fault(Fault::LoopTooThin, first), "radius {radius:e}");
            refused = true;
        }
        radius *= 10.0;
    }
    assert!(thin_lens(1e3).validate(tolerance()).is_ok());
    assert!(refused);
}
