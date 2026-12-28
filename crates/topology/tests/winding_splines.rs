//! S8b: `validate()` judges a loop with spline edges by its signed area, by
//! quadrature on each Bezier piece with a bound on rounding, where it used to
//! skip it. A spline edge is judged like a line or an arc: the same sign, the
//! same `Fault::LoopTooThin` for an area no larger than its bound.
//!
//! Shapes are flat pillows in the plane `z = 0`, as in `winding_arcs`. An arc
//! is written either as itself or as a rational spline of degree 2 from
//! `NurbsCurve::from_circle_on_plane`; polynomial pieces are graphs
//! `(t, p(t))` of B-splines, whose area has an exact formula.

use geometry::{
    Circle, Circle2, Curve2, Curve2Derivatives, Frame, GeometryError, Line, Line2, ParameterRange,
    Plane, Point2, Point3, Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2};
use rcad_topology::{
    Body, Corner, EdgeGeometry, Entity, Face, Fault, HalfEdge, Handle, IdSource, ValidationError,
};
use std::cell::Cell;
use std::f64::consts::TAU;
use std::sync::Arc;

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn frame() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    )
    .unwrap()
}

fn plane() -> Arc<dyn Surface + Send + Sync> {
    let side = ParameterRange::new(-1e12, 1e12).unwrap();
    Arc::new(Plane::new(frame(), side, side, tolerance()).unwrap())
}

fn uv(u: f64, v: f64) -> Point2 {
    Point2::new(u, v)
}

fn point3(p: Point2) -> Point3 {
    Point3::new(p.u, p.v, 0.0)
}

/// One piece of a loop, from where the last one ended to its end.
#[derive(Clone)]
enum Piece {
    Line(Point2),
    /// An arc about the centre, turning as the winding says, to the point.
    Arc(Point2, Winding, Point2),
    /// The same arc written as a rational spline.
    SplineArc(Point2, Winding, Point2),
    /// Any p-curve, ending at the point, with a placeholder 3D curve: only the
    /// p-curves are read by `validate`.
    Pcurve(Arc<dyn Curve2 + Send + Sync>, Point2),
    /// A spline from the start of the piece to its last control point.
    Spline {
        degree: usize,
        knots: Vec<f64>,
        points: Vec<Point2>,
        weights: Vec<f64>,
    },
}

fn angle(from: Vector2, to: Vector2, winding: Winding) -> f64 {
    let turn = (from.u * to.v - from.v * to.u).atan2(from.u * to.u + from.v * to.v);
    let turn = match winding {
        Winding::CounterClockwise => turn,
        Winding::Clockwise => -turn,
    };
    if turn <= 0.0 { turn + TAU } else { turn }
}

fn arc_circle(from: Point2, centre: Point2, winding: Winding, to: Point2) -> (Circle, Circle2) {
    let start = Vector2::new(from.u - centre.u, from.v - centre.v);
    let end = Vector2::new(to.u - centre.u, to.v - centre.v);
    let radius = start.u.hypot(start.v);
    let domain = ParameterRange::new(0.0, angle(start, end, winding)).unwrap();
    let up = if winding == Winding::CounterClockwise {
        1.0
    } else {
        -1.0
    };
    let axes = Frame::new(
        point3(centre),
        Vector3::new(0.0, 0.0, up),
        Vector3::new(start.u, start.v, 0.0),
        tolerance(),
    )
    .unwrap();
    (
        Circle::new(axes, radius, domain, tolerance()).unwrap(),
        Circle2::new(centre, start, winding, domain).unwrap(),
    )
}

fn edge(from: Point2, piece: &Piece) -> (Point2, EdgeGeometry) {
    match piece {
        &Piece::Line(to) => {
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
        &Piece::Arc(centre, winding, to) => {
            let (circle, pcurve) = arc_circle(from, centre, winding, to);
            let pcurve = Arc::new(pcurve);
            let geometry = EdgeGeometry {
                curve: Arc::new(circle),
                along: pcurve.clone(),
                against: pcurve,
            };
            (to, geometry)
        }
        &Piece::SplineArc(centre, winding, to) => {
            let (circle, _) = arc_circle(from, centre, winding, to);
            let (curve, pcurve) =
                NurbsCurve::from_circle_on_plane(&circle, &frame(), tolerance()).unwrap();
            let pcurve = Arc::new(pcurve);
            let geometry = EdgeGeometry {
                curve: Arc::new(curve),
                along: pcurve.clone(),
                against: pcurve,
            };
            (to, geometry)
        }
        Piece::Pcurve(pcurve, to) => {
            let curve = Line::between(
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                tolerance(),
            );
            let geometry = EdgeGeometry {
                curve: Arc::new(curve.unwrap()),
                along: pcurve.clone(),
                against: pcurve.clone(),
            };
            (*to, geometry)
        }
        Piece::Spline {
            degree,
            knots,
            points,
            weights,
        } => {
            let knots = KnotVector::new(*degree, knots.clone()).unwrap();
            let curve = NurbsCurve::new(
                knots.clone(),
                points.iter().map(|&p| point3(p)).collect(),
                weights.clone(),
            )
            .unwrap();
            let pcurve =
                Arc::new(NurbsCurve2::new(knots, points.clone(), weights.clone()).unwrap());
            let geometry = EdgeGeometry {
                curve: Arc::new(curve),
                along: pcurve.clone(),
                against: pcurve,
            };
            (*points.last().unwrap(), geometry)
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
    for (index, piece) in pieces.iter().enumerate() {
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

/// The body's faces judged: right with each face's sense matching its
/// winding, and `WrongLoopWinding` on the face that runs along the pieces
/// when only its sense is flipped. `ccw` says which way the pieces wind.
fn assert_body_judged(
    mut body: Body,
    ordered: Handle<Face>,
    other: Handle<Face>,
    ccw: bool,
    what: &str,
) {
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

fn assert_judged(first: Point2, pieces: &[Piece], ccw: bool, what: &str) {
    let (body, ordered, other) = pillow(first, pieces);
    assert_body_judged(body, ordered, other, ccw, what);
}

/// Whether the loop is judged: if so, right and not the wrong way round; if
/// not, `LoopTooThin` on the first face. Never anything else.
fn is_judged(first: Point2, pieces: &[Piece], ccw: bool, what: &str) -> bool {
    let (mut body, ordered, other) = pillow(first, pieces);
    body.set_face_sense(ordered, ccw).unwrap();
    body.set_face_sense(other, !ccw).unwrap();
    match body.validate(tolerance()) {
        Ok(()) => {
            body.set_face_sense(ordered, !ccw).unwrap();
            let bound = body.faces().get(ordered).unwrap().outer_loop();
            assert_eq!(
                body.validate(tolerance()),
                fault(Fault::WrongLoopWinding, bound),
                "{what}: judged, but not the right way round"
            );
            true
        }
        found => {
            let first = body.faces().iter().next().unwrap().1.outer_loop();
            assert_eq!(found, fault(Fault::LoopTooThin, first), "{what}");
            false
        }
    }
}

use Winding::{Clockwise, CounterClockwise};

type Arcs<'a> = &'a dyn Fn(Point2, Winding, Point2) -> Piece;

struct Shape {
    name: &'static str,
    first: Point2,
    ccw: bool,
    pieces: Vec<Piece>,
}

/// The oracle's five shapes, each both ways round, scaled by `s`, with their
/// arcs made by `arc`.
fn shapes(s: f64, arc: Arcs) -> Vec<Shape> {
    let p = |u: f64, v: f64| uv(u * s, v * s);
    let shape = |name, first, ccw, pieces| Shape {
        name,
        first,
        ccw,
        pieces,
    };
    let line = |u: f64, v: f64| Piece::Line(p(u, v));
    let o = p(0.0, 0.0);
    let (left, right) = (p(-2.0, 0.0), p(2.0, 0.0));
    let height = 3f64.sqrt();
    let y = (4.0f64 - 0.25).sqrt();
    let corner = |cu: f64, cv: f64, w: Winding, u: f64, v: f64| arc(p(cu, cv), w, p(u, v));
    vec![
        shape(
            "slot",
            p(-2.0, -1.0),
            true,
            vec![
                line(2.0, -1.0),
                arc(right, CounterClockwise, p(2.0, 1.0)),
                line(-2.0, 1.0),
                arc(left, CounterClockwise, p(-2.0, -1.0)),
            ],
        ),
        shape(
            "slot reversed",
            p(-2.0, -1.0),
            false,
            vec![
                arc(left, Clockwise, p(-2.0, 1.0)),
                line(2.0, 1.0),
                arc(right, Clockwise, p(2.0, -1.0)),
                line(-2.0, -1.0),
            ],
        ),
        shape(
            "half disc",
            right,
            true,
            vec![arc(o, CounterClockwise, left), Piece::Line(right)],
        ),
        shape(
            "half disc reversed",
            right,
            false,
            vec![Piece::Line(left), arc(o, Clockwise, right)],
        ),
        shape(
            "disc",
            right,
            true,
            vec![
                arc(o, CounterClockwise, left),
                arc(o, CounterClockwise, right),
            ],
        ),
        shape(
            "disc reversed",
            right,
            false,
            vec![arc(o, Clockwise, left), arc(o, Clockwise, right)],
        ),
        shape(
            "lens",
            p(-1.0, 0.0),
            true,
            vec![
                arc(p(0.0, height), CounterClockwise, p(1.0, 0.0)),
                arc(p(0.0, -height), CounterClockwise, p(-1.0, 0.0)),
            ],
        ),
        shape(
            "lens reversed",
            p(-1.0, 0.0),
            false,
            vec![
                arc(p(0.0, -height), Clockwise, p(1.0, 0.0)),
                arc(p(0.0, height), Clockwise, p(-1.0, 0.0)),
            ],
        ),
        shape(
            "crescent",
            p(0.5, y),
            true,
            vec![
                arc(o, CounterClockwise, p(0.5, -y)),
                arc(p(1.0, 0.0), Clockwise, p(0.5, y)),
            ],
        ),
        shape(
            "crescent reversed",
            p(0.5, y),
            false,
            vec![
                arc(p(1.0, 0.0), CounterClockwise, p(0.5, -y)),
                arc(o, Clockwise, p(0.5, y)),
            ],
        ),
        shape(
            "rounded rectangle",
            p(0.5, 0.0),
            true,
            vec![
                line(3.5, 0.0),
                corner(3.5, 0.5, CounterClockwise, 4.0, 0.5),
                line(4.0, 1.5),
                corner(3.5, 1.5, CounterClockwise, 3.5, 2.0),
                line(0.5, 2.0),
                corner(0.5, 1.5, CounterClockwise, 0.0, 1.5),
                line(0.0, 0.5),
                corner(0.5, 0.5, CounterClockwise, 0.5, 0.0),
            ],
        ),
        shape(
            "rounded rectangle reversed",
            p(0.5, 0.0),
            false,
            vec![
                corner(0.5, 0.5, Clockwise, 0.0, 0.5),
                line(0.0, 1.5),
                corner(0.5, 1.5, Clockwise, 0.5, 2.0),
                line(3.5, 2.0),
                corner(3.5, 1.5, Clockwise, 4.0, 1.5),
                line(4.0, 0.5),
                corner(3.5, 0.5, Clockwise, 3.5, 0.0),
                line(0.5, 0.0),
            ],
        ),
    ]
}

fn as_arcs(centre: Point2, winding: Winding, to: Point2) -> Piece {
    Piece::Arc(centre, winding, to)
}

fn as_splines(centre: Point2, winding: Winding, to: Point2) -> Piece {
    Piece::SplineArc(centre, winding, to)
}

// The oracle: each arc written as a rational spline gives the same sign as
// its arc form, for every shape and both ways round.
#[test]
fn each_shape_is_judged_with_its_arcs_as_rational_splines() {
    let (arcs, splines) = (shapes(1.0, &as_arcs), shapes(1.0, &as_splines));
    for (a, s) in arcs.iter().zip(&splines) {
        assert_eq!(a.ccw, s.ccw);
        assert_judged(a.first, &a.pieces, a.ccw, a.name);
        assert_judged(s.first, &s.pieces, s.ccw, &format!("{} as splines", s.name));
    }
}

// Arcs and splines in one loop: every other arc is a spline.
#[test]
fn a_loop_of_lines_arcs_and_splines_is_judged() {
    for offset in [0, 1] {
        let count = Cell::new(offset);
        let alternate = |c: Point2, w: Winding, to: Point2| {
            count.set(count.get() + 1);
            if count.get() % 2 == 0 {
                as_arcs(c, w, to)
            } else {
                as_splines(c, w, to)
            }
        };
        for shape in shapes(1.0, &alternate) {
            let what = format!("{} mixed {offset}", shape.name);
            assert_judged(shape.first, &shape.pieces, shape.ccw, &what);
        }
    }
}

// The bound follows the size of the loop: a shape of the same proportions is
// judged at every scale, never refused for being large or small.
#[test]
fn the_shapes_are_judged_from_a_centimetre_to_a_million_kilometres() {
    let mut scale = 1e-2;
    while scale <= 1e9 {
        for shape in shapes(scale, &as_splines) {
            let what = format!("{} at {scale:e}", shape.name);
            assert_judged(shape.first, &shape.pieces, shape.ccw, &what);
        }
        scale *= 10.0;
    }
}

fn thin_lens(radius: f64) -> (Point2, Vec<Piece>) {
    // Two arcs of the given radius over the chord from (-1, 0) to (1, 0),
    // bulging apart: the area is about 4 / (3 radius).
    let h = (radius * radius - 1.0).sqrt();
    let (p, q) = (uv(-1.0, 0.0), uv(1.0, 0.0));
    let pieces = vec![
        Piece::SplineArc(uv(0.0, h), CounterClockwise, q),
        Piece::SplineArc(uv(0.0, -h), CounterClockwise, p),
    ];
    (p, pieces)
}

/// The lens of `thin_lens` as one rational quadratic for each arc, its chord on the diagonal
/// from (0, 0) to (2, 2): the middle points are `1 / h` from (1, 1) in each coordinate, to
/// the two sides, and weigh `h / radius`. No sines, and the arithmetic and `sqrt` are the
/// same in every maths library. Rounding keeps each middle point on its own side of the
/// chord or puts it on the chord, so the loop never turns the other way. A circle turned
/// into a spline rounds its points by more than the lens is thick from radius 1e8 on, and
/// which way such a loop turns hangs on the last bits of its sines.
fn thin_lens_of_exact_points(radius: f64) -> (Point2, Vec<Piece>) {
    let h = (radius * radius - 1.0).sqrt();
    let (p, q) = (uv(0.0, 0.0), uv(2.0, 2.0));
    let arc = |from: Point2, d: f64, to: Point2| Piece::Spline {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        points: vec![from, uv(1.0 + d, 1.0 - d), to],
        weights: vec![1.0, h / radius, 1.0],
    };
    (p, vec![arc(p, 1.0 / h, q), arc(q, -1.0 / h, p)])
}

// As the lens thins, its spline form is judged, then refused: never judged the
// wrong way, and the change happens once. The exact area is `delta / 9`, so
// the sweep goes far below any rounding error before the loop is refused. Over the range S8a swept,
// and on to 1e20, since these points stay off the chord up to about 1e16.
#[test]
fn a_spline_lens_thinner_than_its_bound_is_refused_not_misjudged() {
    let mut refused = false;
    let mut radius = 1e3;
    while radius <= 1e20 {
        let (first, pieces) = thin_lens_of_exact_points(radius);
        let judged = is_judged(first, &pieces, true, &format!("radius {radius:e}"));
        assert!(!(refused && judged), "judged again at radius {radius:e}");
        refused |= !judged;
        radius *= 10.0;
    }
    let (first, pieces) = thin_lens_of_exact_points(1e3);
    assert!(is_judged(first, &pieces, true, "radius 1e3"));
    assert!(refused);
}

// A rational spline lens, thin enough that its two spans lie on the chord to
// within rounding, has no certified area.
#[test]
fn a_spline_lens_that_lies_on_its_chord_is_too_thin() {
    let (first, pieces) = thin_lens(1e12);
    assert!(!is_judged(first, &pieces, true, "radius 1e12"));
}

/// A closed ellipse of semi-axes 1 and `b` as four rational quarter spans, which
/// turns anticlockwise when `b` is positive.
fn ellipse(b: f64) -> (Point2, Vec<Piece>) {
    let w = 0.5f64.sqrt();
    let quarter = |p0: Point2, p1: Point2, p2: Point2| Piece::Spline {
        degree: 2,
        knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        points: vec![p0, p1, p2],
        weights: vec![1.0, w, 1.0],
    };
    let (e, n, west, south) = (uv(1.0, 0.0), uv(0.0, b), uv(-1.0, 0.0), uv(0.0, -b));
    let pieces = vec![
        quarter(e, uv(1.0, b), n),
        quarter(n, uv(-1.0, b), west),
        quarter(west, uv(-1.0, -b), south),
        quarter(south, uv(1.0, -b), e),
    ];
    (e, pieces)
}

#[test]
fn an_ellipse_of_rational_quarters_is_judged_either_way_round() {
    for b in [1.0, 0.5, 1e-2] {
        let (first, pieces) = ellipse(b);
        assert_judged(first, &pieces, true, &format!("ellipse {b}"));
        let (first, pieces) = ellipse(-b);
        assert_judged(first, &pieces, false, &format!("ellipse {}", -b));
    }
}

/// The greville abscissae of a clamped knot vector.
fn greville(degree: usize, knots: &[f64]) -> Vec<f64> {
    let count = knots.len() - degree - 1;
    (0..count)
        .map(|i| knots[i + 1..=i + degree].iter().sum::<f64>() / degree as f64)
        .collect()
}

/// The loop made of the graph of the polynomial spline `(t, p(t))` with the
/// given ordinates, and the straight line back from its end. The graph is
/// exactly `(t, p(t))`, as its control abscissae are the greville ones. Its
/// area is `-E`, where `E = integral of p - chord`; the loop turns
/// anticlockwise when `E < 0`. Returns the loop and `E`.
fn graph(degree: usize, knots: &[f64], ordinates: &[f64]) -> (Point2, Vec<Piece>, f64) {
    let points: Vec<Point2> = greville(degree, knots)
        .into_iter()
        .zip(ordinates)
        .map(|(x, &y)| uv(x, y))
        .collect();
    assert_eq!(points.len(), ordinates.len());
    let area: f64 = ordinates
        .iter()
        .enumerate()
        .map(|(i, b)| b * (knots[i + degree + 1] - knots[i]) / (degree + 1) as f64)
        .sum();
    let (start, end) = (knots[0], knots[knots.len() - 1]);
    let (first, last) = (ordinates[0], ordinates[ordinates.len() - 1]);
    let excess = area - (first + last) * (end - start) / 2.0;
    let from = points[0];
    let spline = Piece::Spline {
        degree,
        knots: knots.to_vec(),
        weights: vec![1.0; points.len()],
        points,
    };
    (from, vec![spline, Piece::Line(from)], excess)
}

fn assert_graph_judged(degree: usize, knots: &[f64], ordinates: &[f64], what: &str) {
    let (first, pieces, excess) = graph(degree, knots, ordinates);
    assert!(excess.abs() > 1e-3, "{what}: a test with no area");
    assert_judged(first, &pieces, excess < 0.0, what);
    let flipped: Vec<f64> = ordinates.iter().map(|b| -b).collect();
    let (first, pieces, excess) = graph(degree, knots, &flipped);
    assert_judged(first, &pieces, excess < 0.0, &format!("{what} flipped"));
}

#[test]
fn a_cubic_bezier_piece_and_a_line_is_judged() {
    assert_graph_judged(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[0.0, 2.0, -1.0, 0.0],
        "cubic",
    );
    assert_graph_judged(
        2,
        &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        &[0.0, 1.0, 0.0],
        "parabola",
    );
}

#[test]
fn a_spline_of_several_cubic_pieces_is_judged() {
    let knots = [0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let ordinates = [0.0, 3.0, -2.0, 1.0, 4.0, -3.0, 2.0, 0.0];
    assert_graph_judged(3, &knots, &ordinates, "several cubics");
}

// A spline of degree 9 that swings by 10 either side of its chord while its
// area is 0.1: it is judged only if every lobe is integrated on its own.
#[test]
fn a_high_degree_piece_with_large_lobes_and_a_small_area_is_judged() {
    let mut knots = vec![0.0; 10];
    knots.extend([1.0; 10]);
    let mut ordinates = [0.0, -10.0, 10.0, -10.0, 10.0, -10.0, 10.0, -10.0, 10.0, 0.0];
    ordinates[4] += 0.5;
    ordinates[5] += 0.5;
    assert_graph_judged(9, &knots, &ordinates, "degree 9");
}

#[test]
fn a_spline_far_from_the_origin_in_parameter_and_in_place_is_judged() {
    let knots = [
        1e3,
        1e3,
        1e3,
        1e3,
        1e3 + 0.5,
        1e3 + 1.0,
        1e3 + 1.0,
        1e3 + 1.0,
        1e3 + 1.0,
    ];
    let ordinates = [-4e5, 4e5 + 2.0, -3e5, 1e5, 2.0];
    assert_graph_judged(3, &knots, &ordinates, "far");
}

/// Ordinates of a degree-8 spline that swing by up to 7 and whose area is
/// exactly zero: the curve's second half is the first mirrored through the
/// middle of its chord. The control abscissae i/8 are exact in binary, so
/// the stored curve is as antisymmetric as this array.
const ANTISYMMETRIC: [f64; 9] = [0.0, -3.0, 5.0, -7.0, 0.0, 7.0, -5.0, 3.0, 0.0];

fn degree_eight_knots() -> Vec<f64> {
    let mut knots = vec![0.0; 9];
    knots.extend([1.0; 9]);
    knots
}

#[test]
fn a_spline_whose_lobes_cancel_exactly_is_too_thin() {
    let (first, pieces, _) = graph(8, &degree_eight_knots(), &ANTISYMMETRIC);
    assert_eq!(ANTISYMMETRIC.iter().sum::<f64>(), 0.0);
    assert!(!is_judged(first, &pieces, true, "cancelling"));
    assert!(!is_judged(first, &pieces, false, "cancelling"));
}

// A spline out and the same spline back, with no line: the area cancels to
// zero, which is no larger than its bound.
#[test]
fn a_spline_out_and_back_is_too_thin() {
    let (first, pieces, _) = graph(
        3,
        &[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        &[0.0, 2.0, -1.0, 0.0],
    );
    let Piece::Spline { points, .. } = &pieces[0] else {
        unreachable!()
    };
    let back = Piece::Spline {
        degree: 3,
        knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
        points: points.iter().rev().copied().collect(),
        weights: vec![1.0; 4],
    };
    let there = pieces[0].clone();
    assert!(!is_judged(first, &[there, back], true, "out and back"));
}

// Moving the middle ordinate by `delta` changes the area by `delta / 9`. The loop
// is judged while that is above the bound, then refused, never judged the
// wrong way, and the change happens once. The exact area is `delta / 9`, so
// the sweep goes far below any rounding error before the loop is refused.
#[test]
fn a_spline_with_a_shrinking_area_is_refused_not_misjudged() {
    let knots = degree_eight_knots();
    let mut refused = false;
    for exponent in 0..=40 {
        let delta = 10f64.powi(-exponent);
        let mut ordinates = ANTISYMMETRIC;
        ordinates[4] += delta;
        let (first, pieces, _) = graph(8, &knots, &ordinates);
        // The curve is above its chord: clockwise.
        let judged = is_judged(first, &pieces, false, &format!("delta 1e-{exponent}"));
        assert!(!(refused && judged), "judged again at delta 1e-{exponent}");
        refused |= !judged;
        if exponent == 0 {
            assert!(judged);
        }
    }
    assert!(refused);
}

fn closed_circle(radius: f64, winding: Winding) -> (Body, Handle<Face>, Handle<Face>) {
    let up = if winding == CounterClockwise {
        1.0
    } else {
        -1.0
    };
    let axes = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, up),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    )
    .unwrap();
    let circle = Circle::new(axes, radius, ParameterRange::FULL_TURN, tolerance()).unwrap();
    let (curve, pcurve) = NurbsCurve::from_circle_on_plane(&circle, &frame(), tolerance()).unwrap();
    let pcurve = Arc::new(pcurve);
    let geometry = EdgeGeometry {
        curve: Arc::new(curve),
        along: pcurve.clone(),
        against: pcurve,
    };
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(Point3::new(radius, 0.0, 0.0), plane())
        .unwrap();
    let corner = Corner::LoneVertex(lone);
    let made = body.make_edge_face(corner, corner, geometry, None).unwrap();
    let (ordered, other) = (face_of(&body, made), face_of(&body, twin(&body, made)));
    (body, ordered, other)
}

#[test]
fn a_closed_spline_circle_is_judged_either_way_round() {
    for (winding, ccw) in [(CounterClockwise, true), (Clockwise, false)] {
        let (body, ordered, other) = closed_circle(2.0, winding);
        assert_body_judged(body, ordered, other, ccw, &format!("circle {ccw}"));
    }
}

// ---------------------------------------------------------------------------
// Ported from the earlier S8 stack (origin/gpullela/loop-winding-topology-5,
// tests a0b58d9), reworked to judge by `validate` alone: `Body::loop_area` is
// not on dev. The p-curves are real; the 3D curve is a placeholder, as
// `validate` compares neither.
// ---------------------------------------------------------------------------

fn pcurve_piece(pcurve: impl Curve2 + Send + Sync + 'static, to: Point2) -> Piece {
    Piece::Pcurve(Arc::new(pcurve), to)
}

fn quadratic(points: [Point2; 3], weights: [f64; 3]) -> NurbsCurve2 {
    let knots = KnotVector::new(2, vec![0., 0., 0., 1., 1., 1.]).unwrap();
    NurbsCurve2::new(knots, points.to_vec(), weights.to_vec()).unwrap()
}

fn back(from: Point2, to: Point2) -> Piece {
    let velocity = Vector2::new(to.u - from.u, to.v - from.v);
    let line = Line2::new(from, velocity, ParameterRange::new(0.0, 1.0).unwrap()).unwrap();
    pcurve_piece(line, to)
}

/// The unit circle as `n` rational quadratic arcs, closed.
fn spline_circle(n: usize) -> NurbsCurve2 {
    let delta = TAU / n as f64;
    let w = (delta / 2.0).cos();
    let mut points = vec![uv(1.0, 0.0)];
    let mut weights = vec![1.0];
    for i in 0..n {
        let mid = (i as f64 + 0.5) * delta;
        points.push(uv(mid.cos() / w, mid.sin() / w));
        weights.push(w);
        points.push(if i + 1 == n {
            uv(1.0, 0.0)
        } else {
            let a = (i + 1) as f64 * delta;
            uv(a.cos(), a.sin())
        });
        weights.push(1.0);
    }
    let mut knots = vec![0.0; 3];
    for i in 1..n {
        knots.extend([i as f64; 2]);
    }
    knots.extend([n as f64; 3]);
    NurbsCurve2::new(KnotVector::new(2, knots).unwrap(), points, weights).unwrap()
}

fn one_edge(pcurve: NurbsCurve2, from: Point2) -> (Body, Handle<Face>, Handle<Face>) {
    let (_, geometry) = edge(from, &pcurve_piece(pcurve, from));
    let mut body = Body::new(IdSource::new());
    let lone = body.make_vertex_face_shell(point3(from), plane()).unwrap();
    let corner = Corner::LoneVertex(lone);
    let made = body.make_edge_face(corner, corner, geometry, None).unwrap();
    let (ordered, other) = (face_of(&body, made), face_of(&body, twin(&body, made)));
    (body, ordered, other)
}

// From `a_closed_one_edge_spline_loop_is_judged` (a0b58d9). Along the edge it
// winds anticlockwise.
#[test]
fn a_closed_one_edge_spline_loop_is_judged() {
    let cubic = {
        let knots = KnotVector::new(3, vec![0., 0., 0., 0., 1., 1., 1., 1.]).unwrap();
        let points = vec![uv(0., 0.), uv(4., 0.), uv(4., 4.), uv(0., 0.)];
        NurbsCurve2::new(knots, points, vec![1.0; 4]).unwrap()
    };
    for (name, pcurve, from) in [
        ("circle, 4 arcs", spline_circle(4), uv(1., 0.)),
        ("circle, 8 arcs", spline_circle(8), uv(1., 0.)),
        ("cubic", cubic, uv(0., 0.)),
    ] {
        let (body, ordered, other) = one_edge(pcurve, from);
        assert_body_judged(body, ordered, other, true, name);
    }
}

// From `a_closed_one_edge_spline_with_no_area_is_too_thin_not_degenerate`
// (a0b58d9): the verdict is `LoopTooThin`, never `DegenerateLoop`, which is
// for straight loops.
#[test]
fn a_closed_one_edge_spline_with_no_area_is_too_thin_not_degenerate() {
    let still = quadratic([uv(0.5, 0.5); 3], [1.0; 3]);
    let there_and_back = quadratic([uv(0., 0.), uv(2., 0.), uv(0., 0.)], [1.0; 3]);
    for (name, curve, from) in [
        ("still", still, uv(0.5, 0.5)),
        ("there and back", there_and_back, uv(0., 0.)),
    ] {
        let (body, _, _) = one_edge(curve, from);
        let first = body.faces().iter().next().unwrap().1.outer_loop();
        assert_eq!(
            body.validate(tolerance()),
            fault(Fault::LoopTooThin, first),
            "{name}"
        );
    }
}

// From `a_spline_whose_chord_area_fails_is_too_thin_and_nothing_else`
// (a0b58d9): an area too large for an `f64` is a refusal, whatever the senses.
#[test]
fn a_spline_whose_area_overflows_is_too_thin_and_nothing_else() {
    for big in [1e200, 1e300] {
        for weights in [[1.0, 1.0, 1.0], [1.0, 3.0, 1.0]] {
            let (a, b) = (uv(0., 0.), uv(2.0 * big, 0.));
            let arch = quadratic([a, uv(big, 2.0 * big), b], weights);
            let pieces = [pcurve_piece(arch, b), back(b, a)];
            for flipped in [false, true] {
                let (mut body, ordered, other) = pillow(a, &pieces);
                body.set_face_sense(ordered, flipped).unwrap();
                body.set_face_sense(other, flipped).unwrap();
                let first = body.faces().iter().next().unwrap().1.outer_loop();
                assert_eq!(
                    body.validate(tolerance()),
                    fault(Fault::LoopTooThin, first),
                    "{big:e} {weights:?} {flipped}"
                );
            }
        }
    }
}

// From `a_far_weight_refuses_the_loop_and_never_misjudges_it` (a0b58d9): a
// weight ratio far past what the quadrature can bound is refused, or judged
// the right way round, never another fault. The arch is clockwise.
#[test]
fn a_far_weight_is_refused_or_judged_never_misjudged() {
    for k in [-1000, -500, -40, 40, 500, 1000] {
        let arch = quadratic(
            [uv(-1., 0.), uv(0., 1.), uv(1., 0.)],
            [1.0, 2.0f64.powi(k), 1.0],
        );
        let pieces = [
            pcurve_piece(arch, uv(1., 0.)),
            back(uv(1., 0.), uv(-1., 0.)),
        ];
        let (mut body, ordered, other) = pillow(uv(-1., 0.), &pieces);
        body.set_face_sense(ordered, false).unwrap();
        body.set_face_sense(other, true).unwrap();
        let found = body.validate(tolerance());
        let first = body.faces().iter().next().unwrap().1.outer_loop();
        assert!(
            found == Ok(()) || found == fault(Fault::LoopTooThin, first),
            "w = 2^{k}: {found:?}"
        );
    }
}

// From `a_cubic_cap_is_judged` (34f91fd tests): oracle area -5.4, clockwise.
#[test]
fn a_cubic_cap_is_judged() {
    let knots = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    let points = vec![uv(0., 0.), uv(0., 3.), uv(3., 3.), uv(3., 0.)];
    let hump = Piece::Spline {
        degree: 3,
        knots,
        points,
        weights: vec![1.0; 4],
    };
    let pieces = [hump, Piece::Line(uv(0., 0.))];
    assert_judged(uv(0., 0.), &pieces, false, "hump");
}

// From `a_loop_of_two_polynomial_arches`: area 8/3, anticlockwise.
#[test]
fn a_loop_of_two_polynomial_arches_is_judged() {
    let arch = |points: Vec<Point2>| Piece::Spline {
        degree: 2,
        knots: vec![0., 0., 0., 1., 1., 1.],
        points,
        weights: vec![1.0; 3],
    };
    let pieces = [
        arch(vec![uv(1., 0.), uv(0., 2.), uv(-1., 0.)]),
        arch(vec![uv(-1., 0.), uv(0., -2.), uv(1., 0.)]),
    ];
    assert_judged(uv(1., 0.), &pieces, true, "two arches");
}

// From `a_loop_with_a_spline_pcurve_is_judged_not_skipped`: the slot with its
// left half circle as a degree-1 spline through its ends, which is the
// diameter. Area 8 + pi / 2, anticlockwise.
#[test]
fn a_loop_with_a_degree_one_spline_is_judged_not_skipped() {
    let diameter = Piece::Spline {
        degree: 1,
        knots: vec![0., 0., 1., 1.],
        points: vec![uv(0., 1.), uv(0., -1.)],
        weights: vec![1.0; 2],
    };
    let pieces = [
        Piece::Line(uv(4., -1.)),
        Piece::Arc(uv(4., 0.), CounterClockwise, uv(4., 1.)),
        Piece::Line(uv(0., 1.)),
        diameter,
    ];
    assert_judged(uv(0., -1.), &pieces, true, "slot with a diameter");
}

/// A p-curve that `records` cannot describe: a straight segment underneath.
struct Unrecorded {
    a: Point2,
    b: Point2,
}

impl Curve2 for Unrecorded {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 1.0).unwrap()
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.domain().check(t)?;
        Ok(uv(
            self.a.u + (self.b.u - self.a.u) * t,
            self.a.v + (self.b.v - self.a.v) * t,
        ))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        let point = self.evaluate(t)?;
        let velocity = Vector2::new(self.b.u - self.a.u, self.b.v - self.a.v);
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

// From `an_unrecorded_pcurve_still_skips_a_loop_with_a_spline`: a p-curve
// with no record still skips the loop, spline or not, so a loop that would be
// judged wrong passes.
#[test]
fn an_unrecorded_pcurve_still_skips_a_loop_with_a_spline() {
    let (a, b) = (uv(-1., 0.), uv(1., 0.));
    let arch = quadratic([a, uv(0., 1.), b], [1.0; 3]);
    let pieces = [
        pcurve_piece(arch, b),
        pcurve_piece(Unrecorded { a: b, b: a }, a),
    ];
    let (mut body, ordered, other) = pillow(a, &pieces);
    body.set_face_sense(ordered, true).unwrap();
    body.set_face_sense(other, true).unwrap();
    assert_eq!(body.validate(tolerance()), Ok(()));
}

// From `scaling_keeps_the_area_and_the_winding` and
// `overflow_and_underflow_never_give_the_wrong_winding`: a power of two
// scales every coordinate exactly; across 2^0..2^300 the shapes are judged,
// and at 2^500 they are judged or refused, never the wrong way.
#[test]
fn scaling_by_powers_of_two_keeps_the_winding() {
    for k in (0..=300).step_by(100) {
        for shape in shapes(2.0f64.powi(k), &as_splines) {
            assert_judged(
                shape.first,
                &shape.pieces,
                shape.ccw,
                &format!("{} 2^{k}", shape.name),
            );
        }
    }
}

#[test]
fn extreme_scales_are_judged_or_refused_never_misjudged() {
    for k in [500] {
        for shape in shapes(2.0f64.powi(k), &as_splines) {
            let what = format!("{} 2^{k}", shape.name);
            let (mut body, ordered, other) = pillow(shape.first, &shape.pieces);
            body.set_face_sense(ordered, shape.ccw).unwrap();
            body.set_face_sense(other, !shape.ccw).unwrap();
            let found = body.validate(tolerance());
            let first = body.faces().iter().next().unwrap().1.outer_loop();
            assert!(
                found == Ok(()) || found == fault(Fault::LoopTooThin, first),
                "{what}: {found:?}"
            );
        }
    }
}
