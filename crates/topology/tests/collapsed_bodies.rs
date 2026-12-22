//! Bodies with collapsed sides, built by hand for the checks of P4-19. Every
//! collapsed side has its marker; a test takes one off or changes it.
//!
//! The p-curves are exact at the corners, so the marked bodies pass
//! `validate_geometry`: the cone's ruling is 5 long for a radius of 3 and a
//! height of 4, and `5.0 * 0.8 == 4.0` in `f64`.

use geometry::{
    Circle, Circle2, Cone, Curve, Curve2, Cylinder, Frame, Line, Line2, ParameterRange, Plane,
    Point2, Point3, Sphere, Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsSurface};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;
use test_bodies::world;
use topology::{
    Body, BodyKind, CollapsedSideMarker, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge,
    Handle, IdSource,
};

pub type Pcurve = Arc<dyn Curve2 + Send + Sync>;
pub type H = Handle<HalfEdge>;

const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);
const Y: Vector3 = Vector3::new(0.0, 1.0, 0.0);
const Z: Vector3 = Vector3::new(0.0, 0.0, 1.0);
const MINUS_X: Vector3 = Vector3::new(-1.0, 0.0, 0.0);
const MINUS_Y: Vector3 = Vector3::new(0.0, -1.0, 0.0);
const MINUS_Z: Vector3 = Vector3::new(0.0, 0.0, -1.0);
const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
const TURN: ParameterRange = ParameterRange::FULL_TURN;

pub fn tol() -> Tolerance {
    Tolerance::default()
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

/// `origin + t * velocity` over `domain`.
pub fn line2(origin: [f64; 2], velocity: [f64; 2], domain: ParameterRange) -> Pcurve {
    let velocity = Vector2::new(velocity[0], velocity[1]);
    Arc::new(Line2::new(Point2::new(origin[0], origin[1]), velocity, domain).unwrap())
}

/// The straight path from `a`, exactly, to `b`, over `[0, 1]`.
pub fn path(a: [f64; 2], b: [f64; 2]) -> Pcurve {
    line2(a, [b[0] - a[0], b[1] - a[1]], range(0.0, 1.0))
}

fn arc2(start: [f64; 2], winding: Winding, domain: ParameterRange) -> Pcurve {
    let start = Vector2::new(start[0], start[1]);
    Arc::new(Circle2::new(Point2::new(0.0, 0.0), start, winding, domain).unwrap())
}

fn frame(origin: Point3, normal: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, normal, x, tol()).unwrap()
}

fn circle(frame: Frame, radius: f64, domain: ParameterRange) -> Arc<dyn Curve + Send + Sync> {
    Arc::new(Circle::new(frame, radius, domain, tol()).unwrap())
}

fn plane(frame: Frame, reach: f64) -> Arc<dyn Surface + Send + Sync> {
    let side = range(-reach, reach);
    Arc::new(Plane::new(frame, side, side, tol()).unwrap())
}

pub fn twin(body: &Body, h: H) -> H {
    body.halfedges().get(h).unwrap().twin()
}

pub fn next(body: &Body, h: H) -> H {
    body.halfedges().get(h).unwrap().next()
}

pub fn prev(body: &Body, h: H) -> H {
    body.halfedges().get(h).unwrap().prev()
}

pub fn face(body: &Body, h: H) -> Handle<Face> {
    let bound = body.halfedges().get(h).unwrap().parent_loop().unwrap();
    body.loops().get(bound).unwrap().face()
}

/// The halfedges with a marker, in storage order.
pub fn marked(body: &Body) -> Vec<H> {
    let halfedges = body.halfedges().iter();
    halfedges
        .filter(|(_, halfedge)| halfedge.collapsed_side().is_some())
        .map(|(h, _)| h)
        .collect()
}

pub fn mark(body: &mut Body, h: H, pcurve: Pcurve, reversed: bool) {
    body.set_collapsed_side(h, CollapsedSideMarker::new(pcurve, reversed))
        .unwrap();
}

/// Flips the `reversed` flag of the marker on `h`, and nothing else: its path
/// is a new curve with the same values.
pub fn flip(body: &mut Body, h: H) {
    let marker = body.remove_collapsed_side(h).unwrap().unwrap();
    let line = marker.pcurve().as_any().downcast_ref::<Line2>().unwrap();
    let (origin, velocity) = (line.origin(), line.velocity());
    let pcurve = line2(
        [origin.u, origin.v],
        [velocity.u, velocity.v],
        line.domain(),
    );
    mark(body, h, pcurve, !marker.is_reversed());
}

pub fn flip_all(body: &mut Body) {
    for h in marked(body) {
        flip(body, h);
    }
}

pub fn unmark_all(body: &mut Body) {
    for h in marked(body) {
        body.remove_collapsed_side(h).unwrap();
    }
}

/// Starts a body about the z axis with one ruling, from `foot` at `v = 0` to
/// `(3, 0, 4) * scale`, as a seam. Returns the halfedge up it.
fn ruled(surface: Arc<dyn Surface + Send + Sync>, foot: Point3, scale: f64) -> (Body, H) {
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(foot, surface).unwrap();
    let rim = Point3::new(3.0 * scale, 0.0, 4.0 * scale);
    let ruling = Line::between(foot, rim, tol()).unwrap();
    let up_at = |u| {
        let speed = 4.0 * scale / ruling.domain().end();
        line2([u, 0.0], [0.0, speed], ruling.domain())
    };
    let seam = EdgeGeometry {
        along: up_at(TAU),
        against: up_at(0.0),
        curve: Arc::new(ruling),
    };
    let up = body
        .make_edge_vertex(Corner::LoneVertex(outer), rim, seam)
        .unwrap();
    (body, up)
}

fn cone_surface(scale: f64) -> Arc<dyn Surface + Send + Sync> {
    let height = range(0.0, 4.0 * scale);
    Arc::new(Cone::new(world(), 0.0, 0.75f64.atan(), TURN, height, tol()).unwrap())
}

fn lid(scale: f64) -> (Frame, Arc<dyn Surface + Send + Sync>) {
    let top = frame(Point3::new(0.0, 0.0, 4.0 * scale), Z, X);
    (top, plane(top, 4.0 * scale))
}

/// Closes a body started by `ruled` with a rim of one closed edge and a lid.
fn close(body: &mut Body, up: H, scale: f64) {
    let (top, surface) = lid(scale);
    let rim = EdgeGeometry {
        curve: circle(top, 3.0 * scale, TURN),
        along: arc2([3.0 * scale, 0.0], Winding::CounterClockwise, TURN),
        against: line2([0.0, 4.0 * scale], [1.0, 0.0], TURN),
    };
    let corner = Corner::Before(twin(body, up));
    let pcurves = Vec::new();
    body.make_edge_face(corner, corner, rim, Some(FaceGeometry { surface, pcurves }))
        .unwrap();
}

/// A cone with its apex at the origin and a lid of radius 3 at `z = 4`, all
/// times `scale`. The loop on the cone goes from `(0, 0)` to `(2 pi, 0)` along
/// the marker, up, back along the rim and down.
pub fn cone_scaled(scale: f64) -> Body {
    let (mut body, up) = ruled(cone_surface(scale), ORIGIN, scale);
    close(&mut body, up, scale);
    mark(&mut body, up, line2([0.0, 0.0], [1.0, 0.0], TURN), false);
    body
}

pub fn cone() -> Body {
    cone_scaled(1.0)
}

/// A cylinder of radius 3 with no edge at its foot: a marker stands where the
/// circle of length `6 pi` should be, though that is a real side.
pub fn cylinder_without_a_rim() -> Body {
    let height = range(0.0, 4.0);
    let side = Cylinder::new(world(), 3.0, TURN, height, tol()).unwrap();
    let (mut body, up) = ruled(Arc::new(side), Point3::new(3.0, 0.0, 0.0), 1.0);
    close(&mut body, up, 1.0);
    mark(&mut body, up, line2([0.0, 0.0], [1.0, 0.0], TURN), false);
    body
}

/// The rim from `(3, 0, 4)` to `(-3, 0, 4)` the way `u` falls, from `2 pi` to
/// `pi` on the cone, where it runs along.
fn falling_arc() -> EdgeGeometry {
    let half = range(0.0, PI);
    let under = frame(Point3::new(0.0, 0.0, 4.0), MINUS_Z, X);
    EdgeGeometry {
        curve: circle(under, 3.0, half),
        along: line2([TAU, 4.0], [-1.0, 0.0], half),
        against: arc2([3.0, 0.0], Winding::Clockwise, half),
    }
}

/// The rest of the rim, between the same two points the way `u` rises, from 0
/// to `pi`. It runs along on the lid.
fn rising_arc() -> EdgeGeometry {
    let half = range(0.0, PI);
    EdgeGeometry {
        curve: circle(lid(1.0).0, 3.0, half),
        along: arc2([3.0, 0.0], Winding::CounterClockwise, half),
        against: line2([0.0, 4.0], [1.0, 0.0], half),
    }
}

/// The lid, with the falling arc's p-curve on it.
fn lid_of_two_arcs() -> Option<FaceGeometry> {
    Some(FaceGeometry {
        surface: lid(1.0).1,
        pcurves: vec![falling_arc().against],
    })
}

const FAR_RIM: Point3 = Point3::new(-3.0, 0.0, 4.0);

/// `cone()` with its rim in two half turns.
fn cone_with_two_arcs() -> Body {
    let (mut body, up) = ruled(cone_surface(1.0), ORIGIN, 1.0);
    let down = Corner::Before(twin(&body, up));
    let falling = body.make_edge_vertex(down, FAR_RIM, falling_arc()).unwrap();
    let back = Corner::Before(twin(&body, falling));
    body.make_edge_face(down, back, rising_arc(), lid_of_two_arcs())
        .unwrap();
    mark(&mut body, up, line2([0.0, 0.0], [1.0, 0.0], TURN), false);
    body
}

/// `cone()` with its side in two faces, `u` from 0 to `pi` and from `pi` to
/// `2 pi`, that meet along two rulings and share the apex.
fn cone_in_two_halves() -> Body {
    let (mut body, up) = ruled(cone_surface(1.0), ORIGIN, 1.0);
    let ruling = Line::between(ORIGIN, FAR_RIM, tol()).unwrap();
    let far = line2([PI, 0.0], [0.0, 0.8], ruling.domain());
    let geometry = EdgeGeometry {
        curve: Arc::new(ruling),
        along: far.clone(),
        against: far,
    };
    let far_up = body
        .make_edge_vertex(Corner::Before(up), FAR_RIM, geometry)
        .unwrap();
    let (near_rim, far_rim) = (twin(&body, up), twin(&body, far_up));
    let falling = body
        .make_edge_face(
            Corner::Before(near_rim),
            Corner::Before(far_rim),
            falling_arc(),
            None,
        )
        .unwrap();
    let back = Corner::Before(twin(&body, falling));
    body.make_edge_face(
        Corner::Before(near_rim),
        back,
        rising_arc(),
        lid_of_two_arcs(),
    )
    .unwrap();
    let half = range(0.0, PI);
    mark(
        &mut body,
        far_up,
        line2([0.0, 0.0], [1.0, 0.0], half),
        false,
    );
    mark(&mut body, up, line2([PI, 0.0], [1.0, 0.0], half), false);
    body
}

const SOUTH: f64 = -FRAC_PI_2;
const NORTH: f64 = FRAC_PI_2;
const SOUTH_POLE: Point3 = Point3::new(0.0, 0.0, -1.0);
const NORTH_POLE: Point3 = Point3::new(0.0, 0.0, 1.0);

fn unit_sphere(from_latitude: f64) -> Arc<dyn Surface + Send + Sync> {
    let latitude = range(from_latitude, NORTH);
    Arc::new(Sphere::new(world(), 1.0, TURN, latitude, tol()).unwrap())
}

/// The meridian from latitude `from` to the north pole: at `u = 0` through
/// `+x`, or at `u = pi` through `-x`.
fn meridian(far: bool, from: f64) -> Arc<dyn Curve + Send + Sync> {
    let frame = if far {
        frame(ORIGIN, Y, MINUS_X)
    } else {
        frame(ORIGIN, MINUS_Y, X)
    };
    circle(frame, 1.0, range(from, NORTH))
}

fn up_sphere(u: f64, from: f64) -> Pcurve {
    line2([u, 0.0], [0.0, 1.0], range(from, NORTH))
}

/// The marker path at a pole, from `u = 0` to the end of `turn`.
fn at_pole(v: f64, turn: ParameterRange) -> Pcurve {
    line2([0.0, v], [1.0, 0.0], turn)
}

/// A whole unit sphere: one face, and a seam from the south pole to the north.
/// The marker at the north pole runs against its p-curve.
pub fn sphere() -> Body {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(SOUTH_POLE, unit_sphere(SOUTH))
        .unwrap();
    let seam = EdgeGeometry {
        curve: meridian(false, SOUTH),
        along: up_sphere(TAU, SOUTH),
        against: up_sphere(0.0, SOUTH),
    };
    let up = body
        .make_edge_vertex(Corner::LoneVertex(outer), NORTH_POLE, seam)
        .unwrap();
    let down = twin(&body, up);
    mark(&mut body, up, at_pole(SOUTH, TURN), false);
    mark(&mut body, down, at_pole(NORTH, TURN), true);
    body
}

/// The half of the unit ball with `y >= 0`, cut flat through both poles.
pub fn half_ball() -> Body {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(SOUTH_POLE, unit_sphere(SOUTH))
        .unwrap();
    let on_flat = |x, winding| arc2([x, 0.0], winding, range(SOUTH, NORTH));
    let far = EdgeGeometry {
        curve: meridian(true, SOUTH),
        along: up_sphere(PI, SOUTH),
        against: on_flat(-1.0, Winding::Clockwise),
    };
    let up = body
        .make_edge_vertex(Corner::LoneVertex(outer), NORTH_POLE, far)
        .unwrap();
    let near = EdgeGeometry {
        curve: meridian(false, SOUTH),
        along: on_flat(1.0, Winding::CounterClockwise),
        against: up_sphere(0.0, SOUTH),
    };
    let flat = FaceGeometry {
        surface: plane(frame(ORIGIN, MINUS_Y, X), 2.0),
        pcurves: vec![on_flat(-1.0, Winding::Clockwise)],
    };
    let (from, to) = (Corner::Before(up), Corner::Before(twin(&body, up)));
    let made = body.make_edge_face(from, to, near, Some(flat)).unwrap();
    let down = twin(&body, made);
    let half = range(0.0, PI);
    mark(&mut body, up, at_pole(SOUTH, half), false);
    mark(&mut body, down, at_pole(NORTH, half), true);
    body
}

/// The upper half of the unit ball, on a flat base at the equator. It has one
/// pole.
fn dome() -> Body {
    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(Point3::new(1.0, 0.0, 0.0), unit_sphere(0.0))
        .unwrap();
    let seam = EdgeGeometry {
        curve: meridian(false, 0.0),
        along: up_sphere(TAU, 0.0),
        against: up_sphere(0.0, 0.0),
    };
    let up = body
        .make_edge_vertex(Corner::LoneVertex(outer), NORTH_POLE, seam)
        .unwrap();
    let under = frame(ORIGIN, MINUS_Z, X);
    let equator = EdgeGeometry {
        curve: circle(under, 1.0, TURN),
        along: arc2([1.0, 0.0], Winding::CounterClockwise, TURN),
        against: line2([TAU, 0.0], [-1.0, 0.0], TURN),
    };
    let base = FaceGeometry {
        surface: plane(under, 2.0),
        pcurves: Vec::new(),
    };
    let corner = Corner::Before(up);
    body.make_edge_face(corner, corner, equator, Some(base))
        .unwrap();
    let down = twin(&body, up);
    mark(&mut body, down, at_pole(NORTH, TURN), true);
    body
}

/// Every marked body that is right, by name.
pub fn sound_bodies() -> [(&'static str, Body); 6] {
    [
        ("cone", cone()),
        ("cone, rim in two arcs", cone_with_two_arcs()),
        ("cone in two halves", cone_in_two_halves()),
        ("sphere", sphere()),
        ("half ball", half_ball()),
        ("dome", dome()),
    ]
}

fn bezier(degree: usize) -> KnotVector {
    let knots = [0.0, 1.0].map(|end| vec![end; degree + 1]).concat();
    KnotVector::new(degree, knots).unwrap()
}

fn flat(x: f64, y: f64) -> Point3 {
    Point3::new(x, y, 0.0)
}

/// `S(u, v) = (u v, v, 0)` over the unit square, which collapses at `v = 0`.
/// `S_u` is `(v, 0, 0)`, so a step of `du` at `v` is `v du` long.
fn fan_surface() -> Arc<dyn Surface + Send + Sync> {
    let net = vec![ORIGIN, flat(0.0, 1.0), ORIGIN, flat(1.0, 1.0)];
    Arc::new(NurbsSurface::new(bezier(1), bezier(1), net, vec![1.0; 4]).unwrap())
}

/// A flat triangle with an apex at the origin, not marked: a sheet of one face
/// on `fan_surface`. Its sides are at `u = 0`, down from `(0, 1)` to
/// `(0, foot)`, and at `u = width`, up from `(width, 0)`. Moving either by `du`
/// moves its far end by exactly `du`. Returns the halfedge up from the apex.
pub fn fan(width: f64, foot: f64) -> (Body, H) {
    let side = |a: [f64; 2], b: [f64; 2]| {
        let ends = [a, b].map(|[u, v]| flat(u * v, v)).to_vec();
        EdgeGeometry {
            curve: Arc::new(NurbsCurve::new(bezier(1), ends, vec![1.0; 2]).unwrap()),
            along: path(a, b),
            against: path(a, b),
        }
    };
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(ORIGIN, fan_surface()).unwrap();
    let up = body
        .make_edge_vertex(
            Corner::LoneVertex(outer),
            flat(width, 1.0),
            side([width, 0.0], [width, 1.0]),
        )
        .unwrap();
    let corner = Corner::Before(twin(&body, up));
    let top = body
        .make_edge_vertex(corner, flat(0.0, 1.0), side([width, 1.0], [0.0, 1.0]))
        .unwrap();
    let corner = Corner::Before(twin(&body, top));
    body.make_edge_face(
        corner,
        Corner::Before(up),
        side([0.0, 1.0], [0.0, foot]),
        None,
    )
    .unwrap();
    let behind = face(&body, twin(&body, up));
    body.remove_face(behind).unwrap();
    body.set_kind(BodyKind::Sheet);
    (body, up)
}

/// A sheet of one face on `fan_surface` with one closed edge, from the apex and
/// back, marked. Its p-curve is the arch from `(1, 0)` to `(0, 0)` through
/// `(1 / 2, 1 / 2)`: `(1 - t, 2 t (1 - t))`.
pub fn teardrop() -> Body {
    let high = 2.0 / 3.0;
    let curve = vec![ORIGIN, flat(high, high), flat(0.0, high), ORIGIN];
    let arch = [[1.0, 0.0], [0.5, 1.0], [0.0, 0.0]];
    let arch = arch.map(|[u, v]| Point2::new(u, v)).to_vec();
    let arch = Arc::new(NurbsCurve2::new(bezier(2), arch, vec![1.0; 3]).unwrap());
    let geometry = EdgeGeometry {
        curve: Arc::new(NurbsCurve::new(bezier(3), curve, vec![1.0; 4]).unwrap()),
        along: arch.clone(),
        against: arch,
    };
    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(ORIGIN, fan_surface()).unwrap();
    let corner = Corner::LoneVertex(outer);
    let made = body.make_edge_face(corner, corner, geometry, None).unwrap();
    let behind = face(&body, twin(&body, made));
    body.remove_face(behind).unwrap();
    body.set_kind(BodyKind::Sheet);
    mark(&mut body, made, path([0.0, 0.0], [1.0, 0.0]), false);
    body
}
