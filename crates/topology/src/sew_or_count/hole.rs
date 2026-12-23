//! The block `[0, 4] x [0, 4] x [0, 2]` less the round bar of radius 1 about
//! the upright through `(2, 2)`: a through hole, so genus 1, with a seam on
//! its wall and a hole in the top and the bottom.

use super::*;
use crate::IdSource;
use geometry::{Circle, Circle2, Cylinder, Winding};
use std::f64::consts::TAU;

/// V: 8 corners and the seam's two ends. E: 12, two circles and the seam.
/// F: 6 and the wall. L: 7 and the two holes. Then G = 1.
const HOLE: [usize; 6] = [10, 15, 7, 9, 1, 1];

const BLOCK: [[f64; 2]; 4] = [[0.0, 0.0], [4.0, 0.0], [4.0, 4.0], [0.0, 4.0]];

fn volume_of_hole() -> f64 {
    32.0 - 2.0 * std::f64::consts::PI
}

fn sides(body: &Body, block: Handle<Shell>) -> Vec<StableId> {
    let faces: Vec<_> = (0..4)
        .map(|i| {
            let ([x0, y0], [x1, y1]) = (BLOCK[i], BLOCK[(i + 1) % 4]);
            face_with(body, block, &[[x0, y0, 0.0], [x1, y1, 0.0], [x0, y0, 2.0]])
        })
        .collect();
    ids_of(body, &faces)
}

fn top_and_bottom(body: &Body, block: Handle<Shell>) -> [Handle<Face>; 2] {
    [2.0, 0.0].map(|z| face_with(body, block, &[[0.0, 0.0, z], [4.0, 0.0, z], [4.0, 4.0, z]]))
}

/// A circle through `at` inside `face`, as a hole round a new disc: a bridge
/// MEV from `corner`, MEF of a closed edge, and KEMH on the bridge, a
/// temporary edge. Returns the disc.
fn circle_in_face(body: &mut Body, face: Handle<Face>, corner: P, at: P) -> Handle<Face> {
    let start = Corner::Before(corner_in(body, face, corner));
    let bridge = body.make_edge_vertex(start, pt(at), segment()).unwrap();
    let tip = Corner::Before(twin(body, bridge));
    let made = body.make_edge_face(tip, tip, segment(), None).unwrap();
    body.kill_edge_make_hole(bridge).unwrap();
    face_of(body, made)
}

/// The bar from `z0` to `z1`: MVFS, a closed edge round the bottom, MEV up
/// the seam and a closed edge round the top.
fn bar(body: &mut Body, z0: f64, z1: f64) -> Handle<Shell> {
    let rest = body
        .make_vertex_face_shell(pt([3.0, 2.0, z0]), plane())
        .unwrap();
    let lone = Corner::LoneVertex(rest);
    let bottom = body.make_edge_face(lone, lone, segment(), None).unwrap();
    let foot = Corner::Before(twin(body, bottom));
    let seam = body.make_edge_vertex(foot, pt([3.0, 2.0, z1]), segment());
    let tip = Corner::Before(twin(body, seam.unwrap()));
    body.make_edge_face(tip, tip, segment(), None).unwrap();
    let face = body.loops.get(rest).unwrap().face;
    body.faces.get(face).unwrap().shell
}

/// The free halfedge at `at` beside a face of `shell`.
fn free_at(body: &Body, shell: Handle<Shell>, at: P) -> Handle<HalfEdge> {
    let found: Vec<_> = body
        .halfedges
        .iter()
        .filter(|(_, h)| h.parent_loop().is_none())
        .map(|(handle, _)| handle)
        .filter(|&h| origin(body, h) == pt(at) && shell_of(body, twin(body, h)) == Some(shell))
        .collect();
    assert_eq!(found.len(), 1);
    found[0]
}

#[test]
fn through_hole_by_sewing() {
    let mut body = Body::new(IdSource::new());
    let block = prism(&mut body, &BLOCK, 0.0, 2.0);
    let bar = bar(&mut body, -1.0, 3.0);
    let kept_whole = sides(&body, block);

    let mut unwanted = Vec::new();
    for (face, z) in top_and_bottom(&body, block).into_iter().zip([2.0, 0.0]) {
        unwanted.push(circle_in_face(
            &mut body,
            face,
            [0.0, 0.0, z],
            [3.0, 2.0, z],
        ));
    }
    split(
        &mut body,
        bar,
        [3.0, 2.0, -1.0],
        [3.0, 2.0, 3.0],
        [3.0, 2.0, 0.0],
    );
    split(
        &mut body,
        bar,
        [3.0, 2.0, 0.0],
        [3.0, 2.0, 3.0],
        [3.0, 2.0, 2.0],
    );
    let mut wall = None;
    for (z, below) in [(0.0, -1.0), (2.0, 0.0)] {
        let up = he(
            &body,
            bar,
            [3.0, 2.0, z],
            [3.0, 2.0, if z == 0.0 { 2.0 } else { 3.0 }],
        );
        let down = he(&body, bar, [3.0, 2.0, z], [3.0, 2.0, below]);
        let made = body.make_edge_face(Corner::Before(up), Corner::Before(down), segment(), None);
        wall = Some(face_of(&body, made.unwrap()));
    }
    let mut rest = body.shells.get(bar).unwrap().faces.clone();
    rest.retain(|&f| Some(f) != wall);
    unwanted.extend(rest);
    body.remove_faces(&unwanted).unwrap();
    let pairs = [2.0, 0.0].map(|z| {
        let at = [3.0, 2.0, z];
        (free_at(&body, block, at), free_at(&body, bar, at))
    });
    for (ours, theirs) in pairs {
        sew(&mut body, ours, theirs);
    }

    realize_hole(&mut body);
    check(&body, HOLE, volume_of_hole());
    assert_eq!(kept(&body, &kept_whole), kept_whole.len());
}

#[test]
fn through_hole_by_counting() {
    let ids = IdSource::new();
    let mut operand = Body::new(ids.clone());
    let block = prism(&mut operand, &BLOCK, 0.0, 2.0);
    let kept_whole = sides(&operand, block);

    let mut body = Body::new(ids);
    let block = prism(&mut body, &BLOCK, 0.0, 2.0);
    let [top, bottom] = top_and_bottom(&body, block);
    let plug = circle_in_face(&mut body, bottom, [0.0, 0.0, 0.0], [3.0, 2.0, 0.0]);
    let foot = Corner::Before(corner_in(&body, plug, [3.0, 2.0, 0.0]));
    let seam = body.make_edge_vertex(foot, pt([3.0, 2.0, 2.0]), segment());
    let tip = Corner::Before(twin(&body, seam.unwrap()));
    let cap = body.make_edge_face(tip, tip, segment(), None).unwrap();
    body.kill_face_make_handle(cap, top, None).unwrap();

    realize_hole(&mut body);
    check(&body, HOLE, volume_of_hole());
    assert_eq!(kept(&body, &kept_whole), 0);
}

fn is_closed(body: &Body, edge: &Edge) -> bool {
    let start = body.halfedges.get(edge.halfedge).unwrap().origin;
    start
        == body
            .halfedges
            .get(twin(body, edge.halfedge))
            .unwrap()
            .origin
}

/// [`realize`] for the through hole: the wall, the one face with both a
/// closed edge and a straight one in its outer loop, is on the cylinder of
/// the hole with its sense `false`, since the solid is outside it; each
/// closed edge is a circle about the hole's axis, turning clockwise about
/// the normal of its flat face on that face.
fn realize_hole(body: &mut Body) {
    let wall = body.faces.iter().map(|(f, _)| f).find(|&f| {
        let outer = cycle(body, body.faces.get(f).unwrap().outer);
        let closed = |h| {
            is_closed(
                body,
                body.edges.get(body.halfedges.get(h).unwrap().edge).unwrap(),
            )
        };
        outer.iter().any(|&h| closed(h)) && outer.iter().any(|&h| !closed(h))
    });
    let wall = wall.unwrap();
    let mut planes = HashMap::new();
    for (face, data) in body.faces.iter() {
        if face != wall {
            planes.insert(face, plane_about(&loop_points(body, data.outer)));
        }
    }
    let edges: Vec<_> = body.edges.iter().map(|(e, _)| e).collect();
    for edge in edges {
        let halfedge = body.edges.get(edge).unwrap().halfedge;
        let (start, end) = (origin(body, halfedge), origin(body, twin(body, halfedge)));
        let curve: Arc<dyn geometry::Curve + Send + Sync> =
            if is_closed(body, body.edges.get(edge).unwrap()) {
                let flat = [halfedge, twin(body, halfedge)]
                    .into_iter()
                    .find(|&h| face_of(body, h) != wall)
                    .unwrap();
                let normal = planes[&face_of(body, flat)].frame().z_axis();
                let axis = if flat == halfedge {
                    normal * -1.0
                } else {
                    normal
                };
                let centre = Point3::new(2.0, 2.0, start.z);
                let frame = Frame::new(centre, axis, start - centre, tol()).unwrap();
                Arc::new(Circle::new(frame, 1.0, ParameterRange::FULL_TURN, tol()).unwrap())
            } else {
                Arc::new(Line::between(start, end, tol()).unwrap())
            };
        body.edges.get_mut(edge).unwrap().curve = curve;
    }
    let faces: Vec<_> = body.faces.iter().map(|(f, _)| f).collect();
    for face in faces {
        let data = body.faces.get(face).unwrap();
        let loops: Vec<_> = std::iter::once(data.outer)
            .chain(data.inner.iter().copied())
            .collect();
        for bound in loops {
            for halfedge in cycle(body, bound) {
                let pcurve = match planes.get(&face) {
                    None => wall_pcurve(body, halfedge),
                    Some(plane) => flat_pcurve(body, plane, halfedge),
                };
                body.halfedges.get_mut(halfedge).unwrap().side = HalfEdgeSide::OnFace {
                    parent_loop: bound,
                    pcurve,
                    collapsed: None,
                };
            }
        }
        let surface: Arc<dyn geometry::Surface + Send + Sync> = match planes.get(&face) {
            None => {
                let up = Vector3::new(0.0, 0.0, 1.0);
                let x = Vector3::new(1.0, 0.0, 0.0);
                let frame = Frame::new(Point3::new(2.0, 2.0, 0.0), up, x, tol()).unwrap();
                let height = ParameterRange::new(-1.0, 3.0).unwrap();
                let turn = ParameterRange::FULL_TURN;
                Arc::new(Cylinder::new(frame, 1.0, turn, height, tol()).unwrap())
            }
            Some(plane) => Arc::new(*plane),
        };
        let data = body.faces.get_mut(face).unwrap();
        data.same_sense = face != wall;
        data.surface = surface;
    }
}

/// A line, or a circle about the hole's axis, in the (u, v) of `plane`.
fn flat_pcurve(body: &Body, plane: &Plane, halfedge: Handle<HalfEdge>) -> Pcurve {
    let edge = body
        .edges
        .get(body.halfedges.get(halfedge).unwrap().edge)
        .unwrap();
    if !is_closed(body, edge) {
        return straight_pcurve(body, plane, halfedge);
    }
    let frame = plane.frame();
    let start = edge.curve.evaluate(0.0).unwrap();
    let centre = Point3::new(2.0, 2.0, start.z);
    let uv = |d: Vector3| Vector2::new(d.dot(frame.x_axis()), d.dot(frame.y_axis()));
    let at = uv(centre - frame.origin());
    let tangent = edge.curve.derivatives(0.0, 1).unwrap().get(1).unwrap();
    let turning = (start - centre).cross(tangent).dot(frame.z_axis());
    let winding = if turning > 0.0 {
        Winding::CounterClockwise
    } else {
        Winding::Clockwise
    };
    let circle = Circle2::new(
        Point2::new(at.u, at.v),
        uv(start - centre),
        winding,
        ParameterRange::FULL_TURN,
    );
    Arc::new(circle.unwrap())
}

/// On the wall, `u` is the angle and `v` the height. The halfedge running up
/// the seam is at `u = 0` and the one running down at `u = 2 pi`, so that
/// the loop winds clockwise, as a face of sense `false` must.
fn wall_pcurve(body: &Body, halfedge: Handle<HalfEdge>) -> Pcurve {
    let edge = body
        .edges
        .get(body.halfedges.get(halfedge).unwrap().edge)
        .unwrap();
    let domain = edge.curve.domain();
    let start = edge.curve.evaluate(domain.start()).unwrap();
    let line = if is_closed(body, edge) {
        let tangent = edge.curve.derivatives(0.0, 1).unwrap().get(1).unwrap();
        let anticlockwise = (start - Point3::new(2.0, 2.0, start.z)).cross(tangent).z > 0.0;
        if anticlockwise {
            Line2::new(Point2::new(0.0, start.z), Vector2::new(1.0, 0.0), domain)
        } else {
            Line2::new(Point2::new(TAU, start.z), Vector2::new(-1.0, 0.0), domain)
        }
    } else {
        let end = edge.curve.evaluate(domain.end()).unwrap();
        let rising = origin(body, halfedge).z < origin(body, twin(body, halfedge)).z;
        let u = if rising { 0.0 } else { TAU };
        let direction = Vector2::new(0.0, (end.z - start.z).signum());
        Line2::new(Point2::new(u, start.z), direction, domain)
    };
    Arc::new(line.unwrap())
}
