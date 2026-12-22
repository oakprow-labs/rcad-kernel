//! Markers on a hand-built cone and sphere, and what inverting a body does to
//! them (P4-18).

use geometry::{
    Circle, Circle2, Cone, Curve, Curve2, Frame, Line, Line2, ParameterRange, Plane, Point2,
    Point3, Sphere, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use std::collections::HashSet;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, TAU};
use std::sync::Arc;
use test_bodies::{cylinder, world};
use topology::{
    Body, CollapsedSideMarker, Corner, EdgeGeometry, FaceGeometry, HalfEdge, Handle, IdSource,
    Vertex,
};

type Pcurve = Arc<dyn Curve2 + Send + Sync>;
type H = Handle<HalfEdge>;

const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);
const Z: Vector3 = Vector3::new(0.0, 0.0, 1.0);

fn tol() -> Tolerance {
    Tolerance::default()
}

fn line2(u: f64, v: f64, direction: [f64; 2], domain: ParameterRange) -> Pcurve {
    let direction = Vector2::new(direction[0], direction[1]);
    Arc::new(Line2::new(Point2::new(u, v), direction, domain).unwrap())
}

/// A cone with its apex at the origin, marked, and a lid at `z = 1`. The loop
/// on the cone goes from `(0, 0)` to `(TAU, 0)` along the marker, then up,
/// back along the rim and down.
fn cone() -> Body {
    let turn = ParameterRange::FULL_TURN;
    let height = ParameterRange::new(0.0, 1.0).unwrap();
    let side = Cone::new(world(), 0.0, FRAC_PI_4, turn, height, tol()).unwrap();
    let (apex, rim) = (Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 0.0, 1.0));

    let mut body = Body::new(IdSource::new());
    let outer = body.make_vertex_face_shell(apex, Arc::new(side)).unwrap();
    let ruling = Line::between(apex, rim, tol()).unwrap();
    let up_at = |u| line2(u, 0.0, [0.0, FRAC_1_SQRT_2], ruling.domain());
    let seam = EdgeGeometry {
        along: up_at(TAU),
        against: up_at(0.0),
        curve: Arc::new(ruling),
    };
    let up = body
        .make_edge_vertex(Corner::LoneVertex(outer), rim, seam)
        .unwrap();

    let top = Frame::new(Point3::new(0.0, 0.0, 1.0), Z, X, tol()).unwrap();
    let (centre, start) = (Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0));
    let circle = EdgeGeometry {
        curve: Arc::new(Circle::new(top, 1.0, turn, tol()).unwrap()),
        along: Arc::new(Circle2::new(centre, start, Winding::CounterClockwise, turn).unwrap()),
        against: line2(0.0, 1.0, [1.0, 0.0], turn),
    };
    let square = ParameterRange::new(-1.0, 1.0).unwrap();
    let lid = FaceGeometry {
        surface: Arc::new(Plane::new(top, square, square, tol()).unwrap()),
        pcurves: Vec::new(),
    };
    let corner = Corner::Before(body.halfedges().get(up).unwrap().twin());
    body.make_edge_face(corner, corner, circle, Some(lid))
        .unwrap();

    let path = line2(0.0, 0.0, [1.0, 0.0], turn);
    body.set_collapsed_side(up, CollapsedSideMarker::new(path, false))
        .unwrap();
    body
}

/// A whole unit sphere: one face, and a seam from the south pole to the north.
/// The marker at the north pole runs against its p-curve.
fn sphere() -> Body {
    let turn = ParameterRange::FULL_TURN;
    let latitude = ParameterRange::new(-FRAC_PI_2, FRAC_PI_2).unwrap();
    let surface = Sphere::new(world(), 1.0, turn, latitude, tol()).unwrap();
    let (south, north) = (Point3::new(0.0, 0.0, -1.0), Point3::new(0.0, 0.0, 1.0));

    let mut body = Body::new(IdSource::new());
    let outer = body
        .make_vertex_face_shell(south, Arc::new(surface))
        .unwrap();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let meridian = Frame::new(origin, Vector3::new(0.0, -1.0, 0.0), X, tol()).unwrap();
    let seam = EdgeGeometry {
        curve: Arc::new(Circle::new(meridian, 1.0, latitude, tol()).unwrap()),
        along: line2(TAU, 0.0, [0.0, 1.0], latitude),
        against: line2(0.0, 0.0, [0.0, 1.0], latitude),
    };
    let up = body
        .make_edge_vertex(Corner::LoneVertex(outer), north, seam)
        .unwrap();
    let down = body.halfedges().get(up).unwrap().twin();
    for (h, v, reversed) in [(up, -FRAC_PI_2, false), (down, FRAC_PI_2, true)] {
        let path = line2(0.0, v, [1.0, 0.0], turn);
        body.set_collapsed_side(h, CollapsedSideMarker::new(path, reversed))
            .unwrap();
    }
    body
}

/// Where a path starts and ends in (u, v), run backwards if `reversed`.
fn ends(pcurve: &(dyn Curve2 + Send + Sync), reversed: bool) -> [Point2; 2] {
    let domain = pcurve.domain();
    let mut ends = [domain.start(), domain.end()].map(|t| pcurve.evaluate(t).unwrap());
    if reversed {
        ends.reverse();
    }
    ends
}

fn ends_of(body: &Body, h: H) -> [Point2; 2] {
    let halfedge = body.halfedges().get(h).unwrap();
    let own = body.edges().get(halfedge.edge()).unwrap().halfedge();
    ends(halfedge.pcurve().unwrap(), own != h)
}

/// Each marked halfedge, the vertex it starts at, and its marker.
fn markers(body: &Body) -> HashSet<(H, Handle<Vertex>, *const (), bool)> {
    let halfedges = body.halfedges().iter();
    halfedges
        .filter_map(|(h, halfedge)| {
            let marker = halfedge.collapsed_side()?;
            let path = std::ptr::from_ref(marker.pcurve()).cast();
            Some((h, halfedge.origin(), path, marker.is_reversed()))
        })
        .collect()
}

/// Every link and sense. A cone or sphere has no record to compare.
fn links(body: &Body) -> Vec<String> {
    let mut all = Vec::new();
    for (h, v) in body.vertices().iter() {
        all.push(format!("{h:?} {:?}", v.outgoing()));
    }
    for (h, e) in body.halfedges().iter() {
        let links = (e.origin(), e.twin(), e.next(), e.prev(), e.edge());
        all.push(format!("{h:?} {links:?} {:?}", e.parent_loop()));
    }
    for (h, e) in body.edges().iter() {
        all.push(format!("{h:?} {:?}", e.halfedge()));
    }
    for (h, l) in body.loops().iter() {
        all.push(format!("{h:?} {:?} {:?}", l.face(), l.boundary()));
    }
    for (h, f) in body.faces().iter() {
        all.push(format!("{h:?} {:?} {}", f.outer_loop(), f.same_sense()));
    }
    all
}

/// Fails unless each marker runs from the end of the halfedge before it to the
/// start of its own.
fn assert_paths_join(body: &Body, count: usize) {
    let near = |p: Point2, q: Point2| (p.u - q.u).hypot(p.v - q.v) < 1e-12;
    let marked = markers(body);
    assert_eq!(marked.len(), count);
    for (h, ..) in marked {
        let halfedge = body.halfedges().get(h).unwrap();
        let marker = halfedge.collapsed_side().unwrap();
        let [from, to] = ends(marker.pcurve(), marker.is_reversed());
        assert!(near(from, ends_of(body, halfedge.prev())[1]), "{h:?}");
        assert!(near(to, ends_of(body, h)[0]), "{h:?}");
    }
}

// Worked out by hand: a cone has an apex and a point on its rim, a seam and
// the rim, a side and a lid; a sphere has two poles, one seam and one face.
// Both have V - E + F - 2(S - G) = 0 with S = 1 and G = 0.
#[test]
fn a_marked_cone_and_sphere_have_the_counts_worked_out_by_hand() {
    for (body, hand) in [(cone(), [2, 2, 2]), (sphere(), [2, 1, 1])] {
        let counts = [
            body.vertices().len(),
            body.edges().len(),
            body.faces().len(),
        ];
        assert_eq!(counts, hand);
        assert_eq!(counts[0] + counts[2], counts[1] + 2);
        assert_eq!(body.shells().len(), 1);
        assert_eq!(body.validate_structure(tol()), Ok(()));
    }
}

/// A cylinder with a marker on every halfedge. It has loops of one halfedge,
/// where a marker stays on it, and a loop of four, where each takes another's
/// place.
fn full_cylinder() -> Body {
    let mut body = cylinder(2.0, 3.0, &world(), tol()).unwrap().body;
    let all: Vec<H> = body.halfedges().iter().map(|(h, _)| h).collect();
    for (k, h) in all.into_iter().enumerate() {
        let path = line2(0.0, 0.0, [1.0, 0.0], ParameterRange::FULL_TURN);
        body.set_collapsed_side(h, CollapsedSideMarker::new(path, k % 2 == 0))
            .unwrap();
    }
    body
}

#[test]
fn inverting_moves_a_marker_to_the_halfedge_now_at_its_corner_and_flips_it() {
    for mut body in [cone(), sphere(), full_cylinder()] {
        let expected: HashSet<_> = markers(&body)
            .into_iter()
            .map(|(h, vertex, path, reversed)| {
                let prev = body.halfedges().get(h).unwrap().prev();
                (prev, vertex, path, !reversed)
            })
            .collect();
        body.invert().unwrap();
        assert_eq!(markers(&body), expected);
        assert_eq!(body.validate_structure(tol()), Ok(()));
    }
}

#[test]
fn a_marker_still_joins_its_neighbours_once_inverted() {
    for (mut body, count) in [(cone(), 1), (sphere(), 2)] {
        assert_paths_join(&body, count);
        body.invert().unwrap();
        assert_paths_join(&body, count);
    }
}

#[test]
fn inverting_twice_gives_the_markers_and_the_body_back() {
    for mut body in [cone(), sphere(), full_cylinder()] {
        let before = (markers(&body), links(&body));
        body.invert().unwrap();
        assert_ne!(markers(&body), before.0);
        assert_ne!(links(&body), before.1);
        body.invert().unwrap();
        assert_eq!((markers(&body), links(&body)), before);
    }
}
