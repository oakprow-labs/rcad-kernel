//! The Euler operators at a marked corner (P4-18): each refuses exactly the
//! corners it would attach at, remove or move to another surface, and leaves
//! every other marker where it was.
//!
//! For each operator the corners it refuses are written out by hand, and every
//! halfedge of the body is marked in turn, so a corner missing from the list
//! and one too many both fail. The geometry is a stand-in: only structure is
//! at stake.

use geometry::{Curve2, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface, Vector2};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, CollapsedSideMarker, Corner, EdgeGeometry, Face, FaceGeometry, HalfEdge,
    Handle, TopologyError,
};
use std::sync::Arc;
use test_bodies::{block, world};

type Pcurve = Arc<dyn Curve2 + Send + Sync>;
type H = Handle<HalfEdge>;

const FAR: Point3 = Point3::new(1.0, 0.0, 0.0);

fn tol() -> Tolerance {
    Tolerance::default()
}

fn pcurve() -> Pcurve {
    let domain = ParameterRange::new(0.0, 1.0).unwrap();
    Arc::new(Line2::new(Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0), domain).unwrap())
}

fn segment() -> EdgeGeometry {
    let line = Line::between(Point3::new(0.0, 0.0, 0.0), FAR, tol()).unwrap();
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve(),
        against: pcurve(),
    }
}

fn surface() -> Arc<dyn Surface + Send + Sync> {
    let side = ParameterRange::new(-1.0, 1.0).unwrap();
    Arc::new(Plane::new(world(), side, side, tol()).unwrap())
}

fn face_geometry(count: usize) -> FaceGeometry {
    FaceGeometry {
        surface: surface(),
        pcurves: pcurves(count),
    }
}

fn pcurves(count: usize) -> Vec<Pcurve> {
    (0..count).map(|_| pcurve()).collect()
}

fn cube() -> Body {
    block([1.0, 1.0, 1.0], &world(), tol()).unwrap().body
}

fn any(body: &Body) -> H {
    body.halfedges().iter().next().unwrap().0
}

fn next(body: &Body, h: H) -> H {
    body.halfedges().get(h).unwrap().next()
}

fn twin(body: &Body, h: H) -> H {
    body.halfedges().get(h).unwrap().twin()
}

/// `h` and the `N - 1` halfedges after it.
fn row<const N: usize>(body: &Body, h: H) -> [H; N] {
    let mut at = h;
    std::array::from_fn(|_| {
        let this = at;
        at = next(body, at);
        this
    })
}

fn face(body: &Body, h: H) -> Handle<Face> {
    let parent_loop = body.halfedges().get(h).unwrap().parent_loop().unwrap();
    body.loops().get(parent_loop).unwrap().face()
}

/// The halfedge of the cube's opposite face, across the side beside `h`.
fn opposite(body: &Body, h: H) -> H {
    let [_, _, far] = row(body, twin(body, h));
    twin(body, far)
}

/// Every marker with its halfedge, and the record of the body without them.
fn state(body: &Body) -> (Vec<(H, *const (), bool)>, BodyRecord) {
    let mut bare = body.duplicate();
    let mut markers = Vec::new();
    for (h, _) in body.halfedges().iter() {
        if let Some(marker) = bare.remove_collapsed_side(h).unwrap() {
            let path = std::ptr::from_ref(marker.pcurve()).cast();
            markers.push((h, path, marker.is_reversed()));
        }
    }
    (markers, bare.record().unwrap())
}

/// Runs `call` on copies of `body`, each with a marker on one halfedge. It
/// must refuse the marker on each of `refused` and change nothing, work once
/// that marker is off, and leave a marker anywhere else in its place.
fn check(name: &str, body: &Body, refused: &[H], call: impl Fn(&mut Body) -> Out) {
    let mut met = 0;
    for (h, halfedge) in body.halfedges().iter() {
        if halfedge.parent_loop().is_none() {
            continue;
        }
        let mut body = body.duplicate();
        body.set_collapsed_side(h, CollapsedSideMarker::new(pcurve(), true))
            .unwrap();
        let before = state(&body);
        let result = call(&mut body);
        if refused.contains(&h) {
            met += 1;
            assert_eq!(result, Err(TopologyError::CornerHasMarker), "{name} {h:?}");
            assert_eq!(state(&body), before, "{name} {h:?}");
            assert!(body.remove_collapsed_side(h).unwrap().is_some());
            assert_eq!(call(&mut body), Ok(()), "{name} {h:?}, marker off");
        } else {
            assert_eq!(result, Ok(()), "{name} {h:?}");
            assert_eq!(state(&body).0, before.0, "{name} {h:?}");
        }
    }
    assert_eq!(met, refused.len(), "{name}: a corner is listed twice");
}

type Out = Result<(), TopologyError>;

#[test]
fn making_an_edge_refuses_the_corners_it_attaches_at() {
    use Corner::Before;
    let body = cube();
    let [a, _, c, d] = row(&body, any(&body));
    check("MEV", &body, &[a], |body| {
        body.make_edge_vertex(Before(a), FAR, segment()).map(drop)
    });
    // `c` and `d` move to the new face, and keep their p-curves.
    check("MEF", &body, &[a, c], |body| {
        body.make_edge_face(Before(a), Before(c), segment(), None)
            .map(drop)
    });
    check("closed MEF", &body, &[a], |body| {
        body.make_edge_face(Before(a), Before(a), segment(), None)
            .map(drop)
    });
    // Now `d` moves to another surface.
    check("MEF, new surface", &body, &[a, c, d], |body| {
        let face = Some(face_geometry(2));
        body.make_edge_face(Before(a), Before(c), segment(), face)
            .map(drop)
    });

    let mut body = cube();
    let (bridge, [far, _]) = spur_with_an_edge(&mut body, a);
    body.kill_edge_make_hole(bridge).unwrap();
    check("MEKH", &body, &[a, far], |body| {
        body.make_edge_kill_hole(Before(a), Before(far), segment())
            .map(drop)
    });
}

/// Two edges in a row from the corner before `at`: the first one's outward
/// halfedge, and both halfedges of the second.
fn spur_with_an_edge(body: &mut Body, at: H) -> (H, [H; 2]) {
    let first = body
        .make_edge_vertex(Corner::Before(at), FAR, segment())
        .unwrap();
    let back = Corner::Before(twin(body, first));
    let second = body
        .make_edge_vertex(back, Point3::new(2.0, 0.0, 0.0), segment())
        .unwrap();
    (first, [second, twin(body, second)])
}

#[test]
fn removing_an_edge_refuses_the_corners_at_its_ends() {
    let mut body = cube();
    let a = any(&body);
    let (bridge, [far, back]) = spur_with_an_edge(&mut body, a);
    let bridge_back = twin(&body, bridge);
    check("KEV", &body, &[far, back, bridge_back], |body| {
        body.kill_edge_vertex(far)
    });
    // `back` moves to the hole, on the same face.
    check("KEMH", &body, &[bridge, far, bridge_back, a], |body| {
        body.kill_edge_make_hole(bridge).map(drop)
    });

    let body = cube();
    let [a, b, c, d] = row(&body, any(&body));
    let [t, after_t] = row(&body, twin(&body, a));
    check("KEF", &body, &[a, b, t, after_t], |body| {
        body.kill_edge_face(a, None)
    });
    check("KEF, new p-curves", &body, &[a, b, c, d, t, after_t], |b| {
        b.kill_edge_face(a, Some(pcurves(3)))
    });
}

#[test]
fn replacing_an_edge_refuses_the_corners_at_its_ends() {
    let mut body = cube();
    let [a, b] = row(&body, any(&body));
    let [t, after_t] = row(&body, twin(&body, a));
    let edge = body.halfedges().get(a).unwrap().edge();
    let split = |body: &mut Body| body.split_edge_make_vertex(edge, FAR, segment(), segment());
    check("SEMV", &body, &[a, b, t, after_t], |body| {
        split(body).map(drop)
    });

    let second = split(&mut body).unwrap();
    let first = body.halfedges().get(second).unwrap().prev();
    let [t2, t1] = row(&body, twin(&body, second));
    check("JEKV", &body, &[first, second, b, t2, t1, after_t], |b| {
        b.join_edges_kill_vertex(second, segment()).map(drop)
    });
}

#[test]
fn moving_a_loop_refuses_its_corners_only_with_new_p_curves() {
    let mut body = cube();
    let a = any(&body);
    let all: [H; 4] = row(&body, a);
    let into = face(&body, opposite(&body, a));
    check("KFMRH", &body, &[], |body| {
        body.kill_face_make_handle(a, into, None).map(drop)
    });
    check("KFMRH, new p-curves", &body, &all, |body| {
        body.kill_face_make_handle(a, into, Some(pcurves(4)))
            .map(drop)
    });

    body.kill_face_make_handle(a, into, None).unwrap();
    check("MFKRH", &body, &[], |body| {
        body.make_face_kill_handle(a, None).map(drop)
    });
    check("MFKRH, new surface", &body, &all, |body| {
        body.make_face_kill_handle(a, Some(face_geometry(4)))
            .map(drop)
    });
}

#[test]
fn removing_faces_refuses_all_their_corners_and_no_others() {
    let mut body = cube();
    let a = any(&body);
    let mine: [H; 4] = row(&body, a);
    let beside: [H; 4] = row(&body, twin(&body, a));
    let faces = [a, beside[0]].map(|h| face(&body, h));
    check("remove_face", &body, &mine, |body| {
        body.remove_face(faces[0]).map(drop)
    });
    let both = [mine, beside].concat();
    check("remove_faces", &body, &both, |body| {
        body.remove_faces(&faces)
    });

    body.remove_face(faces[0]).unwrap();
    check("cap_boundary", &body, &[], |body| {
        body.cap_boundary(a, face_geometry(4)).map(drop)
    });
}

// Neither changes which halfedges follow each other on a face, and the p-curve
// given for sewing is on the surface the halfedge was on.
#[test]
fn cutting_and_sewing_an_edge_keep_every_marker() {
    let mut body = cube();
    let a = any(&body);
    check("cut_edge", &body, &[], |body| body.cut_edge(a).map(drop));

    let gone = body.cut_edge(a).unwrap();
    let keep = twin(&body, a);
    let origin = |h| body.halfedges().get(h).unwrap().origin();
    let survivors = [origin(keep), origin(a)];
    check("sew_edges", &body, &[], |body| {
        body.sew_edges(keep, gone, survivors, Some(pcurve()))
            .map(drop)
    });
}

#[test]
fn a_marker_is_the_last_thing_refused() {
    let mut body = cube();
    let [a, _, c, _] = row(&body, any(&body));
    for h in row::<4>(&body, a) {
        body.set_collapsed_side(h, CollapsedSideMarker::new(pcurve(), false))
            .unwrap();
    }
    let into = face(&body, opposite(&body, a));
    let edge = body.halfedges().get(a).unwrap().edge();
    let nowhere = Point3::new(f64::NAN, 0.0, 0.0);
    let (count, position) = (
        Err(TopologyError::WrongPcurveCount),
        Err(TopologyError::NonFinitePosition),
    );
    let before = state(&body);
    let at = Corner::Before;
    let made = body.make_edge_vertex(at(a), nowhere, segment());
    assert_eq!(made.map(drop), position);
    let made = body.split_edge_make_vertex(edge, nowhere, segment(), segment());
    assert_eq!(made.map(drop), position);
    let made = body.make_edge_face(at(a), at(c), segment(), Some(face_geometry(1)));
    assert_eq!(made.map(drop), count);
    assert_eq!(body.kill_edge_face(a, Some(pcurves(2))), count);
    let made = body.kill_face_make_handle(a, into, Some(pcurves(3)));
    assert_eq!(made.map(drop), count);
    assert_eq!(
        body.kill_edge_vertex(a),
        Err(TopologyError::VertexHasOtherEdges)
    );
    let made = body.join_edges_kill_vertex(a, segment());
    assert_eq!(made.map(drop), Err(TopologyError::VertexHasOtherEdges));
    assert_eq!(state(&body), before);
}
