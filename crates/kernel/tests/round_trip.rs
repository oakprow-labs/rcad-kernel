//! The save and load round trip (docs/plan.md P5-31), for the end-to-end
//! tests of phase 5: call [`round_trip`] on every result.
//!
//! "Saved" is the JSON of a `BodyRecord`. The loaded body must pass
//! `validate()` and the geometric check, and agree with the original: the
//! counts, the stable IDs and what they link to, the parents, the stored
//! tolerances, volume and area by `test_bodies::measure` (P5-9), and sampled
//! points of each edge, p-curve and face. Points are compared within the
//! tolerance, not bit for bit, since loading rebuilds each shape.

use geometry::{Curve2, Frame, Point3, Surface, Vector3};
use numeric::Tolerance;
use test_bodies::{BlindHole, block, block_with_blind_hole, cylinder, half_cylinder, measure};
use topology::{
    Body, BodyKind, BodyRecord, Entities, Entity, Face, HalfEdge, Handle, IdSource, LoopBoundary,
};

const SAMPLES: u32 = 4;
const MEASURE_RELATIVE: f64 = 1e-9;

/// Saves `body`, loads it back and checks that nothing was lost. Panics with
/// the first difference. Returns the loaded body.
pub fn round_trip(body: &Body, tolerance: Tolerance) -> Body {
    let loaded = round_trip_unmeasured(body, tolerance);
    if let Err(difference) = compare_measures(body, &loaded) {
        panic!("the round trip failed: {difference}");
    }
    loaded
}

/// [`round_trip`] without the volume and area, for bodies that the independent
/// measure takes too long on.
pub fn round_trip_unmeasured(body: &Body, tolerance: Tolerance) -> Body {
    let saved = serde_json::to_string(&body.record().expect("the body can be saved"))
        .expect("a record can be written");
    let record: BodyRecord = serde_json::from_str(&saved).expect("a saved body can be read");
    let loaded = Body::from_record(&record, IdSource::new(), tolerance).expect("it loads");
    loaded
        .validate(tolerance)
        .expect("the loaded body is valid");
    loaded
        .validate_geometry(tolerance)
        .expect("the loaded geometry fits");
    if let Err(difference) = compare_shapes(body, &loaded, tolerance) {
        panic!("the round trip failed: {difference}");
    }
    loaded
}

fn check(same: bool, what: impl FnOnce() -> String) -> Result<(), String> {
    if same { Ok(()) } else { Err(what()) }
}

fn close(a: Point3, b: Point3, tolerance: Tolerance) -> bool {
    tolerance.is_zero((a - b).length())
}

/// The same entity of the two bodies: its handle and value in each.
type Pair<'a, T> = (Handle<T>, &'a T, Handle<T>, &'a T);

fn matched<'a, T>(
    saved: &'a Entities<T>,
    loaded: &'a Entities<T>,
    kind: &str,
) -> Result<Vec<Pair<'a, T>>, String> {
    check(saved.len() == loaded.len(), || {
        format!("{kind} count: {} and {}", saved.len(), loaded.len())
    })?;
    saved
        .iter()
        .map(|(handle, value)| {
            let id = saved.id(handle).expect("its own handle");
            let there = loaded
                .handle(id)
                .map_err(|_| format!("{kind} ID {} is missing", id.get()))?;
            Ok((handle, value, there, loaded.get(there).expect("just found")))
        })
        .collect()
}

fn ids<T>(entities: &Entities<T>, handle: Handle<T>) -> u64 {
    entities.id(handle).expect("a live handle").get()
}

fn parameters(start: f64, end: f64) -> impl Iterator<Item = f64> {
    (0..=SAMPLES).map(move |i| {
        if i == SAMPLES {
            end
        } else {
            start + (end - start) * f64::from(i) / f64::from(SAMPLES)
        }
    })
}

fn surface_of<'a>(body: &'a Body, halfedge: &HalfEdge) -> Result<&'a dyn Surface, String> {
    let l = halfedge.parent_loop().ok_or("a p-curve with no loop")?;
    let face = body.loops().get(l).map_err(|e| e.to_string())?.face();
    let face = body.faces().get(face).map_err(|e| e.to_string())?;
    Ok(face.surface())
}

/// The (u, v) points of a p-curve, clamped to the surface's domain, since an
/// end of a p-curve can be a few ulps outside it.
fn along(surface: &dyn Surface, pcurve: &dyn Curve2) -> Result<Vec<(f64, f64)>, String> {
    let (u, v) = (surface.u_domain(), surface.v_domain());
    let range = pcurve.domain();
    parameters(range.start(), range.end())
        .map(|t| {
            let p = pcurve.evaluate(t).map_err(|e| e.to_string())?;
            Ok((p.u.clamp(u.start(), u.end()), p.v.clamp(v.start(), v.end())))
        })
        .collect()
}

fn evaluate(surface: &dyn Surface, at: &[(f64, f64)]) -> Result<Vec<Point3>, String> {
    at.iter()
        .map(|&(u, v)| surface.evaluate(u, v).map_err(|e| e.to_string()))
        .collect()
}

fn on_surface(surface: &dyn Surface, pcurve: &dyn Curve2) -> Result<Vec<Point3>, String> {
    evaluate(surface, &along(surface, pcurve)?)
}

/// A grid over the (u, v) box round the loops of a face.
fn grid(body: &Body, face: Handle<Face>) -> Result<Vec<(f64, f64)>, String> {
    let mut at = Vec::new();
    for (_, halfedge) in body.halfedges().iter() {
        let Some(l) = halfedge.parent_loop() else {
            continue;
        };
        if body.loops().get(l).map_err(|e| e.to_string())?.face() == face
            && let Some(pcurve) = halfedge.pcurve()
        {
            at.extend(along(surface_of(body, halfedge)?, pcurve)?);
        }
    }
    let span = |values: Vec<f64>| {
        let low = values.iter().copied().fold(f64::INFINITY, f64::min);
        let high = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        parameters(low, high).collect::<Vec<_>>()
    };
    if at.is_empty() {
        return Ok(at);
    }
    let us = span(at.iter().map(|p| p.0).collect());
    let vs = span(at.iter().map(|p| p.1).collect());
    Ok(us
        .iter()
        .flat_map(|&u| vs.iter().map(move |&v| (u, v)))
        .collect())
}

fn all_close(a: &[Point3], b: &[Point3], tolerance: Tolerance) -> bool {
    a.iter().zip(b).all(|(a, b)| close(*a, *b, tolerance))
}

/// The first way in which `loaded` differs from `saved`.
fn compare(saved: &Body, loaded: &Body, tolerance: Tolerance) -> Result<(), String> {
    compare_shapes(saved, loaded, tolerance)?;
    compare_measures(saved, loaded)
}

fn compare_shapes(saved: &Body, loaded: &Body, tolerance: Tolerance) -> Result<(), String> {
    check(saved.kind() == loaded.kind(), || "body kind".to_string())?;
    compare_vertices(saved, loaded, tolerance)?;
    compare_halfedges(saved, loaded, tolerance)?;
    compare_edges(saved, loaded, tolerance)?;
    compare_loops(saved, loaded)?;
    compare_faces(saved, loaded, tolerance)?;
    compare_shells(saved, loaded)
}

fn compare_parents(
    saved: &Body,
    loaded: &Body,
    entity: Entity,
    there: Entity,
    what: &str,
) -> Result<(), String> {
    let of = |body: &Body, e| body.parents(e).map(<[_]>::to_vec);
    check(of(saved, entity) == of(loaded, there), || {
        format!("parents of a {what}")
    })
}

fn compare_vertices(saved: &Body, loaded: &Body, tolerance: Tolerance) -> Result<(), String> {
    for (a, x, b, y) in matched(saved.vertices(), loaded.vertices(), "vertex")? {
        let id = ids(saved.vertices(), a);
        check(close(x.position(), y.position(), tolerance), || {
            format!("position of vertex {id}")
        })?;
        check(x.tolerance() == y.tolerance(), || {
            format!("tolerance of vertex {id}")
        })?;
        let out = |body: &Body, h: Option<_>| h.map(|h| ids(body.halfedges(), h));
        check(
            out(saved, x.outgoing()) == out(loaded, y.outgoing()),
            || format!("links of vertex {id}"),
        )?;
        compare_parents(
            saved,
            loaded,
            Entity::Vertex(a),
            Entity::Vertex(b),
            "vertex",
        )?;
    }
    Ok(())
}

fn compare_halfedges(saved: &Body, loaded: &Body, tolerance: Tolerance) -> Result<(), String> {
    for (a, x, b, y) in matched(saved.halfedges(), loaded.halfedges(), "halfedge")? {
        let id = ids(saved.halfedges(), a);
        let links = |body: &Body, h: &HalfEdge| {
            (
                ids(body.vertices(), h.origin()),
                ids(body.halfedges(), h.twin()),
                ids(body.halfedges(), h.next()),
                ids(body.halfedges(), h.prev()),
                ids(body.edges(), h.edge()),
                h.parent_loop().map(|l| ids(body.loops(), l)),
            )
        };
        check(links(saved, x) == links(loaded, y), || {
            format!("links of halfedge {id}")
        })?;
        compare_parents(
            saved,
            loaded,
            Entity::HalfEdge(a),
            Entity::HalfEdge(b),
            "halfedge",
        )?;
        check(x.pcurve().is_some() == y.pcurve().is_some(), || {
            format!("p-curve of halfedge {id}")
        })?;
        if let (Some(p), Some(q)) = (x.pcurve(), y.pcurve()) {
            let (p, q) = (
                on_surface(surface_of(saved, x)?, p)?,
                on_surface(surface_of(loaded, y)?, q)?,
            );
            check(all_close(&p, &q, tolerance), || {
                format!("p-curve of halfedge {id}")
            })?;
        }
    }
    Ok(())
}

fn compare_edges(saved: &Body, loaded: &Body, tolerance: Tolerance) -> Result<(), String> {
    for (a, x, b, y) in matched(saved.edges(), loaded.edges(), "edge")? {
        let id = ids(saved.edges(), a);
        check(
            ids(saved.halfedges(), x.halfedge()) == ids(loaded.halfedges(), y.halfedge()),
            || format!("links of edge {id}"),
        )?;
        check(x.tolerance() == y.tolerance(), || {
            format!("tolerance of edge {id}")
        })?;
        let points = |edge: &topology::Edge| -> Result<Vec<Point3>, String> {
            let range = edge.curve().domain();
            parameters(range.start(), range.end())
                .map(|t| edge.curve().evaluate(t).map_err(|e| e.to_string()))
                .collect()
        };
        check(all_close(&points(x)?, &points(y)?, tolerance), || {
            format!("curve of edge {id}")
        })?;
        compare_parents(saved, loaded, Entity::Edge(a), Entity::Edge(b), "edge")?;
    }
    Ok(())
}

fn compare_loops(saved: &Body, loaded: &Body) -> Result<(), String> {
    for (a, x, b, y) in matched(saved.loops(), loaded.loops(), "loop")? {
        let links = |body: &Body, l: &topology::Loop| {
            let boundary = match l.boundary() {
                LoopBoundary::Vertex(v) => (true, ids(body.vertices(), v)),
                LoopBoundary::HalfEdges(h) => (false, ids(body.halfedges(), h)),
            };
            (ids(body.faces(), l.face()), boundary)
        };
        check(links(saved, x) == links(loaded, y), || {
            format!("links of loop {}", ids(saved.loops(), a))
        })?;
        compare_parents(saved, loaded, Entity::Loop(a), Entity::Loop(b), "loop")?;
    }
    Ok(())
}

fn compare_faces(saved: &Body, loaded: &Body, tolerance: Tolerance) -> Result<(), String> {
    for (a, x, b, y) in matched(saved.faces(), loaded.faces(), "face")? {
        let id = ids(saved.faces(), a);
        let links = |body: &Body, f: &Face| {
            let inner: Vec<u64> = f
                .inner_loops()
                .iter()
                .map(|&l| ids(body.loops(), l))
                .collect();
            (
                ids(body.shells(), f.shell()),
                ids(body.loops(), f.outer_loop()),
                inner,
            )
        };
        check(links(saved, x) == links(loaded, y), || {
            format!("links of face {id}")
        })?;
        check(x.same_sense() == y.same_sense(), || {
            format!("sense of face {id}")
        })?;
        let at = grid(saved, a)?;
        let (p, q) = (evaluate(x.surface(), &at)?, evaluate(y.surface(), &at)?);
        check(all_close(&p, &q, tolerance), || {
            format!("surface of face {id}")
        })?;
        compare_parents(saved, loaded, Entity::Face(a), Entity::Face(b), "face")?;
    }
    Ok(())
}

fn compare_shells(saved: &Body, loaded: &Body) -> Result<(), String> {
    for (a, x, b, y) in matched(saved.shells(), loaded.shells(), "shell")? {
        let faces = |body: &Body, s: &topology::Shell| -> Vec<u64> {
            s.faces().iter().map(|&f| ids(body.faces(), f)).collect()
        };
        check(faces(saved, x) == faces(loaded, y), || {
            format!("links of shell {}", ids(saved.shells(), a))
        })?;
        compare_parents(saved, loaded, Entity::Shell(a), Entity::Shell(b), "shell")?;
    }
    Ok(())
}

/// A sheet has no volume, and a body with no face, which the shapes have shown
/// both to be, has nothing to measure.
fn compare_measures(saved: &Body, loaded: &Body) -> Result<(), String> {
    if saved.faces().is_empty() {
        return Ok(());
    }
    let agree = |a: f64, b: f64| (a - b).abs() <= MEASURE_RELATIVE * a.abs().max(1.0);
    let area = |body| measure::area(body).map_err(|e| e.to_string());
    let (a, b) = (area(saved)?, area(loaded)?);
    check(agree(a, b), || format!("area: {a} and {b}"))?;
    if saved.kind() == BodyKind::Solid {
        let volume = |body| measure::volume(body).map_err(|e| e.to_string());
        let (a, b) = (volume(saved)?, volume(loaded)?);
        check(agree(a, b), || format!("volume: {a} and {b}"))?;
    }
    Ok(())
}

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn tilted() -> Frame {
    Frame::new(
        Point3::new(1e3, -30.0, 12.5),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(3.0, 0.0, -1.0),
        tolerance(),
    )
    .expect("a frame")
}

fn sized_block(x: f64) -> Body {
    block([x, 20.0, 30.0], &test_bodies::world(), tolerance())
        .expect("a block")
        .body
}

fn sized_cylinder(radius: f64) -> Body {
    cylinder(radius, 9.0, &test_bodies::world(), tolerance())
        .expect("a cylinder")
        .body
}

fn first_vertex(body: &Body) -> Handle<topology::Vertex> {
    body.vertices().iter().next().expect("a vertex").0
}

fn first_edge(body: &Body) -> Handle<topology::Edge> {
    body.edges().iter().next().expect("an edge").0
}

fn first_face(body: &Body) -> Handle<Face> {
    body.faces().iter().next().expect("a face").0
}

#[test]
fn every_test_body_survives_the_round_trip() {
    let hole = BlindHole {
        centre: [5.0, 6.0],
        radius: 2.0,
        depth: 4.0,
    };
    for frame in [test_bodies::world(), tilted()] {
        let t = tolerance();
        let bodies = [
            block([10.0, 20.0, 30.0], &frame, t).unwrap(),
            cylinder(4.0, 9.0, &frame, t).unwrap(),
            half_cylinder(4.0, 9.0, &frame, t).unwrap(),
            block_with_blind_hole([10.0, 12.0, 8.0], hole, &frame, t).unwrap(),
        ];
        for test in bodies {
            let loaded = round_trip(&test.body, t);
            assert_eq!(loaded.vertices().len(), test.facts.vertices);
            assert_eq!(loaded.edges().len(), test.facts.edges);
            assert_eq!(loaded.faces().len(), test.facts.faces);
            assert_eq!(loaded.loops().len(), test.facts.loops);
        }
    }
}

// What the intersection of two bodies apart gives.
#[test]
fn an_empty_body_survives_the_round_trip() {
    let loaded = round_trip(&Body::new(IdSource::new()), tolerance());
    assert!(loaded.faces().is_empty());
}

#[test]
fn tolerances_and_parents_survive_the_round_trip() {
    let mut body = sized_block(10.0);
    let (vertex, edge, face) = (first_vertex(&body), first_edge(&body), first_face(&body));
    let parent = body.faces().id(face).unwrap();
    body.set_vertex_tolerance(vertex, Some(2e-6)).unwrap();
    body.set_edge_tolerance(edge, Some(2e-6)).unwrap();
    body.set_parents(Entity::Edge(edge), &[parent]).unwrap();
    let loaded = round_trip(&body, tolerance());
    assert_eq!(compare(&body, &loaded, tolerance()), Ok(()));
}

#[test]
fn each_lost_property_is_reported() {
    let original = sized_block(10.0);
    let differs = |change: &dyn Fn(&mut Body), what: &str| {
        let mut other = sized_block(10.0);
        change(&mut other);
        let difference = compare(&original, &other, tolerance()).unwrap_err();
        assert!(difference.contains(what), "{what}: {difference}");
    };
    differs(&|b| b.set_kind(BodyKind::Sheet), "body kind");
    differs(
        &|b| b.set_vertex_tolerance(first_vertex(b), Some(2e-6)).unwrap(),
        "tolerance of vertex",
    );
    differs(
        &|b| b.set_edge_tolerance(first_edge(b), Some(2e-6)).unwrap(),
        "tolerance of edge",
    );
    differs(
        &|b| {
            let face = first_face(b);
            let parent = b.faces().id(face).unwrap();
            b.set_parents(Entity::Face(face), &[parent]).unwrap();
        },
        "parents of a face",
    );
    differs(
        &|b| b.set_face_sense(first_face(b), false).unwrap(),
        "sense of face",
    );
    differs(
        &|b| {
            b.renew_id(Entity::Vertex(first_vertex(b))).unwrap();
        },
        "is missing",
    );
    let difference = compare(&original, &sized_cylinder(4.0), tolerance()).unwrap_err();
    assert!(difference.contains("vertex count"), "{difference}");
}

#[test]
fn moved_geometry_is_reported_by_each_sampled_check() {
    let (a, b) = (sized_cylinder(4.0), sized_cylinder(4.5));
    let t = tolerance();
    for (result, what) in [
        (compare_vertices(&a, &b, t), "position of vertex"),
        (compare_halfedges(&a, &b, t), "p-curve of halfedge"),
        (compare_edges(&a, &b, t), "curve of edge"),
        (compare_faces(&a, &b, t), "surface of face"),
        (compare_measures(&a, &b), "area"),
    ] {
        let difference = result.unwrap_err();
        assert!(difference.contains(what), "{what}: {difference}");
    }
}

#[test]
fn points_a_tolerance_apart_differ() {
    let t = Tolerance::new(1.0 / 131_072.0, 1e-11).unwrap();
    let from = Point3::new(1.0, 0.0, 0.0);
    let at = |gap: f64| Point3::new(1.0 + gap, 0.0, 0.0);
    assert!(close(from, at(t.linear() / 2.0), t));
    assert!(!close(from, at(t.linear()), t));
    assert!(!close(from, at(t.linear() * 2.0), t));
}
