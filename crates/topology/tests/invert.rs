//! Behavioural tests for `Body::invert` (task S1), on the bodies of
//! the `test-bodies` crate: a block, a cylinder, a block with a blind hole and
//! a half cylinder.
//!
//! Oracles:
//! - the signed volume of a block, worked out with exact fractions, and the
//!   same sum in f64 from every start corner of every loop;
//! - the rule for each link, written in the test from the record before;
//! - `invert` twice is the identity, bit for bit through `Debug`.
//!
//! Written before the implementation, against a stub.

use geometry::{Frame, Point3, Vector3};
use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Entities, Entity, Face, Fault, Handle, IdSource, LoopBoundary, StableId,
    ValidationError,
};
use std::collections::HashSet;
use test_bodies::{BlindHole, block, block_with_blind_hole, cylinder, half_cylinder, world};

fn tolerance() -> Tolerance {
    Tolerance::default()
}

const HOLE: BlindHole = BlindHole {
    centre: [6.0, 3.0],
    radius: 2.0,
    depth: 3.0,
};

/// Every kind of body the crate has: planar lines only; a seam and circles; holes
/// (inner loops); a loop that mixes a line and an arc (no seam).
fn all() -> Vec<(&'static str, Body)> {
    let t = tolerance();
    vec![
        ("block", block([2.0, 3.0, 5.0], &world(), t).unwrap().body),
        ("cylinder", cylinder(2.0, 3.0, &world(), t).unwrap().body),
        (
            "blind hole",
            block_with_blind_hole([10.0, 8.0, 5.0], HOLE, &world(), t)
                .unwrap()
                .body,
        ),
        (
            "half cylinder",
            half_cylinder(2.0, 3.0, &world(), t).unwrap().body,
        ),
    ]
}

fn faces_of(body: &Body) -> Vec<Handle<Face>> {
    body.faces().iter().map(|(handle, _)| handle).collect()
}

/// The corners of a face's outer loop in `next` order, from its first
/// halfedge.
fn outer_corners(body: &Body, face: Handle<Face>) -> Vec<Point3> {
    let outer = body.faces().get(face).unwrap().outer_loop();
    let LoopBoundary::HalfEdges(first) = body.loops().get(outer).unwrap().boundary() else {
        panic!("a face of a block has edges");
    };
    let mut corners = Vec::new();
    let mut at = first;
    loop {
        let halfedge = body.halfedges().get(at).unwrap();
        corners.push(body.vertices().get(halfedge.origin()).unwrap().position());
        at = halfedge.next();
        if at == first {
            return corners;
        }
        assert!(
            corners.len() <= body.halfedges().len(),
            "loop does not close"
        );
    }
}

/// The volume by the divergence theorem from the loops alone (positions and
/// loop order; not the senses, not the surfaces): one sixth of the sum, over
/// faces and over the triangles of a fan from the loop's first corner, of
/// det(p0, pi, pi+1). Reads only what `invert` changes, so it checks the loop
/// reversal without trusting the `same_sense` flag.
///
/// For the sizes below every coordinate is 0 or a power of two, so each
/// product and each partial sum is exact in f64 and `==` is the right
/// comparison. After inversion the fan starts at another corner, so the
/// sum must not depend on the start corner: `turn` starts every fan `turn`
/// corners later, and the test checks every turn (`volume.py` shows the same
/// in exact fractions).
fn six_times_volume(body: &Body, turn: usize) -> f64 {
    let mut sum = 0.0;
    for face in faces_of(body) {
        let mut c = outer_corners(body, face);
        let k = turn % c.len();
        c.rotate_left(k);
        let v = |p: Point3| Vector3::new(p.x, p.y, p.z);
        for i in 1..c.len() - 1 {
            sum += v(c[0]).dot(v(c[i]).cross(v(c[i + 1])));
        }
    }
    sum
}

/// Volumes before and after, worked out with exact fractions (box size in
/// the first column; dyadic ones chosen so that f64 is exact, and 2^19 is
/// under `MAX_MM = 1e6`). Each is one boundary of the dynamic range: the unit
/// box, a box whose sides differ (the sign is the orientation, not the
/// size), the smallest (2^-9, far above the 1e-5 tolerance), the largest
/// (2^19) and one with both at once.
const VOLUMES: [([f64; 3], f64); 5] = [
    ([1.0, 1.0, 1.0], 1.0),
    ([2.0, 3.0, 5.0], 30.0),
    ([0.001953125; 3], 7.450580596923828e-9), // 2^-27
    ([524288.0; 3], 144115188075855872.0),    // 2^57
    ([0.001953125, 1.0, 524288.0], 1024.0),   // 2^10
];

// Every face of a block has four corners, so turns 0..4 are every start.
#[test]
fn the_volume_of_a_box_changes_sign() {
    for (size, volume) in VOLUMES {
        let mut body = block(size, &world(), tolerance()).unwrap().body;
        for turn in 0..4 {
            let at = |body: &Body| six_times_volume(body, turn) / 6.0;
            assert_eq!(at(&body), volume, "{size:?} turn {turn} before");
            body.invert().unwrap();
            assert_eq!(at(&body), -volume, "{size:?} turn {turn} inverted");
            body.invert().unwrap();
            assert_eq!(at(&body), volume, "{size:?} turn {turn} twice");
        }
    }
}

/// Whether the face's outward normal, from its surface (`S_u x S_v`, the
/// surface's own normal) and its sense, points away from `centre`, taken at
/// the middle of the face's domain.
fn faces_outward(body: &Body, face: Handle<Face>, centre: Point3) -> bool {
    let face = body.faces().get(face).unwrap();
    let surface = face.surface();
    let (us, vs) = (surface.u_domain(), surface.v_domain());
    let (u, v) = (
        us.start() + 0.5 * us.length(),
        vs.start() + 0.5 * vs.length(),
    );
    let normal = surface.normal(u, v).unwrap();
    let normal = if face.same_sense() {
        normal
    } else {
        normal * -1.0
    };
    normal.dot(surface.evaluate(u, v).unwrap() - centre) > 0.0
}

#[test]
fn every_face_of_a_box_changes_which_way_it_faces() {
    let mut body = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap().body;
    let centre = Point3::new(1.0, 1.5, 2.5);
    let faces = faces_of(&body);
    assert_eq!(faces.len(), 6);
    let senses: Vec<bool> = faces
        .iter()
        .map(|&f| body.faces().get(f).unwrap().same_sense())
        .collect();
    assert!(faces.iter().all(|&f| faces_outward(&body, f, centre)));
    body.invert().unwrap();
    for (&face, &before) in faces.iter().zip(&senses) {
        assert_eq!(body.faces().get(face).unwrap().same_sense(), !before);
        assert!(!faces_outward(&body, face, centre));
    }
}

/// Involution. `PartialEq` and `Debug` text: `Debug` prints every f64 in full
/// and keeps the sign of -0.0, so equal text is bit for bit.
#[test]
fn inverting_twice_gives_the_same_record() {
    for (name, mut body) in all() {
        let before = body.record().unwrap();
        body.invert().unwrap();
        let once = body.record().unwrap();
        assert_ne!(once, before, "{name}: nothing changed");
        body.invert().unwrap();
        let twice = body.record().unwrap();
        assert_eq!(twice, before, "{name}");
        assert_eq!(format!("{twice:?}"), format!("{before:?}"), "{name} bits");
    }
}

/// The same, far from the origin (2^19 along x), where rounding would show.
#[test]
fn inverting_twice_far_from_the_origin_gives_the_same_record() {
    let far = Frame::new(
        Point3::new(524288.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    )
    .unwrap();
    let mut body = block([524288.0; 3], &far, tolerance()).unwrap().body;
    let before = body.record().unwrap();
    body.invert().unwrap();
    body.invert().unwrap();
    let after = body.record().unwrap();
    assert_eq!(after, before);
    assert_eq!(format!("{after:?}"), format!("{before:?}"));
}

/// Powers: even is the body, odd is the inverted body, for n = 0..=4 (0 is
/// the empty power; 1 and 2 are the two cases; 3 and 4 show it repeats).
#[test]
fn powers_of_invert_alternate() {
    for (name, mut body) in all() {
        let [even, odd] = {
            let before = body.record().unwrap();
            body.invert().unwrap();
            let once = body.record().unwrap();
            body.invert().unwrap();
            [before, once]
        };
        for n in 0..=4usize {
            assert_eq!(
                body.record().unwrap(),
                [&even, &odd][n % 2].clone(),
                "{name} n={n}"
            );
            body.invert().unwrap();
        }
    }
}

// The premise of the operation (design.md: flipping a face's sense alone is
// not a reversal): senses off with the loops as they were fail `validate()`
// with a `Fault`, not a `TopologyError`.
#[test]
fn flipping_senses_alone_fails_validate() {
    for (name, mut body) in all() {
        assert_eq!(body.validate(tolerance()), Ok(()), "{name}");
        for face in faces_of(&body) {
            body.set_face_sense(face, false).unwrap();
        }
        let error = body.validate(tolerance()).unwrap_err();
        assert_eq!(error.fault, Fault::WrongLoopWinding, "{name}");
    }
}

// Not an error, through the public API: a body that fails
// `validate()` (senses flipped alone) inverts without error and fails it in
// the same way, at the same entity. Every loop is wound the wrong way before
// and after, so the first one reported is the same loop. The structural case
// (a body that fails `validate_structure`) is inline in `src/invert/tests.rs`,
// because `from_record` refuses such a body.
#[test]
fn a_body_that_fails_validate_still_fails_it_after_inverting() {
    for (name, mut body) in all() {
        for face in faces_of(&body) {
            body.set_face_sense(face, false).unwrap();
        }
        let broken = body.validate(tolerance());
        assert!(broken.is_err(), "{name}");
        assert_eq!(body.invert(), Ok(()), "{name}");
        assert_eq!(body.validate(tolerance()), broken, "{name}");
    }
}

// The half cylinder has loops that mix a line and an arc, which `validate()`
// does not judge (enhancements.md, "Winding of mixed line and arc loops"); its
// flat faces are judged, and the others pass either way.
#[test]
fn an_inverted_body_passes_validate() {
    for (name, mut body) in all() {
        assert_eq!(body.validate(tolerance()), Ok(()), "{name} before");
        body.invert().unwrap();
        assert_eq!(body.validate(tolerance()), Ok(()), "{name} after");
    }
}

// Faults are local: put any one face of an inverted block back and `validate()`
// names exactly that face's outer loop.
#[test]
fn a_single_face_put_back_is_the_one_that_fails() {
    let mut body = block([2.0, 3.0, 5.0], &world(), tolerance()).unwrap().body;
    body.invert().unwrap();
    for face in faces_of(&body) {
        let data = body.faces().get(face).unwrap();
        let (outer, sense) = (data.outer_loop(), data.same_sense());
        body.set_face_sense(face, !sense).unwrap();
        assert_eq!(
            body.validate(tolerance()),
            Err(ValidationError {
                fault: Fault::WrongLoopWinding,
                entity: Entity::Loop(outer),
            })
        );
        body.set_face_sense(face, sense).unwrap();
        assert_eq!(body.validate(tolerance()), Ok(()));
    }
}

fn ids<T>(entities: &Entities<T>) -> Vec<(Handle<T>, StableId)> {
    entities
        .iter()
        .map(|(handle, _)| (handle, entities.id(handle).unwrap()))
        .collect()
}

/// Every handle with its ID, of all six kinds, in storage order, as text
/// (`Handle` and `StableId` are `Debug`; comparing the text compares both).
fn all_ids(body: &Body) -> Vec<String> {
    vec![
        format!("{:?}", ids(body.vertices())),
        format!("{:?}", ids(body.halfedges())),
        format!("{:?}", ids(body.edges())),
        format!("{:?}", ids(body.loops())),
        format!("{:?}", ids(body.faces())),
        format!("{:?}", ids(body.shells())),
    ]
}

#[test]
fn every_entity_keeps_its_handle_and_id() {
    for (name, mut body) in all() {
        let before = all_ids(&body);
        let counts = [
            body.vertices().len(),
            body.halfedges().len(),
            body.edges().len(),
            body.loops().len(),
            body.faces().len(),
            body.shells().len(),
        ];
        let last = body.record().unwrap().last_id;
        // Euler-Poincare, V - E + F - (L - F) - 2(S - G) = 0, with genus G = 0
        // for these four bodies and no free cycle (B = 0: all are closed;
        // open bodies are part B). Stated as a formula, then the counts are
        // shown equal, so it holds after as well.
        let [nv, _, ne, nl, nf, ns] = counts.map(|n| i64::try_from(n).unwrap());
        assert_eq!(
            nv - ne + nf - (nl - nf) - 2 * ns,
            0,
            "{name} Euler-Poincare"
        );
        assert!(
            body.halfedges()
                .iter()
                .all(|(_, he)| he.parent_loop().is_some()),
            "{name}: a closed body has no free halfedge"
        );
        body.invert().unwrap();
        assert_eq!(all_ids(&body), before, "{name}");
        // Counts are what the Euler-Poincare formula is made of.
        assert_eq!(
            [
                body.vertices().len(),
                body.halfedges().len(),
                body.edges().len(),
                body.loops().len(),
                body.faces().len(),
                body.shells().len(),
            ],
            counts,
            "{name} counts"
        );
        assert!(
            body.halfedges()
                .iter()
                .all(|(_, he)| he.parent_loop().is_some()),
            "{name}: still no free halfedge"
        );
        // No ID was given out: the last ID the body's source handed out is
        // the same before and after.
        assert_eq!(body.record().unwrap().last_id, last, "{name} last id");
    }
}

/// Where each curve, surface and p-curve is in memory. The public accessors
/// return `&dyn`, not the `Arc`, so `Arc::ptr_eq` cannot be called from here;
/// comparing the data addresses (metadata dropped by the cast) is the same
/// test: equal address, same object.
fn addresses(body: &Body) -> Vec<*const ()> {
    let mut all = Vec::new();
    for (_, edge) in body.edges().iter() {
        all.push(std::ptr::from_ref(edge.curve()).cast::<()>());
    }
    for (_, face) in body.faces().iter() {
        all.push(std::ptr::from_ref(face.surface()).cast::<()>());
    }
    for (_, halfedge) in body.halfedges().iter() {
        all.push(std::ptr::from_ref(halfedge.pcurve().unwrap()).cast::<()>());
    }
    all
}

#[test]
fn curves_surfaces_and_pcurves_are_the_same_objects() {
    for (name, mut body) in all() {
        let before = addresses(&body);
        assert!(!before.is_empty(), "{name}");
        assert!(before.iter().collect::<HashSet<_>>().len() > 1, "{name}");
        body.invert().unwrap();
        assert_eq!(addresses(&body), before, "{name}");
    }
}

/// The rule in `Body::invert`'s doc comment, field by field, from the record before. The
/// record's lists are in ID order, the same order before and after.
#[test]
fn every_link_follows_the_rule() {
    for (name, mut body) in all() {
        let was: BodyRecord = body.record().unwrap();
        let by_id = |id: StableId| was.halfedges.iter().find(|h| h.id == id).unwrap();
        let structure = body.validate_structure(tolerance());
        assert_eq!(structure, Ok(()), "{name} before");
        body.invert().unwrap();
        assert_eq!(
            body.validate_structure(tolerance()),
            structure,
            "{name} after"
        );
        let now = body.record().unwrap();

        assert_eq!(now.halfedges.len(), was.halfedges.len(), "{name}");
        for (before, after) in was.halfedges.iter().zip(&now.halfedges) {
            assert_eq!(before.id, after.id, "{name}");
            assert_eq!(after.origin, by_id(before.twin).origin, "{name} origin");
            assert_eq!(after.next, before.prev, "{name} next");
            assert_eq!(after.prev, before.next, "{name} prev");
            assert_eq!(after.twin, before.twin, "{name} twin");
            assert_eq!(after.edge, before.edge, "{name} edge");
            assert_eq!(after.parent_loop, before.parent_loop, "{name} loop");
            assert_eq!(after.pcurve, before.pcurve, "{name} pcurve");
        }
        for (before, after) in was.vertices.iter().zip(&now.vertices) {
            assert_eq!(after.id, before.id, "{name}");
            assert_eq!(after.position, before.position, "{name}");
            let expected = before.outgoing.map(|out| by_id(out).twin);
            assert_eq!(after.outgoing, expected, "{name} outgoing");
        }
        for (before, after) in was.edges.iter().zip(&now.edges) {
            assert_eq!(after.id, before.id, "{name}");
            assert_eq!(
                after.halfedge,
                by_id(before.halfedge).twin,
                "{name} edge's own"
            );
            assert_eq!(after.curve, before.curve, "{name} curve");
        }
        assert_eq!(now.loops, was.loops, "{name} loops");
        assert_eq!(now.shells, was.shells, "{name} shells");
        for (before, after) in was.faces.iter().zip(&now.faces) {
            assert_eq!(after.same_sense, !before.same_sense, "{name} sense");
            let mut same = after.clone();
            same.same_sense = before.same_sense;
            assert_eq!(&same, before, "{name} the rest of the face");
        }
        assert_eq!(now.last_id, was.last_id, "{name}");
    }
}

// An edge's own halfedge is the one that runs along its curve (design.md), so
// the curve starts where that halfedge does, before and after. `1e-12` is a
// test-side bound, not a threshold of `invert` (which compares no number):
// a wrong halfedge starts at the curve's other end, at least an edge length
// (here >= 1) away, so the bound only has to separate 0-plus-rounding from
// >= 1. Strict `<`, as the design's rule for linear comparisons. The
// distance is exactly 0 for line ends and cos/sin at 0, and a few ulps where
// an arc starts at pi (half cylinder), so the strictness is never exercised;
// no at/under/over cases, as the bound only separates rounding from a wrong halfedge.
#[test]
fn an_edges_own_halfedge_still_starts_where_its_curve_does() {
    for (name, mut body) in all() {
        for round in 0..2 {
            for (_, edge) in body.edges().iter() {
                let along = body.halfedges().get(edge.halfedge()).unwrap();
                let at = body.vertices().get(along.origin()).unwrap().position();
                let start = edge
                    .curve()
                    .evaluate(edge.curve().domain().start())
                    .unwrap();
                assert!((start - at).length() < 1e-12, "{name} round {round}");
            }
            body.invert().unwrap();
        }
    }
}

// A seam has both of its halfedges on one face: `invert` must tell them apart
// by halfedge, not by face. The seam is on +x (cylinder docs).
#[test]
fn the_seam_of_a_cylinder_swaps_sides() {
    let mut body = cylinder(2.0, 3.0, &world(), tolerance()).unwrap().body;
    let seams: Vec<_> = body
        .halfedges()
        .iter()
        .filter(|(_, h)| h.parent_loop() == body.halfedges().get(h.twin()).unwrap().parent_loop())
        .map(|(handle, _)| handle)
        .collect();
    // Two halfedges in one loop, twins of each other: the seam of the side.
    assert_eq!(seams.len(), 2);
    let (a, b) = (seams[0], seams[1]);
    assert_eq!(body.halfedges().get(a).unwrap().twin(), b);
    let (start_a, start_b) = (
        body.halfedges().get(a).unwrap().origin(),
        body.halfedges().get(b).unwrap().origin(),
    );
    assert_ne!(start_a, start_b);
    let face_of = |body: &Body, h| body.halfedges().get(h).unwrap().parent_loop();
    let (loop_a, loop_b) = (face_of(&body, a), face_of(&body, b));
    assert_eq!(loop_a, loop_b);
    let own_before = body
        .edges()
        .get(body.halfedges().get(a).unwrap().edge())
        .unwrap()
        .halfedge();
    body.invert().unwrap();
    assert_eq!(body.halfedges().get(a).unwrap().origin(), start_b);
    assert_eq!(body.halfedges().get(b).unwrap().origin(), start_a);
    // Both stay in the side face's loop.
    assert_eq!(face_of(&body, a), loop_a);
    assert_eq!(face_of(&body, b), loop_b);
    let edge = body.halfedges().get(a).unwrap().edge();
    // The seam edge's own halfedge is now the other one.
    assert_ne!(body.edges().get(edge).unwrap().halfedge(), own_before);
    assert_eq!(body.validate(tolerance()), Ok(()));
}

// Agreement between callers: loading then inverting is inverting then
// loading, and `validate_structure` gives the same answer on both.
#[test]
fn loading_and_inverting_commute() {
    for (name, mut original) in all() {
        let structure = original.validate_structure(tolerance());
        assert_eq!(structure, Ok(()), "{name} original before");
        let record = original.record().unwrap();
        let mut loaded = Body::from_record(&record, IdSource::new(), tolerance()).unwrap();
        loaded.invert().unwrap();

        original.invert().unwrap();
        assert_eq!(
            original.validate_structure(tolerance()),
            structure,
            "{name} original after"
        );
        let reloaded =
            Body::from_record(&original.record().unwrap(), IdSource::new(), tolerance()).unwrap();

        assert_eq!(
            loaded.record().unwrap(),
            reloaded.record().unwrap(),
            "{name}"
        );
        assert_eq!(
            loaded.validate_structure(tolerance()),
            reloaded.validate_structure(tolerance()),
            "{name}"
        );
        assert_eq!(loaded.validate_structure(tolerance()), Ok(()), "{name}");
    }
}
