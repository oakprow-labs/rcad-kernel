//! The layered builder without caps: sheets with an open boundary at each end,
//! on the stacks of `layered_stack.rs`.

use crate::layered::{Parts, Prism, check_report, made};
use crate::layered_stack::{assert_close, rectangle, straight, zigzag};
use geometry::{Line2, ParameterRange, Point2, Vector2};
use kernel::{Inventory, Kind, LayeredBody, LayeredError, LayeredPart, LayeredRole};
use numeric::Tolerance;
use std::collections::{BTreeSet, HashSet};
use std::sync::Arc;
use topology::{
    Body, BodyKind, Entity, Fault, HalfEdge, Handle, IdSource, MeasureError, MeasureOptions,
    TopologyError,
};

fn build(prism: &Prism) -> LayeredBody {
    prism.parts().build_sheet(IdSource::new()).unwrap()
}

fn area(body: &Body) -> f64 {
    body.area(&MeasureOptions::default()).unwrap().value()
}

/// The halfedge that runs along edge `i` of a ring.
fn along(built: &LayeredBody, ring: usize, i: usize) -> Handle<HalfEdge> {
    let edges = built.body().edges();
    let id = made(built, Kind::Edge, LayeredRole::RingEdge { ring }, Some(i)).id;
    edges.get(edges.handle(id).unwrap()).unwrap().halfedge()
}

/// Exactly the outer sides of the first and last rings are free: a cycle that
/// runs against the first ring, and one that runs along the last.
fn check_free_halfedges(prism: &Prism, built: &LayeredBody) {
    let (n, m) = (prism.count(), prism.layers());
    let halfedges = built.body().halfedges();
    let start: Vec<_> = (0..n)
        .map(|i| halfedges.get(along(built, 0, i)).unwrap().twin())
        .collect();
    let end: Vec<_> = (0..n).map(|i| along(built, m, i)).collect();

    let free = halfedges.iter().filter(|(_, h)| h.parent_loop().is_none());
    let free: HashSet<_> = free.map(|(handle, _)| handle).collect();
    assert_eq!(free, start.iter().chain(&end).copied().collect());
    assert_eq!(free.len(), 2 * n);
    for i in 0..n {
        let j = (i + 1) % n;
        assert_eq!(halfedges.get(start[j]).unwrap().next(), start[i]);
        assert_eq!(halfedges.get(end[i]).unwrap().next(), end[j]);
    }
}

/// Counts by formula, the free halfedges, `validate()`, the geometric check and
/// the report with its checker.
fn check(prism: &Prism, built: &LayeredBody) {
    let (n, m) = (prism.count(), prism.layers());
    let body = built.body();
    assert_eq!(body.kind(), BodyKind::Sheet);
    let counts = (
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
        body.loops().len(),
        body.shells().len(),
    );
    assert_eq!(counts, (n * (m + 1), n * (2 * m + 1), n * m, n * m, 1));
    check_free_halfedges(prism, built);
    body.validate(Tolerance::default()).unwrap();
    body.validate_geometry(Tolerance::default()).unwrap();
    built.report().check(&[], &Inventory::of(body), n).unwrap();
    check_report(prism, built);
}

fn build_and_check(prism: &Prism) -> LayeredBody {
    let built = build(prism);
    check(prism, &built);
    built
}

/// Three segments are the fewest accepted.
#[test]
fn counts_and_free_edges_follow_the_segments_and_layers() {
    for segments in [3, 4, 5, 17] {
        for layers in [1, 2, 3, 6] {
            build_and_check(&zigzag(segments, layers));
        }
    }
}

/// Vertices, edges, faces and free halfedges worked by hand.
#[test]
fn counts_of_small_sheets() {
    for (segments, layers, expected) in [
        (3, 1, [6, 9, 3, 6]),
        (3, 2, [9, 15, 6, 6]),
        (4, 1, [8, 12, 4, 8]),
        (4, 2, [12, 20, 8, 8]),
        (5, 3, [20, 35, 15, 10]),
    ] {
        let built = build(&zigzag(segments, layers));
        let body = built.body();
        let free = body.halfedges().iter();
        let free = free.filter(|(_, h)| h.parent_loop().is_none()).count();
        let [v, e, f] = [
            body.vertices().len(),
            body.edges().len(),
            body.faces().len(),
        ];
        assert_eq!([v, e, f, free], expected, "{segments} {layers}");
    }
}

/// The walls of a box of 2 by 3 by 7: area 2 * (2 + 3) * 7, and no volume. As
/// a solid it is refused.
#[test]
fn a_sheet_has_an_area_and_no_volume() {
    let built = build_and_check(&straight(rectangle(), &[0.0, 5.0, 7.0]));
    let (mut body, _) = built.into_parts();
    assert_close(area(&body), 70.0);
    let volume = body.volume(&MeasureOptions::default());
    assert!(matches!(volume, Err(MeasureError::NoVolume)));

    body.set_kind(BodyKind::Solid);
    let error = body.validate(Tolerance::default()).unwrap_err();
    assert_eq!(error.fault, Fault::FreeEdgeOnSolid);
}

/// The same geometry with and without caps, each from a fresh source: the same
/// IDs and the same report, less the caps and their loops.
#[test]
fn a_sheet_is_the_solid_without_its_caps() {
    for (segments, layers) in [(3, 1), (4, 2), (5, 3)] {
        let prism = zigzag(segments, layers);
        let ids = [IdSource::new(), IdSource::new()];
        let solid = prism.parts().build(ids[0].clone()).unwrap();
        let sheet = prism.parts().build_sheet(ids[1].clone()).unwrap();
        assert_eq!(ids[0].last(), ids[1].last());

        let caps = [LayeredRole::StartCap, LayeredRole::EndCap]
            .map(|role| made(&solid, Kind::Face, role, None));
        let entries = |built: &LayeredBody| -> Vec<_> {
            let entries = built.report().entries();
            entries.map(|(at, entry)| (at, entry.clone())).collect()
        };
        let mut expected = entries(&solid);
        expected.retain(|(entity, _)| !caps.contains(entity));
        assert_eq!(entries(&sheet), expected);

        let loops = |body: &Body| -> BTreeSet<_> {
            let loops = body.loops().iter();
            let ids = loops.map(|(bound, _)| body.loops().id(bound).unwrap());
            ids.collect()
        };
        let mut expected = loops(solid.body());
        for cap in caps {
            let faces = solid.body().faces();
            let cap = faces.get(faces.handle(cap.id).unwrap()).unwrap();
            let bound = solid.body().loops().id(cap.outer_loop()).unwrap();
            assert!(expected.remove(&bound));
        }
        assert_eq!(loops(sheet.body()), expected);
    }
}

/// Turning one side's plane round, with its p-curves, leaves its front where it
/// was, whichever layer it is in.
#[test]
fn each_side_keeps_the_sense_given_for_it() {
    for layer in 0..2 {
        for i in 0..3 {
            let role = LayeredRole::Side { layer };
            let mut prism = zigzag(3, 2);
            prism.inward = Some((role, i));
            let built = build_and_check(&prism);
            let turned = made(&built, Kind::Face, role, Some(i)).id;
            let faces = built.body().faces();
            for (handle, face) in faces.iter() {
                assert_eq!(face.same_sense(), faces.id(handle).unwrap() != turned);
            }
        }
    }
}

/// A side whose sense disagrees with the way the rings go round.
#[test]
fn a_side_turned_alone_is_refused_by_the_check() {
    for layer in 0..2 {
        for i in 0..3 {
            let role = LayeredRole::Side { layer };
            let mut turned = zigzag(3, 2);
            turned.inward = Some((role, i));
            let (mut parts, mut turned) = (zigzag(3, 2).parts(), turned.parts());
            if layer == 0 {
                parts.sides[i] = turned.sides.swap_remove(i);
            } else {
                parts.more[0].sides[i] = turned.more[0].sides.swap_remove(i);
            }
            let built = parts.build_sheet(IdSource::new()).unwrap();
            let body = built.body();
            let error = body.validate(Tolerance::default()).unwrap_err();
            assert_eq!(error.fault, Fault::WrongLoopWinding);
            let Entity::Loop(bound) = error.entity else {
                panic!("{error}");
            };
            let face = body.loops().get(bound).unwrap().face();
            let side = made(&built, Kind::Face, role, Some(i));
            assert_eq!(body.faces().id(face).unwrap(), side.id);
        }
    }
}

/// Stacking downwards, or a ring that goes clockwise, puts the front of every
/// side on the inside. A sheet may face either way, and `invert` turns it over
/// with its report still true.
#[test]
fn a_sheet_may_face_inwards() {
    let mut clockwise = rectangle();
    clockwise.reverse();
    for prism in [
        straight(rectangle(), &[0.0, -5.0, -7.0]),
        straight(clockwise, &[0.0, 5.0, 7.0]),
    ] {
        let (mut body, report) = build_and_check(&prism).into_parts();
        body.invert().unwrap();
        body.validate(Tolerance::default()).unwrap();
        body.validate_geometry(Tolerance::default()).unwrap();
        assert!(body.faces().iter().all(|(_, face)| !face.same_sense()));
        assert_close(area(&body), 70.0);
        report.check(&[], &Inventory::of(&body), 4).unwrap();
    }
}

/// The second layer comes back over the first: no check finds it, and the area
/// counts both layers, 2 * (2 + 3) * (5 + 2).
#[test]
fn a_sheet_that_folds_back_passes_the_checks() {
    let built = build_and_check(&straight(rectangle(), &[0.0, 5.0, 3.0]));
    assert_close(area(built.body()), 70.0);
}

/// The p-curves that would be on the caps: the edge's other one again, or one
/// that is nowhere near. Neither is read, though a solid with them is refused.
#[test]
fn pcurves_on_the_missing_caps_are_not_read() {
    let far = ParameterRange::new(100.0, 101.0).unwrap();
    let far = Line2::new(Point2::new(1e3, -1e3), Vector2::new(7.0, 0.0), far).unwrap();
    let again = |parts: &mut Parts| {
        for edge in &mut parts.start.1 {
            edge.against = edge.along.clone();
        }
        for edge in &mut parts.more[0].end.1 {
            edge.along = edge.against.clone();
        }
    };
    let nonsense = |parts: &mut Parts| {
        for edge in &mut parts.start.1 {
            edge.against = Arc::new(far);
        }
        for edge in &mut parts.more[0].end.1 {
            edge.along = Arc::new(far);
        }
    };
    let prism = zigzag(4, 2);
    for spoil in [&again as &dyn Fn(&mut Parts), &nonsense] {
        let [mut sheet, mut solid] = [prism.parts(), prism.parts()];
        spoil(&mut sheet);
        check(&prism, &sheet.build_sheet(IdSource::new()).unwrap());
        spoil(&mut solid);
        let solid = solid.build(IdSource::new()).unwrap();
        solid
            .body()
            .validate_geometry(Tolerance::default())
            .unwrap_err();
    }
}

#[test]
fn fewer_than_three_segments_are_refused() {
    for segments in [0, 1, 2] {
        let mut parts = zigzag(3, 1).parts();
        for (points, edges) in [&mut parts.start, &mut parts.end] {
            points.truncate(segments);
            edges.truncate(segments);
        }
        parts.uprights.truncate(segments);
        parts.sides.truncate(segments);
        let error = parts.build_sheet(IdSource::new()).unwrap_err();
        let message = format!("ring has {segments} segments, expected at least 3");
        assert!(matches!(error, LayeredError::TooFewSegments { .. }));
        assert_eq!(error.to_string(), message);
    }
}

/// Both ends of a sheet are counted, and a failed operator is passed on.
#[test]
fn wrong_lists_and_points_are_refused() {
    let mut parts = zigzag(5, 2).parts();
    parts.start.1.pop();
    let error = parts.build_sheet(IdSource::new()).unwrap_err();
    let first = LayeredPart::RingEdges { ring: 0 };
    assert!(matches!(error, LayeredError::WrongCount { part, .. } if part == first));

    let mut parts = zigzag(5, 2).parts();
    parts.more[0].end.1.pop();
    let error = parts.build_sheet(IdSource::new()).unwrap_err();
    let last = LayeredPart::RingEdges { ring: 2 };
    assert!(matches!(error, LayeredError::WrongCount { part, .. } if part == last));

    let mut parts = zigzag(5, 2).parts();
    parts.more[0].end.0[4].z = f64::NAN;
    let error = parts.build_sheet(IdSource::new()).unwrap_err();
    assert_eq!(error, TopologyError::NonFinitePosition.into());
}
