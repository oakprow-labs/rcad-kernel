//! A loft that ends at a point (P4-29): one vertex with no cap, and a marker at
//! the vertex on each side face, which collapses there.

use crate::extrude::{assert_close, assert_volume, counts, edge_id, face, get};
use crate::loft::{
    KINDS, Section, backwards, build, check_saved, circle, half_disc, mapped, p, polygon, row,
    square,
};
use construct::{LoftOptions, LoftSection};
use fit::Parameterization;
use geometry::{Point3, RigidTransform};
use kernel::{
    EntityRef, Entry, Inventory, Kind, LayeredBody, LayeredRole, LoftBodyOptions, LoftError,
};
use numeric::Tolerance;
use std::collections::{BTreeSet, HashSet};
use std::f64::consts::PI;
use test_bodies::measure;
use test_bodies::placements::Placements;
use topology::{Body, BodyKind, Face, Handle, MeasureOptions};

pub fn apex(x: f64, y: f64, z: f64) -> LoftSection {
    LoftSection::point(p(x, y, z))
}

/// The sections, then a point.
pub fn ending_at(sections: &[Section], end: LoftSection) -> Vec<LoftSection> {
    let mut sections = row(sections);
    sections.push(end);
    sections
}

pub fn built(
    sections: &[LoftSection],
    options: &LoftBodyOptions,
    kind: BodyKind,
) -> Result<LayeredBody, LoftError> {
    build(sections, options, kind, Tolerance::default())
}

/// The vertex that each marker is at, and the face it is on.
pub fn markers(body: &Body) -> Vec<(Point3, Handle<Face>)> {
    let halfedges = body.halfedges().iter().map(|(_, halfedge)| halfedge);
    let marked = halfedges.filter(|halfedge| halfedge.collapsed_side().is_some());
    let place = |halfedge: &topology::HalfEdge| {
        let at = body.vertices().get(halfedge.origin()).unwrap().position();
        let bound = body.loops().get(halfedge.parent_loop().unwrap()).unwrap();
        (at, bound.face())
    };
    marked.map(place).collect()
}

/// The area by `topology`, which a circle's side takes less time to measure with
/// than the independent measure.
pub fn area(body: &Body) -> f64 {
    body.area(&MeasureOptions::default()).unwrap().value()
}

pub fn assert_area(built: &LayeredBody, expected: f64, what: &str) {
    let area = built.body().area(&MeasureOptions::default()).unwrap();
    let slack = 1e-9 * expected;
    assert!(
        (area.value() - expected).abs() <= area.error() + slack,
        "{what}: {area:?}"
    );
}

pub fn free_edges(body: &Body) -> usize {
    let halfedges = body.halfedges().iter();
    halfedges
        .filter(|(_, halfedge)| halfedge.parent_loop().is_none())
        .count()
}

/// Which end of the stack a point is at.
#[derive(Clone, Copy)]
pub enum At {
    Start,
    End,
}

/// What every body that has a point has: valid, with a report that is complete.
pub fn check_valid(built: &LayeredBody, n: usize) {
    let body = built.body();
    let tolerance = Tolerance::default();
    body.validate(tolerance).unwrap();
    body.validate_geometry(tolerance).unwrap();
    built.report().check(&[], &Inventory::of(body), n).unwrap();
}

/// What a point has: a marker on each of the `n` sides of the end layer that reach it,
/// one vertex that stands for all the points of its ring, and no edges in that ring.
/// The stack has `layers` layers.
pub fn check_apex(built: &LayeredBody, apex: Point3, n: usize, at: At, layers: usize, what: &str) {
    let body = built.body();
    let (layer, ring) = match at {
        At::Start => (0, 0),
        At::End => (layers - 1, layers),
    };
    let marked: Vec<_> = markers(body)
        .into_iter()
        .filter(|(place, _)| (*place - apex).length() == 0.0)
        .collect();
    assert_eq!(marked.len(), n, "{what}");
    let sides: HashSet<_> = (0..n)
        .map(|i| face(built, LayeredRole::Side { layer }, Some(i)))
        .collect();
    let faces: HashSet<_> = marked.iter().map(|&(_, on)| on).collect();
    assert_eq!(faces, sides, "{what}");

    let role = LayeredRole::RingVertex { ring };
    let vertices: Vec<_> = built
        .report()
        .entries()
        .filter(|(entity, entry)| {
            entity.kind == Kind::Vertex
                && matches!(entry, Entry::Made { role: r, .. } if *r == role)
        })
        .collect();
    assert_eq!(vertices.len(), 1, "{what}");
    let Entry::Made { request, .. } = vertices[0].1 else {
        panic!("{what}")
    };
    assert_eq!(*request, (0..n).collect::<BTreeSet<_>>(), "{what}");
    let no_ring_edge = |entity: &EntityRef, entry: &Entry<LayeredRole>| {
        entity.kind == Kind::Edge
            && matches!(entry, Entry::Made { role: LayeredRole::RingEdge { ring: r }, .. } if *r == ring)
    };
    assert!(
        built
            .report()
            .entries()
            .all(|(entity, entry)| !no_ring_edge(&entity, entry)),
        "{what}"
    );
    let apex_vertex = get(body.vertices(), vertices[0].0.id);
    assert_eq!((apex_vertex.position() - apex).length(), 0.0, "{what}");
}

/// What every body that ends at a point has: valid, with a marker on each of the `n`
/// sides that reach the point, which are the sides of the last layer, and a report
/// that is complete.
fn check_point(built: &LayeredBody, apex: Point3, n: usize, layers: usize, what: &str) {
    check_valid(built, n);
    assert_eq!(markers(built.body()).len(), n, "{what}");
    check_apex(built, apex, n, At::End, layers, what);
}

/// The report has no end cap, and the uprights of the last layer all run to the
/// point.
fn check_uprights(built: &LayeredBody, apex: Point3, n: usize, layers: usize) {
    check_runs_to(built, apex, n, At::End, layers);
    check_no_cap(built, LayeredRole::EndCap);
}

/// The uprights of the layer at that end all run to the point.
pub fn check_runs_to(built: &LayeredBody, apex: Point3, n: usize, at: At, layers: usize) {
    let body = built.body();
    let layer = match at {
        At::Start => 0,
        At::End => layers - 1,
    };
    for i in 0..n {
        let upright = edge_id(built, LayeredRole::Upright { layer }, i);
        let curve = get(body.edges(), upright).curve();
        let end = match at {
            At::Start => curve.domain().start(),
            At::End => curve.domain().end(),
        };
        let place = curve.evaluate(end).unwrap();
        assert!((place - apex).length() < 1e-8, "{i}");
    }
}

pub fn check_no_cap(built: &LayeredBody, cap: LayeredRole) {
    let caps = built
        .report()
        .entries()
        .filter(|(_, entry)| matches!(entry, Entry::Made { role, .. } if *role == cap));
    assert_eq!(caps.count(), 0);
}

#[test]
fn a_square_and_a_point_make_a_pyramid() {
    let top = p(0.0, 0.0, 3.0);
    let sections = ending_at(&[square(2.0, 0.0)], LoftSection::point(top));
    let options = LoftBodyOptions::default();
    let slant = 10.0_f64.sqrt();

    let solid = built(&sections, &options, BodyKind::Solid).unwrap();
    assert_eq!(counts(solid.body()), [5, 8, 5, 5, 1]);
    assert_eq!(free_edges(solid.body()), 0);
    check_point(&solid, top, 4, 1, "pyramid");
    check_uprights(&solid, top, 4, 1);
    assert_volume(&solid, 4.0, "pyramid");
    let area = measure::area(solid.body()).unwrap();
    assert_close(area, 4.0 + 4.0 * slant, "area");
    check_saved(&solid, 4);

    // Without the base, which is the only cap there is.
    let sheet = built(&sections, &options, BodyKind::Sheet).unwrap();
    assert_eq!(counts(sheet.body()), [5, 8, 4, 4, 1]);
    assert_eq!(free_edges(sheet.body()), 4);
    check_point(&sheet, top, 4, 1, "pyramid sheet");
    let area = measure::area(sheet.body()).unwrap();
    assert_close(area, 4.0 * slant, "sheet area");
    check_saved(&sheet, 4);
}

#[test]
fn a_circle_and_a_point_make_a_cone() {
    let top = p(0.0, 0.0, 3.0);
    let sections = ending_at(&[circle(2.0, 0.0)], LoftSection::point(top));
    let options = LoftBodyOptions::default();

    let solid = built(&sections, &options, BodyKind::Solid).unwrap();
    assert_eq!(counts(solid.body()), [2, 2, 2, 2, 1]);
    check_point(&solid, top, 1, 1, "cone");
    check_uprights(&solid, top, 1, 1);
    assert_volume(&solid, 4.0 * PI, "cone");
    assert_area(&solid, 4.0 * PI + 2.0 * PI * 13.0_f64.sqrt(), "cone");
    check_saved(&solid, 1);

    let sheet = built(&sections, &options, BodyKind::Sheet).unwrap();
    assert_eq!(counts(sheet.body()), [2, 2, 1, 1, 1]);
    assert_eq!(free_edges(sheet.body()), 1);
    check_point(&sheet, top, 1, 1, "cone sheet");
    check_saved(&sheet, 1);
}

/// The point may be on either side of the base, and the base may go either way
/// round: the normals point out and the volume is positive.
#[test]
fn the_point_may_be_on_either_side_and_the_base_either_way_round() {
    let options = LoftBodyOptions::default();
    for z in [3.0, -3.0] {
        for base in [
            square(2.0, 0.0),
            backwards(&square(2.0, 0.0)),
            circle(2.0, 0.0),
        ] {
            let top = p(0.0, 0.0, z);
            let sections = ending_at(std::slice::from_ref(&base), LoftSection::point(top));
            let solid = built(&sections, &options, BodyKind::Solid).unwrap();
            let expected = if base.len() == 1 { 4.0 * PI } else { 4.0 };
            assert_volume(&solid, expected, "either side");
            check_point(&solid, top, base.len(), 1, "either side");
            let sheet = built(&sections, &options, BodyKind::Sheet).unwrap();
            check_point(&sheet, top, base.len(), 1, "either side");
            let both = [&solid, &sheet].map(|body| area(body.body()));
            assert!(both[0] > both[1], "either side");
        }
    }
}

/// Bases of one to four segments: a vertex for each and one for the point, an edge
/// for each of them and an upright to the point, a side for each and the base.
#[test]
fn a_base_of_a_few_segments_makes_a_pointed_solid() {
    let top = p(0.0, 0.0, 3.0);
    let corners = [p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0), p(0.0, 2.0, 0.0)];
    let bases = [
        (circle(2.0, 0.0), 4.0 * PI),
        (half_disc(2.0, 0.0), 2.0 * PI),
        (polygon(&corners), 2.0),
        (square(2.0, 0.0), 4.0),
    ];
    for (base, area) in bases {
        let n = base.len();
        let sections = ending_at(&[base], LoftSection::point(top));
        for (kind, cap) in [(BodyKind::Solid, 1), (BodyKind::Sheet, 0)] {
            let body = built(&sections, &LoftBodyOptions::default(), kind).unwrap();
            let faces = n + cap;
            assert_eq!(counts(body.body()), [n + 1, 2 * n, faces, faces, 1]);
            check_point(&body, top, n, 1, "few segments");
            if kind == BodyKind::Solid {
                // The base's area times the height, over 3.
                assert_volume(&body, area, "few segments");
            }
        }
    }
}

/// A point that is not over the middle of the base leans, and its volume is the
/// same.
#[test]
fn a_leaning_pyramid_has_the_volume_of_its_base_and_height() {
    let sections = ending_at(&[square(2.0, 0.0)], apex(3.0, -2.0, 3.0));
    let options = LoftBodyOptions::default();
    let solid = built(&sections, &options, BodyKind::Solid).unwrap();
    check_point(&solid, p(3.0, -2.0, 3.0), 4, 1, "leaning");
    assert_volume(&solid, 4.0, "leaning");
}

/// Over the middle of a square of 2 the volume is 4 / 3 of the height and the sides
/// have an area of 4 while it is small, so the limit is a height of 3 linear
/// tolerances: `NoInside` below it, built above it (the code accepts `>=`).
#[test]
fn a_point_near_the_plane_of_the_base_has_an_inside_from_three_tolerances() {
    let limit = 3.0 * Tolerance::default().linear();
    let options = LoftBodyOptions::default();
    let ending = |z: f64| ending_at(&[square(2.0, 0.0)], apex(0.0, 0.0, z));
    for sign in [1.0, -1.0] {
        for kind in KINDS {
            let under = ending(sign * limit * (1.0 - 1e-6));
            let error = built(&under, &options, kind).unwrap_err();
            assert!(matches!(error, LoftError::NoInside { .. }), "{error}");
            let over = sign * limit * (1.0 + 1e-6);
            let body = built(&ending(over), &options, kind).unwrap();
            check_point(&body, p(0.0, 0.0, over), 4, 1, "just over");
        }
    }
}

/// A point less than the linear tolerance from a corner of the base (`<`) meets
/// that corner. At the tolerance it does not, and the loft has no inside yet.
#[test]
fn a_point_just_above_a_corner_of_the_base_meets_it() {
    let limit = Tolerance::default().linear();
    let options = LoftBodyOptions::default();
    let base = square(2.0, 0.0);
    for (at, segment) in base.iter().enumerate() {
        let foot = segment.control_points()[0];
        let ending = |lift: f64| {
            ending_at(
                std::slice::from_ref(&base),
                apex(foot.x, foot.y, foot.z + lift),
            )
        };
        for kind in KINDS {
            for lift in [0.0, limit.next_down()] {
                let error = built(&ending(lift), &options, kind).unwrap_err();
                assert!(
                    matches!(
                        error,
                        LoftError::CornersMeet { layer: 0, corner, distance, .. }
                            if corner == at && distance == lift
                    ),
                    "{lift} {error}"
                );
            }
            for lift in [limit, limit.next_up()] {
                let error = built(&ending(lift), &options, kind).unwrap_err();
                assert!(matches!(error, LoftError::NoInside { .. }), "{error}");
            }
        }
    }
}

/// Smooth across a middle section and into the point, with the sections spaced
/// evenly: the sides of the cross-section are 2 (1 + v - 2 v^2) over 3 v of height.
#[test]
fn a_smooth_loft_ends_at_its_point() {
    let top = p(0.0, 0.0, 3.0);
    let evenly = LoftOptions::default().with_parameterization(Parameterization::UNIFORM);
    let options = LoftBodyOptions::default().with_fit(evenly);
    for (base, volume, shape) in [
        (square(2.0, 0.0), 9.6, [5, 8, 5, 5, 1]),
        (circle(2.0, 0.0), 9.6 * PI, [2, 2, 2, 2, 1]),
    ] {
        let middle = mapped(&base, |q| p(q.x, q.y, 1.5));
        let sections = ending_at(&[base.clone(), middle], LoftSection::point(top));
        let solid = built(&sections, &options, BodyKind::Solid).unwrap();
        assert_eq!(counts(solid.body()), shape);
        check_point(&solid, top, base.len(), 1, "smooth");
        assert_volume(&solid, volume, "smooth");
        check_saved(&solid, base.len());
    }
}

/// A sharp section makes a layer of its own, so the sides double: a prism and a
/// pyramid on it.
#[test]
fn with_one_sharp_section_the_sides_double() {
    let top = p(0.0, 0.0, 3.0);
    let options = LoftBodyOptions::default();
    for (base, whole, volume, shape) in [
        (square(2.0, 0.0), [5, 8, 5, 5, 1], 8.0, [9, 16, 9, 9, 1]),
        (circle(2.0, 0.0), [2, 2, 2, 2, 1], 8.0 * PI, [3, 4, 3, 3, 1]),
    ] {
        let middle = mapped(&base, |q| p(q.x, q.y, 1.5));
        let mut sections = ending_at(&[base.clone(), middle], LoftSection::point(top));
        let smooth = built(&sections, &options, BodyKind::Solid).unwrap();
        assert_eq!(counts(smooth.body()), whole);
        sections[1] = sections[1].clone().sharp();
        let sharp = built(&sections, &options, BodyKind::Solid).unwrap();
        assert_eq!(counts(sharp.body()), shape);
        check_point(&sharp, top, base.len(), 2, "sharp");
        assert_volume(&sharp, volume, "sharp");
        let sides = |body: &LayeredBody| body.body().faces().len() - 1;
        assert_eq!(sides(&sharp), 2 * sides(&smooth));
        check_saved(&sharp, base.len());
    }
}

/// A ruled loft has a layer for each pair, and the last one ends at the point.
#[test]
fn a_ruled_loft_ends_at_its_point() {
    let top = p(0.0, 0.0, 6.0);
    let sections = ending_at(
        &[square(4.0, 0.0), square(4.0, 3.0)],
        LoftSection::point(top),
    );
    let solid = built(&sections, &LoftBodyOptions::ruled(), BodyKind::Solid).unwrap();
    assert_eq!(counts(solid.body()), [9, 16, 9, 9, 1]);
    check_point(&solid, top, 4, 2, "ruled");
    // A prism of 48 mm³, and a pyramid of 16.
    assert_volume(&solid, 64.0, "ruled");
    let sheet = built(&sections, &LoftBodyOptions::ruled(), BodyKind::Sheet).unwrap();
    assert_eq!(counts(sheet.body()), [9, 16, 8, 8, 1]);
    check_point(&sheet, top, 4, 2, "ruled sheet");
}

/// The cap at the start is the only one, so only it has to be flat. A sheet has
/// none to make.
#[test]
fn only_the_cap_at_the_start_is_made() {
    let limit = 0.1 * Tolerance::default().linear();
    let warped = |off: f64| {
        let corners = [
            [-1.0, -1.0, 1.0],
            [1.0, -1.0, -1.0],
            [1.0, 1.0, 1.0],
            [-1.0, 1.0, -1.0],
        ];
        polygon(&corners.map(|[x, y, z]| p(x, y, z * off)))
    };
    let options = LoftBodyOptions::default();
    for (off, flat) in [
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        let sections = ending_at(&[warped(off)], apex(0.0, 0.0, 3.0));
        let sheet = built(&sections, &options, BodyKind::Sheet).unwrap();
        check_point(&sheet, p(0.0, 0.0, 3.0), 4, 1, "sheet");
        match built(&sections, &options, BodyKind::Solid) {
            Ok(solid) => {
                assert!(flat, "{off}");
                check_point(&solid, p(0.0, 0.0, 3.0), 4, 1, "solid");
            }
            Err(LoftError::Cap { section, .. }) => assert!(!flat && section == 0, "{off}"),
            Err(error) => panic!("{error}"),
        }
    }
}

/// A point in the plane of the base closes no volume.
#[test]
fn a_point_in_the_plane_of_the_base_has_no_inside() {
    let options = LoftBodyOptions::default();
    let flat = ending_at(&[square(2.0, 0.0)], apex(0.0, 0.0, 0.0));
    for kind in KINDS {
        let error = built(&flat, &options, kind).unwrap_err();
        assert!(matches!(error, LoftError::NoInside { .. }), "{error}");
    }
}

/// A point between the ends is refused. The name is from part 1, when only the last
/// section could be a point; it stays, as the guard refuses a branch that loses a test.
#[test]
fn only_the_last_section_may_be_a_point() {
    let options = LoftBodyOptions::default();
    let [a, b] = [square(2.0, 0.0), square(2.0, 3.0)];
    let top = || apex(0.0, 0.0, 6.0);
    let curves = |section: &Section| LoftSection::curves(section.clone());
    let cases = [
        (vec![curves(&a), top(), curves(&b)], 1),
        (vec![curves(&a), curves(&b), top(), curves(&a)], 2),
    ];
    for (sections, at) in cases {
        for kind in KINDS {
            let error = built(&sections, &options, kind).unwrap_err();
            assert!(matches!(error, LoftError::PointSection { section, .. } if section == at));
        }
    }
    // A point cannot be sharp: there is nothing to split at an end.
    let sharp = ending_at(std::slice::from_ref(&a), top().sharp());
    let error = built(&sharp, &options, BodyKind::Solid).unwrap_err();
    assert!(matches!(error, LoftError::SharpSection { section: 1, .. }));
    // And a point alone is no loft.
    let error = built(&[top()], &options, BodyKind::Solid).unwrap_err();
    assert!(matches!(error, LoftError::Construct(_)), "{error}");
}

fn placed_pyramids(mut places: Placements, slack: f64, what: &str) {
    let options = LoftBodyOptions::default();
    for _ in 0..3 {
        let to = RigidTransform::new(places.general());
        let at = |q: Point3| to.apply_point(q).unwrap();
        for (base, volume) in [(square(2.0, 0.0), 4.0), (circle(2.0, 0.0), 4.0 * PI)] {
            let top = at(p(0.0, 0.0, 3.0));
            let base = mapped(&base, at);
            let sections = ending_at(std::slice::from_ref(&base), LoftSection::point(top));
            for kind in KINDS {
                let body = built(&sections, &options, kind).unwrap();
                check_point(&body, top, base.len(), 1, what);
                if kind == BodyKind::Solid {
                    let measured = body.body().volume(&Default::default()).unwrap();
                    assert!(
                        (measured.value() - volume).abs() <= measured.error() + slack,
                        "{what}: {measured:?} {volume}"
                    );
                }
            }
        }
    }
}

/// Up to 90 mm from the origin.
#[test]
fn points_turned_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    placed_pyramids(Placements::new(29, 10.0, fine).unwrap(), 1e-10, "turned");
}

/// Up to 1 km from the origin, where a coordinate is good to about 1e-10 mm.
#[test]
fn points_far_from_the_origin() {
    let places = Placements::new(30, 100.0, Tolerance::default()).unwrap();
    placed_pyramids(places, 1e-3, "far");
}
