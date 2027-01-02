//! Faces and edges that pass within the tolerance of each other where neither
//! crosses the other, and the contacts that only one end, one vertex or one
//! tolerance shows.

use super::*;
use crate::face_pairs::FacePairError;
use crate::locate_solid::tests::bodies::slanted;
use crate::new_vertices::approach::passes;
use geometry::{Circle, Curve, ParameterRange, Plane, RigidTransform};
use intersect::intersect_curve_surface;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, TAU};
use test_bodies::placements::quarter_turn;

/// The largest gap below the tolerance, over a face at `z = 8`.
fn just_under() -> f64 {
    (8.0 + T).next_down() - 8.0
}

/// The gaps over a face at `z = 8` that are not a contact.
fn apart() -> [f64; 3] {
    [T, (8.0 + T).next_up() - 8.0, 1.5 * T]
}

/// The points and vectors of a body as it is, or moved to `place`.
struct Moved(Option<Frame>);

impl Moved {
    fn along(&self, [x, y, z]: [f64; 3]) -> Vector3 {
        match &self.0 {
            None => Vector3::new(x, y, z),
            Some(place) => place.x_axis() * x + place.y_axis() * y + place.z_axis() * z,
        }
    }

    fn at(&self, [x, y, z]: [f64; 3]) -> Point3 {
        match &self.0 {
            None => p(x, y, z),
            Some(place) => place.origin() + self.along([x, y, z]),
        }
    }
}

fn some_places() -> Vec<Moved> {
    let mut places = Placements::new(17, 50.0, tolerance()).unwrap();
    (0..8).map(|_| Moved(Some(places.general()))).collect()
}

/// Two triangular prisms that cross at right angles, their flat faces on `z = 8`
/// and `8 + gap`, over a square of side 16. The faces at each edge of the square
/// leave the flat one at the slope `rise / 8`.
fn wedges(moved: &Moved, rise: f64, gap: f64) -> (Body, Body) {
    let z = 8.0 + gap;
    let first = extruded(
        &[
            [0.0, -20.0, 8.0],
            [16.0, -20.0, 8.0],
            [8.0, -20.0, 8.0 - rise],
        ]
        .map(|c| moved.at(c)),
        moved.along([0.0, 50.0, 0.0]),
    );
    let second = extruded(
        &[[-20.0, 0.0, z], [-20.0, 16.0, z], [-20.0, 8.0, z + rise]].map(|c| moved.at(c)),
        moved.along([60.0, 0.0, 0.0]),
    );
    pair(&first, &second)
}

fn assert_on_each_other(a: &Body, b: &Body, what: &str) {
    for (a, b) in [(a, b), (b, a)] {
        let fault = refused(a, b);
        assert!(
            matches!(fault, BooleanFault::EdgeOnFace { .. }),
            "{what}: {fault:?}"
        );
    }
}

/// [`wedges`] with the second turned down into the first, so that the two tops
/// face one way, and drawn in from the sides of the first.
fn flush_wedges(moved: &Moved, rise: f64, gap: f64) -> (Body, Body) {
    let z = 8.0 - gap;
    let first = extruded(
        &[
            [0.0, -20.0, 8.0],
            [16.0, -20.0, 8.0],
            [8.0, -20.0, 8.0 - rise],
        ]
        .map(|c| moved.at(c)),
        moved.along([0.0, 50.0, 0.0]),
    );
    let second = extruded(
        &[[4.0, 2.0, z], [4.0, 14.0, z], [4.0, 8.0, z - rise / 4.0]].map(|c| moved.at(c)),
        moved.along([8.0, 0.0, 0.0]),
    );
    pair(&first, &second)
}

fn assert_taken(a: &Body, b: &Body, what: &str) {
    for (a, b) in [(a, b), (b, a)] {
        let found = new_vertices(a, b, tolerance());
        // Where the two edges of each flat face cross those of the other.
        assert_eq!(found.map(|v| v.len()).ok(), Some(4), "{what}");
    }
}

#[test]
fn faces_with_acute_edges_less_than_a_tolerance_apart_are_refused() {
    // Less than the tolerance that the second stores, and more than that of the
    // call, which is what tells faces that are on one another.
    let loose = |moved: &Moved, rise, gap| {
        let (a, b) = flush_wedges(moved, rise, gap);
        (a, stored(&b, 3.0 * T))
    };
    for rise in [4.0, 8.0] {
        for gap in [1.5 * T, 2.0 * T, 2.5 * T] {
            let (a, b) = loose(&Moved(None), rise, gap);
            assert_on_each_other(&a, &b, &format!("{rise} {gap}"));
        }
        for moved in some_places() {
            for gap in [1.5 * T, 2.0 * T] {
                let (a, b) = loose(&moved, rise, gap);
                assert_on_each_other(&a, &b, &format!("turned {rise} {gap}"));
            }
        }
    }
}

#[test]
fn flush_faces_with_acute_edges_that_near_are_on_one_another() {
    let assert_flush = |a: &Body, b: &Body, what: &str| {
        for (a, b) in [(a, b), (b, a)] {
            let (vertices, contacts) =
                crate::edge_contacts::edge_contacts(a, b, tolerance()).unwrap();
            // The corners of the smaller face, inside the larger.
            assert_eq!(vertices.len(), 4, "{what}");
            let same = crate::edge_contacts::Lie::On { same: true };
            assert!(
                contacts.iter().any(|c| c.sides[0].contains(&same)),
                "{what}"
            );
        }
    };
    for rise in [4.0, 8.0] {
        for gap in [0.0, 0.5 * T, 0.75 * T, 0.9 * T, just_under()] {
            let (a, b) = flush_wedges(&Moved(None), rise, gap);
            assert_flush(&a, &b, &format!("{rise} {gap}"));
        }
        for moved in some_places() {
            for gap in [0.75 * T, 0.9 * T] {
                let (a, b) = flush_wedges(&moved, rise, gap);
                assert_flush(&a, &b, &format!("turned {rise} {gap}"));
            }
        }
    }
}

#[test]
fn faces_with_acute_edges_that_stand_that_near_are_no_refusal() {
    for rise in [4.0, 8.0] {
        for gap in [0.0, 0.5 * T, 0.75 * T, 0.9 * T, just_under()] {
            let (a, b) = wedges(&Moved(None), rise, gap);
            assert_taken(&a, &b, &format!("{rise} {gap}"));
        }
        for moved in some_places() {
            for gap in [0.75 * T, 0.9 * T] {
                let (a, b) = wedges(&moved, rise, gap);
                assert_taken(&a, &b, &format!("turned {rise} {gap}"));
            }
        }
    }
}

#[test]
fn faces_with_acute_edges_a_tolerance_or_more_apart_give_no_vertex() {
    for rise in [4.0, 8.0] {
        for gap in apart() {
            let (a, b) = wedges(&Moved(None), rise, gap);
            assert!(found(&a, &b).is_empty(), "{rise} {gap}");
            assert!(found(&b, &a).is_empty(), "{rise} {gap}");
        }
    }
}

/// A bar of square section along x, its top edge at `z = 8`.
fn bar_below(moved: &Moved) -> Body {
    let s = FRAC_1_SQRT_2;
    let place = frame(
        moved.at([-4.0, 0.0, 8.0]),
        moved.along([0.0, s, -s]),
        moved.along([1.0, 0.0, 0.0]),
    );
    block([8.0, 2.0, 2.0], &place, tolerance()).unwrap().body
}

/// The same along y, its bottom edge `gap` above the other's top one, so that
/// all four faces at the two edges are at 45 degrees to the level.
fn crossed_bars(moved: &Moved, gap: f64) -> (Body, Body) {
    let s = FRAC_1_SQRT_2;
    let place = frame(
        moved.at([0.0, -4.0, 8.0 + gap]),
        moved.along([s, 0.0, s]),
        moved.along([0.0, 1.0, 0.0]),
    );
    let over = block([8.0, 2.0, 2.0], &place, tolerance()).unwrap().body;
    pair(&bar_below(moved), &over)
}

/// A drum that leans 45 degrees over the bar below, the lowest point of its
/// bottom rim `gap` above the middle of the bar's top edge. The rim starts
/// `lean` from level toward its lowest point, which it reaches `lean - pi / 2`
/// after its start.
fn rim_over_a_bar(gap: f64, lean: f64) -> (Body, Body) {
    let s = FRAC_1_SQRT_2;
    let out = Vector3::new(s, 0.0, -s);
    let seam = Vector3::new(0.0, lean.cos(), 0.0) + out * lean.sin();
    let place = frame(
        p(0.0, 0.0, 8.0 + gap) - out * 2.0,
        Vector3::new(s, 0.0, s),
        seam,
    );
    pair(&bar_below(&Moved(None)), &round(2.0, 4.0, &place))
}

/// One new vertex within the tolerance of both edges that it is on, the same
/// whichever operand is first.
fn assert_one_crossing(a: &Body, b: &Body, at: Point3, what: &str) {
    let vertices = found(a, b);
    assert_eq!(vertices.len(), 1, "{what}");
    let vertex = &vertices[0];
    assert!((vertex.position - at).length() < 1.5 * T, "{what}");
    assert_eq!((vertex.edges.len(), vertex.faces.len()), (2, 4), "{what}");
    assert_eq!(vertex.tolerance, None, "{what}");
    assert!(vertex.old.is_empty(), "{what}");
    for on in &vertex.edges {
        let body = [a, b][side_of(on.side)];
        let curve = body.edges().get(on.edge).unwrap().curve();
        let there = curve.evaluate(on.parameter).unwrap();
        assert!((there - vertex.position).length() < T, "{what}");
    }
    assert_eq!(positions(&vertices), positions(&found(b, a)), "{what}");
}

#[test]
fn edges_that_pass_less_than_a_tolerance_apart_make_one_vertex_on_both() {
    for gap in [0.0, 0.3 * T, 0.75 * T, 0.9 * T, just_under()] {
        let (a, b) = crossed_bars(&Moved(None), gap);
        assert_one_crossing(&a, &b, p(0.0, 0.0, 8.0), &format!("{gap}"));
    }
    for moved in some_places() {
        for gap in [0.75 * T, 0.9 * T] {
            let (a, b) = crossed_bars(&moved, gap);
            let at = moved.at([0.0, 0.0, 8.0]);
            assert_one_crossing(&a, &b, at, &format!("turned {gap}"));
        }
    }
    for gap in apart() {
        let (a, b) = crossed_bars(&Moved(None), gap);
        assert!(found(&a, &b).is_empty(), "{gap}");
        assert!(found(&b, &a).is_empty(), "{gap}");
    }
}

#[test]
fn a_rim_that_passes_less_than_a_tolerance_over_an_edge_makes_one_vertex_on_both() {
    // The seam is off level, so that the lowest point is at no round angle.
    for gap in [0.75 * T, 0.9 * T] {
        let (a, b) = rim_over_a_bar(gap, 0.3);
        assert_one_crossing(&a, &b, p(0.0, 0.0, 8.0), &format!("{gap}"));
    }
    let (a, b) = rim_over_a_bar(1.5 * T, 0.3);
    assert!(found(&a, &b).is_empty());
}

#[test]
fn a_rim_that_passes_an_edge_next_to_its_seam_is_not_missed() {
    // In the last part of its turn, then in the first. The vertex at the drum's
    // seam is so near that the pass is refused by the guard band.
    for off in [0.04, 0.01, -0.01, -0.04] {
        for gap in [0.75 * T, 0.9 * T] {
            let (a, b) = rim_over_a_bar(gap, FRAC_PI_2 + off);
            for (a, b) in [(&a, &b), (&b, &a)] {
                let fault = refused(a, b);
                assert!(
                    matches!(fault, BooleanFault::GuardBandViolation { .. }),
                    "{off} {gap}: {fault:?}"
                );
            }
        }
    }
}

/// A cube of side 2 that stands on its corner number `corner`, `gap` over the
/// middle of the top of the cube of side 8, or, with `up` -1, inside the cube
/// and as far under it.
fn on_corner(corner: usize, up: f64, gap: f64) -> (Body, Body, Point3) {
    let (r2, r3) = (2.0_f64.sqrt(), 3.0_f64.sqrt());
    let unit = |x: f64, y: f64, z: f64| {
        Vector3::new(x, y, z * up) * (1.0 / (x * x + y * y + z * z).sqrt())
    };
    // Three sides of a corner, right-handed where `up` is 1.
    let mut sides = [
        unit(2.0, 0.0, r2),
        unit(-r2, r3 * r2, 2.0),
        unit(-1.0, -r3, r2),
    ];
    // Each side of the block leaves the corner along its axis or against it.
    let signs = [0, 1, 2].map(|k| if corner >> k & 1 == 0 { 1.0 } else { -1.0 });
    if signs.iter().product::<f64>() * up < 0.0 {
        sides.swap(0, 1);
    }
    let axes = [0, 1, 2].map(|k| sides[k] * signs[k]);
    let at = p(4.0, 4.0, 8.0 + up * gap);
    let origin = [0, 1, 2].iter().fold(at, |origin, &k| {
        if corner >> k & 1 == 0 {
            origin
        } else {
            origin - axes[k] * 2.0
        }
    });
    let place = frame(origin, axes[2], axes[0]);
    let other = block([2.0; 3], &place, tolerance()).unwrap().body;
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &other);
    (a, b, at)
}

#[test]
fn any_corner_on_a_face_from_either_side_is_one_new_vertex() {
    for corner in 0..8 {
        for up in [1.0, -1.0] {
            for gap in [0.0, T / 2.0] {
                let what = format!("{corner} {up} {gap}");
                let (a, b, at) = on_corner(corner, up, gap);
                let vertices = found(&a, &b);
                assert_eq!(vertices.len(), 1, "{what}");
                let vertex = &vertices[0];
                assert!((vertex.position - at).length() < T / 1024.0, "{what}");
                assert_eq!(vertex.old.len(), 1, "{what}");
                assert_eq!((vertex.edges.len(), vertex.faces.len()), (3, 4), "{what}");
                assert_eq!(vertex.tolerance, None, "{what}");
            }
        }
    }
}

/// Stores `tolerance` on the vertex of `body` at `at`.
fn loosen_vertex(body: &mut Body, at: Point3, tolerance: f64) {
    let (handle, _) = body
        .vertices()
        .iter()
        .find(|(_, v)| v.position() == at)
        .unwrap();
    body.set_vertex_tolerance(handle, Some(tolerance)).unwrap();
}

#[test]
fn an_edge_that_only_a_loose_corner_reaches_is_on_the_vertex() {
    // The second box's upright edge enters the cube through its top, 3 sqrt 2
    // tolerances from the corner.
    let near = 8.0 - 3.0 * T;
    let cube = boxed([0.0; 3], [8.0; 3]);
    let (mut a, b) = pair(&cube, &boxed([6.0, 6.0, 6.0], [near, near, 10.0]));
    let corner = p(8.0, 8.0, 8.0);
    loosen_vertex(&mut a, corner, 8.0 * T);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let vertices = found(a, b);
        let vertex = vertices.iter().find(|v| v.position == corner).unwrap();
        assert_eq!(vertex.old.len(), 1);
        assert_eq!(vertex.edges.len(), 4);
        assert_eq!(vertex.tolerance, Some(8.0 * T));
    }
}

#[test]
fn an_end_within_the_stored_tolerance_of_its_edge_leaves_an_old_vertex_as_it_is() {
    // A small cube that leaves the corner of the cube of side 8 along its
    // diagonal, no edge along a face of it. Its nearest corner is stored on the
    // cube's, 1.5 sqrt 3 tolerances from the ends of its edges, which store 4.
    let out = 8.0 + 1.5 * T;
    let near = p(out, out, out);
    let x = Vector3::new(2.0, 2.0, -1.0) * (1.0 / 3.0);
    let z = Vector3::new(2.0, -1.0, 2.0) * (1.0 / 3.0);
    let small = block([4.0; 3], &frame(near, z, x), tolerance())
        .unwrap()
        .body;
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &small);
    let mut record = b.record().unwrap();
    let corner = record
        .vertices
        .iter_mut()
        .find(|v| (v.position - near).length() < T / 1024.0)
        .unwrap();
    corner.position = p(8.0, 8.0, 8.0);
    let id = corner.id;
    let used: BTreeSet<_> = record
        .halfedges
        .iter()
        .filter(|h| h.origin == id)
        .map(|h| h.edge)
        .collect();
    assert_eq!(used.len(), 3);
    for edge in record.edges.iter_mut().filter(|e| used.contains(&e.id)) {
        edge.tolerance = Some(4.0 * T);
    }
    let b = Body::from_record(&record, IdSource::new(), tolerance()).unwrap();
    b.validate_geometry(tolerance()).unwrap();
    for (a, b) in [(&a, &b), (&b, &a)] {
        let vertices = found(a, b);
        assert_eq!(vertices.len(), 1);
        assert_eq!(vertices[0].position, p(8.0, 8.0, 8.0));
        assert_eq!(vertices[0].old.len(), 2);
        assert_eq!(vertices[0].tolerance, None);
    }
}

#[test]
fn a_point_on_a_vertex_of_a_face_says_which() {
    let near = 8.0 - 3.0 * T;
    let cube = boxed([0.0; 3], [8.0; 3]);
    let (mut a, b) = pair(&cube, &boxed([6.0, 6.0, 6.0], [near, near, 10.0]));
    let corner = p(8.0, 8.0, 8.0);
    loosen_vertex(&mut a, corner, 8.0 * T);
    let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
    let (hits, ..) = meet(&shapes, tolerance(), &mut Vec::new()).unwrap();
    let through = p(near, near, 8.0);
    let hit = hits
        .iter()
        .find(|h| h.side == 1 && (h.at - through).length() < T / 1024.0)
        .unwrap();
    let on = a.vertices().get(hit.corner.unwrap()).unwrap();
    assert_eq!(on.position(), corner);
}

#[test]
fn a_circle_that_touches_a_face_at_its_corner_is_a_tangent_contact() {
    // A drum that leans over the corner of the cube, the lowest point of its
    // bottom rim on the corner itself.
    let axis = Vector3::new(1.0, 2.0, 2.0) * (1.0 / 3.0);
    let down = Vector3::new(0.0, 0.0, -1.0);
    let out = down - axis * axis.dot(down);
    let out = out * (1.0 / out.length());
    let corner = p(8.0, 8.0, 8.0);
    let seam = axis.cross(out) * 0.3_f64.cos() + out * 0.3_f64.sin();
    let drum = round(1.0, 2.0, &frame(corner - out, axis, seam));
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &drum);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let fault = refused(a, b);
        assert!(
            matches!(fault, BooleanFault::TangentContact { .. }),
            "{fault:?}"
        );
    }
}

/// The IDs of the edges of `body` with an end at `at`.
fn edges_at(body: &Body, at: Point3) -> BTreeSet<StableId> {
    let shape = Shape::new(body).unwrap();
    let ends = |bound: &Bound| {
        bound
            .ends
            .iter()
            .any(|&v| body.vertices().get(v).unwrap().position() == at)
    };
    shape
        .edges
        .iter()
        .filter(|(_, bound)| ends(bound))
        .map(|(&id, _)| id)
        .collect()
}

#[test]
fn a_lying_edge_reaches_a_face_at_whichever_end_is_at_a_loose_corner() {
    // A bar flat on the plane of the cube's top, pointing away from one corner
    // and 3 sqrt 2 tolerances from it, to the one side and to the other.
    let off = 3.0 * T;
    for (corner, near, low, high) in [(8.0, 8.0 + off, 8.0 + off, 12.0), (0.0, -off, -4.0, -off)] {
        let cube = boxed([0.0; 3], [8.0; 3]);
        let bar = boxed([low, 8.0 + off, 8.0], [high, 12.0, 10.0]);
        let (mut a, b) = pair(&cube, &bar);
        loosen_vertex(&mut a, p(corner, 8.0, 8.0), 8.0 * T);
        let BooleanFault::EdgeOnFace { edge, .. } = refused(&a, &b) else {
            panic!("not an edge on a face");
        };
        // Of the bar's two level edges that end at the corner, the first.
        let first = edges_at(&b, p(near, 8.0 + off, 8.0))
            .into_iter()
            .next()
            .unwrap();
        assert_eq!(edge, EntityRef::edge(first), "{corner}");
    }
}

#[test]
fn a_lying_edge_that_crosses_another_face_at_a_loose_corner_is_on_the_face() {
    // A bar flat on the plane of the cube's top, its long side 3 sqrt 2
    // tolerances beyond one corner and its ends far from the cube. Only where it
    // crosses the planes of the cube's sides is it on the corner.
    let along = Vector3::new(FRAC_1_SQRT_2, -FRAC_1_SQRT_2, 0.0);
    let off = 8.0 + 3.0 * T;
    let up = Vector3::new(0.0, 0.0, 1.0);
    let place = frame(p(off, off, 8.0) - along * 4.0, up, along);
    let bar = block([8.0, 2.0, 2.0], &place, tolerance()).unwrap().body;
    let (mut a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &bar);
    loosen_vertex(&mut a, p(8.0, 8.0, 8.0), 8.0 * T);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let fault = refused(a, b);
        assert!(
            matches!(fault, BooleanFault::EdgeOnFace { .. }),
            "{fault:?}"
        );
    }
}

#[test]
fn an_edge_in_the_plane_of_a_face_is_judged_by_its_own_points_only() {
    // A hook with one leg down through the top of the cube, and the end of the
    // other on the plane of the top, beside it.
    let corners = [
        [10.0, 8.0],
        [12.0, 8.0],
        [12.0, 12.0],
        [4.0, 12.0],
        [4.0, 6.0],
        [6.0, 6.0],
        [6.0, 10.0],
        [10.0, 10.0],
    ]
    .map(|[x, z]| p(x, 2.0, z));
    let hook = extruded(&corners, Vector3::new(0.0, 2.0, 0.0));
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &hook);
    let through = [[4.0, 2.0], [4.0, 4.0], [6.0, 2.0], [6.0, 4.0]];
    let through = BTreeSet::from(through.map(|[x, y]| key(p(x, y, 8.0))));
    for (a, b) in [(&a, &b), (&b, &a)] {
        assert_eq!(positions(&found(a, b)), through);
    }
}

#[test]
fn an_unsupported_surface_and_a_spent_budget_are_faults_of_the_boolean() {
    let face = EntityRef::face(id(7));
    assert_eq!(
        NewVertexError::from(FacePairError::UnsupportedSurface(face)),
        NewVertexError::Fault(BooleanFault::UnsupportedSurface { face })
    );
    // A spline too long for any parameter to place its crossing.
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let ends = vec![p(0.0, 0.0, -1e15), p(0.0, 0.0, 2e15)];
    let line = NurbsCurve::new(knots, ends, vec![1.0; 2]).unwrap();
    let wide = ParameterRange::new(-10.0, 10.0).unwrap();
    let plane = Plane::new(upright([0.0; 3]), wide, wide, tolerance()).unwrap();
    let spent = intersect_curve_surface(&line, &plane, tolerance()).unwrap_err();
    assert_eq!(
        NewVertexError::from(spent),
        NewVertexError::Fault(BooleanFault::BudgetExceeded {})
    );
}

// --- where edges pass ----------------------------------------------------------

/// A box whose first edge passes 0.74 of a tolerance from the top edge of the
/// cube of side 8 at `x = 8`, at `y = 4`, inside and over it, and crosses the top
/// face 0.93 tolerances in from that edge, 2.7 tolerances further along y.
fn dipping() -> Body {
    // The slope of the edge's run across the cube's edge, and of that run.
    let (across, up, slant) = (0.6, 0.8, 0.2_f64);
    let along = Vector3::new(across * slant, -(1.0 - slant * slant).sqrt(), up * slant);
    let passing = p(8.0 - 0.74 * T * up, 4.0, 8.0 + 0.74 * T * across);
    let level = Vector3::new(0.0, 0.0, 1.0) - along * along.z;
    let level = level * (1.0 / level.length());
    let side = level.cross(along);
    // Two sides of the box, 8 degrees past the upright and 98, so that the
    // cube's edge crosses their planes over a tolerance from the box.
    let turned = |degrees: f64| {
        let angle = degrees.to_radians();
        level * angle.cos() + side * angle.sin()
    };
    let (one, two) = (turned(-8.0), turned(-98.0));
    let upright = if one.cross(along).dot(two) > 0.0 {
        one
    } else {
        two
    };
    let place = frame(passing - along, upright, along);
    block([4.0, 1.0, 1.0], &place, tolerance()).unwrap().body
}

#[test]
fn an_edge_that_crosses_a_face_on_an_edge_has_one_point_there_though_it_passes_nearer() {
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &dipping());
    for (a, b) in [(&a, &b), (&b, &a)] {
        let vertices = found(a, b);
        let near: Vec<_> = vertices
            .iter()
            .filter(|v| (v.position - p(8.0, 4.0, 8.0)).length() < 0.1)
            .collect();
        assert_eq!(near.len(), 1);
        // The crossing of the top face, not where the edges are nearest.
        let crossing = p(8.0 - 0.925 * T, 4.0 + 2.72 * T, 8.0);
        assert!((near[0].position - crossing).length() < T / 16.0);
        assert_eq!(near[0].edges.len(), 2);
    }
}

/// A known limit (docs/enhancements.md): the intersector gives one point for a
/// stretch that stays within the tolerance of a plane, and one off the trimmed
/// face takes a crossing on the face with it.
#[test]
fn a_crossing_is_lost_with_the_point_off_the_face_that_stands_for_it() {
    // A drum whose rim dips half a tolerance under the plane of the cube's top,
    // 5 tolerances past its edge, and is back on it 1/256 of a radian round.
    let (s, c) = 0.5_f64.sin_cos();
    let along = Vector3::new(-s, c, 0.0);
    let drum = |lowest: f64| {
        let low = p(lowest, 4.0, 8.0 - T / 2.0);
        let centre = low + Vector3::new(0.0, 0.0, 64.0);
        let place = frame(centre, Vector3::new(c, s, 0.0), along);
        round(64.0, 4.0, &place)
    };
    // A box on one edge that rises by 1/1000 across that plane, from 0.4
    // tolerances under it, 200 past the cube's edge.
    let lean = |x: f64, z: f64| Vector3::new(x, 0.0, z) * (1.0 / x.hypot(z));
    let up = (lean(0.001, 1.0) + Vector3::new(0.0, 1.0, 0.0)) * FRAC_1_SQRT_2;
    let low = p(8.0 + 200.0 * T, 4.0, 8.0 - 0.4 * T);
    let place = frame(low, up, lean(-1.0, 0.001));
    let ridge = block([4.0, 2.0, 2.0], &place, tolerance()).unwrap().body;

    let round_back = 64.0 * (1.0_f64 / 256.0).sin();
    let cases = [
        (
            drum(8.0 + 5.0 * T),
            p(8.0, 4.009, 8.0),
            p(8.0 + 5.0 * T, 4.0, 8.0) + along * round_back,
        ),
        (ridge, p(8.0, 4.0, 8.0), p(8.0 - 200.0 * T, 4.0, 8.0)),
    ];
    for (other, at, lost) in cases {
        let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &other);
        let crosses = |e: &Edge| {
            let t = parameter_on(e.curve(), lost, tolerance()).unwrap();
            (e.curve().evaluate(t).unwrap() - lost).length() < T / 8.0
        };
        assert!(b.edges().iter().any(|(_, e)| crosses(e)), "{lost:?}");
        for (a, b) in [(&a, &b), (&b, &a)] {
            let vertices = found(a, b);
            assert_eq!(vertices.len(), 1, "{vertices:?}");
            assert!((vertices[0].position - at).length() < 2.0 * T);
        }
    }
    // With its lowest point over the face, the drum is refused.
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &drum(8.0 - 200.0 * T));
    assert!(matches!(
        refused(&a, &b),
        BooleanFault::TangentContact { .. }
    ));
}

#[test]
fn a_crossing_of_two_edges_stands_for_where_they_pass_within_the_guard_band() {
    let (a, b) = pair(&boxed([0.0; 3], [8.0; 3]), &boxed([4.0; 3], [12.0; 3]));
    let shapes = [Shape::new(&a).unwrap(), Shape::new(&b).unwrap()];
    let ids = [0, 1].map(|s| shapes[s].edges.keys().copied().collect::<Vec<_>>());
    let ends = |s: usize| shapes[s].edges[&ids[s][0]].ends;
    let away = |s: usize| {
        let mut vertices = shapes[s].body.vertices().iter();
        vertices.find(|(v, _)| !ends(s).contains(v)).unwrap().0
    };
    let band = tolerance().guard_band();
    for from in [0, 1] {
        let to = 1 - from;
        let stands = |edge: StableId, x: f64, on: Option<StableId>, corner| {
            let hit = Hit {
                side: from,
                edge,
                face: *shapes[to].faces.keys().next().unwrap(),
                parameter: 0.5,
                at: p(x, 0.0, 0.0),
                stored: None,
                on_edge: on.map(|on| (on, 0.25)),
                corner,
            };
            let at = p(0.0, 0.0, 0.0);
            crossed(&shapes, &[hit], (0, ids[0][0]), ids[1][0], at, tolerance())
        };
        let (own, other) = (ids[from][0], Some(ids[to][0]));
        assert!(stands(own, band, other, None), "{from}");
        assert!(!stands(own, band.next_up(), other, None), "{from}");
        for end in ends(to) {
            assert!(stands(own, band, None, Some(end)), "{from}");
            assert!(!stands(own, band.next_up(), None, Some(end)), "{from}");
        }
        assert!(!stands(own, 0.0, None, Some(away(to))), "{from}");
        assert!(!stands(own, 0.0, None, None), "{from}");
        assert!(!stands(own, 0.0, Some(ids[to][1]), None), "{from}");
        assert!(!stands(ids[from][1], 0.0, other, None), "{from}");
    }
}

#[test]
fn the_stored_tolerance_of_either_edge_counts_where_two_edges_pass() {
    // The bars 7 tolerances apart, so that the faces are crossed over 8 from the
    // edges, turned so that the point of the first is the lesser along x.
    let turned = Moved(Some(frame(
        p(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        Vector3::new(0.0, 1.0, 0.0),
    )));
    let (a, mut b) = crossed_bars(&turned, 7.0 * T);
    assert!(found(&a, &b).is_empty());
    loosen(&mut b, turned.at([0.0, 0.0, 8.0 + 7.0 * T]), 8.0 * T);
    for (a, b) in [(&a, &b), (&b, &a)] {
        let vertices = found(a, b);
        assert_eq!(vertices.len(), 1);
        let off = vertices[0].position - turned.at([0.0, 0.0, 8.0]);
        assert!(off.length() < T / 1024.0, "{off:?}");
        assert_eq!(vertices[0].tolerance, None);
    }
}

#[test]
fn an_edge_that_lies_in_a_face_and_passes_a_loose_edge_of_it_is_refused() {
    // A bar flat on the plane of the cube's top, 3 tolerances beside it, with
    // the ends of its near edge far from the cube.
    let near = 8.0 + 3.0 * T;
    let cube = boxed([0.0; 3], [8.0; 3]);
    let (mut a, b) = pair(&cube, &boxed([near, -4.0, 8.0], [12.0, 12.0, 10.0]));
    assert!(found(&a, &b).is_empty());
    loosen(&mut a, p(8.0, 4.0, 8.0), 8.0 * T);
    let BooleanFault::EdgeOnFace { edge, .. } = refused(&b, &a) else {
        panic!("not an edge on a face");
    };
    let of_bar = edges_at(&b, p(near, -4.0, 8.0));
    assert!(
        of_bar.iter().any(|&id| edge == EntityRef::edge(id)),
        "{edge:?}"
    );
}

type Edge3 = dyn geometry::Curve + Send + Sync;

fn segment(from: [f64; 3], to: [f64; 3]) -> Line {
    let [a, b] = [from, to].map(|[x, y, z]| p(x, y, z));
    Line::between(a, b, tolerance()).unwrap()
}

/// The part from `start` to `end` of the circle of radius 5 about `(x, 0, 0)`,
/// its angles counted from 0.05 off the x axis.
fn ring(x: f64, start: f64, end: f64) -> Circle {
    let seam = Vector3::new(0.05_f64.cos(), 0.05_f64.sin(), 0.0);
    let place = frame(p(x, 0.0, 0.0), Vector3::new(0.0, 0.0, 1.0), seam);
    let domain = ParameterRange::new(start, end).unwrap();
    Circle::new(place, 5.0, domain, tolerance()).unwrap()
}

/// The points at which the two curves are said to pass each other.
fn places(one: &Edge3, other: &Edge3) -> Vec<(Point3, Point3)> {
    passes(one, other, tolerance())
        .unwrap()
        .into_iter()
        .map(|(s, t)| (one.evaluate(s).unwrap(), other.evaluate(t).unwrap()))
        .collect()
}

fn assert_passes_at(one: &Edge3, other: &Edge3, at: &[Point3]) {
    let found = places(one, other);
    assert_eq!(found.len(), at.len(), "{found:?}");
    for (&(on_one, on_other), &at) in found.iter().zip(at) {
        assert!((on_one - at).length() < 4.0 * T, "{found:?}");
        assert!((on_one - on_other).length() < T, "{found:?}");
    }
}

#[test]
fn two_lines_pass_only_strictly_within_the_reach() {
    let one = segment([-4.0, 0.0, 8.0], [4.0, 0.0, 8.0]);
    let other = |z: f64| segment([1.0, -4.0, z], [1.0, 4.0, z]);
    assert_passes_at(&one, &other(8.0 + just_under()), &[p(1.0, 0.0, 8.0)]);
    for gap in apart() {
        assert_passes_at(&one, &other(8.0 + gap), &[]);
    }
    // Past the end of one.
    let short = segment([1.0, T, 8.0], [1.0, 4.0, 8.0]);
    assert_passes_at(&one, &short, &[]);
}

#[test]
fn a_circle_passes_a_line_or_a_circle_only_strictly_within_the_reach() {
    let whole = ring(0.0, 0.0, TAU);
    let (near, far) = (T * (1.0 - 1e-6), T * (1.0 + 1e-6));
    let at = p(5.0, 0.0, 0.0);
    for (gap, expected) in [(near, vec![at]), (far, vec![])] {
        let line = segment([5.0 + gap, -8.0, 0.0], [5.0 + gap, 8.0, 0.0]);
        assert_passes_at(&whole, &line, &expected);
        assert_passes_at(&line, &whole, &expected);
        assert_passes_at(&whole, &ring(10.0 + gap, 0.0, TAU), &expected);
    }
}

#[test]
fn a_line_across_a_circle_passes_it_twice_and_an_arc_at_its_end_once() {
    let across = segment([3.0, -8.0, 0.0], [3.0, 8.0, 0.0]);
    let twice = [p(3.0, 4.0, 0.0), p(3.0, -4.0, 0.0)];
    assert_passes_at(&ring(0.0, 0.0, TAU), &across, &twice);
    assert_passes_at(&across, &ring(0.0, 0.0, TAU), &twice);
    // Both places in the first half of the turn.
    let over = segment([-8.0, 3.0, 0.0], [8.0, 3.0, 0.0]);
    let twice_over = [p(4.0, 3.0, 0.0), p(-4.0, 3.0, 0.0)];
    assert_passes_at(&ring(0.0, 0.0, TAU), &over, &twice_over);
    // The arc starts 0.05 round, where the line is nearest to it.
    let arc = ring(0.0, 0.0, 1.0);
    let start = arc.evaluate(0.0).unwrap();
    let beside = segment([start.x, -8.0, T / 2.0], [start.x, start.y, T / 2.0]);
    assert_passes_at(&arc, &beside, &[start]);
    // It ends a radian on, where the line leads away from it.
    let end = arc.evaluate(1.0).unwrap();
    let beyond = segment([end.x, end.y, T / 2.0], [end.x, 8.0, T / 2.0]);
    assert_passes_at(&arc, &beyond, &[end]);
}

#[test]
fn a_circle_passes_a_line_just_before_its_seam_and_just_after() {
    let whole = ring(0.0, 0.0, TAU);
    for turn in [TAU - 0.01, 0.01] {
        let at = whole.evaluate(turn).unwrap();
        let radial = segment(
            [0.9 * at.x, 0.9 * at.y, T / 2.0],
            [1.1 * at.x, 1.1 * at.y, T / 2.0],
        );
        assert_passes_at(&whole, &radial, &[at]);
        assert_passes_at(&radial, &whole, &[at]);
    }
}

/// The search works on 64 parts of a turn. Two places two and a half parts
/// apart are both found, wherever the samples fall between them.
#[test]
fn two_places_a_few_sampled_parts_apart_are_both_found() {
    let part = TAU / 64.0;
    let apart = 2.5 * part;
    let circle = Circle::new(
        upright([0.0; 3]),
        100.0,
        ParameterRange::FULL_TURN,
        tolerance(),
    );
    let circle = circle.unwrap();
    // A chord that crosses the circle half of that each side of `middle`.
    let near = 100.0 * (apart / 2.0).cos();
    for i in 0..16 {
        let middle = part * (10.0 + f64::from(i) / 16.0);
        let (s, c) = middle.sin_cos();
        let at = |t: f64| [near * c - t * s, near * s + t * c, 0.0];
        let chord = segment(at(-30.0), at(30.0));
        assert_eq!(places(&circle, &chord).len(), 2, "{i}");
        assert_eq!(places(&chord, &circle).len(), 2, "{i}");
    }
}

/// A spline has 8 parts for each control point. This one comes within the reach
/// of the line 65 times, every second point of a zigzag, all in the first half
/// of its domain: 64 parts, or one for each point, cannot tell them apart.
#[test]
fn a_spline_of_many_points_is_searched_in_as_many_parts_as_it_needs() {
    let mut points: Vec<Point3> = (0..129)
        .map(|i| {
            let y = if i % 2 == 0 { T / 2.0 } else { 1.0 };
            p(f64::from(i), y, 0.0)
        })
        .collect();
    points.push(p(130.0, 1.0, 0.0));
    let inner = (0..=128).map(f64::from);
    let knots: Vec<f64> = [0.0].into_iter().chain(inner).chain([256.0; 2]).collect();
    let knots = KnotVector::new(1, knots).unwrap();
    let zigzag = NurbsCurve::new(knots, points, vec![1.0; 130]).unwrap();
    let line = segment([-1.0, 0.0, 0.0], [131.0, 0.0, 0.0]);
    for found in [places(&zigzag, &line), places(&line, &zigzag)] {
        // Two samples as near each other can find one place twice.
        let at: BTreeSet<i64> = found.iter().map(|(one, _)| one.x.round() as i64).collect();
        assert_eq!(at, (0..65).map(|i| 2 * i).collect());
    }
}

#[test]
fn a_spline_passes_a_line_at_its_apex_whichever_is_first() {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = vec![p(0.0, 0.0, 0.0), p(2.0, 4.0, 0.0), p(4.0, 0.0, 0.0)];
    let parabola = NurbsCurve::new(knots, poles, vec![1.0; 3]).unwrap();
    let line = segment([-1.0, 2.0 + T / 2.0, 0.0], [5.0, 2.0 + T / 2.0, 0.0]);
    let apex = p(2.0, 2.0, 0.0);
    let found = places(&line, &parabola);
    assert_eq!(found.len(), 1);
    assert!((found[0].0 - p(2.0, 2.0 + T / 2.0, 0.0)).length() < T);
    assert!((found[0].1 - apex).length() < T);
    assert_passes_at(&parabola, &line, &[apex]);
}

// --- a slanted end and the plane that halves its ellipse ---------------------

/// The drum of `radius` and `height` from `centre`, its axis along `axis` and
/// its seam toward `seam`, and the slanted cylinder of the `locate_in_solid`
/// tests, both placed by `frame`.
fn with_the_slanted_end(
    (radius, height): (f64, f64),
    [centre, axis, seam]: [[f64; 3]; 3],
    place: &Frame,
) -> (Body, Body) {
    let [x, y, z] = centre;
    let [axis, seam] = [axis, seam].map(|[x, y, z]| Vector3::new(x, y, z));
    let drum = round(radius, height, &frame(p(x, y, z), axis, seam));
    let (mut a, mut b) = pair(&slanted(), &drum);
    let moved = RigidTransform::new(*place);
    a.transform(&moved, tolerance()).unwrap();
    b.transform(&moved, tolerance()).unwrap();
    (a, b)
}

/// The new vertices are at `expected`, placed by `frame`, in either order.
fn assert_vertices_at((a, b): &(Body, Body), expected: &[[f64; 3]], place: &Frame, what: &str) {
    let moved = RigidTransform::new(*place);
    let expected: Vec<Point3> = expected
        .iter()
        .map(|&[x, y, z]| moved.apply_point(p(x, y, z)).unwrap())
        .collect();
    for (a, b) in [(a, b), (b, a)] {
        let vertices =
            new_vertices(a, b, tolerance()).unwrap_or_else(|error| panic!("{what}: {error:?}"));
        assert_eq!(vertices.len(), expected.len(), "{what}: {vertices:?}");
        for &at in &expected {
            let near = |v: &&NewVertex| (v.position - at).length() < 1e-9;
            assert_eq!(vertices.iter().filter(near).count(), 1, "{what}: {at:?}");
        }
    }
}

/// The 24 turns that keep the axes on the axes, so that the plane that halves
/// the ellipse stays a plane of whole coordinates.
fn quarter_turns() -> impl Iterator<Item = (usize, Frame)> {
    (0..24).map(|turn| (turn, quarter_turn(turn, [3, -2, 5]).unwrap()))
}

/// Where a drum of radius 2 about the line through `(cx, 0, cz)` along y, on
/// the side `side` of the plane `y = 0`, meets the slanted cylinder: the end of
/// each crosses the other at the two `x` where the drum's circle meets the line
/// `z = 6 + 0.75 x`, and its seam leaves through the side of the cylinder if it
/// is under the slanted end.
fn across_the_slanted_end([cx, cz]: [f64; 2], [s, c]: [f64; 2], side: f64) -> Vec<[f64; 3]> {
    let up = cz - 6.0;
    // (x - cx)^2 + (0.75 x - up)^2 = 4
    let (a, b) = (1.5625, -2.0 * cx - 1.5 * up);
    let root = (b * b - 4.0 * a * (cx * cx + up * up - 4.0)).sqrt();
    let across = |x: f64| side * (9.0 - x * x).sqrt();
    let mut found = Vec::new();
    for x in [(-b - root) / (2.0 * a), (-b + root) / (2.0 * a)] {
        let z = 6.0 + 0.75 * x;
        found.extend([[x, 0.0, z], [x, across(x), z]]);
    }
    let length = s.hypot(c);
    let (x, z) = (cx + 2.0 * s / length, cz + 2.0 * c / length);
    if z < 6.0 + 0.75 * x {
        found.push([x, across(x), z]);
    }
    found
}

#[test]
fn a_drum_that_ends_in_the_mid_plane_of_a_slanted_end_crosses_it() {
    let seams = [
        [0.0, 1.0],
        [1.0, 1.0],
        [1.0, 0.0],
        [0.0, -1.0],
        [-1.0, 0.0],
        [0.3, -0.7],
    ];
    for centre in [[0.0, 6.0], [0.25, 6.5]] {
        for seam in seams {
            for side in [1.0, -1.0] {
                let [cx, cz] = centre;
                let shape = [[cx, 0.0, cz], [0.0, side, 0.0], [seam[0], 0.0, seam[1]]];
                let expected = across_the_slanted_end(centre, seam, side);
                let place = upright([0.0; 3]);
                let bodies = with_the_slanted_end((2.0, 5.0), shape, &place);
                let what = format!("{centre:?} {seam:?} {side}");
                assert_vertices_at(&bodies, &expected, &place, &what);
            }
        }
    }
    // Every turn of the first of them, and places that no axis is kept by.
    let shape = [[0.0, 0.0, 6.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let expected = across_the_slanted_end([0.0, 6.0], [0.0, 1.0], 1.0);
    let general = Placements::new(23, 50.0, tolerance()).map(|mut places| {
        std::iter::from_fn(move || Some(places.general()))
            .take(8)
            .enumerate()
    });
    for (turn, place) in quarter_turns().chain(general.unwrap()) {
        let bodies = with_the_slanted_end((2.0, 5.0), shape, &place);
        assert_vertices_at(&bodies, &expected, &place, &format!("turn {turn}"));
    }
}

#[test]
fn a_drum_that_ends_across_the_slanted_end_through_its_centre_line_crosses_it() {
    // The end lies in the plane x = 0. The side of the drum is met by the
    // cylinder's seam too, and the drum's seam leaves through the slanted end.
    let shape = [[0.0, 0.0, 6.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]];
    let expected = [
        [0.0, 2.0, 6.0],
        [0.0, -2.0, 6.0],
        [8.0 / 3.0, 0.0, 8.0],
        [3.0, 0.0, 8.0],
        [3.0, 0.0, 4.0],
    ];
    for (turn, place) in quarter_turns() {
        let bodies = with_the_slanted_end((2.0, 5.0), shape, &place);
        assert_vertices_at(&bodies, &expected, &place, &format!("turn {turn}"));
    }
}

#[test]
fn an_upright_drum_through_the_slanted_end_crosses_it_on_the_long_axis() {
    let shape = [[0.0, 0.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]];
    for (turn, place) in quarter_turns() {
        let bodies = with_the_slanted_end((1.0, 5.0), shape, &place);
        let what = format!("turn {turn}");
        assert_vertices_at(&bodies, &[[1.0, 0.0, 6.75]], &place, &what);
    }
}

#[test]
fn a_drum_that_ends_just_beside_the_mid_plane_of_a_slanted_end_crosses_it() {
    // At the smallest positive normal number a sample is still taken to be in
    // the plane, and one ulp over it is not.
    let least = f64::MIN_POSITIVE;
    let beside = [least, least.next_up(), 1e-300, 2.0_f64.powi(-20)];
    for y in beside.into_iter().flat_map(|y| [y, -y]) {
        let shape = [[0.0, y, 6.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let mut expected = across_the_slanted_end([0.0, 6.0], [0.0, 1.0], 1.0);
        for point in expected.iter_mut().filter(|point| point[1] == 0.0) {
            point[1] = y;
        }
        let place = upright([0.0; 3]);
        let bodies = with_the_slanted_end((2.0, 5.0), shape, &place);
        assert_vertices_at(&bodies, &expected, &place, &format!("{y:e}"));
    }
}
