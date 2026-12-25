//! Where a point is with respect to a solid (docs/plan.md P5-27).
//!
//! The answers are compared with two oracles that use nothing of `kernel` or
//! `intersect`: what is inside a block or a cylinder, from its sizes and
//! placement (P5-10), and the solid angle that a body covers, from its p-curves
//! and surfaces (P5-9).
//!
//! The tolerance is `2^-17` mm, that of the corpus of hard cases, so that a
//! whole number of millimetres and a tolerance add up exactly.

mod bodies;
mod corpus;
mod off_edges;
mod rays;

use super::*;
use bodies::{Known, inside_out, point_in, shifted, world};
use geometry::{Circle2, Frame, ParameterRange, Point2, Sphere, Vector2, Winding};
use nurbs::{KnotVector, NurbsSurface};
use std::f64::consts::TAU;
use std::sync::Arc;
use test_bodies::measure::{self, OracleError};
use test_bodies::membership::Membership;
use test_bodies::placements::{Placements, Rng};
use test_bodies::{block, cylinder};
use topology::{BodyKind, Corner, EdgeGeometry, IdSource};

const T: f64 = 1.0 / 131_072.0;

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn place(body: &Body, point: Point3) -> PointInSolid {
    locate_in_solid(body, point, tolerance()).unwrap()
}

fn is_on(found: PointInSolid) -> bool {
    !matches!(found, PointInSolid::Inside | PointInSolid::Outside)
}

/// A direction in any octant, not of unit length and never zero.
fn any_direction(rng: &mut Rng) -> Vector3 {
    loop {
        let mut c = || 2.0 * rng.unit() - 1.0;
        let v = Vector3::new(c(), c(), c());
        if (0.01..=1.0).contains(&v.dot(v)) {
            return v;
        }
    }
}

/// Compares an answer with the sizes and placements of the solid's parts.
fn check(known: &Known, point: Point3) -> PointInSolid {
    let found = place(&known.body, point);
    // The band is closed and a coincidence is strict: `<= T.next_down()` is
    // `< T`.
    let expected = known.membership(point, T.next_down());
    let agrees = match expected {
        Membership::Inside => found == PointInSolid::Inside,
        Membership::Outside => found == PointInSolid::Outside,
        Membership::InBand => is_on(found) || !known.band_is_its_own,
    };
    let name = known.name;
    assert!(
        agrees,
        "{name}, {point:?}: found {found:?}, not {expected:?}"
    );
    found
}

fn cube() -> Body {
    block([8.0; 3], &world(), tolerance()).unwrap().body
}

// --- on, at the tolerance ----------------------------------------------------

/// Offsets from the boundary with whether they are within the tolerance.
const NEAR: [(f64, bool); 5] = [
    (0.0, true),
    (0.5 * T, true),
    (T.next_down(), true),
    (T, false),
    (T.next_up(), false),
];

#[test]
fn a_point_less_than_the_tolerance_from_a_face_is_on_it_on_either_side() {
    let body = cube();
    let base = bodies::plane_about(&body, p(4.0, 4.0, 0.0));
    let on = PointInSolid::OnFace(base);
    for (offset, within) in NEAR {
        let expected = |beyond| if within { on } else { beyond };
        let (inside, outside) = (p(3.0, 5.0, offset), p(3.0, 5.0, -offset));
        assert_eq!(place(&body, inside), expected(PointInSolid::Inside));
        assert_eq!(place(&body, outside), expected(PointInSolid::Outside));
    }
}

#[test]
fn a_point_at_the_tolerance_from_a_round_face_is_off_it() {
    let round = cylinder(4.0, 8.0, &world(), tolerance()).unwrap().body;
    // Two ulps of 4, so that every offset is exact.
    let step = 8.0 * f64::EPSILON;
    for (offset, within) in [(0.0, true), (T - step, true), (T, false), (T + step, false)] {
        for (x, beyond) in [
            (-4.0 + offset, PointInSolid::Inside),
            (-4.0 - offset, PointInSolid::Outside),
        ] {
            // On the side away from the seam.
            let found = place(&round, p(x, 0.0, 3.0));
            assert_eq!(is_on(found), within, "{offset:e}: {found:?}");
            assert!(within || found == beyond, "{offset:e}: {found:?}");
        }
    }
}

/// With a tolerance of `5 / 2^20`, a point `3 / 2^20` beside an edge and
/// `4 / 2^20` below it is exactly at the tolerance from it.
#[test]
fn a_point_at_the_tolerance_from_an_edge_or_a_vertex_is_outside() {
    const UNIT: f64 = 1.0 / 1_048_576.0;
    let tolerance = Tolerance::new(5.0 * UNIT, 1e-11).unwrap();
    let body = cube();
    let place = |point| locate_in_solid(&body, point, tolerance).unwrap();
    let edge = |found| matches!(found, PointInSolid::OnEdge(_));
    let vertex = |found| matches!(found, PointInSolid::OnVertex(_));
    let (a, b) = (-3.0 * UNIT, -4.0 * UNIT);
    let outside = PointInSolid::Outside;

    assert_eq!(place(p(5.0, a, b)), outside);
    assert!(edge(place(p(5.0, a, b.next_up()))));
    assert_eq!(place(p(5.0, a, b.next_down())), outside);

    assert_eq!(place(p(a, 0.0, b)), outside);
    assert!(vertex(place(p(a, 0.0, b.next_up()))));
    assert_eq!(place(p(a, 0.0, b.next_down())), outside);
}

#[test]
fn a_vertex_is_named_before_an_edge_and_an_edge_before_a_face() {
    let body = cube();
    let near = 0.25 * T;
    let PointInSolid::OnVertex(vertex) = place(&body, p(near, near, near)) else {
        panic!("not on a vertex")
    };
    let at = body.vertices().get(vertex).unwrap().position();
    assert_eq!(at, p(0.0, 0.0, 0.0));
    let PointInSolid::OnEdge(edge) = place(&body, p(4.0, near, near)) else {
        panic!("not on an edge")
    };
    let bounds = body.edges().get(edge).unwrap().curve().bounding_box();
    assert!(bounds.unwrap().contains(p(4.0, 0.0, 0.0)));
}

/// Two blocks that touch: no valid operand, but every rule of the order shows.
#[test]
fn of_two_of_a_kind_the_one_on_the_face_with_the_lower_id_is_named() {
    let beside = block([8.0; 3], &shifted(&world(), [8.0, 3.0, 2.0]), tolerance());
    let blocks = [cube(), beside.unwrap().body];
    for order in [[0, 1], [1, 0]] {
        let body = bodies::together(order.map(|i| &blocks[i]));
        let first = |at: Point3, wanted: fn(&PointInFace) -> bool| {
            let mut faces = faces_by_id(&body).into_iter();
            let found = |face| (face, locate_in_face(&body, face, at, tolerance()).unwrap());
            faces
                .by_ref()
                .map(found)
                .find(|(_, on)| wanted(on))
                .unwrap()
        };
        // A corner of one block in a face of the other.
        let corner = place(&body, p(8.0, 3.0, 2.0));
        assert!(matches!(corner, PointInSolid::OnVertex(_)), "{corner:?}");
        // An edge of one in a face of the other, and two edges that cross.
        for height in [5.0, 8.0] {
            let at = p(8.0, 3.0, height);
            let (_, on) = first(at, |on| matches!(on, PointInFace::OnEdge(_)));
            let PointInFace::OnEdge(edge) = on else {
                unreachable!()
            };
            assert_eq!(place(&body, at), PointInSolid::OnEdge(edge));
        }
        let at = p(8.0, 5.0, 5.0);
        let (face, _) = first(at, |on| *on == PointInFace::Inside);
        assert_eq!(place(&body, at), PointInSolid::OnFace(face));
    }
}

#[test]
fn a_stored_tolerance_widens_its_edge_and_vertex() {
    let mut body = cube();
    let at_origin = |v: &Vertex| v.position() == p(0.0, 0.0, 0.0);
    let mut vertices = body.vertices().iter();
    let vertex = vertices.find(|(_, v)| at_origin(v)).unwrap().0;
    drop(vertices);
    body.set_vertex_tolerance(vertex, Some(8.0 * T)).unwrap();
    let on = PointInSolid::OnVertex(vertex);
    assert_eq!(place(&body, p(-(8.0 * T).next_down(), 0.0, 0.0)), on);
    assert_eq!(place(&body, p(-8.0 * T, 0.0, 0.0)), PointInSolid::Outside);
}

// --- against the oracles -----------------------------------------------------

fn placements(seed: u64) -> Vec<Frame> {
    let mut near = Placements::new(seed, 40.0, Tolerance::new(1e-9, 1e-11).unwrap()).unwrap();
    let mut far = Placements::new(seed, 40.0, tolerance()).unwrap();
    vec![world(), near.general(), far.general()]
}

#[test]
fn random_points_are_where_the_sizes_and_placements_put_them() {
    let mut rng = Rng::new(27);
    let (mut inside, mut outside) = (0, 0);
    for frame in placements(1) {
        for known in bodies::all(&frame) {
            for _ in 0..200 {
                let mut c = |size: f64| (1.3 * rng.unit() - 0.15) * size;
                let point = point_in(&frame, [c(12.0), c(10.0), c(8.0)]);
                match check(&known, point) {
                    PointInSolid::Inside => inside += 1,
                    PointInSolid::Outside => outside += 1,
                    _ => {}
                }
            }
        }
    }
    assert!(inside > 1000 && outside > 1000, "{inside} {outside}");
}

#[test]
fn random_points_are_inside_where_the_solid_angle_is_the_whole_sphere() {
    let mut rng = Rng::new(72);
    let frame = placements(2)[1];
    let mut asked = 0;
    for known in bodies::all(&frame) {
        for _ in 0..10 {
            let mut c = |size: f64| (1.3 * rng.unit() - 0.15) * size;
            let point = point_in(&frame, [c(12.0), c(10.0), c(8.0)]);
            // The oracle needs a point that is clear of the boundary.
            if known.membership(point, 0.1) == Membership::InBand {
                continue;
            }
            let expected = match measure::contains(&known.body, &point) {
                Ok(true) => PointInSolid::Inside,
                Ok(false) => PointInSolid::Outside,
                // As near to two places of a round face.
                Err(OracleError::Ambiguous) => continue,
                Err(e) => panic!("{}, {point:?}: {e}", known.name),
            };
            assert_eq!(
                place(&known.body, point),
                expected,
                "{} {point:?}",
                known.name
            );
            asked += 1;
        }
    }
    assert!(asked > 40, "{asked}");
}

/// How far from the boundary the points beside it are, in tolerances. Exactly 1
/// is for the tests above: a general placement rounds.
///
/// With enough other seeds a point just under the tolerance over a round face,
/// beside its rim, is found off it (docs/enhancements.md).
const BESIDE: [f64; 6] = [0.0, 0.5, 0.999, 1.001, 2.0, 100.0];

#[test]
fn points_beside_every_edge_and_vertex_are_told_apart() {
    let mut rng = Rng::new(9);
    let (mut on, mut off) = (0, 0);
    for frame in placements(3) {
        for known in bodies::all(&frame) {
            for (_, edge) in known.body.edges().iter() {
                let domain = edge.curve().domain();
                for along in [0.0, 0.3, 0.5, 1.0] {
                    let at = domain.start() + along * domain.length();
                    let from = edge.curve().evaluate(at.min(domain.end())).unwrap();
                    for offset in BESIDE {
                        let way = any_direction(&mut rng).normalized().unwrap();
                        let found = check(&known, from + way * (offset * T));
                        *(if is_on(found) { &mut on } else { &mut off }) += 1;
                    }
                }
            }
        }
    }
    assert!(on > 1000 && off > 1000, "{on} {off}");
}

#[test]
fn points_beside_every_face_are_told_apart() {
    let mut rng = Rng::new(10);
    let mut per_face = std::collections::BTreeMap::new();
    for frame in placements(4) {
        for known in bodies::all(&frame) {
            for (handle, face) in known.body.faces().iter() {
                let surface = face.surface();
                for _ in 0..12 {
                    let mut pick =
                        |range: ParameterRange| range.start() + rng.unit() * range.length();
                    let (u, v) = (pick(surface.u_domain()), pick(surface.v_domain()));
                    let (from, up) = (surface.evaluate(u, v), surface.normal(u, v));
                    let (from, up) = (from.unwrap(), up.unwrap());
                    for offset in BESIDE {
                        for way in [1.0, -1.0] {
                            let found = check(&known, from + up * (way * offset * T));
                            if found == PointInSolid::OnFace(handle) {
                                let id = known.body.faces().id(handle).unwrap();
                                *per_face.entry((known.name, id)).or_insert(0) += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    let faces: usize = bodies::all(&world())
        .iter()
        .map(|known| known.body.faces().len())
        .sum();
    assert_eq!(per_face.len(), faces, "a face was never hit");
}

#[test]
fn a_solid_turned_inside_out_has_the_same_inside() {
    let mut rng = Rng::new(5);
    for known in bodies::all(&world()) {
        let turned = Known {
            body: inside_out(known.body),
            ..known
        };
        for _ in 0..100 {
            let mut c = |size: f64| (1.3 * rng.unit() - 0.15) * size;
            check(&turned, p(c(12.0), c(10.0), c(8.0)));
        }
    }
}

/// An edge that is an ellipse and a p-curve that is not a line: what a boolean
/// makes of a cylinder and a plane at an angle.
#[test]
fn a_cylinder_cut_at_an_angle_has_the_points_of_its_closed_form() {
    let body = bodies::slanted();
    let mut rng = Rng::new(6);
    let (mut inside, mut outside) = (0, 0);
    for k in 0..1500 {
        let mut c = |low: f64, high: f64| low + (high - low) * rng.unit();
        // Every fifth point is on the plane of symmetry, where two places of
        // the ellipse are as near. Within 4 tolerances of the end itself that
        // is an error (docs/enhancements.md).
        let y = if k % 5 == 0 { 0.0 } else { c(-3.5, 3.5) };
        let point = p(c(-3.5, 3.5), y, c(-0.5, 9.0));
        let Some(expected) = bodies::is_in_slanted(point, 4.0 * T) else {
            continue;
        };
        let (count, expected) = if expected {
            (&mut inside, PointInSolid::Inside)
        } else {
            (&mut outside, PointInSolid::Outside)
        };
        *count += 1;
        assert_eq!(place(&body, point), expected, "{point:?}");
    }
    assert!(inside > 400 && outside > 400, "{inside} {outside}");
}

// --- what is refused, and what needs no ray ----------------------------------

#[test]
fn a_point_clear_of_the_box_of_the_solid_is_outside_however_far() {
    let body = cube();
    for far in [9.0, 1e3, 1e9, 1e200, f64::MAX] {
        for point in [p(far, 4.0, 4.0), p(4.0, -far, 4.0), p(-far, far, -far)] {
            assert_eq!(place(&body, point), PointInSolid::Outside, "{far:e}");
        }
    }
}

/// 524 m away, about as far as a body may be at this tolerance.
#[test]
fn a_solid_far_away_is_told_apart_until_rounding_is_near_the_tolerance() {
    let at = shifted(&world(), [2.0_f64.powi(19); 3]);
    let body = block([8.0; 3], &at, tolerance()).unwrap().body;
    let middle = point_in(&at, [4.0; 3]);
    assert_eq!(place(&body, middle), PointInSolid::Inside);
    let beyond = middle + Vector3::new(4.0 + 2.0 * T, 0.0, 0.0);
    assert_eq!(place(&body, beyond), PointInSolid::Outside);
    // 64 ulps there are 2^-27 mm.
    let fine = |exponent: i32| Tolerance::new(2.0_f64.powi(exponent), 1e-11).unwrap();
    let located = |exponent| locate_in_solid(&body, middle, fine(exponent));
    assert_eq!(located(-22), Ok(PointInSolid::Inside));
    assert_eq!(located(-28), Err(PointInSolidError::BudgetExceeded));
}

#[test]
fn a_body_with_no_faces_has_no_inside() {
    let empty = Body::new(IdSource::new());
    assert_eq!(place(&empty, p(0.0, 0.0, 0.0)), PointInSolid::Outside);
}

#[test]
fn a_point_that_is_not_finite_and_a_sheet_are_refused() {
    let mut body = cube();
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for point in [p(bad, 0.0, 0.0), p(0.0, bad, 0.0), p(0.0, 0.0, bad)] {
            let refused = locate_in_solid(&body, point, tolerance());
            let expected = PointInSolidError::Locate(LocateError::NonFinitePoint);
            assert_eq!(refused, Err(expected));
        }
    }
    body.set_kind(BodyKind::Sheet);
    let refused = locate_in_solid(&body, p(4.0, 4.0, 4.0), tolerance());
    assert_eq!(refused, Err(PointInSolidError::NotASolid));
}

/// The cube with a face on a sphere of its own shell, bounded by one vertex.
fn cube_and_sphere(centre: Point3, radius: f64) -> (Body, EntityRef) {
    let mut body = cube();
    let named = add_sphere(&mut body, centre, radius);
    (body, named)
}

fn add_sphere(body: &mut Body, centre: Point3, radius: f64) -> EntityRef {
    let quarter = TAU / 4.0;
    let from = Frame::new(
        centre,
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    );
    let up = ParameterRange::new(-quarter, quarter).unwrap();
    let turn = ParameterRange::FULL_TURN;
    let sphere = Sphere::new(from.unwrap(), radius, turn, up, tolerance()).unwrap();
    let start = centre + Vector3::new(radius, 0.0, 0.0);
    let bound = body.make_vertex_face_shell(start, Arc::new(sphere));
    let face = body.loops().get(bound.unwrap()).unwrap().face();
    EntityRef::face(body.faces().id(face).unwrap())
}

/// A small sphere on each ray but `free`, in the opposite order of the list.
#[test]
fn a_face_of_another_kind_stops_the_rays_that_reach_it_and_no_others() {
    let middle = p(4.0, 4.0, 4.0);
    for free in [Some(0), Some(23), None] {
        let mut body = cube();
        let mut first = None;
        for i in (0..DIRECTIONS.len()).rev().filter(|&i| Some(i) != free) {
            let [x, y, z] = DIRECTIONS[i];
            let way = Vector3::new(x, y, z).normalized().unwrap();
            first = Some(add_sphere(&mut body, middle + way * 40.0, 1.0));
        }
        let expected = match free {
            Some(_) => Ok(PointInSolid::Inside),
            None => Err(PointInSolidError::UnsupportedSurface(first.unwrap())),
        };
        assert_eq!(locate_in_solid(&body, middle, tolerance()), expected);
    }
}

#[test]
fn a_face_of_another_kind_that_every_ray_reaches_is_named() {
    let (body, sphere) = cube_and_sphere(p(4.0, 4.0, 4.0), 100.0);
    let refused = locate_in_solid(&body, p(4.0, 4.0, 4.0), tolerance());
    assert_eq!(refused, Err(PointInSolidError::UnsupportedSurface(sphere)));
}

#[test]
fn a_face_of_another_kind_is_no_matter_if_a_ray_misses_its_box() {
    let (body, _) = cube_and_sphere(p(24.0, 4.0, 4.0), 2.0);
    assert_eq!(place(&body, p(4.0, 4.0, 4.0)), PointInSolid::Inside);
    assert_eq!(place(&body, p(14.0, 4.0, 4.0)), PointInSolid::Outside);
}

/// A disc of radius 2 about (4, 4, 0), as two faces back to back on a flat
/// spline surface.
#[test]
fn a_point_is_found_on_a_face_of_another_kind() {
    let ends = || KnotVector::new(1, vec![0.0, 0.0, 8.0, 8.0]).unwrap();
    let points = [(0.0, 0.0), (0.0, 8.0), (8.0, 0.0), (8.0, 8.0)].map(|(u, v)| p(u, v, 0.0));
    let flat = NurbsSurface::new(ends(), ends(), points.to_vec(), vec![1.0; 4]).unwrap();
    let mut body = Body::new(IdSource::new());
    let start = p(6.0, 4.0, 0.0);
    let bound = body.make_vertex_face_shell(start, Arc::new(flat)).unwrap();
    let turn = ParameterRange::FULL_TURN;
    let rim = Circle::new(shifted(&world(), [4.0, 4.0, 0.0]), 2.0, turn, tolerance()).unwrap();
    let path = Circle2::new(
        Point2::new(4.0, 4.0),
        Vector2::new(2.0, 0.0),
        Winding::CounterClockwise,
        turn,
    );
    let path = Arc::new(path.unwrap());
    let rim = EdgeGeometry {
        curve: Arc::new(rim),
        along: path.clone(),
        against: path,
    };
    let at = Corner::LoneVertex(bound);
    body.make_edge_face(at, at, rim, None).unwrap();

    let first = faces_by_id(&body)[0];
    assert_eq!(place(&body, p(4.5, 3.0, 0.0)), PointInSolid::OnFace(first));
    let beside = place(&body, p(4.0, 6.0, 0.0));
    assert!(matches!(beside, PointInSolid::OnEdge(_)), "{beside:?}");
    assert_eq!(
        place(&body, start),
        PointInSolid::OnVertex(body.vertices().iter().next().unwrap().0)
    );
    let named = EntityRef::face(body.faces().id(first).unwrap());
    let refused = locate_in_solid(&body, p(4.0, 4.0, 2.0 * T), tolerance());
    assert_eq!(refused, Err(PointInSolidError::UnsupportedSurface(named)));
}
