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
mod rays;

use super::*;
use bodies::{Known, inside_out, point_in, world};
use construct::{Profile, ProfileCurve};
use geometry::{Frame, ParameterRange, Sphere};
use std::f64::consts::TAU;
use std::sync::Arc;
use test_bodies::membership::Membership;
use test_bodies::placements::{Placements, Rng};
use test_bodies::{block, cylinder, measure};
use topology::{BodyKind, IdSource};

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
        for _ in 0..25 {
            let mut c = |size: f64| (1.3 * rng.unit() - 0.15) * size;
            let point = point_in(&frame, [c(12.0), c(10.0), c(8.0)]);
            // The oracle needs a point that is clear of the boundary.
            if known.membership(point, 0.1) == Membership::InBand {
                continue;
            }
            let expected = if measure::contains(&known.body, &point).unwrap() {
                PointInSolid::Inside
            } else {
                PointInSolid::Outside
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
    assert!(asked > 100, "{asked}");
}

/// How far from the boundary the points beside it are, in tolerances. Exactly 1
/// is for the tests above: a general placement rounds.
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
        // Every fifth point is on the plane of symmetry, where the two sides of
        // the ellipse are as near: the axis is in it.
        let y = if k % 5 == 0 { 0.0 } else { c(-3.5, 3.5) };
        let point = p(c(-3.5, 3.5), y, c(-0.5, 9.0));
        let Some(expected) = bodies::is_in_slanted(point, 2.0 * T) else {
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
    let mut body = cube();
    let start = centre + Vector3::new(radius, 0.0, 0.0);
    body.make_vertex_face_shell(start, Arc::new(sphere))
        .unwrap();
    let round = |face: &Face| face.surface().as_any().is::<Sphere>();
    let mut faces = body.faces().iter().filter(|(_, face)| round(face));
    let face = faces.next().unwrap().0;
    let named = EntityRef::face(body.faces().id(face).unwrap());
    drop(faces);
    (body, named)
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

#[test]
fn a_point_is_found_on_a_face_of_another_kind() {
    let turned = |x: f64, y: f64| p(x, y, 0.0);
    let corners = [turned(0.0, 0.0), turned(4.0, 0.0), turned(0.0, 4.0)];
    let edge = |i: usize| Line::between(corners[i], corners[(i + 1) % 3], tolerance()).unwrap();
    let outline = (0..3).map(|i| ProfileCurve::Line(edge(i))).collect();
    let profile = Profile::new(outline, vec![], 1e-11, tolerance()).unwrap();
    let up = Vector3::new(0.0, 1.0, 0.0);
    let cone = crate::revolve_solid(&profile, corners[0], up, TAU, tolerance(), IdSource::new());
    let cone = cone.unwrap();
    let body = cone.body();
    let on = place(
        body,
        p(1.0, 2.0, 1.0) + Vector3::new(0.0, 2.0 - 2.0_f64.sqrt(), 0.0),
    );
    let PointInSolid::OnFace(side) = on else {
        panic!("not on the side: {on:?}")
    };
    let named = EntityRef::face(body.faces().id(side).unwrap());
    let refused = locate_in_solid(body, p(0.5, 1.0, 0.25), tolerance());
    assert_eq!(refused, Err(PointInSolidError::UnsupportedSurface(named)));
}
