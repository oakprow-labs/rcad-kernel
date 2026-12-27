//! Which faces can meet (docs/plan.md P5-21).
//!
//! Sizes and tolerances are powers of two or whole numbers, so every box and
//! gap is exact and a test can stand exactly at the tolerance and one ulp each
//! side of it.

use super::*;
use geometry::{Frame, ParameterRange, Sphere};
use std::collections::BTreeSet;
use std::sync::Arc;
use test_bodies::placements::{Placements, Rng};
use test_bodies::{block, cylinder, half_cylinder};
use topology::IdSource;

const T: f64 = 1.0 / 1024.0;

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(
        Point3::new(x, y, z),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tolerance(),
    )
    .unwrap()
}

fn boxed(size: [f64; 3], origin: [f64; 3]) -> Body {
    let [x, y, z] = origin;
    block(size, &at(x, y, z), tolerance()).unwrap().body
}

/// A cube of side 8 with a corner at the origin.
fn cube() -> Body {
    boxed([8.0; 3], [0.0; 3])
}

/// A block as wide and high as [`cube`] that starts at `x`. It is only 4 long:
/// for an `x` just over 8 it ends under 16, where `f64` has the same spacing,
/// so its far corners are exact too.
fn beside(x: f64) -> Body {
    boxed([4.0, 8.0, 8.0], [x, 0.0, 0.0])
}

fn count(first: &Body, second: &Body) -> usize {
    faces_that_can_meet(first, second, tolerance())
        .unwrap()
        .len()
}

fn extent(low: [f64; 3], high: [f64; 3], tolerance: f64) -> Extent {
    let point = |[x, y, z]: [f64; 3]| Point3::new(x, y, z);
    Extent {
        bounds: BoundingBox::from_corners(point(low), point(high)).unwrap(),
        tolerance,
    }
}

fn curved_face(body: &Body) -> Handle<Face> {
    let on_cylinder = |face: &Face| face.surface().as_any().is::<Cylinder>();
    let mut faces = body.faces().iter().filter(|(_, face)| on_cylinder(face));
    faces.next().unwrap().0
}

#[test]
fn boxes_exactly_the_tolerance_apart_can_meet_on_every_axis_and_side() {
    for axis in 0..3 {
        for (gap, expected) in [
            (0.0, true),
            (T.next_down(), true),
            (T, true),
            (T.next_up(), false),
        ] {
            let a = extent([-1.0; 3], [0.0; 3], T);
            let mut low = [-1.0; 3];
            let mut high = [1.0; 3];
            low[axis] = gap;
            high[axis] = 2.0;
            let b = extent(low, high, T);
            assert_eq!(a.can_meet(&b), expected, "axis {axis}, gap {gap:e}");
            assert_eq!(b.can_meet(&a), expected, "axis {axis}, gap {gap:e}");
            let expected = if expected { vec![(0, 0)] } else { vec![] };
            assert_eq!(close_pairs(&[a], &[b]), expected);
            assert_eq!(close_pairs(&[b], &[a]), expected);
        }
    }
}

#[test]
fn a_ray_reaches_a_box_at_most_the_tolerance_beside_it() {
    let start = Point3::new(0.0, 0.0, 0.0);
    let ways = [[8.0, 0.0, 0.0], [0.0, 8.0, 0.0], [0.0, 0.0, 8.0]];
    for (axis, way) in ways.into_iter().enumerate() {
        for sign in [1.0, -1.0] {
            let along = Vector3::new(way[0], way[1], way[2]) * sign;
            for (gap, reached) in [
                (0.0, true),
                (T.next_down(), true),
                (T, true),
                (T.next_up(), false),
            ] {
                // Ahead of the ray, and the gap off it on the next axis.
                let (mut low, mut high) = ([-1.0; 3], [1.0; 3]);
                (low[axis], high[axis]) = (8.0, 9.0);
                if sign < 0.0 {
                    (low[axis], high[axis]) = (-9.0, -8.0);
                }
                let beside = (axis + 1) % 3;
                (low[beside], high[beside]) = (gap, gap + 1.0);
                let ahead = extent(low, high, T);
                assert_eq!(ahead.is_reached_by(start, along), reached, "{gap:e}");
                (low[beside], high[beside]) = (-gap - 1.0, -gap);
                let ahead = extent(low, high, T);
                assert_eq!(ahead.is_reached_by(start, along), reached, "{gap:e}");
                // Behind it, the ray only starts near.
                assert!(!ahead.is_reached_by(start, along * -1.0));
            }
        }
    }
}

#[test]
fn a_slanted_ray_reaches_a_box_through_all_three_slabs_at_once() {
    let unit = extent([0.0; 3], [1.0; 3], T);
    let from = Point3::new(-1.0, 0.5, 0.5);
    for (rise, reached) in [
        (0.0, true),
        (0.5, true),
        (0.5 + 2.0 * T, false),
        (4.0, false),
    ] {
        for sign in [1.0, -1.0] {
            let along = Vector3::new(1.0, 0.25, sign * rise);
            assert_eq!(unit.is_reached_by(from, along), reached, "{rise}");
        }
    }
    let within = Point3::new(0.5, 0.5, 0.5);
    assert!(unit.is_reached_by(within, Vector3::new(-1.0, 2.0, -3.0)));
}

#[test]
fn two_boxes_are_judged_at_the_larger_tolerance_not_the_sum() {
    let tight = extent([-1.0; 3], [0.0; 3], T);
    for (gap, expected) in [(4.0 * T, true), ((4.0 * T).next_up(), false)] {
        let loose = extent([gap, 0.0, 0.0], [1.0; 3], 4.0 * T);
        assert_eq!(tight.can_meet(&loose), expected);
        assert_eq!(loose.can_meet(&tight), expected);
    }
}

#[test]
fn the_sweep_finds_the_pairs_that_brute_force_does() {
    let mut rng = Rng::new(21);
    let mut whole = |n: u64| i32::try_from(rng.below(n)).unwrap();
    let (mut met, mut at_the_limit) = (0, 0);
    for _ in 0..500 {
        let mut side = |n: u64| -> Vec<([i32; 3], [i32; 3], i32)> {
            (0..whole(n))
                .map(|_| {
                    let low = [whole(24), whole(24), whole(24)];
                    let high = low.map(|c| c + whole(8));
                    (low, high, 1 + whole(3))
                })
                .collect()
        };
        let (first, second) = (side(12), side(12));
        let mut expected = Vec::new();
        for (i, a) in first.iter().enumerate() {
            for (j, b) in second.iter().enumerate() {
                let gap = (0..3)
                    .map(|k| (b.0[k] - a.1[k]).max(a.0[k] - b.1[k]))
                    .max()
                    .unwrap();
                let reach = a.2.max(b.2);
                if gap <= reach {
                    expected.push((i, j));
                }
                at_the_limit += usize::from(gap == reach);
            }
        }
        met += expected.len();
        let extents = |side: &[([i32; 3], [i32; 3], i32)]| -> Vec<Extent> {
            side.iter()
                .map(|&(low, high, t)| extent(low.map(f64::from), high.map(f64::from), t.into()))
                .collect()
        };
        assert_eq!(close_pairs(&extents(&first), &extents(&second)), expected);
    }
    assert!(met > 100 && at_the_limit > 100, "{met} {at_the_limit}");
}

/// Each box is grown by one tolerance, and the grown boxes may be one apart,
/// so two flat ends can meet up to three tolerances apart. Then the five faces
/// of each block that reach the gap pair up, less the four pairs of sides that
/// are 8 apart.
#[test]
fn two_blocks_can_meet_until_their_grown_boxes_are_the_tolerance_apart() {
    let limit = 8.0 + 3.0 * T;
    for (x, expected) in [
        (8.0, 21),
        (limit.next_down(), 21),
        (limit, 21),
        (limit.next_up(), 0),
    ] {
        assert_eq!(count(&cube(), &beside(x)), expected, "x = {x}");
        assert_eq!(count(&beside(x), &cube()), expected, "x = {x}");
    }
}

/// With `8 T` stored, the loose faces are grown by `8 T`, the others by `T`,
/// and the grown boxes may be `8 T` apart. The end face of the first cube
/// pairs with five faces, and each other loose face with four.
#[test]
fn a_stored_tolerance_reaches_the_faces_of_its_edge_or_vertex_only() {
    let limit = 8.0 + 17.0 * T;
    let end = |p: Point3| p.x == 8.0;

    let mut by_edge = cube();
    let on_end = |edge: &topology::Edge| {
        let bounds = edge.curve().bounding_box().unwrap();
        end(bounds.min()) && end(bounds.max())
    };
    let found = by_edge.edges().iter().find(|(_, e)| on_end(e)).unwrap().0;
    by_edge.set_edge_tolerance(found, Some(8.0 * T)).unwrap();

    let mut by_vertex = cube();
    let mut vertices = by_vertex.vertices().iter();
    let found = vertices.find(|(_, v)| end(v.position())).unwrap().0;
    drop(vertices);
    by_vertex
        .set_vertex_tolerance(found, Some(8.0 * T))
        .unwrap();

    for (body, expected) in [(by_edge, 9), (by_vertex, 13)] {
        assert_eq!(count(&body, &beside(limit)), expected);
        assert_eq!(count(&beside(limit), &body), expected);
        assert_eq!(count(&body, &beside(limit.next_up())), 0);
    }
}

#[test]
fn a_stored_tolerance_under_the_operations_has_no_effect() {
    let mut body = cube();
    let vertices: Vec<_> = body.vertices().iter().map(|(h, _)| h).collect();
    for vertex in vertices {
        body.set_vertex_tolerance(vertex, Some(T / 2.0)).unwrap();
    }
    assert_eq!(count(&body, &beside(8.0 + 3.0 * T)), 21);
}

/// The faces of a block in whole numbers, as flat boxes.
fn flat_faces(low: [i32; 3], size: [i32; 3]) -> Vec<([i32; 3], [i32; 3])> {
    let high = [0, 1, 2].map(|k| low[k] + size[k]);
    (0..3)
        .flat_map(|axis| {
            let (mut top, mut base) = (low, high);
            top[axis] = high[axis];
            base[axis] = low[axis];
            [(low, base), (top, high)]
        })
        .collect()
}

#[test]
fn blocks_give_the_pairs_of_faces_that_touch_in_whole_numbers() {
    let mut rng = Rng::new(5);
    let mut whole = |n: u64| i32::try_from(rng.below(n)).unwrap();
    let mut some = 0;
    for _ in 0..200 {
        let mut block = || {
            let low = [whole(8), whole(8), whole(8)];
            (low, [1 + whole(6), 1 + whole(6), 1 + whole(6)])
        };
        let (a, b) = (block(), block());
        let touch = |p: &([i32; 3], [i32; 3]), q: &([i32; 3], [i32; 3])| {
            (0..3).all(|k| p.0[k] <= q.1[k] && q.0[k] <= p.1[k])
        };
        let others = flat_faces(b.0, b.1);
        let expected = flat_faces(a.0, a.1)
            .iter()
            .map(|p| others.iter().filter(|q| touch(p, q)).count())
            .sum::<usize>();
        let body =
            |(low, size): ([i32; 3], [i32; 3])| boxed(size.map(f64::from), low.map(f64::from));
        assert_eq!(count(&body(a), &body(b)), expected, "{a:?} {b:?}");
        some += usize::from(expected > 0);
    }
    assert!(some > 50, "{some}");
}

#[test]
fn a_pin_through_the_middle_of_a_face_can_meet_it() {
    let plate = boxed([64.0, 64.0, 4.0], [0.0; 3]);
    let pin = boxed([1.0, 1.0, 16.0], [32.0, 32.0, -8.0]);
    // Its four sides with the plate's top and base; its ends are clear.
    assert_eq!(count(&plate, &pin), 8);
}

/// A cap's plane reaches twice the radius from its centre.
#[test]
fn a_block_near_a_caps_plane_but_past_the_cap_does_not_meet_it() {
    let round = cylinder(4.0, 8.0, &at(0.0, 0.0, 0.0), tolerance())
        .unwrap()
        .body;
    assert_eq!(count(&round, &boxed([1.0; 3], [5.0, 0.0, 7.5])), 0);
    assert!(count(&round, &boxed([1.0; 3], [3.5, 0.0, 7.5])) > 0);
}

#[test]
fn the_box_of_half_a_cylinder_is_its_own_and_not_the_whole_ones() {
    let half = half_cylinder(4.0, 8.0, &at(0.0, 0.0, 0.0), tolerance())
        .unwrap()
        .body;
    let found = extent_of(&half, curved_face(&half), tolerance()).unwrap();
    let expected = extent([-4.0 - T, -T, -T], [4.0 + T, 4.0 + T, 8.0 + T], T);
    let near = |a: Point3, b: Point3| (a - b).length() < 1e-12;
    assert!(near(found.bounds.min(), expected.bounds.min()), "{found:?}");
    assert!(near(found.bounds.max(), expected.bounds.max()), "{found:?}");
    assert_eq!(found.tolerance, T);
}

#[test]
fn a_curved_face_is_inside_its_box_wherever_it_is_placed() {
    let mut placements = Placements::new(21, 16.0, tolerance()).unwrap();
    for _ in 0..50 {
        let frame = placements.general();
        for body in [
            cylinder(4.0, 8.0, &frame, tolerance()).unwrap().body,
            half_cylinder(4.0, 8.0, &frame, tolerance()).unwrap().body,
        ] {
            let face = curved_face(&body);
            let bounds = extent_of(&body, face, tolerance()).unwrap().bounds;
            // These faces cover their surface's whole domain.
            let surface = body.faces().get(face).unwrap().surface();
            let step = |range: ParameterRange, i: u32| {
                range.start() + (range.end() - range.start()) * f64::from(i) / 32.0
            };
            for i in 0..=32 {
                for j in 0..=32 {
                    let (u, v) = (step(surface.u_domain(), i), step(surface.v_domain(), j));
                    assert!(bounds.contains(surface.evaluate(u, v).unwrap()));
                }
            }
        }
    }
}

#[test]
fn the_pairs_are_in_the_order_of_their_ids_without_repeats() {
    let (first, second) = (cube(), beside(8.0));
    let ids: Vec<_> = faces_that_can_meet(&first, &second, tolerance())
        .unwrap()
        .into_iter()
        .map(|(a, b)| (first.faces().id(a).unwrap(), second.faces().id(b).unwrap()))
        .collect();
    let sorted: Vec<_> = ids
        .iter()
        .copied()
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    assert_eq!(ids, sorted);
}

#[test]
fn a_face_bounded_by_a_lone_vertex_is_boxed_by_it() {
    let side = ParameterRange::new(-8.0, 8.0).unwrap();
    let plane = Plane::new(at(0.0, 0.0, 3.0), side, side, tolerance()).unwrap();
    let mut body = Body::new(IdSource::new());
    let point = Point3::new(1.0, 2.0, 3.0);
    body.make_vertex_face_shell(point, Arc::new(plane)).unwrap();
    let face = body.faces().iter().next().unwrap().0;
    let grown = extent([1.0 - T, 2.0 - T, 3.0 - T], [1.0 + T, 2.0 + T, 3.0 + T], T);
    assert_eq!(extent_of(&body, face, tolerance()), Ok(grown));
}

#[test]
fn a_face_on_another_surface_is_refused_by_name_in_either_body() {
    let mut round = Body::new(IdSource::new());
    let quarter = std::f64::consts::FRAC_PI_2;
    let sphere = Sphere::new(
        at(0.0, 0.0, 0.0),
        4.0,
        ParameterRange::FULL_TURN,
        ParameterRange::new(-quarter, quarter).unwrap(),
        tolerance(),
    )
    .unwrap();
    round
        .make_vertex_face_shell(Point3::new(4.0, 0.0, 0.0), Arc::new(sphere))
        .unwrap();
    let face = round.faces().iter().next().unwrap().0;
    let named = EntityRef::face(round.faces().id(face).unwrap());
    let refused = Err(FacePairError::UnsupportedSurface(named));
    assert_eq!(faces_that_can_meet(&round, &cube(), tolerance()), refused);
    assert_eq!(faces_that_can_meet(&cube(), &round, tolerance()), refused);
    // A ray only has to miss it, so its box is that of the whole sphere.
    let whole = extent_on_any_surface(&round, face, tolerance()).unwrap();
    assert!(whole.bounds.contains(Point3::new(0.0, 0.0, -4.0)));
    assert!(whole.bounds.contains(Point3::new(-4.0, 0.0, 0.0)));
}
