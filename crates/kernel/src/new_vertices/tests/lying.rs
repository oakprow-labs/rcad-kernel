//! Edges that lie in the plane of a face and share only points with it, and
//! those that share a stretch.

use super::*;
use geometry::RigidTransform;
use std::f64::consts::FRAC_1_SQRT_2;

/// The two bodies as they are, and both moved to each of eight places.
fn everywhere(a: &Body, b: &Body, check: impl Fn(&Body, &Body, &RigidTransform, &str)) {
    let mut places = Placements::new(29, 50.0, tolerance()).unwrap();
    let turned = (0..8).map(|i| (places.general(), format!("turned {i}")));
    for (place, what) in [(upright([0.0; 3]), "level".to_string())]
        .into_iter()
        .chain(turned)
    {
        let moved = RigidTransform::new(place);
        let (mut a, mut b) = pair(a, b);
        a.transform(&moved, tolerance()).unwrap();
        b.transform(&moved, tolerance()).unwrap();
        check(&a, &b, &moved, &what);
    }
}

/// Both orders give one vertex, at `at`.
fn assert_one_vertex(a: &Body, b: &Body, at: [f64; 3]) {
    everywhere(a, b, |a, b, moved, what| {
        let [x, y, z] = at;
        let at = moved.apply_point(p(x, y, z)).unwrap();
        for (a, b) in [(a, b), (b, a)] {
            let vertices =
                new_vertices(a, b, tolerance()).unwrap_or_else(|error| panic!("{what}: {error:?}"));
            assert_eq!(vertices.len(), 1, "{what}: {vertices:?}");
            let off = (vertices[0].position - at).length();
            assert!(off < 2.0 * T, "{what}: {off}");
        }
    });
}

fn assert_edge_on_face(a: &Body, b: &Body) {
    everywhere(a, b, |a, b, _, what| {
        for (a, b) in [(a, b), (b, a)] {
            let fault = refused(a, b);
            assert!(
                matches!(fault, BooleanFault::EdgeOnFace { .. }),
                "{what}: {fault:?}"
            );
        }
    });
}

fn cube() -> Body {
    boxed([0.0; 3], [8.0; 3])
}

/// A block whose corner is at `corner`, its first side along `x` and its
/// second a quarter turn further round the upright axis.
fn level_block(corner: [f64; 3], [x, y]: [f64; 2], size: [f64; 3]) -> Body {
    let [a, b, c] = corner;
    let up = Vector3::new(0.0, 0.0, 1.0);
    let place = frame(p(a, b, c), up, Vector3::new(x, y, 0.0));
    block(size, &place, tolerance()).unwrap().body
}

#[test]
fn boxes_that_share_one_corner_have_one_vertex_old_on_both() {
    let (a, b) = pair(&cube(), &boxed([8.0; 3], [12.0; 3]));
    assert_one_vertex(&a, &b, [8.0; 3]);
    assert_eq!(found(&a, &b)[0].old.len(), 2);
}

#[test]
fn a_bar_with_one_corner_on_the_middle_of_a_top_edge_has_one_vertex_there() {
    let s = FRAC_1_SQRT_2;
    let bar = level_block([8.0, 4.0, 8.0], [s, -s], [4.0, 2.0, 2.0]);
    let (a, b) = pair(&cube(), &bar);
    assert_one_vertex(&a, &b, [8.0, 4.0, 8.0]);
}

#[test]
fn a_level_edge_that_passes_a_corner_of_the_top_on_a_diagonal_has_one_vertex_there() {
    // From 2 sqrt 2 before the corner to as far past it.
    let s = FRAC_1_SQRT_2;
    let bar = level_block([6.0, 10.0, 8.0], [s, -s], [4.0 / s, 2.0, 2.0]);
    let (a, b) = pair(&cube(), &bar);
    assert_one_vertex(&a, &b, [8.0; 3]);
}

#[test]
fn a_stretch_as_long_as_the_tolerance_is_refused_and_a_shorter_one_is_a_point() {
    // A block beyond the front of the top, from `over` before the corner at
    // x = 0 to past it. The top edge starts at that corner.
    let cube = boxed([-8.0, 0.0, 0.0], [0.0, 8.0, 8.0]);
    let beyond = |over: f64| {
        let block = level_block([-over, 0.0, 8.0], [0.0, -1.0], [4.0, 4.0, 4.0]);
        pair(&cube, &block)
    };
    for over in [T, 2.0 * T] {
        let (a, b) = beyond(over);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let fault = refused(a, b);
            assert!(
                matches!(fault, BooleanFault::EdgeOnFace { .. }),
                "{over}: {fault:?}"
            );
        }
    }
    // The largest that a coordinate of the box's size can tell from T.
    let (a, b) = beyond((8.0 + T).next_down() - 8.0);
    for (a, b) in [(&a, &b), (&b, &a)] {
        assert_eq!(found(a, b).len(), 1);
    }
}

#[test]
fn a_corner_short_of_an_edge_in_its_plane_touches_it_only_below_the_tolerance() {
    // The top edge is on x = 0, so that the gap is exact.
    let cube = boxed([-8.0, 0.0, 0.0], [0.0, 8.0, 8.0]);
    let s = FRAC_1_SQRT_2;
    let short_by = |gap: f64| {
        let bar = level_block([gap, 4.0, 8.0], [s, -s], [4.0, 2.0, 2.0]);
        pair(&cube, &bar)
    };
    for gap in [0.5 * T, T.next_down()] {
        let (a, b) = short_by(gap);
        for (a, b) in [(&a, &b), (&b, &a)] {
            assert_eq!(found(a, b).len(), 1, "{gap}");
        }
    }
    for gap in [T, T.next_up(), 1.5 * T] {
        let (a, b) = short_by(gap);
        assert!(found(&a, &b).is_empty(), "{gap}");
        assert!(found(&b, &a).is_empty(), "{gap}");
    }
}

#[test]
fn edges_that_share_a_stretch_with_a_face_are_still_refused() {
    let s = FRAC_1_SQRT_2;
    let others = [
        // Across the top, the same cube, and part of an edge line.
        boxed([-2.0, 3.0, 8.0], [10.0, 5.0, 10.0]),
        cube(),
        boxed([2.0, 8.0, 8.0], [6.0, 12.0, 12.0]),
        // Over the top from corner to corner, on its diagonal.
        level_block([-2.0, -2.0, 8.0], [s, s], [12.0 / s, 2.0, 2.0]),
        // Into the top from a corner.
        level_block([8.0, 8.0, 8.0], [-s, -s], [4.0, 2.0, 2.0]),
        // A drum that stands on the top.
        round(2.0, 4.0, &upright([4.0, 4.0, 8.0])),
    ];
    for other in others {
        let (a, b) = pair(&cube(), &other);
        assert_edge_on_face(&a, &b);
    }
}
