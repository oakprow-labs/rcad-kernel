//! Holes that no chain touches (docs/plan.md P5-26): each goes to the piece
//! that it is in.

use super::*;

/// The piece areas and how many holes each has, in order.
pub(super) fn with_holes(drawn: &Drawn) -> Vec<(f64, usize)> {
    let made = drawn.try_split().unwrap_or_else(|e| panic!("{e:?}"));
    pieces(&drawn.cut.body, &made, drawn.edges.len());
    assert_eq!(made.vertices.len(), drawn.vertices.len());
    for (edge, &halfedge) in drawn.edges.iter().zip(&made.arcs) {
        let halfedge = made.body.halfedges().get(halfedge).unwrap();
        let vertex = made.body.vertices().get(halfedge.origin()).unwrap();
        let start = edge.curve.evaluate(edge.curve.domain().start()).unwrap();
        assert!((vertex.position() - start).length() < T);
    }
    let name = drawn.edges[0].names[0].id;
    let body = &made.body;
    let is_piece = |face| body.parents(Entity::Face(face)).unwrap() == [name];
    let mut found: Vec<_> = body
        .faces()
        .iter()
        .filter(|&(face, _)| is_piece(face))
        .map(|(face, f)| (area(body, face), f.inner_loops().len()))
        .collect();
    found.sort_by(|a, b| a.0.total_cmp(&b.0));
    found
}

pub(super) fn assert_holes(found: &[(f64, usize)], want: &[(f64, usize)]) {
    let same = found.len() == want.len()
        && found
            .iter()
            .zip(want)
            .all(|(a, b)| (a.0 - b.0).abs() < 1e-6 && a.1 == b.1);
    assert!(same, "{found:?} {want:?}");
}

#[test]
fn a_hole_on_each_side_of_a_cut_stays_on_its_side() {
    let body = pierced(&[[[1.0, 3.0], [3.0, 5.0]], [[5.0, 3.0], [6.0, 5.0]]]);
    let at = [[4.0, 0.0], [4.0, 8.0]];
    split_many_ways(&body, &at, &[[0, 1]], &[28.0, 30.0]);
    for pair in [[0, 1], [1, 0]] {
        for body in [&body, &inside_out(&body)] {
            assert_holes(
                &with_holes(&on_top(body, &at, &[pair])),
                &[(28.0, 1), (30.0, 1)],
            );
            // Both holes on one side, which is the new piece one way round.
            let at = [[0.0, 6.0], [8.0, 6.0]];
            assert_holes(
                &with_holes(&on_top(body, &at, &[pair])),
                &[(16.0, 0), (42.0, 2)],
            );
        }
    }
}

// The hole of 1 by 1 is in the piece that a chain cuts off beside the other
// hole, or round it, or in neither.
#[test]
fn a_hole_beside_a_chain_from_another_hole_back_to_it() {
    let small = |x: f64, y: f64| [[x, y], [x + 1.0, y + 1.0]];
    let beside = [[3.0, 4.0], [1.0, 4.0], [1.0, 1.0], [4.0, 1.0], [4.0, 3.0]];
    let pairs = [[0, 1], [1, 2], [2, 3], [3, 4]];
    // The piece is 3 by 3 without a corner of 1 by 1.
    let inside = pierced(&[MIDDLE, small(1.5, 1.5)]);
    split_many_ways(&inside, &beside, &pairs, &[7.0, 52.0]);
    let outside = pierced(&[MIDDLE, small(6.0, 6.0)]);
    split_many_ways(&outside, &beside, &pairs, &[8.0, 51.0]);

    // Round the hole from its corner at (3, 3).
    let round = [[3.0, 3.0], [7.0, 2.0], [7.0, 7.0], [2.0, 7.0]];
    let pairs = [[0, 1], [1, 2], [2, 3], [3, 0]];
    let piece = 20.0 - 4.0;
    let inside = pierced(&[MIDDLE, small(5.5, 5.5)]);
    split_many_ways(&inside, &round, &pairs, &[piece - 1.0, 60.0 - piece]);
    let outside = pierced(&[MIDDLE, small(0.5, 0.5)]);
    split_many_ways(&outside, &round, &pairs, &[piece, 59.0 - piece]);
}

// A cut past both holes, one from the first hole to the outer loop, one from the
// second back to it, and the last two at once.
#[test]
fn holes_beside_each_kind_of_chain_stay_where_they_are() {
    let body = pierced(&TWO);
    let past = [[0.0, 6.0], [8.0, 6.0]];
    split_many_ways(&body, &past, &[[0, 1]], &[16.0, 40.0]);
    let at = [
        [0.0, 4.0],
        [1.0, 4.0],
        [2.0, 5.0],
        [2.0, 8.0],
        [5.0, 4.0],
        [4.0, 4.0],
        [4.0, 2.0],
        [6.0, 2.0],
        [6.0, 3.0],
    ];
    let first = [[0, 1], [2, 3]];
    let second = [[4, 5], [5, 6], [6, 7], [7, 8]];
    split_many_ways(&body, &at, &first, &[7.0, 49.0]);
    split_many_ways(&body, &at, &second, &[3.0, 53.0]);
    let both = [&first[..], &second].concat();
    split_many_ways(&body, &at, &both, &[3.0, 7.0, 46.0]);
}

// What is left of a hole that has a chain of its own is a hole like any other.
#[test]
fn a_hole_with_a_chain_of_its_own_goes_with_it() {
    let at = [
        [0.0, 1.0],
        [8.0, 1.0],
        [3.0, 4.0],
        [2.0, 4.0],
        [2.0, 2.0],
        [4.0, 2.0],
        [4.0, 3.0],
    ];
    let pairs = [[0, 1], [2, 3], [3, 4], [4, 5], [5, 6]];
    let body = pierced(&[MIDDLE]);
    split_many_ways(&body, &at, &pairs, &[3.0, 8.0, 49.0]);
}

#[test]
fn many_holes_go_to_many_strips_in_any_order() {
    let mut random = Rng::new(26);
    let holes: Vec<[[f64; 2]; 2]> = (0..64)
        .map(|k| [f64::from(k % 8), f64::from(k / 8)])
        .map(|[x, y]| [[x + 0.25, y + 0.375], [x + 0.75, y + 0.625]])
        .collect();
    for turned in [false, true] {
        let mut holes = holes.clone();
        shuffle(&mut holes, &mut random);
        let mut body = pierced(&holes);
        if turned {
            body = inside_out(&body);
        }
        let mut lines = [1.0, 2.0, 5.0, 6.0];
        shuffle(&mut lines, &mut random);
        let mut at = Vec::new();
        let mut pairs = Vec::new();
        for y in lines {
            pairs.push([at.len(), at.len() + 1]);
            at.extend([[0.0, y], [8.0, y]]);
        }
        let row = |n: usize| (n as f64 * 7.0, 8 * n);
        let found = with_holes(&on_top(&body, &at, &pairs));
        assert_holes(&found, &[row(1), row(1), row(1), row(2), row(3)]);
    }
}

pub(super) fn shuffle<A>(all: &mut [A], random: &mut Rng) {
    for k in (1..all.len()).rev() {
        all.swap(k, random.below(k as u64 + 1) as usize);
    }
}

// Under the tolerance (`<`) a hole and a cut touch, and at it they are apart.
#[test]
fn a_hole_is_placed_from_the_tolerance_on() {
    let at_tolerance = 5.0 + T;
    for (y, apart) in [
        (5.0 + 0.5 * T, false),
        (at_tolerance.next_down(), false),
        (at_tolerance, true),
        (at_tolerance.next_up(), true),
    ] {
        for pair in [[0, 1], [1, 0]] {
            let drawn = on_top(&pierced(&[MIDDLE]), &[[0.0, y], [8.0, y]], &[pair]);
            if apart {
                let less = 8.0 * (8.0 - y);
                assert_holes(&with_holes(&drawn), &[(less, 0), (60.0 - less, 1)]);
            } else {
                assert!(has_holes(&drawn.refused()), "{y}");
            }
        }
    }
    // The same for the tolerance that the rim stores.
    for (off, apart) in [(2.0, false), (3.0, true)] {
        let y = 5.0 + off * T;
        let mut drawn = on_top(&pierced(&[MIDDLE]), &[[0.0, y], [8.0, y]], &[[0, 1]]);
        loosen_rims(&mut drawn.cut.body, 3.0 * T);
        assert_eq!(drawn.try_split().is_ok(), apart, "{off}");
    }
    // For the tolerance of the arc.
    for (off, apart) in [(2.0, false), (3.0, true)] {
        let y = 5.0 + off * T;
        let mut drawn = on_top(&pierced(&[MIDDLE]), &[[0.0, y], [8.0, y]], &[[0, 1]]);
        drawn.edges[0].tolerance = Some(3.0 * T);
        assert_eq!(drawn.try_split().is_ok(), apart, "{off}");
    }
    // And for that of its corners alone.
    let mut drawn = on_top(
        &pierced(&[MIDDLE]),
        &[[0.0, 5.0 + 2.0 * T], [8.0, 5.0 + 4.0 * T]],
        &[[0, 1]],
    );
    assert!(drawn.try_split().is_ok());
    let body = &mut drawn.cut.body;
    let vertices: Vec<_> = body.vertices().iter().map(|(vertex, _)| vertex).collect();
    for vertex in vertices {
        body.set_vertex_tolerance(vertex, Some(6.0 * T)).unwrap();
    }
    assert!(has_holes(&drawn.refused()));
}

/// The middle of the left side of the hole is this far from the end of a strip
/// of 1 by `3 - off`, and its corners are half a millimetre away.
fn strip_beside_a_side(off: f64, turned: bool) -> Drawn {
    let x = 3.0 - off;
    let at = [[0.0, 3.5], [x, 3.5], [x, 4.5], [0.0, 4.5]];
    let pairs = [[0, 1], [1, 2], [2, 3]];
    let pairs = pairs.map(|[a, b]| if turned { [b, a] } else { [a, b] });
    on_top(&pierced(&[MIDDLE]), &at, &pairs)
}

/// A cut this far to the left of a round hole whose rim starts on the right. No
/// end of the cut is near, nor its middle at y = 4.
fn cut_beside_a_rim(off: f64, turned: bool) -> Drawn {
    let rim = round(&world(), [4.0, 3.0], 1.0);
    let body = plate(&world(), eight_square(&world()), vec![rim], 8.0);
    let at = [[3.0 - off, 0.0], [3.0 - off, 8.0]];
    on_top(&body, &at, &[if turned { [1, 0] } else { [0, 1] }])
}

// The same as above, where no corner of the hole is near.
#[test]
fn a_hole_is_placed_from_the_tolerance_on_at_the_middle_of_an_edge() {
    // Wider than where a drawn vertex is said to be on the side.
    let wide = 4.0 * T;
    let strip = |off, turned| {
        let mut drawn = strip_beside_a_side(off, turned);
        drawn.tolerance = Tolerance::new(wide, 1e-11).unwrap();
        drawn
    };
    let at_tolerance = 3.0 - wide;
    for turned in [false, true] {
        for off in [2.0 * T, 3.0 - at_tolerance.next_up()] {
            let found = strip(off, turned).refused();
            assert!(has_holes(&found), "{off}: {found:?}");
        }
        for off in [wide, 3.0 - at_tolerance.next_down()] {
            let less = 3.0 - off;
            let found = with_holes(&strip(off, turned));
            assert_holes(&found, &[(less, 0), (60.0 - less, 1)]);
        }
        // Where the middle of the rim is depends on the last bit of a cosine.
        for off in [0.5 * T, T * (1.0 - 1e-9)] {
            let found = cut_beside_a_rim(off, turned).refused();
            assert!(has_holes(&found), "{off}: {found:?}");
        }
        for off in [T * (1.0 + 1e-9), 1.5 * T] {
            let less = 8.0 * (3.0 - off);
            let found = with_holes(&cut_beside_a_rim(off, turned));
            assert_holes(&found, &[(less, 0), (64.0 - PI - less, 1)]);
        }
    }
}

// The same for the tolerance that the edge stores.
#[test]
fn a_hole_is_placed_from_what_the_middle_of_an_edge_stores_on() {
    let stored = 3.0 * T;
    for draw in [strip_beside_a_side, cut_beside_a_rim] {
        for turned in [false, true] {
            for (off, apart) in [
                (2.0 * T, false),
                (stored * (1.0 - 1e-9), false),
                (stored * (1.0 + 1e-9), true),
            ] {
                let mut drawn = draw(off, turned);
                assert!(drawn.try_split().is_ok(), "{off}");
                loosen_rims(&mut drawn.cut.body, stored);
                if apart {
                    assert_eq!(with_holes(&drawn).len(), 2);
                } else {
                    let found = drawn.refused();
                    assert!(has_holes(&found), "{off}: {found:?}");
                }
            }
        }
    }
    let mut at_it = strip_beside_a_side(stored, false);
    loosen_rims(&mut at_it.cut.body, stored);
    assert_eq!(with_holes(&at_it).len(), 2);
}

// The holes that go along do not cost the edge its tolerance.
#[test]
fn an_edge_beside_a_hole_keeps_the_tolerance_of_its_arc() {
    for pair in [[0, 1], [1, 0]] {
        let at = [[0.0, 6.0], [8.0, 6.0]];
        let mut drawn = on_top(&pierced(&[MIDDLE]), &at, &[pair]);
        drawn.edges[0].tolerance = Some(3.0 * T);
        let made = drawn.try_split().unwrap();
        let halfedge = made.body.halfedges().get(made.arcs[0]).unwrap();
        let edge = made.body.edges().get(halfedge.edge()).unwrap();
        assert_eq!(edge.tolerance(), Some(3.0 * T));
    }
}

// A hole that crosses a line with no vertex there is on both sides of it.
#[test]
fn a_hole_that_a_cut_crosses_with_no_vertex_is_an_error() {
    let at = [[0.0, 4.5], [8.0, 4.5]];
    let found = on_top(&pierced(&[MIDDLE]), &at, &[[0, 1]]).refused();
    assert!(has_holes(&found), "{found:?}");
    // The start and the middle of the rim are both under the line.
    let rim = round(&world(), [4.0, 4.0], 1.0);
    let body = plate(&world(), eight_square(&world()), vec![rim], 8.0);
    let found = on_top(&body, &at, &[[0, 1]]).refused();
    assert!(has_holes(&found), "{found:?}");
}

/// Splits `side` of a case, and checks every piece against the other operand.
pub(super) fn split_and_part(case: &Case, side: usize) -> (SplitFaces, Vec<Vec<f64>>) {
    let (after, found) = split_and_measure(case, side);
    assert_parted(case, side, &after);
    (after, found)
}

#[test]
fn a_plane_that_misses_a_hole_leaves_it_on_its_side() {
    let ways = [&[6.0 + T, 7.0][..], &[7.0]];
    for (to, ways) in places().into_iter().zip(ways) {
        let hole = round(&to, [4.0, 4.0], 2.0);
        let body = plate(&to, eight_square(&to), vec![hole], 2.0);
        for &y in ways {
            let case = Case::new(&body, &boxed(&to, [-1.0, y, -1.0], [9.0; 3]));
            let (_, found) = split_and_part(&case, 0);
            let less = 8.0 * (8.0 - y);
            let end: &[f64] = &[less, 64.0 - 4.0 * PI - less];
            let side: &[f64] = &[2.0 * (8.0 - y), 2.0 * y];
            let mut want = [side, side, end, end];
            want.sort_by(|a, b| a[0].total_cmp(&b[0]));
            assert_areas(&found, &want);
        }
    }
}

// The plane goes through the second hole, and the first is beside it.
#[test]
fn a_plane_through_one_hole_leaves_the_other_on_its_side() {
    let to = world();
    let outline = polygon(&to, &rectangle([[0.0; 2], [16.0, 8.0]]));
    let holes = [[4.0, 4.0], [11.0, 4.5]].map(|at| round(&to, at, 2.0));
    let body = plate(&to, outline, holes.to_vec(), 1.0);
    let other = boxed(&to, [10.0, -1.0, -1.0], [17.0, 9.0, 9.0]);
    for turned in [false, true] {
        let mut case = Case::new(&body, &other);
        if turned {
            case.cut[0].body.invert().unwrap();
        }
        let (_, found) = split_and_part(&case, 0);
        let right = 48.0 - (4.0 * PI - beyond(2.0, 1.0));
        let left = 80.0 - 4.0 * PI - beyond(2.0, 1.0);
        let ends: Vec<_> = found.into_iter().filter(|a| a[0] > 20.0).collect();
        assert_areas(&ends, &[&sorted([left, right])[..]; 2]);
    }
}

#[test]
fn a_plate_of_any_size_keeps_its_holes() {
    for scale in [1.0 / 8.0, 1.0, 32.0] {
        let to = world();
        let outline = polygon(&to, &rectangle([[0.0; 2], [8.0 * scale; 2]]));
        let hole = |x: f64, r: f64| round(&to, [x * scale, 4.0 * scale], r * scale);
        let body = plate(&to, outline, vec![hole(2.0, 1.0), hole(6.0, 0.5)], scale);
        let low = [4.0 * scale, -scale, -scale];
        let case = Case::new(&body, &boxed(&to, low, [9.0 * scale; 3]));
        let (_, found) = split_and_part(&case, 0);
        let square = scale * scale;
        let end: &[f64] = &[(32.0 - PI) * square, (32.0 - 0.25 * PI) * square];
        assert_areas(&found, &[&[4.0 * square; 2], &[4.0 * square; 2], end, end]);
    }
}
