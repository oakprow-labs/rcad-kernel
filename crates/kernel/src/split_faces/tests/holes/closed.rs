//! Curves inside a face that never reach its boundary, and one arc from a
//! corner back to itself (docs/plan.md P5-26).

use super::placed::{assert_holes, shuffle, split_and_part, with_holes};
use super::*;

/// A whole circle on `z = 8` whose start is `turn` radians round from the
/// right, run anticlockwise as seen from above, or clockwise.
fn ring([x, y]: [f64; 2], radius: f64, turn: f64, anticlockwise: bool) -> Circle {
    let up = if anticlockwise { 1.0 } else { -1.0 };
    let start = [turn.cos(), turn.sin(), 0.0];
    let place = frame(&world(), [x, y, 8.0], [0.0, 0.0, up], start);
    Circle::new(place, radius, ParameterRange::FULL_TURN, tolerance()).unwrap()
}

/// `drawn` with its closed curves, which are all that it has, on no vertex.
fn without_vertices(mut drawn: Drawn) -> Drawn {
    drawn.vertices.clear();
    for edge in &mut drawn.edges {
        edge.ends = None;
    }
    drawn
}

/// These whole curves on the top of `body`, each with and without a vertex.
fn closed_on(body: &Body, curves: &[Arc<dyn Curve + Send + Sync>]) -> [Drawn; 2] {
    let draw = || {
        let starts = curves.iter().map(|c| c.evaluate(c.domain().start()));
        let at: Vec<_> = starts.map(|p| p.unwrap()).map(|p| [p.x, p.y]).collect();
        let strokes = curves.iter().cloned().enumerate();
        let strokes = strokes.map(|(i, curve)| (curve, [i, i])).collect();
        Drawn::on(body, [0.5, 0.25], &at, strokes)
    };
    [draw(), without_vertices(draw())]
}

fn cube() -> Body {
    pierced(&[])
}

#[test]
fn a_disc_in_a_square_is_a_piece_and_leaves_a_hole() {
    for body in [cube(), inside_out(&cube())] {
        for anticlockwise in [false, true] {
            for turn in [0.0, 1.0, PI] {
                let circle = ring([4.0, 5.0], 2.0, turn, anticlockwise);
                for drawn in closed_on(&body, &[Arc::new(circle)]) {
                    let want = [(4.0 * PI, 0), (64.0 - 4.0 * PI, 1)];
                    assert_holes(&with_holes(&drawn), &want);
                    // One vertex, and nothing of the edge that led to it.
                    let made = drawn.try_split().unwrap().body;
                    assert_eq!(made.vertices().len(), 9);
                    assert_eq!(made.edges().len(), 13);
                }
            }
        }
    }
}

#[test]
fn a_closed_chain_is_a_piece_in_every_order_and_direction() {
    let triangle = [[2.0, 2.0], [6.0, 3.0], [3.0, 6.0]];
    every_way(&triangle, &[[0, 1], [1, 2], [2, 0]], &[7.5, 56.5]);
    let two = [[2.0, 2.0], [6.0, 3.0]];
    let line = |a: usize, b: usize| straight(&two, &[[a, b]]);
    let mut at = two.to_vec();
    at.push([5.0, 6.0]);
    let bent = straight(&at, &[[1, 2], [2, 0]]);
    let drawn = Drawn::new(&at, [line(0, 1), bent].concat());
    assert_areas(&[drawn.areas()], &[&[6.5, 57.5]]);
}

#[test]
fn the_vertex_that_a_curve_starts_from_keeps_its_stored_tolerance() {
    let circle = ring([4.0, 5.0], 2.0, 0.0, true);
    let [mut drawn, _] = closed_on(&cube(), &[Arc::new(circle)]);
    drawn.vertices[0].tolerance = Some(3.0 * T);
    let made = drawn.try_split().unwrap();
    let vertex = made.body.vertices().get(made.vertices[0].unwrap()).unwrap();
    assert_eq!(vertex.position(), p([6.0, 5.0, 8.0]));
    assert_eq!(vertex.tolerance(), Some(3.0 * T));
    // One that the body has already, and not on this face, is no start.
    drawn.cut.vertices[0] = drawn.cut.body.vertices().iter().next().map(|(v, _)| v);
    assert!(has_no_corner(&drawn.refused()));
}

// A chain round another, holes in the middle, between the two, and outside.
#[test]
fn nested_curves_part_the_holes_between_them() {
    let square = |a: f64, b: f64| rectangle([[a, a], [b, b]]);
    let holes = [
        [[3.5, 3.5], [4.5, 4.0]],
        [[2.25, 4.0], [2.75, 5.0]],
        [[1.25, 1.25], [1.75, 1.5]],
        [[0.25, 7.25], [0.5, 7.75]],
    ];
    let at = [square(3.0, 5.0), square(2.0, 6.0), square(1.0, 7.0)].concat();
    let sides = |k: usize| [0, 1, 2, 3].map(|i| [4 * k + i, 4 * k + (i + 1) % 4]);
    let pairs = [sides(0), sides(1), sides(2)].concat();
    let mut random = Rng::new(27);
    for i in 0..24 {
        let mut pairs = pairs.clone();
        shuffle(&mut pairs, &mut random);
        for pair in &mut pairs {
            if random.below(2) == 0 {
                pair.reverse();
            }
        }
        let mut holes = holes;
        shuffle(&mut holes, &mut random);
        let mut body = pierced(&holes);
        if i % 2 == 0 {
            body = inside_out(&body);
        }
        let found = with_holes(&on_top(&body, &at, &pairs));
        let want = [
            (3.5, 1),
            (12.0 - 0.5, 2),
            (20.0 - 0.125, 2),
            (28.0 - 0.125, 2),
        ];
        assert_holes(&found, &want);
    }
}

#[test]
fn a_curve_round_a_hole_leaves_a_ring() {
    for body in [pierced(&[MIDDLE]), inside_out(&pierced(&[MIDDLE]))] {
        for anticlockwise in [false, true] {
            let round = ring([4.0, 4.0], 3.0, 0.5, anticlockwise);
            for drawn in closed_on(&body, &[Arc::new(round)]) {
                let ring = 9.0 * PI - 4.0;
                assert_holes(&with_holes(&drawn), &[(ring, 1), (60.0 - ring, 1)]);
            }
            let beside = ring([1.5, 4.0], 1.0, 0.5, anticlockwise);
            for drawn in closed_on(&body, &[Arc::new(beside)]) {
                assert_holes(&with_holes(&drawn), &[(PI, 0), (60.0 - PI, 2)]);
            }
        }
    }
}

// Exactly at the tolerance from the hole the two are apart (`<`).
#[test]
fn a_curve_round_a_hole_is_apart_from_it_from_the_tolerance_on() {
    let at = |off: f64| {
        let (a, b) = (3.0 - off, 5.0 + off);
        let corners = rectangle([[a, a], [b, b]]);
        on_top(
            &pierced(&[MIDDLE]),
            &corners,
            &[[0, 1], [1, 2], [2, 3], [3, 0]],
        )
    };
    assert!(has_holes(&at(0.99 * T).refused()));
    for off in [T, 1.01 * T] {
        let ring = 4.0 * off * (2.0 + off);
        assert_holes(&with_holes(&at(off)), &[(ring, 1), (60.0 - ring, 1)]);
    }
}

/// A closed curve with these control points on `z = 8`, on the first vertex.
fn spline_on(body: &Body, points: &[[f64; 2]]) -> Drawn {
    let [x, y] = points[0];
    let line = straight(&[[x, y], [x + 1.0, y]], &[[0, 1]]);
    let line = line.into_iter().map(|(curve, _)| (curve, [0, 0])).collect();
    let mut drawn = Drawn::on(body, [0.5, 0.25], &points[..1], line);
    bend(&mut drawn, 0, points);
    drawn
}

// The area of a cubic loop with its ends at the origin is 3/20 of the cross
// product of its two other points.
#[test]
fn one_arc_from_a_corner_back_to_it_is_a_piece() {
    for body in [cube(), inside_out(&cube())] {
        for [a, b] in [[[6.0, 2.0], [2.0, 6.0]], [[2.0, 6.0], [6.0, 2.0]]] {
            let drawn = spline_on(&body, &[[0.0; 2], a, b, [0.0; 2]]);
            assert_holes(&with_holes(&drawn), &[(4.8, 0), (59.2, 0)]);
        }
    }
    // From a corner of a hole: beside the hole, and round it.
    let start = -0.75 * PI;
    for body in [pierced(&[MIDDLE]), inside_out(&pierced(&[MIDDLE]))] {
        for anticlockwise in [false, true] {
            let radius = 2.0_f64.sqrt();
            let beside = ring([2.0, 2.0], radius, start + PI, anticlockwise);
            let round = ring([5.0, 5.0], 2.0 * radius, start, anticlockwise);
            let [drawn, _] = closed_on(&body, &[Arc::new(beside)]);
            assert_holes(&with_holes(&drawn), &[(TAU, 0), (60.0 - TAU, 1)]);
            let [drawn, _] = closed_on(&body, &[Arc::new(round)]);
            let ring = 8.0 * PI - 4.0;
            assert_holes(&with_holes(&drawn), &[(ring, 0), (60.0 - ring, 1)]);
        }
    }
}

// The holes beside such an arc, on both sides of it.
#[test]
fn one_arc_from_a_corner_back_to_it_takes_the_holes_inside_it() {
    let holes = [[[1.0, 1.0], [2.0, 2.0]], [[6.0, 6.0], [7.0, 6.5]]];
    for holes in [holes, [holes[1], holes[0]]] {
        for body in [pierced(&holes), inside_out(&pierced(&holes))] {
            for [a, b] in [[[6.0, 2.0], [2.0, 6.0]], [[2.0, 6.0], [6.0, 2.0]]] {
                let drawn = spline_on(&body, &[[0.0; 2], a, b, [0.0; 2]]);
                assert_holes(&with_holes(&drawn), &[(3.8, 1), (58.7, 1)]);
            }
        }
    }
}

// The two ends leave the corner in directions that are apart from the angular
// tolerance on, and are one direction under it (`<`).
#[test]
fn a_closed_arc_with_both_ends_in_one_direction_is_an_error() {
    let drop = |off: f64, angular: f64| {
        let ends = [[2.0, 1.0], [2.0, 1.0 + off]];
        let points = [[0.0; 2], ends[0], [6.0, 2.0], [2.0, 6.0], ends[1], [0.0; 2]];
        let mut drawn = spline_on(&cube(), &points);
        drawn.tolerance = Tolerance::new(T, angular).unwrap();
        drawn
    };
    let is_closed = |found| matches!(found, SplitFaceError::ClosedAtCorner { .. });
    assert!(is_closed(drop(0.0, 1e-11).refused()));
    let off = 1e-3;
    let drawn = drop(off, 1e-11);
    let arc = &drawn.edges[0];
    let surface = drawn.cut.body.faces().get(arc.faces[0]).unwrap().surface();
    let [[a, b], [c, d]] = [true, false].map(|from_start| {
        let (curve, pcurve) = (arc.curve.as_ref(), arc.pcurves[0].as_ref());
        let found = Direction::leaving(curve, pcurve, surface, from_start, tolerance());
        found.unwrap().0.touching
    });
    let exact = (a * d - b * c).abs().atan2(a * c + b * d);
    assert!(is_closed(drop(off, exact.next_up()).refused()));
    for angular in [exact, exact.next_down()] {
        assert_eq!(drop(off, angular).areas().len(), 2);
    }
}

#[test]
fn closed_curves_that_do_not_tell_their_sides_are_errors() {
    // A loose end on a closed chain.
    let at = [[2.0, 2.0], [6.0, 3.0], [3.0, 6.0], [7.0, 7.0]];
    let loose = on_top(&cube(), &at, &[[0, 1], [1, 2], [2, 0], [2, 3]]).refused();
    assert!(
        matches!(loose, SplitFaceError::LooseChain { .. }),
        "{loose:?}"
    );
    // Thinner than what its ends are off by at the corners.
    let at = [[3.0, 3.5], [3.0 - 1.5 * T, 4.0], [3.0, 4.5]];
    let off = at.map(|[x, y]| [x + 0.9 * T, y]);
    let mut strokes = straight(&off, &[[0, 1], [1, 2]]);
    strokes.extend(straight(&at, &[[2, 0]]));
    let thin = Drawn::new(&at, strokes).refused();
    assert!(
        matches!(thin, SplitFaceError::SidesUnclear { .. }),
        "{thin:?}"
    );
    // The same three lines with their ends together.
    let thin = on_top(&cube(), &at, &[[0, 1], [1, 2], [2, 0]]).areas();
    assert_areas(&[thin], &[&[0.75 * T, 64.0 - 0.75 * T]]);
}

/// Arcs round the wall of a drum at height 3 with a vertex where they pass its
/// seam that does not say so.
fn round_the_wall(parts: usize) -> Drawn {
    let body = drum(&world(), [0.0; 3], 8.0, 0.0);
    let is_wall = |f: &Face| f.surface().as_any().is::<geometry::Cylinder>();
    let mut faces = body.faces().iter();
    let wall = faces.find(|(_, f)| is_wall(f)).map(|(h, _)| h).unwrap();
    let name = EntityRef::face(body.faces().id(wall).unwrap());
    let place = frame(&world(), [0.0, 0.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let step = TAU / parts as f64;
    let mut vertices = Vec::new();
    let mut edges = Vec::new();
    for k in 0..parts {
        let from = k as f64 * step;
        let to = if k + 1 == parts { TAU } else { from + step };
        let range = ParameterRange::new(from, to).unwrap();
        let curve = Circle::new(place, 2.0, range, tolerance()).unwrap();
        vertices.push(NewVertex {
            position: curve.evaluate(from).unwrap(),
            tolerance: None,
            old: Vec::new(),
            edges: Vec::new(),
            faces: Vec::new(),
        });
        let line = Line2::new(
            Point2::new(0.0, 3.0),
            geometry::Vector2::new(1.0, 0.0),
            range,
        );
        let on: Arc<dyn Curve2 + Send + Sync> = Arc::new(line.unwrap());
        edges.push(ArcEdge {
            faces: [wall; 2],
            names: [name; 2],
            ends: Some([k, (k + 1) % parts]),
            curve: Arc::new(curve),
            pcurves: [on.clone(), on],
            tolerance: None,
            held: None,
            sides: None,
        });
    }
    let cut = split_edges(&body, Operand::First, &[], tolerance()).unwrap();
    Drawn {
        cut: SplitEdges {
            vertices: vec![None; parts],
            ..cut
        },
        vertices,
        edges,
        tolerance: tolerance(),
    }
}

#[test]
fn a_curve_round_a_drum_that_meets_no_seam_is_an_error() {
    let drawn = round_the_wall(1);
    assert!(has_no_corner(&drawn.refused()));
    let found = without_vertices(drawn).refused();
    assert!(
        matches!(found, SplitFaceError::NotOnBoundary { .. }),
        "{found:?}"
    );
    for parts in [2, 3] {
        let mut drawn = round_the_wall(parts);
        assert!(has_no_corner(&drawn.refused()));
        // The first arc starts well inside the wall.
        drawn.edges.rotate_left(1);
        let found = drawn.refused();
        assert!(
            matches!(found, SplitFaceError::SidesUnclear { .. }),
            "{parts}: {found:?}"
        );
    }
}

fn has_no_corner(found: &SplitFaceError) -> bool {
    matches!(found, SplitFaceError::NoCorner { found: 0, .. })
}

// A curve starts inside the face, at the tolerance from its boundary or more:
// strictly closer (`<`) it is on it. In a hole there is no corner either.
#[test]
fn a_curve_starts_inside_the_face_from_the_tolerance_on() {
    let at = |y: f64| {
        let round = ring([4.0, y + 1.0], 1.0, -FRAC_PI_2, true);
        without_vertices(Drawn::on(
            &cube(),
            [0.5, 0.25],
            &[[4.0, 1.0]],
            vec![(Arc::new(round), [0, 0])],
        ))
    };
    for y in [0.0, 0.5 * T, T * (1.0 - 1e-9)] {
        let found = at(y).refused();
        assert!(has_no_corner(&found), "{y}: {found:?}");
    }
    for y in [T, 1.01 * T] {
        assert_holes(&with_holes(&at(y)), &[(PI, 0), (64.0 - PI, 1)]);
    }
    // The tolerance that the vertex stores counts too.
    for (stored, apart) in [(None, true), (Some(3.0 * T), false)] {
        let round = ring([4.0, 1.0 + 2.0 * T], 1.0, -FRAC_PI_2, true);
        let [mut drawn, _] = closed_on(&cube(), &[Arc::new(round)]);
        drawn.vertices[0].tolerance = stored;
        assert_eq!(drawn.try_split().is_ok(), apart);
    }
    let in_a_hole = ring([4.0, 4.0], 0.5, 0.0, true);
    for drawn in closed_on(&pierced(&[MIDDLE]), &[Arc::new(in_a_hole)]) {
        assert!(has_no_corner(&drawn.refused()));
    }
}

// Only the middle of the circle is near: it starts on its far side, and the side
// of the hole has its middle at y = 4.
#[test]
fn the_middle_of_a_closed_curve_is_apart_from_a_hole_from_the_tolerance_on() {
    for body in [pierced(&[MIDDLE]), inside_out(&pierced(&[MIDDLE]))] {
        for anticlockwise in [false, true] {
            let at = |off: f64| {
                let round = ring([2.0 - off, 3.25], 1.0, PI, anticlockwise);
                closed_on(&body, &[Arc::new(round)])
            };
            for off in [0.5 * T, T * (1.0 - 1e-9)] {
                for drawn in at(off) {
                    let found = drawn.refused();
                    assert!(has_holes(&found), "{off}: {found:?}");
                }
            }
            for off in [T * (1.0 + 1e-9), 1.5 * T] {
                for drawn in at(off) {
                    assert_holes(&with_holes(&drawn), &[(PI, 0), (60.0 - PI, 2)]);
                }
            }
        }
    }
}

/// The places of `n` vertices round a closed chain, from the vertex `first` on.
fn chain(first: usize, n: usize) -> Vec<[usize; 2]> {
    (0..n).map(|i| [first + i, first + (i + 1) % n]).collect()
}

/// `pairs` starting with each of them, and with all of them turned round.
fn turns(pairs: &[[usize; 2]]) -> Vec<Vec<[usize; 2]>> {
    let mut all = Vec::new();
    for i in 0..pairs.len() {
        let mut pairs = pairs.to_vec();
        pairs.rotate_left(i);
        all.push(pairs.iter().map(|&[a, b]| [b, a]).collect());
        all.push(pairs);
    }
    all
}

// Every vertex of a closed chain is apart from the boundary from the tolerance
// on, and none is strictly closer (`<`), whichever arc comes first.
#[test]
fn every_vertex_of_a_closed_chain_is_apart_from_the_boundary_from_the_tolerance_on() {
    let wide = 4.0 * T;
    // Beside the outer edge x = 8, and beside the side x = 3 of the hole, far
    // from its middle.
    let outer = |off: f64| [[8.0 - off, 4.0], [6.0, 6.0], [6.0, 2.0]];
    let hole = |off: f64| [[3.0 - off, 3.25], [1.0, 6.0], [1.0, 2.0]];
    let under = 8.0 - (8.0 - wide).next_up();
    let over = 8.0 - (8.0 - wide).next_down();
    for body in [pierced(&[MIDDLE]), inside_out(&pierced(&[MIDDLE]))] {
        for pairs in turns(&chain(0, 3)) {
            let draw = |at: &[[f64; 2]]| {
                let mut drawn = on_top(&body, at, &pairs);
                drawn.tolerance = Tolerance::new(wide, 1e-11).unwrap();
                drawn
            };
            for off in [2.0 * T, under] {
                let found = draw(&outer(off)).refused();
                let is_apart = matches!(found, SplitFaceError::EndsApart { .. });
                assert!(has_no_corner(&found) || is_apart, "{pairs:?}: {found:?}");
                let found = draw(&hole(off)).refused();
                assert!(
                    has_no_corner(&found) || has_holes(&found),
                    "{pairs:?}: {found:?}"
                );
            }
            for off in [wide, over] {
                let less = 2.0 * (2.0 - off);
                let found = with_holes(&draw(&outer(off)));
                assert_holes(&found, &[(less, 0), (60.0 - less, 2)]);
                let found = with_holes(&draw(&hole(off)));
                assert_holes(&found, &[(less, 0), (60.0 - less, 2)]);
            }
        }
    }
}

// The outer of two chains has a corner that points at a side of the inner one,
// far from the middle of that side.
#[test]
fn a_chain_near_one_inside_it_is_an_error_in_every_order() {
    let at = |off: f64| {
        let outer = [[1.0, 1.0], [7.0, 1.0], [3.0 + off, 3.0], [7.0, 7.0]];
        let inner = [[3.0, 1.5], [3.0, 5.5], [2.0, 2.0]];
        [&outer[..], &[[1.0, 7.0]], &inner].concat()
    };
    for one in turns(&chain(0, 5)) {
        for other in turns(&chain(5, 3)) {
            for pairs in [[&one[..], &other].concat(), [&other[..], &one].concat()] {
                let draw = |off: f64| {
                    let mut drawn = on_top(&cube(), &at(off), &pairs);
                    drawn.tolerance = Tolerance::new(4.0 * T, 1e-11).unwrap();
                    drawn
                };
                assert!(draw(2.0 * T).try_split().is_err(), "{pairs:?}");
                assert!(draw(4.0 * T).try_split().is_ok(), "{pairs:?}");
            }
        }
    }
}

/// A window in the middle of a ball of radius 3, far from its poles. Its sides
/// are straight in (u, v), and their curves are the chords.
fn window_in_a_ball() -> Drawn {
    let half = ParameterRange::new(-FRAC_PI_2, FRAC_PI_2).unwrap();
    let half = Circle::new(world(), 3.0, half, tolerance()).unwrap();
    let axis = Line::between(p([0.0, 3.0, 0.0]), p([0.0, -3.0, 0.0]), tolerance());
    let half = ProfileCurve::Spline(NurbsCurve::from_circle(&half).unwrap());
    let half = vec![half, ProfileCurve::Line(axis.unwrap())];
    let half = Profile::new(half, vec![], tolerance().angular(), tolerance()).unwrap();
    let (origin, up) = (p([0.0; 3]), v([0.0, 1.0, 0.0]));
    let made = crate::revolve_solid(&half, origin, up, TAU, tolerance(), IdSource::new());
    let body = made.unwrap().body().duplicate();
    let (ball, face) = body.faces().iter().next().unwrap();
    let surface = face.surface();
    let name = EntityRef::face(body.faces().id(ball).unwrap());
    let [us, vs] = [surface.u_domain(), surface.v_domain()];
    let at = [
        [0.375, 0.375],
        [0.625, 0.375],
        [0.625, 0.625],
        [0.375, 0.625],
    ];
    let at = at.map(|[u, v]| {
        let u = us.start() + u * us.length();
        Point2::new(u, vs.start() + v * vs.length())
    });
    let points = at.map(|at| surface.evaluate(at.u, at.v).unwrap());
    let edges = (0..4).map(|k| {
        let next = (k + 1) % 4;
        let chord = Line::between(points[k], points[next], tolerance()).unwrap();
        let per = chord.domain().length().recip();
        let step = [at[next].u - at[k].u, at[next].v - at[k].v].map(|d| d * per);
        let step = geometry::Vector2::new(step[0], step[1]);
        let line = Line2::new(at[k], step, chord.domain()).unwrap();
        let on: Arc<dyn Curve2 + Send + Sync> = Arc::new(line);
        ArcEdge {
            faces: [ball; 2],
            names: [name; 2],
            ends: Some([k, next]),
            curve: Arc::new(chord),
            pcurves: [on.clone(), on],
            tolerance: None,
            held: None,
            sides: None,
        }
    });
    let edges = edges.collect();
    let vertices = points.map(|position| NewVertex {
        position,
        tolerance: None,
        old: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    });
    let cut = split_edges(&body, Operand::First, &vertices, tolerance()).unwrap();
    Drawn {
        cut,
        vertices: vertices.into(),
        edges,
        tolerance: tolerance(),
    }
}

// Both corners of the outer loop are poles, with a marker each, and an edge
// cannot start there.
#[test]
fn a_window_in_a_ball_is_an_error() {
    let found = window_in_a_ball().refused();
    let marked = SplitFaceError::Topology(TopologyError::CornerHasMarker);
    assert_eq!(found, marked);
}

// Its ends are apart from the tolerance on, and together under it (`<`).
#[test]
fn a_curve_with_no_vertex_is_closed_only_under_the_tolerance() {
    let at = |off: f64| {
        let points = [[4.0, 4.0], [7.0, 4.0], [4.0, 7.0], [4.0 + off, 4.0]];
        without_vertices(spline_on(&cube(), &points))
    };
    for off in [0.0, 0.5 * T, (4.0 + T).next_down() - 4.0] {
        assert_eq!(at(off).try_split().map(|_| ()), Ok(()), "{off}");
    }
    for off in [T, (4.0 + T).next_up() - 4.0, 2.0 * T] {
        let found = at(off).refused();
        assert!(
            matches!(found, SplitFaceError::NotOnBoundary { .. }),
            "{off}: {found:?}"
        );
    }
}

// The start is inside the face, and the curve leaves it, or crosses a hole, with
// no vertex there.
#[test]
fn a_curve_that_crosses_a_boundary_with_no_vertex_is_an_error() {
    for body in [cube(), inside_out(&cube())] {
        for anticlockwise in [false, true] {
            let out = ring([7.0, 4.0], 2.0, PI, anticlockwise);
            for drawn in closed_on(&body, &[Arc::new(out)]) {
                let found = drawn.refused();
                assert!(
                    matches!(found, SplitFaceError::EndsApart { .. }),
                    "{found:?}"
                );
            }
        }
    }
    // No corner of the one triangle is in the other.
    let hole = [[2.0, 3.0], [6.0, 3.0], [4.0, 6.0]];
    let star = [[2.0, 5.0], [4.0, 2.0], [6.0, 5.0]];
    let hole = polygon(&world(), &hole);
    let body = plate(&world(), eight_square(&world()), vec![hole], 8.0);
    let found = on_top(&body, &star, &[[0, 1], [1, 2], [2, 0]]).refused();
    assert!(has_holes(&found), "{found:?}");
}

/// A circle on the top, which is an arc or a hole of the body.
struct Ring {
    at: [f64; 2],
    radius: f64,
    is_hole: bool,
}

/// How far apart the rims of two circles are; negative if they cross.
fn between(a: &Ring, b: &Ring) -> f64 {
    let apart = (a.at[0] - b.at[0]).hypot(a.at[1] - b.at[1]);
    (apart - a.radius - b.radius).max((a.radius - b.radius).abs() - apart)
}

fn holds(outer: &Ring, [x, y]: [f64; 2]) -> bool {
    (x - outer.at[0]).hypot(y - outer.at[1]) < outer.radius
}

// Each piece is a disc, or the square, without the circles just inside it.
#[test]
fn circles_in_each_other_at_random_have_the_areas_of_their_rings() {
    let mut random = Rng::new(28);
    let mut nested = 0;
    for i in 0..60 {
        let mut rings: Vec<Ring> = Vec::new();
        for _ in 0..80 {
            let mut unit = || random.below(1 << 20) as f64 / f64::from(1 << 20);
            let radius = 0.05 + 3.0 * unit() * unit();
            let mut place = || radius + 0.05 + (7.9 - 2.0 * radius) * unit();
            let at = [place(), place()];
            let is_hole = random.below(3) == 0;
            let ring = Ring {
                at,
                radius,
                is_hole,
            };
            // The top is found at a place that must be on the face.
            let clear = !(is_hole && holds(&ring, [0.5, 0.25]))
                && rings.iter().all(|other| {
                    let within = |hole: &Ring, inner: &Ring| {
                        hole.is_hole && holds(hole, inner.at) && hole.radius > inner.radius
                    };
                    between(&ring, other) > 0.01 && !within(&ring, other) && !within(other, &ring)
                })
                && ((0.5 - at[0]).hypot(0.25 - at[1]) - radius).abs() > 0.01;
            if clear && rings.len() < 12 {
                rings.push(ring);
            }
        }
        let area = |r: &Ring| PI * r.radius * r.radius;
        // The smallest circle that holds another is what that is cut out of.
        let parent = |k: usize| {
            let holders = (0..rings.len()).filter(|&j| {
                j != k && rings[j].radius > rings[k].radius && holds(&rings[j], rings[k].at)
            });
            holders.min_by(|&a, &b| rings[a].radius.total_cmp(&rings[b].radius))
        };
        let mut want: Vec<(f64, usize)> = rings.iter().map(|r| (area(r), 0)).collect();
        want.push((64.0, 0));
        for (k, ring) in rings.iter().enumerate() {
            let holder = parent(k);
            nested += usize::from(holder.is_some());
            let holder = holder.unwrap_or(rings.len());
            want[holder].0 -= area(ring);
            want[holder].1 += 1;
        }
        let mut k = 0;
        want.retain(|_| {
            k += 1;
            rings.get(k - 1).is_none_or(|ring| !ring.is_hole)
        });
        want.sort_by(|a, b| a.0.total_cmp(&b.0));
        let (holes, arcs): (Vec<_>, Vec<_>) = rings.iter().partition(|r| r.is_hole);
        if arcs.is_empty() {
            continue;
        }
        let cut_out = holes.iter().map(|r| round(&world(), r.at, r.radius));
        let mut body = plate(&world(), eight_square(&world()), cut_out.collect(), 8.0);
        if i % 2 == 0 {
            body = inside_out(&body);
        }
        let mut curves: Vec<Arc<dyn Curve + Send + Sync>> = Vec::new();
        for r in arcs {
            let turn = random.below(6) as f64;
            curves.push(Arc::new(ring(r.at, r.radius, turn, random.below(2) == 0)));
        }
        let [on_vertices, on_none] = closed_on(&body, &curves);
        let drawn = if i % 3 == 0 { on_vertices } else { on_none };
        assert_holes(&with_holes(&drawn), &want);
    }
    assert!(nested > 60, "{nested}");
}

#[test]
fn a_drum_right_through_a_box_leaves_a_disc_in_two_faces() {
    for to in places().into_iter().take(2) {
        for seam in [0.0, 2.5] {
            let cube = boxed(&to, [0.0; 3], [8.0; 3]);
            let case = Case::new(&cube, &drum(&to, [4.0, 4.5, -2.0], 12.0, seam));
            let end: &[f64] = &[4.0 * PI, 64.0 - 4.0 * PI];
            assert_areas(&split_and_part(&case, 0).1, &[end, end]);
            let side: &[f64] = &[8.0 * PI, 8.0 * PI, 32.0 * PI];
            assert_areas(&split_and_part(&case, 1).1, &[side]);
        }
    }
}

// The top of the plate has a hole inside the tube, one in its wall, and one
// outside.
#[test]
fn a_tube_through_a_plate_with_holes_leaves_rings() {
    let to = world();
    let holes = [([8.0, 8.0], 1.0), ([11.0, 8.0], 0.5), ([14.0, 14.0], 1.5)];
    let holes = holes.map(|(at, radius)| round(&to, at, radius));
    let outline = polygon(&to, &rectangle([[0.0; 2], [16.0; 2]]));
    let body = plate(&to, outline, holes.to_vec(), 2.0);
    let low = frame(&to, [8.0, 8.0, -1.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]);
    let inner = vec![round(&low, [0.0; 2], 2.0)];
    let tube = plate(&low, round(&low, [0.0; 2], 4.0), inner, 4.0);
    let end: &[f64] = &[3.0 * PI, 11.75 * PI, 256.0 - 18.25 * PI];
    for turned in [false, true] {
        let mut case = Case::new(&body, &tube);
        if turned {
            case.cut[0].body.invert().unwrap();
        }
        assert_areas(&split_and_part(&case, 0).1, &[end, end]);
    }
}

#[test]
fn a_box_sunk_into_a_face_leaves_a_window_of_any_size() {
    for scale in [1.0 / 8.0, 1.0, 32.0] {
        let to = world();
        let at = |x: f64, y: f64, z: f64| [x * scale, y * scale, z * scale];
        let cube = boxed(&to, [0.0; 3], at(8.0, 8.0, 8.0));
        let other = boxed(&to, at(2.0, 3.0, 6.0), at(5.0, 5.0, 9.0));
        let case = Case::new(&cube, &other);
        let square = scale * scale;
        let (_, found) = split_and_part(&case, 0);
        assert_areas(&found, &[&[6.0 * square, 58.0 * square]]);
    }
}

/// `body` after its faces are split along the arcs with `other`, and the areas
/// of the faces that are on a cylinder and have a hole.
fn windowed(body: &Body, other: &Body) -> (Body, Vec<f64>) {
    let made = split_and_part(&Case::new(body, other), 0).0.body;
    let pierced = holed_walls(&made);
    (made, pierced)
}

fn holed_walls(body: &Body) -> Vec<f64> {
    let faces = body.faces().iter();
    let walls = faces.filter(|(_, f)| {
        f.surface().as_any().is::<geometry::Cylinder>() && !f.inner_loops().is_empty()
    });
    walls.map(|(face, _)| area(body, face)).collect()
}

// A bar out through the wall of a drum, or of a hole in a plate, leaves a window
// in it, with a patch of its own. The cuts pass the window on either side, at
// the tolerance too, and go through it.
#[test]
fn a_window_in_a_wall_goes_to_the_piece_that_it_is_in() {
    let to = world();
    let window = 8.0 * 0.25_f64.asin();
    // The seam is on the other side.
    let shaft = drum(&to, [0.0; 3], 8.0, PI);
    let hole = frame(&to, [0.0; 3], [0.0, 0.0, 1.0], [-1.0, 0.0, 0.0]);
    let outline = polygon(&hole, &rectangle([[-6.0; 2], [6.0; 2]]));
    let bored = plate(&hole, outline, vec![round(&hole, [0.0; 2], 2.0)], 8.0);
    for body in [shaft, bored] {
        let bar = boxed(&to, [0.0, -0.5, 3.0], [4.0, 0.5, 5.0]);
        let (body, walls) = windowed(&body, &bar);
        assert_areas(&[walls], &[&[32.0 * PI - window]]);
        for turned in [false, true] {
            let part = |low: f64, high: f64| {
                let wide = boxed(&to, [-9.0, -9.0, low], [9.0, 9.0, high]);
                let mut case = Case::new(&body, &wide);
                if turned {
                    case.cut[0].body.invert().unwrap();
                }
                let (made, found) = split_and_part(&case, 0);
                (holed_walls(&made.body), found)
            };
            let whole = |height: f64| 4.0 * PI * height;
            for (low, high, below) in [(6.0, 9.0, 6.0), (5.0 + T, 9.0, 5.0 + T)] {
                let (walls, found) = part(low, high);
                assert_areas(&[walls], &[&[whole(below) - window]]);
                assert!(
                    found
                        .iter()
                        .any(|a| { (a[0] - whole(8.0 - below)).abs() < 1e-6 && a.len() == 2 })
                );
            }
            let (walls, _) = part(-1.0, 2.0);
            assert_areas(&[walls], &[&[whole(6.0) - window]]);
            let (walls, found) = part(4.0, 9.0);
            assert!(walls.is_empty());
            let half = 0.5 * window;
            for want in [[half; 2], [whole(4.0) - half; 2]] {
                assert!(found.iter().any(|areas| {
                    areas.len() == 2
                        && (areas[0] - want[0]).abs() + (areas[1] - want[1]).abs() < 1e-6
                }));
            }
        }
    }
}
