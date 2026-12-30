use super::*;
use crate::BooleanFault;
use crate::split_faces::Touch;
use geometry::Cylinder;
use topology::StableId;

/// What is at `at` in the names of a refusal.
fn not_manifold(found: Result<Assembled, AssembleError>) -> Vec<EntityRef> {
    match found.map(|made| counts(&made.body)) {
        Err(AssembleError::Fault(BooleanFault::NonManifoldResult { at })) => at,
        found => panic!("{found:?}"),
    }
}

/// The vertex at `at`, by its ID.
fn vertex_at(body: &Body, at: Point3) -> EntityRef {
    let mut found = body.vertices().iter();
    let (vertex, _) = found
        .find(|(_, v)| (v.position() - at).length() < T)
        .unwrap();
    EntityRef::vertex(body.vertices().id(vertex).unwrap())
}

/// The face whose plane `at` is in, by its ID.
fn face_at(body: &Body, at: Point3) -> EntityRef {
    let mut found = body.faces().iter();
    let (face, _) = found
        .find(|(_, f)| {
            let normal = f.surface().normal(0.0, 0.0).unwrap();
            normal
                .dot(at - f.surface().evaluate(0.0, 0.0).unwrap())
                .abs()
                < T
        })
        .unwrap();
    EntityRef::face(body.faces().id(face).unwrap())
}

/// A frame whose three axes all rise at one slope, or all fall.
pub(super) fn on_its_corner(to: &Frame, at: [f64; 3], rises: bool) -> Frame {
    let up = if rises { 1.0 } else { -1.0 } / 3.0_f64.sqrt();
    let (a, b) = (6.0_f64.sqrt().recip(), up.signum() / 2.0_f64.sqrt());
    frame(to, at, [-a, -b, up], [2.0 * a, 0.0, up])
}

#[test]
fn a_corner_that_rests_on_a_face_is_refused_only_where_both_are_kept() {
    for to in near(1.0) {
        let at = to.origin() + to.x_axis() * 3.0 + to.y_axis() * 5.0 + to.z_axis() * 8.0;
        for rises in [true, false] {
            let cube = boxed(&to, [0.0; 3], [8.0; 3]);
            let place = on_its_corner(&to, [3.0, 5.0, 8.0], rises);
            let other = boxed(&place, [0.0; 3], [1.0, 2.0, 3.0]);
            let case = Case::new([&cube, &other]);
            let back = Case::new([&other, &cube]);
            assert!(case.arcs.is_empty());
            let same = |made: Result<Assembled, AssembleError>, volume: f64| {
                let body = made.unwrap().body;
                body.validate_geometry(tolerance()).unwrap();
                let want = if volume == 0.0 { NOTHING } else { BOX };
                assert_eq!(counts(&body), want);
                assert!((measures(&body, 500.0)[0] - volume).abs() < 1e-6);
            };
            let (union, common, less, rest) = (
                case.make(Operation::Union),
                case.make(Operation::Intersection),
                case.make(Operation::Subtraction),
                back.make(Operation::Subtraction),
            );
            let refused = if rises {
                same(common, 0.0);
                same(less, 512.0);
                same(rest, 6.0);
                union
            } else {
                same(union, 512.0);
                same(common, 6.0);
                same(rest, 0.0);
                less
            };
            let names = [face_at(&case.bodies[0], at), vertex_at(&case.bodies[1], at)];
            assert_eq!(not_manifold(refused), names);
        }
    }
}

// A pit in a block ends in a point on the top of a slab that goes all through the
// block. The union drops that part of the top, and keeps the part out of the block.
#[test]
fn a_point_on_a_part_of_a_face_that_is_dropped_is_not_refused() {
    let block = boxed(&world(), [0.0; 3], [8.0; 3]);
    let at = [4.0, 4.5, 6.0];
    let cutter = boxed(&on_its_corner(&world(), at, true), [0.0; 3], [5.0; 3]);
    let pitted = Case::new([&block, &cutter]).make(Operation::Subtraction);
    let pitted = pitted.unwrap().body;
    let slab = boxed(&world(), [-3.0, -3.0, 3.0], [11.0, 11.0, 6.0]).body;
    let pit = (2.0 * 3.0_f64.sqrt()).powi(3) / 6.0;
    for pair in [[&pitted, &slab], [&slab, &pitted]] {
        let case = Case::build(on_one_source(pair, 0), None).unwrap();
        for (operation, want) in [
            (Operation::Union, 512.0 - pit + 588.0 - 192.0),
            (Operation::Intersection, 192.0),
        ] {
            let made = case.make(operation).unwrap();
            assert_sound(&case, &made, false);
            assert!((measures(&made.body, 1000.0)[0] - want).abs() < 1e-4);
        }
    }
    // The block without the slab has the pit and that part of the top.
    let case = Case::build(on_one_source([&pitted, &slab], 0), None).unwrap();
    let names = not_manifold(case.make(Operation::Subtraction));
    let want = [
        vertex_at(&case.bodies[0], p(at)),
        face_at(&case.bodies[1], p(at)),
    ];
    assert_eq!(names, want);
}

// No arc of the solids of these tests is closed on one operand only.
#[test]
fn a_closed_side_sewn_to_an_open_one_joins_all_four_ends() {
    for closed_first in [true, false] {
        for old in 0..3 {
            let mut body = drum(&world(), [0.0; 3], [2.0, 8.0], 0.0).body;
            let cube = boxed(&world(), [20.0; 3], [28.0; 3]).body;
            let mut free = Vec::new();
            let cap = face_at(&body, p([0.0, 0.0, 8.0])).id;
            let cap = body.faces().handle(cap).unwrap();
            free.push(body.remove_face(cap).unwrap());
            body.copy_from_with_new_ids(&cube).unwrap();
            let side = face_at(&body, p([20.0, 24.0, 24.0])).id;
            let side = body.faces().handle(side).unwrap();
            free.push(body.remove_face(side).unwrap());
            let [closed, open] = [free[0], free[1]].map(|h| ends_of(&body, h).unwrap());
            assert!(closed[0] == closed[1] && open[0] != open[1]);
            let stays = [closed[0], open[0], open[1]][old];
            let mut pair = [free[0], free[1]].map(|h| body.halfedges().id(h).unwrap());
            if !closed_first {
                pair.reverse();
            }
            let olds = OldVertices(HashMap::from([(stays, 1)]));
            let edge = sew(&mut body, pair, &olds, None).unwrap();
            let halfedge = body.edges().get(edge).unwrap().halfedge();
            assert_eq!(ends_of(&body, halfedge).unwrap(), [stays; 2]);
        }
    }
}

/// The box from `low` to `high` in the axes of `to`, built in the `which`th of
/// the 24 ways: from each corner along each of its edges. The body is the same
/// but for the IDs and where each loop starts.
pub(super) fn built(to: &Frame, low: [f64; 3], high: [f64; 3], which: usize) -> Solid {
    let (z, x) = (which / 4, which % 4);
    let way = |axis: usize, up: bool| {
        let mut way = [0.0; 3];
        way[axis] = if up { 1.0 } else { -1.0 };
        way
    };
    let z_axis = z / 2;
    let x_axis = (z_axis + 1 + x / 2) % 3;
    let [z, x] = [way(z_axis, z % 2 == 0), way(x_axis, x % 2 == 0)];
    let y = [0, 1, 2].map(|k| {
        let [i, j] = [(k + 1) % 3, (k + 2) % 3];
        z[i] * x[j] - z[j] * x[i]
    });
    let size =
        [x, y, z].map(|way: [f64; 3]| (0..3).map(|k| way[k].abs() * (high[k] - low[k])).sum());
    let from = [0, 1, 2].map(|k| {
        let down = [x, y, z].iter().any(|way| way[k] < 0.0);
        if down { high[k] } else { low[k] }
    });
    let place = frame(to, from, z, x);
    Solid {
        body: block(size, &place, tolerance()).unwrap().body,
        shape: Primitive::block(size, &place, tolerance()).unwrap(),
    }
}

/// A block of `size`, and a box whose corner is on the middle of its top, from
/// outside if it `rises` and else from inside. In both orders, the result that
/// would come to the point twice is refused and the others are made.
fn assert_rests_on_the_middle(to: &Frame, size: [f64; 3], unit: f64, rises: bool, which: usize) {
    let size = size.map(|s| s * unit);
    let middle = [0.5 * size[0], 0.5 * size[1], size[2]];
    let at =
        to.origin() + to.x_axis() * middle[0] + to.y_axis() * middle[1] + to.z_axis() * middle[2];
    let large = built(to, [0.0; 3], size, which);
    let place = on_its_corner(to, middle, rises);
    let small = built(&place, [0.0; 3], [unit; 3], which);
    let volumes = [size.iter().product::<f64>(), unit.powi(3)];
    let what = format!("{size:?} {rises} {which}");
    for order in [[0, 1], [1, 0]] {
        let solids = order.map(|i| [&large, &small][i]);
        let case = Case::new(solids);
        assert!(case.arcs.is_empty());
        let names = [
            face_at(&case.bodies[order[0]], at),
            vertex_at(&case.bodies[order[1]], at),
        ];
        for operation in OPERATIONS {
            // What the result is made of: the large block, the box, or nothing.
            let kept = match (operation, rises) {
                (Operation::Union, true) => None,
                (Operation::Union, false) => Some(volumes[0]),
                (Operation::Intersection, true) => Some(0.0),
                (Operation::Intersection, false) => Some(volumes[1]),
                (Operation::Subtraction, true) => Some(volumes[order[0]]),
                (Operation::Subtraction, false) => (order[0] == 1).then_some(0.0),
            };
            let made = case.make(operation);
            let Some(volume) = kept else {
                let found = not_manifold(made);
                assert!(names.iter().all(|name| found.contains(name)), "{what}");
                continue;
            };
            let body = made.unwrap().body;
            body.validate_geometry(tolerance()).unwrap();
            let want = if volume == 0.0 { NOTHING } else { BOX };
            assert_eq!(counts(&body), want, "{what} {operation:?}");
            let found = measures(&body, volumes[0])[0];
            assert!(
                (found - volume).abs() <= 1e-8 * volumes[0],
                "{what} {found}"
            );
        }
    }
}

// The middle of a face is where a point is looked for first. The plate's top is
// one of its two largest faces, so it is always one that speaks for the body.
#[test]
fn a_corner_on_the_middle_of_a_plate_does_not_stop_the_body_being_placed() {
    for unit in [0.125, 1.0, 1000.0] {
        for to in near(unit) {
            for rises in [true, false] {
                assert_rests_on_the_middle(&to, [8.0, 8.0, 2.0], unit, rises, 0);
            }
        }
    }
}

// All faces of a cube are as large, so their IDs say which two speak for it. In
// the 24 ways of building it each of them is the one that is touched.
#[test]
fn a_corner_on_the_middle_of_a_face_gives_one_outcome_in_every_build_order() {
    for which in 0..24 {
        for rises in [true, false] {
            assert_rests_on_the_middle(&world(), [8.0; 3], 1.0, rises, which);
        }
    }
    for unit in [0.125, 1.0, 1000.0] {
        for to in near(unit) {
            for which in [0, 7, 14, 21] {
                assert_rests_on_the_middle(&to, [8.0; 3], unit, true, which);
            }
        }
    }
}

// The touched top is split as well, around where the second box comes through.
#[test]
fn a_corner_on_the_middle_of_a_piece_of_a_face_does_not_stop_it_being_placed() {
    let plate = boxed(&world(), [0.0; 3], [8.0, 8.0, 2.0]);
    let mut tools = boxed(
        &on_its_corner(&world(), [4.0, 4.0, 2.0], true),
        [0.0; 3],
        [1.0; 3],
    );
    let through = boxed(&world(), [6.0, 1.0, 1.0], [7.0, 2.0, 3.0]);
    tools.body.copy_from_with_new_ids(&through.body).unwrap();
    for solids in [[&plate, &tools], [&tools, &plate]] {
        let case = Case::new(solids);
        let made = case.make(Operation::Intersection).unwrap();
        assert_sound(&case, &made, false);
        assert!((measures(&made.body, 128.0)[0] - 1.0).abs() < 1e-6);
    }
    let case = Case::new([&plate, &tools]);
    let made = case.make(Operation::Subtraction).unwrap();
    assert_sound(&case, &made, false);
    assert!((measures(&made.body, 128.0)[0] - 127.0).abs() < 1e-6);
}

/// A square bar of half height 3 along x, with an edge on top, from -`half` to
/// `half`, whose axis is at `z`; or one along y.
pub(super) fn ridge(along_y: bool, half: f64, z: f64) -> Solid {
    let s = 0.5_f64.sqrt();
    let (origin, axis) = if along_y {
        ([0.0, -half, z], [0.0, 1.0, 0.0])
    } else {
        ([-half, 0.0, z], [1.0, 0.0, 0.0])
    };
    let side = if along_y { [s, 0.0, s] } else { [0.0, s, s] };
    let place = frame(&world(), origin, axis, side);
    let w = 3.0 * s;
    boxed(&place, [-w, -w, 0.0], [w, w, 2.0 * half])
}

#[test]
fn a_bar_that_rests_with_an_edge_on_an_edge_is_refused_only_where_both_are_kept() {
    let (low, high) = (ridge(false, 10.0, 0.0), ridge(true, 9.0, 6.0));
    let case = Case::new([&low, &high]);
    assert!(case.arcs.is_empty());
    assert_eq!(not_manifold(case.make(Operation::Union)).len(), 2);
    assert_eq!(
        counts(&case.make(Operation::Intersection).unwrap().body),
        NOTHING
    );
    let made = case.make(Operation::Subtraction).unwrap();
    assert_sound(&case, &made, false);
    // The edge was cut where the other one rests on it.
    assert_eq!(counts(&made.body), [9, 13, 6, 6, 1, 0]);
    assert!((measures(&made.body, 360.0)[0] - 360.0).abs() < 1e-6);
}

// Four arcs meet at the top, where the two ridges cross, and at the bottom. What
// is left of one bar is two parts that meet in those two points.
#[test]
fn bars_whose_edges_cross_make_a_union_and_leave_two_parts_that_touch() {
    let bars = [ridge(false, 10.0, 0.0), ridge(true, 9.0, 0.0)];
    let case = Case::new([&bars[0], &bars[1]]);
    assert_eq!(case.arcs.len(), 8);
    let common = case.make(Operation::Intersection).unwrap();
    assert_sound(&case, &common, false);
    // Two pyramids on one square.
    assert_eq!(counts(&common.body), [6, 12, 8, 8, 1, 0]);
    assert!((measures(&common.body, 700.0)[0] - 72.0).abs() < 1e-6);

    let union = case.make(Operation::Union).unwrap();
    assert_sound(&case, &union, false);
    // Four ends of four corners each, and the six points where edges cross.
    assert_eq!(counts(&union.body), [22, 40, 20, 20, 1, 0]);
    assert!((measures(&union.body, 700.0)[0] - (684.0 - 72.0)).abs() < 1e-6);

    for solids in [[&bars[0], &bars[1]], [&bars[1], &bars[0]]] {
        let names = not_manifold(Case::new(solids).make(Operation::Subtraction));
        assert_eq!(names.len(), 2);
        assert_ne!(names[0], names[1]);
    }
}

/// How many parts the ball round `at` is in, inside the result and outside: the
/// result is a solid there if there is one of each.
fn parts(shapes: [&Primitive; 2], operation: Operation, at: Point3) -> [usize; 2] {
    const ROWS: usize = 90;
    const COLUMNS: usize = 180;
    let place = |row: usize, column: usize| {
        let (sin, cos) = (PI * (row as f64 + 0.5) / ROWS as f64).sin_cos();
        let (y, x) = (2.0 * PI * column as f64 / COLUMNS as f64).sin_cos();
        let to = at + Vector3::new(sin * x, sin * y, cos) * 0.5;
        let [a, b] = shapes.map(|shape| shape.classify(to, 0.0).unwrap());
        result(operation, a, b) == Membership::Inside
    };
    let inside: Vec<bool> = (0..ROWS * COLUMNS)
        .map(|i| place(i / COLUMNS, i % COLUMNS))
        .collect();
    let mut seen = vec![false; inside.len()];
    let mut found = [0; 2];
    for start in 0..inside.len() {
        if seen[start] {
            continue;
        }
        seen[start] = true;
        let mut queue = vec![start];
        while let Some(i) = queue.pop() {
            let (row, column) = (i / COLUMNS, i % COLUMNS);
            let mut next = vec![
                row * COLUMNS + (column + 1) % COLUMNS,
                row * COLUMNS + (column + COLUMNS - 1) % COLUMNS,
            ];
            // Over a pole is the other side of the same row.
            next.push(if row > 0 {
                i - COLUMNS
            } else {
                (column + COLUMNS / 2) % COLUMNS
            });
            next.push(if row + 1 < ROWS {
                i + COLUMNS
            } else {
                row * COLUMNS + (column + COLUMNS / 2) % COLUMNS
            });
            for j in next {
                if !seen[j] && inside[j] == inside[start] {
                    seen[j] = true;
                    queue.push(j);
                }
            }
        }
        found[usize::from(!inside[start])] += 1;
    }
    found
}

/// Puts a turned box with a corner on `on` of the cube of 8, `off` away from it, or
/// with the middle of an edge there, and compares every result with the solids.
/// Returns how many were made, and how many were refused as they touch
/// themselves there.
fn assert_turned(on: [f64; 3], off: f64, corner: bool, seeds: std::ops::Range<u64>) -> [usize; 2] {
    let mut seen = [0; 2];
    for seed in seeds {
        let mut random = Placements::new(seed, 50.0, tolerance()).unwrap();
        let mut rng = Rng::new(seed);
        let way = random.general();
        let at = p(on) + way.y_axis() * off;
        let place = Frame::new(at, way.z_axis(), way.x_axis(), tolerance()).unwrap();
        let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
        let low = if corner { 0.0 } else { -1.5 };
        let other = boxed(&place, [low, 0.0, 0.0], [low + 3.0, 4.0, 5.0]);
        for (first, second) in [(&cube, &other), (&other, &cube)] {
            let bodies = on_one_source([&first.body, &second.body], 0);
            // Something else of the two can be within the guard band.
            let Ok(case) = Case::build(bodies, None) else {
                continue;
            };
            let shapes = [&first.shape, &second.shape];
            let mut volumes = Vec::new();
            for operation in OPERATIONS {
                let [inside, outside] = parts(shapes, operation, p(on));
                let made = match case.make(operation) {
                    Ok(made) => made,
                    found => {
                        assert!(!not_manifold(found).is_empty());
                        assert!(inside > 1 || outside > 1, "{seed} {operation:?}");
                        seen[1] += 1;
                        continue;
                    }
                };
                assert!(inside <= 1 && outside <= 1, "{seed} {operation:?}");
                assert_sound(&case, &made, false);
                assert_membership(&made.body, operation, shapes, (p(on), 5.0), (&mut rng, 20));
                volumes.push((operation, measures(&made.body, 572.0)[0]));
                seen[0] += 1;
            }
            let of = |want| volumes.iter().find(|(o, _)| *o == want).map(|(_, v)| *v);
            let common = of(Operation::Intersection).unwrap();
            let own = measures(&first.body, 572.0)[0];
            for (operation, want) in [
                (Operation::Union, 572.0 - common),
                (Operation::Subtraction, own - common),
            ] {
                if let Some(found) = of(operation) {
                    assert!((found - want).abs() < 200.0 * T, "{found} {want}");
                }
            }
        }
    }
    seen
}

fn assert_places(corner: bool) {
    let mut all = [0; 2];
    for on in [[3.0, 5.0, 8.0], [3.0, 8.0, 8.0], [8.0; 3]] {
        for off in [0.0, 0.4 * T] {
            let seen = assert_turned(on, off, corner, 0..4);
            all = [all[0] + seen[0], all[1] + seen[1]];
        }
    }
    assert!(all[0] > 80 && all[1] > 5, "{all:?}");
}

#[test]
fn a_corner_on_a_face_an_edge_and_a_corner_agrees_with_the_solids() {
    assert_places(true);
}

#[test]
fn an_edge_on_a_face_an_edge_and_a_corner_agrees_with_the_solids() {
    assert_places(false);
}

/// A turn for a cube of 3 with a corner on that of the cube of 8 where no result
/// touches itself.
pub(super) fn whole_turn() -> Frame {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]).shape;
    let is_whole = |way: &Frame| {
        let shape = on_the_corner(way, 0.0).shape;
        [[&cube, &shape], [&shape, &cube]].iter().all(|&shapes| {
            let mut found = OPERATIONS.iter().map(|&o| parts(shapes, o, p([8.0; 3])));
            found.all(|parts| parts == [1, 1])
        })
    };
    let mut random = Placements::new(1, 50.0, tolerance()).unwrap();
    let mut ways = (0..100).map(|_| random.general());
    ways.find(is_whole).unwrap()
}

/// A cube of 3 turned that way, with a corner `off` over that of the cube of 8.
pub(super) fn on_the_corner(way: &Frame, off: f64) -> Solid {
    let at = p([8.0, 8.0, 8.0 + off]);
    let place = Frame::new(at, way.z_axis(), way.x_axis(), tolerance()).unwrap();
    boxed(&place, [0.0; 3], [3.0; 3])
}

#[test]
fn two_corners_become_one_vertex_up_to_the_tolerance() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]);
    let way = whole_turn();
    for off in [0.0, 0.5 * T, T - 1e-12] {
        let other = on_the_corner(&way, off);
        for solids in [[&cube, &other], [&other, &cube]] {
            let case = Case::new(solids);
            let index = case.vertices.iter().position(|v| v.old.len() == 2).unwrap();
            for operation in OPERATIONS {
                let made = case.make(operation).unwrap();
                assert_sound(&case, &made, false);
                let vertex = made.body.vertices().get(made.vertices[index].unwrap());
                let at = vertex.unwrap().position();
                assert_eq!(at, case.vertices[index].position);
                let there = made.body.vertices().iter();
                let there = there.filter(|(_, v)| (v.position() - at).length() < 2.0 * T);
                assert_eq!(there.count(), 1);
            }
        }
    }
    // Not one, and too near to be two.
    let bodies = on_one_source([&cube.body, &on_the_corner(&way, T).body], 0);
    let found = Case::build(bodies, None).err().unwrap();
    assert!(found.contains("AmbiguousVertices"), "{found}");
}

/// The cube of 8, and a cube of 3 whose edges end 2.5 tolerances from its vertex at
/// the corner, which is as far again from the vertex of the first. Both vertices
/// store 4 tolerances.
fn loose_corners(random: &mut Placements) -> [Body; 2] {
    let (way, off) = (random.general(), random.general().z_axis() * (2.5 * T));
    let corner = p([8.0; 3]);
    let at = corner + off * 2.0;
    let place = Frame::new(at, way.z_axis(), way.x_axis(), tolerance()).unwrap();
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    let other = boxed(&place, [0.0; 3], [3.0; 3]).body;
    [(cube, corner, corner), (other, at, corner + off)].map(|(body, from, to)| {
        let mut record = body.record().unwrap();
        let mut there = record.vertices.iter_mut();
        let vertex = there.find(|v| (v.position - from).length() < T).unwrap();
        (vertex.position, vertex.tolerance) = (to, Some(4.0 * T));
        let body = Body::from_record(&record, IdSource::new(), tolerance()).unwrap();
        body.validate_geometry(tolerance()).unwrap();
        body
    })
}

// Neither vertex alone reaches the ends of the edges of both. In most such pairs an
// edge meets a face too far from the vertices to be one with them, which is
// refused before; these are some where none does.
#[test]
fn a_vertex_of_two_covers_the_ends_of_the_edges_of_both() {
    for seed in [15, 152, 679, 708, 709, 790] {
        let mut random = Placements::new(seed, 50.0, tolerance()).unwrap();
        let [cube, other] = loose_corners(&mut random);
        let case = Case::build(on_one_source([&cube, &other], 0), None).unwrap();
        let index = case.vertices.iter().position(|v| v.old.len() == 2).unwrap();
        let want = case.vertices[index].tolerance;
        assert!((want.unwrap() - 5.0 * T).abs() < 1e-9);
        for operation in OPERATIONS {
            let made = case.make(operation).unwrap();
            assert_sound(&case, &made, false);
            let vertex = made.vertices[index].unwrap();
            let vertex = made.body.vertices().get(vertex).unwrap();
            assert_eq!(vertex.tolerance(), want);
        }
    }
}

/// Something of a body that is off its place by tolerances that are stored: the
/// vertex at `from` is moved by `shift`.
struct Loose {
    from: Point3,
    shift: Vector3,
    vertex: Option<f64>,
    edges: Option<f64>,
}

fn loosened(body: &Body, loose: &Loose) -> Body {
    let mut record = body.record().unwrap();
    let mut there = record.vertices.iter_mut();
    let vertex = there.find(|v| (v.position - loose.from).length() < T);
    let vertex = vertex.unwrap();
    vertex.position = vertex.position + loose.shift;
    vertex.tolerance = loose.vertex;
    for edge in &mut record.edges {
        edge.tolerance = loose.edges;
    }
    let body = Body::from_record(&record, IdSource::new(), tolerance()).unwrap();
    body.validate_geometry(tolerance()).unwrap();
    body
}

/// The cube of 8, and a box whose corner is `gap` off the top, out of the cube if
/// it `rises` and else in it, and loosened there: the vertex is `shift` farther
/// off.
fn resting(rises: bool, [gap, shift]: [f64; 2], [vertex, edges]: [Option<f64>; 2]) -> [Body; 2] {
    let up = if rises { 1.0 } else { -1.0 };
    let from = [3.0, 5.0, 8.0 + up * gap];
    let place = on_its_corner(&world(), from, rises);
    let loose = Loose {
        from: p(from),
        shift: Vector3::new(0.0, 0.0, up * shift),
        vertex,
        edges,
    };
    let other = boxed(&place, [0.0; 3], [1.0, 2.0, 3.0]).body;
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    [cube, loosened(&other, &loose)]
}

/// That the two touch in one point: the result that would come to it twice is
/// refused, and the others are made.
fn assert_rests([cube, other]: [&Body; 2], rises: bool, what: &str) {
    for order in [0, 1] {
        let mut pair = [cube, other];
        pair.rotate_left(order);
        let case = Case::build(on_one_source(pair, 0), None).unwrap();
        assert!(case.arcs.is_empty());
        assert_eq!(case.vertices.len(), 1, "{what}");
        for operation in OPERATIONS {
            let refused = match operation {
                Operation::Union => rises,
                Operation::Intersection => false,
                Operation::Subtraction => !rises && order == 0,
            };
            let made = case.make(operation);
            if refused {
                let names = not_manifold(made);
                assert_eq!(names.len(), 2, "{what}");
                let face = face_at(&case.bodies[order], p([3.0, 5.0, 8.0]));
                assert_eq!(names[order], face, "{what}");
            } else {
                assert_sound(&case, &made.unwrap(), false);
            }
        }
    }
}

#[test]
fn a_loose_vertex_whose_edges_end_on_a_face_rests_on_it() {
    for rises in [true, false] {
        for off in [T - 1e-9, T, T + 1e-9, 2.5 * T, 4.0 * T - 1e-9] {
            for shift in [off, -off] {
                let [cube, other] = resting(rises, [0.0, shift], [Some(4.0 * T), None]);
                assert_rests([&cube, &other], rises, &format!("{rises} {}", shift / T));
            }
        }
    }
}

#[test]
fn loose_edges_that_end_near_a_face_rest_on_it() {
    for rises in [true, false] {
        for gap in [T - 1e-9, T, T + 1e-9, 2.5 * T, 4.0 * T - 1e-9] {
            // The edges alone may store what covers the gap.
            for vertex in [None, Some(4.0 * T)] {
                let [cube, other] = resting(rises, [gap, 0.0], [vertex, Some(4.0 * T)]);
                assert_rests([&cube, &other], rises, &format!("{rises} {}", gap / T));
            }
        }
        // Past what is stored the two are apart, or one is in the other.
        let gap = 4.0 * T + 1e-9;
        let stored = [Some(4.0 * T); 2];
        let [cube, other] = resting(rises, [gap, 0.0], stored);
        let case = Case::build(on_one_source([&cube, &other], 0), None).unwrap();
        assert!(case.vertices.is_empty());
        let operation = if rises {
            Operation::Union
        } else {
            Operation::Subtraction
        };
        let made = case.make(operation).unwrap();
        assert_sound(&case, &made, !rises);
        assert_eq!(counts(&made.body), both(BOX, BOX));
    }
}

// The vertex is then farther from the face than any one stored tolerance.
#[test]
fn a_loose_vertex_of_loose_edges_rests_on_a_face_that_only_both_reach() {
    for rises in [true, false] {
        for shift in [T, T + 1e-9, 3.0 * T, 4.0 * T - 1e-9] {
            let [cube, other] = resting(rises, [3.0 * T, shift], [Some(4.0 * T); 2]);
            assert_rests([&cube, &other], rises, &format!("{rises} {}", shift / T));
        }
    }
}

// The pit of the test above, whose point is off the top of the slab.
#[test]
fn a_loose_point_on_a_face_in_pieces_is_judged_by_the_piece_it_is_on() {
    let block = boxed(&world(), [0.0; 3], [8.0; 3]);
    let at = p([4.0, 4.5, 6.0]);
    let cutter = boxed(
        &on_its_corner(&world(), [4.0, 4.5, 6.0], true),
        [0.0; 3],
        [5.0; 3],
    );
    let pitted = Case::new([&block, &cutter]).make(Operation::Subtraction);
    let pitted = pitted.unwrap().body;
    let stored = Some(4.0 * T);
    for (gap, shift, edges) in [
        (0.0, T, None),
        (0.0, 3.0 * T, None),
        (0.0, -3.0 * T, None),
        (3.0 * T, 0.0, stored),
        (3.0 * T, 3.0 * T, stored),
    ] {
        let loose = Loose {
            from: at,
            shift: Vector3::new(0.0, 0.0, shift),
            vertex: stored,
            edges,
        };
        let pitted = loosened(&pitted, &loose);
        let slab = boxed(&world(), [-3.0, -3.0, 3.0], [11.0, 11.0, 6.0 - gap]).body;
        for pair in [[&pitted, &slab], [&slab, &pitted]] {
            let case = Case::build(on_one_source(pair, 0), None).unwrap();
            for operation in [Operation::Union, Operation::Intersection] {
                assert_sound(&case, &case.make(operation).unwrap(), false);
            }
        }
        let case = Case::build(on_one_source([&pitted, &slab], 0), None).unwrap();
        let names = not_manifold(case.make(Operation::Subtraction));
        let face = face_at(&case.bodies[1], at + Vector3::new(0.0, 0.0, -gap));
        assert_eq!(names, [vertex_at(&case.bodies[0], at + loose.shift), face]);
    }
}

/// A block round the origin, 6 up to the lowest point of its top. The top is three
/// planes that rise from there by 0.06, and has no other vertex near. The vertex
/// there stores ten tolerances.
fn dished() -> Body {
    let mut above: Option<Body> = None;
    for (i, turn) in [0.0, 2.0 * PI / 3.0, 4.0 * PI / 3.0]
        .into_iter()
        .enumerate()
    {
        let (sin, cos) = f64::sin_cos(turn);
        let up = [-0.06 * cos, -0.06 * sin, 1.0];
        let place = frame(&world(), [0.0, 0.0, 6.0], up, RIGHT);
        let wide = 9.0 + 4.0 * i as f64;
        let part = boxed(&place, [-wide, -wide, 0.0], [wide, wide, wide]).body;
        above = Some(match above {
            None => part,
            Some(above) => combined([&above, &part], Operation::Intersection),
        });
    }
    let block = boxed(&world(), [-4.5, -3.5, 0.0], [3.5, 4.5, 8.0]).body;
    let loose = Loose {
        from: p([0.0, 0.0, 6.0]),
        shift: Vector3::new(0.0, 0.0, 0.0),
        vertex: Some(10.0 * T),
        edges: None,
    };
    loosened(
        &combined([&block, &above.unwrap()], Operation::Subtraction),
        &loose,
    )
}

fn combined(pair: [&Body; 2], operation: Operation) -> Body {
    let case = Case::build(on_one_source(pair, 0), None).unwrap();
    case.make(operation).unwrap().body
}

// A small box is over the lowest point of the dish, by more than the vertex there
// stores and less than that and the tolerance of its edges together. Its underside
// is kept. The top of the slab, which the point is on, is not.
#[test]
fn a_kept_face_in_reach_that_the_point_is_not_on_does_not_count() {
    let dish = dished();
    let volume = measures(&dish, 400.0)[0];
    let mut slab = boxed(&world(), [-8.0, -7.0, 3.0], [10.0, 11.0, 6.0]).body;
    let (half, low) = (80.0 * T, 6.0 + 10.5 * T);
    let small = boxed(&world(), [-half, -half, low], [half, half, low + 1.0]).body;
    slab.copy_from_with_new_ids(&small).unwrap();

    let want = volume + 3.0 * (18.0 * 18.0 - 64.0) + 4.0 * half * half;
    for pair in [[&dish, &slab], [&slab, &dish]] {
        let case = Case::build(on_one_source(pair, 0), None).unwrap();
        let rests = |new: &&NewVertex| (new.position - p([0.0, 0.0, 6.0])).length() < T;
        let listed = &case.vertices.iter().find(rests).unwrap().faces;
        // The three of the dish and one of the slab.
        assert_eq!(listed.len(), 4);
        let made = case.make(Operation::Union).unwrap();
        assert_sound(&case, &made, false);
        assert_eq!(made.body.shells().len(), 2);
        assert!((measures(&made.body, 1000.0)[0] - want).abs() < 1e-4);
    }
}

/// The face on a cylinder, by its ID.
fn side_of(body: &Body) -> StableId {
    let mut found = body.faces().iter();
    let (face, _) = found
        .find(|(_, f)| f.surface().as_any().is::<Cylinder>())
        .unwrap();
    body.faces().id(face).unwrap()
}

#[test]
fn a_loose_corner_rests_on_the_side_of_a_drum() {
    let (sin, cos) = 0.7_f64.sin_cos();
    let outward = frame(
        &world(),
        [4.0 * cos, 4.0 * sin, 3.0],
        [cos, sin, 0.0],
        [0.0, 0.0, 1.0],
    );
    let stored = Some(4.0 * T);
    let barrel = drum(&world(), [0.0; 3], [4.0, 8.0], 0.0).body;
    for (gap, shift, edges) in [
        (0.0, 3.0 * T, None),
        (0.0, -3.0 * T, None),
        (3.0 * T, 0.0, stored),
        (3.0 * T, 3.0 * T, stored),
    ] {
        let place = on_its_corner(&outward, [0.0, 0.0, gap], true);
        let loose = Loose {
            from: place.origin(),
            shift: outward.z_axis() * shift,
            vertex: stored,
            edges,
        };
        let other = loosened(&boxed(&place, [0.0; 3], [1.0, 2.0, 3.0]).body, &loose);
        for (pair, side) in [([&barrel, &other], 0), ([&other, &barrel], 1)] {
            let case = Case::build(on_one_source(pair, 0), None).unwrap();
            assert!(case.arcs.is_empty());
            // Only the drum is told of the touch, with what the corner stores.
            let at = case.vertices[0].position;
            let wall = Touch {
                face: side_of(&case.bodies[side]),
                at,
                tolerance: case.vertices[0].tolerance,
            };
            assert!(wall.tolerance.is_some_and(|t| t >= 4.0 * T));
            assert_eq!(case.splits[side].touches, [wall]);
            assert!(case.splits[1 - side].touches.is_empty());
            assert_eq!(not_manifold(case.make(Operation::Union)).len(), 2);
            for operation in [Operation::Intersection, Operation::Subtraction] {
                assert_sound(&case, &case.make(operation).unwrap(), false);
            }
        }
    }
}
