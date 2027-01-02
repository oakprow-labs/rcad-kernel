//! Which groups of faces a boolean keeps.
//!
//! The areas and volumes are closed forms. Whether a group bounds the result is
//! told from points a step to either side of its faces, by the sizes and the
//! placement of both solids alone.

use super::*;
use crate::Operation;
use crate::face_groups::choose::{
    Choice, ChooseError, ChosenGroup, Side, choice, choose_groups, placed_groups,
};
use crate::locate_solid::PointInSolidError;
use crate::new_vertices::NewVertexError;
use crate::test_lean::{Off, cut_at_a_lean};
use topology::BodyKind;

const OPERATIONS: [Operation; 3] = [
    Operation::Union,
    Operation::Intersection,
    Operation::Subtraction,
];

#[test]
fn the_table_of_what_is_kept_and_turned_over() {
    use Choice::{Drop, Keep, TurnOver};
    use Operand::{First, Second};
    use Operation::{Intersection, Subtraction, Union};
    use Side::{Inside, Outside};
    for (operation, operand, side, want) in [
        (Union, First, Inside, Drop),
        (Union, First, Outside, Keep),
        (Union, Second, Inside, Drop),
        (Union, Second, Outside, Keep),
        (Intersection, First, Inside, Keep),
        (Intersection, First, Outside, Drop),
        (Intersection, Second, Inside, Keep),
        (Intersection, Second, Outside, Drop),
        (Subtraction, First, Inside, Drop),
        (Subtraction, First, Outside, Keep),
        (Subtraction, Second, Inside, TurnOver),
        (Subtraction, Second, Outside, Drop),
    ] {
        let found = choice(operation, operand, side);
        assert_eq!(found, want, "{operation:?} {operand:?} {side:?}");
    }
}

#[test]
fn the_table_of_what_is_kept_where_faces_are_on_one_another() {
    use Choice::{Drop, Keep};
    use Operand::{First, Second};
    use Operation::{Intersection, Subtraction, Union};
    use Side::{OnOpposite, OnSame};
    for (operation, operand, side, want) in [
        (Union, First, OnSame, Keep),
        (Union, First, OnOpposite, Drop),
        (Union, Second, OnSame, Drop),
        (Union, Second, OnOpposite, Drop),
        (Intersection, First, OnSame, Keep),
        (Intersection, First, OnOpposite, Drop),
        (Intersection, Second, OnSame, Drop),
        (Intersection, Second, OnOpposite, Drop),
        (Subtraction, First, OnSame, Drop),
        (Subtraction, First, OnOpposite, Keep),
        (Subtraction, Second, OnSame, Drop),
        (Subtraction, Second, OnOpposite, Drop),
    ] {
        let found = choice(operation, operand, side);
        assert_eq!(found, want, "{operation:?} {operand:?} {side:?}");
    }
}

/// A solid at an edge: the eighths of a turn from `from` on, `span` of them.
#[derive(Clone, Copy)]
struct Wedge {
    from: u32,
    span: u32,
}

impl Wedge {
    fn holds(self, eighth: u32) -> bool {
        (eighth + 8 - self.from) % 8 < self.span
    }

    /// Its two faces: the way each goes, and whether the solid is the way round
    /// from it.
    fn faces(self) -> [(u32, bool); 2] {
        [(self.from, true), ((self.from + self.span) % 8, false)]
    }
}

/// The side of `other` that a face of a wedge is on.
fn side_at((way, ahead): (u32, bool), other: Wedge) -> Side {
    match other.faces().iter().find(|face| face.0 == way) {
        Some(face) if face.1 == ahead => Side::OnSame,
        Some(_) => Side::OnOpposite,
        None if other.holds(way) => Side::Inside,
        None => Side::Outside,
    }
}

// What is kept of the two faces of each is the boundary of the regularised set
// operation of the two solids, facing the way it faces.
#[test]
fn the_table_keeps_the_boundary_of_every_two_wedges_round_an_edge() {
    let wedges: Vec<_> = (0..8)
        .flat_map(|from| (1..8).map(move |span| Wedge { from, span }))
        .collect();
    let mut overlapped = 0;
    for &a in &wedges {
        for &b in &wedges {
            let sides = [
                a.faces().map(|f| side_at(f, b)),
                b.faces().map(|f| side_at(f, a)),
            ];
            let on = sides[0]
                .iter()
                .any(|side| matches!(side, Side::OnSame | Side::OnOpposite));
            overlapped += u32::from(on);
            for operation in OPERATIONS {
                let mut kept = [Vec::new(), Vec::new()];
                for (i, (wedge, operand)) in [(a, Operand::First), (b, Operand::Second)]
                    .into_iter()
                    .enumerate()
                {
                    for ((way, ahead), side) in wedge.faces().into_iter().zip(sides[i]) {
                        match choice(operation, operand, side) {
                            Choice::Keep => kept[i].push((way, ahead)),
                            Choice::TurnOver => kept[i].push((way, !ahead)),
                            Choice::Drop => {}
                        }
                    }
                }
                let inside = |eighth| match operation {
                    Operation::Union => a.holds(eighth) || b.holds(eighth),
                    Operation::Intersection => a.holds(eighth) && b.holds(eighth),
                    Operation::Subtraction => a.holds(eighth) && !b.holds(eighth),
                };
                let boundary: Vec<_> = (0..8)
                    .filter(|&way| inside(way) != inside((way + 7) % 8))
                    .map(|way| (way, inside(way)))
                    .collect();
                if on {
                    assert!(kept[1].len() < 2, "{operation:?}");
                }
                let mut all = kept.concat();
                all.sort_unstable();
                assert_eq!(all, boundary, "{operation:?}");
            }
        }
    }
    assert!(overlapped > 0);
}

/// Two solids, and what is known of them.
struct Known {
    solids: [Solid; 2],
    /// Of each solid, and of what is in both.
    volumes: [f64; 2],
    common: f64,
    /// The area of each solid in the other, and out of it.
    areas: [[f64; 2]; 2],
    /// How far off a measure may be, in parts of it.
    off: f64,
}

impl Known {
    fn size(&self) -> f64 {
        self.volumes[0] + self.volumes[1]
    }
}

/// A point of a face, and those a step ahead of it and behind, as its solid has
/// it when it is the right way out.
struct Sample {
    face: Handle<Face>,
    beside: [Point3; 2],
}

const STEP: f64 = 16.0 * T;

/// Points all over the faces of an operand that are well clear of the other's
/// boundary, so that a step does not cross it.
fn beside_faces(body: &Body, other: &Primitive, inside_out: bool) -> Vec<Sample> {
    let mut found = Vec::new();
    for (face, entity) in body.faces().iter() {
        let surface = entity.surface();
        for at in samples(body, face, 14) {
            if other.classify(at, 2.0 * STEP).unwrap() == Membership::InBand {
                continue;
            }
            let (u, v) = search::place_of(surface, at);
            let normal = surface.normal(u, v).unwrap();
            let ahead = entity.same_sense() != inside_out;
            let step = normal * if ahead { STEP } else { -STEP };
            let beside = [at + step, at - step];
            found.push(Sample { face, beside });
        }
    }
    found
}

fn result(operation: Operation, first: Membership, second: Membership) -> Membership {
    match operation {
        Operation::Union => first.union(second),
        Operation::Intersection => first.intersection(second),
        Operation::Subtraction => first.difference(second),
    }
}

/// What the solids say is to be done with a group: it bounds the result if that
/// is on one side of it only.
fn want(operation: Operation, shapes: [&Primitive; 2], samples: &[&Sample]) -> Choice {
    let mut seen = Vec::new();
    for sample in samples {
        let beside = sample.beside.map(|at| {
            let [a, b] = shapes.map(|shape| shape.classify(at, 0.5 * STEP).unwrap());
            result(operation, a, b)
        });
        seen.push(match beside {
            [Membership::InBand, _] | [_, Membership::InBand] => continue,
            [Membership::Outside, Membership::Inside] => Choice::Keep,
            [Membership::Inside, Membership::Outside] => Choice::TurnOver,
            _ => Choice::Drop,
        });
    }
    assert!(seen.len() >= 10, "{}", seen.len());
    assert!(seen.iter().all(|&choice| choice == seen[0]));
    seen[0]
}

/// The area of the kept groups of both operands, and the volume they enclose
/// together. Each is to be measured to 1e-10 of `size` on each face.
fn measures(chosen: &[Vec<ChosenGroup>; 2], bodies: [&Body; 2], size: f64) -> [f64; 2] {
    let options = MeasureOptions::default().with_error(1e-10 * size);
    let [mut area, mut volume] = [0.0; 2];
    for (groups, body) in chosen.iter().zip(bodies) {
        for chosen in groups {
            let way = match chosen.choice {
                Choice::Keep => 1.0,
                Choice::TurnOver => -1.0,
                Choice::Drop => continue,
            };
            for &face in &chosen.group.faces {
                area += body.face_area(face, &options).unwrap().value();
                volume += way * body.face_volume(face, &options).unwrap().value();
            }
        }
    }
    [area, volume]
}

/// Compares the choices for a case with the solids, for every operation and with
/// either operand first, also turned inside out.
fn assert_membership(case: &mut Case, shapes: [&Primitive; 2], size: f64) -> Vec<Found> {
    let mut found = Vec::new();
    for inside_out in [false, true] {
        let splits = [0, 1].map(|side| case.split(side));
        let samples =
            [0, 1].map(|side| beside_faces(&splits[side].body, shapes[1 - side], inside_out));
        for order in [[0, 1], [1, 0]] {
            for operation in OPERATIONS {
                let operands = order.map(|i| &case.bodies[i]);
                let of = order.map(|i| &splits[i]);
                let chosen = choose_groups(operation, operands, of, tolerance()).unwrap();
                for (groups, side) in chosen.iter().zip(order) {
                    let faces: usize = groups.iter().map(|c| c.group.faces.len()).sum();
                    assert_eq!(faces, splits[side].body.faces().len());
                    for chosen in groups {
                        let on = |s: &&Sample| chosen.group.faces.contains(&s.face);
                        let own: Vec<_> = samples[side].iter().filter(on).collect();
                        let want = want(operation, order.map(|i| shapes[i]), &own);
                        assert_eq!(chosen.choice, want, "{operation:?} {order:?} {side}");
                    }
                }
                let [area, volume] = measures(&chosen, of.map(|split| &split.body), size);
                let volume = if inside_out { -volume } else { volume };
                found.push(Found {
                    operation,
                    first: order[0],
                    area,
                    volume,
                });
            }
        }
        for body in &mut case.bodies {
            body.invert().unwrap();
        }
        for cut in &mut case.cut {
            cut.body.invert().unwrap();
        }
    }
    found
}

/// What was kept for an operation, with this operand first.
struct Found {
    operation: Operation,
    first: usize,
    area: f64,
    volume: f64,
}

fn assert_measures(found: &[Found], known: &Known) {
    let [[in_first, out_first], [in_second, out_second]] = known.areas;
    let all = known.size();
    assert_eq!(found.len(), 12);
    for found in found {
        let (area, volume) = match (found.operation, found.first) {
            (Operation::Union, _) => (out_first + out_second, all - known.common),
            (Operation::Intersection, _) => (in_first + in_second, known.common),
            (_, 0) => (out_first + in_second, known.volumes[0] - known.common),
            (_, _) => (out_second + in_first, known.volumes[1] - known.common),
        };
        let what = (found.operation, found.first);
        let off = known.off;
        assert!(
            (found.area - area).abs() <= off * (in_first + out_first + in_second + out_second),
            "{what:?}: area {} not {area}",
            found.area
        );
        assert!(
            (found.volume - volume).abs() <= off * all,
            "{what:?}: volume {} not {volume}",
            found.volume
        );
    }
}

fn assert_kept(known: &Known) {
    let [first, second] = &known.solids;
    let mut case = Case::new([first, second]);
    let found = assert_membership(&mut case, [&first.shape, &second.shape], known.size());
    assert_measures(&found, known);
}

/// Turned at random, with its origin up to `reach` from `about` along each axis.
fn turned(random: &mut Placements, about: Point3, reach: f64) -> Frame {
    let way = random.general();
    let off = (way.origin() - p([0.0; 3])) * (reach / random.bound());
    Frame::new(about + off, way.z_axis(), way.x_axis(), tolerance()).unwrap()
}

/// The world, and places turned at random no further than `8 * scale` along each
/// axis. The volume of one group is measured about the origin of the model, and
/// far from there it is much larger than that of the result.
fn near(scale: f64) -> Vec<Frame> {
    let mut random = Placements::new(31, 50.0, tolerance()).unwrap();
    let near = (0..2).map(|_| turned(&mut random, p([0.0; 3]), 8.0 * scale));
    [world()].into_iter().chain(near).collect()
}

/// Those, each with an angle for a seam.
fn seams(scale: f64) -> impl Iterator<Item = (Frame, f64)> {
    near(scale).into_iter().zip([1.0, 0.0, 4.0])
}

/// For the first of two drums: on its axis's side to the other, and twice away.
const DRUM_SEAMS: [f64; 3] = [0.0, 3.5, 4.0];

/// The cube of 8 and a box over its corner.
fn corner(to: &Frame, scale: f64) -> Known {
    let s = |at: [f64; 3]| at.map(|x| x * scale);
    let (a, v) = (scale.powi(2), scale.powi(3));
    Known {
        solids: [
            boxed(to, s([0.0; 3]), s([8.0; 3])),
            boxed(to, s([5.0, 4.0, 6.0]), s([13.0; 3])),
        ],
        volumes: [512.0 * v, 504.0 * v],
        common: 24.0 * v,
        areas: [[26.0 * a, 358.0 * a], [26.0 * a, 356.0 * a]],
        off: 1e-9,
    }
}

/// The cube of 8 and a drum of radius 2 all the way through it.
fn through(to: &Frame, scale: f64, seam: f64) -> Known {
    let s = |at: [f64; 3]| at.map(|x| x * scale);
    let (a, v) = (PI * scale.powi(2), PI * scale.powi(3));
    Known {
        solids: [
            boxed(to, s([0.0; 3]), s([8.0; 3])),
            drum(to, s([4.0, 4.0, -2.0]), [2.0 * scale, 12.0 * scale], seam),
        ],
        volumes: [512.0 * scale.powi(3), 48.0 * v],
        common: 32.0 * v,
        areas: [
            [8.0 * a, 384.0 * scale.powi(2) - 8.0 * a],
            [32.0 * a, 24.0 * a],
        ],
        off: 1e-9,
    }
}

/// Two drums 8 high whose axes are 2 apart, the second 3 up from the first.
fn side_by_side(to: &Frame, scale: f64, radii: [f64; 2], seams: [f64; 2]) -> Known {
    let [r, q] = radii;
    // Half the angle of the part of each wall that is in the other.
    let half = |r: f64, q: f64| ((4.0 + r * r - q * q) / (4.0 * r)).acos();
    let halves = [half(r, q), half(q, r)];
    let piece = |r: f64, half: f64| r * r * (half - half.sin() * half.cos());
    let lens = piece(r, halves[0]) + piece(q, halves[1]);
    let a = scale.powi(2);
    let areas = [0, 1].map(|i| {
        let held = 5.0 * 2.0 * halves[i] * radii[i] + lens;
        [held * a, (TAU * radii[i] * (radii[i] + 8.0) - held) * a]
    });
    let sizes = radii.map(|r| [r * scale, 8.0 * scale]);
    Known {
        solids: [
            drum(to, [0.0; 3], sizes[0], seams[0]),
            drum(to, [2.0 * scale, 0.0, 3.0 * scale], sizes[1], seams[1]),
        ],
        volumes: radii.map(|r| 8.0 * PI * r * r * scale.powi(3)),
        common: 5.0 * lens * scale.powi(3),
        areas,
        off: 1e-9,
    }
}

#[test]
fn two_boxes_that_cross_keep_what_the_solids_say() {
    for to in near(1.0) {
        assert_kept(&corner(&to, 1.0));
        // A slab all across the cube.
        assert_kept(&Known {
            solids: [
                boxed(&to, [0.0; 3], [8.0; 3]),
                boxed(&to, [-1.0, 3.0, -1.0], [9.0, 5.0, 9.0]),
            ],
            volumes: [512.0, 200.0],
            common: 128.0,
            areas: [[64.0, 320.0], [128.0, 152.0]],
            off: 1e-9,
        });
    }
}

#[test]
fn a_box_and_a_drum_keep_what_the_solids_say() {
    for (to, seam) in seams(1.0) {
        assert_kept(&through(&to, 1.0, seam));
        // Half way into the top.
        assert_kept(&Known {
            solids: [
                boxed(&to, [0.0; 3], [8.0; 3]),
                drum(&to, [4.0, 4.0, 4.0], [2.0, 8.0], seam),
            ],
            volumes: [512.0, 32.0 * PI],
            common: 16.0 * PI,
            areas: [[4.0 * PI, 384.0 - 4.0 * PI], [20.0 * PI, 20.0 * PI]],
            off: 1e-9,
        });
    }
}

// The plane leans by an angle whose cosine is 0.96, through (0, 0, 3).
#[test]
fn a_drum_cut_across_at_a_lean_keeps_what_the_solids_say() {
    for (to, seam) in seams(1.0) {
        let place = frame(&to, [0.0, 0.0, 3.0], [0.28, 0.0, 0.96], [0.96, 0.0, -0.28]);
        let round = 4.0 * PI / 0.96;
        assert_kept(&Known {
            solids: [
                drum(&to, [0.0; 3], [2.0, 8.0], seam),
                boxed(&place, [-9.0, -9.0, 0.0], [9.0, 9.0, 12.0]),
            ],
            volumes: [32.0 * PI, 3888.0],
            common: 20.0 * PI,
            areas: [[24.0 * PI, 16.0 * PI], [round, 1512.0 - round]],
            // The fit may be off by the tolerance all the way round.
            off: T,
        });
    }
}

#[test]
fn two_drums_keep_what_the_solids_say() {
    for (to, seam) in near(1.0).iter().zip(DRUM_SEAMS) {
        assert_kept(&side_by_side(to, 1.0, [2.0, 2.0], [seam, 3.0]));
        assert_kept(&side_by_side(to, 1.0, [2.0, 1.5], [seam, 3.0]));
    }
}

#[test]
fn solids_that_do_not_meet_are_kept_whole_or_not_at_all() {
    for (to, seam) in seams(1.0) {
        let cube = || boxed(&to, [0.0; 3], [8.0; 3]);
        assert_kept(&Known {
            solids: [cube(), drum(&to, [12.0, 0.0, 0.0], [2.0, 8.0], seam)],
            volumes: [512.0, 32.0 * PI],
            common: 0.0,
            areas: [[0.0, 384.0], [0.0, 40.0 * PI]],
            off: 1e-9,
        });
        assert_kept(&Known {
            solids: [cube(), drum(&to, [4.0, 4.0, 1.0], [2.0, 6.0], seam)],
            volumes: [512.0, 24.0 * PI],
            common: 24.0 * PI,
            areas: [[0.0, 384.0], [32.0 * PI, 0.0]],
            off: 1e-9,
        });
    }
}

#[test]
fn small_and_large_solids_keep_the_same() {
    for scale in [1.0 / 16.0, 1000.0] {
        for (to, seam) in seams(scale) {
            assert_kept(&corner(&to, scale));
            assert_kept(&through(&to, scale, seam));
        }
    }
    // At a sixteenth, one drum's seam is within the guard band of the other.
    for scale in [1.0 / 8.0, 1000.0] {
        for (to, seam) in near(scale).iter().zip(DRUM_SEAMS) {
            assert_kept(&side_by_side(to, scale, [2.0, 1.5], [seam, 3.0]));
        }
    }
}

// Up to 100 m from the origin. The seed is one where no pair is within the
// guard band, which would be refused.
#[test]
fn boxes_turned_at_random_far_away_keep_what_the_solids_say() {
    let mut random = Placements::new(9, 50.0, tolerance()).unwrap();
    for _ in 0..10 {
        let to = random.general();
        let at = turned(&mut random, to.origin(), 1.0);
        let cube = boxed(&to, [-4.0; 3], [4.0; 3]);
        let bar = boxed(&at, [-1.0, -2.0, -6.0], [2.0, 3.0, 6.0]);
        let mut case = Case::new([&cube, &bar]);
        assert!(!case.edges.is_empty());
        assert_membership(&mut case, [&cube.shape, &bar.shape], 1e6);
    }
}

#[test]
fn what_is_kept_does_not_depend_on_the_order_of_the_arcs() {
    // Half of the drum is in the box.
    let known = Known {
        solids: [
            boxed(&world(), [0.0; 3], [8.0; 3]),
            drum(&world(), [8.0, 4.0, -2.0], [2.0, 12.0], 1.0),
        ],
        volumes: [512.0, 48.0 * PI],
        common: 16.0 * PI,
        areas: [[32.0 + 4.0 * PI, 352.0 - 4.0 * PI], [16.0 * PI, 40.0 * PI]],
        off: 1e-9,
    };
    let [first, second] = &known.solids;
    let mut case = Case::new([first, second]);
    let mut rng = Rng::new(11);
    for _ in 0..6 {
        for i in (1..case.edges.len()).rev() {
            case.edges.swap(i, rng.below(i as u64 + 1) as usize);
        }
        let found = assert_membership(&mut case, [&first.shape, &second.shape], known.size());
        assert_measures(&found, &known);
    }
}

// --- refusals ----------------------------------------------------------------

/// The error for these groups against `other`, which leaves both as they were.
fn refused_against(split: &SplitFaces, other: &Body) -> ChooseError {
    let before = [&split.body, other].map(record);
    let found = placed_groups(split, other, tolerance()).unwrap_err();
    assert_eq!([&split.body, other].map(record), before);
    let both = [other, &split.body];
    let whole = whole(other);
    for operation in OPERATIONS {
        let first = choose_groups(
            operation,
            [&split.body, other],
            [split, &whole],
            tolerance(),
        );
        assert_eq!(first.unwrap_err(), found);
        assert!(choose_groups(operation, both, [&whole, split], tolerance()).is_err());
    }
    assert_eq!([&split.body, other].map(record), before);
    found
}

/// A cube of 8 with no arcs, and the two points of its one group.
fn cube() -> (SplitFaces, [InsidePoint; 2]) {
    let split = whole(&boxed(&world(), [0.0; 3], [8.0; 3]).body);
    let inside = face_groups(&split, tolerance()).unwrap()[0].inside;
    (split, inside)
}

fn name_of(split: &SplitFaces, face: Handle<Face>) -> EntityRef {
    EntityRef::face(split.body.faces().id(face).unwrap())
}

/// The box from `low` to `high`, both from `at`.
fn box_about(at: Point3, low: [f64; 3], high: [f64; 3]) -> Body {
    let from = |[x, y, z]: [f64; 3]| [at.x + x, at.y + y, at.z + z];
    boxed(&world(), from(low), from(high)).body
}

#[test]
fn two_points_that_disagree_are_an_error() {
    let (split, inside) = cube();
    let want = ChooseError::Disagree {
        faces: inside.map(|point| name_of(&split, point.face)),
        at: inside.map(|point| point.at),
    };
    for point in inside {
        let other = box_about(point.at, [-1.0; 3], [1.0; 3]);
        assert_eq!(refused_against(&split, &other), want);
    }
}

#[test]
fn a_point_on_a_face_an_edge_or_a_vertex_of_the_other_is_an_error() {
    let (split, inside) = cube();
    for InsidePoint { face, at } in inside {
        for (low, kind) in [
            ([0.0, -1.0, -1.0], "face"),
            ([0.0, 0.0, -1.0], "edge"),
            ([0.0; 3], "vertex"),
        ] {
            // The other point is outside this one, so it is not on it too.
            let other = box_about(at, low, [2.0; 3]);
            let on = match refused_against(&split, &other) {
                ChooseError::OnOther {
                    face: of,
                    at: there,
                    on,
                } => {
                    assert_eq!((of, there), (name_of(&split, face), at));
                    on
                }
                // The first point is outside, and was placed before.
                found => panic!("{kind}: {found:?}"),
            };
            let held = match kind {
                "face" => other.faces().iter().any(|(f, _)| {
                    EntityRef::face(other.faces().id(f).unwrap()) == on && is_on(&other, f, at)
                }),
                "edge" => (other.edges().iter())
                    .any(|(e, _)| EntityRef::edge(other.edges().id(e).unwrap()) == on),
                _ => other.vertices().iter().any(|(v, vertex)| {
                    EntityRef::vertex(other.vertices().id(v).unwrap()) == on
                        && vertex.position() == at
                }),
            };
            assert!(held, "{kind}: {on:?}");
        }
    }
}

#[test]
fn a_point_is_on_the_other_only_strictly_within_the_tolerance() {
    let (split, inside) = cube();
    for InsidePoint { at, .. } in inside {
        let edge = at.x + T;
        for (low, on) in [
            (edge, false),
            (edge.next_up(), false),
            (edge.next_down(), true),
        ] {
            let low = [low, at.y - 1.0, at.z - 1.0];
            let high = [at.x + 3.0, at.y + 1.0, at.z + 1.0];
            let other = boxed(&world(), low, high).body;
            if on {
                let found = refused_against(&split, &other);
                assert!(matches!(found, ChooseError::OnOther { .. }), "{found:?}");
            } else {
                let placed = placed_groups(&split, &other, tolerance()).unwrap();
                assert_eq!(placed[0].1, Side::Outside);
            }
        }
    }
}

/// The names of the faces that arcs part.
fn cut_faces(case: &Case, side: usize) -> Vec<EntityRef> {
    case.edges.iter().map(|edge| edge.names[side]).collect()
}

#[test]
fn an_arc_with_one_answer_on_both_sides_is_an_error() {
    let first = boxed(&world(), [0.0; 3], [8.0; 3]);
    let second = boxed(&world(), [5.0, 4.0, 6.0], [13.0; 3]);
    let case = Case::new([&first, &second]);
    // Neither is what the operands were split by.
    let apart = boxed(&world(), [40.0; 3], [48.0; 3]).body;
    let around = boxed(&world(), [-40.0; 3], [40.0; 3]).body;
    for i in [0, 1] {
        for (other, want) in [(&apart, Side::Outside), (&around, Side::Inside)] {
            let found = refused_against(&case.split(i), other);
            let ChooseError::SameSide { face, side } = found else {
                panic!("{found:?}");
            };
            assert_eq!(side, want);
            assert!(cut_faces(&case, i).contains(&face));
        }
    }
}

#[test]
fn a_point_that_no_ray_places_is_an_error() {
    let (split, [one, _]) = cube();
    let face = name_of(&split, one.face);
    // A ball that every ray reaches.
    let mut other = boxed(&world(), [-40.0; 3], [40.0; 3]).body;
    let up = ParameterRange::new(-FRAC_PI_2, FRAC_PI_2).unwrap();
    let ball = Sphere::new(world(), 100.0, ParameterRange::FULL_TURN, up, tolerance()).unwrap();
    let bound = other.make_vertex_face_shell(p([100.0, 0.0, 0.0]), Arc::new(ball));
    let named = other.loops().get(bound.unwrap()).unwrap().face();
    let named = EntityRef::face(other.faces().id(named).unwrap());
    let found = placed_groups(&split, &other, tolerance()).unwrap_err();
    let want = |error| ChooseError::NotPlaced {
        face,
        at: one.at,
        error,
    };
    let of = PointInSolidError::UnsupportedSurface(named);
    assert_eq!(found, want(of));

    // So far out that rounding is near this tolerance, and every ray in doubt.
    let fine = Tolerance::new(2.0_f64.powi(-28), 1e-11).unwrap();
    let far = 2.0_f64.powi(19);
    let mut other = boxed(&world(), [-40.0; 3], [40.0; 3]).body;
    let beyond = boxed(&world(), [far; 3], [far + 8.0; 3]).body;
    other.copy_from_with_new_ids(&beyond).unwrap();
    let before = [&split.body, &other].map(record);
    let found = placed_groups(&split, &other, fine).unwrap_err();
    let ChooseError::NotPlaced { error, .. } = found else {
        panic!("{found:?}");
    };
    assert_eq!(error, PointInSolidError::BudgetExceeded);
    assert_eq!([&split.body, &other].map(record), before);
}

#[test]
fn a_sheet_and_groups_that_are_not_found_are_errors() {
    let (split, _) = cube();
    let mut sheet = boxed(&world(), [20.0; 3], [28.0; 3]).body;
    sheet.set_kind(BodyKind::Sheet);
    let found = refused_against(&split, &sheet);
    assert_eq!(found, ChooseError::Operand(PointInSolidError::NotASolid));

    let small = whole(&boxed(&world(), [0.0; 3], [10.0 * T; 3]).body);
    let apart = boxed(&world(), [20.0; 3], [28.0; 3]).body;
    let found = refused_against(&small, &apart);
    let ChooseError::Groups(FaceGroupError::NoInsidePoint { found, .. }) = found else {
        panic!("{found:?}");
    };
    assert_eq!(found, 0);
}

#[test]
fn a_box_that_stands_on_a_cube_has_its_vertices_found() {
    let to = world();
    let cube = boxed(&to, [0.0; 3], [8.0; 3]);
    let over = boxed(&to, [1.0, 1.0, 8.0], [2.0, 2.0, 9.0]);
    let ids = IdSource::new();
    let [first, second] = [cube, over].map(|solid| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(&solid.body).unwrap();
        body
    });
    assert_eq!(new_vertices(&first, &second, tolerance()).unwrap().len(), 4);
}

#[test]
fn faces_on_one_cylinder_that_face_one_way_are_taken_to_a_choice() {
    let to = world();
    let round = |[low, high]: [f64; 2], seam| drum(&to, [0.0, 0.0, low], [2.0, high - low], seam);
    // A copy, one in the other, one past the other.
    for [first, second] in [
        [round([0.0, 8.0], 1.0), round([0.0, 8.0], 2.0)],
        [round([0.0, 8.0], 1.0), round([2.0, 6.0], 2.0)],
        [round([0.0, 8.0], 1.0), round([2.0, 12.0], 2.0)],
    ] {
        let ids = IdSource::new();
        let [first, second] = [first, second].map(|solid| {
            let mut body = Body::new(ids.clone());
            body.copy_from_with_new_ids(&solid.body).unwrap();
            body
        });
        let found = new_vertices(&first, &second, tolerance());
        assert!(found.is_ok(), "{found:?}");
    }
}

// Such faces are left to later tasks. The points of a group may all miss the
// place where they lie on each other, so the step that finds the new vertices
// has to refuse them: an edge of one of them then lies in the other.
#[test]
fn faces_on_one_surface_are_refused_before_a_choice_is_made() {
    let to = world();
    let cube = || boxed(&to, [0.0; 3], [8.0; 3]);
    let round = |[low, high]: [f64; 2], seam| drum(&to, [0.0, 0.0, low], [2.0, high - low], seam);
    // The drum from `low` to `high` with its top cut at a lean half way up.
    let cut = |[low, high]: [f64; 2], seam| {
        let mut solid = round([low, high], seam);
        let middle = 0.5 * (low + high);
        let place = Frame::new(
            Point3::new(0.0, 0.0, middle),
            Vector3::new(0.0, 0.0, 1.0),
            Vector3::new(1.0, 0.0, 0.0),
            tolerance(),
        );
        solid.body = cut_at_a_lean(
            &solid.body,
            &place.unwrap(),
            0.25,
            Off::Above,
            16.0,
            tolerance(),
        );
        solid
    };
    // Two tolerances short of flush, and within what the second stores.
    let short = |low, high| {
        let mut solid = boxed(&to, low, high);
        let body = &mut solid.body;
        let vertices: Vec<_> = body.vertices().iter().map(|(vertex, _)| vertex).collect();
        for vertex in vertices {
            body.set_vertex_tolerance(vertex, Some(3.0 * T)).unwrap();
        }
        let edges: Vec<_> = body.edges().iter().map(|(edge, _)| edge).collect();
        for edge in edges {
            body.set_edge_tolerance(edge, Some(3.0 * T)).unwrap();
        }
        solid
    };
    let over = |mut solid: Solid| {
        solid.body = crate::locate_solid::tests::bodies::stored(&solid.body, 3.0 * T);
        solid
    };
    let [low, high] = [2.0 * T, 8.0 - 2.0 * T];
    for [first, second] in [
        [cube(), short([low; 3], [high; 3])],
        // Sunk into the top, into the bottom, and with a crossing.
        [cube(), short([1.0, 1.0, 7.0], [2.0, 2.0, high])],
        [cube(), short([2.0, 2.0, low], [6.0, 6.0, 4.0])],
        [cube(), short([4.0, 4.0, low], [12.0, 12.0, 4.0])],
        // Over the top within what its rim stores only.
        [
            cube(),
            over(drum(&to, [4.0, 4.0, 8.0 + 2.0 * T], [2.0, 8.0], 1.0)),
        ],
        // On one cylinder, cut at a lean inside the other's wall: flush, one in
        // the other, one past the other.
        [round([0.0, 8.0], 1.0), cut([0.0, 8.0], 4.0)],
        [round([0.0, 8.0], 1.0), cut([2.0, 6.0], 4.0)],
        [round([0.0, 8.0], 1.0), cut([2.0, 12.0], 4.0)],
    ] {
        let ids = IdSource::new();
        let [first, second] = [first, second].map(|solid| {
            let mut body = Body::new(ids.clone());
            body.copy_from_with_new_ids(&solid.body).unwrap();
            body
        });
        let found = new_vertices(&first, &second, tolerance()).unwrap_err();
        assert!(
            matches!(
                found,
                NewVertexError::Fault(BooleanFault::EdgeOnFace { .. })
            ),
            "{found:?}"
        );
    }
}

#[test]
fn flush_boxes_have_their_vertices_found() {
    let to = world();
    let cube = || boxed(&to, [0.0; 3], [8.0; 3]);
    for other in [
        cube(),
        boxed(&to, [1.0, 1.0, 7.0], [2.0, 2.0, 8.0]),
        boxed(&to, [2.0, 2.0, 0.0], [6.0, 6.0, 4.0]),
        boxed(&to, [4.0, 4.0, 0.0], [12.0, 12.0, 4.0]),
    ] {
        let ids = IdSource::new();
        let [first, second] = [cube(), other].map(|solid| {
            let mut body = Body::new(ids.clone());
            body.copy_from_with_new_ids(&solid.body).unwrap();
            body
        });
        assert!(new_vertices(&first, &second, tolerance()).is_ok());
    }
}
