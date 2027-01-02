//! Drums, rings and wedges about one axis, through `run`, against the ring
//! sector cells that they are made of.

use super::touching_edges::go;
use super::*;
use crate::BooleanFault;
use crate::boolean::run::RunError;
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Line, ParameterRange};
use test_bodies::ring_cells::{RingCells, SECTORS};

/// A sector.
const STEP: f64 = PI / 6.0;

/// A ring, or a part of a turn of one, in units and sectors.
#[derive(Debug, Clone, Copy)]
struct Ring {
    radii: [u32; 2],
    sectors: [u32; 2],
    heights: [i32; 2],
}

fn ring(radii: [u32; 2], sectors: [u32; 2], heights: [i32; 2]) -> Ring {
    Ring {
        radii,
        sectors,
        heights,
    }
}

impl Ring {
    fn cells(&self) -> RingCells {
        RingCells::sector(self.radii, self.sectors, self.heights)
    }
}

/// Whether a wall of one lies on a wall of the other over more than a line.
fn walls_shared([a, b]: [Ring; 2]) -> bool {
    let radius = a.radii.iter().any(|&r| r > 0 && b.radii.contains(&r));
    radius && overlap_round_and_along([a, b])
}

/// Whether such walls have both solids on one side: two bores, or two outer
/// walls.
fn walls_shared_facing_one_way([a, b]: [Ring; 2]) -> bool {
    let radius = a.radii.iter().zip(b.radii).any(|(&r, s)| r > 0 && r == s);
    radius && overlap_round_and_along([a, b])
}

fn overlap_round_and_along([a, b]: [Ring; 2]) -> bool {
    let [low, high] = [
        a.heights[0].max(b.heights[0]),
        a.heights[1].min(b.heights[1]),
    ];
    let round = |r: Ring| (0..r.sectors[1]).map(move |s| (r.sectors[0] + s) % SECTORS);
    low < high && round(a).any(|s| round(b).any(|t| s == t))
}

/// How a pair is placed: the axes of the model, millimetres for a unit, and the
/// angle from x to sector 0.
#[derive(Clone, Copy)]
struct At<'a> {
    to: &'a Frame,
    unit: f64,
    turn: f64,
}

/// How one body is described: with its axis down, and where the seam of a full
/// turn is.
#[derive(Debug, Clone, Copy)]
struct Told {
    down: bool,
    seam: f64,
}

impl At<'_> {
    /// Axes on the axis of the rings at `height`, with x towards `angle`.
    fn frame(self, height: i32, angle: f64, down: bool) -> Frame {
        let (sin, cos) = (self.turn + angle).sin_cos();
        let up = if down { -1.0 } else { 1.0 };
        let origin = [0.0, 0.0, f64::from(height) * self.unit];
        frame(self.to, origin, [0.0, 0.0, up], [cos, sin, 0.0])
    }

    fn drum(self, radius: u32, heights: [i32; 2], told: Told) -> Body {
        let [low, high] = heights;
        let base = if told.down { high } else { low };
        let place = self.frame(base, told.seam, told.down);
        let [radius, height] = [f64::from(radius), f64::from(high - low)].map(|x| x * self.unit);
        cylinder(radius, height, &place, tolerance()).unwrap().body
    }

    /// A full turn: a drum, less a longer one if it is a ring.
    fn full(self, ring: Ring, told: Told) -> Body {
        let [inner, outer] = ring.radii;
        let [low, high] = ring.heights;
        let drum = self.drum(outer, ring.heights, told);
        if inner == 0 {
            return drum;
        }
        let tool = self.drum(inner, [low - 1, high + 1], told);
        let made = go(Operation::Subtraction, [&drum, &tool], 0).unwrap();
        made.body().duplicate()
    }

    /// A part of a turn: a profile of arcs and lines, pushed along the axis.
    fn part(self, ring: Ring, down: bool) -> Body {
        let [inner, outer] = ring.radii.map(|r| f64::from(r) * self.unit);
        let [low, high] = ring.heights;
        let [first, count] = ring.sectors.map(f64::from);
        // Seen from below, the sectors go round the other way.
        let [from, to] = [first * STEP, (first + count) * STEP];
        let [from, to] = if down { [-to, -from] } else { [from, to] };
        let place = self.frame(if down { high } else { low }, 0.0, down);
        let at = |radius: f64, angle: f64| {
            let (sin, cos) = angle.sin_cos();
            place.origin() + place.x_axis() * (radius * cos) + place.y_axis() * (radius * sin)
        };
        let line = |a, b| ProfileCurve::Line(Line::between(a, b, tolerance()).unwrap());
        let arc = |frame: Frame, radius, from, to| {
            let span = ParameterRange::new(from, to).unwrap();
            ProfileCurve::Circle(Circle::new(frame, radius, span, tolerance()).unwrap())
        };
        let mut curves = vec![
            line(at(inner, from), at(outer, from)),
            arc(place, outer, from, to),
            line(at(outer, to), at(inner, to)),
        ];
        if inner > 0.0 {
            // Back again, so about the axis the other way.
            let back = Frame::new(
                place.origin(),
                place.z_axis() * -1.0,
                place.x_axis(),
                tolerance(),
            );
            curves.push(arc(back.unwrap(), inner, -to, -from));
        }
        let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
        let up = place.z_axis() * (f64::from(high - low) * self.unit);
        let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
        made.body().duplicate()
    }

    fn build(self, ring: Ring, told: Told) -> Body {
        if ring.sectors[1] >= SECTORS {
            self.full(ring, told)
        } else {
            self.part(ring, told.down)
        }
    }
}

/// The volume and area of `body` are those of `cells`, and no body is what no
/// cells are.
#[track_caller]
fn assert_counted(body: &Body, cells: &RingCells, unit: f64, what: &str) {
    if cells.is_empty() {
        assert!(body.shells().is_empty(), "{what}");
        return;
    }
    let want = [cells.volume() * unit.powi(3), cells.area() * unit.powi(2)];
    for (found, want) in measures(body, 100.0 * unit.powi(3)).into_iter().zip(want) {
        assert!(
            (found - want).abs() < 1e-6 * want.max(1.0),
            "{what}: {found} not {want}"
        );
    }
}

/// The faults that the cells of a result say are due. Which of two is told is not
/// promised.
fn is_due(fault: &BooleanFault, cells: &RingCells) -> bool {
    match fault {
        BooleanFault::NonManifoldResult { .. } => cells.touches_itself(),
        BooleanFault::VoidResult {} => cells.has_cavity(),
        _ => false,
    }
}

/// The refusals that are not due to the result, and are still allowed. A task
/// that answers more of these pairs takes them out here.
fn not_yet_answered(fault: &BooleanFault, rings: [Ring; 2]) -> bool {
    walls_shared_facing_one_way(rings) && matches!(fault, BooleanFault::EdgeOnFace { .. })
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Outcome {
    Answered,
    Due,
    NotYet,
}

/// Runs one call, and checks that it gives what the cells say.
#[track_caller]
fn checked_call(
    operation: Operation,
    pair: [&Body; 2],
    rings: [Ring; 2],
    unit: f64,
    what: &str,
) -> Outcome {
    let [a, b] = rings.map(|r| r.cells());
    let want = match operation {
        Operation::Union => a.union(&b),
        Operation::Intersection => a.intersection(&b),
        Operation::Subtraction => a.difference(&b),
    };
    match go(operation, pair, 0) {
        Ok(result) => {
            assert!(
                !want.touches_itself() && !want.has_cavity(),
                "{what}: a body where a fault is due"
            );
            assert_counted(result.body(), &want, unit, what);
            Outcome::Answered
        }
        Err(RunError::Refused(error)) if is_due(error.fault(), &want) => Outcome::Due,
        Err(RunError::Refused(error)) if not_yet_answered(error.fault(), rings) => Outcome::NotYet,
        Err(error) => panic!("{what}: {error:?}"),
    }
}

const UPRIGHT: Told = Told {
    down: false,
    seam: 1.0,
};

/// The world and one placement turned at random, each with its own sector 0.
fn places() -> [(Frame, f64); 2] {
    let turned = near(1.0);
    [(turned[0], 0.0), (turned[1], 0.4)]
}

#[test]
fn a_built_body_has_the_volume_and_area_of_its_cells() {
    let rings = [
        ring([0, 2], [0, 12], [0, 3]),
        ring([2, 3], [0, 12], [0, 2]),
        ring([0, 2], [0, 3], [0, 3]),
        ring([1, 3], [2, 6], [1, 2]),
        ring([0, 1], [7, 1], [0, 1]),
        ring([0, 3], [10, 8], [-1, 1]),
        ring([2, 3], [5, 11], [0, 2]),
    ];
    for (to, turn) in places() {
        let at = At {
            to: &to,
            unit: 1.0,
            turn,
        };
        for ring in rings {
            for down in [false, true] {
                let body = at.build(ring, Told { down, ..UPRIGHT });
                let what = format!("{ring:?} down {down}");
                assert_counted(&body, &ring.cells(), at.unit, &what);
            }
        }
    }
}

#[test]
fn a_result_that_touches_itself_or_has_a_cavity_is_refused_as_that() {
    let at = At {
        to: &world(),
        unit: 1.0,
        turn: 0.0,
    };
    let call = |operation, pair: [Ring; 2]| {
        let bodies = pair.map(|r| at.build(r, UPRIGHT));
        let [a, b] = [&bodies[0], &bodies[1]];
        let what = format!("{operation:?} {pair:?}");
        checked_call(operation, [a, b], pair, 1.0, &what)
    };
    // Two wedges that share only the axis.
    let wedges = [ring([0, 2], [0, 2], [0, 3]), ring([0, 2], [4, 2], [0, 3])];
    assert_eq!(call(Operation::Union, wedges), Outcome::Due);
    // A drum with a smaller one closed in it.
    let drums = [ring([0, 3], [0, 12], [0, 3]), ring([0, 1], [0, 12], [1, 2])];
    assert_eq!(call(Operation::Subtraction, drums), Outcome::Due);
}

/// A ring at random: a full turn one time in three.
fn random_ring(rng: &mut Rng) -> Ring {
    let mut below = |n| rng.below(n) as u32;
    let inner = below(3);
    let outer = inner + 1 + below(3 - u64::from(inner));
    let count = if below(3) == 0 {
        SECTORS
    } else {
        1 + below(11)
    };
    let first = below(u64::from(SECTORS));
    let low = below(4) as i32;
    let high = low + 1 + below(3) as i32;
    ring([inner, outer], [first, count], [low, high])
}

/// Either way up, with the seam of a full turn on a sector's side or well clear
/// of them all.
fn random_told(rng: &mut Rng) -> Told {
    let down = rng.below(2) == 0;
    let off = if rng.below(2) == 0 {
        0.0
    } else {
        0.25 + 0.5 * rng.unit()
    };
    let seam = (rng.below(u64::from(SECTORS)) as f64 + off) * STEP;
    Told { down, seam }
}

#[test]
fn pairs_of_ring_sectors_give_what_their_cells_count() {
    const PAIRS: u64 = 60;
    let mut told = [[0; 3]; 3];
    let mut rng = Rng::new(5);
    let places = places();
    for pair in 0..PAIRS {
        let (to, turn) = places[(pair % 2) as usize];
        let at = At {
            to: &to,
            unit: 1.0,
            turn,
        };
        let rings = [random_ring(&mut rng), random_ring(&mut rng)];
        let how = [random_told(&mut rng), random_told(&mut rng)];
        let bodies = [0, 1].map(|i| at.build(rings[i], how[i]));
        for (kind, operation) in OPERATIONS.into_iter().enumerate() {
            for order in [[0, 1], [1, 0]] {
                let what = format!("pair {pair} {operation:?} {order:?}: {rings:?} {how:?}");
                let outcome = checked_call(
                    operation,
                    order.map(|i| &bodies[i]),
                    order.map(|i| rings[i]),
                    at.unit,
                    &what,
                );
                told[kind][outcome as usize] += 1;
            }
        }
    }
    println!("answered, due and not yet, by operation: {told:?}");
    assert!(told.iter().all(|kind| kind[0] > 0), "{told:?}");
    assert!(told.iter().any(|kind| kind[1] > 0), "{told:?}");
}

// Rings, parts of rings and drums with a rim of one on a rim of the other.
#[test]
fn rings_that_stand_on_one_another_give_what_their_cells_count() {
    let pairs = [
        [ring([0, 2], [0, 12], [0, 3]), ring([0, 2], [0, 12], [3, 5])],
        [ring([2, 3], [0, 12], [0, 2]), ring([2, 3], [0, 12], [2, 3])],
        [ring([2, 3], [0, 12], [0, 2]), ring([2, 4], [0, 12], [2, 4])],
        [ring([0, 2], [0, 3], [0, 3]), ring([0, 2], [0, 3], [3, 4])],
        [ring([0, 2], [0, 4], [0, 3]), ring([0, 2], [2, 5], [3, 4])],
        [ring([1, 3], [2, 6], [0, 1]), ring([0, 3], [0, 12], [1, 2])],
        [ring([0, 2], [0, 9], [0, 3]), ring([0, 2], [6, 9], [3, 5])],
        [ring([0, 1], [0, 12], [0, 2]), ring([1, 2], [0, 12], [2, 3])],
    ];
    let mut rng = Rng::new(11);
    for (pair, (to, turn)) in pairs.into_iter().zip(places().into_iter().cycle()) {
        assert!(!walls_shared(pair), "{pair:?}");
        let at = At {
            to: &to,
            unit: 1.0,
            turn,
        };
        for down in [false, true] {
            let how = [
                UPRIGHT,
                Told {
                    down,
                    ..random_told(&mut rng)
                },
            ];
            let bodies = [0, 1].map(|i| at.build(pair[i], how[i]));
            for operation in OPERATIONS {
                for order in [[0, 1], [1, 0]] {
                    let what = format!("{operation:?} {order:?}: {pair:?} {how:?}");
                    let bodies = order.map(|i| &bodies[i]);
                    checked_call(operation, bodies, order.map(|i| pair[i]), at.unit, &what);
                }
            }
        }
    }
}
