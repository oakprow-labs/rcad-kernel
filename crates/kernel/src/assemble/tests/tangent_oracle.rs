//! Bodies that touch along a line or at a point, against the oracle of
//! `test_bodies::touching` (docs/plan.md P5-41).
//!
//! The second operand of each scene is moved off its touch by `gap`: apart
//! where it is positive, into the first where negative. Under the tolerance the
//! two still touch. What the oracle says of the exact touch is in each scene;
//! today every call on it is refused. A slot is not among the scenes: the
//! kernel cannot yet build one.

use super::random::{bounds, kind};
use super::*;
use crate::BooleanOptions;
use crate::boolean::run::run;
use test_bodies::touching::Upright;

fn options() -> BooleanOptions {
    BooleanOptions::default().with_tolerance(tolerance())
}

/// What a solid is made of, in the axes of the scene.
enum Shape {
    Block([f64; 3], [f64; 3]),
    /// On the middle of its lower cap, with a radius and a height.
    Drum([f64; 3], [f64; 2]),
    Joined(Box<Shape>, Box<Shape>),
    Cut(Box<Shape>, Box<Shape>),
}

use Shape::{Block, Drum};

fn joined(one: Shape, other: Shape) -> Shape {
    Shape::Joined(Box::new(one), Box::new(other))
}

fn cut(one: Shape, other: Shape) -> Shape {
    Shape::Cut(Box::new(one), Box::new(other))
}

impl Shape {
    fn oracle(&self) -> Upright {
        match self {
            &Block([x, y, z], [a, b, c]) => {
                Upright::polygon(&[[x, y], [a, y], [a, b], [x, b]], [z, c])
            }
            &Drum([x, y, z], [r, height]) => Upright::disc([x, y], r, [z, z + height]),
            Self::Joined(one, other) => one.oracle().union(other.oracle()),
            Self::Cut(one, other) => one.oracle().less(other.oracle()),
        }
    }

    /// The seams of the drums are 2 radians round from x, clear of every touch.
    fn body(&self, to: &Frame) -> Body {
        let (operation, one, other) = match self {
            &Block(low, high) => return boxed(to, low, high).body,
            &Drum(at, size) => return drum(to, at, size, 2.0).body,
            Self::Joined(one, other) => (Operation::Union, one, other),
            Self::Cut(one, other) => (Operation::Subtraction, one, other),
        };
        let [one, other] = on_one_source([&one.body(to), &other.body(to)], 0);
        let made = run(operation, one, other, options()).unwrap();
        let mut body = Body::new(IdSource::new());
        body.copy_from_with_new_ids(made.body()).unwrap();
        body
    }
}

struct Scene {
    name: &'static str,
    /// The part of P5-41 that is to answer the exact touch.
    part: u8,
    /// Whether the union, the intersection, the first less the second and the
    /// second less the first of the exact touch are bodies, by hand.
    due: [bool; 4],
    operands: fn(f64) -> [Shape; 2],
    /// What the calls answer today at twice the tolerance apart, and at twice
    /// the tolerance over, as [`assert_answers`] lists them.
    apart: [&'static str; 6],
    over: [&'static str; 6],
}

const BODY: &str = "Body";
const BODIES: [&str; 6] = [BODY; 6];
/// The lens that the two caps share is too thin to place.
const NO_POINT: &str = "Failed::Choose::Groups::NoInsidePoint";

const CUBE: Shape = Block([0.0; 3], [8.0; 3]);

fn plate(hole: f64) -> Shape {
    cut(
        Block([0.0; 3], [8.0, 8.0, 4.0]),
        Drum([4.0, 4.0, -1.0], [hole, 6.0]),
    )
}

const SCENES: [Scene; 14] = [
    Scene {
        name: "a drum against a side of a box",
        part: 3,
        due: [false, true, true, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| [CUBE, Drum([10.0 + gap, 4.0, 2.0], [2.0, 4.0])],
    },
    Scene {
        name: "drums side by side",
        part: 3,
        due: [false, true, true, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| {
            [
                Drum([0.0; 3], [3.0, 10.0]),
                Drum([5.0 + gap, 0.0, 3.0], [2.0, 10.0]),
            ]
        },
    },
    Scene {
        name: "a short drum in a drum",
        part: 3,
        due: [true, true, false, true],
        apart: [BODY, BODY, BODY, BODY, "VoidResult", BODY],
        over: BODIES,
        operands: |gap| {
            [
                Drum([0.0; 3], [3.0, 10.0]),
                Drum([1.5 - gap, 0.0, 3.0], [1.5, 4.0]),
            ]
        },
    },
    Scene {
        name: "a pin in a wider hole",
        part: 3,
        due: [false, true, true, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| [plate(3.0), Drum([5.5 - gap, 4.0, -1.0], [1.5, 6.0])],
    },
    Scene {
        name: "a drum in an inner edge",
        part: 3,
        due: [false, true, true, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| {
            [
                joined(
                    Block([0.0; 3], [8.0, 4.0, 8.0]),
                    Block([0.0; 3], [4.0, 8.0, 8.0]),
                ),
                Drum([5.5 + gap, 5.5 + gap, 2.0], [1.5, 4.0]),
            ]
        },
    },
    Scene {
        name: "drums one above the other",
        part: 3,
        due: [false, true, true, true],
        apart: BODIES,
        over: [NO_POINT, NO_POINT, NO_POINT, NO_POINT, BODY, BODY],
        operands: |gap| {
            [
                Drum([0.0; 3], [2.0, 5.0]),
                Drum([4.0 + gap, 0.0, 5.0], [2.0, 5.0]),
            ]
        },
    },
    Scene {
        name: "a drum through a box that touches a side",
        part: 5,
        due: [true, true, false, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| [CUBE, Drum([2.0 + gap, 4.0, -2.0], [2.0, 12.0])],
    },
    Scene {
        name: "a drum out of the top of a drum",
        part: 5,
        due: [true, true, false, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| {
            [
                Drum([0.0; 3], [3.0, 10.0]),
                Drum([1.5 - gap, 0.0, 3.0], [1.5, 10.0]),
            ]
        },
    },
    Scene {
        name: "a drum in a floor that runs into a wall",
        part: 5,
        due: [false, true, true, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| {
            [
                joined(
                    Block([0.0; 3], [8.0, 8.0, 4.0]),
                    Block([0.0, 0.0, 4.0], [4.0, 8.0, 8.0]),
                ),
                Drum([5.5 + gap, 4.0, 2.0], [1.5, 5.0]),
            ]
        },
    },
    Scene {
        name: "a block that touches the hole of a plate",
        part: 5,
        due: [true, false, true, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| [plate(2.0), Block([1.0, -1.0, -1.0], [6.0 + gap, 9.0, 5.0])],
    },
    Scene {
        name: "a flush drum that touches a side",
        part: 6,
        due: [true, true, false, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| [CUBE, Drum([2.0 + gap, 4.0, 0.0], [2.0, 8.0])],
    },
    Scene {
        name: "an inscribed drum",
        part: 6,
        due: [true, true, false, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| [CUBE, Drum([4.0, 4.0, 0.0], [4.0 - gap, 8.0])],
    },
    Scene {
        name: "a boss that touches an edge of the top",
        part: 6,
        due: [true, true, true, true],
        apart: BODIES,
        over: BODIES,
        operands: |gap| [CUBE, Drum([6.0 - gap, 4.0, 8.0], [2.0, 3.0])],
    },
    Scene {
        name: "a round end on a box",
        part: 7,
        due: [true, true, true, true],
        apart: ["GuardBandViolation"; 6],
        over: ["EdgeOnFace"; 6],
        operands: |gap| {
            [
                Block([0.0; 3], [4.0, 4.0, 8.0]),
                Drum([4.0, 2.0, 0.0], [2.0 - gap, 8.0]),
            ]
        },
    },
];

/// The four results, as the oracle has them.
fn results(first: &Upright, second: &Upright) -> [Upright; 4] {
    [
        first.clone().union(second.clone()),
        first.clone().intersection(second.clone()),
        first.clone().less(second.clone()),
        second.clone().less(first.clone()),
    ]
}

/// Which of [`results`] a call gives.
fn result_of(operation: Operation, swapped: bool) -> usize {
    match operation {
        Operation::Union => 0,
        Operation::Intersection => 1,
        Operation::Subtraction => 2 + usize::from(swapped),
    }
}

#[test]
fn the_oracle_says_which_exact_touches_are_bodies() {
    for scene in &SCENES {
        let [one, other] = (scene.operands)(0.0).map(|shape| shape.oracle());
        let due = results(&one, &other).map(|solid| solid.is_manifold());
        assert_eq!(due, scene.due, "{}", scene.name);
    }
}

/// The answers of the six calls of the scene at this gap, in every place, in the
/// order union, intersection and subtraction, each with the operands in order
/// and then swapped. A body is right: one that the oracle allows, with its
/// volume.
fn assert_answers(scene: &Scene, gap: f64, want: [&str; 6]) {
    let shapes = (scene.operands)(gap * T);
    let [one, other] = [0, 1].map(|i| shapes[i].oracle());
    let oracle = results(&one, &other);
    for (place, to) in near(1.0).iter().enumerate() {
        let bodies = [0, 1].map(|i| shapes[i].body(to));
        let mut answers = Vec::new();
        for operation in OPERATIONS {
            for swapped in [false, true] {
                let mut solids = [&bodies[0], &bodies[1]];
                if swapped {
                    solids.reverse();
                }
                let [first, second] = on_one_source(solids, 0);
                let what = format!("{} {gap} {place} {operation:?} {swapped}", scene.name);
                answers.push(match run(operation, first, second, options()) {
                    Ok(made) => {
                        let solid = &oracle[result_of(operation, swapped)];
                        assert!(solid.is_manifold(), "{what}: not a body");
                        made.body().validate(tolerance()).unwrap();
                        made.body().validate_geometry(tolerance()).unwrap();
                        let [volume, _] = measures(made.body(), 1000.0);
                        let [allowed, _] = bounds(1.0, false);
                        let off = (volume - solid.volume()).abs();
                        assert!(off < allowed, "{what}: {volume} is off by {off}");
                        BODY.to_owned()
                    }
                    Err(error) => kind(&error),
                });
            }
        }
        let what = format!(
            "{}, part {}, gap {gap}, place {place}",
            scene.name, scene.part
        );
        assert_eq!(answers, want, "{what}");
    }
}

// Every touch of the scenes is to be answered by the part that each names. A
// part that does so moves its scenes from here to their worked-out answers.
#[test]
fn a_touch_and_one_under_the_tolerance_are_still_refused() {
    for scene in &SCENES {
        for gap in [0.0, 0.5, -0.5] {
            assert_answers(scene, gap, ["TangentContact"; 6]);
        }
    }
}

#[test]
fn walls_apart_or_over_each_other_agree_with_the_oracle() {
    for scene in &SCENES {
        for (gap, want) in [(2.0, scene.apart), (-2.0, scene.over)] {
            assert_answers(scene, gap, want);
        }
    }
}
