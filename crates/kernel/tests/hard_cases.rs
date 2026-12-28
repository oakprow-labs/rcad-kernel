//! The hard-case corpus of the boolean (docs/plan.md P5-20), recorded before
//! the algorithm, as task 14b did for the predicates.
//!
//! Each case is two solids, the answer the boolean must one day give for each
//! of its three operations, and what the kernel gives today. Today is
//! `check_operands` alone: there is no boolean yet, so a pair is either
//! `Accepted` (it reaches the algorithm) or refused by the guard band inside an
//! operand. Where the plan wants the pair itself refused by the guard band, or
//! coincidence found, the expected answer says so and today's answer is
//! `Accepted`: that is the gap the later tasks close (P5-22, P5-38, P5-43).
//!
//! The oracle is stated beside each family: a closed form, or the cells of
//! `test-bodies` for boxes with whole-number corners (P5-10), and the
//! operands' own volumes by `test-bodies::measure` (P5-9).
//!
//! The tolerance is `2^-17` mm, so that every offset below, a multiple of it,
//! and every sum with a coordinate up to 1e6 is exact, and a test can stand
//! exactly on 1, 100 and 101 tolerances. The rules for the offsets are those of
//! the design: two features closer than the tolerance (strictly) coincide;
//! features that do not coincide and are not more than 100 tolerances apart
//! are refused (exactly 100 is refused, `<=`); beyond that they are apart.
//! Touching along a line or a point makes a union that is not a manifold, which
//! is `NonManifoldResult`, a non-goal.

use geometry::{Frame, Point3, RigidTransform, Vector3};
use numeric::Tolerance;
use rcad_kernel::{BooleanFault, BooleanOptions, check_operands};
use std::f64::consts::PI;
use test_bodies::cells::Cells;
use test_bodies::placements::{Placements, quarter_turn};
use test_bodies::{block, cylinder, measure};
use topology::{Body, IdSource};

const T: f64 = 1.0 / 131_072.0;

/// The tolerance of the 1 km cases that fit: `2^-14` mm, 8 times the base one.
const COARSE: f64 = 1.0 / 16_384.0;

fn tolerance_of(tol: f64) -> Tolerance {
    Tolerance::new(tol, 1e-11).unwrap()
}

fn tolerance() -> Tolerance {
    tolerance_of(T)
}

/// How far from the origin the far cases stand: 700 m, inside the 1e11
/// tolerances (about 763 m at this tolerance) that a body may be moved by.
const FAR: f64 = 700_000.0;

/// 1 km, as the plan says, in two readings. The stacked cubes stand 999 980 mm
/// from the origin (20 mm short of it, so that the second cube's origin stays
/// within the 1e6 mm that `test-bodies` places); the size check looks at the
/// spread of the vertices, not their distance from the origin, so these are
/// accepted at either tolerance and run at `2^-14` mm. The two cubes of
/// `distant` are 1e6 mm across, which is what the size limit is about.
const KM: f64 = 999_980.0;

#[derive(Debug, Clone, Copy)]
pub(crate) enum Piece {
    Block {
        size: [f64; 3],
        at: [f64; 3],
    },
    Cylinder {
        radius: f64,
        height: f64,
        at: [f64; 3],
    },
}

impl Piece {
    fn volume(self) -> f64 {
        match self {
            Piece::Block { size, .. } => size[0] * size[1] * size[2],
            Piece::Cylinder { radius, height, .. } => PI * radius * radius * height,
        }
    }

    pub(crate) fn build(self, tol: f64) -> Body {
        let tolerance = tolerance_of(tol);
        let frame = |at: [f64; 3]| {
            Frame::new(
                Point3::new(at[0], at[1], at[2]),
                Vector3::new(0.0, 0.0, 1.0),
                Vector3::new(1.0, 0.0, 0.0),
                tolerance,
            )
            .unwrap()
        };
        match self {
            Piece::Block { size, at } => block(size, &frame(at), tolerance).unwrap().body,
            Piece::Cylinder { radius, height, at } => {
                cylinder(radius, height, &frame(at), tolerance)
                    .unwrap()
                    .body
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
enum Fault {
    GuardBand,
    NonManifold,
}

/// What one operation must give.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Outcome {
    Empty,
    Solid { volume: f64, lumps: usize },
    Fault(Fault),
}

/// What `check_operands` gives today.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Today {
    Accepted,
    GuardBand,
    ModelTooLarge,
}

pub(crate) struct Case {
    pub(crate) name: String,
    /// The tolerance the case is built and checked with.
    pub(crate) tol: f64,
    pub(crate) a: Piece,
    pub(crate) b: Piece,
    /// Union, intersection and subtraction (`a` less `b`).
    expected: [Outcome; 3],
    today: Today,
    /// Volume by which the expected answers may differ from the exact ones
    /// where a gap or overlap under a tolerance is taken as none.
    slack: f64,
    /// Whether a rotation with rounding may be applied: not where a size or a
    /// distance stands exactly on a limit.
    general_rotation: bool,
}

fn apart(a: &Body, b: &Body) -> (Body, Body) {
    let ids = IdSource::new();
    let mut first = Body::new(ids.clone());
    first.copy_from_with_new_ids(a).unwrap();
    let mut second = Body::new(ids);
    second.copy_from_with_new_ids(b).unwrap();
    (first, second)
}

fn today(a: &Body, b: &Body, tol: f64) -> Today {
    let (first, second) = apart(a, b);
    let options = BooleanOptions::default().with_tolerance(tolerance_of(tol));
    match check_operands(first, second, options) {
        Ok(_) => Today::Accepted,
        Err(error) => match error.fault() {
            BooleanFault::GuardBandViolation { .. } => Today::GuardBand,
            BooleanFault::ModelTooLarge { .. } => Today::ModelTooLarge,
            other => panic!("unexpected fault: {other:?}"),
        },
    }
}

/// Union, intersection and subtraction of two boxes with whole-number
/// corners, counted on cells.
fn from_cells(a: ([i32; 3], [i32; 3]), b: ([i32; 3], [i32; 3])) -> [Outcome; 3] {
    let (a, b) = (Cells::block(a.0, a.1), Cells::block(b.0, b.1));
    let outcome = |cells: Cells, manifold_only: bool| {
        if cells.is_empty() {
            Outcome::Empty
        } else if manifold_only && !cells.is_manifold() {
            Outcome::Fault(Fault::NonManifold)
        } else {
            Outcome::Solid {
                volume: cells.volume() as f64,
                lumps: cells.lumps(),
            }
        }
    };
    [
        outcome(a.union(&b), true),
        outcome(a.intersection(&b), false),
        outcome(a.difference(&b), true),
    ]
}

/// The offsets, in tolerances, that the plan names, with 101 as the first
/// that is clear of the guard band.
const OFFSETS: [f64; 7] = [0.0, 0.5, 1.0, 2.0, 10.0, 100.0, 101.0];

fn name(family: &str, offset: f64, sign: &str, place: &str) -> String {
    format!("{family} {sign}{offset} tolerances, {place}")
}

/// Two 10 mm cubes, `b` on top of `a`, `gap` tolerances apart (a negative gap
/// is an overlap). The faces are 100 mm². Closed form: the union is two
/// cubes; the overlap, where there is one, is `100 * |gap| * T`.
fn stacked(gap: f64, base: f64, tol: f64) -> Case {
    let (v, area) = (1000.0, 100.0);
    let d = gap.abs();
    let overlap = area * d * tol;
    let expected = if d < 1.0 {
        [
            Outcome::Solid {
                volume: 2.0 * v,
                lumps: 1,
            },
            Outcome::Empty,
            Outcome::Solid {
                volume: v,
                lumps: 1,
            },
        ]
    } else if d <= 100.0 {
        [Outcome::Fault(Fault::GuardBand); 3]
    } else if gap > 0.0 {
        [
            Outcome::Solid {
                volume: 2.0 * v,
                lumps: 2,
            },
            Outcome::Empty,
            Outcome::Solid {
                volume: v,
                lumps: 1,
            },
        ]
    } else {
        [
            Outcome::Solid {
                volume: 2.0 * v - overlap,
                lumps: 1,
            },
            Outcome::Solid {
                volume: overlap,
                lumps: 1,
            },
            Outcome::Solid {
                volume: v - overlap,
                lumps: 1,
            },
        ]
    };
    let side = [10.0; 3];
    Case {
        name: name(
            "stacked cubes",
            d,
            if gap < 0.0 { "overlapping " } else { "apart " },
            match base {
                0.0 => "near",
                FAR => "700 m away",
                _ => "1 km away at 2^-14 mm",
            },
        ),
        tol,
        a: Piece::Block {
            size: side,
            at: [base; 3],
        },
        b: Piece::Block {
            size: side,
            at: [base, base, base + 10.0 + gap * tol],
        },
        expected,
        today: Today::Accepted,
        slack: if d < 1.0 { overlap } else { 0.0 },
        general_rotation: base == 0.0,
    }
}

/// Two 10 mm cubes, one at the origin and one 1 km along x, clear of each
/// other. The model is 1e6 mm across: 1.6e10 tolerances at `2^-14` mm, which
/// passes the size check, and 1.3e11 at `2^-17` mm, over the 1e11 limit, which
/// is refused whole. The answer, were it not refused, is that of two cubes
/// apart.
fn distant(tol: f64) -> Case {
    let cube = |x: f64| Piece::Block {
        size: [10.0; 3],
        at: [x, 0.0, 0.0],
    };
    let v = 1000.0;
    let fits = tol == COARSE;
    Case {
        name: if fits {
            "cubes 1 km apart at 2^-14 mm".to_string()
        } else {
            "cubes 1 km apart, too large at 2^-17 mm".to_string()
        },
        tol,
        a: cube(0.0),
        b: cube(KM + 10.0),
        expected: [
            Outcome::Solid {
                volume: 2.0 * v,
                lumps: 2,
            },
            Outcome::Empty,
            Outcome::Solid {
                volume: v,
                lumps: 1,
            },
        ],
        today: if fits {
            Today::Accepted
        } else {
            Today::ModelTooLarge
        },
        slack: 0.0,
        general_rotation: false,
    }
}

/// Two upright cylinders of radius 4 and height 8 standing side by side, their
/// axes `8 + gap * T` apart. At no gap they touch along a line, and the union
/// is not a manifold.
fn tangent_cylinders(gap: f64) -> Case {
    let one = Piece::Cylinder {
        radius: 4.0,
        height: 8.0,
        at: [0.0; 3],
    };
    let v = one.volume();
    let expected = if gap < 1.0 {
        [
            Outcome::Fault(Fault::NonManifold),
            Outcome::Empty,
            Outcome::Solid {
                volume: v,
                lumps: 1,
            },
        ]
    } else if gap <= 100.0 {
        [Outcome::Fault(Fault::GuardBand); 3]
    } else {
        [
            Outcome::Solid {
                volume: 2.0 * v,
                lumps: 2,
            },
            Outcome::Empty,
            Outcome::Solid {
                volume: v,
                lumps: 1,
            },
        ]
    };
    Case {
        name: name("tangent cylinders", gap, "", "apart"),
        tol: T,
        a: one,
        b: Piece::Cylinder {
            radius: 4.0,
            height: 8.0,
            at: [8.0 + gap * T, 0.0, 0.0],
        },
        expected,
        today: Today::Accepted,
        slack: 0.0,
        general_rotation: true,
    }
}

/// A 10 mm cube and a second box, both with whole-number corners, so that the
/// cells give the answer.
fn on_cells(name: &str, a: ([i32; 3], [i32; 3]), b: ([i32; 3], [i32; 3])) -> Case {
    let piece = |(lo, hi): ([i32; 3], [i32; 3])| Piece::Block {
        size: [0, 1, 2].map(|i| f64::from(hi[i] - lo[i])),
        at: lo.map(f64::from),
    };
    Case {
        name: name.to_string(),
        tol: T,
        a: piece(a),
        b: piece(b),
        expected: from_cells(a, b),
        today: Today::Accepted,
        slack: 0.0,
        general_rotation: true,
    }
}

/// A 10 mm cube with a plate of the given thickness against its side face, over
/// the plate's whole face. The plate is a sliver: its two faces are a
/// thickness apart, so one at or under the guard band is refused whole.
fn sliver(thickness: f64) -> Case {
    let cube = Piece::Block {
        size: [10.0; 3],
        at: [0.0; 3],
    };
    let plate = Piece::Block {
        size: [10.0, 10.0, thickness],
        at: [10.0, 0.0, 0.0],
    };
    let refused = thickness <= tolerance().guard_band();
    let (v, p) = (cube.volume(), plate.volume());
    let expected = if refused {
        [Outcome::Fault(Fault::GuardBand); 3]
    } else {
        [
            Outcome::Solid {
                volume: v + p,
                lumps: 1,
            },
            Outcome::Empty,
            Outcome::Solid {
                volume: v,
                lumps: 1,
            },
        ]
    };
    Case {
        name: format!("plate of {} tolerances against a cube", thickness / T),
        tol: T,
        a: cube,
        b: plate,
        expected,
        today: if refused {
            Today::GuardBand
        } else {
            Today::Accepted
        },
        slack: 0.0,
        general_rotation: false,
    }
}

pub(crate) fn corpus() -> Vec<Case> {
    let mut cases = Vec::new();
    for base in [0.0, FAR] {
        for offset in OFFSETS {
            cases.push(stacked(offset, base, T));
            if offset != 0.0 {
                cases.push(stacked(-offset, base, T));
            }
        }
    }
    for offset in OFFSETS {
        cases.push(stacked(offset, KM, COARSE));
        if offset != 0.0 {
            cases.push(stacked(-offset, KM, COARSE));
        }
    }
    cases.push(distant(COARSE));
    cases.push(distant(T));
    cases.extend(OFFSETS.map(tangent_cylinders));
    let cube = ([0, 0, 0], [10, 10, 10]);
    cases.push(on_cells("identical cubes", cube, cube));
    cases.push(on_cells(
        "a cube against half a face",
        cube,
        ([5, 0, 10], [15, 10, 20]),
    ));
    cases.push(on_cells(
        "a smaller cube in a corner, three faces shared",
        cube,
        ([0, 0, 0], [5, 5, 5]),
    ));
    cases.push(on_cells(
        "a corner on an edge",
        cube,
        ([10, 5, 10], [20, 15, 20]),
    ));
    cases.push(on_cells(
        "a corner on a corner",
        cube,
        ([10, 10, 10], [20, 20, 20]),
    ));
    cases.push(on_cells(
        "an edge along an edge",
        cube,
        ([10, 0, 10], [20, 10, 20]),
    ));
    let band = tolerance().guard_band();
    for thickness in [2.0 * T, band, band.next_up(), 101.0 * T] {
        cases.push(sliver(thickness));
    }
    cases
}

/// A copy moved by `frame`. The move itself is done at no finer than `2^-14`
/// mm, since a body 1e6 mm across is too far from the origin to move at
/// `2^-17` mm; the quarter turns are exact either way.
pub(crate) fn rotated(body: &Body, frame: Frame, tol: f64) -> Body {
    let mut moved = Body::new(IdSource::new());
    moved.copy_from_with_new_ids(body).unwrap();
    moved
        .transform(&RigidTransform::new(frame), tolerance_of(tol.max(COARSE)))
        .unwrap();
    moved
}

/// The placements to try on a case: none, two quarter turns about the origin,
/// which are exact, and, where a case allows, general ones.
pub(crate) fn placements(case: &Case) -> Vec<Option<Frame>> {
    let mut all = vec![
        None,
        quarter_turn(9, [0; 3]).map(Some).unwrap(),
        quarter_turn(20, [0; 3]).map(Some).unwrap(),
    ];
    if case.general_rotation {
        let mut general = Placements::new(7, 40.0, tolerance_of(case.tol)).unwrap();
        all.extend((0..3).map(|_| Some(general.general())));
    }
    all
}

fn close(a: f64, b: f64, slack: f64) -> bool {
    (a - b).abs() <= slack + 1e-9 * a.abs().max(b.abs())
}

#[test]
fn the_corpus_has_the_cases_the_plan_names() {
    let corpus = corpus();
    let has = |part: &str| corpus.iter().any(|c| c.name.contains(part));
    for offset in [
        "0 tol", "0.5 tol", "1 tol", "2 tol", "10 tol", "100 tol", "101 tol",
    ] {
        assert!(has(&format!("stacked cubes apart {offset}")));
        assert!(has(&format!("tangent cylinders {offset}")));
    }
    for part in [
        "overlapping",
        "700 m away",
        "1 km away at 2^-14 mm",
        "cubes 1 km apart, too large",
        "corner on an edge",
        "plate of",
    ] {
        assert!(has(part), "{part}");
    }
    assert_eq!(corpus.len(), 3 * 13 + 2 + 7 + 6 + 4);
}

#[test]
fn the_operands_have_the_volumes_of_their_closed_forms() {
    for case in corpus() {
        for piece in [case.a, case.b] {
            let measured = measure::volume(&piece.build(case.tol)).unwrap();
            assert!(
                close(measured, piece.volume(), 0.0),
                "{}: measured {measured}, closed form {}",
                case.name,
                piece.volume()
            );
        }
    }
}

#[test]
fn an_integer_cornered_cube_measures_exactly() {
    let cube = Piece::Block {
        size: [10.0; 3],
        at: [0.0; 3],
    }
    .build(T);
    assert_eq!(measure::volume(&cube).unwrap(), 1000.0);
}

#[test]
fn the_expected_volumes_obey_the_set_identities() {
    for case in corpus() {
        let [union, intersection, subtraction] = case.expected;
        let (va, vb) = (case.a.volume(), case.b.volume());
        let volume = |outcome| match outcome {
            Outcome::Solid { volume, .. } => Some(volume),
            Outcome::Empty => Some(0.0),
            Outcome::Fault(_) => None,
        };
        if let (Some(u), Some(i)) = (volume(union), volume(intersection)) {
            assert!(
                close(u + i, va + vb, case.slack),
                "{}: union and intersection",
                case.name
            );
        }
        if let (Some(i), Some(s)) = (volume(intersection), volume(subtraction)) {
            assert!(close(s, va - i, case.slack), "{}: subtraction", case.name);
        }
    }
}

#[test]
fn the_closed_forms_agree_with_the_cells_where_both_apply() {
    let at_zero = stacked(0.0, 0.0, T);
    let cells = from_cells(([0, 0, 0], [10, 10, 10]), ([0, 0, 10], [10, 10, 20]));
    assert_eq!(at_zero.expected, cells);
}

#[test]
fn the_offsets_fall_on_the_right_side_of_each_limit() {
    let by_name = |_: &str, offset: f64| tangent_cylinders(offset).expected;
    // Strictly under a tolerance coincides; exactly one does not.
    assert_eq!(
        by_name("tangent", 0.5)[0],
        Outcome::Fault(Fault::NonManifold)
    );
    assert_eq!(by_name("tangent", 1.0)[0], Outcome::Fault(Fault::GuardBand));
    // Exactly 100 is refused; 101 is clear.
    assert_eq!(
        by_name("tangent", 100.0)[0],
        Outcome::Fault(Fault::GuardBand)
    );
    assert!(matches!(
        by_name("tangent", 101.0)[0],
        Outcome::Solid { lumps: 2, .. }
    ));
    let overlap_100 = stacked(-100.0, 0.0, T).expected;
    assert_eq!(overlap_100, [Outcome::Fault(Fault::GuardBand); 3]);
    assert!(matches!(
        stacked(-101.0, 0.0, T).expected[1],
        Outcome::Solid { .. }
    ));
}

#[test]
fn today_check_operands_gives_what_the_case_records() {
    for case in corpus() {
        for frame in placements(&case) {
            let (a, b) = (case.a.build(case.tol), case.b.build(case.tol));
            let (a, b) = match frame {
                Some(frame) => (rotated(&a, frame, case.tol), rotated(&b, frame, case.tol)),
                None => (a, b),
            };
            assert_eq!(today(&a, &b, case.tol), case.today, "{}", case.name);
        }
    }
}

#[test]
fn a_plate_at_the_guard_band_is_refused_and_one_ulp_over_is_not() {
    let band = tolerance().guard_band();
    assert_eq!(band, 100.0 * T);
    let at = sliver(band);
    let over = sliver(band.next_up());
    assert_eq!(at.today, Today::GuardBand);
    assert_eq!(over.today, Today::Accepted);
    assert_eq!(today(&at.a.build(T), &at.b.build(T), T), Today::GuardBand);
    assert_eq!(
        today(&over.a.build(T), &over.b.build(T), T),
        Today::Accepted
    );
}
