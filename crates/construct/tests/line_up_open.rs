//! `line_up_sections` on open sections: turn a section that runs the other way.
//!
//! The measure is the sum of squared joint distances to the previous (lined-up) section,
//! compared exactly as the greatest `sum a_j . b_j`. Oracle values are in `oracle/sections.py`
//! (exact Fractions): each test says which line of its output it uses.

use crate::common::sections::*;
use rcad_construct::{LineUpOptions, SectionChange, StartMove, line_up_sections};

fn t() -> numeric::Tolerance {
    tol(1e-5, 1e-11)
}

fn run(sections: &[Section]) -> rcad_construct::LinedUp {
    line_up_sections(sections, LineUpOptions::default(), t()).unwrap()
}

const KEEP: SectionChange = SectionChange::new(false, StartMove::Unchanged);
const TURN: SectionChange = SectionChange::new(true, StartMove::Unchanged);

fn reversed_joints(joints: &[Xyz]) -> Vec<Xyz> {
    joints.iter().rev().copied().collect()
}

/// A polyline of 3 joints from the origin along `end`, the middle joint at half of it.
fn line(end: [f64; 2], z: f64) -> Section {
    open_polyline(&[
        [0.0, 0.0, z],
        [end[0] / 2.0, end[1] / 2.0, z],
        [end[0], end[1], z],
    ])
}

// ---------------------------------------------------------------- the basic case

const PATH: [Xyz; 4] = [
    [0.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [1.0, 1.0, 0.0],
    [2.0, 1.0, 0.0],
];

fn lifted(joints: &[Xyz], z: f64) -> Vec<Xyz> {
    joints.iter().map(|q| [q[0], q[1], z]).collect()
}

#[test]
fn the_same_way_round_is_kept() {
    let sections = vec![open_polyline(&PATH), open_polyline(&lifted(&PATH, 1.0))];
    let lined = run(&sections);
    assert_eq!(lined.changes, vec![KEEP, KEEP]);
    assert_eq!(lined.sections, sections);
}

#[test]
fn the_other_way_round_is_turned() {
    let back = reversed_joints(&lifted(&PATH, 1.0));
    let sections = vec![open_polyline(&PATH), open_polyline(&back)];
    let lined = run(&sections);
    assert_eq!(lined.changes, vec![KEEP, TURN]);
    // After the turn the joints are the given path, lifted: x and y match section 0 bit for bit.
    let joints = joints_open(&lined.sections[1]);
    assert_eq!(joints, lifted(&PATH, 1.0));
    assert_eq!(lined.sections[0], sections[0]);
}

#[test]
fn a_turned_section_is_the_segments_in_the_other_order_each_reversed() {
    let back = open_polyline(&reversed_joints(&lifted(&PATH, 1.0)));
    let lined = run(&[open_polyline(&PATH), back.clone()]);
    let expected: Section = back.iter().rev().map(|c| c.reversed().unwrap()).collect();
    assert_eq!(lined.sections[1], expected);
}

#[test]
fn one_segment_turned() {
    // Oracle by hand: a = (1,0,0)-(5,0,0), b = (5,0,1)-(1,0,1).
    // given: 1*5 + 5*1 ... a0.b0 = 5, a1.b1 = 5 -> 10; turned: a0.b1 = 1, a1.b0 = 25 -> 26. Turned.
    let a = open_polyline(&[[1.0, 0.0, 0.0], [5.0, 0.0, 0.0]]);
    let b = open_polyline(&[[5.0, 0.0, 1.0], [1.0, 0.0, 1.0]]);
    let lined = run(&[a, b]);
    assert_eq!(lined.changes[1], TURN);
}

#[test]
fn open_sections_never_move_their_start() {
    let back = open_polyline(&reversed_joints(&lifted(&PATH, 1.0)));
    for second in [open_polyline(&lifted(&PATH, 1.0)), back] {
        let lined = run(&[open_polyline(&PATH), second]);
        assert_eq!(lined.changes[1].start, StartMove::Unchanged);
    }
}

// ---------------------------------------------------------------- ties

const A2: [Xyz; 2] = [[-1.0, 0.0, 0.0], [1.0, 0.0, 0.0]];

fn b2(x0: f64) -> Section {
    open_polyline(&[[x0, -1.0, 1.0], [0.0, 1.0, 1.0]])
}

#[test]
fn an_exact_tie_keeps_the_section_as_given() {
    // oracle/sections.py, "open sections": tie, given 0, turned 0.
    let lined = run(&[open_polyline(&A2), b2(0.0)]);
    assert_eq!(lined.changes[1], KEEP);
    assert_eq!(lined.sections[1], b2(0.0));
}

#[test]
fn the_tie_is_kept_however_often_it_is_run() {
    let sections = vec![open_polyline(&A2), b2(0.0)];
    let first = run(&sections);
    for _ in 0..100 {
        assert_eq!(run(&sections), first);
    }
}

#[test]
fn one_subnormal_unit_over_the_tie_turns() {
    // b0.x = +2^-1074: given = a0.b0 + a1.b1 = -e, turned = a0.b1 + a1.b0 = +e.
    // The difference is 2^-1073 against terms of size 1: rounding in f64 would call it a tie.
    let lined = run(&[open_polyline(&A2), b2(5e-324)]);
    assert_eq!(lined.changes[1], TURN);
}

#[test]
fn one_subnormal_unit_under_the_tie_keeps() {
    // b0.x = -2^-1074: given = +e, turned = -e.
    let lined = run(&[open_polyline(&A2), b2(-5e-324)]);
    assert_eq!(lined.changes[1], KEEP);
}

// ---------------------------------------------------------------- the reference is the previous section

#[test]
fn each_section_is_compared_with_the_one_before_it_as_lined_up() {
    // Lines from the origin along A = (5,0,0), B = (3,4,0), C = (-7,24,0), all as given.
    // oracle/sections.py, "chain through lines": A B given 75/4 > turned 15/4;
    // B C given 375/4 > turned 75/4; A C given -175/4 < turned -35/4.
    // So against its neighbour each is kept; against section 0 C alone would be turned.
    let (a, b, c) = (
        line([5.0, 0.0], 0.0),
        line([3.0, 4.0], 0.0),
        line([-7.0, 24.0], 0.0),
    );
    let chain = run(&[a.clone(), b.clone(), c.clone()]);
    assert_eq!(chain.changes, vec![KEEP, KEEP, KEEP]);
    let direct = run(&[a, c]);
    assert_eq!(direct.changes[1], TURN);
}

#[test]
fn a_turned_predecessor_is_the_reference_for_the_next() {
    // B is given reversed (turned back to A's way); C is given A's way. Against the lined-up
    // B, C is kept; against the raw (reversed) B it would be turned.
    let a = line([5.0, 0.0], 0.0);
    let b_reversed = open_polyline(&reversed_joints(&joints_open(&line([3.0, 4.0], 0.0))));
    let c = line([-7.0, 24.0], 0.0);
    let lined = run(&[a, b_reversed, c]);
    assert_eq!(lined.changes, vec![KEEP, TURN, KEEP]);
}

// ---------------------------------------------------------------- properties

#[test]
fn no_turn_is_needed_twice() {
    let sections = vec![
        open_polyline(&PATH),
        open_polyline(&reversed_joints(&lifted(&PATH, 1.0))),
        open_polyline(&reversed_joints(&lifted(&PATH, 2.0))),
    ];
    let once = run(&sections);
    assert_eq!(once.changes, vec![KEEP, TURN, TURN]);
    let twice = run(&once.sections);
    assert_eq!(twice.sections, once.sections, "bit for bit");
    assert_eq!(twice.changes, vec![KEEP; 3]);
}

#[test]
fn turning_is_symmetric_without_a_tie() {
    // [A, B] turns B iff [B, A] turns A.
    let a = open_polyline(&PATH);
    let b = open_polyline(&reversed_joints(&lifted(&PATH, 1.0)));
    assert!(run(&[a.clone(), b.clone()]).changes[1].turned);
    assert!(run(&[b, a]).changes[1].turned);
    let a = open_polyline(&PATH);
    let b = open_polyline(&lifted(&PATH, 1.0));
    assert!(!run(&[a.clone(), b.clone()]).changes[1].turned);
    assert!(!run(&[b, a]).changes[1].turned);
}

#[test]
fn the_input_is_not_modified() {
    let sections = vec![
        open_polyline(&PATH),
        open_polyline(&reversed_joints(&lifted(&PATH, 1.0))),
    ];
    let before = sections.clone();
    let _ = run(&sections);
    assert_eq!(sections, before);
}

// ---------------------------------------------------------------- similarity and range

fn expected_changes(sections: &[Section]) -> Vec<SectionChange> {
    run(sections).changes
}

#[test]
fn axes_swapped_or_negated_give_the_same_changes() {
    let sections = vec![
        open_polyline(&PATH),
        open_polyline(&reversed_joints(&lifted(&PATH, 1.0))),
        open_polyline(&lifted(&PATH, 2.0)),
    ];
    let want = expected_changes(&sections);
    assert_eq!(want, vec![KEEP, TURN, KEEP]);
    for order in [[1, 0, 2], [2, 1, 0], [0, 2, 1], [1, 2, 0], [2, 0, 1]] {
        let moved: Vec<Section> = sections.iter().map(|s| permute_axes(s, order)).collect();
        assert_eq!(expected_changes(&moved), want, "axes {order:?}");
    }
    for axis in 0..3 {
        let moved: Vec<Section> = sections.iter().map(|s| negate_axis(s, axis)).collect();
        assert_eq!(expected_changes(&moved), want, "negated axis {axis}");
    }
}

#[test]
fn an_integer_translation_gives_the_same_changes() {
    let sections = vec![
        open_polyline(&PATH),
        open_polyline(&reversed_joints(&lifted(&PATH, 1.0))),
    ];
    let want = expected_changes(&sections);
    for d in [[7.0, -3.0, 11.0], [1073741824.0, -1073741824.0, 5.0]] {
        let moved: Vec<Section> = sections.iter().map(|s| translate(s, d)).collect();
        assert_eq!(expected_changes(&moved), want, "shift {d:?}");
    }
}

#[test]
fn an_integer_translation_of_one_section_gives_the_same_changes() {
    // sum (a_j + d) . b_j = sum a_j . b_j + d . sum b_j, and sum b_j is the same for the given
    // order and the turned one; the same when b is moved: the extra term is sum a_j . d for
    // both. So the decision cannot change, whichever one section is moved (exact in f64: all
    // values are integers well under 2^53).
    let sections = vec![
        open_polyline(&PATH),
        open_polyline(&reversed_joints(&lifted(&PATH, 1.0))),
        open_polyline(&lifted(&PATH, 2.0)),
    ];
    let want = expected_changes(&sections);
    assert_eq!(want, vec![KEEP, TURN, KEEP]);
    for d in [[7.0, -3.0, 11.0], [1073741824.0, -1073741824.0, 5.0]] {
        for which in 0..3 {
            let moved: Vec<Section> = sections
                .iter()
                .enumerate()
                .map(|(i, s)| {
                    if i == which {
                        translate(s, d)
                    } else {
                        s.clone()
                    }
                })
                .collect();
            assert_eq!(
                expected_changes(&moved),
                want,
                "section {which} moved by {d:?}"
            );
        }
    }
}

#[test]
fn scaling_by_a_power_of_two_gives_the_same_changes() {
    // s from -40 to +40, the linear tolerance scaled with the sections.
    let sections = vec![
        open_polyline(&PATH),
        open_polyline(&reversed_joints(&lifted(&PATH, 1.0))),
    ];
    let want = expected_changes(&sections);
    for s in -40..=40 {
        let scaled: Vec<Section> = sections.iter().map(|x| scale_pow2(x, s)).collect();
        let lined = line_up_sections(
            &scaled,
            LineUpOptions::default(),
            tol(1e-5 * pow2(s), 1e-11),
        )
        .unwrap();
        assert_eq!(lined.changes, want, "s = {s}");
    }
}

#[test]
fn products_that_overflow_or_underflow_in_f64_still_decide_correctly() {
    // Section 1 is section 0 reversed and lifted. At 2^+-600 the products of coordinates
    // overflow (2^1200) or underflow (2^-1200) in f64; a float comparison would call a tie and
    // keep it as given. The exact comparison turns it: unscaled, given 10 and turned 26 (see
    // `one_segment_turned`), each times 2^(2s).
    let a = open_polyline(&[[1.0, 0.0, 0.0], [5.0, 0.0, 0.0]]);
    let b = open_polyline(&[[5.0, 0.0, 1.0], [1.0, 0.0, 1.0]]);
    for s in [-600, -500, 500, 600] {
        let lined = line_up_sections(
            &[scale_pow2(&a, s), scale_pow2(&b, s)],
            LineUpOptions::default(),
            tol(1e-5 * pow2(s.min(0)), 1e-11), // the linear tolerance stays positive and finite
        )
        .unwrap();
        assert_eq!(lined.changes[1], TURN, "s = {s}");
    }
}

// ---------------------------------------------------------------- errors from reversed() pass through unchanged

#[test]
fn a_segment_that_cannot_be_reversed_is_reported_as_reversed_reports_it() {
    // Section 1 runs the other way (joint sums: given 0, turned 4), so it is turned. Its segment
    // has the domain [0.5, 3] and a knot at next_up(0.5): (0.5 + 3) - next_up(0.5) rounds to 3,
    // the other end, so reversed() refuses with KnotsCollide { first: 0.5, second: next_up(0.5) }
    // (`oracle/edges.py`, "reversal passthrough"). The error comes back unchanged, wrapped as
    // ConstructError::Nurbs, not replaced by a construct error and not a panic.
    let a = vec![segment([0.0, 0.0, 0.0], [2.0, 0.0, 0.0])];
    let b = vec![
        nurbs::NurbsCurve::new(
            nurbs::KnotVector::new(1, vec![0.5, 0.5, up(0.5), 3.0, 3.0]).unwrap(),
            vec![
                pt([2.0, 0.0, 1.0]),
                pt([1.0, 0.0, 1.0]),
                pt([0.0, 0.0, 1.0]),
            ],
            vec![1.0; 3],
        )
        .unwrap(),
    ];
    let expected = b[0].reversed().unwrap_err();
    assert_eq!(
        expected,
        nurbs::NurbsError::KnotsCollide {
            first: 0.5,
            second: up(0.5)
        },
        "fixture"
    );
    let err = line_up_sections(&[a, b], LineUpOptions::default(), t()).unwrap_err();
    assert_eq!(err, rcad_construct::ConstructError::Nurbs(expected));
}
