//! Properties of `line_up_sections`: idempotence, symmetry, chains, similarity invariance,
//! dynamic range, `as_given`, no mutation.
//!
//! The integer pentagon and its answer are from `oracle/sections.py` ("integer pentagon"):
//! section 1 is the pentagon's list rotated by 2, moved by (1, -1, 3) and jittered by integers;
//! the exact sums are `C = [23, 13, 142, 232, 156]`, a unique maximum at shift 3.

use crate::common::sections::*;
use rcad_construct::{LineUpOptions, SectionChange, StartMove, line_up_sections};

const KEEP: SectionChange = SectionChange::new(false, StartMove::Unchanged);

fn run(sections: &[Section]) -> rcad_construct::LinedUp {
    line_up_sections(sections, LineUpOptions::default(), tol(1e-5, 1e-11)).unwrap()
}

const PENT: [Xyz; 5] = [
    [0.0, 0.0, 0.0],
    [6.0, 0.0, 0.0],
    [8.0, 5.0, 0.0],
    [3.0, 9.0, 0.0],
    [-2.0, 5.0, 0.0],
];
const PENT_B: [Xyz; 5] = [
    [9.0, 4.0, 3.0],
    [5.0, 8.0, 3.0],
    [-1.0, 3.0, 3.0],
    [1.0, 0.0, 3.0],
    [6.0, -1.0, 3.0],
];

fn pentagons() -> Vec<Section> {
    vec![closed_polygon(&PENT), closed_polygon(&PENT_B)]
}

fn squares(k: usize) -> Vec<Section> {
    vec![unit_square(0.0), rotate_list(&unit_square(1.0), k)]
}

/// A set of inputs that exercise every kind of change.
fn inputs() -> Vec<(&'static str, Vec<Section>)> {
    let path: Vec<Xyz> = vec![[0.0; 3], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 1.0, 0.0]];
    let back: Vec<Xyz> = path.iter().rev().map(|q| [q[0], q[1], 1.0]).collect();
    vec![
        ("pentagons", pentagons()),
        ("rotated squares", squares(1)),
        (
            "mirrored square",
            vec![
                unit_square(0.0),
                rotate_list(&mirror_x(&unit_square(1.0)), 1),
            ],
        ),
        (
            "open reversed",
            vec![open_polyline(&path), open_polyline(&back)],
        ),
        (
            "circles",
            vec![circle_section(1.0, 0.0, 0.0), circle_section(1.0, 1.9, 1.0)],
        ),
        (
            "three squares",
            vec![
                unit_square(0.0),
                rotate_list(&unit_square(1.0), 1),
                rotate_list(&unit_square(2.0), 3),
            ],
        ),
    ]
}

// ---------------------------------------------------------------- the integer oracle

#[test]
fn the_integer_pentagon_is_started_at_the_exact_best_corner() {
    // oracle/sections.py: unique maximum 232 at shift 3; the next best is 156.
    let out = run(&pentagons());
    assert_eq!(
        out.changes[1],
        SectionChange::new(false, StartMove::Segment(3))
    );
}

// ---------------------------------------------------------------- idempotence

#[test]
fn lining_up_the_output_changes_nothing() {
    for (name, sections) in inputs() {
        let once = run(&sections);
        let twice = run(&once.sections);
        assert_eq!(twice.sections, once.sections, "{name}: bit for bit");
        assert_eq!(twice.changes, vec![KEEP; sections.len()], "{name}");
    }
}

// ---------------------------------------------------------------- first section, mutation

#[test]
fn the_first_section_is_never_changed() {
    for (name, sections) in inputs() {
        let out = run(&sections);
        assert_eq!(out.changes[0], KEEP, "{name}");
        assert_eq!(out.sections[0], sections[0], "{name}");
    }
}

#[test]
fn the_input_is_not_modified() {
    for (name, sections) in inputs() {
        let before = sections.clone();
        let _ = run(&sections);
        assert_eq!(sections, before, "{name}");
    }
}

#[test]
fn one_report_per_section() {
    for (name, sections) in inputs() {
        let out = run(&sections);
        assert_eq!(out.sections.len(), sections.len(), "{name}");
        assert_eq!(out.changes.len(), sections.len(), "{name}");
    }
}

// ---------------------------------------------------------------- as_given

#[test]
fn as_given_is_the_input_bit_for_bit() {
    for (name, sections) in inputs() {
        let out = line_up_sections(
            &sections,
            LineUpOptions::default().with_as_given(true),
            tol(1e-5, 1e-11),
        )
        .unwrap();
        assert_eq!(out.sections, sections, "{name}");
        assert_eq!(out.changes, vec![KEEP; sections.len()], "{name}");
    }
}

// ---------------------------------------------------------------- symmetry

#[test]
fn swapping_the_two_sections_inverts_the_shift() {
    // C_k(A, B) = C_{-k}(B, A): [A, B] shifts B by k iff [B, A] shifts A by (n - k) % n.
    // Squares have no tie unless they are the diamond, and these are not.
    for k in 0..4 {
        let (a, b) = (unit_square(0.0), rotate_list(&unit_square(1.0), k));
        let ab = run(&[a.clone(), b.clone()]).changes[1].start;
        let ba = run(&[b, a]).changes[1].start;
        let shift = |m: StartMove| match m {
            StartMove::Unchanged => 0,
            StartMove::Segment(s) => s,
            _ => unreachable!(),
        };
        assert_eq!((shift(ab) + shift(ba)) % 4, 0, "k = {k}: {ab:?} and {ba:?}");
        assert_eq!(shift(ba), k, "k = {k}");
    }
}

#[test]
fn the_pentagon_pair_is_symmetric() {
    let ab = run(&pentagons()).changes[1].start;
    let mut swapped = pentagons();
    swapped.reverse();
    let ba = run(&swapped).changes[1].start;
    assert_eq!(ab, StartMove::Segment(3));
    assert_eq!(ba, StartMove::Segment(2), "(5 - 3) % 5");
}

// ---------------------------------------------------------------- chain and transitivity

#[test]
fn two_rotated_copies_are_both_brought_back_and_agree_with_the_pair() {
    let a = unit_square(0.0);
    let b = rotate_list(&unit_square(1.0), 1);
    let c = rotate_list(&unit_square(2.0), 3);
    let chain = run(&[a.clone(), b, c.clone()]);
    assert_eq!(chain.changes[1].start, StartMove::Segment(3));
    assert_eq!(chain.changes[2].start, StartMove::Segment(1));
    // A is lined up with C directly: the same C comes out, as far as its curves go.
    let direct = run(&[a, c]);
    assert_eq!(direct.sections[1], chain.sections[2]);
    // All three start at the same corner in x and y.
    let xy0: Vec<_> = joints_closed(&chain.sections[0])
        .iter()
        .map(|q| [q[0], q[1]])
        .collect();
    for (i, section) in chain.sections.iter().enumerate().take(3).skip(1) {
        let xyi: Vec<_> = joints_closed(section)
            .iter()
            .map(|q| [q[0], q[1]])
            .collect();
        assert_eq!(xyi, xy0, "section {i}");
    }
}

// ---------------------------------------------------------------- similarity invariance

fn changes_of(sections: &[Section]) -> Vec<SectionChange> {
    run(sections).changes
}

#[test]
fn swapping_or_negating_axes_of_every_section_gives_the_same_changes() {
    for (name, sections) in inputs() {
        let want = changes_of(&sections);
        for order in [[1, 0, 2], [2, 1, 0], [0, 2, 1], [1, 2, 0], [2, 0, 1]] {
            let moved: Vec<_> = sections.iter().map(|s| permute_axes(s, order)).collect();
            assert_eq!(changes_of(&moved), want, "{name}, axes {order:?}");
        }
        for axis in 0..3 {
            let moved: Vec<_> = sections.iter().map(|s| negate_axis(s, axis)).collect();
            assert_eq!(changes_of(&moved), want, "{name}, negated axis {axis}");
        }
    }
}

#[test]
fn an_integer_translation_of_integer_sections_gives_the_same_changes() {
    // The dot-sum measure is not translation-invariant term by term, but its comparisons are:
    // the extra terms are the same for every shift (and for turned and as given).
    let integer_inputs = [pentagons(), squares(1), squares(3)];
    for sections in integer_inputs {
        let want = changes_of(&sections);
        for d in [[7.0, -3.0, 11.0], [1048576.0, -2097152.0, 4194304.0]] {
            let moved: Vec<_> = sections.iter().map(|s| translate(s, d)).collect();
            assert_eq!(changes_of(&moved), want, "shift {d:?}");
        }
    }
}

#[test]
fn an_integer_translation_of_one_section_gives_the_same_changes() {
    // sum_j a_j . (b_{j+k} + d) = C_k + (sum_j a_j) . d: the extra term does not depend on k.
    // Moving the reference instead adds d . (sum_j b_j), the same for every k as well. Moving
    // any one section of integer inputs, by an integer, leaves every sum exact in f64.
    let three = vec![
        unit_square(0.0),
        rotate_list(&unit_square(1.0), 1),
        rotate_list(&unit_square(2.0), 3),
    ];
    for sections in [pentagons(), squares(1), squares(3), three] {
        let want = changes_of(&sections);
        for d in [[7.0, -3.0, 11.0], [1048576.0, -2097152.0, 4194304.0]] {
            for which in 0..sections.len() {
                let moved: Vec<_> = sections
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
                assert_eq!(changes_of(&moved), want, "section {which} moved by {d:?}");
            }
        }
    }
}

#[test]
fn scaling_by_a_power_of_two_gives_the_same_changes_from_minus_40_to_40() {
    // The linear tolerance is scaled with the sections; the angular one is not.
    for (name, sections) in inputs().into_iter().filter(|(n, _)| *n != "circles") {
        let want = changes_of(&sections);
        for s in -40..=40 {
            let scaled: Vec<_> = sections.iter().map(|x| scale_pow2(x, s)).collect();
            let out = line_up_sections(
                &scaled,
                LineUpOptions::default(),
                tol(1e-5 * pow2(s), 1e-11),
            )
            .unwrap();
            assert_eq!(out.changes, want, "{name}, s = {s}");
        }
    }
}

#[test]
fn scaling_circles_by_a_power_of_two_gives_the_same_move_to_rounding() {
    // One smooth segment: the report holds a parameter, which is scale-free, so it agrees to
    // rounding rather than exactly.
    let sections = vec![circle_section(1.0, 0.0, 0.0), circle_section(1.0, 1.9, 1.0)];
    let StartMove::Parameter(want) = changes_of(&sections)[1].start else {
        panic!()
    };
    for s in [-40, -10, 0, 10, 40] {
        let scaled: Vec<_> = sections.iter().map(|x| scale_pow2(x, s)).collect();
        let out = line_up_sections(
            &scaled,
            LineUpOptions::default(),
            tol(1e-5 * pow2(s), 1e-11),
        )
        .unwrap();
        let StartMove::Parameter(got) = out.changes[1].start else {
            panic!("s = {s}")
        };
        assert!((got - want).abs() < 1e-9, "s = {s}: {got} vs {want}");
    }
}

// ---------------------------------------------------------------- wide dynamic range

#[test]
fn closed_sections_at_very_large_and_very_small_scales_are_started_exactly() {
    // The integer pentagons scaled by 2^300 and 2^-300: coordinates about 2^303 (resp. 2^-297),
    // sums of products about 2^606 (resp. 2^-594), far outside what the span of s = -40..=40
    // covers but inside f64 for the vector area (spec 3.3). The linear tolerance is scaled with
    // the sections. A start chosen by exact sums is the same at every scale.
    // Not tested here: scales whose products overflow f64 (about 2^520 and above): the area
    // quadrature of P4-9 works in f64 and is expected to refuse or overflow there; that is a
    // limit of 3.3, not of the exact comparison, which `dot_sums.rs` covers over the full range.
    for s in [-300, 300] {
        let scaled: Vec<_> = pentagons().iter().map(|x| scale_pow2(x, s)).collect();
        let out = line_up_sections(
            &scaled,
            LineUpOptions::default(),
            tol(1e-5 * pow2(s), 1e-11),
        )
        .unwrap();
        assert_eq!(out.changes[1].start, StartMove::Segment(3), "s = {s}");
    }
}
