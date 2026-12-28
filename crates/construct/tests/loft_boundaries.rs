//! Part b of P4-13: the thresholds of `loft`, each tested at, just under and
//! just over, with the comparison named (`<` or `<=`).
//!
//! - sections: fewer than 2 are refused; the default degree is
//!   `min(3, n - 1)`;
//! - a caller's degree is accepted for `1 <= q`, `q <= n - 1` and
//!   `q <= MAX_DEGREE` (all `<=`);
//! - two sections are too close when `D < linear` (`<`, as
//!   `Tolerance::is_zero`); weights do not enter `D`;
//! - a result weight must be `> 0.0` and finite;
//! - every section has as many segments as section 0.
//!
//! Written before the implementation (the dev adds `loft`, `Loft`,
//! `LoftOptions`, the new `ConstructError` variants and `fit` as a dependency
//! of `construct`). Helpers are local to this file.

use fit::Parameterization;
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, MAX_DEGREE, NurbsCurve};
use rcad_construct::{ConstructError, LoftOptions, loft};

// ---- helpers ---------------------------------------------------------------

fn tol() -> Tolerance {
    Tolerance::default()
}

fn linear() -> f64 {
    tol().linear()
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

/// A Bezier curve on `[0, 1]` of degree `points.len() - 1`.
fn bezier(points: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    let degree = points.len() - 1;
    let mut knots = vec![0.0; degree + 1];
    knots.extend(vec![1.0; degree + 1]);
    NurbsCurve::new(
        KnotVector::new(degree, knots).unwrap(),
        points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        weights.to_vec(),
    )
    .unwrap()
}

/// A straight segment from `(x0, 0, z)` to `(x0 + 1, 0, z)`.
fn line(x0: f64, z: f64) -> NurbsCurve {
    bezier(&[[x0, 0.0, z], [x0 + 1.0, 0.0, z]], &[1.0, 1.0])
}

/// A section of `m` segments, each a unit line, joined bit for bit (integer
/// coordinates), at height `z`: segment `s` runs from `x = s` to `x = s + 1`.
fn chain(m: usize, z: f64) -> Vec<NurbsCurve> {
    (0..m).map(|s| line(s as f64, z)).collect()
}

/// One-segment sections, each a unit line, at the given heights.
fn lines_at(zs: &[f64]) -> Vec<Vec<NurbsCurve>> {
    zs.iter().map(|&z| vec![line(0.0, z)]).collect()
}

/// `n` one-segment sections one unit apart along z (`D = 1` for every pair).
fn unit_stack(n: usize) -> Vec<Vec<NurbsCurve>> {
    lines_at(&(0..n).map(|k| k as f64).collect::<Vec<_>>())
}

fn with_degree(degree: usize) -> LoftOptions {
    LoftOptions::default().with_degree(degree)
}

fn uniform(degree: usize) -> LoftOptions {
    LoftOptions::default()
        .with_degree(degree)
        .with_parameterization(Parameterization::UNIFORM)
}

// ---- number of sections: fewer than 2 are refused ----------------------------

#[test]
fn no_sections_is_too_few_with_count_zero() {
    assert_eq!(
        loft(&[], LoftOptions::default(), tol()).unwrap_err(),
        ConstructError::TooFewSections { count: 0 }
    );
}

#[test]
fn one_section_is_too_few_with_count_one() {
    // `n < 2` is refused; `n == 2` is the smallest accepted (next test).
    assert_eq!(
        loft(&unit_stack(1), LoftOptions::default(), tol()).unwrap_err(),
        ConstructError::TooFewSections { count: 1 }
    );
}

#[test]
fn two_sections_are_accepted() {
    let l = loft(&unit_stack(2), LoftOptions::default(), tol()).unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 1);
    assert_eq!(l.pieces()[0].sections.len(), 2);
    assert_eq!(l.pieces()[0].parameters.len(), 2);
}

#[test]
fn too_few_sections_is_checked_even_with_a_bad_degree() {
    assert_eq!(
        loft(&unit_stack(1), with_degree(0), tol()).unwrap_err(),
        ConstructError::TooFewSections { count: 1 }
    );
}

// ---- default degree: min(3, n - 1) --------------------------------------------

#[test]
fn the_default_degree_is_n_minus_one_up_to_three() {
    // n = 2, 3, 4 give 1, 2, 3; n = 5 gives 3 (min(3, 4)), and so do more.
    for (n, q) in [(2, 1), (3, 2), (4, 3), (5, 3), (6, 3), (9, 3)] {
        let l = loft(&unit_stack(n), LoftOptions::default(), tol()).unwrap();
        assert_eq!(l.pieces()[0].surfaces[0].v_degree(), q, "{n} sections");
    }
}

#[test]
fn the_default_degree_gives_bezier_knots_up_to_four_sections() {
    // [0; q + 1] ++ [1; q + 1] exactly, when n = q + 1.
    for (n, q) in [(2, 1), (3, 2), (4, 3)] {
        let l = loft(&unit_stack(n), LoftOptions::default(), tol()).unwrap();
        let mut expected = vec![0.0; q + 1];
        expected.extend(vec![1.0; q + 1]);
        assert_eq!(
            l.pieces()[0].surfaces[0].v_knots().as_slice(),
            expected.as_slice()
        );
    }
}

#[test]
fn five_sections_at_default_degree_have_one_interior_knot() {
    let l = loft(&unit_stack(5), LoftOptions::default(), tol()).unwrap();
    assert_eq!(l.pieces()[0].surfaces[0].v_degree(), 3);
    assert_eq!(
        l.pieces()[0].surfaces[0].v_knots().as_slice().len(),
        4 + 4 + 1
    );
}

#[test]
fn a_caller_degree_replaces_the_default() {
    // 5 sections: default 3; ask for 2 and for 4.
    for q in [1, 2, 4] {
        let l = loft(&unit_stack(5), with_degree(q), tol()).unwrap();
        assert_eq!(l.pieces()[0].surfaces[0].v_degree(), q);
    }
}

// ---- caller degree: 1 <= q <= n - 1 (<=), q <= MAX_DEGREE (<=) --------------------

#[test]
fn degree_zero_is_refused() {
    assert_eq!(
        loft(&unit_stack(3), with_degree(0), tol()).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 0,
            sections: 3
        }
    );
}

#[test]
fn degree_one_is_the_smallest_accepted() {
    // `1 <= q`.
    assert!(loft(&unit_stack(3), with_degree(1), tol()).is_ok());
}

#[test]
fn degree_n_minus_one_is_accepted_and_n_is_refused() {
    // `q <= n - 1`: at the limit accepted, one over refused, for several n.
    for n in 2..=7 {
        let l = loft(&unit_stack(n), with_degree(n - 1), tol()).unwrap();
        assert_eq!(l.pieces()[0].surfaces[0].v_degree(), n - 1, "{n} sections");
        assert_eq!(
            loft(&unit_stack(n), with_degree(n), tol()).unwrap_err(),
            ConstructError::InvalidDegree {
                degree: n,
                sections: n
            },
            "{n} sections, degree {n}"
        );
        assert_eq!(
            loft(&unit_stack(n), with_degree(n + 1), tol()).unwrap_err(),
            ConstructError::InvalidDegree {
                degree: n + 1,
                sections: n
            }
        );
    }
}

#[test]
fn the_degree_limit_of_the_spline_type_is_25() {
    // The boundary tests below are written for this value.
    assert_eq!(MAX_DEGREE, 25);
}

#[test]
fn degree_25_with_26_sections_is_accepted() {
    // `q <= MAX_DEGREE` at the limit, and also `q <= n - 1` at its limit.
    // If `fit` refuses this (a conditioning limit), that is a finding for the
    // PR body: this test is not to be loosened.
    match loft(&unit_stack(26), with_degree(25), tol()) {
        Ok(l) => {
            assert_eq!(l.pieces()[0].surfaces[0].v_degree(), 25);
            assert_eq!(l.pieces()[0].parameters.len(), 26);
        }
        Err(e) => panic!("FINDING: degree 25 with 26 sections was refused: {e:?}"),
    }
}

#[test]
fn degree_26_with_27_sections_is_refused_by_the_degree_limit() {
    // `q <= n - 1` holds (26 <= 26); only `q <= MAX_DEGREE` refuses.
    assert_eq!(
        loft(&unit_stack(27), with_degree(26), tol()).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 26,
            sections: 27
        }
    );
}

#[test]
fn degree_26_is_refused_with_many_more_sections_too() {
    assert_eq!(
        loft(&unit_stack(40), with_degree(26), tol()).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 26,
            sections: 40
        }
    );
}

// ---- too close: D < linear (<) ---------------------------------------------------

#[test]
fn a_gap_of_next_down_of_linear_is_too_close() {
    let g = next_down(linear());
    assert!(g < linear());
    let e = loft(&lines_at(&[0.0, g]), LoftOptions::default(), tol()).unwrap_err();
    assert_eq!(
        e,
        ConstructError::SectionsTooClose {
            first: 0,
            distance: g
        }
    );
}

#[test]
fn a_gap_of_exactly_linear_is_accepted() {
    // `D < linear` refuses; `D == linear` does not.
    assert!(loft(&lines_at(&[0.0, linear()]), LoftOptions::default(), tol()).is_ok());
}

#[test]
fn a_gap_of_next_up_of_linear_is_accepted() {
    assert!(
        loft(
            &lines_at(&[0.0, next_up(linear())]),
            LoftOptions::default(),
            tol()
        )
        .is_ok()
    );
}

#[test]
fn identical_sections_are_too_close_with_distance_zero() {
    let e = loft(&lines_at(&[2.0, 2.0]), LoftOptions::default(), tol()).unwrap_err();
    assert_eq!(
        e,
        ConstructError::SectionsTooClose {
            first: 0,
            distance: 0.0
        }
    );
}

#[test]
fn the_threshold_is_the_tolerance_given_not_a_constant() {
    // A linear tolerance of 0.25: gaps next_down(0.25) refused, 0.25 and
    // next_up(0.25) accepted.
    let t = Tolerance::new(0.25, tol().angular()).unwrap();
    let e = loft(
        &lines_at(&[0.0, next_down(0.25)]),
        LoftOptions::default(),
        t,
    )
    .unwrap_err();
    assert_eq!(
        e,
        ConstructError::SectionsTooClose {
            first: 0,
            distance: next_down(0.25)
        }
    );
    assert!(loft(&lines_at(&[0.0, 0.25]), LoftOptions::default(), t).is_ok());
    assert!(loft(&lines_at(&[0.0, next_up(0.25)]), LoftOptions::default(), t).is_ok());
    // A gap of 1e-5, the default tolerance, is far under 0.25.
    assert!(matches!(
        loft(&lines_at(&[0.0, 1e-5]), LoftOptions::default(), t),
        Err(ConstructError::SectionsTooClose { .. })
    ));
}

#[test]
fn the_second_pair_too_close_names_first_one() {
    // z = -1, 0, gap: the first pair is 1 apart; the second is the gap.
    let g = next_down(linear());
    let e = loft(&lines_at(&[-1.0, 0.0, g]), LoftOptions::default(), tol()).unwrap_err();
    assert_eq!(
        e,
        ConstructError::SectionsTooClose {
            first: 1,
            distance: g
        }
    );
    // At the threshold the same stack is accepted.
    assert!(
        loft(
            &lines_at(&[-1.0, 0.0, linear()]),
            LoftOptions::default(),
            tol()
        )
        .is_ok()
    );
}

#[test]
fn the_lowest_too_close_pair_is_named_when_several_are() {
    // z = -2, -1, -1, -1: pairs 1 and 2 are both 0 apart; report pair 1.
    let sections = lines_at(&[-2.0, -1.0, -1.0, -1.0]);
    let e = loft(&sections, LoftOptions::default(), tol()).unwrap_err();
    assert_eq!(
        e,
        ConstructError::SectionsTooClose {
            first: 1,
            distance: 0.0
        }
    );
}

#[test]
fn the_last_pair_can_be_the_too_close_one() {
    let g = next_down(linear());
    let e = loft(
        &lines_at(&[-3.0, -2.0, -1.0, 0.0, g]),
        LoftOptions::default(),
        tol(),
    )
    .unwrap_err();
    assert_eq!(
        e,
        ConstructError::SectionsTooClose {
            first: 3,
            distance: g
        }
    );
}

#[test]
fn the_distance_is_the_largest_over_control_points() {
    // A degree-2 curve whose control points move by 0 (twice) and by `gap`
    // (once), for each of the three points in turn: D is the largest, `gap`.
    let base = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]];
    for moving in 0..3 {
        for (gap, ok) in [
            (next_down(linear()), false),
            (linear(), true),
            (next_up(linear()), true),
        ] {
            let mut moved = base;
            moved[moving][2] = gap;
            let sections = vec![
                vec![bezier(&base, &[1.0; 3])],
                vec![bezier(&moved, &[1.0; 3])],
            ];
            let r = loft(&sections, LoftOptions::default(), tol());
            if ok {
                assert!(r.is_ok(), "point {moving} moving {gap:e}");
            } else {
                assert_eq!(
                    r.unwrap_err(),
                    ConstructError::SectionsTooClose {
                        first: 0,
                        distance: gap
                    },
                    "point {moving} moving {gap:e}"
                );
            }
        }
    }
}

#[test]
fn the_distance_is_the_largest_over_segments() {
    // Two segments sharing the joint at (1, 0, 0). Segment 0's middle control
    // point moves by `tiny`, segment 1's by 1.0, and the other way round:
    // the larger decides, so both are accepted. With both moving by `tiny`
    // the pair is too close.
    let tiny = next_down(linear());
    let section = |m0: f64, m1: f64| {
        vec![
            bezier(
                &[[0.0, 0.0, 0.0], [0.5, 1.0, m0], [1.0, 0.0, 0.0]],
                &[1.0; 3],
            ),
            bezier(
                &[[1.0, 0.0, 0.0], [1.5, 1.0, m1], [2.0, 0.0, 0.0]],
                &[1.0; 3],
            ),
        ]
    };
    assert!(
        loft(
            &[section(0.0, 0.0), section(tiny, 1.0)],
            LoftOptions::default(),
            tol()
        )
        .is_ok()
    );
    assert!(
        loft(
            &[section(0.0, 0.0), section(1.0, tiny)],
            LoftOptions::default(),
            tol()
        )
        .is_ok()
    );
    let e = loft(
        &[section(0.0, 0.0), section(tiny, tiny)],
        LoftOptions::default(),
        tol(),
    )
    .unwrap_err();
    assert_eq!(
        e,
        ConstructError::SectionsTooClose {
            first: 0,
            distance: tiny
        }
    );
}

#[test]
fn weights_do_not_enter_the_section_distance() {
    // Same points, wildly different weights: still distance 0.
    let pts = [[0.0, 0.0, 0.0], [1.0, 1.0, 0.0], [2.0, 0.0, 0.0]];
    let sections = vec![
        vec![bezier(&pts, &[1.0, 1.0, 1.0])],
        vec![bezier(&pts, &[1.0, 0.125, 1.0])],
    ];
    assert_eq!(
        loft(&sections, LoftOptions::default(), tol()).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 0,
            distance: 0.0
        }
    );
    // Points a gap apart, weights different: the gap decides, at both sides
    // of the threshold.
    for (gap, ok) in [(next_down(linear()), false), (linear(), true)] {
        let mut moved = pts;
        for p in &mut moved {
            p[2] = gap;
        }
        let sections = vec![
            vec![bezier(&pts, &[1.0, 1.0, 1.0])],
            vec![bezier(&moved, &[1.0, 0.125, 1.0])],
        ];
        let r = loft(&sections, LoftOptions::default(), tol());
        if ok {
            assert!(r.is_ok(), "gap {gap:e}");
        } else {
            assert_eq!(
                r.unwrap_err(),
                ConstructError::SectionsTooClose {
                    first: 0,
                    distance: gap
                }
            );
        }
    }
}

#[test]
fn the_distance_is_three_dimensional() {
    // A shift along x and y and z together: the reported distance is
    // `dx.hypot(dy).hypot(dz)` of the shift, under the linear tolerance.
    let (dx, dy, dz) = (4e-6, 4e-6, 4e-6);
    let sections = vec![
        vec![bezier(&[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]], &[1.0; 2])],
        vec![bezier(&[[dx, dy, dz], [1.0 + dx, dy, dz]], &[1.0; 2])],
    ];
    match loft(&sections, LoftOptions::default(), tol()).unwrap_err() {
        ConstructError::SectionsTooClose { first: 0, distance } => {
            // The second point's x is 1.0 + dx, rounded: the difference from 1.0
            // is not exactly dx, so allow the rounding of that sum.
            let expected = dx.hypot(dy).hypot(dz);
            assert!((distance - expected).abs() <= 4.0 * f64::EPSILON);
            assert!(distance > dx, "a single axis would be {dx:e}");
        }
        other => panic!("{other:?}"),
    }
}

// ---- segment counts ---------------------------------------------------------------

#[test]
fn empty_section_zero_has_no_segments() {
    let sections = vec![vec![], chain(1, 1.0)];
    assert_eq!(
        loft(&sections, LoftOptions::default(), tol()).unwrap_err(),
        ConstructError::NoSegments
    );
}

#[test]
fn all_sections_empty_is_no_segments_not_a_mismatch() {
    let sections: Vec<Vec<NurbsCurve>> = vec![vec![], vec![], vec![]];
    assert_eq!(
        loft(&sections, LoftOptions::default(), tol()).unwrap_err(),
        ConstructError::NoSegments
    );
}

#[test]
fn an_empty_later_section_is_a_mismatch_with_found_zero() {
    let sections = vec![chain(1, 0.0), vec![]];
    assert_eq!(
        loft(&sections, LoftOptions::default(), tol()).unwrap_err(),
        ConstructError::SegmentCountMismatch {
            section: 1,
            expected: 1,
            found: 0
        }
    );
}

#[test]
fn one_more_segment_than_section_zero_names_the_section() {
    // m + 1.
    for m in 1..=3 {
        let sections = vec![chain(m, 0.0), chain(m, 1.0), chain(m + 1, 2.0)];
        assert_eq!(
            loft(&sections, LoftOptions::default(), tol()).unwrap_err(),
            ConstructError::SegmentCountMismatch {
                section: 2,
                expected: m,
                found: m + 1
            },
            "m = {m}"
        );
    }
}

#[test]
fn one_fewer_segment_than_section_zero_names_the_section() {
    // m - 1.
    for m in 2..=4 {
        let sections = vec![chain(m, 0.0), chain(m - 1, 1.0)];
        assert_eq!(
            loft(&sections, LoftOptions::default(), tol()).unwrap_err(),
            ConstructError::SegmentCountMismatch {
                section: 1,
                expected: m,
                found: m - 1
            },
            "m = {m}"
        );
    }
}

#[test]
fn the_first_section_with_a_wrong_count_is_named() {
    let sections = vec![chain(2, 0.0), chain(2, 1.0), chain(3, 2.0), chain(1, 3.0)];
    assert_eq!(
        loft(&sections, LoftOptions::default(), tol()).unwrap_err(),
        ConstructError::SegmentCountMismatch {
            section: 2,
            expected: 2,
            found: 3
        }
    );
}

#[test]
fn equal_counts_give_one_surface_per_segment() {
    for m in 1..=4 {
        let sections = vec![chain(m, 0.0), chain(m, 1.0), chain(m, 2.0)];
        let l = loft(&sections, LoftOptions::default(), tol()).unwrap();
        assert_eq!(l.pieces()[0].surfaces.len(), m, "m = {m}");
        assert_eq!(l.pieces()[0].sections.len(), 3);
        assert!(l.pieces()[0].sections.iter().all(|s| s.len() == m));
    }
}

// ---- result weights: > 0.0 and finite -----------------------------------------------

/// Three sections one apart along z, each a degree-2 Bezier curve whose middle
/// weight is `1`, `e`, `1` in turn. With UNIFORM parameters `t = 0, 0.5, 1`
/// and degree 2 the surface is quadratic Bezier in `v`, and the middle row of
/// the middle column has weight `2 e - 1` (Bezier: `P1 = 2 R(1/2) - (R0 + R2) / 2`
/// on the weighted coordinates).
fn weighted_stack(e: f64) -> Vec<Vec<NurbsCurve>> {
    let pts = |z: f64| [[0.0, 0.0, z], [1.0, 1.0, z], [2.0, 0.0, z]];
    vec![
        vec![bezier(&pts(0.0), &[1.0, 1.0, 1.0])],
        vec![bezier(&pts(1.0), &[1.0, e, 1.0])],
        vec![bezier(&pts(2.0), &[1.0, 1.0, 1.0])],
    ]
}

#[test]
fn a_control_weight_just_above_zero_is_accepted() {
    // e = 0.5 + 2^-30, weight 2e - 1 = 2^-29 > 0.0.
    let e = 0.5 + 2.0f64.powi(-30);
    let l = loft(&weighted_stack(e), uniform(2), tol()).unwrap();
    assert_eq!(l.pieces()[0].parameters, vec![0.0, 0.5, 1.0]);
    let s = &l.pieces()[0].surfaces[0];
    assert_eq!(s.weights().len(), 9);
    // Net index i * n_v + j: column 1, row 1.
    let w = s.weights()[3 + 1];
    assert!((w - 2.0f64.powi(-29)).abs() <= 1e-12, "weight {w:e}");
    // The other columns' weights stay 1 and the end rows are copied.
    for i in [0usize, 2] {
        for j in 0..3 {
            assert!((s.weights()[i * 3 + j] - 1.0).abs() <= 1e-12);
        }
    }
    assert_eq!(s.weights()[3].to_bits(), 1.0f64.to_bits());
    assert_eq!(s.weights()[5].to_bits(), 1.0f64.to_bits());
}

#[test]
fn a_control_weight_just_below_zero_is_refused_with_its_index() {
    // e = 0.5 - 2^-30, weight 2e - 1 = -2^-29: `weight > 0.0` fails.
    let e = 0.5 - 2.0f64.powi(-30);
    match loft(&weighted_stack(e), uniform(2), tol()).unwrap_err() {
        ConstructError::NonPositiveWeight {
            segment,
            index,
            weight,
        } => {
            assert_eq!(segment, 0);
            assert_eq!(index, 3 + 1, "index = i * n_v + j (i = 1, j = 1, n_v = 3)");
            assert!(
                (weight + 2.0f64.powi(-29)).abs() <= 1e-12,
                "weight {weight:e}"
            );
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn a_section_weight_of_one_half_gives_a_zero_or_tiny_weight_that_is_refused_or_kept() {
    // e = 0.5 exactly: the control weight is 2e - 1 = 0 up to rounding of the
    // solve. Whichever side the rounding falls, the result is either a
    // refusal naming index 4, or a weight within rounding of zero.
    match loft(&weighted_stack(0.5), uniform(2), tol()) {
        Err(ConstructError::NonPositiveWeight {
            segment: 0,
            index: 4,
            ..
        }) => {}
        Ok(l) => assert!(l.pieces()[0].surfaces[0].weights()[4].abs() <= 1e-12),
        Err(other) => panic!("{other:?}"),
    }
}

#[test]
fn the_refused_weight_is_named_in_the_second_segment() {
    // Segment 0 is plain; segment 1 holds the near-zero weight.
    let seg1 = |z: f64, e: f64| {
        bezier(
            &[[2.0, 0.0, z], [3.0, 1.0, z], [4.0, 0.0, z]],
            &[1.0, e, 1.0],
        )
    };
    let seg0 = |z: f64| bezier(&[[0.0, 0.0, z], [1.0, 1.0, z], [2.0, 0.0, z]], &[1.0; 3]);
    let make = |e: f64| {
        vec![
            vec![seg0(0.0), seg1(0.0, 1.0)],
            vec![seg0(1.0), seg1(1.0, e)],
            vec![seg0(2.0), seg1(2.0, 1.0)],
        ]
    };
    let good = 0.5 + 2.0f64.powi(-30);
    let bad = 0.5 - 2.0f64.powi(-30);
    let l = loft(&make(good), uniform(2), tol()).unwrap();
    assert_eq!(l.pieces()[0].surfaces.len(), 2);
    match loft(&make(bad), uniform(2), tol()).unwrap_err() {
        ConstructError::NonPositiveWeight { segment, index, .. } => {
            assert_eq!(segment, 1);
            assert_eq!(index, 4);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_first_bad_weight_in_net_order_is_the_one_reported() {
    // A degree-3 Bezier whose two middle control weights are both near-zero
    // in the middle section; with UNIFORM and degree 2 over three sections
    // columns 1 and 2 both come out negative. Net order is i * n_v + j, so
    // column 1 (index 4) is reported before column 2 (index 7).
    let bad = 0.5 - 2.0f64.powi(-30);
    let pts = |z: f64| [[0.0, 0.0, z], [1.0, 1.0, z], [2.0, 1.0, z], [3.0, 0.0, z]];
    let sections = vec![
        vec![bezier(&pts(0.0), &[1.0; 4])],
        vec![bezier(&pts(1.0), &[1.0, bad, bad, 1.0])],
        vec![bezier(&pts(2.0), &[1.0; 4])],
    ];
    match loft(&sections, uniform(2), tol()).unwrap_err() {
        ConstructError::NonPositiveWeight { index, .. } => assert_eq!(index, 4),
        other => panic!("{other:?}"),
    }
}
