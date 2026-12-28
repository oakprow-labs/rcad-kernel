//! Part b of P4-13: what `loft` refuses and in which order.
//!
//! The order is the spec's: `TooFewSections`; `NoSegments`;
//! `SegmentCountMismatch`; `InvalidDegree`; `make_compatible`'s errors (segment
//! order, then its own); [part c: `SectionNotJoined`, `MixedClosure` from the
//! seams: tests in loft_joints.rs]; `SectionsTooClose`; `Fit` from the
//! parameters; `Fit` from the knots; then per segment `Fit` from the
//! interpolation, `NonPositiveWeight`, `Nurbs`.
//!
//! One test per adjacent pair that part b can tell apart. Not exercised here:
//! `Fit` from the knots, and `Fit` from the interpolation. Both need
//! parameters within rounding of an end or a singular system, which no valid
//! section stack gives (the spec says so for the knots); the wrapping is
//! covered by the parameter errors and by `From<FitError>`.
//!
//! Written before the implementation. Helpers are local to this file.

use fit::{FitError, Parameterization};
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsError};
use rcad_construct::{ConstructError, LoftOptions, loft};

// ---- helpers ---------------------------------------------------------------

fn tol() -> Tolerance {
    Tolerance::default()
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

fn line(x0: f64, z: f64) -> NurbsCurve {
    bezier(&[[x0, 0.0, z], [x0 + 1.0, 0.0, z]], &[1.0, 1.0])
}

/// A closed quadratic loop starting and ending at `(x0, 0, z)`.
fn loop_at(x0: f64, z: f64) -> NurbsCurve {
    bezier(
        &[[x0, 0.0, z], [x0 + 1.0, 1.0, z], [x0, 0.0, z]],
        &[1.0, 1.0, 1.0],
    )
}

/// `m` unit lines joined bit for bit, at height `z`.
fn chain(m: usize, z: f64) -> Vec<NurbsCurve> {
    (0..m).map(|s| line(s as f64, z)).collect()
}

fn lines_at(zs: &[f64]) -> Vec<Vec<NurbsCurve>> {
    zs.iter().map(|&z| vec![line(0.0, z)]).collect()
}

fn defaults() -> LoftOptions {
    LoftOptions::default()
}

fn with(degree: usize, parameterization: Parameterization) -> LoftOptions {
    LoftOptions::default()
        .with_degree(degree)
        .with_parameterization(parameterization)
}

fn e_plus() -> f64 {
    0.5 + 2.0f64.powi(-30)
}

fn e_minus() -> f64 {
    0.5 - 2.0f64.powi(-30)
}

// ---- TooFewSections before NoSegments ----------------------------------------

#[test]
fn too_few_sections_comes_before_no_segments() {
    // One section, and it has no segments: the count of sections is first.
    assert_eq!(
        loft(&[vec![]], defaults(), tol()).unwrap_err(),
        ConstructError::TooFewSections { count: 1 }
    );
    assert_eq!(
        loft(&[], defaults(), tol()).unwrap_err(),
        ConstructError::TooFewSections { count: 0 }
    );
}

// ---- NoSegments before SegmentCountMismatch -----------------------------------

#[test]
fn no_segments_comes_before_a_count_mismatch() {
    // Section 0 is empty; section 2 would also be a mismatch against it.
    let sections = vec![vec![], chain(1, 1.0), chain(2, 2.0)];
    assert_eq!(
        loft(&sections, defaults(), tol()).unwrap_err(),
        ConstructError::NoSegments
    );
}

// ---- SegmentCountMismatch before InvalidDegree ---------------------------------

#[test]
fn a_count_mismatch_comes_before_an_invalid_degree() {
    let sections = vec![chain(1, 0.0), chain(2, 1.0), chain(1, 2.0)];
    assert_eq!(
        loft(&sections, with(0, Parameterization::default()), tol()).unwrap_err(),
        ConstructError::SegmentCountMismatch {
            section: 1,
            expected: 1,
            found: 2
        }
    );
}

// ---- InvalidDegree before make_compatible ---------------------------------------

#[test]
fn an_invalid_degree_comes_before_make_compatible_errors() {
    // Section 1's end weights differ (make_compatible would refuse it), and
    // the degree is 3 with 3 sections (one over): the degree is first.
    let bad = bezier(&[[0.0, 0.0, 1.0], [1.0, 0.0, 1.0]], &[1.0, 2.0]);
    let sections = vec![chain(1, 0.0), vec![bad], chain(1, 2.0)];
    assert_eq!(
        loft(&sections, with(3, Parameterization::default()), tol()).unwrap_err(),
        ConstructError::InvalidDegree {
            degree: 3,
            sections: 3
        }
    );
}

// ---- make_compatible's errors: passed through, with section indices -------------

#[test]
fn unequal_end_weights_name_the_section() {
    let bad = bezier(&[[0.0, 0.0, 2.0], [1.0, 0.0, 2.0]], &[1.0, 2.0]);
    let sections = vec![chain(1, 0.0), chain(1, 1.0), vec![bad]];
    assert_eq!(
        loft(&sections, defaults(), tol()).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 2,
            first: 1.0,
            last: 2.0
        }
    );
}

#[test]
fn unequal_end_weights_in_a_later_segment_still_name_only_the_section() {
    // Segment 1 of section 1 has the bad weights; the error carries the
    // section's index (1), not the segment's.
    let bad = bezier(&[[1.0, 0.0, 1.0], [2.0, 0.0, 1.0]], &[3.0, 1.0]);
    let sections = vec![chain(2, 0.0), vec![line(0.0, 1.0), bad], chain(2, 2.0)];
    assert_eq!(
        loft(&sections, defaults(), tol()).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 1,
            first: 3.0,
            last: 1.0
        }
    );
}

#[test]
fn mixed_closure_of_single_segment_sections_names_the_sections() {
    // [closed, open, open]: the lowest open is 1, the lowest closed 0.
    let sections = vec![vec![loop_at(0.0, 0.0)], chain(1, 1.0), chain(1, 2.0)];
    assert_eq!(
        loft(&sections, defaults(), tol()).unwrap_err(),
        ConstructError::MixedClosure { open: 1, closed: 0 }
    );
    // [open, closed, open]: now the open one comes first.
    let sections = vec![chain(1, 0.0), vec![loop_at(0.0, 1.0)], chain(1, 2.0)];
    assert_eq!(
        loft(&sections, defaults(), tol()).unwrap_err(),
        ConstructError::MixedClosure { open: 0, closed: 1 }
    );
}

#[test]
fn all_closed_single_segment_sections_are_not_mixed() {
    let sections = vec![
        vec![loop_at(0.0, 0.0)],
        vec![loop_at(0.0, 1.0)],
        vec![loop_at(0.0, 2.0)],
    ];
    assert!(loft(&sections, defaults(), tol()).is_ok());
}

#[test]
fn a_closed_segment_beside_an_open_one_in_a_multi_segment_section() {
    // Segment 1 of section 0 is closed, of section 1 open. It is make_compatible
    // on segment 1's curves that refuses, with the sections' indices.
    let seg0 = |z: f64| line(0.0, z);
    let closed = loop_at(1.0, 0.0);
    let open = line(1.0, 1.0);
    let sections = vec![vec![seg0(0.0), closed], vec![seg0(1.0), open]];
    assert_eq!(
        loft(&sections, defaults(), tol()).unwrap_err(),
        ConstructError::MixedClosure { open: 1, closed: 0 }
    );
}

#[test]
fn make_compatible_runs_by_segment_in_order() {
    // Segment 0 is mixed; segment 1 has unequal end weights. Segment 0's
    // error is reported.
    let bad = bezier(&[[1.0, 0.0, 2.0], [2.0, 0.0, 2.0]], &[1.0, 2.0]);
    let sections = vec![
        vec![loop_at(0.0, 0.0), line(0.0, 0.0)],
        vec![line(0.0, 1.0), line(1.0, 1.0)],
        vec![line(0.0, 2.0), bad],
    ];
    assert_eq!(
        loft(&sections, defaults(), tol()).unwrap_err(),
        ConstructError::MixedClosure { open: 1, closed: 0 }
    );
    // Swap the roles: segment 0 has the unequal weights, segment 1 the mix.
    let bad0 = bezier(&[[0.0, 0.0, 2.0], [1.0, 0.0, 2.0]], &[1.0, 2.0]);
    let sections = vec![
        vec![line(0.0, 0.0), loop_at(1.0, 0.0)],
        vec![line(0.0, 1.0), line(1.0, 1.0)],
        vec![bad0, line(1.0, 2.0)],
    ];
    assert_eq!(
        loft(&sections, defaults(), tol()).unwrap_err(),
        ConstructError::UnequalEndWeights {
            index: 2,
            first: 1.0,
            last: 2.0
        }
    );
}

// ---- SectionsTooClose before Fit from the parameters ------------------------------

#[test]
fn too_close_sections_come_before_a_parameter_error() {
    // z = -1e17, 0, 1e-9: with chord length the parameters would be
    // [0, 1, 1] (CoincidentParameters), but the second pair is 1e-9 apart,
    // under the linear tolerance: the pair check is first.
    let sections = lines_at(&[-1e17, 0.0, 1e-9]);
    assert_eq!(
        loft(&sections, with(2, Parameterization::CHORD_LENGTH), tol()).unwrap_err(),
        ConstructError::SectionsTooClose {
            first: 1,
            distance: 1e-9
        }
    );
}

// ---- Fit from the parameters: wrapped -----------------------------------------------

#[test]
fn an_infinite_section_distance_is_a_wrapped_overflow() {
    // Sections at x = -1e308 and x = 1e308: the difference 2e308 is infinite.
    let at = |x: f64| vec![bezier(&[[x, 0.0, 0.0], [x, 1.0, 0.0]], &[1.0, 1.0])];
    let sections = vec![at(-1e308), at(1e308)];
    assert_eq!(
        loft(&sections, defaults(), tol()).unwrap_err(),
        ConstructError::Fit(FitError::Overflow)
    );
}

#[test]
fn a_total_distance_that_overflows_is_a_wrapped_overflow() {
    // x = -1e308, 0, 1e308: each distance is 1e308, the chord length total
    // 2e308 is infinite. (Centripetal would not overflow.)
    let at = |x: f64| vec![bezier(&[[x, 0.0, 0.0], [x, 1.0, 0.0]], &[1.0, 1.0])];
    let sections = vec![at(-1e308), at(0.0), at(1e308)];
    assert_eq!(
        loft(&sections, with(2, Parameterization::CHORD_LENGTH), tol()).unwrap_err(),
        ConstructError::Fit(FitError::Overflow)
    );
}

#[test]
fn a_step_lost_beside_the_total_is_wrapped_coincident_parameters() {
    // z = -1e17, 0, 1: D = [1e17, 1]; 1e17 + 1 = 1e17, so with chord length
    // the parameters come out [0, 1, 1].
    let sections = lines_at(&[-1e17, 0.0, 1.0]);
    assert_eq!(
        loft(&sections, with(2, Parameterization::CHORD_LENGTH), tol()).unwrap_err(),
        ConstructError::Fit(FitError::CoincidentParameters { index: 2 })
    );
}

// ---- per segment: NonPositiveWeight before Nurbs ---------------------------------------

/// Three sections (z = 0, 1, 2) of one segment each, a cubic Bezier whose
/// control columns 1 and 2 have weights `(1, w1, 1)` and `(1, w2, 1)` over the
/// sections, and whose column 1 has x = `1e300, -1e300, 1e300`. With UNIFORM
/// parameters and degree 2 the control weight of column `c` is `2 w - 1`
/// (see loft_boundaries.rs), and column 1's control point is
/// `-(2 w1 + 1) 1e300 / (2 w1 - 1)`, about `-2^30 e300`: not finite for
/// `w1 = e_plus`.
fn overflow_stack(w1: f64, w2: f64) -> Vec<Vec<NurbsCurve>> {
    let x = [1e300, -1e300, 1e300];
    let section = |k: usize| {
        let z = k as f64;
        let (a, b) = match k {
            1 => (w1, w2),
            _ => (1.0, 1.0),
        };
        vec![bezier(
            &[[0.0, 0.0, z], [x[k], 0.0, z], [2.0, 0.0, z], [3.0, 0.0, z]],
            &[1.0, a, b, 1.0],
        )]
    };
    vec![section(0), section(1), section(2)]
}

#[test]
fn a_tiny_weight_over_a_huge_coordinate_is_a_non_finite_point() {
    // Weight 2^-29 > 0 passes the weight check; the division overflows.
    // Net index i * n_v + j = 1 * 3 + 1.
    let e = loft(
        &overflow_stack(e_plus(), 1.0),
        with(2, Parameterization::UNIFORM),
        tol(),
    )
    .unwrap_err();
    assert_eq!(
        e,
        ConstructError::Nurbs(NurbsError::NonFinitePoint { index: 4 })
    );
}

#[test]
fn a_non_positive_weight_comes_before_a_non_finite_point_of_the_same_segment() {
    // Column 1 would overflow (index 4); column 2's weight is negative
    // (index 7). The weight check covers the whole net before the surface is
    // built, so the weight is what is reported, though its index is higher.
    match loft(
        &overflow_stack(e_plus(), e_minus()),
        with(2, Parameterization::UNIFORM),
        tol(),
    )
    .unwrap_err()
    {
        ConstructError::NonPositiveWeight {
            segment,
            index,
            weight,
        } => {
            assert_eq!(segment, 0);
            assert_eq!(index, 2 * 3 + 1);
            assert!(weight < 0.0 && (weight + 2.0f64.powi(-29)).abs() <= 1e-12);
        }
        other => panic!("{other:?}"),
    }
}

/// Segment `x0 .. x0 + 2`, one per section (z = `k`): a quadratic Bezier
/// whose middle weight over the sections is `(1, w, 1)` and whose middle
/// control point's x is `big` in section 0, `-big` in section 1 and `big` in
/// section 2 when `huge`, else `x0 + 1`.
fn segment(x0: f64, k: usize, w: f64, huge: Option<f64>) -> NurbsCurve {
    let z = k as f64;
    let mid_x = match huge {
        Some(big) if k == 1 => -big,
        Some(big) => big,
        None => x0 + 1.0,
    };
    let weight = if k == 1 { w } else { 1.0 };
    bezier(
        &[[x0, 0.0, z], [mid_x, 0.0, z], [x0 + 2.0, 0.0, z]],
        &[1.0, weight, 1.0],
    )
}

#[test]
fn segments_are_finished_in_order_a_non_finite_point_in_segment_zero_comes_first() {
    // Segment 0 overflows (Nurbs); segment 1 has a negative weight. Segment 0
    // is built, and refused, first.
    let sections: Vec<Vec<NurbsCurve>> = (0..3)
        .map(|k| {
            vec![
                segment(0.0, k, e_plus(), Some(1e300)),
                segment(2.0, k, e_minus(), None),
            ]
        })
        .collect();
    assert_eq!(
        loft(&sections, with(2, Parameterization::UNIFORM), tol()).unwrap_err(),
        ConstructError::Nurbs(NurbsError::NonFinitePoint { index: 4 })
    );
}

#[test]
fn a_negative_weight_in_segment_zero_comes_before_an_overflow_in_segment_one() {
    let sections: Vec<Vec<NurbsCurve>> = (0..3)
        .map(|k| {
            vec![
                segment(0.0, k, e_minus(), None),
                segment(2.0, k, e_plus(), Some(1e300)),
            ]
        })
        .collect();
    match loft(&sections, with(2, Parameterization::UNIFORM), tol()).unwrap_err() {
        ConstructError::NonPositiveWeight { segment, index, .. } => {
            assert_eq!(segment, 0);
            assert_eq!(index, 4);
        }
        other => panic!("{other:?}"),
    }
}

// ---- From<FitError> and Display ----------------------------------------------------------

#[test]
fn a_fit_error_converts_into_the_wrapping_variant() {
    for e in [
        FitError::Overflow,
        FitError::CoincidentParameters { index: 4 },
        FitError::TooFewPoints { count: 1 },
        FitError::InvalidExponent { exponent: 2.0 },
    ] {
        assert_eq!(ConstructError::from(e), ConstructError::Fit(e));
    }
}

#[test]
fn question_mark_converts_a_fit_error() {
    fn go(e: FitError) -> Result<(), ConstructError> {
        Err(e)?;
        Ok(())
    }
    assert_eq!(
        go(FitError::Overflow),
        Err(ConstructError::Fit(FitError::Overflow))
    );
}

#[test]
fn display_of_each_new_variant_names_its_fields() {
    // The wording is the implementer's; the numbers must appear. Values are
    // distinct per field so a swapped field would be caught.
    let cases: Vec<(ConstructError, Vec<&str>)> = vec![
        (ConstructError::TooFewSections { count: 17 }, vec!["17"]),
        (
            ConstructError::SegmentCountMismatch {
                section: 31,
                expected: 4,
                found: 59,
            },
            vec!["31", "4", "59"],
        ),
        (
            ConstructError::InvalidDegree {
                degree: 26,
                sections: 27,
            },
            vec!["26", "27"],
        ),
        (
            ConstructError::SectionsTooClose {
                first: 7,
                distance: 0.25,
            },
            vec!["7", "0.25"],
        ),
        (
            ConstructError::NonPositiveWeight {
                segment: 2,
                index: 913,
                weight: -0.5,
            },
            vec!["2", "913", "-0.5"],
        ),
        (
            ConstructError::SectionNotJoined {
                section: 8,
                joint: 5,
                gap: 0.125,
            },
            vec!["8", "5", "0.125"],
        ),
    ];
    for (error, needles) in cases {
        let text = error.to_string();
        assert!(!text.is_empty());
        for needle in needles {
            assert!(text.contains(needle), "{error:?} shows as {text:?}");
        }
    }
}

#[test]
fn display_of_no_segments_is_not_empty() {
    assert!(!ConstructError::NoSegments.to_string().is_empty());
}

#[test]
fn display_of_a_wrapped_fit_error_is_the_fit_errors_own() {
    for e in [
        FitError::Overflow,
        FitError::CoincidentParameters { index: 2 },
        FitError::InvalidDistance { index: 3 },
    ] {
        assert_eq!(ConstructError::Fit(e).to_string(), e.to_string());
    }
}

#[test]
fn the_new_variants_have_distinct_messages() {
    let all = [
        ConstructError::TooFewSections { count: 1 },
        ConstructError::NoSegments,
        ConstructError::SegmentCountMismatch {
            section: 1,
            expected: 2,
            found: 3,
        },
        ConstructError::InvalidDegree {
            degree: 1,
            sections: 2,
        },
        ConstructError::SectionsTooClose {
            first: 1,
            distance: 0.5,
        },
        ConstructError::NonPositiveWeight {
            segment: 1,
            index: 2,
            weight: 0.0,
        },
        ConstructError::SectionNotJoined {
            section: 1,
            joint: 2,
            gap: 0.5,
        },
    ];
    let texts: Vec<String> = all.iter().map(|e| e.to_string()).collect();
    for (i, a) in texts.iter().enumerate() {
        for b in &texts[i + 1..] {
            assert_ne!(a, b);
        }
    }
}
