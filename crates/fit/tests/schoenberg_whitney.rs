//! Behavioural tests for `check_schoenberg_whitney`: hand-worked passes and
//! failures, the boundary where a parameter sits exactly on a knot, and
//! agreement with the solver's rank check over every subset of a grid.
//!
//! Basis function `j` is non-zero strictly inside `(knots[j], knots[j+p+1])`
//! (`<` at both ends), except that the first is non-zero at the domain's
//! start and the last at its end.

use nurbs::KnotVector;
use rcad_fit::{BandedLeastSquares, FitError, check_schoenberg_whitney};

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

fn fails_at(k: &KnotVector, t: &[f64]) -> Option<usize> {
    match check_schoenberg_whitney(k, t) {
        Ok(()) => None,
        Err(FitError::SchoenbergWhitney { basis }) => Some(basis),
        Err(other) => panic!("unexpected {other:?}"),
    }
}

#[test]
fn linear_hand_worked() {
    // Supports: N0 [0, 1), N1 (0, 2), N2 (1, 2].
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    assert_eq!(fails_at(&k, &[0.0, 1.0, 2.0]), None);
    assert_eq!(fails_at(&k, &[0.0, 0.5, 0.7]), Some(2));
    // Interpolation at the ends alone leaves N1 with nothing.
    assert_eq!(fails_at(&k, &[0.0, 2.0]), Some(1));
}

#[test]
fn the_domain_ends_count_only_for_the_end_functions() {
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    // Two parameters at the start: N1 is zero there.
    assert_eq!(fails_at(&k, &[0.0, 0.0, 1.5]), Some(2));
    assert_eq!(fails_at(&k, &[0.0, 0.0, 0.5, 2.0]), None);
}

#[test]
fn a_parameter_exactly_on_an_interior_knot_is_outside_the_next_support() {
    // Degree 2. Supports: N0 [0, 1), N1 (0, 2), N2 (0, 2), N3 (1, 2].
    let k = knots(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]);
    // At the knot: N3 is zero at 1, so it has no parameter.
    assert_eq!(fails_at(&k, &[0.0, 0.5, 0.6, 1.0]), Some(3));
    // Just over the knot: N3 is non-zero.
    assert_eq!(fails_at(&k, &[0.0, 0.5, 0.6, 1.0f64.next_up()]), None);
    // Just under: still zero.
    assert_eq!(fails_at(&k, &[0.0, 0.5, 0.6, 1.0f64.next_down()]), Some(3));
}

#[test]
fn a_parameter_exactly_on_a_support_end_is_outside_it() {
    // Supports as above. N0 needs a parameter below 1; exactly 1 is too
    // late, and every later function then finds one too.
    let k = knots(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0]);
    assert_eq!(fails_at(&k, &[1.0, 1.2, 1.4, 1.6]), Some(0));
    assert_eq!(fails_at(&k, &[1.0f64.next_down(), 1.2, 1.4, 1.6]), None);
}

#[test]
fn data_in_every_span_is_not_sufficient() {
    // A double interior knot at 1. Supports: N0 [0, 1), N1 (0, 1),
    // N2 (0, 2), N3 (1, 2), N4 (1, 2]. Each span holds data and there are
    // as many parameters as functions, but N0 and N1 share one parameter.
    let k = knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]);
    assert_eq!(fails_at(&k, &[0.5, 1.2, 1.4, 1.6, 1.8]), Some(1));
    assert_eq!(fails_at(&k, &[0.4, 0.5, 1.4, 1.6, 1.8]), None);
}

#[test]
fn data_in_every_span_is_not_necessary() {
    // Degree 2 on [0, 3] with knots at 1 and 2: the span [1, 2) is empty,
    // yet each function has its own parameter.
    let k = knots(2, &[0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0]);
    assert_eq!(fails_at(&k, &[0.2, 0.4, 0.6, 2.5, 2.7]), None);
}

#[test]
fn too_few_parameters_fail_at_the_first_function_without_one() {
    let k = knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0, 3.0]);
    // Six functions, four parameters spread well: N0 to N3 match, N4 has
    // none left.
    assert_eq!(fails_at(&k, &[0.0, 0.5, 1.5, 2.5]), Some(4));
    // 3 is the end of N3's support, open there: N3 fails first.
    assert_eq!(fails_at(&k, &[0.0, 1.0, 2.0, 3.0]), Some(3));
    assert_eq!(fails_at(&k, &[]), Some(0));
}

#[test]
fn equal_parameters_count_once() {
    // Equal parameters give equal rows, which add rank once: the matched
    // parameters must increase strictly.
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    assert_eq!(fails_at(&k, &[0.5, 0.5, 0.5]), Some(1));
    assert_eq!(fails_at(&k, &[0.5, 0.5, 0.6, 1.5]), None);
}

#[test]
fn parameters_must_be_sorted_and_in_the_domain() {
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    assert!(matches!(
        check_schoenberg_whitney(&k, &[0.0, 1.5, 1.0]),
        Err(FitError::ParametersNotSorted { index: 2 })
    ));
    for (bad, index) in [(2.0f64.next_up(), 2), (f64::NAN, 2)] {
        assert!(matches!(
            check_schoenberg_whitney(&k, &[0.0, 1.0, bad]),
            Err(FitError::ParameterOutOfDomain { index: i, .. }) if i == index
        ));
    }
    assert!(matches!(
        check_schoenberg_whitney(&k, &[(-0.0f64).next_down(), 1.0, 2.0]),
        Err(FitError::ParameterOutOfDomain { index: 0, .. })
    ));
}

// ---- agreement with the rank test ----

/// Builds the least-squares matrix of the basis functions at `t` and reports
/// whether the solver finds it rank deficient.
fn rank_deficient(k: &KnotVector, t: &[f64]) -> bool {
    let n = k.control_point_count();
    let mut ls = BandedLeastSquares::<1>::new(n, k.degree() + 1).unwrap();
    for &u in t {
        let b = k.basis_functions(u).unwrap();
        ls.add_row(b.first(), &b.values, [0.0]).unwrap();
    }
    matches!(ls.solve(), Err(FitError::RankDeficient { .. }))
}

#[test]
fn the_greedy_check_agrees_with_the_rank_check_on_every_subset_of_a_grid() {
    // Every subset of a grid of 13 parameters (8192 subsets), on every knot
    // and between them, against three knot vectors, among them a double
    // knot.
    let grid: Vec<f64> = (0..13).map(|i| i as f64 * 0.25).collect();
    let cases = [
        knots(1, &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0]),
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 3.0, 3.0, 3.0]),
        knots(3, &[0.0, 0.0, 0.0, 0.0, 1.0, 1.25, 3.0, 3.0, 3.0, 3.0]),
    ];
    let mut passes = 0;
    let mut failures = 0;
    for k in &cases {
        for mask in 0u32..(1 << grid.len()) {
            let t: Vec<f64> = (0..grid.len())
                .filter(|i| mask & (1 << i) != 0)
                .map(|i| grid[i])
                .collect();
            let greedy = check_schoenberg_whitney(k, &t).is_err();
            assert_eq!(
                greedy,
                rank_deficient(k, &t),
                "degree {}, parameters {t:?}",
                k.degree()
            );
            if greedy {
                failures += 1;
            } else {
                passes += 1;
            }
        }
    }
    // Both outcomes are exercised.
    assert!(passes > 100 && failures > 100, "{passes} {failures}");
}
