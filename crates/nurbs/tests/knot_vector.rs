//! Behavioural tests for `KnotVector`: validation at every threshold, span
//! lookup at, just below and just above every knot, and multiplicity.

use rcad_nurbs::{KnotVector, MAX_DEGREE, MAX_KNOT, NurbsError};

/// Clamped uniform knots of the given degree with `interior` distinct
/// interior knots, on [0, interior + 1].
fn uniform(degree: usize, interior: usize) -> Vec<f64> {
    let mut knots = vec![0.0; degree + 1];
    knots.extend((1..=interior).map(|i| i as f64));
    knots.extend(vec![(interior + 1) as f64; degree + 1]);
    knots
}

/// Degree 2, with interior knots 1 (once), 2 (twice) and 3 (once).
fn sample() -> KnotVector {
    KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 3.0, 4.0, 4.0, 4.0]).unwrap()
}

// ---- degree: 1 is the lowest, MAX_DEGREE the highest ----

#[test]
fn degree_bounds_are_one_and_twenty_five() {
    assert_eq!(MAX_DEGREE, 25);
    assert!(matches!(
        KnotVector::new(0, vec![0.0, 1.0]),
        Err(NurbsError::InvalidDegree { degree: 0 })
    ));
    assert!(KnotVector::new(1, uniform(1, 0)).is_ok());
    assert!(KnotVector::new(MAX_DEGREE, uniform(MAX_DEGREE, 0)).is_ok());
    assert!(matches!(
        KnotVector::new(MAX_DEGREE + 1, uniform(MAX_DEGREE + 1, 0)),
        Err(NurbsError::InvalidDegree { degree: 26 })
    ));
}

// ---- length ----

#[test]
fn needs_at_least_two_times_degree_plus_one_knots() {
    // Degree 2 needs 6 knots; 5 is just under.
    assert!(KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).is_ok());
    assert!(matches!(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0]),
        Err(NurbsError::TooFewKnots { degree: 2, len: 5 })
    ));
    assert!(matches!(
        KnotVector::new(2, vec![]),
        Err(NurbsError::TooFewKnots { degree: 2, len: 0 })
    ));
}

// ---- finiteness and magnitude: |knot| <= MAX_KNOT is accepted ----

#[test]
fn max_knot_is_two_to_the_twenty() {
    assert_eq!(MAX_KNOT, 1_048_576.0);
}

#[test]
fn knots_must_be_finite() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let err = KnotVector::new(1, vec![0.0, 0.0, bad, 1.0]).unwrap_err();
        assert!(
            matches!(err, NurbsError::KnotNotFinite { index: 2, .. }),
            "{err:?}"
        );
    }
}

#[test]
fn knot_magnitude_is_accepted_at_the_bound_and_refused_just_over() {
    // At the bound, on either end.
    assert!(KnotVector::new(1, vec![-MAX_KNOT, -MAX_KNOT, 0.0, 0.0]).is_ok());
    assert!(KnotVector::new(1, vec![0.0, 0.0, MAX_KNOT, MAX_KNOT]).is_ok());
    // One ulp past it.
    let over = MAX_KNOT.next_up();
    let err = KnotVector::new(1, vec![0.0, 0.0, over, over]).unwrap_err();
    assert!(
        matches!(err, NurbsError::KnotOutOfRange { index: 2, .. }),
        "{err:?}"
    );
    let under = (-MAX_KNOT).next_down();
    let err = KnotVector::new(1, vec![under, under, 0.0, 0.0]).unwrap_err();
    assert!(
        matches!(err, NurbsError::KnotOutOfRange { index: 0, .. }),
        "{err:?}"
    );
    // One ulp inside it.
    let inside = MAX_KNOT.next_down();
    assert!(KnotVector::new(1, vec![0.0, 0.0, inside, inside]).is_ok());
}

// ---- order: equal is allowed (multiplicity), decreasing is not ----

#[test]
fn knots_may_repeat_but_never_decrease() {
    assert!(KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).is_ok());
    // A decrease of one ulp is still a decrease.
    let err = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0f64.next_down(), 1.0, 1.0]).unwrap_err();
    assert!(
        matches!(err, NurbsError::KnotsDecreasing { index: 3 }),
        "{err:?}"
    );
}

// ---- clamped ends: exactly degree + 1 equal knots at each end ----

#[test]
fn ends_must_be_clamped_with_multiplicity_degree_plus_one() {
    // Degree 2: multiplicity 3 is right, 2 is just under, 4 just over.
    assert!(KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).is_ok());
    let under_start = vec![0.0, 0.0, 1.0, 2.0, 3.0, 3.0, 3.0];
    assert!(matches!(
        KnotVector::new(2, under_start),
        Err(NurbsError::NotClamped)
    ));
    let under_end = vec![0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 3.0];
    assert!(matches!(
        KnotVector::new(2, under_end),
        Err(NurbsError::NotClamped)
    ));
    let over_start = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    assert!(matches!(
        KnotVector::new(2, over_start),
        Err(NurbsError::NotClamped)
    ));
    let over_end = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    assert!(matches!(
        KnotVector::new(2, over_end),
        Err(NurbsError::NotClamped)
    ));
}

#[test]
fn uniform_unclamped_form_is_refused_not_converted() {
    // Conversion needs knot insertion, which is task 26; until then it is a
    // typed error.
    let unclamped: Vec<f64> = (0..8).map(f64::from).collect();
    assert!(matches!(
        KnotVector::new(3, unclamped),
        Err(NurbsError::NotClamped)
    ));
}

#[test]
fn an_empty_domain_is_refused() {
    assert!(matches!(
        KnotVector::new(1, vec![1.0, 1.0, 1.0, 1.0]),
        Err(NurbsError::NotClamped)
    ));
}

// ---- interior multiplicity: at most the degree ----

#[test]
fn interior_multiplicity_is_accepted_at_the_degree_and_refused_above() {
    for degree in 1..=5usize {
        let build = |m: usize| {
            let mut k = vec![0.0; degree + 1];
            k.extend(vec![1.0; m]);
            k.extend(vec![2.0; degree + 1]);
            KnotVector::new(degree, k)
        };
        assert!(build(degree - 1).is_ok(), "just under, degree {degree}");
        assert!(build(degree).is_ok(), "multiplicity = degree {degree}");
        let err = build(degree + 1).unwrap_err();
        assert!(
            matches!(
                err,
                NurbsError::InteriorMultiplicityTooHigh { multiplicity, max, .. }
                    if multiplicity == degree + 1 && max == degree
            ),
            "degree {degree}: {err:?}"
        );
    }
}

// ---- accessors ----

#[test]
fn accessors_report_degree_knots_domain_and_control_point_count() {
    let k = sample();
    assert_eq!(k.degree(), 2);
    assert_eq!(k.len(), 10);
    assert_eq!(k.control_point_count(), 7);
    assert_eq!(k.as_slice()[3], 1.0);
    let d = k.domain();
    assert_eq!((d.start(), d.end()), (0.0, 4.0));
}

#[test]
fn knots_are_stored_exactly_and_never_rescaled() {
    let raw = vec![0.1, 0.1, 0.1, 0.30000000000000004, 7.3, 7.3, 7.3];
    let k = KnotVector::new(2, raw.clone()).unwrap();
    assert_eq!(k.as_slice(), raw.as_slice());
}

// ---- multiplicity ----

#[test]
fn multiplicity_counts_exact_matches() {
    let k = sample();
    assert_eq!(k.multiplicity(0.0), 3);
    assert_eq!(k.multiplicity(1.0), 1);
    assert_eq!(k.multiplicity(2.0), 2);
    assert_eq!(k.multiplicity(3.0), 1);
    assert_eq!(k.multiplicity(4.0), 3);
    // Not a knot, including one ulp either side of a knot.
    assert_eq!(k.multiplicity(0.5), 0);
    assert_eq!(k.multiplicity(2.0f64.next_up()), 0);
    assert_eq!(k.multiplicity(2.0f64.next_down()), 0);
    assert_eq!(k.multiplicity(f64::NAN), 0);
}

// ---- span lookup ----

/// Spans of `sample()`: [0,1) is 2, [1,2) is 3, [2,3) is 5 (knot 2 has
/// multiplicity 2, so span 4 is empty), [3,4) is 6.
#[test]
fn span_lookup_at_just_below_and_just_above_every_knot() {
    let k = sample();
    // (parameter, expected span)
    let cases: &[(f64, usize)] = &[
        // knot 0, the start
        (0.0, 2),
        (0.0f64.next_up(), 2),
        // knot 1
        (1.0f64.next_down(), 2),
        (1.0, 3),
        (1.0f64.next_up(), 3),
        // knot 2, multiplicity 2: the empty span 4 is never returned
        (2.0f64.next_down(), 3),
        (2.0, 5),
        (2.0f64.next_up(), 5),
        // knot 3
        (3.0f64.next_down(), 5),
        (3.0, 6),
        (3.0f64.next_up(), 6),
        // knot 4, the end: belongs to the last span, not past it
        (4.0f64.next_down(), 6),
        (4.0, 6),
    ];
    for &(u, span) in cases {
        assert_eq!(k.find_span(u).unwrap(), span, "u = {u:e}");
    }
}

#[test]
fn span_lookup_outside_the_domain_is_an_error() {
    let k = sample();
    for u in [
        0.0f64.next_down(),
        4.0f64.next_up(),
        -1.0,
        5.0,
        f64::NAN,
        f64::INFINITY,
    ] {
        assert!(
            matches!(k.find_span(u), Err(NurbsError::ParameterOutOfDomain { .. })),
            "u = {u}"
        );
    }
}

#[test]
fn span_lookup_holds_on_a_domain_not_starting_at_zero() {
    let k = KnotVector::new(2, vec![-3.0, -3.0, -3.0, -1.5, 5.0, 5.0, 5.0]).unwrap();
    assert_eq!(k.find_span(-3.0).unwrap(), 2);
    assert_eq!(k.find_span((-1.5f64).next_down()).unwrap(), 2);
    assert_eq!(k.find_span(-1.5).unwrap(), 3);
    assert_eq!(k.find_span(5.0).unwrap(), 3);
}

#[test]
fn every_span_returned_brackets_its_parameter() {
    let k = KnotVector::new(3, uniform(3, 6)).unwrap();
    let knots = k.as_slice();
    for step in 0..=700 {
        let u = f64::from(step) * 0.01;
        let span = k.find_span(u).unwrap();
        assert!(knots[span] <= u, "u = {u}");
        assert!(u < knots[span + 1] || u == 7.0, "u = {u}");
    }
}
