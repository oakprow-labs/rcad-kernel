//! Boundaries of `Parameterization::parameters_from_distances` (P4-13a): the
//! empty and one-distance inputs, each class of bad distance, the order the
//! errors are raised in (per distance, in index order, then the total, then
//! the parameters), and the thresholds in them. Each threshold test says
//! whether its comparison is `<` or `<=`.
//!
//! Written before the implementation; the oracles are IEEE arithmetic worked
//! by hand or with Python floats (`python3 -I`), noted where used.

use geometry::Point3;
use rcad_fit::{FitError, Parameterization};

const PRESETS: [Parameterization; 3] = [
    Parameterization::UNIFORM,
    Parameterization::CENTRIPETAL,
    Parameterization::CHORD_LENGTH,
];

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

fn from(a: Parameterization, d: &[f64]) -> Result<Vec<f64>, FitError> {
    a.parameters_from_distances(d)
}

#[track_caller]
fn assert_bits(actual: &[f64], expected: &[f64]) {
    assert_eq!(actual.len(), expected.len(), "{actual:?} vs {expected:?}");
    for (i, (a, e)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.to_bits(), e.to_bits(), "[{i}]: {a:e} vs {e:e}");
    }
}

// ---- empty and one distance ------------------------------------------------

#[test]
fn empty_input_gives_too_few_points_with_count_one() {
    // `distances.len() + 1` points: an empty slice means one point.
    for a in PRESETS {
        assert_eq!(from(a, &[]), Err(FitError::TooFewPoints { count: 1 }));
    }
}

#[test]
fn one_distance_gives_zero_and_one_whatever_its_size() {
    // 5e-324 is the smallest positive value, MAX the largest finite one.
    for a in PRESETS {
        for d in [5e-324, f64::MIN_POSITIVE, 1.0, 3.0, 1e300, f64::MAX] {
            let t = from(a, &[d]).unwrap();
            assert_bits(&t, &[0.0, 1.0]);
        }
    }
}

#[test]
fn a_general_exponent_gives_zero_and_one_for_one_distance() {
    let a = Parameterization::new(0.3).unwrap();
    assert_bits(&from(a, &[7.0]).unwrap(), &[0.0, 1.0]);
    assert_bits(&from(a, &[5e-324]).unwrap(), &[0.0, 1.0]);
}

// ---- classes of bad distance, alone and at each index -----------------------

#[test]
fn zero_is_a_repeated_point_at_index_plus_one() {
    for a in PRESETS {
        assert_eq!(from(a, &[0.0]), Err(FitError::RepeatedPoint { index: 1 }));
        assert_eq!(
            from(a, &[1.0, 0.0]),
            Err(FitError::RepeatedPoint { index: 2 })
        );
        assert_eq!(
            from(a, &[1.0, 2.0, 0.0, 4.0]),
            Err(FitError::RepeatedPoint { index: 3 })
        );
    }
}

#[test]
fn negative_zero_is_a_repeated_point_like_zero() {
    // `-0.0 == 0.0` and is not `< 0.0`: it is a zero, not a negative.
    for a in PRESETS {
        assert_eq!(from(a, &[-0.0]), Err(FitError::RepeatedPoint { index: 1 }));
        assert_eq!(
            from(a, &[1.0, -0.0]),
            Err(FitError::RepeatedPoint { index: 2 })
        );
    }
}

#[test]
fn the_smallest_negative_is_an_invalid_distance() {
    // `d < 0.0`: the negative closest to zero is refused; zero is not.
    for a in PRESETS {
        assert_eq!(
            from(a, &[-5e-324]),
            Err(FitError::InvalidDistance { index: 0 })
        );
        assert_eq!(
            from(a, &[1.0, -5e-324]),
            Err(FitError::InvalidDistance { index: 1 })
        );
        assert_eq!(
            from(a, &[1.0, 2.0, -1.0]),
            Err(FitError::InvalidDistance { index: 2 })
        );
    }
}

#[test]
fn nan_is_an_invalid_distance_at_its_own_index() {
    for a in PRESETS {
        assert_eq!(
            from(a, &[f64::NAN]),
            Err(FitError::InvalidDistance { index: 0 })
        );
        assert_eq!(
            from(a, &[1.0, 2.0, f64::NAN]),
            Err(FitError::InvalidDistance { index: 2 })
        );
    }
}

#[test]
fn negative_infinity_is_invalid_not_overflow() {
    // `d < 0.0` is checked before `d` is infinite.
    for a in PRESETS {
        assert_eq!(
            from(a, &[f64::NEG_INFINITY]),
            Err(FitError::InvalidDistance { index: 0 })
        );
    }
}

#[test]
fn positive_infinity_is_overflow_even_for_the_uniform_exponent() {
    // Uniform weighs every distance as 1, but an infinite distance is refused.
    for a in PRESETS {
        assert_eq!(from(a, &[f64::INFINITY]), Err(FitError::Overflow));
        assert_eq!(from(a, &[1.0, f64::INFINITY]), Err(FitError::Overflow));
    }
}

#[test]
fn the_smallest_positive_distance_is_accepted() {
    // `d == 0.0` is refused, `5e-324 > 0.0` is accepted.
    for a in PRESETS {
        let t = from(a, &[5e-324, 5e-324]).unwrap();
        // Equal steps: exactly half whatever the weighing.
        assert_bits(&t, &[0.0, 0.5, 1.0]);
    }
}

#[test]
fn the_smallest_positive_distance_beside_a_unit_one() {
    // Python: sqrt(5e-324) = 2.2227587494850775e-162, and 1.0 + that = 1.0, so
    // the second parameter of the centripetal weighing is that sqrt over 1.0.
    // Chord length: 5e-324 / (1.0 + 5e-324) = 5e-324.
    let t = from(Parameterization::CHORD_LENGTH, &[5e-324, 1.0]).unwrap();
    assert_bits(&t, &[0.0, 5e-324, 1.0]);
    let t = from(Parameterization::CENTRIPETAL, &[5e-324, 1.0]).unwrap();
    assert_bits(&t, &[0.0, 2.2227587494850775e-162, 1.0]);
    // Uniform ignores the size.
    let t = from(Parameterization::UNIFORM, &[5e-324, 1.0]).unwrap();
    assert_bits(&t, &[0.0, 0.5, 1.0]);
}

// ---- the order: per distance, in index order ---------------------------------

/// A class of distance: its name, one representative, and the error it gives
/// at index `i`.
type Class = (&'static str, f64, fn(usize) -> FitError);

/// One representative of each class, with the error it gives at index `i`.
fn classes() -> Vec<Class> {
    vec![
        ("NaN", f64::NAN, |i| FitError::InvalidDistance { index: i }),
        ("negative", -1.0, |i| FitError::InvalidDistance { index: i }),
        ("-5e-324", -5e-324, |i| FitError::InvalidDistance {
            index: i,
        }),
        ("-inf", f64::NEG_INFINITY, |i| FitError::InvalidDistance {
            index: i,
        }),
        ("zero", 0.0, |i| FitError::RepeatedPoint { index: i + 1 }),
        ("-zero", -0.0, |i| FitError::RepeatedPoint { index: i + 1 }),
        ("+inf", f64::INFINITY, |_| FitError::Overflow),
    ]
}

#[test]
fn of_two_bad_distances_the_one_at_the_lower_index_is_reported() {
    // Every ordered pair of classes, in both positions: the error of the
    // first position wins, whatever the class of the second. A full pass that
    // checked one class first would fail some of these.
    for a in PRESETS {
        for (name_a, da, err_a) in classes() {
            for (name_b, db, _) in classes() {
                assert_eq!(from(a, &[da, db]), Err(err_a(0)), "[{name_a}, {name_b}]");
            }
        }
    }
}

#[test]
fn a_bad_distance_after_good_ones_is_reported_at_its_index() {
    for a in PRESETS {
        for (name, d, err) in classes() {
            for position in 0..4 {
                let mut distances = vec![1.0; 4];
                distances[position] = d;
                assert_eq!(
                    from(a, &distances),
                    Err(err(position)),
                    "{name} at {position}"
                );
            }
        }
    }
}

#[test]
fn the_named_adjacent_pairs() {
    let a = Parameterization::CENTRIPETAL;
    assert_eq!(
        from(a, &[0.0, f64::NAN]),
        Err(FitError::RepeatedPoint { index: 1 })
    );
    assert_eq!(
        from(a, &[f64::NAN, 0.0]),
        Err(FitError::InvalidDistance { index: 0 })
    );
    assert_eq!(
        from(a, &[0.0, f64::INFINITY]),
        Err(FitError::RepeatedPoint { index: 1 })
    );
    assert_eq!(from(a, &[f64::INFINITY, 0.0]), Err(FitError::Overflow));
    assert_eq!(from(a, &[f64::INFINITY, f64::NAN]), Err(FitError::Overflow));
    assert_eq!(
        from(a, &[f64::NAN, f64::INFINITY]),
        Err(FitError::InvalidDistance { index: 0 })
    );
}

#[test]
fn a_bad_distance_is_reported_before_the_total_is_judged() {
    // [MAX, MAX] overflows in the total with chord length, but a bad distance
    // after them is reported first: the total is checked after every distance.
    let a = Parameterization::CHORD_LENGTH;
    let m = f64::MAX;
    assert_eq!(from(a, &[m, m]), Err(FitError::Overflow));
    assert_eq!(
        from(a, &[m, m, f64::NAN]),
        Err(FitError::InvalidDistance { index: 2 })
    );
    assert_eq!(
        from(a, &[m, m, 0.0]),
        Err(FitError::RepeatedPoint { index: 3 })
    );
}

#[test]
fn the_total_is_judged_before_the_parameters() {
    // Coincident parameters need a finite total; an infinite one is Overflow.
    let a = Parameterization::CHORD_LENGTH;
    assert_eq!(from(a, &[f64::MAX, f64::MAX]), Err(FitError::Overflow));
    // A lost step is only found after all distances pass.
    assert_eq!(
        from(a, &[1.0, 1e-17, f64::NAN]),
        Err(FitError::InvalidDistance { index: 2 })
    );
    assert_eq!(
        from(a, &[1.0, 1e-17, f64::INFINITY]),
        Err(FitError::Overflow)
    );
    assert_eq!(
        from(a, &[1.0, 1e-17, 0.0]),
        Err(FitError::RepeatedPoint { index: 3 })
    );
}

#[test]
fn parameters_keeps_overflow_before_a_repeated_point() {
    // Points on the x axis: the first step is 2e308 (infinite), the second
    // step is a repeated point. `parameters` raised Overflow at the first pair
    // before looking at the second, and still does.
    let points = [
        Point3::new(-1e308, 0.0, 0.0),
        Point3::new(1e308, 0.0, 0.0),
        Point3::new(1e308, 0.0, 0.0),
    ];
    for a in PRESETS {
        assert_eq!(a.parameters(&points), Err(FitError::Overflow));
    }
}

#[test]
fn parameters_keeps_a_repeated_point_before_a_later_overflow() {
    let points = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1e308, 0.0, 0.0),
        Point3::new(-1e308, 0.0, 0.0),
    ];
    for a in PRESETS {
        assert_eq!(
            a.parameters(&points),
            Err(FitError::RepeatedPoint { index: 1 })
        );
    }
}

// ---- the total overflows (the sum of weighed distances is not finite) ---------

#[test]
fn max_twice_overflows_the_total_with_chord_length() {
    // MAX + MAX = inf.
    assert_eq!(
        from(Parameterization::CHORD_LENGTH, &[f64::MAX, f64::MAX]),
        Err(FitError::Overflow)
    );
}

#[test]
fn max_twice_is_fine_when_the_exponent_shrinks_the_weights() {
    // sqrt(MAX) = 1.34e154 twice is 2.68e154; uniform weighs both as 1.
    for a in [Parameterization::UNIFORM, Parameterization::CENTRIPETAL] {
        assert_bits(&from(a, &[f64::MAX, f64::MAX]).unwrap(), &[0.0, 0.5, 1.0]);
    }
}

#[test]
fn the_total_at_max_is_accepted_and_just_over_overflows() {
    // The test is "the total is not finite" (`!is_finite`), not a limit of
    // our own. Python floats: h = MAX / 2 (exact); h + h == MAX is finite;
    // h + nextafter(h, inf) rounds (ties to even) to inf.
    let a = Parameterization::CHORD_LENGTH;
    let h = f64::MAX / 2.0;
    assert_bits(&from(a, &[h, h]).unwrap(), &[0.0, 0.5, 1.0]);
    assert_eq!(from(a, &[h, next_up(h)]), Err(FitError::Overflow));
    assert_eq!(from(a, &[next_up(h), h]), Err(FitError::Overflow));
    // Just under: the larger total is still finite.
    assert!(from(a, &[h, next_down(h)]).is_ok());
}

// ---- coincident parameters: a step lost beside the total ------------------------

#[test]
fn a_step_lost_beside_the_total_is_coincident_parameters() {
    // 1.0 + 1e-17 = 1.0, so the last two parameters are both exactly 1.0.
    // The error names the second of the two (`index`), and the comparison on
    // parameters is `<=`: equal counts as coincident.
    let a = Parameterization::CHORD_LENGTH;
    assert_eq!(
        from(a, &[1.0, 1e-17]),
        Err(FitError::CoincidentParameters { index: 2 })
    );
}

#[test]
fn the_lost_step_at_half_an_ulp_of_one_just_under_and_just_over() {
    // Python: with e = 2^-53 (half the gap above 1.0), 1.0 + nextafter(e, 0) =
    // 1.0 and 1.0 + e = 1.0 (ties to even), but 1.0 + nextafter(e, 1) =
    // 1.0000000000000002, whose reciprocal is 0.9999999999999998. So under and
    // at e the step is lost; just over it is kept.
    let a = Parameterization::CHORD_LENGTH;
    let e = 2.0f64.powi(-53);
    assert_eq!(
        from(a, &[1.0, next_down(e)]),
        Err(FitError::CoincidentParameters { index: 2 })
    );
    assert_eq!(
        from(a, &[1.0, e]),
        Err(FitError::CoincidentParameters { index: 2 })
    );
    let t = from(a, &[1.0, next_up(e)]).unwrap();
    assert_bits(&t, &[0.0, 0.9999999999999998, 1.0]);
    assert!(t[1] < t[2], "`<`: strictly increasing");
}

#[test]
fn a_step_lost_in_the_middle_names_the_later_parameter() {
    // Distances [1, 1e-17, 1]: sums 1, 1 (lost), 2 -> total 2: parameters
    // [0, 0.5, 0.5, 1]: the third equals the second, index 2.
    let a = Parameterization::CHORD_LENGTH;
    assert_eq!(
        from(a, &[1.0, 1e-17, 1.0]),
        Err(FitError::CoincidentParameters { index: 2 })
    );
}

#[test]
fn the_lost_step_depends_on_the_exponent() {
    // Uniform and centripetal weigh 1e-17 as 1 and 3.2e-9: both survive.
    let t = from(Parameterization::UNIFORM, &[1.0, 1e-17]).unwrap();
    assert_bits(&t, &[0.0, 0.5, 1.0]);
    assert!(from(Parameterization::CENTRIPETAL, &[1.0, 1e-17]).is_ok());
}

// ---- results are well formed -----------------------------------------------------

#[test]
fn results_start_at_exactly_zero_and_end_at_exactly_one_and_increase() {
    let sets: [&[f64]; 4] = [
        &[1.0, 2.0, 3.0],
        &[5e-324, 5e-324, 5e-324],
        &[1e-300, 1.0, 1e300],
        &[0.25, 0.5, 0.125, 8.0, 1e-3],
    ];
    for a in PRESETS {
        for d in sets {
            if let Ok(t) = from(a, d) {
                assert_eq!(t.len(), d.len() + 1);
                assert_eq!(t[0].to_bits(), 0.0f64.to_bits());
                assert_eq!(t[t.len() - 1], 1.0);
                for w in t.windows(2) {
                    assert!(w[0] < w[1], "{t:?}");
                }
            }
        }
    }
}
