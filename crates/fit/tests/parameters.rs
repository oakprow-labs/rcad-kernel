//! Behavioural tests for `Parameterization`: the exponent's range, the
//! presets, hand-worked values, and the properties every result has (starts
//! at exactly 0, ends at exactly 1, strictly increasing).

use geometry::{Point2, Point3};
use rcad_fit::{FitError, Parameterization};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

/// Deterministic points with uneven spacing, from a linear congruential
/// generator, so the tests need no random-number crate.
fn uneven_points(n: usize, seed: u64) -> Vec<Point3> {
    let mut state = seed;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((state >> 11) as f64) / ((1u64 << 53) as f64)
    };
    let mut out = Vec::with_capacity(n);
    let mut at = p(0.0, 0.0, 0.0);
    for _ in 0..n {
        out.push(at);
        // Steps from about 1e-6 to 10 long.
        let len = 10f64.powf(-6.0 + 7.0 * next());
        at = p(
            at.x + len * (next() - 0.3),
            at.y + len * (next() - 0.5),
            at.z + len * next(),
        );
    }
    out
}

fn assert_well_formed(t: &[f64], what: &str) {
    assert_eq!(t[0], 0.0, "{what}: does not start at 0");
    assert_eq!(*t.last().unwrap(), 1.0, "{what}: does not end at 1");
    for (i, w) in t.windows(2).enumerate() {
        assert!(w[0] < w[1], "{what}: not increasing at {}", i + 1);
    }
}

// ---- the exponent: 0 <= a <= 1, both ends included ----

#[test]
fn presets_have_the_stated_exponents() {
    assert_eq!(Parameterization::UNIFORM.exponent(), 0.0);
    assert_eq!(Parameterization::CENTRIPETAL.exponent(), 0.5);
    assert_eq!(Parameterization::CHORD_LENGTH.exponent(), 1.0);
}

#[test]
fn default_is_centripetal() {
    assert_eq!(Parameterization::default(), Parameterization::CENTRIPETAL);
}

#[test]
fn exponent_at_zero_half_and_one_is_accepted() {
    assert_eq!(
        Parameterization::new(0.0).unwrap(),
        Parameterization::UNIFORM
    );
    assert_eq!(
        Parameterization::new(0.5).unwrap(),
        Parameterization::CENTRIPETAL
    );
    assert_eq!(
        Parameterization::new(1.0).unwrap(),
        Parameterization::CHORD_LENGTH
    );
    // -0.0 is zero, not below it.
    assert!(Parameterization::new(-0.0).is_ok());
}

#[test]
fn exponent_just_inside_the_range_is_accepted() {
    assert!(Parameterization::new(f64::from_bits(1)).is_ok());
    assert!(Parameterization::new(1.0f64.next_down()).is_ok());
}

#[test]
fn exponent_just_outside_the_range_is_refused() {
    for a in [
        (-0.0f64).next_down(),
        1.0f64.next_up(),
        -1.0,
        2.0,
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        match Parameterization::new(a) {
            Err(FitError::InvalidExponent { exponent }) => {
                assert!(
                    exponent.to_bits() == a.to_bits(),
                    "{a} reported as {exponent}"
                )
            }
            other => panic!("{a} gave {other:?}"),
        }
    }
}

// ---- hand-worked values ----

/// Three points with steps of length 1 and 4.
fn one_then_four() -> Vec<Point3> {
    vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(1.0, 4.0, 0.0)]
}

#[test]
fn hand_worked_presets() {
    let pts = one_then_four();
    // Uniform: steps count 1 each.
    assert_eq!(
        Parameterization::UNIFORM.parameters(&pts).unwrap(),
        vec![0.0, 0.5, 1.0]
    );
    // Centripetal: sqrt(1) = 1 and sqrt(4) = 2, so 1/3.
    assert_eq!(
        Parameterization::CENTRIPETAL.parameters(&pts).unwrap(),
        vec![0.0, 1.0 / 3.0, 1.0]
    );
    // Chord length: 1 and 4, so 1/5.
    assert_eq!(
        Parameterization::CHORD_LENGTH.parameters(&pts).unwrap(),
        vec![0.0, 0.2, 1.0]
    );
}

#[test]
fn hand_worked_quarter_exponent() {
    // 4^0.25 = sqrt(2), so the middle parameter is 1 / (1 + sqrt(2)).
    let t = Parameterization::new(0.25)
        .unwrap()
        .parameters(&one_then_four())
        .unwrap();
    let expected = 1.0 / (1.0 + 2f64.sqrt());
    assert!((t[1] - expected).abs() <= 2.0 * f64::EPSILON, "{}", t[1]);
}

#[test]
fn two_points_give_zero_and_one() {
    for a in [0.0, 0.5, 1.0] {
        let t = Parameterization::new(a)
            .unwrap()
            .parameters(&[p(1.0, 2.0, 3.0), p(4.0, 6.0, 3.0)])
            .unwrap();
        assert_eq!(t, vec![0.0, 1.0]);
    }
}

#[test]
fn two_d_points_match_the_three_d_ones_in_a_plane() {
    let pts3 = uneven_points(40, 7);
    let pts2: Vec<Point2> = pts3.iter().map(|q| Point2::new(q.x, q.y)).collect();
    let flat3: Vec<Point3> = pts3.iter().map(|q| p(q.x, q.y, 0.0)).collect();
    for a in [0.0, 0.5, 1.0] {
        let m = Parameterization::new(a).unwrap();
        assert_eq!(
            m.parameters_2d(&pts2).unwrap(),
            m.parameters(&flat3).unwrap()
        );
    }
    assert_eq!(
        Parameterization::CHORD_LENGTH
            .parameters_2d(&[
                Point2::new(0.0, 0.0),
                Point2::new(3.0, 4.0),
                Point2::new(3.0, 5.0)
            ])
            .unwrap(),
        vec![0.0, 5.0 / 6.0, 1.0]
    );
}

// ---- properties ----

#[test]
fn starts_at_zero_ends_at_one_and_increases_on_uneven_data() {
    for seed in 1..=20 {
        let pts = uneven_points(60, seed);
        for a in [0.0, 0.125, 0.25, 0.5, 0.75, 1.0] {
            let t = Parameterization::new(a).unwrap().parameters(&pts).unwrap();
            assert_eq!(t.len(), pts.len());
            assert_well_formed(&t, &format!("seed {seed}, exponent {a}"));
        }
    }
}

#[test]
fn scaling_by_a_power_of_two_changes_nothing() {
    // Distances scale exactly, and so do their square roots by 2^5, so the
    // presets give bit-identical parameters.
    let pts = uneven_points(50, 3);
    let scaled: Vec<Point3> = pts
        .iter()
        .map(|q| p(q.x * 1024.0, q.y * 1024.0, q.z * 1024.0))
        .collect();
    for m in [
        Parameterization::UNIFORM,
        Parameterization::CENTRIPETAL,
        Parameterization::CHORD_LENGTH,
    ] {
        assert_eq!(m.parameters(&pts).unwrap(), m.parameters(&scaled).unwrap());
    }
}

#[test]
fn reversing_the_points_reflects_the_parameters() {
    let pts = uneven_points(50, 11);
    let rev: Vec<Point3> = pts.iter().rev().copied().collect();
    for a in [0.0, 0.5, 1.0] {
        let m = Parameterization::new(a).unwrap();
        let t = m.parameters(&pts).unwrap();
        let r = m.parameters(&rev).unwrap();
        for (i, &ti) in t.iter().enumerate() {
            let mirror = 1.0 - r[t.len() - 1 - i];
            assert!((ti - mirror).abs() <= 1e-14, "exponent {a}, point {i}");
        }
    }
}

#[test]
fn the_middle_parameter_falls_as_the_exponent_grows() {
    // A short step then a long one: the middle parameter falls as the
    // exponent grows.
    let pts = one_then_four();
    let mid = |a: f64| Parameterization::new(a).unwrap().parameters(&pts).unwrap()[1];
    let mut prev = mid(0.0);
    for k in 1..=8 {
        let now = mid(k as f64 / 8.0);
        assert!(now < prev, "exponent {}", k as f64 / 8.0);
        prev = now;
    }
}

// ---- refused input ----

#[test]
fn fewer_than_two_points_are_refused() {
    for n in 0..2 {
        let pts = vec![p(1.0, 1.0, 1.0); n];
        assert!(matches!(
            Parameterization::default().parameters(&pts),
            Err(FitError::TooFewPoints { count }) if count == n
        ));
    }
}

#[test]
fn a_repeated_point_is_an_error_naming_the_second_of_the_pair() {
    let pts = vec![
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(2.0, 0.0, 0.0),
    ];
    // For every exponent, uniform included: a uniform step would put a
    // corner in the curve where the data has none.
    for a in [0.0, 0.5, 1.0] {
        assert!(matches!(
            Parameterization::new(a).unwrap().parameters(&pts),
            Err(FitError::RepeatedPoint { index: 2 })
        ));
    }
}

#[test]
fn negative_zero_repeats_zero() {
    let pts = vec![p(0.0, 0.0, 0.0), p(-0.0, 0.0, -0.0), p(1.0, 0.0, 0.0)];
    assert!(matches!(
        Parameterization::default().parameters(&pts),
        Err(FitError::RepeatedPoint { index: 1 })
    ));
}

#[test]
fn the_nearest_distinct_points_are_not_repeats() {
    let x = 1.0f64;
    let pts = vec![p(0.0, 0.0, 0.0), p(x, 0.0, 0.0), p(x.next_up(), 0.0, 0.0)];
    for a in [0.0, 0.5] {
        let t = Parameterization::new(a).unwrap().parameters(&pts).unwrap();
        assert_well_formed(&t, &format!("exponent {a}"));
    }
}

#[test]
fn a_closed_loop_is_not_a_repeat() {
    // First and last points equal, but not consecutive.
    let pts = vec![
        p(0.0, 0.0, 0.0),
        p(1.0, 0.0, 0.0),
        p(1.0, 1.0, 0.0),
        p(0.0, 1.0, 0.0),
        p(0.0, 0.0, 0.0),
    ];
    let t = Parameterization::CHORD_LENGTH.parameters(&pts).unwrap();
    assert_eq!(t, vec![0.0, 0.25, 0.5, 0.75, 1.0]);
}

#[test]
fn a_step_lost_in_rounding_is_an_error() {
    // Steps of 1 and 1e-20: by chord length the sum rounds to 1, so the
    // last two parameters would both be 1.
    let pts = vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(1.0, 1e-20, 0.0)];
    assert!(matches!(
        Parameterization::CHORD_LENGTH.parameters(&pts),
        Err(FitError::CoincidentParameters { index: 2 })
    ));
    // Centripetal keeps it: sqrt(1e-20) = 1e-10 survives the sum.
    let t = Parameterization::CENTRIPETAL.parameters(&pts).unwrap();
    assert_well_formed(&t, "centripetal");
}

#[test]
fn non_finite_points_are_refused() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let pts = vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(1.0, bad, 0.0)];
        assert!(matches!(
            Parameterization::default().parameters(&pts),
            Err(FitError::NonFinitePoint { index: 2 })
        ));
        let pts2 = vec![Point2::new(bad, 0.0), Point2::new(1.0, 0.0)];
        assert!(matches!(
            Parameterization::default().parameters_2d(&pts2),
            Err(FitError::NonFinitePoint { index: 0 })
        ));
    }
}

#[test]
fn distances_that_overflow_are_refused() {
    let pts = vec![p(-1e308, 0.0, 0.0), p(1e308, 0.0, 0.0), p(1e308, 1.0, 0.0)];
    assert!(matches!(
        Parameterization::CHORD_LENGTH.parameters(&pts),
        Err(FitError::Overflow)
    ));
    // A sum that overflows, with every step finite.
    let pts = vec![p(-1e308, 0.0, 0.0), p(0.0, 0.0, 0.0), p(1e308, 0.0, 0.0)];
    assert!(matches!(
        Parameterization::CHORD_LENGTH.parameters(&pts),
        Err(FitError::Overflow)
    ));
    // Centripetal takes square roots, so the same points are fine.
    assert!(Parameterization::CENTRIPETAL.parameters(&pts).is_ok());
}
