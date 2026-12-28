//! Behavioural tests for `FitTolerance`: a distance that must be positive
//! and finite. Zero is refused (`> 0`, not `>= 0`).

use rcad_fit::{FitError, FitTolerance};

#[test]
fn keeps_the_distance_it_was_given() {
    let t = FitTolerance::new(1e-3).unwrap();
    assert_eq!(t.distance(), 1e-3);
}

#[test]
fn zero_is_refused_and_the_smallest_positive_value_is_accepted() {
    // At the threshold: 0 and -0 are not positive.
    assert!(matches!(
        FitTolerance::new(0.0),
        Err(FitError::InvalidTolerance { .. })
    ));
    assert!(matches!(
        FitTolerance::new(-0.0),
        Err(FitError::InvalidTolerance { .. })
    ));
    // Just over: the smallest positive subnormal.
    let tiny = f64::from_bits(1);
    assert_eq!(FitTolerance::new(tiny).unwrap().distance(), tiny);
    // Just under: the largest negative value.
    assert!(matches!(
        FitTolerance::new(-tiny),
        Err(FitError::InvalidTolerance { .. })
    ));
}

#[test]
fn must_be_finite() {
    assert_eq!(FitTolerance::new(f64::MAX).unwrap().distance(), f64::MAX);
    for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
        assert!(
            matches!(
                FitTolerance::new(bad),
                Err(FitError::InvalidTolerance { .. })
            ),
            "{bad} accepted"
        );
    }
}

#[test]
fn the_error_reports_the_value() {
    match FitTolerance::new(-2.5) {
        Err(FitError::InvalidTolerance { distance }) => assert_eq!(distance, -2.5),
        other => panic!("unexpected {other:?}"),
    }
}
