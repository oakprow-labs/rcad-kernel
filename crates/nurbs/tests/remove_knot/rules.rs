//! What is refused, what is left alone and what is kept.

use super::fixtures::{NONE, Random, curve, curve2, interior, random_curve};
use rcad_nurbs::{NurbsCurve, NurbsError};

const INF: f64 = f64::INFINITY;

fn corner() -> NurbsCurve {
    curve(
        1,
        &[0.0, 0.0, 1.0, 2.0, 2.0],
        &[[0.0, 0.0, 0.0], [1.0, 0.5, 0.0], [2.0, 0.0, 0.0]],
        &[1.0; 3],
    )
}

#[test]
fn a_parameter_that_is_not_inside_the_domain_is_refused() {
    let original = corner();
    let flat = curve2(
        1,
        &[0.0, 0.0, 2.0, 2.0],
        &[[0.0, 0.0], [1.0, 0.0]],
        &[1.0; 2],
    );
    for u in [
        0.0,
        0.0_f64.next_down(),
        2.0,
        2.0_f64.next_up(),
        f64::NAN,
        INF,
    ] {
        // Also with nothing to do, and before the limit is looked at.
        for (times, limit) in [(1, 1.0), (0, 1.0), (1, f64::NAN)] {
            let e = original.remove_knot(u, times, limit).unwrap_err();
            let NurbsError::KnotNotInside { knot, domain } = e else {
                panic!("{u}: {e:?}");
            };
            assert_eq!(knot.to_bits(), u.to_bits());
            assert_eq!(domain, original.domain());
            let e = flat.remove_knot(u, times, limit).unwrap_err();
            assert!(matches!(e, NurbsError::KnotNotInside { .. }), "{u}: {e:?}");
        }
    }
}

#[test]
fn a_limit_below_zero_or_nan_is_refused() {
    let original = corner();
    for limit in [-5e-324, -1.0, -INF, f64::NAN] {
        // Also with nothing to do.
        for (u, times) in [(1.0, 1), (1.0, 0), (0.5, 1)] {
            let e = original.remove_knot(u, times, limit).unwrap_err();
            let NurbsError::InvalidTolerance { distance } = e else {
                panic!("{limit}: {e:?}");
            };
            assert_eq!(distance.to_bits(), limit.to_bits());
        }
    }
    for limit in [0.0, -0.0, 5e-324] {
        let (same, r) = original.remove_knot(1.0, 1, limit).unwrap();
        assert_eq!((same, r), (original.clone(), NONE));
    }
}

#[test]
fn a_knot_that_is_not_there_or_zero_times_removes_nothing() {
    let original = corner();
    for (u, times) in [
        (0.0_f64.next_up(), 1),
        (1.0_f64.next_down(), 1),
        (1.0_f64.next_up(), 3),
        (2.0_f64.next_down(), 1),
        (1.0, 0),
    ] {
        let (same, r) = original.remove_knot(u, times, INF).unwrap();
        assert_eq!((same, r), (original.clone(), NONE), "{u} {times}");
    }
}

#[test]
fn the_ends_the_other_knots_and_far_points_are_kept() {
    let mut r = Random(0x99);
    for weights in [[1.0, 1.0], [0.8, 1.25]] {
        for degree in 1..=5 {
            let original = random_curve(&mut r, degree, true, weights);
            for (u, copies) in interior(&original) {
                let (new, got) = original.remove_knot(u, usize::MAX, INF).unwrap();
                assert_eq!(got.removed, copies, "degree {degree}");
                let mut knots = original.knots().as_slice().to_vec();
                knots.retain(|&k| k != u);
                assert_eq!(new.knots().as_slice(), knots);
                let (a, b) = (original.control_points(), new.control_points());
                let (v, w) = (original.weights(), new.weights());
                // Points that do not act at `u` with the knot gone.
                let t = new.knots().as_slice();
                for i in 0..b.len() {
                    if t[i + degree + 1] < u || i == 0 {
                        assert_eq!((b[i], w[i]), (a[i], v[i]));
                    } else if u < t[i] || i + 1 == b.len() {
                        assert_eq!((b[i], w[i]), (a[i + copies], v[i + copies]));
                    }
                }
            }
        }
    }
}
