//! Boundary tests for `Torus::new` and `Torus::axis_distance`: every
//! threshold is tried at its value, one float under and one float over.
//!
//! The axis rule (5) is `<=`: a distance equal to the linear tolerance is
//! refused. The extent rules (3 and 6) are `<`: an extent equal to it is
//! accepted. Test names say `lt` for the strict rules and `le` for rule 5.
//!
//! Thresholds that depend on `cos` are derived here at run time from
//! `axis_distance`'s documented formula `major + minor * cos(v)` and from
//! `next_up` / `next_down`; no `acos` result is written as a literal, since
//! it would depend on the platform's libm.
//!
//! Exact values used below, derived by hand in exact arithmetic:
//! - `R = 2, r = 1.5`: `R - r = 0.5`, exact in binary.
//! - `R = 6, r = 2, v` whole: `max rho = 6 + 2 = 8`; `8 * 0.125 = 1` exactly.
//! - `R = 6, r = 2, v in [0, 0.5]`: the `v` arc is `2 * 0.5 = 1` exactly.

use super::{assert_turn_limit, custom_tolerance_cases, invalid_radii, range, world_frame};
use numeric::Tolerance;
use rcad_geometry::{GeometryError, ParameterRange, Torus};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const FULL: ParameterRange = ParameterRange::FULL_TURN;

fn tolerance_with_linear(linear: f64) -> Tolerance {
    Tolerance::new(linear, Tolerance::default().angular()).unwrap()
}

/// What `Torus::new` says in the world frame.
fn check_new(
    major: f64,
    minor: f64,
    u: ParameterRange,
    v: ParameterRange,
    tolerance: Tolerance,
) -> Result<(), GeometryError> {
    Torus::new(world_frame(), major, minor, u, v, tolerance).map(|_| ())
}

/// `check_new` at the default tolerance.
fn check_default(
    major: f64,
    minor: f64,
    u: ParameterRange,
    v: ParameterRange,
) -> Result<(), GeometryError> {
    check_new(major, minor, u, v, Tolerance::default())
}

/// The distance from the axis at `v`, in the order the documentation gives.
fn rho(major: f64, minor: f64, v: f64) -> f64 {
    major + minor * v.cos()
}

/// The `distance` of a `TorusReachesAxis` refusal, if that is what it is.
fn reaches_axis(result: Result<(), GeometryError>) -> Option<f64> {
    match result {
        Err(GeometryError::TorusReachesAxis { distance }) => Some(distance),
        _ => None,
    }
}

fn extent_below(result: Result<(), GeometryError>) -> Option<f64> {
    match result {
        Err(GeometryError::ExtentBelowTolerance { extent }) => Some(extent),
        _ => None,
    }
}

fn is_extent_error(result: Result<(), GeometryError>) -> bool {
    extent_below(result).is_some()
}

// ---------------------------------------------------------------- rule 5

#[test]
fn axis_rule_le_refuses_a_distance_equal_to_the_tolerance() {
    // R - r = 0.5 exactly, whole torus.
    let (major, minor) = (2.0, 1.5);
    assert_eq!(major - minor, 0.5);
    let build = |linear: f64| check_new(major, minor, FULL, FULL, tolerance_with_linear(linear));
    // One float under: the distance 0.5 is above the tolerance.
    assert_eq!(build(0.5_f64.next_down()), Ok(()));
    // At it, and one float over: refused, and the distance is reported.
    assert_eq!(reaches_axis(build(0.5)), Some(0.5));
    assert_eq!(reaches_axis(build(0.5_f64.next_up())), Some(0.5));
}

#[test]
fn axis_rule_le_at_the_default_tolerance() {
    let linear = Tolerance::default().linear();
    assert_eq!(linear, 1e-5);
    let build = |gap: f64| check_default(1.0, 1.0 - gap, FULL, FULL);
    // The gap R - r is 9e-6 (under 1e-5): refused; 1.1e-5 (over): accepted.
    let refused = reaches_axis(build(9e-6)).expect("a gap of 9e-6 touches the axis");
    assert!(refused < linear && refused > 0.0, "{refused}");
    assert_eq!(build(1.1e-5), Ok(()));
}

#[test]
fn axis_rule_le_distance_is_the_value_that_was_compared() {
    // A tolerance taken from the reported distance refuses; its next_down
    // accepts: the distance is the very number the rule uses.
    for (major, minor) in [(1.0, 1.0 - 3e-6), (3.0, 2.9999)] {
        let distance = reaches_axis(check_default(major, minor, FULL, FULL));
        let accepted = major - minor > Tolerance::default().linear();
        if accepted {
            assert_eq!(distance, None, "{major} {minor}");
            // Raise the tolerance to the gap itself.
            let gap = major - minor;
            assert_eq!(
                reaches_axis(check_new(
                    major,
                    minor,
                    FULL,
                    FULL,
                    tolerance_with_linear(gap)
                )),
                Some(gap)
            );
            assert_eq!(
                check_new(
                    major,
                    minor,
                    FULL,
                    FULL,
                    tolerance_with_linear(gap.next_down())
                ),
                Ok(())
            );
        } else {
            assert_eq!(distance, Some(major - minor), "{major} {minor}");
        }
    }
}

#[test]
fn axis_rule_le_minor_equal_to_major_on_a_whole_torus() {
    // r = R: distance 0; r = R.next_up(): -ulp; r = R.next_down(): +ulp.
    // The last is positive but far under the tolerance.
    for major in [1.0_f64, 2.5, 0.3, 1e3] {
        let ulp_up = major.next_up();
        let ulp_down = major.next_down();
        assert_eq!(
            reaches_axis(check_default(major, major, FULL, FULL)),
            Some(0.0)
        );
        let above = reaches_axis(check_default(major, ulp_up, FULL, FULL)).unwrap();
        assert_eq!(above, major - ulp_up);
        assert!(above < 0.0, "{major}: {above}");
        let below = reaches_axis(check_default(major, ulp_down, FULL, FULL)).unwrap();
        assert_eq!(below, major - ulp_down);
        assert!(below > 0.0, "{major}: {below}");
    }
}

#[test]
fn axis_rule_le_minor_equal_to_major_on_an_outer_domain_is_accepted() {
    for major in [1.0_f64, 2.5, 0.3, 1e3] {
        for minor in [major, major.next_up(), major.next_down()] {
            for v in [range(-1.0, 1.0), range(-FRAC_PI_2, FRAC_PI_2)] {
                assert_eq!(
                    check_default(major, minor, FULL, v),
                    Ok(()),
                    "R {major} r {minor} v {v:?}"
                );
            }
        }
    }
}

#[test]
fn axis_rule_le_domain_end_at_the_threshold() {
    // R = 1, r = 2: rho falls from 3 at v = 0 to -1 at v = pi. Choose the end
    // near rho = 0.5, found by acos at run time.
    let (major, minor) = (1.0_f64, 2.0);
    let end = ((0.5 - major) / minor).acos();
    let at_end = rho(major, minor, end);
    assert!((at_end - 0.5).abs() < 1e-12, "{at_end}");
    let domain = range(0.0, end);
    // rho decreases along the domain, so its smallest value is at the end.
    // A tolerance equal to it refuses; the float below it accepts.
    let build = |linear: f64| check_new(major, minor, FULL, domain, tolerance_with_linear(linear));
    assert_eq!(reaches_axis(build(at_end)), Some(at_end));
    assert_eq!(reaches_axis(build(at_end.next_up())), Some(at_end));
    assert_eq!(build(at_end.next_down()), Ok(()));
}

#[test]
fn axis_rule_le_domain_end_moved_by_one_float() {
    let (major, minor) = (1.0_f64, 2.0);
    let end = ((0.5 - major) / minor).acos();
    let linear = rho(major, minor, end);
    let tolerance = tolerance_with_linear(linear);
    // Not vacuous: one float of v moves rho, in each direction.
    let before = end.next_down();
    let after = end.next_up();
    assert!(rho(major, minor, before) > linear);
    assert!(rho(major, minor, after) < linear);
    // A domain ending one float earlier stays above the tolerance...
    assert_eq!(
        check_new(major, minor, FULL, range(0.0, before), tolerance),
        Ok(())
    );
    // ...at the end, rho equals it, and one float later it is under it.
    assert_eq!(
        reaches_axis(check_new(major, minor, FULL, range(0.0, end), tolerance)),
        Some(linear)
    );
    assert_eq!(
        reaches_axis(check_new(major, minor, FULL, range(0.0, after), tolerance)),
        Some(rho(major, minor, after))
    );
}

#[test]
fn axis_rule_le_a_domain_that_just_reaches_the_axis_is_refused() {
    // R = r = 2: rho = 0 at v = pi.
    let build = |v: ParameterRange| check_default(2.0, 2.0, FULL, v);
    assert_eq!(reaches_axis(build(range(PI - 1.0, PI + 1.0))), Some(0.0));
    // The ends of the domain are near pi but do not reach it; the distance
    // is under the default tolerance of 1e-5.
    let near = reaches_axis(build(range(-3.139, 3.139))).unwrap();
    assert!(near > 0.0 && near < Tolerance::default().linear(), "{near}");
    assert_eq!(near, rho(2.0, 2.0, 3.139));
    // Far enough from pi: accepted.
    assert_eq!(build(range(-3.13, 3.13)), Ok(()));
    // A domain ending exactly at pi reaches it.
    assert_eq!(reaches_axis(build(range(0.0, PI))), Some(0.0));
}

#[test]
fn axis_rule_le_a_domain_shifted_by_whole_turns_decides_the_same() {
    let build = |v: ParameterRange| check_default(2.0, 2.0, FULL, v);
    // Around a multiple of 2 pi (outermost circle): accepted.
    assert_eq!(build(range(TAU - 1.0, TAU + 1.0)), Ok(()));
    assert_eq!(build(range(-TAU - 1.0, -TAU + 1.0)), Ok(()));
    // Around an odd multiple of pi (innermost circle): refused with 0.
    assert_eq!(
        reaches_axis(build(range(3.0 * PI - 1.0, 3.0 * PI + 1.0))),
        Some(0.0)
    );
    assert_eq!(reaches_axis(build(range(-PI - 1.0, -PI + 1.0))), Some(0.0));
    // Also at the other turn counts.
    for k in [-5.0_f64, -3.0, -1.0, 1.0, 3.0, 5.0, 7.0] {
        let d = reaches_axis(build(range(k * PI - 1.0, k * PI + 1.0)));
        assert_eq!(d, Some(0.0), "k {k}");
    }
    for k in [-4.0_f64, -2.0, 0.0, 2.0, 4.0, 6.0] {
        assert_eq!(build(range(k * PI - 1.0, k * PI + 1.0)), Ok(()), "k {k}");
    }
}

#[test]
fn axis_rule_le_a_domain_across_the_axis_gives_a_negative_distance() {
    // R = 1, r = 2, whole v: smallest rho is 1 - 2.
    assert_eq!(
        reaches_axis(check_default(1.0, 2.0, FULL, FULL)),
        Some(-1.0)
    );
    // v in [1.5, 2.5]: no multiple of pi inside, so the smaller end decides.
    let expected = 1.0 + 2.0 * 2.5_f64.cos();
    assert!(expected < 0.0);
    assert_eq!(
        reaches_axis(check_default(1.0, 2.0, FULL, range(1.5, 2.5))),
        Some(expected)
    );
}

#[test]
fn axis_rule_le_the_distance_is_the_smallest_over_the_domain() {
    // The smallest value is interior (v = pi) for a domain around it, and at
    // an end for one that does not contain it.
    assert_eq!(
        reaches_axis(check_default(1.0, 2.0, FULL, range(PI - 0.5, PI + 0.25))),
        Some(1.0 - 2.0)
    );
    let start = 2.0;
    assert_eq!(
        reaches_axis(check_default(1.0, 2.0, FULL, range(start, 3.0))),
        Some(rho(1.0, 2.0, 3.0))
    );
}

// ------------------------------------------------------- rules 3 and 6

#[test]
fn extent_rule_lt_each_radius_exactly_at_the_tolerance_is_accepted() {
    let linear = Tolerance::default().linear();
    let outer = range(-1.0, 1.0);
    // Major radius.
    assert_eq!(check_default(linear, 1.0, FULL, outer), Ok(()));
    assert_eq!(
        extent_below(check_default(linear.next_down(), 1.0, FULL, outer)),
        Some(linear.next_down())
    );
    assert_eq!(check_default(linear.next_up(), 1.0, FULL, outer), Ok(()));
    // Minor radius.
    assert_eq!(check_default(1.0, linear, FULL, FULL), Ok(()));
    assert_eq!(
        extent_below(check_default(1.0, linear.next_down(), FULL, FULL)),
        Some(linear.next_down())
    );
    assert_eq!(check_default(1.0, linear.next_up(), FULL, FULL), Ok(()));
}

#[test]
fn extent_rule_lt_radius_threshold_follows_the_tolerance_given() {
    let (extent, tolerance, long_enough) = custom_tolerance_cases()[0];
    assert!(!long_enough);
    assert!(is_extent_error(check_new(
        extent,
        0.5 * extent,
        FULL,
        FULL,
        tolerance
    )));
    assert!(is_extent_error(check_new(
        1.0, extent, FULL, FULL, tolerance
    )));
    let (extent, tolerance, long_enough) = custom_tolerance_cases()[1];
    assert!(long_enough);
    assert_eq!(
        check_new(extent, 0.5 * extent, FULL, FULL, tolerance),
        Ok(())
    );
    assert_eq!(check_new(1.0, extent, FULL, FULL, tolerance), Ok(()));
}

#[test]
fn extent_rule_lt_the_u_arc_at_the_tolerance() {
    // R = 6, r = 2, whole v: max rho = 8, arc = 8 * 0.125 = 1 exactly.
    let u = range(0.0, 0.125);
    let build = |linear: f64| check_new(6.0, 2.0, u, FULL, tolerance_with_linear(linear));
    assert_eq!(build(1.0_f64.next_down()), Ok(()));
    assert_eq!(build(1.0), Ok(()));
    assert_eq!(extent_below(build(1.0_f64.next_up())), Some(1.0));
}

#[test]
fn extent_rule_lt_the_u_arc_is_measured_at_the_largest_rho_inside_the_domain() {
    // Maximum in the interior of the v domain: v in [-0.5, 0.5] contains 0,
    // where rho = 6 + 2 = 8, so the arc is 1.
    let u = range(0.0, 0.125);
    let interior = range(-0.5, 0.5);
    let build = |linear: f64| check_new(6.0, 2.0, u, interior, tolerance_with_linear(linear));
    assert_eq!(build(1.0), Ok(()));
    assert_eq!(extent_below(build(1.0_f64.next_up())), Some(1.0));
    // Had it been measured at an end of v, rho(0.5) < 8 would give less.
    assert!(rho(6.0, 2.0, 0.5) * 0.125 < 1.0);
}

#[test]
fn extent_rule_lt_the_u_arc_at_the_largest_rho_at_an_end_of_the_domain() {
    // The maximum is at the start of v in [pi/2, pi], and at the end of
    // v in [-pi, -pi/2]; cos is evaluated at run time.
    let u = range(0.0, 0.125);
    for v in [range(FRAC_PI_2, PI), range(-PI, -FRAC_PI_2)] {
        let top = if v.start() < 0.0 { v.end() } else { v.start() };
        let arc = rho(6.0, 2.0, top) * u.length();
        assert!(arc < 1.0 && arc > 0.5, "{arc}");
        let build = |linear: f64| check_new(6.0, 2.0, u, v, tolerance_with_linear(linear));
        assert_eq!(build(arc.next_down()), Ok(()), "{v:?}");
        assert_eq!(build(arc), Ok(()), "{v:?}");
        assert_eq!(extent_below(build(arc.next_up())), Some(arc), "{v:?}");
    }
}

#[test]
fn extent_rule_lt_the_v_arc_is_the_minor_radius_times_its_length() {
    // R = 6, r = 2, v in [0, 0.5]: arc = 2 * 0.5 = 1 exactly.
    let v = range(0.0, 0.5);
    let build = |linear: f64| check_new(6.0, 2.0, FULL, v, tolerance_with_linear(linear));
    assert_eq!(build(1.0_f64.next_down()), Ok(()));
    assert_eq!(build(1.0), Ok(()));
    assert_eq!(extent_below(build(1.0_f64.next_up())), Some(1.0));
}

#[test]
fn extent_rule_lt_the_v_arc_is_not_measured_at_the_major_radius() {
    // A narrow v strip with a tiny major radius: r * len is long enough
    // even though R * len is not.
    let v = range(0.0, 1e-3);
    let (major, minor) = (1e-4, 20.0);
    assert!(major * v.length() < Tolerance::default().linear());
    assert!(minor * v.length() > Tolerance::default().linear());
    assert_eq!(check_default(major, minor, FULL, v), Ok(()));
}

// ---------------------------------------------------------------- rule 1

#[test]
fn rejects_negative_and_non_finite_radii_but_not_zero() {
    for radius in invalid_radii() {
        for (major, minor) in [(radius, 1.0), (3.0, radius)] {
            match check_default(major, minor, FULL, range(0.0, 1.0)) {
                Err(GeometryError::InvalidRadius { radius: got }) => {
                    assert!(got == radius || (got.is_nan() && radius.is_nan()));
                }
                other => panic!("{major} {minor}: {other:?}"),
            }
        }
    }
    // Zero of either sign passes rule 1 and fails rule 3 instead.
    for zero in [0.0, -0.0] {
        assert_eq!(
            extent_below(check_default(zero, 1.0, FULL, range(0.0, 1.0))),
            Some(0.0)
        );
        assert_eq!(
            extent_below(check_default(3.0, zero, FULL, range(0.0, 1.0))),
            Some(0.0)
        );
    }
}

// ---------------------------------------------------------------- rule 2

#[test]
fn covers_at_most_one_turn_in_u() {
    assert_turn_limit(|u| check_default(3.0, 1.0, u, range(0.0, 1.0)));
}

#[test]
fn covers_at_most_one_turn_in_v() {
    // R > r, so every full turn of v keeps off the axis.
    assert_turn_limit(|v| check_default(3.0, 1.0, FULL, v));
}

#[test]
fn angles_are_bounded_as_for_a_circle_in_u_and_v() {
    let max = ParameterRange::MAX_ANGLE;
    let u = |u: ParameterRange| check_default(3.0, 1.0, u, range(0.0, 1.0));
    let v = |v: ParameterRange| check_default(3.0, 1.0, FULL, v);
    let builders: [&dyn Fn(ParameterRange) -> Result<(), GeometryError>; 2] = [&u, &v];
    for build in builders {
        assert_eq!(build(range(max - 1.0, max)), Ok(()));
        assert_eq!(build(range(-max, 1.0 - max)), Ok(()));
        for domain in [
            range(max - 1.0, max.next_up()),
            range((-max).next_down(), 1.0 - max),
        ] {
            assert_eq!(
                build(domain),
                Err(GeometryError::AngleOutOfRange { domain })
            );
        }
    }
}

// ----------------------------------------------------------- error order

#[test]
fn error_order_radius_before_angle() {
    let long = range(0.0, 7.0);
    // The angle fault alone.
    assert_eq!(
        check_default(3.0, 1.0, long, range(0.0, 1.0)),
        Err(GeometryError::ExceedsFullTurn { domain: long })
    );
    // With an invalid radius as well, the radius is reported.
    assert!(matches!(
        check_default(f64::NAN, 1.0, long, range(0.0, 1.0)),
        Err(GeometryError::InvalidRadius { .. })
    ));
    assert_eq!(
        check_default(3.0, -1.0, long, range(0.0, 1.0)),
        Err(GeometryError::InvalidRadius { radius: -1.0 })
    );
}

#[test]
fn error_order_major_before_minor() {
    // Rule 1.
    assert_eq!(
        check_default(3.0, -1.0, FULL, FULL),
        Err(GeometryError::InvalidRadius { radius: -1.0 })
    );
    assert_eq!(
        check_default(-2.0, -1.0, FULL, FULL),
        Err(GeometryError::InvalidRadius { radius: -2.0 })
    );
    // Rule 3: two different extents, so the one reported says which.
    let linear = Tolerance::default().linear();
    let short = linear.next_down();
    assert_eq!(extent_below(check_default(1.0, 0.0, FULL, FULL)), Some(0.0));
    assert_eq!(
        extent_below(check_default(short, 0.0, FULL, FULL)),
        Some(short)
    );
}

#[test]
fn error_order_u_before_v() {
    let long = range(0.0, 7.0);
    let longer = range(0.0, 8.0);
    assert_eq!(
        check_default(3.0, 1.0, FULL, longer),
        Err(GeometryError::ExceedsFullTurn { domain: longer })
    );
    assert_eq!(
        check_default(3.0, 1.0, long, longer),
        Err(GeometryError::ExceedsFullTurn { domain: long })
    );
    // The same for the angle bound.
    let far = range(
        ParameterRange::MAX_ANGLE,
        ParameterRange::MAX_ANGLE.next_up(),
    );
    let far_down = range(
        (-ParameterRange::MAX_ANGLE).next_down(),
        -ParameterRange::MAX_ANGLE + 1.0,
    );
    assert_eq!(
        check_default(3.0, 1.0, FULL, far_down),
        Err(GeometryError::AngleOutOfRange { domain: far_down })
    );
    assert_eq!(
        check_default(3.0, 1.0, far, far_down),
        Err(GeometryError::AngleOutOfRange { domain: far })
    );
}

#[test]
fn error_order_angle_bound_before_turn() {
    let long = range(0.0, 7.0);
    let both = range(-9000.0, 9000.0);
    for (u, v) in [(long, FULL), (FULL, long)] {
        assert_eq!(
            check_default(3.0, 1.0, u, v),
            Err(GeometryError::ExceedsFullTurn { domain: long })
        );
    }
    // A range past the bound and longer than a turn is reported as the bound.
    assert_eq!(
        check_default(3.0, 1.0, both, FULL),
        Err(GeometryError::AngleOutOfRange { domain: both })
    );
    assert_eq!(
        check_default(3.0, 1.0, FULL, both),
        Err(GeometryError::AngleOutOfRange { domain: both })
    );
}

#[test]
fn error_order_angles_before_a_zero_radius() {
    let long = range(0.0, 7.0);
    // The zero radius alone.
    assert_eq!(extent_below(check_default(0.0, 1.0, FULL, FULL)), Some(0.0));
    assert_eq!(extent_below(check_default(3.0, 0.0, FULL, FULL)), Some(0.0));
    // With a bad angle as well.
    for (major, minor) in [(0.0, 1.0), (3.0, 0.0)] {
        assert_eq!(
            check_default(major, minor, long, FULL),
            Err(GeometryError::ExceedsFullTurn { domain: long })
        );
        assert_eq!(
            check_default(major, minor, FULL, long),
            Err(GeometryError::ExceedsFullTurn { domain: long })
        );
    }
}

#[test]
fn error_order_radii_extent_before_overflow() {
    // A radius under the tolerance is reported before the sum overflows.
    assert_eq!(
        extent_below(check_default(0.0, f64::MAX, FULL, FULL)),
        Some(0.0)
    );
    // With both radii long enough the sum overflows.
    assert_eq!(
        check_default(f64::MAX, f64::MAX, FULL, FULL),
        Err(GeometryError::Overflow)
    );
}

#[test]
fn error_order_overflow_before_the_axis() {
    // The axis refusal alone for equal radii, whole torus: distance 0.
    assert_eq!(reaches_axis(check_default(1.0, 1.0, FULL, FULL)), Some(0.0));
    // The same shape at MAX is an overflow first, not an axis refusal.
    assert_eq!(
        check_default(f64::MAX, f64::MAX, FULL, FULL),
        Err(GeometryError::Overflow)
    );
    // Just under the overflow, MAX / 2 each: the sum is finite and the
    // axis rule fires.
    let half = f64::MAX / 2.0;
    assert_eq!(
        reaches_axis(check_default(half, half, FULL, FULL)),
        Some(0.0)
    );
}

#[test]
fn error_order_axis_before_the_u_arc() {
    let tiny_u = range(0.0, 1e-7);
    // The u arc alone: max rho = 4, arc = 4 * 1e-7 < 1e-5.
    assert_eq!(
        extent_below(check_default(3.0, 1.0, tiny_u, FULL)),
        Some(4.0 * tiny_u.length())
    );
    // The axis as well: R = r, and the axis is reported.
    assert_eq!(
        reaches_axis(check_default(1.0, 1.0, tiny_u, FULL)),
        Some(0.0)
    );
}

#[test]
fn error_order_axis_before_the_v_arc() {
    let tiny_v = range(PI - 1e-7, PI + 1e-7);
    // The v arc alone: r * len = 2e-7 under the tolerance.
    assert_eq!(
        extent_below(check_default(3.0, 1.0, FULL, tiny_v)),
        Some(1.0 * tiny_v.length())
    );
    // R = r reaches the axis at v = pi: the axis is reported.
    assert_eq!(
        reaches_axis(check_default(1.0, 1.0, FULL, tiny_v)),
        Some(0.0)
    );
}

#[test]
fn error_order_v_arc_before_the_u_arc() {
    let tiny_u = range(0.0, 1e-7);
    let tiny_v = range(0.0, 1e-6);
    // The u arc alone.
    assert_eq!(
        extent_below(check_default(3.0, 1.0, tiny_u, FULL)),
        Some(4.0 * tiny_u.length())
    );
    // Both arcs short: the v arc, r * len, is reported.
    assert_eq!(
        extent_below(check_default(3.0, 1.0, tiny_u, tiny_v)),
        Some(1.0 * tiny_v.length())
    );
}

// ------------------------------------------------------------ axis_distance

#[test]
fn axis_distance_answers_at_both_ends_of_the_v_domain() {
    // An outer patch with the tube wider than the ring: it stays off the axis.
    let (major, minor) = (1.0_f64, 2.0);
    let domain = range(-1.0, 1.0);
    let torus = Torus::new(
        world_frame(),
        major,
        minor,
        FULL,
        domain,
        Tolerance::default(),
    )
    .unwrap();
    for v in [domain.start(), domain.end(), 0.0] {
        assert_eq!(torus.axis_distance(v), Ok(rho(major, minor, v)), "{v}");
    }
}

#[test]
fn axis_distance_is_refused_just_outside_the_v_domain() {
    let domain = range(-1.0, 1.0);
    let torus = Torus::new(world_frame(), 1.0, 2.0, FULL, domain, Tolerance::default()).unwrap();
    for v in [
        domain.start().next_down(),
        domain.end().next_up(),
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        match torus.axis_distance(v) {
            Err(GeometryError::ParameterOutOfDomain {
                parameter,
                domain: d,
            }) => {
                assert!(parameter == v || (parameter.is_nan() && v.is_nan()));
                assert_eq!(d, domain);
            }
            other => panic!("{v}: {other:?}"),
        }
    }
}

#[test]
fn axis_distance_uses_the_documented_rounding_order() {
    let torus = Torus::new(world_frame(), 6.0, 2.0, FULL, FULL, Tolerance::default()).unwrap();
    for i in 0..=64 {
        let v = (TAU * f64::from(i) / 64.0).min(TAU);
        assert_eq!(
            torus.axis_distance(v).unwrap().to_bits(),
            rho(6.0, 2.0, v).to_bits(),
            "{v}"
        );
    }
}

// --------------------------------------------------------- the tolerance

#[test]
fn the_tolerance_passed_in_is_the_one_used() {
    // R - r = 0.4: above the default 1e-5, under 0.5.
    let (major, minor) = (2.0, 1.6);
    assert_eq!(check_default(major, minor, FULL, FULL), Ok(()));
    let distance = reaches_axis(check_new(
        major,
        minor,
        FULL,
        FULL,
        tolerance_with_linear(0.5),
    ))
    .expect("refused at 0.5");
    assert_eq!(distance, major - minor);
}
