//! Boundary tests for `Sphere::new`. Every threshold is tried at its value,
//! one float under and one float over.
//!
//! The extent rules are `<`: an extent equal to the linear tolerance is
//! accepted. The ring rule, that the widest circle on the face is wider than
//! the tolerance, is `<=` on the radius, as for a cone apex: the normal is
//! undefined at `R * cos(v) <= linear`.
//!
//! Latitude thresholds are the floats either side of `FRAC_PI_2`; no `acos`
//! result is written as a literal, since it would depend on the platform's
//! libm.

use super::{assert_turn_limit, custom_tolerance_cases, invalid_radii, range, world_frame};
use numeric::Tolerance;
use rcad_geometry::{GeometryError, ParameterRange, Sphere};
use std::f64::consts::{FRAC_PI_2, TAU};

const FULL: ParameterRange = ParameterRange::FULL_TURN;

fn tolerance_with_linear(linear: f64) -> Tolerance {
    Tolerance::new(linear, Tolerance::default().angular()).unwrap()
}

fn check_new(
    radius: f64,
    u: ParameterRange,
    v: ParameterRange,
    tolerance: Tolerance,
) -> Result<(), GeometryError> {
    Sphere::new(world_frame(), radius, u, v, tolerance).map(|_| ())
}

fn check_default(radius: f64, u: ParameterRange, v: ParameterRange) -> Result<(), GeometryError> {
    check_new(radius, u, v, Tolerance::default())
}

fn pole_to_pole() -> ParameterRange {
    range(-FRAC_PI_2, FRAC_PI_2)
}

fn extent_below(result: Result<(), GeometryError>) -> Option<f64> {
    match result {
        Err(GeometryError::ExtentBelowTolerance { extent }) => Some(extent),
        _ => None,
    }
}

#[test]
fn a_whole_sphere_and_its_parts_are_built() {
    assert_eq!(check_default(2.0, FULL, pole_to_pole()), Ok(()));
    assert_eq!(check_default(2.0, FULL, range(0.0, FRAC_PI_2)), Ok(()));
    assert_eq!(
        check_default(2.0, range(1.0, 2.0), range(-0.5, 0.5)),
        Ok(())
    );
}

#[test]
fn the_accessors_return_what_was_given() {
    let sphere = Sphere::new(
        world_frame(),
        2.5,
        FULL,
        pole_to_pole(),
        Tolerance::default(),
    )
    .unwrap();
    assert_eq!(*sphere.frame(), world_frame());
    assert_eq!(sphere.radius(), 2.5);
}

// ------------------------------------------------------------ latitude

#[test]
fn latitude_may_reach_each_pole_and_not_a_float_past_it() {
    assert_eq!(check_default(2.0, FULL, range(0.0, FRAC_PI_2)), Ok(()));
    assert_eq!(check_default(2.0, FULL, range(-FRAC_PI_2, 0.0)), Ok(()));
    let past = range(0.0, FRAC_PI_2.next_up());
    assert_eq!(
        check_default(2.0, FULL, past),
        Err(GeometryError::LatitudeOutOfRange { domain: past })
    );
    let before = range((-FRAC_PI_2).next_down(), 0.0);
    assert_eq!(
        check_default(2.0, FULL, before),
        Err(GeometryError::LatitudeOutOfRange { domain: before })
    );
    assert_eq!(
        check_default(2.0, FULL, range(0.0, FRAC_PI_2.next_down())),
        Ok(())
    );
    assert_eq!(
        check_default(2.0, FULL, range((-FRAC_PI_2).next_up(), 0.0)),
        Ok(())
    );
}

#[test]
fn a_latitude_far_past_a_pole_is_refused_by_name() {
    let domain = range(0.0, 3.0);
    assert_eq!(
        check_default(2.0, FULL, domain),
        Err(GeometryError::LatitudeOutOfRange { domain })
    );
    let domain = range(-100.0, 100.0);
    assert_eq!(
        check_default(2.0, FULL, domain),
        Err(GeometryError::LatitudeOutOfRange { domain })
    );
}

// ---------------------------------------------------------- the order

#[test]
fn a_bad_radius_is_reported_before_a_bad_domain() {
    let bad_u = range(0.0, TAU.next_up());
    let bad_v = range(0.0, 3.0);
    for radius in invalid_radii() {
        assert!(matches!(
            check_default(radius, bad_u, bad_v),
            Err(GeometryError::InvalidRadius { .. })
        ));
    }
}

#[test]
fn a_bad_longitude_is_reported_before_a_bad_latitude() {
    let bad_u = range(0.0, TAU.next_up());
    assert_eq!(
        check_default(2.0, bad_u, range(0.0, 3.0)),
        Err(GeometryError::ExceedsFullTurn { domain: bad_u })
    );
}

#[test]
fn a_bad_latitude_is_reported_before_a_short_extent() {
    let domain = range(0.0, 3.0);
    assert_eq!(
        check_new(1e-9, FULL, domain, Tolerance::default()),
        Err(GeometryError::LatitudeOutOfRange { domain })
    );
}

// ------------------------------------------------------------ longitude

#[test]
fn longitude_is_limited_to_a_full_turn() {
    assert_turn_limit(|u| check_default(2.0, u, pole_to_pole()));
}

// --------------------------------------------------------------- radius

#[test]
fn a_negative_or_non_finite_radius_is_invalid() {
    for radius in invalid_radii() {
        let result = check_default(radius, FULL, pole_to_pole());
        match result {
            Err(GeometryError::InvalidRadius { radius: got }) => {
                assert!(got == radius || (got.is_nan() && radius.is_nan()));
            }
            other => panic!("{radius}: {other:?}"),
        }
    }
}

#[test]
fn a_radius_of_zero_is_below_the_extent_tolerance_not_invalid() {
    assert_eq!(
        extent_below(check_default(0.0, FULL, pole_to_pole())),
        Some(0.0)
    );
    assert_eq!(
        extent_below(check_default(-0.0, FULL, pole_to_pole())),
        Some(-0.0)
    );
}

// --------------------------------------------------------------- extent

#[test]
fn the_latitude_arc_rule_lt_accepts_an_arc_equal_to_the_tolerance() {
    // R = 1, v in [0, 0.5]: the arc is 0.5 exactly. The widest circle, at
    // the equator, is 1 and is not what is being tried.
    let v = range(0.0, 0.5);
    let build = |linear: f64| check_new(1.0, FULL, v, tolerance_with_linear(linear));
    assert_eq!(build(0.5), Ok(()));
    assert_eq!(build(0.5_f64.next_down()), Ok(()));
    assert_eq!(extent_below(build(0.5_f64.next_up())), Some(0.5));
}

#[test]
fn the_longitude_arc_rule_lt_accepts_an_arc_equal_to_the_tolerance() {
    // R = 1, u in [0, 0.5], v across the equator: the widest circle is 1, so
    // the arc along it is 0.5 exactly.
    let u = range(0.0, 0.5);
    let build = |linear: f64| check_new(1.0, u, pole_to_pole(), tolerance_with_linear(linear));
    assert_eq!(build(0.5), Ok(()));
    assert_eq!(build(0.5_f64.next_down()), Ok(()));
    assert_eq!(extent_below(build(0.5_f64.next_up())), Some(0.5));
}

#[test]
fn custom_tolerances_decide_the_extent_rules() {
    for (extent, tolerance, long_enough) in custom_tolerance_cases() {
        let v = range(0.0, extent);
        let result = check_new(1.0, FULL, v, tolerance);
        assert_eq!(result.is_ok(), long_enough, "{extent}");
    }
}

// ----------------------------------------------------------- the rings

#[test]
fn a_domain_across_the_equator_is_as_wide_as_the_radius() {
    // The widest circle is the equator, R. Accepted at a tolerance just under
    // it; at it, the normal is undefined everywhere.
    let build = |linear: f64| check_new(2.0, FULL, pole_to_pole(), tolerance_with_linear(linear));
    assert_eq!(build(2.0_f64.next_down()), Ok(()));
    assert_eq!(extent_below(build(2.0)), Some(2.0));
    assert_eq!(extent_below(build(2.0_f64.next_up())), Some(2.0));
}

#[test]
fn a_northern_domain_is_as_wide_as_its_southern_end() {
    let (radius, v) = (10.0_f64, range(0.2, 1.5));
    let ring = radius * v.start().cos();
    let build = |linear: f64| check_new(radius, FULL, v, tolerance_with_linear(linear));
    assert_eq!(build(ring.next_down()), Ok(()));
    assert_eq!(extent_below(build(ring)), Some(ring));
    assert_eq!(extent_below(build(ring.next_up())), Some(ring));
}

#[test]
fn a_southern_domain_is_as_wide_as_its_northern_end() {
    let (radius, v) = (10.0_f64, range(-1.5, -0.2));
    let ring = radius * v.end().cos();
    let build = |linear: f64| check_new(radius, FULL, v, tolerance_with_linear(linear));
    assert_eq!(build(ring.next_down()), Ok(()));
    assert_eq!(extent_below(build(ring)), Some(ring));
}

#[test]
fn a_sphere_too_small_for_its_tolerance_is_refused() {
    // A sphere of radius 1e-5 at the default tolerance: R is not above it.
    let linear = Tolerance::default().linear();
    assert_eq!(
        extent_below(check_default(linear, FULL, pole_to_pole())),
        Some(linear)
    );
    assert_eq!(check_default(linear * 1.5, FULL, pole_to_pole()), Ok(()));
}

// ------------------------------------------------------------- overflow

#[test]
fn a_radius_whose_points_overflow_fails_with_overflow() {
    assert_eq!(
        check_default(f64::MAX, FULL, pole_to_pole()),
        Err(GeometryError::Overflow)
    );
    assert_eq!(check_default(1e300, FULL, pole_to_pole()), Ok(()));
}
