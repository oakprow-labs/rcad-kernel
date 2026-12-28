//! Angular parameters are bounded by `ParameterRange::MAX_ANGLE`. Far beyond
//! it `start + TAU` rounds by more than the angular tolerance, so the
//! full-turn check could pass a domain longer than a turn.

use super::{range, world_frame};
use numeric::Tolerance;
use rcad_geometry::{
    Circle, Circle2, Cylinder, Ellipse, Ellipse2, GeometryError, ParameterRange, Point2, Vector2,
    Winding,
};

const MAX: f64 = ParameterRange::MAX_ANGLE;

/// Builds each shape that takes an angular domain.
fn builds(domain: ParameterRange) -> [Result<(), GeometryError>; 5] {
    let t = Tolerance::default();
    let circle = Circle::new(world_frame(), 1.0, domain, t).map(|_| ());
    let ellipse = Ellipse::new(world_frame(), 2.0, 1.0, domain, t).map(|_| ());
    let cylinder = Cylinder::new(world_frame(), 1.0, domain, range(0.0, 1.0), t).map(|_| ());
    let pcurve = Circle2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(1.0, 0.0),
        Winding::CounterClockwise,
        domain,
    )
    .map(|_| ());
    let ellipse_pcurve = Ellipse2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(2.0, 0.0),
        Vector2::new(0.0, 1.0),
        domain,
        t,
    )
    .map(|_| ());
    [circle, ellipse, cylinder, pcurve, ellipse_pcurve]
}

#[test]
fn the_bound_is_a_power_of_two_well_above_any_real_angle() {
    assert_eq!(MAX, 8192.0);
}

#[test]
fn angles_up_to_the_bound_are_accepted() {
    for domain in [range(MAX - 1.0, MAX), range(-MAX, 1.0 - MAX)] {
        assert_eq!(builds(domain), [Ok(()); 5], "{domain:?}");
    }
}

#[test]
fn angles_just_past_the_bound_are_rejected() {
    for domain in [
        range(MAX - 1.0, MAX.next_up()),
        range((-MAX).next_down(), 1.0 - MAX),
    ] {
        let refused = Err(GeometryError::AngleOutOfRange { domain });
        assert_eq!(builds(domain), [refused; 5], "{domain:?}");
    }
}

/// The stress-test case: at 3.6e16 the gap between floats is 8, so `start +
/// TAU` rounds to `start + 8` and the full-turn check let this through.
#[test]
fn a_domain_longer_than_a_turn_far_out_is_rejected() {
    let start = 3.6e16;
    let domain = range(start, start + 8.0);
    assert!(domain.length() > std::f64::consts::TAU);
    let refused = Err(GeometryError::AngleOutOfRange { domain });
    assert_eq!(builds(domain), [refused; 5]);
}

#[test]
fn the_message_names_the_domain_and_the_bound() {
    let domain = range(9000.0, 9001.0);
    let message = GeometryError::AngleOutOfRange { domain }.to_string();
    assert!(
        message.contains("9000") && message.contains("9001"),
        "{message}"
    );
    assert!(message.contains("8192"), "{message}");
}
