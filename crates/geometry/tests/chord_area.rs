//! S8a: `Circle2::chord_area` and `Ellipse2::chord_area`, the signed area
//! between an arc and its chord, positive where the arc bulges to the right of
//! the chord's direction of travel.

use numeric::Tolerance;
use rcad_geometry::{Circle2, Ellipse2, ParameterRange, Point2, Vector2, Winding};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}

fn circle(radius: f64, winding: Winding, domain: ParameterRange) -> Circle2 {
    Circle2::new(
        Point2::new(3.0, -1.0),
        Vector2::new(radius, 0.0),
        winding,
        domain,
    )
    .unwrap()
}

fn ellipse(start: Vector2, quarter: Vector2, domain: ParameterRange) -> Ellipse2 {
    Ellipse2::new(
        Point2::new(0.5, 0.25),
        start,
        quarter,
        domain,
        Tolerance::default(),
    )
    .unwrap()
}

fn close(found: f64, expected: f64, bound: f64) {
    assert!(
        (found - expected).abs() <= bound,
        "{found} against {expected}, bound {bound}"
    );
}

#[test]
fn a_half_disc_circle_has_the_area_of_half_a_disc() {
    let area = circle(2.0, Winding::CounterClockwise, range(0.0, PI)).chord_area();
    close(area.value(), 2.0 * PI, 1e-14);
    assert!(area.bound() > 0.0 && area.bound() < 1e-12);
}

#[test]
fn a_clockwise_arc_has_the_opposite_sign() {
    let up = circle(2.0, Winding::CounterClockwise, range(0.0, 1.0)).chord_area();
    let down = circle(2.0, Winding::Clockwise, range(0.0, 1.0)).chord_area();
    assert!(up.value() > 0.0);
    assert_eq!(down.value(), -up.value());
    assert_eq!(down.bound(), up.bound());
}

#[test]
fn a_quarter_arc_is_the_disc_quarter_less_its_triangle() {
    let r = 3.0;
    let area = circle(r, Winding::CounterClockwise, range(0.0, FRAC_PI_2)).chord_area();
    close(area.value(), r * r * (PI / 4.0 - 0.5), 1e-14);
}

#[test]
fn a_full_turn_is_the_whole_disc() {
    let area = circle(1.5, Winding::CounterClockwise, range(0.0, TAU)).chord_area();
    close(area.value(), PI * 1.5 * 1.5, 1e-13);
}

#[test]
fn the_domain_start_does_not_matter() {
    let a = circle(2.0, Winding::CounterClockwise, range(0.0, 1.0)).chord_area();
    let b = circle(2.0, Winding::CounterClockwise, range(2.0, 3.0)).chord_area();
    close(a.value(), b.value(), 1e-14);
}

#[test]
fn a_thin_arc_is_not_lost_to_cancellation() {
    // Delta - sin(Delta) is about Delta^3 / 6 = 1.67e-19 here.
    let area = circle(1.0, Winding::CounterClockwise, range(0.0, 1e-6)).chord_area();
    close(area.value(), 0.5 * 1e-18 / 6.0, 0.5e-18 / 6.0 * 0.5);
    assert!(area.bound() < 1e-15);
}

#[test]
fn an_ellipse_is_the_affine_image_of_a_circle() {
    let (a, b) = (3.0, 2.0);
    let area = ellipse(Vector2::new(a, 0.0), Vector2::new(0.0, b), range(0.0, PI)).chord_area();
    close(area.value(), a * b * PI / 2.0, 1e-13);
    let skew = ellipse(Vector2::new(a, 0.0), Vector2::new(1.0, b), range(0.0, PI)).chord_area();
    close(skew.value(), a * b * PI / 2.0, 1e-13);
}

#[test]
fn a_reversed_ellipse_has_the_opposite_sign() {
    let ccw = ellipse(
        Vector2::new(3.0, 0.0),
        Vector2::new(0.0, 2.0),
        range(0.0, 2.0),
    )
    .chord_area();
    let cw = ellipse(
        Vector2::new(3.0, 0.0),
        Vector2::new(0.0, -2.0),
        range(0.0, 2.0),
    )
    .chord_area();
    assert!(ccw.value() > 0.0);
    assert_eq!(cw.value(), -ccw.value());
}

#[test]
fn the_bound_grows_with_the_size_of_the_arc() {
    let small = circle(1.0, Winding::CounterClockwise, range(0.0, 2.0)).chord_area();
    let big = circle(1e6, Winding::CounterClockwise, range(0.0, 2.0)).chord_area();
    assert!(big.bound() > small.bound() * 1e11);
}

#[test]
fn an_arc_too_large_to_square_refuses_to_judge() {
    let area = circle(1e200, Winding::CounterClockwise, range(0.0, 2.0)).chord_area();
    assert_eq!(area.winding(), None);
}
