//! The model-size limit and the guard band as methods of `Tolerance`.
//!
//! Each is the `f64` product of a constant and the linear value, rounded to
//! nearest, as `max_entity_linear` is. Expected values are written out.

use rcad_numeric::Tolerance;

fn session(linear: f64) -> Tolerance {
    Tolerance::new(linear, 3.0e-9).unwrap()
}

#[test]
fn the_constants_are_the_design_documents() {
    assert_eq!(Tolerance::DYNAMIC_RANGE.to_bits(), 1e11_f64.to_bits());
    assert_eq!(Tolerance::GUARD_BAND.to_bits(), 100.0_f64.to_bits());
}

// 2^-17 times 1e11 is exact, 762939.453125; times 100 is 100 * 2^-17.
#[test]
fn a_power_of_two_gives_an_exact_product() {
    let t = session(2.0f64.powi(-17));
    assert_eq!(t.max_extent().to_bits(), 762939.453125_f64.to_bits());
    assert_eq!(t.guard_band().to_bits(), 0.000762939453125_f64.to_bits());
}

#[test]
fn a_whole_number_tolerance() {
    let t = session(1.0);
    assert_eq!(t.max_extent().to_bits(), 1e11_f64.to_bits());
    assert_eq!(t.guard_band().to_bits(), 100.0_f64.to_bits());
}

// The default 1e-5: the extent is the rounded product 1000000.0000000001,
// which topology's `transform` uses, and the band is exactly 1e-3.
#[test]
fn the_default_tolerance() {
    let t = Tolerance::default();
    assert_eq!(t.max_extent(), 1000000.0000000001);
    assert_eq!(t.guard_band(), 1e-3);
}

#[test]
fn the_angular_value_does_not_matter() {
    let a = Tolerance::new(1e-5, 1e-11).unwrap();
    let b = Tolerance::new(1e-5, 0.5).unwrap();
    assert_eq!(a.max_extent().to_bits(), b.max_extent().to_bits());
    assert_eq!(a.guard_band().to_bits(), b.guard_band().to_bits());
}

// A product that overflows is +inf, as for the growth limit.
#[test]
fn overflow_is_infinite() {
    let t = session(f64::MAX);
    assert_eq!(t.max_extent(), f64::INFINITY);
    assert_eq!(t.guard_band(), f64::INFINITY);
}
