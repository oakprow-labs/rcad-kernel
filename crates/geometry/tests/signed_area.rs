//! S8a-1: `SignedArea`, a signed (u, v) area with a bound on how far rounding
//! can have moved it. Behavioural tests for the public API only; the
//! threshold and range-end cases are in `signed_area_boundaries.rs`.
//!
//! Oracles: dyadic corners have an exact shoelace value, checked against hand
//! rational computations (`oracle/signed_area.py`, exact Fractions). For
//! corners that are not dyadic the tests use fixed-point corners
//! `m * 2^-42` (`m` an integer below 2^53, so each corner is exact in f64) and
//! compare against the exact shoelace sum in `i128`: no rounding anywhere in
//! the oracle.
//!
//! The decision rule (spec 1.1): `value > bound` is anticlockwise,
//! `-value > bound` is clockwise, everything else is `None`.

use rcad_geometry::{Point2, SignedArea, Winding};

const CCW: Option<Winding> = Some(Winding::CounterClockwise);
const CW: Option<Winding> = Some(Winding::Clockwise);

fn p(u: f64, v: f64) -> Point2 {
    Point2::new(u, v)
}

fn points(corners: &[(f64, f64)]) -> Vec<Point2> {
    corners.iter().map(|&(u, v)| p(u, v)).collect()
}

/// 2^e as an f64, for e in -1022..=1023.
fn pow2(e: i32) -> f64 {
    assert!((-1022..=1023).contains(&e));
    f64::from_bits(((e + 1023) as u64) << 52)
}

/// A small linear congruential generator, so the cases are fixed and the
/// test needs no crate.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self, below: u64) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 33) % below
    }

    /// An integer in `[-2^47, 2^47)`.
    fn fixed(&mut self) -> i64 {
        let hi = self.next(1 << 24) as i64;
        let lo = self.next(1 << 24) as i64;
        ((hi << 24) | lo) - (1 << 47)
    }
}

/// Fixed-point corners: `m * 2^-42`, exact in f64 (|m| < 2^53).
fn fixed_point(m: (i64, i64)) -> Point2 {
    p(m.0 as f64 * pow2(-42), m.1 as f64 * pow2(-42))
}

/// Twice the exact area of corners given as integers, in units of 2^-84:
/// the shoelace sum in `i128` (each cross product is below 2^97, and there
/// are at most a few dozen).
fn twice_area(corners: &[(i64, i64)]) -> i128 {
    let n = corners.len();
    (0..n)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % n]);
            a.0 as i128 * b.1 as i128 - a.1 as i128 * b.0 as i128
        })
        .sum()
}

/// `|value - exact|` in units of 2^-85, where `twice` is twice the exact area
/// in units of 2^-84 (so the exact area is `twice * 2^-85`). Scaling by a
/// power of two is exact; the cast truncates, an error below 1 unit, which the
/// caller allows.
fn error_units(area: SignedArea, twice: i128) -> f64 {
    let got = (area.value() * pow2(85)) as i128;
    (got - twice).abs() as f64
}

fn random_polygon(rng: &mut Lcg, thin: bool) -> Vec<(i64, i64)> {
    let n = 3 + rng.next(10) as usize;
    (0..n)
        .map(|_| {
            let (u, v) = (rng.fixed(), rng.fixed());
            // A thin polygon squeezes `v`, so its area is small next to its
            // permanent and the bound matters.
            (u, if thin { v >> 30 } else { v })
        })
        .collect()
}

/// `new` does no checks (spec 2.1), so it stores its arguments as given, sign
/// of the value included; `ZERO` is value 0 and bound 0.
#[test]
fn accessors_return_what_new_was_given() {
    let a = SignedArea::new(-3.5, 0.25);
    assert_eq!(a.value(), -3.5);
    assert_eq!(a.bound(), 0.25);
    assert_eq!(SignedArea::ZERO.value(), 0.0);
    assert_eq!(SignedArea::ZERO.bound(), 0.0);
}

// --- reversed: antisymmetry (spec 5.3) --------------------------------------

/// Negation is exact in f64, so the reversed value is the exact negation and
/// the rounding already in the value is unchanged: the bound stays as it is.
/// Reversing twice is the identity, bit for bit.
#[test]
fn reversing_negates_the_value_and_keeps_the_bound() {
    let a = SignedArea::new(7.0, 0.125).reversed();
    assert_eq!((a.value(), a.bound()), (-7.0, 0.125));
    assert_eq!(a.reversed(), SignedArea::new(7.0, 0.125));
}

/// Antisymmetry (spec 5.3) on a grid of values and bounds that includes
/// `value == bound` (1.0 and 1.0; 1e-9 and 1e-9) and zero: since the rule is
/// symmetric in the sign of the value and negation is exact, a certified
/// winding flips and a refusal stays a refusal.
#[test]
fn reversing_flips_a_certified_winding_and_keeps_a_refusal() {
    let values = [-1e3, -2.0, -1.0, -0.5, -1e-9, 0.0, 1e-9, 0.5, 1.0, 2.0, 1e3];
    let bounds = [0.0, 1e-9, 0.5, 1.0, 1e3];
    for value in values {
        for bound in bounds {
            let a = SignedArea::new(value, bound);
            let expected = match a.winding() {
                Some(Winding::CounterClockwise) => CW,
                Some(Winding::Clockwise) => CCW,
                None => None,
            };
            assert_eq!(a.reversed().winding(), expected, "{value} {bound}");
        }
    }
}

// --- plus -------------------------------------------------------------------

#[test]
fn plus_adds_values_and_never_shrinks_the_bound() {
    let (a, b) = (SignedArea::new(1.5, 0.25), SignedArea::new(-0.5, 0.125));
    let sum = a.plus(b);
    assert_eq!(sum.value(), 1.0);
    assert!(sum.bound() >= 0.25 + 0.125, "bound {}", sum.bound());
    // Spec 3: (a + b + u|value|)(1 + 2u), u = 2^-53; here rounding adds
    // nothing, so a factor of two over a + b is generous.
    assert!(sum.bound() <= 2.0 * (0.25 + 0.125), "bound {}", sum.bound());
}

/// f64 addition is commutative, and the bound formula is symmetric in `a` and
/// `b` with the same order of operations either way (spec 3), so the sums
/// are equal bit for bit. 0.1 + 0.2 is a sum that rounds, so the `u|value|`
/// term is exercised.
#[test]
fn plus_is_commutative_in_value_and_bound() {
    let (a, b) = (SignedArea::new(0.1, 1e-17), SignedArea::new(0.2, 3e-17));
    assert_eq!(a.plus(b), b.plus(a));
}

/// Adding `ZERO` is exact (x + 0 = x for every x but -0), so the value is
/// unchanged; the bound may grow by the formula's `(1 + 2u)` factor and
/// `u|value|` term, but never shrinks.
#[test]
fn plus_zero_keeps_the_value() {
    let a = SignedArea::new(-12.5, 1e-14);
    assert_eq!(a.plus(SignedArea::ZERO).value(), -12.5);
    assert!(a.plus(SignedArea::ZERO).bound() >= 1e-14);
}

/// The sum 0.1 + 0.2 rounds. TwoSum gives the rounding error exactly, so the
/// bound must cover it with no help from the inputs' own bounds. For
/// 1e16 + 1 the error is exactly 1 and u * |value| is 1.11: the margin is
/// thin there by design.
#[test]
fn plus_covers_its_own_rounding_error() {
    let pairs = [
        (0.1, 0.2),
        (1.0, 1e-17),
        (1e16, 1.0),
        (-0.3, 0.7),
        (1.0 / 3.0, 1.0 / 7.0),
    ];
    for (x, y) in pairs {
        let sum = SignedArea::new(x, 0.0).plus(SignedArea::new(y, 0.0));
        let s = x + y;
        let virtual_y = s - x;
        let error = (x - (s - virtual_y)) + (y - virtual_y); // Knuth's TwoSum
        assert_eq!(sum.value(), s, "{x} + {y}");
        assert!(
            error.abs() <= sum.bound(),
            "{x} + {y}: rounding error {error:e} exceeds bound {:e}",
            sum.bound()
        );
    }
}

/// Two equal and opposite areas cancel to exactly zero, and the result must
/// then be refused: a value of 0 never beats a bound.
#[test]
fn an_area_added_to_its_reverse_is_refused() {
    for value in [1e-300, 1.0, 1e300] {
        let a = SignedArea::new(value, value * 1e-16);
        let sum = a.plus(a.reversed());
        assert_eq!(sum.value(), 0.0);
        assert!(sum.bound() >= 2.0 * a.bound());
        assert_eq!(sum.winding(), None);
    }
}

// --- polygon ----------------------------------------------------------------

/// Spec 2.1: empty or one corner is `ZERO` exactly. Two corners make a
/// degenerate polygon there and back, whose cross products are all zero: an
/// area of exactly 0, refused.
#[test]
fn a_polygon_of_fewer_than_three_corners() {
    assert_eq!(SignedArea::polygon(&[]), SignedArea::ZERO);
    assert_eq!(SignedArea::polygon(&[p(3.0, 4.0)]), SignedArea::ZERO);
    let two = SignedArea::polygon(&[p(0.0, 0.0), p(1.0, 1.0)]);
    assert_eq!(two.value(), 0.0);
    assert_eq!(two.winding(), None);
}

/// Dyadic corners: every operation inside `polygon` is exact, so the value is
/// the exact area, bit for bit. Oracle: `oracle/signed_area.py` (shoelace in
/// Fractions; the script refuses a value f64 would have to round).
#[test]
fn polygon_areas_are_exact_on_dyadic_corners() {
    let cases: [(&str, Vec<Point2>, f64); 5] = [
        (
            "unit square",
            points(&[(0., 0.), (1., 0.), (1., 1.), (0., 1.)]),
            1.0,
        ),
        ("triangle 4 3", points(&[(0., 0.), (4., 0.), (0., 3.)]), 6.0),
        (
            "L shape",
            points(&[(0., 0.), (4., 0.), (4., 1.), (1., 1.), (1., 4.), (0., 4.)]),
            7.0,
        ),
        (
            "fractional rectangle",
            points(&[(0.5, 0.25), (2.5, 0.25), (2.5, 1.75), (0.5, 1.75)]),
            3.0,
        ),
        (
            // The corners of a loop of a line, a quarter arc and a line: each
            // piece contributes its two ends, so corners repeat.
            "repeated corners",
            points(&[(0., 0.), (1., 0.), (1., 0.), (0., 1.), (0., 1.), (0., 0.)]),
            0.5,
        ),
    ];
    for (name, corners, area) in cases {
        let got = SignedArea::polygon(&corners);
        assert_eq!(got.value(), area, "{name}");
        assert_eq!(got.winding(), CCW, "{name}");
        let mut reversed = corners.clone();
        reversed.reverse();
        let back = SignedArea::polygon(&reversed);
        assert_eq!(back.value(), -area, "{name} reversed");
        assert_eq!(back.winding(), CW, "{name} reversed");
        // Starting at any corner gives the same exact value.
        for start in 0..corners.len() {
            let mut turned = corners.clone();
            turned.rotate_left(start);
            assert_eq!(
                SignedArea::polygon(&turned).value(),
                area,
                "{name} start {start}"
            );
        }
    }
}

#[test]
fn zero_area_polygons_are_refused() {
    // Collinear.
    let line = SignedArea::polygon(&points(&[(0., 0.), (1., 0.), (2., 0.)]));
    assert_eq!(line.value(), 0.0);
    assert_eq!(line.winding(), None);
    // A bow tie: its two lobes cancel exactly (oracle BOW_TIE = 0).
    let bow = SignedArea::polygon(&points(&[(0., 0.), (2., 2.), (2., 0.), (0., 2.)]));
    assert_eq!(bow.value(), 0.0);
    assert_eq!(bow.winding(), None);
}

/// A sliver with exact area 2^-40 (oracle SLIVER_2_M40 = 9.094947017729282e-13):
/// the bound is relative to the sliver's own size (the permanent is about
/// 2 * 2^-40), so it is certified, not refused.
#[test]
fn a_thin_polygon_is_certified_when_the_bound_is_relative() {
    let w = pow2(-40);
    let sliver = SignedArea::polygon(&[p(0., 0.), p(1., 0.), p(1., w), p(0., w)]);
    assert_eq!(sliver.value(), w);
    assert!(sliver.bound() < 1e-3 * w, "bound {:e}", sliver.bound());
    assert_eq!(sliver.winding(), CCW);
}

/// Corners that are not dyadic. Oracle: the exact rational area of the f64
/// corners, rounded once to f64 (`oracle/signed_area.py`, NON_DYADIC). The
/// value may differ from it by rounding, which is what the bound is for. Half
/// an ulp of the oracle is added because the oracle itself was rounded.
#[test]
fn polygon_bound_covers_rounding_on_inexact_corners() {
    let cases: [(&str, Vec<Point2>, f64); 2] = [
        (
            "pentagon tenths",
            points(&[(0.1, 0.1), (3.7, 0.3), (3.3, 2.9), (0.2, 3.1), (-1.3, 1.7)]),
            11.56,
        ),
        (
            "long triangle",
            points(&[(0.1, 0.1), (1000000.3, 0.2), (0.7, 0.9)]),
            400000.05000000005,
        ),
    ];
    for (name, corners, oracle) in cases {
        let got = SignedArea::polygon(&corners);
        let slack = f64::EPSILON * oracle.abs() / 2.0;
        assert!(
            (got.value() - oracle).abs() <= got.bound() + slack,
            "{name}: value {} bound {:e} oracle {oracle}",
            got.value(),
            got.bound()
        );
        assert!(got.bound() > 0.0 && got.bound().is_finite(), "{name}");
        assert_eq!(got.winding(), CCW, "{name}");
    }
}

// --- properties (spec 5.3) --------------------------------------------------

/// Translation by 2^40: the corners relative to the first stay exact, so the
/// whole value, bound included, is unchanged bit for bit.
#[test]
fn translating_by_a_far_offset_changes_nothing() {
    let square = points(&[(0., 0.), (1., 0.), (1., 1.), (0., 1.)]);
    let far = pow2(40);
    let moved: Vec<_> = square.iter().map(|c| p(c.u + far, c.v - far)).collect();
    let (a, b) = (SignedArea::polygon(&square), SignedArea::polygon(&moved));
    assert_eq!(a.value().to_bits(), b.value().to_bits());
    assert_eq!(a.bound().to_bits(), b.bound().to_bits());
}

/// Scaling every coordinate by 2^k scales the exact area by 4^k exactly, so
/// the value does too, compared bitwise (the script asserts the exact area is
/// 4^k for each k).
#[test]
fn scaling_by_a_power_of_two_scales_the_value_by_its_square() {
    for k in (-400..=400).step_by(50) {
        let s = pow2(k);
        let square = points(&[(0., 0.), (s, 0.), (s, s), (0., s)]);
        let got = SignedArea::polygon(&square);
        assert_eq!(got.value().to_bits(), pow2(2 * k).to_bits(), "k = {k}");
        assert_eq!(got.winding(), CCW, "k = {k}");
        assert!(got.bound().is_finite() && got.bound() >= 0.0, "k = {k}");
    }
}
/// Tightness (spec 3): a unit square's bound is about 9e-16 by the derivation;
/// 1e-13 only stops it being absurdly loose.
#[test]
fn the_bound_on_a_unit_square_is_small() {
    let square = SignedArea::polygon(&points(&[(0., 0.), (1., 0.), (1., 1.), (0., 1.)]));
    assert!(square.bound() > 0.0, "a rounding bound is never zero here");
    assert!(square.bound() < 1e-13, "bound {:e}", square.bound());
}

// --- soundness against exact rationals ---------------------------------------

/// 600 seeded random polygons (self-intersecting ones included: soundness is
/// about the sum, not about simplicity), half of them thin. The exact area is
/// the `i128` shoelace sum of the fixed-point corners (units 2^-85). The value
/// is within the bound of it, and a certified winding is the sign of the exact
/// area.
#[test]
fn polygon_value_is_within_its_bound_of_the_exact_area() {
    let mut rng = Lcg(0x5EED_0801);
    let mut certified = 0;
    for case in 0..600 {
        let corners = random_polygon(&mut rng, case % 2 == 1);
        let pts: Vec<_> = corners.iter().map(|&m| fixed_point(m)).collect();
        let area = SignedArea::polygon(&pts);
        let twice = twice_area(&corners);
        assert!(
            area.bound().is_finite() && area.bound() >= 0.0,
            "{corners:?}"
        );
        // +1.0: the truncating cast in `error_units`.
        let allowed = area.bound() * pow2(85) + 1.0;
        assert!(
            error_units(area, twice) <= allowed,
            "{corners:?}: value {:e} bound {:e}",
            area.value(),
            area.bound()
        );
        match area.winding() {
            Some(Winding::CounterClockwise) => {
                assert!(twice > 0, "{corners:?}");
                certified += 1;
            }
            Some(Winding::Clockwise) => {
                assert!(twice < 0, "{corners:?}");
                certified += 1;
            }
            None => {}
        }
    }
    assert!(certified > 500, "only {certified} of 600 were certified");
}

/// Integer corners below 2^10: every product and sum is exact, so the value is
/// the exact half-sum and reversing the corners negates it bit for bit
/// (zero compared by value, since -0.0 and 0.0 differ in bits).
#[test]
fn reversing_integer_corners_negates_the_value_bitwise() {
    let mut rng = Lcg(0x5EED_0802);
    for _ in 0..300 {
        let n = 3 + rng.next(8) as usize;
        let corners: Vec<(i64, i64)> = (0..n)
            .map(|_| (rng.next(2048) as i64 - 1024, rng.next(2048) as i64 - 1024))
            .collect();
        let pts: Vec<_> = corners
            .iter()
            .map(|&(u, v)| p(u as f64, v as f64))
            .collect();
        let mut back = pts.clone();
        back.reverse();
        let (a, b) = (SignedArea::polygon(&pts), SignedArea::polygon(&back));
        let half = twice_area(&corners) as f64 / 2.0;
        assert_eq!(a.value(), half, "{corners:?}");
        assert_eq!(b.value(), -half, "{corners:?}");
        if half != 0.0 {
            assert_eq!(b.value().to_bits(), (-a.value()).to_bits(), "{corners:?}");
        }
        let flipped = match a.winding() {
            CCW => CW,
            CW => CCW,
            None => None,
        };
        assert_eq!(b.winding(), flipped, "{corners:?}");
    }
}

/// On corners that round, reversal changes the anchor of the differences, so
/// the values need only agree within the two bounds, and a certified winding
/// never reads the same way both times.
#[test]
fn reversing_random_corners_flips_the_winding_within_the_bounds() {
    let mut rng = Lcg(0x5EED_0803);
    for case in 0..300 {
        let corners = random_polygon(&mut rng, case % 2 == 1);
        let pts: Vec<_> = corners.iter().map(|&m| fixed_point(m)).collect();
        let mut back = pts.clone();
        back.reverse();
        let (a, b) = (SignedArea::polygon(&pts), SignedArea::polygon(&back));
        assert!(
            (a.value() + b.value()).abs() <= a.bound() + b.bound(),
            "{corners:?}"
        );
        match (a.winding(), b.winding()) {
            (CCW, w) => assert!(matches!(w, None | CW), "{corners:?}"),
            (CW, w) => assert!(matches!(w, None | CCW), "{corners:?}"),
            (None, _) => {}
        }
    }
}

/// Starting the corner list at a different corner is the same polygon. Where
/// the area is well above its bound (here: four times it), every rotation
/// certifies the same winding.
#[test]
fn rotating_the_start_corner_keeps_the_winding() {
    let mut rng = Lcg(0x5EED_0804);
    let mut checked = 0;
    for case in 0..300 {
        let corners = random_polygon(&mut rng, case % 3 == 0);
        let pts: Vec<_> = corners.iter().map(|&m| fixed_point(m)).collect();
        let base = SignedArea::polygon(&pts);
        if base.value().abs() <= 4.0 * base.bound() {
            continue;
        }
        let winding = base.winding();
        assert!(winding.is_some(), "{corners:?}");
        for start in 1..pts.len() {
            let mut turned = pts.clone();
            turned.rotate_left(start);
            let other = SignedArea::polygon(&turned);
            assert_eq!(other.winding(), winding, "{corners:?} start {start}");
            assert!(
                (other.value() - base.value()).abs() <= other.bound() + base.bound(),
                "{corners:?} start {start}"
            );
        }
        checked += 1;
    }
    assert!(
        checked > 200,
        "only {checked} polygons were far from the threshold"
    );
}

/// Swapping u and v mirrors the polygon: the value is negated within the
/// bounds, and a polygon far from the threshold changes winding.
#[test]
fn swapping_u_and_v_flips_the_winding() {
    let mut rng = Lcg(0x5EED_0805);
    let mut checked = 0;
    for case in 0..300 {
        let corners = random_polygon(&mut rng, case % 3 == 0);
        let pts: Vec<_> = corners.iter().map(|&m| fixed_point(m)).collect();
        let mirrored: Vec<_> = pts.iter().map(|c| p(c.v, c.u)).collect();
        let (a, b) = (SignedArea::polygon(&pts), SignedArea::polygon(&mirrored));
        assert!(
            (a.value() + b.value()).abs() <= a.bound() + b.bound(),
            "{corners:?}"
        );
        if a.value().abs() > 4.0 * a.bound() && b.value().abs() > 4.0 * b.bound() {
            let flipped = if a.winding() == CCW { CW } else { CCW };
            assert_eq!(b.winding(), flipped, "{corners:?}");
            checked += 1;
        }
    }
    assert!(
        checked > 200,
        "only {checked} polygons were far from the threshold"
    );
}

/// An L shape (area 7) scaled by 2^k for k from -400 to 400 in steps of 50:
/// every product is a power-of-two multiple of an exact one, so the value is
/// `7 * 4^k` bit for bit (no underflow or overflow in this range) and the
/// winding stays.
#[test]
fn scaling_an_l_shape_scales_the_value_by_four_to_the_k() {
    let l = [(0., 0.), (4., 0.), (4., 1.), (1., 1.), (1., 4.), (0., 4.)];
    for k in (-400..=400).step_by(50) {
        let s = pow2(k);
        let scaled: Vec<_> = l.iter().map(|&(u, v)| p(u * s, v * s)).collect();
        let got = SignedArea::polygon(&scaled);
        assert_eq!(
            got.value().to_bits(),
            (7.0 * pow2(2 * k)).to_bits(),
            "k = {k}"
        );
        assert_eq!(got.winding(), CCW, "k = {k}");
        assert!(got.bound().is_finite() && got.bound() >= 0.0, "k = {k}");
        let mut back = scaled.clone();
        back.reverse();
        let rev = SignedArea::polygon(&back);
        assert_eq!(
            rev.value().to_bits(),
            (-7.0 * pow2(2 * k)).to_bits(),
            "k = {k}"
        );
        assert_eq!(rev.winding(), CW, "k = {k}");
    }
}

/// Translating by (2^40, -2^40): the differences from the first corner are
/// unchanged, so the winding is too, on 200 integer polygons, both ways round.
#[test]
fn a_far_translation_keeps_the_winding() {
    let mut rng = Lcg(0x5EED_0806);
    let far = pow2(40);
    for _ in 0..200 {
        let n = 3 + rng.next(8) as usize;
        let corners: Vec<(f64, f64)> = (0..n)
            .map(|_| {
                (
                    (rng.next(2048) as i64 - 1024) as f64,
                    (rng.next(2048) as i64 - 1024) as f64,
                )
            })
            .collect();
        let home = points(&corners);
        let moved: Vec<_> = corners.iter().map(|&(u, v)| p(u + far, v - far)).collect();
        let (a, b) = (SignedArea::polygon(&home), SignedArea::polygon(&moved));
        assert_eq!(a.winding(), b.winding(), "{corners:?}");
        assert_eq!(a.value().to_bits(), b.value().to_bits(), "{corners:?}");
    }
}

/// Reversing twice is the identity on a polygon's area, bit for bit.
#[test]
fn reversed_twice_is_the_same_area() {
    let mut rng = Lcg(0x5EED_0807);
    for _ in 0..100 {
        let corners = random_polygon(&mut rng, false);
        let pts: Vec<_> = corners.iter().map(|&m| fixed_point(m)).collect();
        let a = SignedArea::polygon(&pts);
        assert_eq!(a.reversed().reversed(), a, "{corners:?}");
        assert_eq!(a.reversed().bound().to_bits(), a.bound().to_bits());
    }
}

// --- plus ---------------------------------------------------------------------

/// `plus` never shrinks the bound below the sum of the two, and is
/// commutative in value and bound, on 300 seeded pairs of fixed-point areas.
#[test]
fn plus_keeps_both_bounds_and_commutes() {
    let mut rng = Lcg(0x5EED_0808);
    for _ in 0..300 {
        let a = SignedArea::new(
            rng.fixed() as f64 * pow2(-50),
            rng.next(1000) as f64 * pow2(-80),
        );
        let b = SignedArea::new(
            rng.fixed() as f64 * pow2(-50),
            rng.next(1000) as f64 * pow2(-80),
        );
        let (ab, ba) = (a.plus(b), b.plus(a));
        assert_eq!(ab.value().to_bits(), ba.value().to_bits());
        assert_eq!(ab.bound().to_bits(), ba.bound().to_bits());
        assert!(ab.bound() >= a.bound() + b.bound(), "{a:?} {b:?} {ab:?}");
    }
}

/// A long left-to-right sum of 2000 areas `m * 2^-60` (|m| < 2^47, so each is
/// exact and the exact total is an integer in units of 2^-60), each carrying
/// bound 2^-70. The rounded total is within the final bound of the exact one,
/// and the final bound is at least the sum of the 2000 inputs' bounds.
#[test]
fn a_long_sum_is_within_its_bound_of_the_exact_total() {
    let mut rng = Lcg(0x5EED_0809);
    let mut sum = SignedArea::ZERO;
    let mut exact: i128 = 0;
    for _ in 0..2000 {
        let m = rng.fixed();
        exact += m as i128;
        sum = sum.plus(SignedArea::new(m as f64 * pow2(-60), pow2(-70)));
    }
    assert!(sum.bound() >= 2000.0 * pow2(-70), "bound {:e}", sum.bound());
    let got = (sum.value() * pow2(60)) as i128;
    let error = (got - exact).abs() as f64 * pow2(-60);
    assert!(
        error <= sum.bound(),
        "error {error:e} bound {:e}",
        sum.bound()
    );
    assert!(
        sum.bound() < 1e-6,
        "bound {:e} is absurdly loose",
        sum.bound()
    );
}

// --- tightness ------------------------------------------------------------------

/// A slot with radius 1 and straight sides 2 long, as its polygon: each arc
/// contributes its two ends, so the corners repeat. Area exactly 4 (the arcs'
/// own area is for `chord_area`), and the bound is far below 1e-12.
#[test]
fn the_bound_on_a_unit_slot_polygon_is_small() {
    let slot = SignedArea::polygon(&points(&[
        (0., -1.),
        (2., -1.),
        (2., -1.),
        (2., 1.),
        (2., 1.),
        (0., 1.),
        (0., 1.),
        (0., -1.),
    ]));
    assert_eq!(slot.value(), 4.0);
    assert!(
        slot.bound() > 0.0 && slot.bound() < 1e-12,
        "bound {:e}",
        slot.bound()
    );
}

// --- agreement with the exact rule (spec 5.3) -------------------------------

/// Sixteen directions in increasing angle. Scaling one by a positive integer
/// keeps its angle, so a polygon through scaled directions taken in this
/// order is simple, strictly star-shaped about the origin and anticlockwise
/// as long as the four axis directions are all in.
#[rustfmt::skip]
const DIRECTIONS: [(i64, i64); 16] = [
    (1, 0), (2, 1), (1, 1), (1, 2), (0, 1), (-1, 2), (-1, 1), (-2, 1),
    (-1, 0), (-2, -1), (-1, -1), (-1, -2), (0, -1), (1, -2), (1, -1), (2, -1),
];

/// The exact rule the straight loops use, written here from its definition:
/// the turn at the lowest corner (lowest v, then lowest u), between the
/// nearest different corners before and after it, as the sign of an integer
/// cross product in `i128`. Positive is anticlockwise.
fn lowest_corner_winding(corners: &[(i64, i64)]) -> Winding {
    let n = corners.len();
    let key = |i: usize| (corners[i].1, corners[i].0);
    let low = (0..n).min_by_key(|&i| key(i)).unwrap();
    let different = |step: isize| {
        let mut j = low as isize;
        loop {
            j = (j + step).rem_euclid(n as isize);
            if corners[j as usize] != corners[low] {
                return corners[j as usize];
            }
        }
    };
    let (prev, next) = (different(-1), different(1));
    let at = corners[low];
    let (a, b) = (
        (at.0 - prev.0, at.1 - prev.1),
        (next.0 - at.0, next.1 - at.1),
    );
    let cross = a.0 as i128 * b.1 as i128 - a.1 as i128 * b.0 as i128;
    assert!(
        cross != 0,
        "a star-shaped polygon turns at its lowest corner"
    );
    if cross > 0 {
        Winding::CounterClockwise
    } else {
        Winding::Clockwise
    }
}

/// `scale_bits`: each direction is scaled by `1 + below(2^scale_bits)`.
/// Returns the corners of a star-shaped polygon (anticlockwise).
fn star(rng: &mut Lcg, scale_bits: u32) -> Vec<(i64, i64)> {
    let mut corners = Vec::new();
    for (i, &(a, b)) in DIRECTIONS.iter().enumerate() {
        if i % 4 == 0 || rng.next(2) == 1 {
            let k = 1 + rng.next(1 << scale_bits) as i64;
            corners.push((a * k, b * k));
        }
    }
    corners
}

/// 400 seeded star-shaped polygons with small integer corners, each both
/// ways: the certified winding is the exact rule's, and the value is the
/// integer shoelace sum over two, exactly.
#[test]
fn polygon_agrees_with_the_exact_rule_on_simple_polygons() {
    let mut rng = Lcg(0x5EED_0008);
    let mut checked = 0;
    for _ in 0..400 {
        let corners = star(&mut rng, 6);
        let twice = twice_area(&corners);
        assert!(twice > 0, "the generator makes anticlockwise polygons");
        for reversed in [false, true] {
            let mut order = corners.clone();
            if reversed {
                order.reverse();
            }
            let pts: Vec<_> = order.iter().map(|&(u, v)| p(u as f64, v as f64)).collect();
            let area = SignedArea::polygon(&pts);
            let exact = lowest_corner_winding(&order);
            assert_eq!(area.winding(), Some(exact), "{order:?}");
            let signed_twice = if reversed { -twice } else { twice };
            assert_eq!(area.value(), signed_twice as f64 / 2.0, "{order:?}");
            checked += 1;
        }
    }
    assert_eq!(checked, 800);
}

/// The same with corners up to 2^35 (areas up to 2^70, so the value rounds):
/// the certified winding is still the exact rule's, and the value is within
/// the bound of the exact half-sum.
#[test]
fn polygon_agrees_with_the_exact_rule_on_large_simple_polygons() {
    let mut rng = Lcg(0x5EED_0009);
    for _ in 0..400 {
        let corners = star(&mut rng, 34);
        let twice = twice_area(&corners);
        for reversed in [false, true] {
            let mut order = corners.clone();
            if reversed {
                order.reverse();
            }
            let pts: Vec<_> = order.iter().map(|&(u, v)| p(u as f64, v as f64)).collect();
            let area = SignedArea::polygon(&pts);
            let exact = lowest_corner_winding(&order);
            if let Some(w) = area.winding() {
                assert_eq!(w, exact, "{order:?}");
            }
            // A star-shaped polygon is far above its bound: it must certify.
            assert!(area.winding().is_some(), "{order:?}: {area:?}");
            let half = (if reversed { -twice } else { twice }) / 2;
            let got = area.value() as i128;
            assert!(
                (got - half).abs() as f64 <= area.bound() + 1.0,
                "{order:?}: value {:e} bound {:e}",
                area.value(),
                area.bound()
            );
        }
    }
}
