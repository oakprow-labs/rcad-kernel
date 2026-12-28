//! S8rest parts 3 and 4: `NurbsCurve2::chord_area`, the signed area between a
//! spline and its end-to-end chord, as a sum over Bezier pieces plus the
//! polygon through the piece joints. Part 3 is the polynomial section (all
//! weights equal), part 4 the rational one. Thresholds and edge cases are in
//! `chord_area_boundaries.rs`.
//!
//! Sign convention (as for `Circle2::chord_area`): the path is the curve and
//! then the straight side back to its start. A curve that turns anticlockwise
//! about its chord has a positive area; a parabola that bulges up while it
//! runs left to right has a negative one.
//!
//! Oracles: Python scripts that were not preserved.
//! Polynomial rows are exact rationals from a power-basis Green integral done
//! in Fractions (splines are cut into Bezier pieces by Boehm insertion, also
//! in Fractions), a different route from the spec's Bernstein double sum.
//! Rational rows are closed forms of circle arcs, `r^2 / 2 * (theta - sin
//! theta)`, 80-digit Decimal. Each pasted value says which row of which
//! script it is, and is the exact value rounded once to f64.
//!
//! The rational rows build arcs with weights that f64 cannot hold exactly
//! (sqrt(1/2), 4/5, 8/17), so those splines are within about 1e-16 of the
//! ideal arc: each such row adds a slack, stated in the row.

use geometry::{Circle2, ParameterRange, Point2, SignedArea, Vector2, Winding};
use rcad_nurbs::{KnotVector, NurbsCurve2, NurbsError};
use std::f64::consts::{FRAC_PI_2, PI};

const EPS: f64 = f64::EPSILON;
const CCW: Option<Winding> = Some(Winding::CounterClockwise);
const CW: Option<Winding> = Some(Winding::Clockwise);

fn pts(raw: &[(f64, f64)]) -> Vec<Point2> {
    raw.iter().map(|&(u, v)| Point2::new(u, v)).collect()
}

/// Clamped knots with the given interior knots and multiplicities.
fn clamped(degree: usize, interior: &[(f64, usize)], end: f64) -> Vec<f64> {
    let mut knots = vec![0.0; degree + 1];
    for &(k, times) in interior {
        knots.extend(std::iter::repeat_n(k, times));
    }
    knots.extend(std::iter::repeat_n(end, degree + 1));
    knots
}

fn polynomial(degree: usize, knots: Vec<f64>, raw: &[(f64, f64)]) -> NurbsCurve2 {
    let points = pts(raw);
    let weights = vec![1.0; points.len()];
    NurbsCurve2::new(KnotVector::new(degree, knots).unwrap(), points, weights).unwrap()
}

fn rational(degree: usize, knots: Vec<f64>, raw: &[(f64, f64)], weights: &[f64]) -> NurbsCurve2 {
    NurbsCurve2::new(
        KnotVector::new(degree, knots).unwrap(),
        pts(raw),
        weights.to_vec(),
    )
    .unwrap()
}

/// `|value - oracle| <= bound + slack`: sound, with the oracle's own error
/// (half an ulp from rounding it once) plus any stated slack.
fn assert_sound(got: SignedArea, oracle: f64, slack: f64, what: &str) {
    let allowed = got.bound() + slack + EPS * oracle.abs() / 2.0;
    assert!(
        (got.value() - oracle).abs() <= allowed,
        "{what}: value {:e} bound {:e} oracle {oracle:e}",
        got.value(),
        got.bound()
    );
    assert!(got.bound().is_finite() && got.bound() >= 0.0, "{what}");
}

fn area(curve: &NurbsCurve2) -> SignedArea {
    curve.chord_area().unwrap()
}

fn pow2(e: i32) -> f64 {
    assert!((-1022..=1023).contains(&e));
    f64::from_bits(((e + 1023) as u64) << 52)
}

// --- polynomial pieces: exact up to rounding (S8b-1) ------------------------

const ARCH: [(f64, f64); 3] = [(0., 0.), (1., 2.), (2., 0.)];
const HUMP: [(f64, f64); 4] = [(0., 0.), (0., 3.), (3., 3.), (3., 0.)];

/// (name, curve, oracle). Oracle names are those printed by
/// the oracle script, which was not preserved.
fn polynomial_rows() -> Vec<(&'static str, NurbsCurve2, f64)> {
    vec![
        // QUADRATIC_ARCH = -4/3: the parabola's segment is 2/3 of base * height.
        (
            "quadratic arch",
            polynomial(2, clamped(2, &[], 1.0), &ARCH),
            -1.3333333333333333,
        ),
        // CUBIC_HUMP = -27/5
        (
            "cubic hump",
            polynomial(3, clamped(3, &[], 1.0), &HUMP),
            -5.4,
        ),
        // QUARTIC_DYADIC = -6/5
        (
            "quartic",
            polynomial(
                4,
                clamped(4, &[], 1.0),
                &[(0., 0.), (1., 1.), (2., -0.5), (3., 1.), (4., 0.)],
            ),
            -1.2,
        ),
        // QUAD_TWO_PIECES = -16/3: knots 0 0 0 1 2 2 2, two Bezier pieces
        // joined at (2, 2).
        (
            "quadratic, two pieces",
            polynomial(
                2,
                clamped(2, &[(1.0, 1)], 2.0),
                &[(0., 0.), (1., 2.), (3., 2.), (4., 0.)],
            ),
            -5.333333333333333,
        ),
        // CUBIC_TWO_PIECES = -61/10: knots with a triple interior knot.
        (
            "cubic, two pieces, C0 joint",
            polynomial(
                3,
                clamped(3, &[(1.0, 3)], 2.0),
                &[
                    (0., 0.),
                    (0., 1.),
                    (1., 2.),
                    (2., 2.),
                    (3., 2.),
                    (4., 1.),
                    (4., 0.),
                ],
            ),
            -6.1,
        ),
    ]
}

#[test]
fn polynomial_chord_areas_match_the_exact_oracle() {
    for (name, curve, oracle) in polynomial_rows() {
        let got = area(&curve);
        assert_sound(got, oracle, 0.0, name);
        assert_eq!(got.winding(), CW, "{name}");
        // Dyadic control points: the result is accurate to a few ulps, not
        // only within the bound.
        assert!(
            (got.value() - oracle).abs() <= 16.0 * EPS * oracle.abs(),
            "{name}"
        );
    }
}

/// CUBIC_S is point-symmetric about (3/2, 0): its two lobes cancel exactly
/// (oracle 0). A bound that cannot tell it from zero must refuse it.
#[test]
fn an_s_shaped_cubic_cancels_to_a_refusal() {
    let s = polynomial(
        3,
        clamped(3, &[], 1.0),
        &[(0., 0.), (1., 3.), (2., -3.), (3., 0.)],
    );
    let got = area(&s);
    assert!(got.value().abs() <= got.bound(), "{got:?}");
    assert_eq!(got.winding(), None);
}

/// A degree-1 spline has no curved piece: it is a segment, which has no area
/// (oracle SEGMENT = 0), or a polyline, whose area is the polygon through its
/// joints (oracle POLYLINE_TRIANGLE = 2: legs 2 and 2, anticlockwise).
#[test]
fn degree_one_agrees_with_lines() {
    let segment = polynomial(1, clamped(1, &[], 1.0), &[(1., 1.), (4., 5.)]);
    let got = area(&segment);
    assert!(got.value().abs() <= got.bound(), "{got:?}");
    assert_eq!(got.winding(), None);

    let triangle = polynomial(
        1,
        clamped(1, &[(1.0, 1)], 2.0),
        &[(0., 0.), (2., 0.), (2., 2.)],
    );
    let got = area(&triangle);
    assert_sound(got, 2.0, 0.0, "polyline triangle");
    assert_eq!(got.winding(), CCW);
}

/// Reversing the curve reverses the path, so the area is negated: the two
/// values cancel to within their bounds. Oracle QUAD_TWO_PIECES_REVERSED
/// = +16/3.
#[test]
fn reversing_the_curve_negates_the_area() {
    let forward = polynomial(
        2,
        clamped(2, &[(1.0, 1)], 2.0),
        &[(0., 0.), (1., 2.), (3., 2.), (4., 0.)],
    );
    let back = polynomial(
        2,
        clamped(2, &[(1.0, 1)], 2.0),
        &[(4., 0.), (3., 2.), (1., 2.), (0., 0.)],
    );
    let (a, b) = (area(&forward), area(&back));
    assert!(
        (a.value() + b.value()).abs() <= a.bound() + b.bound(),
        "{a:?} {b:?}"
    );
    assert_sound(b, 5.333333333333333, 0.0, "reversed");
    assert_eq!(a.winding(), CW);
    assert_eq!(b.winding(), CCW);
}

/// Translation by 2^40: the pieces' control points relative to the first are
/// exact, so a single piece gives the same area bit for bit (oracle
/// CUBIC_HUMP_FAR = CUBIC_HUMP).
#[test]
fn a_far_offset_changes_nothing() {
    let far = pow2(40);
    let moved: Vec<_> = HUMP.iter().map(|&(u, v)| (u + far, v - far)).collect();
    let near = area(&polynomial(3, clamped(3, &[], 1.0), &HUMP));
    let away = area(&polynomial(3, clamped(3, &[], 1.0), &moved));
    assert_eq!(near.value().to_bits(), away.value().to_bits());
    assert_eq!(near.bound().to_bits(), away.bound().to_bits());
}

/// Scaling the control points by 2^k scales the area by 4^k, exactly for
/// polynomial pieces (every operation is a multiple of a power of two), so
/// the value matches bit for bit.
#[test]
fn scaling_the_curve_scales_the_value_by_its_square() {
    let unit = area(&polynomial(2, clamped(2, &[], 1.0), &ARCH)).value();
    for k in (-400..=400).step_by(50) {
        let s = pow2(k);
        let scaled: Vec<_> = ARCH.iter().map(|&(u, v)| (u * s, v * s)).collect();
        let got = area(&polynomial(2, clamped(2, &[], 1.0), &scaled));
        assert_eq!(
            got.value().to_bits(),
            (unit * pow2(2 * k)).to_bits(),
            "k = {k}"
        );
        assert_eq!(got.winding(), CW, "k = {k}");
    }
}

/// Control points of size 1e200 give an area of 1e400, which f64 cannot hold:
/// the spec's `Overflow` (Q8: provisional) rather than an infinite value.
#[test]
fn an_area_too_large_for_f64_is_an_overflow() {
    let big = polynomial(
        2,
        clamped(2, &[], 1.0),
        &[(0., 0.), (1e200, 2e200), (2e200, 0.)],
    );
    assert!(matches!(big.chord_area(), Err(NurbsError::Overflow)));
}

/// Equal weights are the polynomial case, whatever their size: the area is
/// that of the weights-one curve, to within the bounds.
#[test]
fn equal_weights_are_the_polynomial_case() {
    for weight in [1.0, 2.0, 0.25, 1024.0] {
        let curve = rational(2, clamped(2, &[], 1.0), &ARCH, &[weight; 3]);
        assert_sound(
            area(&curve),
            -1.3333333333333333,
            0.0,
            &format!("weight {weight}"),
        );
    }
}

/// A deterministic source of control points: a 64-bit linear congruential
/// generator, `s = s * 6364136223846793005 + 1442695040888963407 (mod 2^64)`,
/// a coordinate being `(s >> 34) - 2^29` over `2^29`: a dyadic number in
/// [-1, 1) with 30 bits. the oracle script (not preserved) repeated it exactly, so
/// the oracle sees the same points.
fn lcg_points(seed: u64, n: usize) -> Vec<(f64, f64)> {
    let mut s = seed;
    let mut next = move || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((s >> 34) as i64 - (1 << 29)) as f64 / (1u64 << 29) as f64
    };
    (0..n).map(|_| (next(), next())).collect()
}

/// The sign of an exact area, as `winding()` must report it when it reports
/// one: never the other way round.
fn never_wrong(got: SignedArea, oracle: f64, what: &str) {
    match got.winding() {
        None => {}
        Some(w) => assert_eq!(
            w,
            if oracle > 0.0 {
                Winding::CounterClockwise
            } else {
                Winding::Clockwise
            },
            "{what}: {got:?} oracle {oracle:e}"
        ),
    }
}

/// BEZIER_DEGREE_d for d = 1 to 25: the chord area of one Bezier piece with
/// d + 1 control points from `lcg_points(1000 + d, d + 1)`, exact rational
/// (oracle script not preserved, Green's integral in the power basis),
/// rounded once to f64. Entry `d - 1`.
const BEZIER_SWEEP: [f64; 25] = [
    0.0,
    -0.5761310736342881,
    0.38830977918551557,
    -0.4471192554339637,
    0.27119475670895443,
    -0.4431426657902635,
    0.10472492926846025,
    1.1752388610799653,
    -0.20941206719047536,
    0.3715216528481583,
    0.028537633691265628,
    0.17198717897639754,
    -0.25711232388306954,
    -0.11216556788816477,
    0.414117748775205,
    0.449011775118879,
    0.630483304664526,
    0.05986550212486323,
    -0.05090396905732492,
    0.2777543465109171,
    0.2630033899840416,
    0.13363082643399157,
    0.7621151085810015,
    -0.3272361088217565,
    -0.08123257701908629,
];

/// TIGHT_3: 30 degree-3 Bezier pieces, case `c` from `lcg_points(5000 + 100 * 3 + c, 4)`,
/// exact areas rounded once to f64 (oracle script not preserved).
const TIGHT_3: [f64; 30] = [
    0.10127690017011536,
    0.23469244342779616,
    0.4256032983634126,
    0.12288779055958875,
    -0.12857233413335073,
    -0.6948235457050465,
    -0.08193661859057388,
    -0.019071061875502737,
    -0.021741743642011844,
    0.19246538118724144,
    -0.20723311280262557,
    0.05304289366713973,
    0.0241982889683149,
    -0.7701269742463939,
    -0.16235179720098422,
    0.08533939064872234,
    0.06049077549266174,
    0.2825014025621384,
    0.53709306763598,
    0.17642768611661694,
    0.2937442912411839,
    0.10877657955022105,
    -0.20438561078086273,
    0.02386817175335379,
    -0.44968568122907,
    -0.15525347486683655,
    0.2267581006894081,
    -0.27417295893157245,
    -0.09094434863767976,
    0.22536773567942034,
];

/// TIGHT_7: 30 degree-7 Bezier pieces, case `c` from `lcg_points(5000 + 100 * 7 + c, 8)`,
/// exact areas rounded once to f64 (oracle script not preserved).
const TIGHT_7: [f64; 30] = [
    0.8820631262655594,
    0.35066289869958317,
    0.055577468278262494,
    0.06359450271416497,
    0.5409511237147526,
    -0.16857177912711388,
    -0.10720439824312132,
    -0.21515804766459748,
    -0.27302875013446964,
    0.13367694857062212,
    -0.0863083682552727,
    0.0024630722454715946,
    0.7600421583448569,
    -0.24573483253106843,
    0.05538415091669588,
    -0.19098594311512762,
    0.07903336956255576,
    0.058474835822413744,
    -0.5020396056128181,
    -0.2024710155670094,
    -0.03131543923848401,
    0.14083014917660247,
    1.0017283524659082,
    -0.16416076817654982,
    -0.03618799062120706,
    0.3238527173096211,
    0.1610308606570388,
    -0.6028849713677237,
    0.0922245798966967,
    -0.006132040287711516,
];

/// TIGHT_12: 30 degree-12 Bezier pieces, case `c` from `lcg_points(5000 + 100 * 12 + c, 13)`,
/// exact areas rounded once to f64 (oracle script not preserved).
const TIGHT_12: [f64; 30] = [
    0.43155665697761164,
    -0.7074051965370346,
    0.17134531048273635,
    0.12802280059662,
    -0.40954766219973926,
    -0.187709948816759,
    0.370738302899172,
    -0.5785717684591616,
    0.6897017350098187,
    0.12740703520675625,
    0.5823668213492774,
    0.3361688361341668,
    0.07931714981429767,
    0.3292910237796055,
    -0.04507491191260373,
    -0.020326041421818125,
    0.3511143916730562,
    -0.21830996296440017,
    0.17002204607101432,
    -0.089282725482847,
    -0.8186936734426158,
    0.17980038497190898,
    0.3272365670275177,
    0.06134976079973622,
    0.12107633504669452,
    0.2719005064423309,
    -0.04390932274000971,
    -0.2122608240181007,
    0.4125576600210298,
    0.044727327043181525,
];

/// TIGHT_25: 30 degree-25 Bezier pieces, case `c` from `lcg_points(5000 + 100 * 25 + c, 26)`,
/// exact areas rounded once to f64 (oracle script not preserved).
const TIGHT_25: [f64; 30] = [
    0.1962995982148605,
    0.46074877187062335,
    0.2022604555746116,
    0.11989327684280496,
    -0.07786656514911657,
    0.5424009990870882,
    0.3253621303775795,
    0.08745384646356956,
    -0.18442744622605609,
    -0.4762449230214837,
    -0.6771528731061162,
    0.14266222560111133,
    -0.4120871926420984,
    -0.5196942301446301,
    -0.10110502330947034,
    -0.26701637296689174,
    0.3735255559771768,
    0.4673570449364453,
    0.009786487603321428,
    0.5242464690661804,
    -0.3194860976585496,
    0.01017968868444146,
    0.8225038739348017,
    -0.13754154023674175,
    -0.017539756514009065,
    -0.2109892829248464,
    0.12835074858456355,
    -0.09691830642495776,
    0.17473905580588997,
    -0.36678776770698746,
];

/// Every degree from 1 to `MAX_DEGREE` (25), one Bezier piece each, with
/// random 30-bit control points: the value is within its bound of the exact
/// area; degree 1 is a segment, exactly 0; and the winding is decided and
/// right wherever the area is above 1e-6 (a bound above that on points of
/// size 1 would refuse ordinary curves).
#[test]
fn every_degree_up_to_the_maximum_matches_the_exact_oracle() {
    for degree in 1..=25 {
        let raw = lcg_points(1000 + degree as u64, degree + 1);
        let curve = polynomial(degree, clamped(degree, &[], 1.0), &raw);
        let oracle = BEZIER_SWEEP[degree - 1];
        let got = area(&curve);
        assert_sound(got, oracle, 0.0, &format!("degree {degree}"));
        never_wrong(got, oracle, &format!("degree {degree}"));
        if oracle.abs() > 1e-6 {
            assert!(got.winding().is_some(), "degree {degree}: {got:?}");
        }
    }
    // Degree 1: a segment has no area at all, not even rounding.
    let segment = area(&polynomial(1, clamped(1, &[], 1.0), &lcg_points(1001, 2)));
    assert_eq!(segment.value(), 0.0);
}

/// Splines with several spans: the oracle cuts them into Bezier pieces by
/// exact knot insertion. Cubic with simple interior knots 1, 2 (C2 joints);
/// cubic with an uneven knot at 1/2; quartic; quintic with a double interior
/// knot; quadratic with six spans. Control points from `lcg_points(seed, n)`.
#[test]
fn b_splines_with_several_spans_match_the_exact_oracle() {
    let rows: [(&str, usize, Vec<f64>, u64, f64); 5] = [
        // CUBIC_BSPLINE_C2
        (
            "cubic, C2 joints",
            3,
            clamped(3, &[(1.0, 1), (2.0, 1)], 3.0),
            2001,
            -0.16479701237560856,
        ),
        // CUBIC_BSPLINE_UNEVEN
        (
            "cubic, uneven knot",
            3,
            clamped(3, &[(0.5, 1), (2.0, 1)], 3.0),
            2002,
            -0.18242381370707314,
        ),
        // QUARTIC_BSPLINE
        (
            "quartic",
            4,
            clamped(4, &[(1.0, 1), (2.0, 1), (3.0, 1)], 4.0),
            2003,
            0.4072236171392269,
        ),
        // QUINTIC_BSPLINE_DOUBLE
        (
            "quintic, double knot",
            5,
            clamped(5, &[(1.0, 2), (2.0, 1)], 3.0),
            2004,
            -0.8259398874035931,
        ),
        // QUADRATIC_BSPLINE_MANY
        (
            "quadratic, six spans",
            2,
            clamped(
                2,
                &[(1.0, 1), (2.0, 1), (3.0, 1), (4.0, 1), (5.0, 1), (6.0, 1)],
                7.0,
            ),
            2005,
            0.06785164197266756,
        ),
    ];
    for (name, degree, knots, seed, oracle) in rows {
        let points = knots.len() - degree - 1;
        let curve = polynomial(degree, knots, &lcg_points(seed, points));
        let got = area(&curve);
        assert_sound(got, oracle, 0.0, name);
        never_wrong(got, oracle, name);
        assert!(got.winding().is_some(), "{name}: {got:?}");
    }
}

/// A polyline as a degree-1 spline has no curved piece: its area is the
/// polygon through its joints (POLYLINE_5 = 19/2: corners (0,0), (4,0), (4,3),
/// (1,3), (1,1), anticlockwise), exactly, as `SignedArea::polygon` of them.
#[test]
fn a_degree_one_spline_is_its_polygon() {
    let corners = [(0., 0.), (4., 0.), (4., 3.), (1., 3.), (1., 1.)];
    let curve = polynomial(
        1,
        clamped(1, &[(1.0, 1), (2.0, 1), (3.0, 1)], 4.0),
        &corners,
    );
    let got = area(&curve);
    assert_eq!(got.value(), 9.5);
    assert_eq!(got.winding(), CCW);
    let polygon = SignedArea::polygon(&pts(&corners));
    assert!(
        (got.value() - polygon.value()).abs() <= got.bound() + polygon.bound(),
        "{got:?} {polygon:?}"
    );
}

/// The whole curve is the polygon through the joints plus the pieces: two
/// cubic pieces with a C0 joint (knots 0 0 0 0 1 1 1 2 2 2 2), control points
/// `lcg_points(3001, 7)`; the joints are control points 0, 3 and 6. The
/// oracle values are TWO_PIECE_CUBIC (the whole) and its two pieces alone
/// ("piece 0 alone", "piece 1 alone"), so each side of the identity is
/// checked against exact values as well as against each other.
#[test]
fn the_whole_curve_is_the_joint_polygon_plus_its_pieces() {
    let raw = lcg_points(3001, 7);
    let whole = polynomial(3, clamped(3, &[(1.0, 3)], 2.0), &raw);
    let first = polynomial(3, clamped(3, &[], 1.0), &raw[..4]);
    let second = polynomial(3, clamped(3, &[], 1.0), &raw[3..]);
    let (w, a, b) = (area(&whole), area(&first), area(&second));
    assert_sound(w, 0.039186413538475455, 0.0, "whole");
    assert_sound(a, -0.22642657291921656, 0.0, "piece 0");
    assert_sound(b, -0.05005142024195845, 0.0, "piece 1");
    let joints = SignedArea::polygon(&pts(&[raw[0], raw[3], raw[6]]));
    let sum = joints.plus(a).plus(b);
    assert!(
        (w.value() - sum.value()).abs() <= w.bound() + sum.bound(),
        "{w:?} {sum:?}"
    );
}

/// The same identity on a B-spline with C2 joints, cut by `restrict` (which
/// rounds, so a slack of 4e-14: 16 u times the scale 4 of points of size 1
/// and a cubic's four terms, and then some). Joints at the knots, found by
/// `point_at`.
#[test]
fn a_restricted_b_spline_adds_up_over_its_spans() {
    let knots = clamped(3, &[(1.0, 1), (2.0, 1)], 3.0);
    let raw = lcg_points(2001, 6);
    let whole = polynomial(3, knots, &raw);
    let mut sum = SignedArea::ZERO;
    let mut joints = Vec::new();
    for span in 0..3 {
        let from = f64::from(span);
        let piece = whole
            .restrict(ParameterRange::new(from, from + 1.0).unwrap())
            .unwrap();
        joints.push(whole.point_at(from).unwrap());
        sum = sum.plus(area(&piece));
    }
    joints.push(whole.point_at(3.0).unwrap());
    let sum = SignedArea::polygon(&joints).plus(sum);
    let w = area(&whole);
    assert!(
        (w.value() - sum.value()).abs() <= w.bound() + sum.bound() + 4e-14,
        "{w:?} {sum:?}"
    );
}

/// Reversing a spline with many spans negates its area: the control points
/// reversed, the knots mapped `t -> T - t`. The values cancel to within the
/// bounds, and the reversed one is the negated oracle (CUBIC_BSPLINE_C2).
#[test]
fn reversing_a_b_spline_negates_the_area() {
    let raw = lcg_points(2001, 6);
    let forward = polynomial(3, clamped(3, &[(1.0, 1), (2.0, 1)], 3.0), &raw);
    let back_raw: Vec<_> = raw.iter().rev().copied().collect();
    let back = polynomial(3, clamped(3, &[(1.0, 1), (2.0, 1)], 3.0), &back_raw);
    let (a, b) = (area(&forward), area(&back));
    assert!(
        (a.value() + b.value()).abs() <= a.bound() + b.bound(),
        "{a:?} {b:?}"
    );
    assert_sound(b, 0.16479701237560856, 0.0, "reversed");
    assert_eq!(a.winding(), CW);
    assert_eq!(b.winding(), CCW);
}

/// Tightness (spec 4): the bound is a rigorous bound and also a near one. Over
/// 30 pieces of each of four degrees with 30-bit dyadic points (products need
/// 60 bits, so the arithmetic really rounds), the largest bound is at most
/// 2^6 times the largest measured error: a bound looser than that would
/// refuse thin loops it need not. The measured error is the distance from the
/// exact oracle (TIGHT_d), which is itself rounded once: that rounding is
/// added to the error. Every case is also sound.
#[test]
fn the_bound_is_within_2_to_the_6_of_the_measured_error() {
    let families: [(usize, &[f64; 30]); 4] = [
        (3, &TIGHT_3),
        (7, &TIGHT_7),
        (12, &TIGHT_12),
        (25, &TIGHT_25),
    ];
    for (degree, oracles) in families {
        let (mut worst_bound, mut worst_error) = (0.0_f64, 0.0_f64);
        for (case, &oracle) in oracles.iter().enumerate() {
            let raw = lcg_points(5000 + 100 * degree as u64 + case as u64, degree + 1);
            let got = area(&polynomial(degree, clamped(degree, &[], 1.0), &raw));
            let error = (got.value() - oracle).abs() + EPS * oracle.abs() / 2.0;
            assert!(
                error <= got.bound(),
                "degree {degree} case {case}: error {error:e} bound {:e}",
                got.bound()
            );
            worst_bound = worst_bound.max(got.bound());
            worst_error = worst_error.max(error);
        }
        assert!(
            worst_error > 0.0 && worst_bound <= 64.0 * worst_error,
            "degree {degree}: worst bound {worst_bound:e}, worst error {worst_error:e}"
        );
    }
}

// --- rational pieces: circle arcs (S8b-2) ------------------------------------

const H: f64 = std::f64::consts::FRAC_1_SQRT_2; // sqrt(1/2), the quarter's weight

fn quarter(radius: f64) -> NurbsCurve2 {
    rational(
        2,
        clamped(2, &[], 1.0),
        &[(radius, 0.), (radius, radius), (0., radius)],
        &[1.0, H, 1.0],
    )
}

/// Rational rows: (name, curve, oracle, slack). The slack is 1e-15 for arcs
/// whose weights or points are rounded (1e-16 relative, times the area's
/// scale), 1e-14 for the wide ones, where the curve moves faster with the
/// weight.
fn rational_rows() -> Vec<(&'static str, NurbsCurve2, f64, f64)> {
    vec![
        // RATIONAL_QUARTER: theta = pi/2, r = 1
        ("quarter circle", quarter(1.0), 0.28539816339744833, 1e-15),
        // RATIONAL_QUARTER_R4: scaled by 16
        (
            "quarter circle, r = 4",
            quarter(4.0),
            4.566370614359173,
            2e-14,
        ),
        // RATIONAL_345: weight 4/5, theta = 2 atan(3/4)
        (
            "345 arc",
            rational(
                2,
                clamped(2, &[], 1.0),
                &[(0.8, -0.6), (1.25, 0.), (0.8, 0.6)],
                &[1.0, 0.8, 1.0],
            ),
            0.1635011087932844,
            1e-15,
        ),
        // RATIONAL_WIDE: weight 8/17, theta = 2 atan(15/8) = 2.16 rad
        (
            "wide arc",
            rational(
                2,
                clamped(2, &[], 1.0),
                &[
                    (8. / 17., -15. / 17.),
                    (17. / 8., 0.),
                    (8. / 17., 15. / 17.),
                ],
                &[1.0, 8. / 17., 1.0],
            ),
            0.6656140870463586,
            1e-14,
        ),
        // RATIONAL_NARROW_WEIGHT: weight 101/5101 = 0.0198, theta = 3.1 rad
        // (nearly a half circle); the weights are 50 to 1 apart.
        (
            "narrow weight arc",
            rational(
                2,
                clamped(2, &[], 1.0),
                &[
                    (101. / 5101., -5100. / 5101.),
                    (5101. / 101., 0.),
                    (101. / 5101., 5100. / 5101.),
                ],
                &[1.0, 101. / 5101., 1.0],
            ),
            1.531198836010452,
            1e-12,
        ),
        // RATIONAL_HALF_2_PIECES: the upper half circle as two quarters,
        // knots 0 0 0 1 1 2 2 2 (a double interior knot); area pi/2.
        (
            "half circle, two quarter pieces",
            rational(
                2,
                clamped(2, &[(1.0, 2)], 2.0),
                &[(1., 0.), (1., 1.), (0., 1.), (-1., 1.), (-1., 0.)],
                &[1.0, H, 1.0, H, 1.0],
            ),
            FRAC_PI_2,
            1e-15,
        ),
    ]
}

#[test]
fn rational_chord_areas_match_the_circle_oracle() {
    for (name, curve, oracle, slack) in rational_rows() {
        let got = area(&curve);
        assert_sound(got, oracle, slack, name);
        // The narrow-weight arc is the hard one: a bound too wide to decide
        // it is a refusal (None), which is allowed; the wrong sign is not.
        if name == "narrow weight arc" {
            assert!(matches!(got.winding(), None | CCW), "{name}");
        } else {
            assert_eq!(got.winding(), CCW, "{name}");
        }
    }
}

/// Tightness (provisional, a target for the implementer to revise with the
/// remainder bound of spec 4): a unit quarter's bound is below 1e-6, so that
/// ordinary arcs are decided, not refused.
#[test]
fn the_bound_on_a_quarter_circle_is_small() {
    let got = area(&quarter(1.0));
    assert!(got.bound() > 0.0 && got.bound() < 1e-6, "{got:?}");
}

/// Scaling every weight by the same factor leaves the curve alone.
#[test]
fn scaling_all_weights_leaves_the_area_alone() {
    for factor in [0.5, 2.0, 8.0, 1024.0] {
        let curve = rational(
            2,
            clamped(2, &[], 1.0),
            &[(1., 0.), (1., 1.), (0., 1.)],
            &[factor, H * factor, factor],
        );
        assert_sound(
            area(&curve),
            0.28539816339744833,
            1e-15,
            &format!("factor {factor}"),
        );
    }
}

/// The spline arc and the `Circle2` arc it describes agree within their
/// bounds (and the slack for the rounded weight).
#[test]
fn a_spline_quarter_agrees_with_circle2() {
    let circle = Circle2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(1.0, 0.0),
        Winding::CounterClockwise,
        ParameterRange::new(0.0, FRAC_PI_2).unwrap(),
    )
    .unwrap();
    let (spline, exact) = (area(&quarter(1.0)), circle.chord_area());
    assert!(
        (spline.value() - exact.value()).abs() <= spline.bound() + exact.bound() + 1e-15,
        "{spline:?} {exact:?}"
    );
}

/// The same arc walked the other way: the area is negated.
#[test]
fn a_reversed_rational_arc_is_negated() {
    let back = rational(
        2,
        clamped(2, &[], 1.0),
        &[(0., 1.), (1., 1.), (1., 0.)],
        &[1.0, H, 1.0],
    );
    let got = area(&back);
    assert_sound(got, -0.28539816339744833, 1e-15, "reversed quarter");
    assert_eq!(got.winding(), CW);
}

/// A full circle is not one Bezier piece but four; an area of pi (r = 1) is
/// the whole disc, since a closed curve's chord is a point. Allowed here
/// because the curve's first and last points coincide: the polygon over the
/// joints adds nothing, and the four chord areas plus the square's area give
/// pi. (Oracle: pi, closed form of the disc.)
#[test]
fn a_closed_circle_is_the_whole_disc() {
    let full = rational(
        2,
        clamped(2, &[(1.0, 2), (2.0, 2), (3.0, 2)], 4.0),
        &[
            (1., 0.),
            (1., 1.),
            (0., 1.),
            (-1., 1.),
            (-1., 0.),
            (-1., -1.),
            (0., -1.),
            (1., -1.),
            (1., 0.),
        ],
        &[1.0, H, 1.0, H, 1.0, H, 1.0, H, 1.0],
    );
    assert_sound(area(&full), PI, 4e-15, "unit circle");
}

// --- weight ratios and the subdivision cap (S8b-2; spec 5.4) -----------------
//
// Added by the planning lead's checklist pass. One rational quadratic piece
// with dyadic control points (-1, 0), (0, 1), (1, 0) and weights (1, 2^k, 1):
// every input is exact, so the oracle is the area of exactly this curve and
// there is no slack. Oracle: a script that was not preserved (the conic's area
// over its control triangle depends only on the weight; closed forms for
// w < 1, w = 1 and w > 1, 80-digit Decimal, cross-checked by Simpson).
//
// Far from k = 0 the integrand is a narrow spike (small w: the curve hugs the
// chord and then turns sharply; large w: it hugs the control polygon), which
// is where bisection runs into its depth cap. The bound must still hold, and
// the answer may be a refusal but never the wrong way round.

const CONIC_SWEEP: [(i32, f64); 21] = [
    (-40, -1.4286309367826812e-12),
    (-36, -2.2858094988125853e-11),
    (-32, -3.657295197083697e-10),
    (-28, -5.851672289313063e-09),
    (-24, -9.362674996767136e-08),
    (-20, -1.4980262941822116e-06),
    (-16, -2.3967984157796578e-05),
    (-12, -0.00038337602195953065),
    (-8, -0.00610554539533882),
    (-4, -0.0908994531856422),
    (0, -0.6666666666666666),
    (4, -0.9903076670501034),
    (8, -0.9999200676217979),
    (12, -0.9999995225123121),
    (16, -0.9999999974892703),
    (20, -0.9999999999876709),
    (24, -0.9999999999999419),
    (28, -0.9999999999999998),
    (32, -1.0),
    (36, -1.0),
    (40, -1.0),
];

fn conic(weight: f64) -> NurbsCurve2 {
    rational(
        2,
        clamped(2, &[], 1.0),
        &[(-1., 0.), (0., 1.), (1., 0.)],
        &[1.0, weight, 1.0],
    )
}

/// Sound at every weight ratio from 2^-40 to 2^40, through the subdivision
/// cap, with a finite bound (`assert_sound` checks it: an infinite bound would
/// be a refusal that proves nothing); never anticlockwise. Near k = 0 the
/// piece must be decided. Which extremes are refused depends on the cap the
/// implementer picks (spec 4, Q8): record that in decisions.md.
#[test]
fn the_bound_holds_across_weight_ratios_and_the_subdivision_cap() {
    for (k, oracle) in CONIC_SWEEP {
        let got = area(&conic(pow2(k)));
        assert_sound(got, oracle, 0.0, &format!("w = 2^{k}"));
        assert!(matches!(got.winding(), None | CW), "w = 2^{k}: {got:?}");
        if (-8..=8).contains(&k) {
            assert_eq!(got.winding(), CW, "w = 2^{k}: {got:?}");
        }
    }
}

/// `NonFinitePoint` cannot come from `chord_area`: `NurbsCurve2::new` refuses
/// a non-finite control point, so every curve that exists has finite ones.
/// Huge finite control points give `Overflow` or an area, never a panic and
/// never `NonFinitePoint`. (Spec 2.3 lists `NonFinitePoint`; this checklist
/// pass found it unreachable. See CARD.md, risks.)
#[test]
fn huge_finite_control_points_give_overflow_not_non_finite_point() {
    for big in [f64::MAX, f64::MAX / 2.0, 1e300, -f64::MAX] {
        for weights in [[1.0, 1.0, 1.0], [1.0, 0.5, 1.0], [1.0, 1e10, 1.0]] {
            let curve = rational(
                2,
                clamped(2, &[], 1.0),
                &[(0., 0.), (big, big), (-big, 0.)],
                &weights,
            );
            match curve.chord_area() {
                Ok(got) => assert!(
                    got.value().is_finite() && got.bound().is_finite(),
                    "{big:e} {weights:?}: {got:?}"
                ),
                Err(NurbsError::Overflow) => {}
                other => panic!("{big:e} {weights:?}: {other:?}"),
            }
        }
    }
}
