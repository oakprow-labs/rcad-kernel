//! S8b boundaries for `NurbsCurve2::chord_area`: overflow, the weight range
//! and the subdivision cap, one span against many, and the largest degree.
//!
//! Sign convention (as for `Circle2::chord_area`): the path is the curve and
//! then the straight side back to its start. A curve that turns anticlockwise
//! about its chord has a positive area; a parabola that bulges up while it
//! runs left to right has a negative one.
//!
//! The exact-equality case of the decision rule (`|value| == bound` refuses)
//! is not rebuilt here: `crates/geometry/tests/signed_area_boundaries.rs`
//! holds it, at `SignedArea::winding`, which is the only place the rule lives.
//!
//! Oracles, all from a script that was not preserved (standard library only, exact
//! `Fraction` arithmetic, or 80-digit `Decimal` for the conic's closed form):
//! - the weight sweep, `CONIC_SWEEP`: one rational quadratic piece with
//!   dyadic control points (-1, 0), (0, 1), (1, 0) and weights (1, 2^k, 1).
//!   Every input is exact in f64, so the oracle is the area of exactly the
//!   curve the code sees, with no slack. The area over the control triangle
//!   (area 1) is a closed form of the weight alone; the path runs clockwise,
//!   so the signed area is minus that.
//! - the parabola `x = 2t, y = 4t(1 - t)` as a quadratic B-spline of `n`
//!   equal spans (control points are blossom values, dyadic, so exact): its
//!   area is -4/3 for every `n`, recomputed in the script from the stored
//!   points by exact knot insertion and Green's theorem.
//! - degree 25 (`MAX_DEGREE`): control points `(i / 2, ((3 i^2) mod 11 - 5) / 4)`,
//!   one Bezier piece (26 points) and two spans (27 points, one interior
//!   knot); exact areas -50/13 and -80490744132055/14045622937528, rounded
//!   once to f64 (half an ulp of slack, stated where used).
//! - the three-span polyline (0,0), (4,0), (4,2), (0,2): area 8.

use geometry::{Point2, SignedArea, Winding};
use rcad_nurbs::{KnotVector, MAX_DEGREE, NurbsCurve2, NurbsError};
use std::f64::consts::PI;

const EPS: f64 = f64::EPSILON;
const CCW: Option<Winding> = Some(Winding::CounterClockwise);
const CW: Option<Winding> = Some(Winding::Clockwise);

fn pts(raw: &[(f64, f64)]) -> Vec<Point2> {
    raw.iter().map(|&(u, v)| Point2::new(u, v)).collect()
}

fn curve(degree: usize, knots: Vec<f64>, raw: &[(f64, f64)], weights: &[f64]) -> NurbsCurve2 {
    NurbsCurve2::new(
        KnotVector::new(degree, knots).unwrap(),
        pts(raw),
        weights.to_vec(),
    )
    .unwrap()
}

fn pow2(e: i32) -> f64 {
    assert!((-1022..=1023).contains(&e));
    f64::from_bits(((e + 1023) as u64) << 52)
}

/// Clamped knots on `[0, spans]` with every integer inside once.
fn uniform_clamped(degree: usize, spans: usize) -> Vec<f64> {
    let mut knots = vec![0.0; degree + 1];
    knots.extend((1..spans).map(|i| i as f64));
    knots.extend(std::iter::repeat_n(spans as f64, degree + 1));
    knots
}

/// `|value - oracle| <= bound + slack`, with half an ulp of the oracle for
/// rounding it once, and a bound that is finite and not negative (an infinite
/// bound would be a refusal, which proves nothing about soundness).
fn assert_sound(got: SignedArea, oracle: f64, slack: f64, what: &str) {
    let allowed = got.bound() + slack + EPS * oracle.abs() / 2.0;
    assert!(
        (got.value() - oracle).abs() <= allowed,
        "{what}: value {:e} bound {:e} oracle {oracle:e}",
        got.value(),
        got.bound()
    );
    assert!(
        got.bound().is_finite() && got.bound() >= 0.0,
        "{what}: bound {:e}",
        got.bound()
    );
}

fn area(curve: &NurbsCurve2) -> SignedArea {
    curve.chord_area().unwrap()
}

/// What one call comes to, for the sweeps: judged one way, refused (the
/// bound is not smaller than the value), or the call itself failed with one
/// of the two errors the spec allows (`Overflow`, `WeightsTooFarApart`, which
/// the loop in topology treats as a refusal).
#[derive(Debug, Clone, Copy, PartialEq)]
enum Outcome {
    Decided(Winding),
    Refused,
    Failed,
}

fn outcome(curve: &NurbsCurve2) -> Outcome {
    match curve.chord_area() {
        Ok(a) => a.winding().map_or(Outcome::Refused, Outcome::Decided),
        Err(NurbsError::Overflow | NurbsError::WeightsTooFarApart) => Outcome::Failed,
        Err(other) => panic!("chord_area failed with {other:?}"),
    }
}

// --- overflow ---------------------------------------------------------------

/// `NurbsCurve2::new` refuses a non-finite control point, so every curve that
/// exists has finite ones, and `chord_area` cannot meet `NonFinitePoint`. Huge
/// finite points give `Err(Overflow)`: the area is at least 1e400, a hundred
/// decades past what f64 holds, so there is no value to return and no way for
/// the bound to be finite.
#[test]
fn huge_finite_control_points_give_overflow_never_non_finite_point() {
    for big in [1e200, 1e300, f64::MAX / 2.0, f64::MAX, -f64::MAX] {
        // The same shape at three weights and one degree-1 polyline.
        for weights in [[1.0, 1.0, 1.0], [1.0, 0.5, 1.0], [1.0, 1e10, 1.0]] {
            let c = curve(
                2,
                uniform_clamped(2, 1),
                &[(0., 0.), (big, big), (-big, 0.)],
                &weights,
            );
            assert!(
                matches!(c.chord_area(), Err(NurbsError::Overflow)),
                "{big:e} {weights:?}: {:?}",
                c.chord_area()
            );
        }
        let polyline = curve(
            1,
            uniform_clamped(1, 2),
            &[(0., 0.), (big, 0.), (big, big)],
            &[1.0, 1.0, 1.0],
        );
        assert!(
            matches!(polyline.chord_area(), Err(NurbsError::Overflow)),
            "{big:e} polyline: {:?}",
            polyline.chord_area()
        );
    }
}

/// The scan across the edge of the range: a dyadic parabola of height `2s`
/// has the exact area `-4/3 s^2`. At 2^0 to 2^400 the answer is a finite area
/// with a finite bound; from 2^600 on, the area itself is out of range:
/// `Overflow`. In between a finite answer or `Overflow` are both honest. Once
/// it overflows it stays overflowed (a larger curve cannot have a smaller
/// area), and no other error and no non-finite `Ok` ever appears.
#[test]
fn the_scale_at_which_the_area_overflows_is_found_and_stays() {
    let mut overflowed = false;
    for e in (0..=700).step_by(10) {
        let s = pow2(e);
        let c = curve(
            2,
            uniform_clamped(2, 1),
            &[(0., 0.), (s, 2.0 * s), (2.0 * s, 0.)],
            &[1.0, 1.0, 1.0],
        );
        match c.chord_area() {
            Ok(got) => {
                assert!(!overflowed, "2^{e}: finite again after an overflow");
                assert!(got.value().is_finite() && got.bound().is_finite(), "2^{e}");
                // -4/3 s^2 for the stored points: 4/3 is rounded once, and
                // s^2 is a power of two, exact while 2e <= 1000.
                if 2 * e <= 1000 {
                    let oracle = -(4.0 / 3.0) * pow2(2 * e);
                    assert_sound(got, oracle, EPS * oracle.abs(), &format!("2^{e}"));
                    assert_eq!(got.winding(), CW, "2^{e}");
                }
            }
            Err(NurbsError::Overflow) => overflowed = true,
            Err(other) => panic!("2^{e}: {other:?}"),
        }
        if e <= 400 {
            assert!(!overflowed, "2^{e} is nowhere near the range's end");
        }
        if e >= 600 {
            assert!(overflowed, "2^{e}: the area is 1e361 or more");
        }
    }
}

// --- the weight range and the subdivision cap ---------------------------------

const CONIC_SWEEP: [(i32, f64); 81] = [
    (-40, -1.4286309367826812e-12),
    (-39, -2.8572618735620537e-12),
    (-38, -5.7145237471108725e-12),
    (-37, -1.1429047494168805e-11),
    (-36, -2.2858094988125853e-11),
    (-35, -4.571618997540467e-11),
    (-34, -9.143237994742121e-11),
    (-33, -1.828647598812899e-10),
    (-32, -3.657295197083697e-10),
    (-31, -7.314590391998989e-10),
    (-30, -1.4629180775324361e-09),
    (-29, -2.9258361515954253e-09),
    (-28, -5.851672289313063e-09),
    (-27, -1.1703344523114976e-08),
    (-26, -2.3406688824185354e-08),
    (-25, -4.6813376760192335e-08),
    (-24, -9.362674996767136e-08),
    (-23, -1.87253485724491e-07),
    (-22, -3.7450691460558706e-07),
    (-21, -7.490136018376903e-07),
    (-20, -1.4980262941822116e-06),
    (-19, -2.996048950397878e-06),
    (-18, -5.992083348978624e-06),
    (-17, -1.1984108491081096e-05),
    (-16, -2.3967984157796578e-05),
    (-15, -4.793503704324182e-05),
    (-14, -9.586634919795525e-05),
    (-13, -0.00019171780044861822),
    (-12, -0.00038337602195953065),
    (-11, -0.0007665138309302566),
    (-10, -0.0015320756312072416),
    (-9, -0.003060349697535408),
    (-8, -0.00610554539533882),
    (-7, -0.012150889662558858),
    (-6, -0.024064243276303646),
    (-5, -0.047203707321899144),
    (-4, -0.0908994531856422),
    (-3, -0.16912956214214966),
    (-2, -0.29635851334255686),
    (-1, -0.47279971743743016),
    (0, -0.6666666666666666),
    (1, -0.8264360024660358),
    (2, -0.9245927572661413),
    (3, -0.9715786292166702),
    (4, -0.9903076670501034),
    (5, -0.9969103901005736),
    (6, -0.9990592035132977),
    (7, -0.9997225580529813),
    (8, -0.9999200676217979),
    (9, -0.999977373097612),
    (10, -0.999993682261752),
    (11, -0.9999982553079502),
    (12, -0.9999995225123121),
    (13, -0.9999998702993881),
    (14, -0.9999999649926731),
    (15, -0.9999999906026247),
    (16, -0.9999999974892703),
    (17, -0.9999999993319711),
    (18, -0.9999999998229061),
    (19, -0.9999999999532049),
    (20, -0.9999999999876709),
    (21, -0.9999999999967601),
    (22, -0.9999999999991506),
    (23, -0.9999999999997778),
    (24, -0.9999999999999419),
    (25, -0.9999999999999849),
    (26, -0.9999999999999961),
    (27, -0.999999999999999),
    (28, -0.9999999999999998),
    (29, -0.9999999999999999),
    (30, -1.0),
    (31, -1.0),
    (32, -1.0),
    (33, -1.0),
    (34, -1.0),
    (35, -1.0),
    (36, -1.0),
    (37, -1.0),
    (38, -1.0),
    (39, -1.0),
    (40, -1.0),
];

fn conic(weight: f64) -> NurbsCurve2 {
    curve(
        2,
        uniform_clamped(2, 1),
        &[(-1., 0.), (0., 1.), (1., 0.)],
        &[1.0, weight, 1.0],
    )
}

/// The same piece run the other way: points and weights reversed, so the
/// curve is the same set of points and the area is the negation.
fn conic_reversed(weight: f64) -> NurbsCurve2 {
    curve(
        2,
        uniform_clamped(2, 1),
        &[(1., 0.), (0., 1.), (-1., 0.)],
        &[1.0, weight, 1.0],
    )
}

/// Every weight ratio from 2^-40 to 2^40, one by one (spec 6): sound with a
/// finite bound, never the wrong way round, decided for |k| <= 8, and an
/// answer that is `Ok` all the way (a failure to answer would be a refusal
/// that hides whether the bound held). Which of the extremes are refused
/// depends on the subdivision cap; that is recorded in decisions.md.
#[test]
fn the_bound_holds_at_every_weight_ratio() {
    for (k, oracle) in CONIC_SWEEP {
        let w = pow2(k);
        let along = area(&conic(w));
        assert_sound(along, oracle, 0.0, &format!("w = 2^{k}"));
        assert!(matches!(along.winding(), None | CW), "w = 2^{k}: {along:?}");
        let back = area(&conic_reversed(w));
        assert_sound(back, -oracle, 0.0, &format!("reversed, w = 2^{k}"));
        assert!(
            matches!(back.winding(), None | CCW),
            "reversed 2^{k}: {back:?}"
        );
        if (-8..=8).contains(&k) {
            assert_eq!(along.winding(), CW, "w = 2^{k}: {along:?}");
            assert_eq!(back.winding(), CCW, "reversed, w = 2^{k}: {back:?}");
        }
    }
}

/// Far past any cap a bisection could have, a weight of 2^+-500 or 2^+-1000
/// is refused (spec 4: past the depth the bound stays large) or fails with one
/// of the two allowed errors; it is never judged anticlockwise, which would be
/// the wrong way round for this curve.
#[test]
fn a_weight_far_past_the_cap_is_refused_and_never_misjudged() {
    for k in [500, 1000, -500, -1000] {
        let w = pow2(k);
        assert!(
            matches!(outcome(&conic(w)), Outcome::Refused | Outcome::Failed),
            "w = 2^{k}: {:?}",
            outcome(&conic(w))
        );
        assert!(
            matches!(
                outcome(&conic_reversed(w)),
                Outcome::Refused | Outcome::Failed
            ),
            "reversed, w = 2^{k}"
        );
    }
}

/// The cap itself, found by bisection on the exponent: a weight `2^k` that is
/// decided at `k = 8` and refused at `k = 500` has some `k*` between, and
/// bisecting keeps `lo` decided and `hi` refused until they are 1e-9 apart.
/// The two sides of the cap are then tested: at `lo` the clockwise sign is
/// certified and the area is sound; at `hi` the answer is a refusal (or a
/// failure), and when it is an area it is still sound, with a finite bound
/// at least as large as `|value|`. Done on both sides (w > 1 and w < 1).
///
/// The test does not name the cap: how deep the subdivision goes is the
/// implementer's choice (Q6), so the bisection finds it and the assertions
/// are about what must hold on each side.
#[test]
fn the_weight_at_which_the_cap_bites_separates_decided_from_refused() {
    for sign in [1.0, -1.0] {
        let at = |k: f64| conic((sign * k).exp2());
        assert!(
            matches!(outcome(&at(8.0)), Outcome::Decided(Winding::Clockwise)),
            "sign {sign}: not decided at 2^8"
        );
        assert!(
            matches!(outcome(&at(500.0)), Outcome::Refused | Outcome::Failed),
            "sign {sign}: not refused at 2^500"
        );
        let (mut lo, mut hi) = (8.0_f64, 500.0_f64);
        while hi - lo > 1e-9 {
            let mid = 0.5 * (lo + hi);
            if matches!(outcome(&at(mid)), Outcome::Decided(_)) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        assert!(lo >= 8.0 && hi < 500.0, "sign {sign}: the cap is at {lo}");

        // One side: decided, clockwise, sound. The oracle for a non-integer
        // exponent is not tabulated, so soundness here is against the area's
        // own sign: |value| > bound is exactly what `winding` says, and the
        // value must be negative and at most 1 in size (the conic's area is
        // between -1 and 0 for every weight).
        let below = area(&at(lo));
        assert_eq!(below.winding(), CW, "sign {sign}: at {lo}: {below:?}");
        assert!(below.value() <= 0.0 && below.value() >= -1.0 - below.bound());

        // The other side: refused, or failed.
        match at(hi).chord_area() {
            Ok(above) => {
                assert_eq!(above.winding(), None, "sign {sign}: at {hi}: {above:?}");
                // The true area, between -1 and 0, is within the bound.
                if above.value().is_finite() && above.bound().is_finite() {
                    assert!(above.value() - above.bound() <= 0.0, "{above:?}");
                    assert!(above.value() + above.bound() >= -1.0, "{above:?}");
                }
            }
            Err(NurbsError::Overflow | NurbsError::WeightsTooFarApart) => {}
            Err(other) => panic!("sign {sign}: {other:?}"),
        }
    }
}

/// Between the decided range and the cap, on a whole-number grid: the first
/// refusal is final. Weights that are refused at some `k` stay refused for
/// every larger `|k|` up to 2^500 (the bound grows with the integrand's
/// derivatives, and the cap stops the subdivision at the same depth for all
/// of them). If a future implementation decides again after refusing, this
/// test names the first exponent that does, and the design should say why.
#[test]
fn once_refused_a_larger_weight_ratio_stays_refused() {
    for sign in [1, -1] {
        let mut refused_at = None;
        for k in 0..=500 {
            let o = outcome(&conic(pow2(sign * k)));
            match (refused_at, o) {
                (None, Outcome::Refused | Outcome::Failed) => refused_at = Some(k),
                (Some(first), Outcome::Decided(_)) => {
                    panic!("sign {sign}: refused at {first}, decided again at {k}")
                }
                _ => {}
            }
        }
        assert!(refused_at.is_some(), "sign {sign}: never refused");
    }
}

// --- one span against many ----------------------------------------------------

/// The parabola `x = 2t, y = 4t(1 - t)` as `n` spans of a quadratic B-spline
/// on `[0, n]`. The control points are the blossom values
/// `p_i = b(U[i+1], U[i+2])`, `b` the symmetric bilinear form of the
/// parabola, and exact in f64 for a power of two `n`.
fn parabola(n: usize) -> NurbsCurve2 {
    assert!(n.is_power_of_two());
    let knots = uniform_clamped(2, n);
    let nf = n as f64;
    let points: Vec<(f64, f64)> = (0..n + 2)
        .map(|i| {
            let (s, t) = (knots[i + 1], knots[i + 2]);
            ((s + t) / nf, -4.0 * s * t / (nf * nf) + 2.0 * (s + t) / nf)
        })
        .collect();
    let weights = vec![1.0; points.len()];
    curve(2, knots, &points, &weights)
}

/// One span and 2, 4, 8 and 64 spans of the same curve have the same area,
/// -4/3 (oracle script; exact for the stored points), each within its own
/// bound, certified clockwise, and any two within the sum of their bounds of
/// each other. The 64-span bound is not allowed to be absurd: under 1e-12
/// for an area of 4/3 on a curve of size 2.
#[test]
fn one_span_and_many_spans_agree() {
    let exact = -4.0 / 3.0;
    let one = area(&parabola(1));
    assert_sound(one, exact, 0.0, "1 span");
    assert_eq!(one.winding(), CW);
    for n in [2, 4, 8, 64] {
        let many = area(&parabola(n));
        assert_sound(many, exact, 0.0, &format!("{n} spans"));
        assert_eq!(many.winding(), CW, "{n} spans: {many:?}");
        assert!(
            (many.value() - one.value()).abs() <= many.bound() + one.bound(),
            "{n} spans: {many:?} against {one:?}"
        );
        assert!(many.bound() < 1e-12, "{n} spans: bound {:e}", many.bound());
    }
}

/// A circle as `n` rational quadratic arcs, closed (first point = last): the
/// area is the whole disc, pi, since a closed curve's chord is a point. The
/// weights `cos(delta / 2)` and middle points at `1 / cos(delta / 2)` are
/// rounded, so the stored curve is within about 1e-16 of the unit circle; the
/// slack 1e-13 covers that and is far under pi. Four, eight and sixteen
/// spans are each sound and decided anticlockwise.
#[test]
fn a_closed_circle_of_many_rational_spans_is_the_disc() {
    for n in [4_usize, 8, 16] {
        let delta = 2.0 * PI / n as f64;
        let w = (delta / 2.0).cos();
        let mut points = vec![(1.0, 0.0)];
        let mut weights = vec![1.0];
        for i in 0..n {
            let (c, s) = (
                ((i as f64 + 0.5) * delta).cos(),
                ((i as f64 + 0.5) * delta).sin(),
            );
            points.push((c / w, s / w));
            weights.push(w);
            if i + 1 == n {
                points.push((1.0, 0.0));
            } else {
                let a = (i + 1) as f64 * delta;
                points.push((a.cos(), a.sin()));
            }
            weights.push(1.0);
        }
        let got = area(&curve(2, uniform_clamped_double(2, n), &points, &weights));
        assert_sound(got, PI, 1e-13, &format!("{n} arcs"));
        assert_eq!(got.winding(), CCW, "{n} arcs: {got:?}");
    }
}

/// Clamped knots with every interior integer twice (a corner of the control
/// polygon at each joint), on `[0, spans]`.
fn uniform_clamped_double(degree: usize, spans: usize) -> Vec<f64> {
    let mut knots = vec![0.0; degree + 1];
    for i in 1..spans {
        knots.extend([i as f64; 2]);
    }
    knots.extend(std::iter::repeat_n(spans as f64, degree + 1));
    knots
}

// --- degree 1 and the largest degree -------------------------------------------

/// Degree 1: every piece is straight, so every chord area is zero and the
/// whole is the polygon over the joints. A single span is a segment: value
/// exactly 0, and a bound no larger than the underflow terms (spec 3 does not
/// ask for a bound of exactly 0: `polygon` adds `(2n + 2) eta`). Three spans
/// (0,0), (4,0), (4,2), (0,2): the closing side makes a rectangle, area 8,
/// exact for dyadic corners, anticlockwise.
#[test]
fn degree_one_is_the_polygon_over_the_joints() {
    let segment = curve(1, uniform_clamped(1, 1), &[(1., 1.), (4., 5.)], &[1.0, 1.0]);
    let got = area(&segment);
    assert_eq!(got.value(), 0.0);
    assert!(got.bound() <= 1e-300, "{got:?}");
    assert_eq!(got.winding(), None);

    let polyline = curve(
        1,
        uniform_clamped(1, 3),
        &[(0., 0.), (4., 0.), (4., 2.), (0., 2.)],
        &[1.0; 4],
    );
    let got = area(&polyline);
    assert_eq!(got.value(), 8.0);
    assert!(got.bound() < 1e-12, "{got:?}");
    assert_eq!(got.winding(), CCW);
}

fn degree_25_points(count: usize) -> Vec<(f64, f64)> {
    (0..count)
        .map(|i| (i as f64 / 2.0, (((3 * i * i) % 11) as f64 - 5.0) / 4.0))
        .collect()
}

/// `MAX_DEGREE` is 25 and the oracles below are for degree 25: if the
/// constant moves, regenerate them.
#[test]
fn the_oracles_are_for_the_largest_degree() {
    assert_eq!(MAX_DEGREE, 25);
}

/// Degree 25, one piece: the largest binomials the Bernstein double sum
/// meets (C(25, 12) = 5.2e6 in the single-degree products, up to C(50, 25)
/// = 1.3e14 in the integral formula, still exact in f64). The area of the
/// stored points is -50/13 (oracle script, exact), rounded once. The bound
/// is finite, sound, and not absurd (under 1e-4, against an area of 3.8), and
/// the curve is judged clockwise.
#[test]
fn the_largest_degree_is_sound_and_decided() {
    let points = degree_25_points(MAX_DEGREE + 1);
    let weights = vec![1.0; points.len()];
    let c = curve(
        MAX_DEGREE,
        uniform_clamped(MAX_DEGREE, 1),
        &points,
        &weights,
    );
    let got = area(&c);
    assert_sound(got, -3.8461538461538463, 0.0, "degree 25");
    assert!(got.bound() < 1e-4, "bound {:e}", got.bound());
    assert_eq!(got.winding(), CW, "{got:?}");
}

/// Degree 25 with two spans (27 points, one interior knot, so each side
/// is a full Bezier piece after extraction): -80490744132055 /
/// 14045622937528 = -5.7306638865403..., oracle script, exact, rounded once.
#[test]
fn the_largest_degree_with_two_spans_is_sound_and_decided() {
    let points = degree_25_points(MAX_DEGREE + 2);
    let weights = vec![1.0; points.len()];
    let c = curve(
        MAX_DEGREE,
        uniform_clamped(MAX_DEGREE, 2),
        &points,
        &weights,
    );
    let got = area(&c);
    assert_sound(got, -5.730663886540386, 0.0, "degree 25, 2 spans");
    assert!(got.bound() < 1e-4, "bound {:e}", got.bound());
    assert_eq!(got.winding(), CW, "{got:?}");
}

/// Equal weights at degree 25 are the polynomial case whatever their size
/// (the area is the weights-one curve's, within the bounds of both); and
/// unequal weights at the largest degree give an answer or one of the two
/// allowed errors, never a panic, never a non-finite `Ok`.
#[test]
fn the_largest_degree_with_weights() {
    let points = degree_25_points(MAX_DEGREE + 1);
    let knots = uniform_clamped(MAX_DEGREE, 1);
    let ones = area(&curve(MAX_DEGREE, knots.clone(), &points, &vec![1.0; 26]));
    for w in [0.25, 3.0, 1e6] {
        let same = area(&curve(MAX_DEGREE, knots.clone(), &points, &vec![w; 26]));
        assert!(
            (same.value() - ones.value()).abs() <= same.bound() + ones.bound(),
            "weights {w}: {same:?} against {ones:?}"
        );
    }
    let unequal: Vec<f64> = (0..26).map(|i| 1.0 + (i % 3) as f64).collect();
    match curve(MAX_DEGREE, knots, &points, &unequal).chord_area() {
        Ok(got) => assert!(
            got.value().is_finite() || got.winding().is_none(),
            "{got:?}"
        ),
        Err(NurbsError::Overflow | NurbsError::WeightsTooFarApart) => {}
        Err(other) => panic!("{other:?}"),
    }
}

/// The limit on how far apart the weights may be, at the threshold. The
/// weights are first scaled by a power of two so that the largest is in
/// `[1, 2)`, and a weight that is then under `2^-500` fails with
/// `WeightsTooFarApart` (`<`, so exactly `2^-500` passes). The limit is on
/// the ratio to the largest weight rounded down to a power of two, so it
/// moves at the next power of two above 1, not at `2^500`. A weight that
/// passes may still give `Overflow` or an undecided area; only the error
/// kind is pinned here.
#[test]
fn the_weight_limit_is_two_to_the_minus_500_after_scaling() {
    let far = |w: f64| matches!(conic(w).chord_area(), Err(NurbsError::WeightsTooFarApart));
    let limit = pow2(-500);
    // Below 1 the largest weight is 1, so the middle one is compared as is.
    assert!(!far(limit), "exactly 2^-500");
    assert!(!far(limit.next_up()), "just over 2^-500");
    assert!(far(limit.next_down()), "just under 2^-500");
    // Above 1 the ends, of weight 1, are scaled with the largest.
    assert!(!far(pow2(500)), "2^500");
    assert!(!far(pow2(501).next_down()), "just under 2^501");
    assert!(far(pow2(501)), "2^501");
}

/// A conic whose end weights are the largest, the middle one half of them.
fn conic_topped_at(top: f64) -> NurbsCurve2 {
    curve(
        2,
        uniform_clamped(2, 1),
        &[(-1., 0.), (0., 1.), (1., 0.)],
        &[top, top / 2.0, top],
    )
}

/// The largest weight must have a biased exponent from 50 to 1990, both
/// included: `[2^-973, 2^968)`. The same conic at any scale inside has the
/// area of weights `1, 1/2, 1`.
#[test]
fn the_largest_weight_is_accepted_from_two_to_the_minus_973_up_to_under_two_to_the_968() {
    let reference = conic_topped_at(1.0).chord_area().unwrap();
    for top in [pow2(967), pow2(-973)] {
        assert_eq!(
            conic_topped_at(top).chord_area(),
            Ok(reference),
            "largest weight {top:e}"
        );
    }
    let just_under = conic_topped_at(pow2(968).next_down()).chord_area().unwrap();
    assert!(
        (just_under.value() - reference.value()).abs() <= just_under.bound() + reference.bound(),
        "{just_under:?} against {reference:?}"
    );
    for top in [pow2(968), pow2(-973).next_down()] {
        assert_eq!(
            conic_topped_at(top).chord_area(),
            Err(NurbsError::WeightsTooFarApart),
            "largest weight {top:e}"
        );
    }
}
