//! `Parameterization::parameters_from_distances`: the step lengths between
//! neighbours in, the parameters out. `parameters` and `parameters_2d` are
//! defined over it, so on the distances fit itself computes the three must
//! agree bit for bit (one normalisation, not two that can drift).
//!
//! Bitwise equality is asserted wherever the same operations run in the same
//! order on the same inputs, which is what "rewritten over it" promises.
//! The scaling tests assert it too: scaling by a power of two is exact in
//! `f64` away from overflow, `sqrt` of `2^k * d` is `2^(k/2) * sqrt(d)` for
//! even `k`, and sums and quotients of scaled values scale exactly.

use geometry::{Point2, Point3};
use rcad_fit::Parameterization;

/// Every preset, and a general exponent that goes through `powf`.
fn all_parameterizations() -> Vec<(&'static str, Parameterization)> {
    vec![
        ("uniform", Parameterization::UNIFORM),
        ("centripetal", Parameterization::CENTRIPETAL),
        ("chord length", Parameterization::CHORD_LENGTH),
        ("exponent 0.3", Parameterization::new(0.3).unwrap()),
    ]
}

/// A linear congruential generator in [0, 1), so no random-number crate.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 11) as f64) / ((1u64 << 53) as f64)
    }
}

/// `n` points with steps from about 1e-3 to 1e3 long, never equal to the
/// point before.
fn points_3d(n: usize, seed: u64) -> Vec<Point3> {
    let mut rng = Lcg(seed);
    let mut at = Point3::new(rng.next(), rng.next(), rng.next());
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push(at);
        let len = 10f64.powf(-3.0 + 6.0 * rng.next());
        at = Point3::new(
            at.x + len * (rng.next() + 0.1),
            at.y + len * (rng.next() - 0.5),
            at.z + len * (rng.next() - 0.5),
        );
    }
    out
}

fn points_2d(n: usize, seed: u64) -> Vec<Point2> {
    let mut rng = Lcg(seed);
    let mut at = Point2::new(rng.next(), rng.next());
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        out.push(at);
        let len = 10f64.powf(-3.0 + 6.0 * rng.next());
        at = Point2::new(
            at.u + len * (rng.next() + 0.1),
            at.v + len * (rng.next() - 0.5),
        );
    }
    out
}

/// The distances `parameters` takes between neighbours: the same expression
/// as fit's own, `dx.hypot(dy).hypot(dz)` with `d = b - a`.
fn distances_3d(points: &[Point3]) -> Vec<f64> {
    points
        .windows(2)
        .map(|w| {
            (w[1].x - w[0].x)
                .hypot(w[1].y - w[0].y)
                .hypot(w[1].z - w[0].z)
        })
        .collect()
}

/// As `parameters_2d` takes them: `du.hypot(dv)`.
fn distances_2d(points: &[Point2]) -> Vec<f64> {
    points
        .windows(2)
        .map(|w| (w[1].u - w[0].u).hypot(w[1].v - w[0].v))
        .collect()
}

#[track_caller]
fn assert_same_bits(actual: &[f64], expected: &[f64], what: &str) {
    assert_eq!(actual.len(), expected.len(), "{what}: lengths");
    for (i, (a, e)) in actual.iter().zip(expected).enumerate() {
        assert_eq!(a.to_bits(), e.to_bits(), "{what}[{i}]: {a:e} vs {e:e}");
    }
}

#[track_caller]
fn assert_well_formed(t: &[f64], steps: usize, what: &str) {
    assert_eq!(t.len(), steps + 1, "{what}: one more parameter than steps");
    assert_eq!(t[0].to_bits(), 0.0f64.to_bits(), "{what}: first is +0.0");
    assert_eq!(*t.last().unwrap(), 1.0, "{what}: last is exactly 1");
    for (i, w) in t.windows(2).enumerate() {
        assert!(w[0] < w[1], "{what}: not increasing at {}", i + 1);
    }
}

// ---- agreement with parameters and parameters_2d ----

#[test]
fn agrees_bit_for_bit_with_parameters_on_3d_points() {
    for (name, p) in all_parameterizations() {
        for (n, seed) in [(2, 1), (3, 2), (5, 3), (12, 4), (40, 5), (200, 6)] {
            let pts = points_3d(n, seed);
            let want = p.parameters(&pts).unwrap();
            let got = p.parameters_from_distances(&distances_3d(&pts)).unwrap();
            assert_same_bits(&got, &want, &format!("{name}, {n} points"));
        }
    }
}

#[test]
fn agrees_bit_for_bit_with_parameters_2d_on_2d_points() {
    for (name, p) in all_parameterizations() {
        for (n, seed) in [(2, 11), (3, 12), (5, 13), (12, 14), (40, 15), (200, 16)] {
            let pts = points_2d(n, seed);
            let want = p.parameters_2d(&pts).unwrap();
            let got = p.parameters_from_distances(&distances_2d(&pts)).unwrap();
            assert_same_bits(&got, &want, &format!("{name}, {n} points"));
        }
    }
}

#[test]
fn agrees_on_points_with_steps_spanning_many_magnitudes() {
    // Steps from 1e-9 to 1e9: the weighted sums add very different sizes.
    for (name, p) in all_parameterizations() {
        let mut rng = Lcg(77);
        let mut at = Point3::new(0.0, 0.0, 0.0);
        let mut pts = vec![at];
        for _ in 0..30 {
            let len = 10f64.powf(-9.0 + 18.0 * rng.next());
            at = Point3::new(at.x + len, at.y + 0.5 * len, at.z - 0.25 * len);
            pts.push(at);
        }
        let want = p.parameters(&pts);
        let got = p.parameters_from_distances(&distances_3d(&pts));
        match (want, got) {
            (Ok(w), Ok(g)) => assert_same_bits(&g, &w, name),
            (w, g) => assert_eq!(g, w, "{name}: same error"),
        }
    }
}

// ---- the shape of every result ----

#[test]
fn result_starts_at_zero_ends_at_one_and_increases_strictly() {
    for (name, p) in all_parameterizations() {
        for (steps, seed) in [(1, 21), (2, 22), (7, 23), (60, 24)] {
            let d = distances_3d(&points_3d(steps + 1, seed));
            let t = p.parameters_from_distances(&d).unwrap();
            assert_well_formed(&t, steps, &format!("{name}, {steps} steps"));
        }
    }
}

#[test]
fn one_distance_gives_zero_and_one_for_every_parameterization() {
    for (name, p) in all_parameterizations() {
        for d in [5e-324, 1e-300, 0.25, 1.0, 3.0, 1e300, f64::MAX] {
            let t = p.parameters_from_distances(&[d]).unwrap();
            assert_same_bits(&t, &[0.0, 1.0], &format!("{name}, d = {d:e}"));
        }
    }
}

// ---- hand-worked values, exact in f64 ----

#[test]
fn chord_length_of_one_and_three_is_a_quarter() {
    // sums 1, 4; 1/4 = 0.25 exactly.
    let t = Parameterization::CHORD_LENGTH
        .parameters_from_distances(&[1.0, 3.0])
        .unwrap();
    assert_same_bits(&t, &[0.0, 0.25, 1.0], "chord length");
}

#[test]
fn centripetal_of_one_and_four_is_a_third() {
    // sqrt gives 1 and 2 exactly; sums 1, 3; the parameter is 1.0 / 3.0 as f64.
    let t = Parameterization::CENTRIPETAL
        .parameters_from_distances(&[1.0, 4.0])
        .unwrap();
    assert_same_bits(&t, &[0.0, 1.0 / 3.0, 1.0], "centripetal");
}

#[test]
fn uniform_ignores_the_distances() {
    // sums 1, 2, 3 of ones; 1/3 and 2/3 as f64 quotients.
    let t = Parameterization::UNIFORM
        .parameters_from_distances(&[5.0, 7.0, 1e-9])
        .unwrap();
    assert_same_bits(&t, &[0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0], "uniform");
}

#[test]
fn uniform_depends_on_the_count_only() {
    let a = Parameterization::UNIFORM
        .parameters_from_distances(&[1.0; 6])
        .unwrap();
    let b = Parameterization::UNIFORM
        .parameters_from_distances(&[9e-5, 3.0, 1e12, 0.5, 2.0, 77.0])
        .unwrap();
    assert_same_bits(&a, &b, "uniform");
}

// ---- dynamic range ----

/// Scaling every distance by `2^k` for even `k` in -40..=40 changes nothing
/// bit for bit, for the two presets whose weights scale exactly.
#[test]
fn scaling_distances_by_an_even_power_of_two_leaves_parameters_unchanged() {
    let base = distances_3d(&points_3d(25, 31));
    for (name, p) in [
        ("centripetal", Parameterization::CENTRIPETAL),
        ("chord length", Parameterization::CHORD_LENGTH),
    ] {
        let want = p.parameters_from_distances(&base).unwrap();
        for k in (-40..=40).step_by(2) {
            let f = 2f64.powi(k);
            let scaled: Vec<f64> = base.iter().map(|d| d * f).collect();
            // The scaling must itself have been exact.
            for (s, d) in scaled.iter().zip(&base) {
                assert_eq!(s / f, *d, "{name}: test scaling by 2^{k} is inexact");
            }
            let got = p.parameters_from_distances(&scaled).unwrap();
            assert_same_bits(&got, &want, &format!("{name}, 2^{k}"));
        }
    }
}

#[test]
fn scaling_by_a_power_of_two_leaves_uniform_unchanged() {
    let base = distances_3d(&points_3d(9, 32));
    let want = Parameterization::UNIFORM
        .parameters_from_distances(&base)
        .unwrap();
    for k in (-40..=40).step_by(2) {
        let scaled: Vec<f64> = base.iter().map(|d| d * 2f64.powi(k)).collect();
        let got = Parameterization::UNIFORM
            .parameters_from_distances(&scaled)
            .unwrap();
        assert_same_bits(&got, &want, &format!("uniform, 2^{k}"));
    }
}

#[test]
fn distances_a_trillion_apart_in_size_are_still_strictly_increasing() {
    // Chord length: the smallest step is 1e-12 of the largest, far above
    // 2^-52 of the total, so every parameter stays distinct.
    let t = Parameterization::CHORD_LENGTH
        .parameters_from_distances(&[1e-6, 1.0, 1e6, 1e-6])
        .unwrap();
    assert_well_formed(&t, 4, "chord length across 12 orders");
}
