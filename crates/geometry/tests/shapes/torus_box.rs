//! The exact bounding box of a `Torus` (G7 part 3).
//!
//! Along a model axis `a` with the frame axes' components `(h_x, h_y, h_z)`,
//! `F(u, v) = rho(v)(h_x cos u + h_y sin u) + r h_z sin v`. The box is exact:
//! its faces touch the surface, so the tests check the corners against closed
//! forms and the faces against a dense sampling.
//!
//! Oracles:
//! - half extents of a whole torus along model axis `a`, with `n` the unit
//!   frame axis: `R sqrt(1 - n_a^2) + r`; exact rationals with an integer
//!   square root, rounded once (`oracle/exact_values.py` section 6):
//!   `n = (1, 2, 3) / sqrt 14` gives 7.818120558297157, 7.225771273642583,
//!   5.988071523335984.
//! - `8 / sqrt 2 = 5.656854249492381` and `5 / sqrt 2 = 3.5355339059327378`
//!   (section 5), the other corners are integers.
//! - `rho(0.5) = 1 + 2 cos 0.5 = 2.7551651237807455`, `2 sin 0.5 =
//!   0.958851077208406` (section 3).
//! - dense sampling over a 1200 x 1200 grid, `oracle/brute_box.py`, agrees to
//!   five decimals with every closed form here.

use super::{range, tilted_frame, world_frame};
use numeric::Tolerance;
use rcad_geometry::{Frame, ParameterRange, Point3, Surface, Torus};
use shape_checks::{assert_points_near, check_surface};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

const FULL: ParameterRange = ParameterRange::FULL_TURN;

fn torus(frame: Frame, major: f64, minor: f64, u: ParameterRange, v: ParameterRange) -> Torus {
    Torus::new(frame, major, minor, u, v, Tolerance::default()).unwrap()
}

/// The slack `check_surface` allows between the box and the sampled points:
/// its 32 samples per direction miss an extreme by at most
/// `rho (1 - cos(pi / 32)) + r (1 - cos(pi / 32))`, under `0.0048 (R + 2 r)`.
fn tight(major: f64, minor: f64) -> f64 {
    0.006 * (major + 2.0 * minor)
}

/// `n + 1` parameters spread over `domain`, ends included.
fn spread(domain: ParameterRange, n: usize) -> Vec<f64> {
    (0..=n)
        .map(|i| (domain.start() + domain.length() * i as f64 / n as f64).min(domain.end()))
        .collect()
}

fn assert_box(t: &Torus, min: Point3, max: Point3) {
    let b = t.bounding_box().unwrap();
    assert_points_near(b.min(), min, "min");
    assert_points_near(b.max(), max, "max");
}

// The contract with the box tightened.

#[test]
fn meets_the_surface_contract_with_the_exact_box() {
    for frame in [tilted_frame(), world_frame()] {
        for (major, minor, u, v) in [
            (3.0, 1.0, FULL, FULL),
            (3.0, 1.0, range(0.5, 2.0), range(-1.0, 2.0)),
            (3.0, 1.5, range(-2.0, -0.5), range(PI - 1.0, PI + 1.0)),
            (1.0, 2.0, FULL, range(-1.8, 1.8)),
            (2.0, 2.0, range(1.0, 3.0), range(-1.0, 1.0)),
        ] {
            check_surface(&torus(frame, major, minor, u, v), 3, tight(major, minor));
        }
    }
}

#[test]
fn meets_the_contract_at_the_smallest_and_largest_sizes() {
    for size in [1e-3, 1e4] {
        for frame in [tilted_frame(), world_frame()] {
            let t = torus(frame, 3.0 * size, size, FULL, FULL);
            check_surface(&t, 3, tight(3.0 * size, size));
        }
    }
}

// Exact corners.

#[test]
fn the_box_of_a_whole_torus_is_exact() {
    let p = Point3::new;
    assert_box(
        &torus(world_frame(), 5.0, 3.0, FULL, FULL),
        p(-8.0, -8.0, -3.0),
        p(8.0, 8.0, 3.0),
    );
    // In a tilted frame with z axis n, the half extent along model axis a is
    // R sqrt(1 - n_a^2) + r, the three exact values in the module doc, about
    // the frame origin (10, -20, 30): the case oracle/brute_box.py samples as
    // "tilted whole R5 r3, origin (10,-20,30)". The centre is written out, not
    // read back from the frame, so a frame helper that moved would show here.
    let f = tilted_frame();
    assert_eq!(f.origin(), p(10.0, -20.0, 30.0));
    let (hx, hy, hz) = (
        7.818_120_558_297_157,
        7.225_771_273_642_583,
        5.988_071_523_335_984,
    );
    assert_box(
        &torus(f, 5.0, 3.0, FULL, FULL),
        p(10.0 - hx, -20.0 - hy, 30.0 - hz),
        p(10.0 + hx, -20.0 + hy, 30.0 + hz),
    );
}

#[test]
fn the_box_of_a_thin_tube_is_thin_along_its_axis() {
    // A loose box origin +- (R + r) would give z in +-100.001.
    let p = Point3::new;
    assert_box(
        &torus(world_frame(), 100.0, 0.001, FULL, FULL),
        p(-100.001, -100.001, -0.001),
        p(100.001, 100.001, 0.001),
    );
}

#[test]
fn the_box_of_a_patch_is_exact() {
    let p = Point3::new;
    // A quarter turn, and the upper half of the tube from outside to inside.
    assert_box(
        &torus(
            world_frame(),
            5.0,
            3.0,
            range(0.0, FRAC_PI_2),
            range(0.0, PI),
        ),
        p(0.0, 0.0, 0.0),
        p(8.0, 8.0, 3.0),
    );
    // u in [pi/4, 3pi/4], the outer half of the tube: rho in [5, 8].
    // x = +-8/sqrt 2 = +-5.656854249492381, y from 5/sqrt 2 = 3.5355339059327378
    // to 8 (the peak at u = pi/2 is inside).
    assert_box(
        &torus(
            world_frame(),
            5.0,
            3.0,
            range(FRAC_PI_4, 3.0 * FRAC_PI_4),
            range(-FRAC_PI_2, FRAC_PI_2),
        ),
        p(-5.656_854_249_492_381, 3.535_533_905_932_737_8, -3.0),
        p(5.656_854_249_492_381, 8.0, 3.0),
    );
}

#[test]
fn a_peak_at_an_end_of_the_range_is_taken_from_the_end() {
    // u in [0.1, 1.5], v in [-pi/2, pi/2] (rho in [5, 8], peak 8 at v = 0):
    // x max = 8 cos 0.1 at the start, y max = 8 sin 1.5 at the end, no
    // interior peak in x or y; z is +-3.
    let t = torus(
        world_frame(),
        5.0,
        3.0,
        range(0.1, 1.5),
        range(-FRAC_PI_2, FRAC_PI_2),
    );
    let b = t.bounding_box().unwrap();
    assert!((b.max().x - 8.0 * 0.1_f64.cos()).abs() < 1e-12, "{b:?}");
    assert!((b.max().y - 8.0 * 1.5_f64.sin()).abs() < 1e-12, "{b:?}");
    // The smallest x is at the end, with the smallest rho (5, at v = +-pi/2).
    assert!((b.min().x - 5.0 * 1.5_f64.cos()).abs() < 1e-12, "{b:?}");
    assert!((b.min().y - 5.0 * 0.1_f64.sin()).abs() < 1e-12, "{b:?}");
    assert!(
        (b.min().z + 3.0).abs() < 1e-12 && (b.max().z - 3.0).abs() < 1e-12,
        "{b:?}"
    );
}

#[test]
fn the_box_of_the_outer_part_of_a_fat_tube_is_exact() {
    let p = Point3::new;
    // R = 1, r = 2: rho is 3 at v = 0, and the top of the tube is at z = 2.
    assert_box(
        &torus(world_frame(), 1.0, 2.0, FULL, range(-1.8, 1.8)),
        p(-3.0, -3.0, -2.0),
        p(3.0, 3.0, 2.0),
    );
    // v in [0.5, 1.8]: rho is largest at 0.5 (2.7551651237807455), z is
    // smallest there (2 sin 0.5 = 0.958851077208406) and largest at pi/2.
    let (rho, low) = (2.755_165_123_780_745_5, 0.958_851_077_208_406);
    assert_box(
        &torus(world_frame(), 1.0, 2.0, FULL, range(0.5, 1.8)),
        p(-rho, -rho, low),
        p(rho, rho, 2.0),
    );
}

#[test]
fn a_domain_shifted_by_whole_turns_has_the_same_box() {
    for frame in [tilted_frame(), world_frame()] {
        let base = torus(frame, 3.0, 1.0, range(0.5, 2.0), range(-1.0, 2.0))
            .bounding_box()
            .unwrap();
        for shift in [-TAU, TAU, 2.0 * TAU] {
            let t = torus(
                frame,
                3.0,
                1.0,
                range(0.5 + shift, 2.0 + shift),
                range(-1.0 + shift, 2.0 + shift),
            );
            let b = t.bounding_box().unwrap();
            assert_points_near(b.min(), base.min(), "min");
            assert_points_near(b.max(), base.max(), "max");
        }
    }
}

// Against sampling.

#[test]
fn the_box_covers_every_sample_and_is_close_to_it() {
    // 64 intervals over a turn miss an extreme by under 1.2e-3 * (R + 2 r).
    let check = |t: &Torus| {
        let b = t.bounding_box().unwrap();
        let (ud, vd) = (t.u_domain(), t.v_domain());
        let mut low = [f64::MAX; 3];
        let mut high = [f64::MIN; 3];
        for &u in &spread(ud, 64) {
            for &v in &spread(vd, 64) {
                let p = t.evaluate(u, v).unwrap();
                let (min, max) = (b.min(), b.max());
                let inside = p.x >= min.x - 1e-12
                    && p.x <= max.x + 1e-12
                    && p.y >= min.y - 1e-12
                    && p.y <= max.y + 1e-12
                    && p.z >= min.z - 1e-12
                    && p.z <= max.z + 1e-12;
                assert!(inside, "{p:?} outside {b:?}");
                for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
                    low[k] = low[k].min(c);
                    high[k] = high[k].max(c);
                }
            }
        }
        let (min, max) = (b.min(), b.max());
        for (k, (lo, hi)) in [(min.x, max.x), (min.y, max.y), (min.z, max.z)]
            .into_iter()
            .enumerate()
        {
            assert!(low[k] - lo < 1e-2, "axis {k}: box {lo}, samples {}", low[k]);
            assert!(
                hi - high[k] < 1e-2,
                "axis {k}: box {hi}, samples {}",
                high[k]
            );
        }
    };
    for frame in [tilted_frame(), world_frame()] {
        // Starts at multiples of 0.37, so extremes fall anywhere in the range.
        for i in -6..6 {
            let start = f64::from(i) * 0.37;
            for length in [0.3, 1.5, PI, 5.0, TAU] {
                check(&torus(frame, 3.0, 1.0, range(start, start + length), FULL));
                check(&torus(frame, 3.0, 1.0, FULL, range(start, start + length)));
            }
        }
        // The same for a tube wider than the ring, on its outer part.
        for i in -4..4 {
            let start = f64::from(i) * 0.37;
            check(&torus(
                frame,
                1.0,
                2.0,
                range(start, start + 2.0),
                range(-1.8, 1.8),
            ));
            check(&torus(
                frame,
                1.0,
                2.0,
                FULL,
                range(start * 0.3, start * 0.3 + 1.0),
            ));
        }
        // A fat tube whose box depends on the tube, not the ring.
        for i in -4..4 {
            let start = f64::from(i) * 0.5;
            check(&torus(
                frame,
                2.0,
                1.9,
                range(start, start + 3.0),
                range(start, start + 2.5),
            ));
        }
    }
}
