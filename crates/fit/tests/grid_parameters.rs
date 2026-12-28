//! Behavioural tests for the parameters of a grid of points.
//!
//! The expected parameters are worked out by hand from the points, in the
//! comments, never from the code under test.

use geometry::Point3;
use rcad_fit::{Direction, FitError, ParameterFault, Parameterization, grid_parameters};

fn close(a: f64, b: f64) -> bool {
    (a - b).abs() <= 4e-16
}

fn all_close(found: &[f64], expected: &[f64]) -> bool {
    found.len() == expected.len() && found.iter().zip(expected).all(|(&a, &b)| close(a, b))
}

/// A repeatable number in `[lo, hi)` for each `i`, with no pattern a test could
/// lean on.
fn wobble(i: u64, lo: f64, hi: f64) -> f64 {
    let h = (i + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    lo + (hi - lo) * ((h >> 11) as f64 / (1u64 << 53) as f64)
}

/// Points laid out `k * v_count + l`, from a function of `(k, l)`.
fn grid(
    u_count: usize,
    v_count: usize,
    mut f: impl FnMut(usize, usize) -> [f64; 3],
) -> Vec<Point3> {
    (0..u_count)
        .flat_map(|k| (0..v_count).map(move |l| (k, l)))
        .map(|(k, l)| {
            let p = f(k, l);
            Point3::new(p[0], p[1], p[2])
        })
        .collect()
}

// ---- 1: a grid whose lines all look alike ----

#[test]
fn a_rectilinear_grid_gives_the_parameters_of_its_lines() {
    // x = 0, 1, 5 (steps 1 and 4) and y = 0, 9, 13 (steps 9 and 4). Centripetal
    // takes square roots: 1 and 2 give 0, 1/3, 1; 3 and 2 give 0, 3/5, 1.
    let (x, y) = ([0.0, 1.0, 5.0], [0.0, 9.0, 13.0]);
    let points = grid(3, 3, |k, l| [x[k], y[l], 0.0]);
    let t = grid_parameters(&points, 3, 3, Parameterization::CENTRIPETAL).unwrap();
    assert!(all_close(&t.u, &[0.0, 1.0 / 3.0, 1.0]), "{:?}", t.u);
    assert!(all_close(&t.v, &[0.0, 0.6, 1.0]), "{:?}", t.v);
    // Chord length: 1 and 4 give 0, 1/5, 1; 9 and 4 give 0, 9/13, 1.
    let t = grid_parameters(&points, 3, 3, Parameterization::CHORD_LENGTH).unwrap();
    assert!(all_close(&t.u, &[0.0, 0.2, 1.0]));
    assert!(all_close(&t.v, &[0.0, 9.0 / 13.0, 1.0]));
    // Uniform: every step counts the same.
    let t = grid_parameters(&points, 3, 3, Parameterization::UNIFORM).unwrap();
    assert!(all_close(&t.u, &[0.0, 0.5, 1.0]) && all_close(&t.v, &[0.0, 0.5, 1.0]));
}

// ---- 2: lines that differ share their steps ----

#[test]
fn a_step_counts_as_its_lengths_summed_over_the_lines() {
    // Points (x, y, 0), with y = 0, 4, 8 on the three lines along u and
    //   l = 0: x = 0, 1, 3    steps 1, 2
    //   l = 1: x = 0, 4, 3    steps 4, 1
    //   l = 2: x = 3, 4, 3    steps 1, 1
    // The steps sum to 6 and 4, so the middle parameter is 3/5. (The mean of
    // the lines' own middle parameters, 1/3, 4/5 and 1/2, would be 49/90.)
    // Along v, k = 0 goes (0,0), (0,4), (3,8): steps 4 and 5; k = 1 goes
    // (1,0), (4,4), (4,8): 5 and 4; k = 2 goes (3,0), (3,4), (3,8): 4 and 4.
    // Both sum to 13.
    let x = [[0.0, 1.0, 3.0], [0.0, 4.0, 3.0], [3.0, 4.0, 3.0]];
    let points = grid(3, 3, |k, l| [x[l][k], 4.0 * l as f64, 0.0]);
    let t = grid_parameters(&points, 3, 3, Parameterization::CHORD_LENGTH).unwrap();
    assert!(all_close(&t.u, &[0.0, 0.6, 1.0]), "{:?}", t.u);
    assert!(all_close(&t.v, &[0.0, 0.5, 1.0]), "{:?}", t.v);
    // Centripetal takes the root of each length before summing:
    // 1 + 2 + 1 = 4 and sqrt 2 + 1 + 1.
    let t = grid_parameters(&points, 3, 3, Parameterization::CENTRIPETAL).unwrap();
    let middle = 4.0 / (6.0 + std::f64::consts::SQRT_2);
    assert!(all_close(&t.u, &[0.0, middle, 1.0]), "{:?}", t.u);
}

// ---- 3: the ends are exact, the count is the grid's ----

#[test]
fn the_first_parameter_is_0_and_the_last_1_exactly() {
    let points = grid(6, 4, |k, l| {
        let i = (k * 4 + l) as u64;
        [
            k as f64 + wobble(3 * i, -0.2, 0.2),
            l as f64 * 1.7 + wobble(3 * i + 1, -0.2, 0.2),
            wobble(3 * i + 2, 0.0, 3.0),
        ]
    });
    let t = grid_parameters(&points, 6, 4, Parameterization::default()).unwrap();
    assert_eq!((t.u.len(), t.v.len()), (6, 4));
    assert_eq!((t.u[0], t.u[5]), (0.0, 1.0));
    assert_eq!((t.v[0], t.v[3]), (0.0, 1.0));
    assert!(t.u.windows(2).all(|w| w[0] < w[1]) && t.v.windows(2).all(|w| w[0] < w[1]));
}

// ---- 4: transposing the grid swaps the two lists, bit for bit ----

#[test]
fn transposing_the_grid_swaps_the_parameters() {
    let points = grid(5, 7, |k, l| {
        let i = (k * 7 + l) as u64;
        [
            wobble(3 * i, -1.0, 1.0),
            wobble(3 * i + 1, -1.0, 1.0),
            wobble(3 * i + 2, -1.0, 1.0),
        ]
    });
    let transposed = grid(7, 5, |l, k| {
        let p = points[k * 7 + l];
        [p.x, p.y, p.z]
    });
    let a = grid_parameters(&points, 5, 7, Parameterization::default()).unwrap();
    let b = grid_parameters(&transposed, 7, 5, Parameterization::default()).unwrap();
    assert_eq!(a.u.map_bits(), b.v.map_bits());
    assert_eq!(a.v.map_bits(), b.u.map_bits());
}

trait Bits {
    fn map_bits(&self) -> Vec<u64>;
}
impl Bits for Vec<f64> {
    fn map_bits(&self) -> Vec<u64> {
        self.iter().map(|x| x.to_bits()).collect()
    }
}

// ---- 5: lines and steps without length ----

/// Nine meridians of a sphere about (10, 20, 30) with a tilted axis, seven
/// points each, the last at the pole. `pole` is put there for every meridian,
/// or else each computes it for itself and is off by rounding.
fn tilted_cap(pole: Option<[f64; 3]>) -> Vec<Point3> {
    use std::f64::consts::{FRAC_PI_2, PI};
    let (c, s) = (0.7f64.cos(), 0.7f64.sin());
    grid(9, 7, |k, l| {
        if let (6, Some(pole)) = (l, pole) {
            return pole;
        }
        let (lon, lat) = (1.5 * PI * k as f64 / 8.0, FRAC_PI_2 * l as f64 / 6.0);
        let (x, y, z) = (lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin());
        let (y, z) = (c * y - s * z, s * y + c * z);
        // A second turn, so that no coordinate is spared the rounding.
        let (x, y) = (c * x - s * y, s * x + c * y);
        // The noise of a position known to 1e-15 or so.
        let noise = |i: u64| wobble((7 * k + l) as u64 * 3 + i, -4e-15, 4e-15);
        [
            10.0 + x + noise(0),
            20.0 + y + noise(1),
            30.0 + z + noise(2),
        ]
    })
}

#[test]
fn a_pole_has_no_say_even_when_rounding_spreads_it() {
    // The steps along u are equal, so the parameters are k / 8; the steps of
    // a pole that is one point are 0. One spread by rounding has steps of
    // about 1e-14, which count as 1e-7 beside about 0.6 for the others, and
    // must not matter more than that.
    let noisy = tilted_cap(None);
    let p = noisy[6];
    let exact = tilted_cap(Some([p.x, p.y, p.z]));
    assert!((0..9).any(|k| noisy[k * 7 + 6] != p), "the pole is spread");
    for points in [exact, noisy] {
        let t = grid_parameters(&points, 9, 7, Parameterization::CENTRIPETAL).unwrap();
        for (k, u) in t.u.iter().enumerate() {
            assert!((u - k as f64 / 8.0).abs() < 1e-7, "{:?}", t.u);
        }
        for (l, v) in t.v.iter().enumerate() {
            assert!((v - l as f64 / 6.0).abs() < 1e-7, "{:?}", t.v);
        }
    }
}

#[test]
fn equal_points_in_one_line_are_accepted_if_another_line_moves() {
    // The line at l = 1 stays put in its first step: steps 0 and 4, beside 1
    // and 3 at l = 0. Together 1 and 7.
    let x = [[0.0, 1.0, 4.0], [0.0, 0.0, 4.0]];
    let points = grid(3, 2, |k, l| [x[l][k], l as f64, 0.0]);
    let t = grid_parameters(&points, 3, 2, Parameterization::CHORD_LENGTH).unwrap();
    assert!(all_close(&t.u, &[0.0, 0.125, 1.0]), "{:?}", t.u);
    // With exponent 0 every step counts the same, moved or not.
    let t = grid_parameters(&points, 3, 2, Parameterization::UNIFORM).unwrap();
    assert!(all_close(&t.u, &[0.0, 0.5, 1.0]), "{:?}", t.u);
}

#[test]
fn two_lines_of_the_same_points_are_an_error_in_every_parameterization() {
    let points = |near: f64| {
        grid(4, 3, move |k, l| {
            [
                [0.0, 1.0, 1.0, 3.0][k],
                l as f64,
                if (k, l) == (2, 1) { near } else { 0.0 },
            ]
        })
    };
    for exponent in [0.0, 0.5, 1.0] {
        let p = Parameterization::new(exponent).unwrap();
        assert_eq!(
            grid_parameters(&points(0.0), 4, 3, p),
            Err(coincident(Direction::U, 2))
        );
        // Named v when it is v.
        let turned = grid(3, 4, |k, l| {
            let q = points(0.0)[l * 3 + k];
            [q.x, q.y, q.z]
        });
        assert_eq!(
            grid_parameters(&turned, 3, 4, p),
            Err(coincident(Direction::V, 2))
        );
    }
    // One point moved by the smallest step is enough where every step counts
    // the same, and too little to count where lengths do.
    let near = 0.0f64.next_up();
    assert!(grid_parameters(&points(near), 4, 3, Parameterization::UNIFORM).is_ok());
    assert_eq!(
        grid_parameters(&points(near), 4, 3, Parameterization::CHORD_LENGTH),
        Err(coincident(Direction::U, 2))
    );
}

fn coincident(direction: Direction, index: usize) -> FitError {
    FitError::GridParameters {
        direction,
        fault: ParameterFault::Coincident { index },
    }
}

#[test]
fn a_step_must_be_large_enough_to_change_the_parameter() {
    // Two equal lines with steps 1 and h, by chord length. The sums are 2 and
    // 2 + 2h, and the total rounds back to 2 for h up to 2^-53, the tie going
    // to even. Just over, it is the next number, and the parameter is under 1.
    let run = |h: f64| {
        let points = grid(3, 2, |k, l| match k {
            0 => [0.0, 0.0, l as f64],
            1 => [1.0, 0.0, l as f64],
            _ => [1.0, h, l as f64],
        });
        grid_parameters(&points, 3, 2, Parameterization::CHORD_LENGTH)
    };
    let h = 2.0f64.powi(-53);
    assert_eq!(run(h), Err(coincident(Direction::U, 2)));
    assert_eq!(run(h.next_down()), Err(coincident(Direction::U, 2)));
    let t = run(h.next_up()).unwrap();
    assert!(t.u[1] < 1.0 && t.u[2] == 1.0);
}

#[test]
fn a_direction_with_no_line_of_length_is_named() {
    let collapsed = |direction| Err(FitError::CollapsedGrid { direction });
    for exponent in [0.0, 0.5, 1.0] {
        let p = Parameterization::new(exponent).unwrap();
        // Every line along u is one point.
        let points = grid(3, 3, |_, l| [0.0, l as f64, 0.0]);
        assert_eq!(grid_parameters(&points, 3, 3, p), collapsed(Direction::U));
        // Every line along v is one point.
        let points = grid(3, 3, |k, _| [k as f64, 0.0, 0.0]);
        assert_eq!(grid_parameters(&points, 3, 3, p), collapsed(Direction::V));
        // All one point: u is named, being first. -0.0 equals 0.0.
        let points = grid(3, 3, |k, _| [1.0, [0.0, -0.0, 0.0][k], 1.0]);
        assert_eq!(grid_parameters(&points, 3, 3, p), collapsed(Direction::U));
    }
}

// ---- 6: the order of the checks ----

#[test]
fn errors_come_in_the_documented_order() {
    let mut points = grid(3, 3, |k, l| [k as f64, l as f64, 0.0]);
    let p = Parameterization::default();
    // Two points is enough; one is not, u first.
    assert_eq!(
        grid_parameters(&points[..3], 1, 3, p),
        Err(FitError::TooFewPoints { count: 1 })
    );
    assert_eq!(
        grid_parameters(&points[..3], 3, 1, p),
        Err(FitError::TooFewPoints { count: 1 })
    );
    assert_eq!(
        grid_parameters(&points[..3], 0, 1, p),
        Err(FitError::TooFewPoints { count: 0 })
    );
    assert!(grid_parameters(&points[..4], 2, 2, p).is_ok());
    // The count, then a point that is not finite, with its index in `points`.
    for found in [8, 10] {
        assert_eq!(
            grid_parameters(&vec![points[0]; found], 3, 3, p),
            Err(FitError::GridCountMismatch { expected: 9, found })
        );
    }
    points[7].y = f64::NAN;
    points[8].x = f64::INFINITY;
    assert_eq!(
        grid_parameters(&points, 3, 3, p),
        Err(FitError::NonFinitePoint { index: 7 })
    );
    // A product that overflows `usize` is a mismatch, not a wrap.
    assert!(matches!(
        grid_parameters(&points, usize::MAX, 3, p),
        Err(FitError::GridCountMismatch {
            expected: usize::MAX,
            ..
        })
    ));
    // A distance that is not finite, whatever the exponent. Each coordinate is.
    let far = grid(2, 2, |k, l| [[f64::MAX, -f64::MAX][k], l as f64, 0.0]);
    for exponent in [0.0, 0.5, 1.0] {
        let p = Parameterization::new(exponent).unwrap();
        assert_eq!(grid_parameters(&far, 2, 2, p), Err(FitError::Overflow));
    }
    // Two distances that are finite and a sum that is not.
    let far = grid(2, 2, |k, l| [[0.0, f64::MAX][k], l as f64, 0.0]);
    let chord = Parameterization::CHORD_LENGTH;
    assert_eq!(grid_parameters(&far, 2, 2, chord), Err(FitError::Overflow));
    assert!(grid_parameters(&far, 2, 2, p).is_ok());
}
