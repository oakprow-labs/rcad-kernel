//! `NurbsSurface::nearest_point` against a brute-force sampler.
//!
//! The oracle samples the whole domain on a fine grid and polishes every
//! sampled local minimum by a shrinking pattern search, so it shares no code or
//! method with the library's cell seeds and Newton steps. Ambiguity is `<=` the
//! linear tolerance: two feet more than the tolerance apart whose distances
//! differ by exactly the tolerance or less are a tie.

use geometry::{GeometryError, Point3, Surface};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsSurface};
use std::f64::consts::FRAC_1_SQRT_2;

fn p3(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn tol(linear: f64) -> Tolerance {
    Tolerance::new(linear, 1e-9).unwrap()
}

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

fn dist(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// `S(u, v) = (u, v, 0)` over `[0, 2]` by `[0, 3]`.
fn plane() -> NurbsSurface {
    let points = vec![
        p3(0.0, 0.0, 0.0),
        p3(0.0, 3.0, 0.0),
        p3(2.0, 0.0, 0.0),
        p3(2.0, 3.0, 0.0),
    ];
    NurbsSurface::new(
        knots(1, &[0.0, 0.0, 2.0, 2.0]),
        knots(1, &[0.0, 0.0, 3.0, 3.0]),
        points,
        vec![1.0; 4],
    )
    .unwrap()
}

/// A V-shaped groove with walls at 45 degrees and the ridge at `u = 1`:
/// `S(u, v) = (u - 1, |u - 1|, v)` over `[0, 2]` by `[0, 3]`.
fn groove() -> NurbsSurface {
    let mut points = Vec::new();
    for x in [-1.0_f64, 0.0, 1.0] {
        for z in [0.0, 3.0] {
            points.push(p3(x, x.abs(), z));
        }
    }
    NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]),
        knots(1, &[0.0, 0.0, 3.0, 3.0]),
        points,
        vec![1.0; 6],
    )
    .unwrap()
}

/// The parabolic trough `y = x^2` with `x = 2u - 1`, over `[0, 1]` by `[0, 3]`.
fn trough() -> NurbsSurface {
    let mut points = Vec::new();
    for (x, y) in [(-1.0, 1.0), (0.0, -1.0), (1.0, 1.0)] {
        for z in [0.0, 3.0] {
            points.push(p3(x, y, z));
        }
    }
    NurbsSurface::new(
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0]),
        knots(1, &[0.0, 0.0, 3.0, 3.0]),
        points,
        vec![1.0; 6],
    )
    .unwrap()
}

/// A triangle in the plane `z = 0` with its side `u = 1` collapsed to the
/// point `(1, 1, 0)`, where the normal is undefined.
fn triangle() -> NurbsSurface {
    let points = vec![
        p3(0.0, 0.0, 0.0),
        p3(2.0, 0.0, 0.0),
        p3(1.0, 1.0, 0.0),
        p3(1.0, 1.0, 0.0),
    ];
    NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        points,
        vec![1.0; 4],
    )
    .unwrap()
}

/// The rational quadratic unit circle with four spans, as control points
/// `(x, y)`, weights and knots.
fn circle() -> (KnotVector, Vec<(f64, f64)>, Vec<f64>) {
    let s = FRAC_1_SQRT_2;
    let k = [
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    let xy = vec![
        (1.0, 0.0),
        (1.0, 1.0),
        (0.0, 1.0),
        (-1.0, 1.0),
        (-1.0, 0.0),
        (-1.0, -1.0),
        (0.0, -1.0),
        (1.0, -1.0),
        (1.0, 0.0),
    ];
    (knots(2, &k), xy, vec![1.0, s, 1.0, s, 1.0, s, 1.0, s, 1.0])
}

/// The unit cylinder about the z axis, closed in `u`, height 2 in `v`.
fn cylinder() -> NurbsSurface {
    let (ku, xy, w) = circle();
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (&(x, y), &wi) in xy.iter().zip(&w) {
        for z in [0.0, 2.0] {
            points.push(p3(x, y, z));
            weights.push(wi);
        }
    }
    NurbsSurface::new(ku, knots(1, &[0.0, 0.0, 2.0, 2.0]), points, weights).unwrap()
}

/// [`cylinder`] with its two parameters exchanged: closed in `v`.
fn cylinder_v() -> NurbsSurface {
    let (kv, xy, w) = circle();
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for z in [0.0, 2.0] {
        for (&(x, y), &wi) in xy.iter().zip(&w) {
            points.push(p3(x, y, z));
            weights.push(wi);
        }
    }
    NurbsSurface::new(knots(1, &[0.0, 0.0, 2.0, 2.0]), kv, points, weights).unwrap()
}

/// The torus about the z axis, closed in both parameters: major radius
/// `big`, tube radius `small`.
fn torus(big: f64, small: f64) -> NurbsSurface {
    let (k, xy, w) = circle();
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (&(x, y), &wu) in xy.iter().zip(&w) {
        for (&(c, z), &wv) in xy.iter().zip(&w) {
            let ring = big + small * c;
            points.push(p3(x * ring, y * ring, small * z));
            weights.push(wu * wv);
        }
    }
    NurbsSurface::new(k.clone(), k, points, weights).unwrap()
}

/// A free-form surface of degrees 3 and 2 with a 6 by 4 net, a double knot in
/// `u` and a single one in `v`, over `[0, 1.5]` by `[0, 2]`.
fn freeform(rational: bool) -> NurbsSurface {
    let u = [0.0, 0.0, 0.0, 0.0, 0.75, 0.75, 1.5, 1.5, 1.5, 1.5];
    let v = [0.0, 0.0, 0.0, 0.5, 2.0, 2.0, 2.0];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..6_u32 {
        for j in 0..4_u32 {
            let x = f64::from(2 * i) + f64::from((3 * i + 5 * j) % 7) / 8.0;
            let y = f64::from(3 * j) + f64::from((5 * i + 2 * j) % 5) / 4.0;
            let z = f64::from((2 * i * i + 3 * j) % 9) / 2.0;
            points.push(p3(x, y, z));
            let of = [1.0, 2.0, 0.5, 1.5, 0.75, 3.0, 1.25, 0.625, 2.25];
            weights.push(if rational {
                of[((4 * i + 3 * j + i * j) % 9) as usize]
            } else {
                1.0
            });
        }
    }
    NurbsSurface::new(knots(3, &u), knots(2, &v), points, weights).unwrap()
}

/// A deterministic stream of numbers in `[0, 1)`.
struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1_u64 << 53) as f64
    }
}

/// The least distance from `p` to the surface, by sampling and refining.
fn oracle(s: &NurbsSurface, p: Point3) -> f64 {
    const N: usize = 160;
    let (du, dv) = (s.u_domain(), s.v_domain());
    let at = |i: usize, n: usize, a: f64, b: f64| {
        if i == n {
            b
        } else {
            a + (b - a) * i as f64 / n as f64
        }
    };
    let d = |u: f64, v: f64| dist(s.point_at(u, v).unwrap(), p);
    let mut grid = vec![vec![0.0; N + 1]; N + 1];
    for (i, row) in grid.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            *cell = d(
                at(i, N, du.start(), du.end()),
                at(j, N, dv.start(), dv.end()),
            );
        }
    }
    let mut minima = Vec::new();
    for i in 0..=N {
        for j in 0..=N {
            let mut lowest = true;
            for (a, b) in [
                (-1_i64, -1_i64),
                (-1, 0),
                (-1, 1),
                (0, -1),
                (0, 1),
                (1, -1),
                (1, 0),
                (1, 1),
            ] {
                let (x, y) = (i as i64 + a, j as i64 + b);
                if (0..=N as i64).contains(&x)
                    && (0..=N as i64).contains(&y)
                    && grid[x as usize][y as usize] < grid[i][j]
                {
                    lowest = false;
                }
            }
            if lowest {
                minima.push((grid[i][j], i, j));
            }
        }
    }
    minima.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut best = f64::INFINITY;
    for &(_, i, j) in minima.iter().take(8) {
        let mut u = at(i, N, du.start(), du.end());
        let mut v = at(j, N, dv.start(), dv.end());
        let mut step = ((du.end() - du.start()).max(dv.end() - dv.start())) / N as f64;
        let mut here = d(u, v);
        while step > 1e-15 {
            let mut moved = false;
            for (a, b) in [
                (-1.0, -1.0),
                (-1.0, 0.0),
                (-1.0, 1.0),
                (0.0, -1.0),
                (0.0, 1.0),
                (1.0, -1.0),
                (1.0, 0.0),
                (1.0, 1.0),
            ] {
                let nu = (u + a * step).clamp(du.start(), du.end());
                let nv = (v + b * step).clamp(dv.start(), dv.end());
                let there = d(nu, nv);
                if there < here {
                    (u, v, here, moved) = (nu, nv, there, true);
                }
            }
            if !moved {
                step /= 2.0;
            }
        }
        best = best.min(here);
    }
    best
}

/// The result agrees with the oracle and with the surface.
fn check(s: &NurbsSurface, p: Point3) {
    let found = s.nearest_point(p, tol(1e-5)).unwrap();
    let truth = oracle(s, p);
    assert!(
        found.distance <= truth + 1e-9,
        "{p:?}: {} against the oracle's {truth}",
        found.distance
    );
    assert!(
        found.distance >= truth - 1e-7,
        "{p:?}: {} against the oracle's {truth}",
        found.distance
    );
    let foot = s.point_at(found.u, found.v).unwrap();
    assert!((dist(foot, p) - found.distance).abs() <= 1e-9 * (1.0 + found.distance));
}

#[test]
fn a_point_over_a_plane_patch_comes_back_to_its_foot() {
    for z in [0.75, -0.75, 0.0] {
        let n = plane().nearest_point(p3(0.5, 1.25, z), tol(1e-5)).unwrap();
        assert!((n.u - 0.5).abs() < 1e-12 && (n.v - 1.25).abs() < 1e-12);
        assert!((n.distance - z.abs()).abs() < 1e-12);
    }
}

#[test]
fn a_point_past_an_edge_gets_the_edge_exactly() {
    let s = plane();
    let n = s.nearest_point(p3(2.5, 1.0, 0.2), tol(1e-5)).unwrap();
    assert_eq!(n.u, 2.0);
    assert!((n.v - 1.0).abs() < 1e-12);
    assert!((n.distance - 0.5_f64.hypot(0.2)).abs() < 1e-12);
    let n = s.nearest_point(p3(0.7, -4.0, 0.0), tol(1e-5)).unwrap();
    assert_eq!(n.v, 0.0);
    assert!((n.u - 0.7).abs() < 1e-12);
    assert!((n.distance - 4.0).abs() < 1e-12);
    let n = s.nearest_point(p3(0.7, 9.0, 0.0), tol(1e-5)).unwrap();
    assert_eq!(n.v, 3.0);
    assert!((n.u - 0.7).abs() < 1e-12);
}

#[test]
fn at_just_under_and_just_over_an_edge() {
    let s = plane();
    let end = 2.0;
    let at = s.nearest_point(p3(end, 1.0, 0.3), tol(1e-5)).unwrap();
    assert_eq!(at.u, end);
    let under = s
        .nearest_point(p3(end - 1e-9, 1.0, 0.3), tol(1e-5))
        .unwrap();
    assert!(under.u < end && (under.u - (end - 1e-9)).abs() < 1e-12);
    let over = s
        .nearest_point(p3(end + 1e-9, 1.0, 0.3), tol(1e-5))
        .unwrap();
    assert_eq!(over.u, end);
    let at = s.nearest_point(p3(0.0, 1.0, 0.3), tol(1e-5)).unwrap();
    assert_eq!(at.u, 0.0);
    let under = s.nearest_point(p3(-1e-9, 1.0, 0.3), tol(1e-5)).unwrap();
    assert_eq!(under.u, 0.0);
    let over = s.nearest_point(p3(1e-9, 1.0, 0.3), tol(1e-5)).unwrap();
    assert!(over.u > 0.0 && (over.u - 1e-9).abs() < 1e-12);
}

#[test]
fn a_point_past_a_corner_gets_the_corner_exactly() {
    let s = plane();
    for (x, y, u, v) in [
        (-1.0, -1.0, 0.0, 0.0),
        (3.0, -1.0, 2.0, 0.0),
        (-1.0, 4.0, 0.0, 3.0),
        (3.0, 4.0, 2.0, 3.0),
    ] {
        let n = s.nearest_point(p3(x, y, 0.5), tol(1e-5)).unwrap();
        assert_eq!((n.u, n.v), (u, v));
        assert!((n.distance - dist(p3(x, y, 0.5), p3(u, v, 0.0))).abs() < 1e-12);
    }
}

#[test]
fn a_point_over_a_knot_line_is_not_a_tie() {
    let s = plane().insert_knot_u(1.0, 1).unwrap();
    let n = s.nearest_point(p3(1.0, 1.5, 0.3), tol(1e-5)).unwrap();
    assert!((n.u - 1.0).abs() < 1e-12 && (n.v - 1.5).abs() < 1e-12);
    let s = s.insert_knot_v(1.5, 1).unwrap();
    let n = s.nearest_point(p3(1.0, 1.5, 0.3), tol(1e-5)).unwrap();
    assert!((n.u - 1.0).abs() < 1e-12 && (n.v - 1.5).abs() < 1e-12);
    assert!((n.distance - 0.3).abs() < 1e-12);
}

#[test]
fn points_moved_off_a_free_form_surface_along_the_normal_come_back() {
    for rational in [false, true] {
        let s = freeform(rational);
        for i in 1..10 {
            for j in 1..10 {
                let (u, v) = (0.15 * f64::from(i), 0.2 * f64::from(j));
                let n = s.normal(u, v).unwrap();
                let on = s.point_at(u, v).unwrap();
                for t in [0.02, -0.02] {
                    let p = on + n * t;
                    let found = s.nearest_point(p, tol(1e-5)).unwrap();
                    assert!(dist(s.point_at(found.u, found.v).unwrap(), on) < 1e-7);
                    assert!((found.distance - t.abs()).abs() < 1e-9);
                    assert!((found.u - u).abs() < 1e-6 && (found.v - v).abs() < 1e-6);
                }
            }
        }
    }
}

#[test]
fn a_point_on_the_surface_has_distance_zero() {
    let s = freeform(true);
    for (u, v) in [(0.3, 0.7), (0.75, 0.5), (0.0, 0.0), (1.5, 2.0), (0.75, 2.0)] {
        let on = s.point_at(u, v).unwrap();
        let n = s.nearest_point(on, tol(1e-5)).unwrap();
        assert!(n.distance < 1e-9, "{u}, {v}: {}", n.distance);
    }
}

#[test]
fn free_form_surfaces_agree_with_the_sampler() {
    let mut rng = Lcg(7);
    let mut ties = 0;
    let mut asked = 0;
    for rational in [false, true] {
        let s = freeform(rational);
        for _ in 0..24 {
            let p = p3(
                -2.0 + 15.0 * rng.next(),
                -2.0 + 14.0 * rng.next(),
                -3.0 + 9.0 * rng.next(),
            );
            asked += 1;
            match s.nearest_point(p, tol(1e-5)) {
                Ok(_) => check(&s, p),
                Err(GeometryError::AmbiguousNearest { .. }) => ties += 1,
                Err(e) => panic!("{p:?}: {e}"),
            }
        }
    }
    assert!(ties * 10 <= asked, "{ties} ties of {asked}");
}

#[test]
fn points_near_the_ends_of_a_free_form_domain_agree_with_the_sampler() {
    let s = freeform(true);
    let mut rng = Lcg(11);
    for (u, v) in [
        (0.0, 0.0),
        (1.5, 0.0),
        (0.0, 2.0),
        (1.5, 2.0),
        (0.0, 1.0),
        (1.5, 1.0),
        (0.75, 0.0),
        (0.75, 2.0),
    ] {
        let on = s.point_at(u, v).unwrap();
        for _ in 0..3 {
            let p = on
                + geometry::Vector3::new(rng.next() - 0.5, rng.next() - 0.5, rng.next() - 0.5)
                    * 3.0;
            check(&s, p);
        }
    }
}

#[test]
fn the_foot_at_a_ridge_is_the_knot_line_exactly() {
    let s = groove();
    let n = s.nearest_point(p3(0.0, -1.0, 1.5), tol(1e-5)).unwrap();
    assert_eq!(n.u, 1.0);
    assert!((n.v - 1.5).abs() < 1e-12);
    assert!((n.distance - 1.0).abs() < 1e-12);
}

#[test]
fn at_just_under_and_just_over_the_ridge() {
    let s = groove();
    // The wall's foot is at `u = 1 + (x + y) / 2`; at zero it is the ridge.
    let at = s.nearest_point(p3(0.5, -0.5, 1.5), tol(1e-5)).unwrap();
    assert_eq!(at.u, 1.0);
    assert!((at.distance - FRAC_1_SQRT_2).abs() < 1e-12);
    let under = s
        .nearest_point(p3(0.5, -0.5 + 1e-9, 1.5), tol(1e-5))
        .unwrap();
    assert!(under.u > 1.0 && (under.u - (1.0 + 5e-10)).abs() < 1e-12);
    let over = s
        .nearest_point(p3(0.5, -0.5 - 1e-9, 1.5), tol(1e-5))
        .unwrap();
    assert_eq!(over.u, 1.0);
    let left = s
        .nearest_point(p3(-0.5, -0.5 + 1e-9, 1.5), tol(1e-5))
        .unwrap();
    assert!(left.u < 1.0 && (left.u - (1.0 - 5e-10)).abs() < 1e-12);
}

#[test]
fn a_point_between_the_walls_is_a_tie() {
    let s = groove();
    let err = s.nearest_point(p3(0.0, 2.0, 1.0), tol(1e-5)).unwrap_err();
    assert_eq!(
        err,
        GeometryError::AmbiguousNearest {
            point: p3(0.0, 2.0, 1.0)
        }
    );
}

#[test]
fn a_tie_is_a_distance_difference_within_the_tolerance() {
    // Off the middle by `a`, the walls are `a * sqrt(2)` apart in distance.
    let s = groove();
    let linear = 1e-3;
    let under = p3(0.9 * linear * FRAC_1_SQRT_2, 2.0, 1.0);
    assert!(matches!(
        s.nearest_point(under, tol(linear)),
        Err(GeometryError::AmbiguousNearest { .. })
    ));
    let over = p3(1.1 * linear * FRAC_1_SQRT_2, 2.0, 1.0);
    let n = s.nearest_point(over, tol(linear)).unwrap();
    assert!(n.u > 1.0);
    let over = p3(-1.1 * linear * FRAC_1_SQRT_2, 2.0, 1.0);
    let n = s.nearest_point(over, tol(linear)).unwrap();
    assert!(n.u < 1.0);
}

#[test]
fn a_tie_needs_the_feet_to_be_apart() {
    // The same foot found in two cells is one foot, whatever the tolerance.
    let s = groove().insert_knot_v(1.5, 1).unwrap();
    let n = s.nearest_point(p3(0.5, -0.5, 1.5), tol(1e-12)).unwrap();
    assert_eq!(n.u, 1.0);
    assert!((n.v - 1.5).abs() < 1e-12);
}

#[test]
fn a_point_on_the_symmetry_plane_of_a_trough_is_a_tie() {
    let s = trough();
    // The two feet are at `x = +-sqrt(y - 1/2)`.
    for y in [1.0, 2.0, 5.0] {
        let p = p3(0.0, y, 1.0);
        assert!(matches!(
            s.nearest_point(p, tol(1e-5)),
            Err(GeometryError::AmbiguousNearest { point }) if point == p
        ));
    }
    let n = s.nearest_point(p3(0.0, 0.25, 1.0), tol(1e-5)).unwrap();
    assert!((n.u - 0.5).abs() < 1e-9 && (n.distance - 0.25).abs() < 1e-9);
    let n = s.nearest_point(p3(0.2, 2.0, 1.0), tol(1e-5)).unwrap();
    assert!(n.u > 0.5);
}

#[test]
fn trough_points_agree_with_the_sampler() {
    let s = trough();
    let mut rng = Lcg(3);
    for _ in 0..20 {
        let p = p3(
            -2.0 + 4.0 * rng.next(),
            -2.0 + 6.0 * rng.next(),
            -1.0 + 5.0 * rng.next(),
        );
        check(&s, p);
    }
}

#[test]
fn a_closed_surface_returns_the_start_for_a_foot_on_the_seam() {
    let s = cylinder();
    let n = s.nearest_point(p3(2.0, 0.0, 1.0), tol(1e-5)).unwrap();
    assert_eq!(n.u, 0.0);
    assert!((n.v - 1.0).abs() < 1e-12);
    assert!((n.distance - 1.0).abs() < 1e-12);
    let after = s.nearest_point(p3(2.0, 1e-3, 1.0), tol(1e-5)).unwrap();
    assert!(after.u > 0.0 && after.u < 0.01);
    let before = s.nearest_point(p3(2.0, -1e-3, 1.0), tol(1e-5)).unwrap();
    assert!(before.u > 0.99 && before.u < 1.0);
    assert!((after.distance - (2.0_f64.hypot(1e-3) - 1.0)).abs() < 1e-9);
}

#[test]
fn a_foot_on_the_far_side_of_the_seam_is_the_same_foot() {
    let s = cylinder();
    for y in [1e-3, -1e-3, 0.5, -0.5] {
        let p = p3(3.0, y, 0.5);
        let n = s.nearest_point(p, tol(1e-5)).unwrap();
        let foot = s.point_at(n.u, n.v).unwrap();
        let theta = y.atan2(3.0);
        assert!(dist(foot, p3(theta.cos(), theta.sin(), 0.5)) < 1e-9);
    }
}

#[test]
fn closed_in_v_behaves_as_closed_in_u() {
    let s = cylinder_v();
    let n = s.nearest_point(p3(2.0, 0.0, 1.0), tol(1e-5)).unwrap();
    assert_eq!(n.v, 0.0);
    assert!((n.u - 1.0).abs() < 1e-12);
    let before = s.nearest_point(p3(2.0, -1e-3, 1.0), tol(1e-5)).unwrap();
    assert!(before.v > 0.99 && before.v < 1.0);
    let after = s.nearest_point(p3(2.0, 1e-3, 1.0), tol(1e-5)).unwrap();
    assert!(after.v > 0.0 && after.v < 0.01);
}

#[test]
fn a_point_on_the_axis_of_a_cylinder_is_a_tie() {
    let p = p3(0.0, 0.0, 1.0);
    assert!(matches!(
        cylinder().nearest_point(p, tol(1e-5)),
        Err(GeometryError::AmbiguousNearest { point }) if point == p
    ));
    assert!(matches!(
        cylinder_v().nearest_point(p, tol(1e-5)),
        Err(GeometryError::AmbiguousNearest { .. })
    ));
}

#[test]
fn cylinder_points_agree_with_the_sampler() {
    let mut rng = Lcg(5);
    for s in [cylinder(), cylinder_v()] {
        for _ in 0..16 {
            let p = p3(
                -3.0 + 6.0 * rng.next(),
                -3.0 + 6.0 * rng.next(),
                -1.0 + 4.0 * rng.next(),
            );
            if p.x.hypot(p.y) > 0.05 {
                check(&s, p);
            }
        }
    }
}

#[test]
fn the_corner_of_a_torus_closed_both_ways_is_the_start_of_both() {
    let s = torus(3.0, 1.0);
    let n = s.nearest_point(p3(5.0, 0.0, 0.0), tol(1e-5)).unwrap();
    assert_eq!((n.u, n.v), (0.0, 0.0));
    assert!((n.distance - 1.0).abs() < 1e-12);
    let inner = s.nearest_point(p3(1.0, 0.0, 0.0), tol(1e-5)).unwrap();
    assert!((inner.distance - 1.0).abs() < 1e-9);
    assert!((inner.u).abs() < 1e-9 && (inner.v - 0.5).abs() < 1e-9);
}

#[test]
fn a_torus_point_on_the_axis_or_the_tube_centre_circle_is_a_tie() {
    let s = torus(3.0, 1.0);
    for p in [
        p3(0.0, 0.0, 0.0),
        p3(0.0, 0.0, 2.0),
        p3(3.0, 0.0, 0.0),
        p3(0.0, 3.0, 0.0),
    ] {
        assert!(
            matches!(
                s.nearest_point(p, tol(1e-5)),
                Err(GeometryError::AmbiguousNearest { .. })
            ),
            "{p:?}"
        );
    }
}

#[test]
fn torus_points_agree_with_the_sampler() {
    let s = torus(3.0, 1.0);
    let mut rng = Lcg(9);
    for _ in 0..12 {
        let p = p3(
            -6.0 + 12.0 * rng.next(),
            -6.0 + 12.0 * rng.next(),
            -2.5 + 5.0 * rng.next(),
        );
        if p.x.hypot(p.y) > 0.2 && (p.x.hypot(p.y) - 3.0).hypot(p.z) > 0.2 {
            check(&s, p);
        }
    }
}

#[test]
fn a_foot_where_the_normal_is_undefined_is_that_error() {
    let s = triangle();
    let err = s.nearest_point(p3(1.0, 3.0, 1.0), tol(1e-5)).unwrap_err();
    assert!(matches!(err, GeometryError::UndefinedNormal { u, .. } if u == 1.0));
    let n = s.nearest_point(p3(1.0, 0.5, 1.0), tol(1e-5)).unwrap();
    assert!((n.distance - 1.0).abs() < 1e-12);
}

#[test]
fn a_point_that_is_not_finite_is_refused() {
    let s = plane();
    for p in [
        p3(f64::NAN, 0.0, 0.0),
        p3(0.0, f64::INFINITY, 0.0),
        p3(0.0, 0.0, f64::NEG_INFINITY),
    ] {
        assert_eq!(
            s.nearest_point(p, tol(1e-5)).unwrap_err(),
            GeometryError::NonFinitePoint
        );
    }
}

#[test]
fn a_distance_too_large_for_an_f64_overflows() {
    let s = plane();
    let p = p3(f64::MAX, f64::MAX, f64::MAX);
    assert_eq!(
        s.nearest_point(p, tol(1e-5)).unwrap_err(),
        GeometryError::Overflow
    );
}

#[test]
fn the_result_is_the_same_every_time() {
    let s = freeform(true);
    let p = p3(3.3, 4.1, 1.7);
    assert_eq!(s.nearest_point(p, tol(1e-5)), s.nearest_point(p, tol(1e-5)));
}

/// Two parallel walls `x = -1` and `x = 1` joined far below at `y = -7`, over `z` in
/// `[0, 3]`: the walls are 2 apart, and a point at `x` is `1 + x` from one and
/// `1 - x` from the other.
fn channel() -> NurbsSurface {
    let mut points = Vec::new();
    for (x, y) in [(-1.0, 1.0), (-1.0, -7.0), (1.0, -7.0), (1.0, 1.0)] {
        for z in [0.0, 3.0] {
            points.push(p3(x, y, z));
        }
    }
    NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0]),
        knots(1, &[0.0, 0.0, 3.0, 3.0]),
        points,
        vec![1.0; 8],
    )
    .unwrap()
}

#[test]
fn a_tie_at_exactly_the_tolerance_is_a_tie_and_over_it_is_not() {
    // Distances differ by `2 * x`; `x` and the tolerance are powers of two.
    let s = channel();
    let x = 2.0_f64.powi(-10);
    let linear = 2.0 * x;
    let at = p3(x, 0.5, 1.0);
    assert_eq!(
        s.nearest_point(at, tol(linear)).unwrap_err(),
        GeometryError::AmbiguousNearest { point: at }
    );
    let over = p3(x * (1.0 + 2.0_f64.powi(-20)), 0.5, 1.0);
    assert!(s.nearest_point(over, tol(linear)).unwrap().u > 2.0);
    let under = p3(x * (1.0 - 2.0_f64.powi(-20)), 0.5, 1.0);
    assert!(matches!(
        s.nearest_point(under, tol(linear)),
        Err(GeometryError::AmbiguousNearest { .. })
    ));
}

#[test]
fn feet_exactly_the_tolerance_apart_are_not_apart() {
    // The walls' feet are 2 apart; `>` the tolerance makes them two feet.
    let s = channel();
    let p = p3(2.0_f64.powi(-10), 0.5, 1.0);
    let n = s.nearest_point(p, tol(2.0)).unwrap();
    assert!(n.u > 2.0);
    assert!(matches!(
        s.nearest_point(p, tol(2.0 - 1e-9)),
        Err(GeometryError::AmbiguousNearest { .. })
    ));
}

#[test]
fn a_point_on_the_surface_at_a_knot_line_is_its_own_foot() {
    // The slope across the knot is exactly zero, and its bound too.
    let n = groove()
        .nearest_point(p3(0.0, 0.0, 1.5), tol(1e-5))
        .unwrap();
    assert_eq!(n.u, 1.0);
    assert_eq!(n.distance, 0.0);
    let n = plane()
        .insert_knot_v(1.5, 1)
        .unwrap()
        .nearest_point(p3(1.0, 1.5, 0.0), tol(1e-5))
        .unwrap();
    assert_eq!(n.v, 1.5);
    assert_eq!(n.distance, 0.0);
}

/// `s` with every control point shifted by `by`.
fn shifted(s: &NurbsSurface, by: Point3) -> NurbsSurface {
    let points = s.control_points().iter();
    let points = points.map(|q| p3(q.x + by.x, q.y + by.y, q.z + by.z));
    let (ku, kv) = (s.u_knots().clone(), s.v_knots().clone());
    NurbsSurface::new(ku, kv, points.collect(), s.weights().to_vec()).unwrap()
}

/// Asks about points of the surface on every knot line, each coordinate up to
/// two floats off as another way to the same point would leave it, and checks
/// that they come back at no distance.
fn assert_points_on_the_knot_lines_are_their_own_feet(s: &NurbsSurface) {
    let mut random = Lcg(7);
    let (ud, vd) = (s.u_domain(), s.v_domain());
    let mut lines: Vec<(bool, f64)> = Vec::new();
    lines.extend(s.u_knots().as_slice().iter().map(|&u| (true, u)));
    lines.extend(s.v_knots().as_slice().iter().map(|&v| (false, v)));
    lines.dedup();
    for (of_u, knot) in lines {
        for _ in 0..12 {
            let t = random.next();
            let (u, v) = if of_u {
                (knot, vd.start() + vd.length() * t)
            } else {
                (ud.start() + ud.length() * t, knot)
            };
            let mut nudge = |x: f64| x * (1.0 + (random.next() * 4.0 - 2.0) * f64::EPSILON);
            let on = s.point_at(u, v).unwrap();
            let p = p3(nudge(on.x), nudge(on.y), nudge(on.z));
            let found = s.nearest_point(p, tol(1e-5)).unwrap();
            assert!(
                found.distance <= 1e-10,
                "({u}, {v}) at {p:?} came back as {found:?}"
            );
        }
    }
}

#[test]
fn a_point_on_a_curved_surface_at_a_knot_line_is_its_own_foot() {
    // What is left of the distance is rounding, of the size of the coordinates
    // and not of the distance, so it can point either way across the knot.
    for s in [torus(3.0, 1.0), torus(597.7, 221.3), freeform(true)] {
        assert_points_on_the_knot_lines_are_their_own_feet(&s);
        let by = p3(4.0, 4000.0, -40.0);
        assert_points_on_the_knot_lines_are_their_own_feet(&shifted(&s, by));
    }
}

#[test]
fn a_point_just_past_a_ridge_far_from_the_origin_gets_a_foot_past_it() {
    // One float of the coordinates and up, on either wall and under the ridge.
    let s = shifted(&groove(), p3(1024.0, 1024.0, 0.0));
    let step = 1024.0 * f64::EPSILON;
    for off in [1.0, 2.0, 16.0, 1024.0].map(|n| n * step) {
        for side in [-1.0, 1.0] {
            let on = p3(1024.0 + side * off, 1024.0 + off, 1.5);
            let found = s.nearest_point(on, tol(1e-5)).unwrap();
            let error = (found.u - (1.0 + side * off)).abs();
            assert!(error <= 2.0 * step, "{side} {off} {found:?}");
        }
        let under = p3(1024.0, 1024.0 - off, 1.5);
        assert_eq!(s.nearest_point(under, tol(1e-5)).unwrap().u, 1.0);
    }
}

#[test]
fn a_foot_that_only_rounding_lets_through_is_not_a_tie_with_the_right_one() {
    // The parabola `y = x^2 / 2` with a knot at `x = u = 0`, in a sheet so far
    // up the z axis that rounding there is more than the slope at the knot. The
    // point is beside the centre of curvature at the knot: the distance falls
    // by 1e-12 from there to the foot, 1.2e-3 away.
    let far = (1_u64 << 20) as f64;
    let mut points = Vec::new();
    for (x, y) in [(-1.0, 0.5), (-0.5, 0.0), (0.5, 0.0), (1.0, 0.5)] {
        for z in [0.0, 2.0] {
            points.push(p3(x, y, far + z));
        }
    }
    let s = NurbsSurface::new(
        knots(2, &[-1.0, -1.0, -1.0, 0.0, 1.0, 1.0, 1.0]),
        knots(1, &[0.0, 0.0, 2.0, 2.0]),
        points,
        vec![1.0; 8],
    )
    .unwrap();
    let off = 1e-9_f64;
    let foot = (2.0 * off).cbrt();
    for side in [-1.0, 1.0] {
        let p = p3(side * off, 1.0, far + 1.0);
        let found = s.nearest_point(p, tol(1e-5)).unwrap();
        assert!((found.u - side * foot).abs() <= 1e-5, "{found:?}");
    }
}

#[test]
fn a_foot_that_only_rounding_lets_through_must_be_nearer_by_more_than_the_tolerance() {
    // Three quarters of a torus. From a point of the circle along its top, on
    // the knot line `v = 0.25`, the end at `u = 0.75` is a foot as well. The
    // foot at the point itself is one only up to rounding for some points: the
    // tolerance of 5, less than the 5.7 between the ends, then gives the end.
    let whole = shifted(&torus(3.0, 1.0), p3(4.0, 4000.0, -40.0));
    let (s, _) = whole.split_at_u(0.75).unwrap();
    let mut checked = 0;
    for i in 1..60 {
        let on = s.point_at(0.25 * f64::from(i) / 60.0, 0.25).unwrap();
        let at = |linear: f64| s.nearest_point(on, tol(linear)).unwrap();
        let (near, end) = (at(1e-5), at(5.0));
        assert!(near.distance <= 1e-10, "{near:?}");
        if end.u == 0.75 {
            let nearer_by = end.distance - near.distance;
            assert_eq!(at(nearer_by), end);
            assert_eq!(at(nearer_by.next_down()), near);
            checked += 1;
        }
    }
    assert!(checked > 0);
}

/// How much higher the sheets of `creased_sheets` are at the crease than one
/// away from it.
const CREASE: f64 = 1.0 / (1_u64 << 36) as f64;

/// Two sheets, `y = h` over `x` in `[-4, 1]` and `y = -h` over `[-1, 1]`, with
/// `z` in `[0, 3]`, joined by a wall at `x = 1`. Each has a knot line at
/// `x = 0`, `u = 1` and `u = 4`, creased away from the other by `CREASE`.
fn creased_sheets(h: f64) -> NurbsSurface {
    let mut points = Vec::new();
    let low = h - CREASE;
    let row = [
        (-4.0, low),
        (0.0, h),
        (1.0, low),
        (1.0, -low),
        (0.0, -h),
        (-1.0, -low),
    ];
    for (x, y) in row {
        for z in [0.0, 3.0] {
            points.push(p3(x, y, z));
        }
    }
    NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0]),
        knots(1, &[0.0, 0.0, 3.0, 3.0]),
        points,
        vec![1.0; 12],
    )
    .unwrap()
}

#[test]
fn two_feet_that_only_rounding_lets_through_can_be_a_tie() {
    // The point is between the creases, six tolerances apart. From either one
    // the distance falls across the knot line, by a slope over the bound of a
    // sure foot (1e-12) but less than rounding could leave. The only sure foot
    // is on the wall, at a distance of 1.
    let linear = 2.0_f64.powi(-17);
    let h = 3.0 * linear;
    let s = creased_sheets(h);
    let midway = p3(0.0, 0.0, 1.5);
    assert_eq!(
        s.nearest_point(midway, tol(linear)).unwrap_err(),
        GeometryError::AmbiguousNearest { point: midway }
    );

    // The wall wins once the creases are not nearer by more than the
    // tolerance, which a sure foot there would not allow.
    let wall = s.nearest_point(midway, tol(1.0)).unwrap();
    assert_eq!((wall.u, wall.distance), (2.5, 1.0));

    // The distances differ by twice the height: a tie at exactly the
    // tolerance (`<=`), and none over it.
    let at = |y: f64| s.nearest_point(p3(0.0, y, 1.5), tol(linear));
    let half = linear / 2.0;
    for side in [-1.0, 1.0] {
        for tied in [half.next_down(), half] {
            let found = at(side * tied);
            assert!(
                matches!(found, Err(GeometryError::AmbiguousNearest { .. })),
                "{side} {tied} {found:?}"
            );
        }
        let over = half * (1.0 + 2.0_f64.powi(-20));
        let found = at(side * over).unwrap();
        assert_eq!(found.u, if side > 0.0 { 1.0 } else { 4.0 });
        assert_eq!(found.distance, h - over);
    }
}

#[test]
fn two_edges_exactly_the_tolerance_apart_are_closed() {
    // `plane` is 2 wide in `u`: closed at a tolerance of 2 (`<=`), where the
    // end of the domain is a seam and a foot past it is no foot; open just
    // under.
    let s = plane();
    let p = p3(2.5, 1.0, 0.2);
    assert!(s.nearest_point(p, tol(2.0)).is_err());
    assert_eq!(s.nearest_point(p, tol(2.0 - 1e-9)).unwrap().u, 2.0);
}
