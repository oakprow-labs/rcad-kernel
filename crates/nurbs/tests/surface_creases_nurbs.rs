//! Creases of spline surfaces, on nets whose folds
//! and normals are worked out by hand.

use geometry::{NormalScale, Point3};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsSurface, SurfaceCrease, SurfaceDirection, find_surface_creases};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn scale() -> NormalScale {
    NormalScale::new(1.0, 1.0, 1.0).unwrap()
}

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

/// Control point `(i, j)` is `a[i] + b[j]`, index `i * nv + j`. Degree 1 in both parameters with knots `0 0 1 2 2` and `0 0 1 2 2`:
/// every cell is a parallelogram, so each is planar.
fn translational(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> NurbsSurface {
    let mut points = Vec::new();
    for p in a {
        for q in b {
            points.push(Point3::new(p[0] + q[0], p[1] + q[1], p[2] + q[2]));
        }
    }
    NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]),
        knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]),
        points,
        vec![1.0; 9],
    )
    .unwrap()
}

/// A fold in each direction. `A(u)` has segments `(1,0,0)` then
/// `(0,0,1)`; `B(v)` has `(0,1,0)` then `(0,1,1)`; `S_u = A'`, `S_v = B'`.
/// Across `u = 1` the normals are, for `v < 1`, `(0,0,1)` and `(-1,0,0)`
/// (90 degrees), and for `v > 1`, `(0,-1,1)/sqrt 2` and `(-1,0,0)` (also 90).
/// Across `v = 1` they are, for `u < 1`, `(0,0,1)` and `(0,-1,1)/sqrt 2` (45
/// degrees), and for `u > 1`, `(-1,0,0)` twice (0). The largest is first met
/// at the start of the line, so `at` is 0.
#[test]
fn a_fold_in_each_direction() {
    let surface = translational(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 1.0]],
        [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 2.0, 1.0]],
    );
    let found = find_surface_creases(&surface, FRAC_PI_4 - 1e-12, &scale(), tol()).unwrap();
    assert_eq!(found.skipped, 0);
    assert_eq!(found.creases.len(), 2);
    let (u, v) = (found.creases[0], found.creases[1]);
    assert_eq!(
        (u.direction, u.parameter, u.at),
        (SurfaceDirection::U, 1.0, 0.0)
    );
    assert_eq!(
        (v.direction, v.parameter, v.at),
        (SurfaceDirection::V, 1.0, 0.0)
    );
    assert!((u.angle - FRAC_PI_2).abs() <= 4e-16, "{}", u.angle);
    assert!((v.angle - FRAC_PI_4).abs() <= 4e-16, "{}", v.angle);

    // Between the two angles only the `u` line is a crease.
    let between = find_surface_creases(&surface, 1.0, &scale(), tol()).unwrap();
    assert_eq!(between.creases.len(), 1);
    assert_eq!(between.creases[0].direction, SurfaceDirection::U);
    // Above the largest, none.
    assert!(
        find_surface_creases(&surface, FRAC_PI_2 + 1e-12, &scale(), tol())
            .unwrap()
            .creases
            .is_empty()
    );
}

/// A crease only along `v` (the `u` lines are straight): a net of 2 by
/// 3 points, `u` degree 1 on `0 0 1 1`, `v` degree 1 on `0 0 1 2 2`, `x = 3 i`,
/// `(y, z) = (0,0), (1,0), (1,1)`. `S_u = (3,0,0)`, `S_v = (0,1,0)` then
/// `(0,0,1)`: normals `(0,0,1)` and `(0,-1,0)`, 90 degrees.
#[test]
fn a_fold_in_v_only() {
    let yz = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0]];
    let mut points = Vec::new();
    for i in 0..2 {
        for q in yz {
            points.push(Point3::new(3.0 * f64::from(i), q[0], q[1]));
        }
    }
    let surface = NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]),
        points,
        vec![1.0; 6],
    )
    .unwrap();
    let found = find_surface_creases(&surface, FRAC_PI_2, &scale(), tol()).unwrap();
    assert_eq!(found.creases.len(), 1);
    let crease: SurfaceCrease = found.creases[0];
    assert_eq!(
        (crease.direction, crease.parameter, crease.at),
        (SurfaceDirection::V, 1.0, 0.0)
    );
    assert!((crease.angle - FRAC_PI_2).abs() <= 4e-16);
}

/// A half cylinder from two rational quarter arcs (degree 2, knots
/// `0 0 0 1 1 2 2 2`) and a line (degree 1, `0 0 1 1`): the break at `u = 1`
/// has the same normal on both sides up to rounding, so no crease.
#[test]
fn a_cylinder_in_two_arcs_has_a_break_and_no_crease() {
    let xy = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]];
    let w = [1.0, FRAC_1_SQRT_2, 1.0, FRAC_1_SQRT_2, 1.0];
    let mut points = Vec::new();
    let mut weights = Vec::new();
    for (i, p) in xy.iter().enumerate() {
        for z in [0.0, 1.0] {
            points.push(Point3::new(p[0], p[1], z));
            weights.push(w[i]);
        }
    }
    let surface = NurbsSurface::new(
        knots(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]),
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        points,
        weights,
    )
    .unwrap();
    let found = find_surface_creases(&surface, 1e-11, &scale(), tol()).unwrap();
    assert!(found.creases.is_empty());
    assert_eq!(found.skipped, 0);
}

/// A collapsed side: the net's `j = 0` points are all the origin, so
/// `S_u = 0` along `v = 0` and the normal is undefined there. `P(u, v) = v Q(u)`
/// for the polyline `Q = (-1,1,0), (0,1,0), (0,1,1)`: `S_u = v Q'`, `S_v = Q`,
/// and at `u = 1` the normals are `(0,0,1)` and `(-1,0,0)` for every `v > 0`.
/// One position (`v = 0`) is skipped, and `at` is the next, `1/8`.
#[test]
fn a_collapsed_side_is_skipped() {
    let q = [[-1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 1.0]];
    let mut points = Vec::new();
    for p in q {
        points.push(Point3::new(0.0, 0.0, 0.0));
        points.push(Point3::new(p[0], p[1], p[2]));
    }
    let surface = NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]),
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
        points,
        vec![1.0; 6],
    )
    .unwrap();
    let found = find_surface_creases(&surface, FRAC_PI_2, &scale(), tol()).unwrap();
    assert_eq!(found.skipped, 1);
    assert_eq!(found.creases.len(), 1);
    let crease = found.creases[0];
    assert_eq!(
        (crease.direction, crease.parameter, crease.at),
        (SurfaceDirection::U, 1.0, 0.125)
    );
    assert!((crease.angle - FRAC_PI_2).abs() <= 4e-16);
}

/// A `v` break one ulp before the end of the domain: an inner sample of the
/// last span rounds to the end itself. It must still be read inside the span,
/// not past the end of the domain.
#[test]
fn a_break_one_ulp_before_the_end_is_sampled_inside_its_span() {
    let near_end = 2.0f64.next_down();
    let a = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 1.0]];
    let vs = [0.0, 1.0, near_end, 2.0];
    let mut points = Vec::new();
    for p in a {
        for v in vs {
            points.push(Point3::new(p[0], p[1] + v, p[2]));
        }
    }
    let surface = NurbsSurface::new(
        knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]),
        knots(1, &[0.0, 0.0, 1.0, near_end, 2.0, 2.0]),
        points,
        vec![1.0; 12],
    )
    .unwrap();
    let found = find_surface_creases(&surface, 0.1, &scale(), tol()).unwrap();
    assert_eq!(found.creases.len(), 1);
    assert_eq!(found.creases[0].direction, SurfaceDirection::U);
    assert_eq!(found.creases[0].parameter, 1.0);
    assert!((found.creases[0].angle - FRAC_PI_2).abs() < 1e-12);
    let pieces = surface.split_at_creases(0.1, &scale(), tol()).unwrap();
    assert_eq!(pieces.len(), 2);
}

/// `s` with `u` and `v` swapped: knots and degrees exchanged, control point
/// `(i, j)` moved to `(j, i)`.
fn transposed(s: &NurbsSurface) -> NurbsSurface {
    let (nu, nv) = (
        s.u_knots().control_point_count(),
        s.v_knots().control_point_count(),
    );
    let at = |k: usize| (k % nu) * nv + k / nu;
    NurbsSurface::new(
        s.v_knots().clone(),
        s.u_knots().clone(),
        (0..nu * nv).map(|k| s.control_points()[at(k)]).collect(),
        (0..nu * nv).map(|k| s.weights()[at(k)]).collect(),
    )
    .unwrap()
}

/// The same surface with its parameters swapped has the same creases, each on
/// the other parameter, with the same angle and position bit for bit: the two
/// normals change sign together, which leaves their angle as it was. The
/// skipped count is the same too, so a collapsed side counts in either
/// direction. Creases are listed `u` lines first, so the order changes.
#[test]
fn swapping_u_and_v_swaps_the_directions() {
    let flip = |d| match d {
        SurfaceDirection::U => SurfaceDirection::V,
        SurfaceDirection::V => SurfaceDirection::U,
    };
    let bits = |c: &SurfaceCrease| {
        (
            c.direction,
            c.parameter.to_bits(),
            c.angle.to_bits(),
            c.at.to_bits(),
        )
    };
    let collapsed = {
        let q = [[-1.0, 1.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 1.0]];
        let points = q
            .iter()
            .flat_map(|p| [Point3::new(0.0, 0.0, 0.0), Point3::new(p[0], p[1], p[2])])
            .collect();
        NurbsSurface::new(
            knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]),
            knots(1, &[0.0, 0.0, 1.0, 1.0]),
            points,
            vec![1.0; 6],
        )
        .unwrap()
    };
    let folds = translational(
        [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 1.0]],
        [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 2.0, 1.0]],
    );
    for (surface, angle, count, skipped) in [
        (folds, FRAC_PI_4 - 1e-12, 2, 0),
        (collapsed, FRAC_PI_2, 1, 1),
    ] {
        let found = find_surface_creases(&surface, angle, &scale(), tol()).unwrap();
        let swapped = find_surface_creases(&transposed(&surface), angle, &scale(), tol()).unwrap();
        assert_eq!((found.creases.len(), found.skipped), (count, skipped));
        assert_eq!(swapped.skipped, found.skipped);
        let mut expected: Vec<_> = found
            .creases
            .iter()
            .map(|c| SurfaceCrease {
                direction: flip(c.direction),
                ..*c
            })
            .collect();
        expected.sort_by_key(|c| c.direction == SurfaceDirection::V);
        assert_eq!(
            swapped.creases.iter().map(bits).collect::<Vec<_>>(),
            expected.iter().map(bits).collect::<Vec<_>>()
        );
    }
}
