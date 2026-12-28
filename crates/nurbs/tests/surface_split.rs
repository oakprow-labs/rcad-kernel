//! Cutting a spline surface: at one parameter, and at every crease.

use geometry::{NormalScale, Point3, Surface};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsError, NurbsSurface, find_surface_creases};
use std::f64::consts::FRAC_PI_4;

const EPS: f64 = f64::EPSILON;

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

/// Degrees 3 and 2, weights that are not a product of a `u` and a `v` part,
/// a double `u` knot at 0.75 and a single `v` knot at 0.5. Size 20.
fn net() -> NurbsSurface {
    let w = [1.0, 2.0, 0.5, 1.5, 0.75, 3.0, 1.25, 0.625, 2.25];
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..6usize {
        for j in 0..4usize {
            points.push(Point3::new(
                (2 * i) as f64 + ((3 * i + 5 * j) % 7) as f64 / 8.0,
                (3 * j) as f64 + ((5 * i + 2 * j) % 5) as f64 / 4.0,
                ((2 * i * i + 3 * j) % 9) as f64 / 2.0,
            ));
            weights.push(w[(4 * i + 3 * j + i * j) % 9]);
        }
    }
    NurbsSurface::new(
        knots(3, &[0.0, 0.0, 0.0, 0.0, 0.75, 0.75, 1.5, 1.5, 1.5, 1.5]),
        knots(2, &[0.0, 0.0, 0.0, 0.5, 2.0, 2.0, 2.0]),
        points,
        weights,
    )
    .unwrap()
}

/// The piece has the surface's points at its own parameters.
#[track_caller]
fn assert_part(piece: &NurbsSurface, whole: &NurbsSurface) {
    let (ud, vd) = (piece.u_domain(), piece.v_domain());
    for i in 0..=16 {
        for j in 0..=16 {
            let u = ud.start() + ud.length() * f64::from(i) / 16.0;
            let v = vd.start() + vd.length() * f64::from(j) / 16.0;
            let (p, q) = (piece.point_at(u, v).unwrap(), whole.point_at(u, v).unwrap());
            assert!((p - q).length() <= 16.0 * EPS * 20.0, "({u}, {v})");
        }
    }
}

// 36. Between knots, at a knot that is not yet there `degree` times, and an
// ulp from an end.
#[test]
fn pieces_are_parts_of_the_surface_and_share_a_row() {
    let s = net();
    let nv = 4;
    for u in [0.25, 0.75, 1.0, 0.0f64.next_up(), 1.5f64.next_down()] {
        let (a, b) = s.split_at_u(u).unwrap();
        assert_eq!((a.u_domain().start(), a.u_domain().end()), (0.0, u));
        assert_eq!((b.u_domain().start(), b.u_domain().end()), (u, 1.5));
        assert_eq!((a.v_knots(), b.v_knots()), (s.v_knots(), s.v_knots()));
        let end = a.weights().len() - nv;
        assert_eq!(a.control_points()[end..], b.control_points()[..nv]);
        assert_eq!(a.weights()[end..], b.weights()[..nv]);
        assert_part(&a, &s);
        assert_part(&b, &s);
    }
    for v in [0.25, 0.5, 1.0, 0.0f64.next_up(), 2.0f64.next_down()] {
        let (a, b) = s.split_at_v(v).unwrap();
        assert_eq!((a.v_domain().start(), a.v_domain().end()), (0.0, v));
        assert_eq!((b.v_domain().start(), b.v_domain().end()), (v, 2.0));
        assert_eq!((a.u_knots(), b.u_knots()), (s.u_knots(), s.u_knots()));
        let last = |s: &NurbsSurface, first: bool| -> Vec<(Point3, f64)> {
            let n = s.v_knots().control_point_count();
            let j = if first { 0 } else { n - 1 };
            (0..6)
                .map(|i| (s.control_points()[i * n + j], s.weights()[i * n + j]))
                .collect()
        };
        assert_eq!(last(&a, false), last(&b, true));
        assert_part(&a, &s);
        assert_part(&b, &s);
    }
}

// 37. The ends, outside and NaN.
#[test]
fn a_split_must_be_strictly_inside() {
    let s = net();
    for u in [0.0, 1.5, -0.1, 1.6, f64::NAN, f64::INFINITY] {
        assert!(
            matches!(s.split_at_u(u), Err(NurbsError::KnotNotInside { .. })),
            "{u}"
        );
    }
    for v in [0.0, 2.0, -0.1, 2.1, f64::NAN, f64::INFINITY] {
        assert!(
            matches!(s.split_at_v(v), Err(NurbsError::KnotNotInside { .. })),
            "{v}"
        );
    }
}

/// `A(u) + B(v)` of degree 1: folds of 90 degrees at `u = 1` and 45 at `v = 1`.
fn folded() -> NurbsSurface {
    let a = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 1.0]];
    let b = [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 2.0, 1.0]];
    let points = a
        .iter()
        .flat_map(|p| b.map(|q| Point3::new(p[0] + q[0], p[1] + q[1], p[2] + q[2])))
        .collect();
    let k = knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]);
    NurbsSurface::new(k.clone(), k, points, vec![1.0; 9]).unwrap()
}

// 38. One strip per `u` crease and one more, each cut at every `v` crease.
#[test]
fn creases_cut_the_surface_into_smooth_pieces() {
    let (s, tol) = (folded(), Tolerance::default());
    let scale = NormalScale::new(1.0, 1.0, 1.0).unwrap();
    let pieces = s.split_at_creases(FRAC_PI_4 - 1e-12, &scale, tol).unwrap();
    assert_eq!(pieces.iter().map(Vec::len).collect::<Vec<_>>(), [2, 2]);
    for (i, strip) in pieces.iter().enumerate() {
        for (j, piece) in strip.iter().enumerate() {
            let (u, v) = (piece.u_domain(), piece.v_domain());
            assert_eq!((u.start(), u.end()), (i as f64, i as f64 + 1.0));
            assert_eq!((v.start(), v.end()), (j as f64, j as f64 + 1.0));
            assert!(piece.u_breaks().is_empty() && piece.v_breaks().is_empty());
            assert_part(piece, &s);
        }
    }
    // Only the 90 degree fold.
    let pieces = s.split_at_creases(1.0, &scale, tol).unwrap();
    assert_eq!(pieces.iter().map(Vec::len).collect::<Vec<_>>(), [1, 1]);
    for piece in pieces.iter().flatten() {
        let left = find_surface_creases(piece, 1.0, &scale, tol).unwrap();
        assert!(left.creases.is_empty());
    }
    // None: the surface itself.
    assert_eq!(s.split_at_creases(2.0, &scale, tol).unwrap(), [[s]]);
}

// Two creases in one direction: a step, degree 1 on `0 0 1 2 3 3` with
// segments `(1,0,0)`, `(0,0,1)`, `(1,0,0)`, swept along `y` at degree 1.
// Folds of 90 degrees at 1 and 2. Every crease is cut, in order: in `u`, and
// with the parameters swapped, in `v`.
#[test]
fn two_creases_in_one_direction_give_three_pieces() {
    let a = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [2.0, 1.0]];
    let (step, sweep) = (
        knots(1, &[0.0, 0.0, 1.0, 2.0, 3.0, 3.0]),
        knots(1, &[0.0, 0.0, 1.0, 1.0]),
    );
    let in_u = NurbsSurface::new(
        step.clone(),
        sweep.clone(),
        a.iter()
            .flat_map(|p| [0.0, 1.0].map(|y| Point3::new(p[0], y, p[1])))
            .collect(),
        vec![1.0; 8],
    )
    .unwrap();
    let in_v = NurbsSurface::new(
        sweep,
        step,
        [0.0, 1.0]
            .iter()
            .flat_map(|&y| a.map(|p| Point3::new(p[0], y, p[1])))
            .collect(),
        vec![1.0; 8],
    )
    .unwrap();
    let (tol, scale) = (
        Tolerance::default(),
        NormalScale::new(1.0, 1.0, 1.0).unwrap(),
    );
    let pieces = in_u.split_at_creases(FRAC_PI_4, &scale, tol).unwrap();
    assert_eq!(pieces.iter().map(Vec::len).collect::<Vec<_>>(), [1, 1, 1]);
    for (i, strip) in pieces.iter().enumerate() {
        let (u, v) = (strip[0].u_domain(), strip[0].v_domain());
        assert_eq!((u.start(), u.end()), (i as f64, i as f64 + 1.0));
        assert_eq!((v.start(), v.end()), (0.0, 1.0));
        assert_part(&strip[0], &in_u);
    }
    let pieces = in_v.split_at_creases(FRAC_PI_4, &scale, tol).unwrap();
    assert_eq!(pieces.iter().map(Vec::len).collect::<Vec<_>>(), [3]);
    for (j, piece) in pieces[0].iter().enumerate() {
        let (u, v) = (piece.u_domain(), piece.v_domain());
        assert_eq!((u.start(), u.end()), (0.0, 1.0));
        assert_eq!((v.start(), v.end()), (j as f64, j as f64 + 1.0));
        assert_part(piece, &in_v);
    }
}
