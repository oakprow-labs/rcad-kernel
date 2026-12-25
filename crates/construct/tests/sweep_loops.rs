//! `sweep_loops`: the loops of one profile swept at one row of sections.
//!
//! The oracle: a rigid placement is an affine map of the profile's plane, and
//! interpolation through the placed profiles at the same parameters is one for
//! each `v`. So a point of any loop keeps its barycentric coordinates among
//! three points of another, at every `v`, and the loops cannot cross.

use crate::common::{p, v};
use construct::{ConstructError, FrameRule, Sweep, SweepLimits, SweepStop, sweep, sweep_loops};
use fit::FitTolerance;
use geometry::{Circle, Curve, Frame, ParameterRange, Point3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use std::f64::consts::TAU;

fn tol() -> Tolerance {
    Tolerance::default()
}

/// Leaves the origin along x, bends one way and then the other.
fn s_bend() -> NurbsCurve {
    let knots = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
    let poles = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [20.0, 10.0]];
    let poles = poles.map(|[x, y]| p(x, y, 0.0)).to_vec();
    NurbsCurve::new(knots, poles, vec![1.0; 4]).unwrap()
}

/// A circle about the start of the S bend, square to it.
fn ring(radius: f64) -> Vec<NurbsCurve> {
    let frame = Frame::new(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), tol()).unwrap();
    let turn = ParameterRange::new(0.0, TAU).unwrap();
    let circle = Circle::new(frame, radius, turn, tol()).unwrap();
    vec![NurbsCurve::from_circle(&circle).unwrap()]
}

fn limits(tolerance: f64) -> SweepLimits {
    SweepLimits::new(FitTolerance::new(tolerance).unwrap())
}

fn upright() -> FrameRule {
    FrameRule::FixedDirection(v(0.0, 0.0, 1.0))
}

fn point(side: &NurbsSurface, fraction: f64, v: f64) -> Point3 {
    let u = side.u_domain();
    side.point_at(u.start() + u.length() * fraction, v).unwrap()
}

/// Every point of `inner` is where its barycentric coordinates among three
/// points of `outer` put it, at every `v`.
fn assert_carried_together(outer: &Sweep, inner: &Sweep) {
    let outer = &outer.loft.pieces()[0].surfaces[0];
    let inner = &inner.loft.pieces()[0].surfaces[0];
    let thirds = [0.0, 1.0 / 3.0, 2.0 / 3.0];
    let start = thirds.map(|f| point(outer, f, 0.0));
    let (a, b) = (start[1] - start[0], start[2] - start[0]);
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    for i in 0..16 {
        let fraction = f64::from(i) / 16.0;
        let q = point(inner, fraction, 0.0) - start[0];
        let (qa, qb) = (q.dot(a), q.dot(b));
        let determinant = aa * bb - ab * ab;
        let s = (qa * bb - qb * ab) / determinant;
        let t = (qb * aa - qa * ab) / determinant;
        for k in 0..=200 {
            let v = f64::from(k) / 200.0;
            let now = thirds.map(|f| point(outer, f, v));
            let want = now[0] + (now[1] - now[0]) * s + (now[2] - now[0]) * t;
            let off = (point(inner, fraction, v) - want).length();
            assert!(off < 1e-9, "at {fraction}, {v}: {off}");
        }
    }
}

#[test]
fn one_loop_is_the_sweep_of_it() {
    let path = s_bend();
    let alone = sweep(&ring(1.0), &path, upright(), limits(1e-3), tol()).unwrap();
    let together = sweep_loops(&[ring(1.0)], &path, upright(), limits(1e-3), tol()).unwrap();
    assert_eq!(together, [alone]);
}

/// Radius 1 and 0.5 need different sections on their own.
#[test]
fn every_loop_is_swept_at_the_same_sections() {
    let path = s_bend();
    for inner in [0.5, 0.999] {
        let loops = [ring(1.0), ring(inner)];
        let swept = sweep_loops(&loops, &path, upright(), limits(2e-3), tol()).unwrap();
        let [outer, hole] = swept.as_slice() else {
            panic!("a sweep for each loop");
        };
        assert_eq!(outer.section_parameters, hole.section_parameters);
        assert!(outer.max_sampled_error <= 2e-3);
        assert_eq!(outer.max_sampled_error, hole.max_sampled_error);
        assert_carried_together(outer, hole);
    }
}

#[test]
fn no_loop_or_an_empty_one_is_refused() {
    let path = s_bend();
    for loops in [vec![], vec![ring(1.0), vec![]]] {
        let result = sweep_loops(&loops, &path, upright(), limits(1e-3), tol());
        assert_eq!(result.unwrap_err(), ConstructError::NoSegments);
    }
}

/// The first split of an arc of radius 1 over `[0, 1]` leaves sections 0.125
/// rad apart. A segment toward the centre from 0.2 moves by the chord of that
/// at most, 0.2 times what a segment from 1 moves. A linear tolerance over the
/// shorter chord stalls (`<`), though the longer loop could be split. The
/// chord itself cannot be built from outside: the placed points differ from
/// the closed form in their last bits.
#[test]
fn a_split_too_close_for_any_one_loop_stalls() {
    let chord = 0.2 * 0.124_918_635_684_760_4;
    let run = |linear: f64, loops: &[Vec<NurbsCurve>]| {
        let tolerance = Tolerance::new(linear, 1e-11).unwrap();
        let frame = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol());
        let turn = ParameterRange::new(0.0, 1.0).unwrap();
        let path = Circle::new(frame.unwrap(), 1.0, turn, tolerance).unwrap();
        let inward = FrameRule::RotationMinimising {
            start: v(-1.0, 0.0, 0.0),
        };
        let limits = limits(1e-300).with_max_added_sections(1);
        match sweep_loops(loops, &path, inward, limits, tolerance) {
            Err(ConstructError::SweepToleranceNotMet {
                reason, sections, ..
            }) => (reason, sections),
            other => panic!("{other:?}"),
        }
    };
    let segment = |from: f64, to: f64| {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let ends = vec![p(from, 0.0, 0.0), p(to, 0.0, 0.0)];
        vec![NurbsCurve::new(knots, ends, vec![1.0; 2]).unwrap()]
    };
    let both = [segment(1.0, 0.5), segment(0.2, 0.1)];
    let over = chord * (1.0 + 1e-9);
    assert_eq!(run(over, &both), (SweepStop::Stalled, 5));
    assert_eq!(run(chord * (1.0 - 1e-9), &both), (SweepStop::Budget, 6));
    assert_eq!(run(over, &both[..1]), (SweepStop::Budget, 6));
}
