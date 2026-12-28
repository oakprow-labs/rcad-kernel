//! The range limit of `Body::transform` (task G2).
//!
//! The limit is the dynamic range of docs/design.md: no coordinate of a moved
//! vertex may be `1e11` times the linear tolerance or more from the origin.
//! It is the `f64` product `1e11 * tolerance.linear()`, which for the default
//! `1e-5` is `1000000.0000000001`, not `1e6`. Strictly under passes; exactly
//! at it and over it are `TooFarFromOrigin`, and the body is unchanged.
//!
//! The blocks are placed with a corner at the origin and the rest of the block
//! on the side the move comes from, so the farthest coordinate after the move
//! is the translation itself, with no rounding.
//!
//! Written before the implementation, against a stub.

use geometry::{Frame, Point3, RigidTransform, Vector3};
use numeric::Tolerance;
use rcad_topology::{Body, TopologyError};
use test_bodies::{block, world};

fn limit(tolerance: Tolerance) -> f64 {
    1e11 * tolerance.linear()
}

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(origin[0], origin[1], origin[2]),
        Vector3::new(z[0], z[1], z[2]),
        Vector3::new(x[0], x[1], x[2]),
        Tolerance::default(),
    )
    .unwrap()
}

fn translation(t: [f64; 3]) -> RigidTransform {
    RigidTransform::new(frame(t, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]))
}

/// A unit block with a corner at the origin, on the negative side of every
/// axis if `negative`, else on the positive side.
fn unit_block(negative: bool, tolerance: Tolerance) -> Body {
    let placement = if negative {
        frame([-1.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
    } else {
        world()
    };
    block([1.0; 3], &placement, tolerance).unwrap().body
}

fn record(body: &Body) -> String {
    format!("{:?}", body.record().unwrap())
}

/// The largest coordinate of any vertex, from the origin.
fn reach(body: &Body) -> f64 {
    body.vertices()
        .iter()
        .map(|(_, v)| {
            let p = v.position();
            p.x.abs().max(p.y.abs()).max(p.z.abs())
        })
        .fold(0.0, f64::max)
}

/// Moves a block by `distance` along `axis`, away from the side it is on.
fn push(
    axis: usize,
    distance: f64,
    tolerance: Tolerance,
) -> (Body, String, Result<(), TopologyError>) {
    let mut t = [0.0; 3];
    t[axis] = distance;
    let mut body = unit_block(distance > 0.0, tolerance);
    let before = record(&body);
    let result = body.transform(&translation(t), tolerance);
    (body, before, result)
}

#[test]
fn the_default_limit_is_the_rounded_product() {
    assert_eq!(limit(Tolerance::default()), 1000000.0000000001);
}

#[test]
fn one_ulp_under_the_limit_passes() {
    let t = Tolerance::default();
    let under = limit(t).next_down();
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let (body, _, result) = push(axis, sign * under, t);
            assert_eq!(result, Ok(()), "axis {axis}, sign {sign}");
            assert_eq!(reach(&body), under, "axis {axis}, sign {sign}");
            assert_eq!(body.validate(t), Ok(()), "axis {axis}, sign {sign}");
        }
    }
}

#[test]
fn exactly_at_the_limit_is_refused_and_changes_nothing() {
    let t = Tolerance::default();
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let (body, before, result) = push(axis, sign * limit(t), t);
            assert_eq!(
                result,
                Err(TopologyError::TooFarFromOrigin),
                "axis {axis}, sign {sign}"
            );
            assert_eq!(record(&body), before, "axis {axis}, sign {sign}");
        }
    }
}

#[test]
fn one_ulp_over_the_limit_is_refused_and_changes_nothing() {
    let t = Tolerance::default();
    let over = limit(t).next_up();
    for axis in 0..3 {
        for sign in [1.0, -1.0] {
            let (body, before, result) = push(axis, sign * over, t);
            assert_eq!(
                result,
                Err(TopologyError::TooFarFromOrigin),
                "axis {axis}, sign {sign}"
            );
            assert_eq!(record(&body), before, "axis {axis}, sign {sign}");
        }
    }
}

#[test]
fn the_limit_follows_the_tolerance() {
    let t = Tolerance::new(1e-6, Tolerance::default().angular()).unwrap();
    let (_, _, result) = push(0, limit(t).next_down(), t);
    assert_eq!(result, Ok(()));
    let (body, before, result) = push(0, limit(t), t);
    assert_eq!(result, Err(TopologyError::TooFarFromOrigin));
    assert_eq!(record(&body), before);
    // Under the default tolerance's limit, but not under this one's.
    let (_, _, result) = push(1, -2e5, t);
    assert_eq!(result, Err(TopologyError::TooFarFromOrigin));
}

#[test]
fn the_limit_is_on_where_the_body_lands_not_on_the_translation() {
    let t = Tolerance::default();
    // A half turn about the z axis through (9e5, 9e5, 0): its translation is
    // (1.8e6, 1.8e6, 0), past the limit, but the block stays where it was.
    let mut body = block(
        [1.0; 3],
        &frame([9e5, 9e5, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        t,
    )
    .unwrap()
    .body;
    let half_turn = RigidTransform::new(frame(
        [1.8e6, 1.8e6, 0.0],
        [0.0, 0.0, 1.0],
        [-1.0, 0.0, 0.0],
    ));
    assert_eq!(body.transform(&half_turn, t), Ok(()));
    assert!(reach(&body) < 1e6);
    assert_eq!(body.validate(t), Ok(()));

    // A block near the limit, moved by much less than it, lands past it.
    let mut body = block(
        [1.0; 3],
        &frame([9.5e5, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        t,
    )
    .unwrap()
    .body;
    let before = record(&body);
    assert_eq!(
        body.transform(&translation([1e5, 0.0, 0.0]), t),
        Err(TopologyError::TooFarFromOrigin)
    );
    assert_eq!(record(&body), before);
}
