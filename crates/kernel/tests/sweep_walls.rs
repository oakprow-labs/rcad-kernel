//! The loops of a swept body are fitted at one row of sections, so a wall
//! thinner than the sweep tolerance cannot come out crossed.
//!
//! The oracle: a rigid placement is an affine map of the profile's plane, and
//! interpolation through the placed profiles at the same parameters is one for
//! each `v`. So a point of a hole keeps its barycentric coordinates among
//! three points of the outer side, at every `v`: inside stays inside.

use crate::extrude::{face, polygon};
use crate::sweep::{
    Helix, assert_volume_of_tube, check, options, p, profile_with, ring, s_bend, sheet, solid, v,
};
use construct::{FrameRule, Profile};
use geometry::{Curve, Point3, RigidTransform, Vector3};
use numeric::Tolerance;
use nurbs::NurbsSurface;
use rcad_kernel::{LayeredBody, LayeredRole};
use std::f64::consts::PI;
use test_bodies::placements::Placements;
use topology::BodyKind;

/// The sweep tolerance.
const SWEEP: f64 = 2e-3;

/// Wall thicknesses, in sweep tolerances.
const WALLS: [f64; 5] = [0.1, 0.5, 1.0, 2.0, 10.0];

fn side(built: &LayeredBody, index: usize) -> &NurbsSurface {
    let id = face(built, LayeredRole::Side { layer: 0 }, Some(index));
    let surface = built.body().faces().get(id).unwrap().surface();
    surface.as_any().downcast_ref::<NurbsSurface>().unwrap()
}

fn point(side: &NurbsSurface, fraction: f64, v: f64) -> Point3 {
    let (u, across) = (side.u_domain(), side.v_domain());
    side.point_at(
        u.start() + u.length() * fraction,
        across.start() + across.length() * v,
    )
    .unwrap()
}

/// Every point of the sides `holes` is where its barycentric coordinates among
/// the three points `outer` (a side and a fraction of its `u`) put it.
fn assert_wall_kept(built: &LayeredBody, outer: [(usize, f64); 3], holes: &[usize], what: &str) {
    let at = |v| outer.map(|(index, fraction)| point(side(built, index), fraction, v));
    let start = at(0.0);
    let (a, b): (Vector3, Vector3) = (start[1] - start[0], start[2] - start[0]);
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    let determinant = aa * bb - ab * ab;
    let rows: Vec<_> = (0..=100)
        .map(|k| (f64::from(k) / 100.0, at(f64::from(k) / 100.0)))
        .collect();
    for &hole in holes {
        for i in 0..8 {
            let fraction = f64::from(i) / 8.0;
            let q = point(side(built, hole), fraction, 0.0) - start[0];
            let (qa, qb) = (q.dot(a), q.dot(b));
            let s = (qa * bb - qb * ab) / determinant;
            let t = (qb * aa - qa * ab) / determinant;
            for (v, now) in &rows {
                let want = now[0] + (now[1] - now[0]) * s + (now[2] - now[0]) * t;
                let off = (point(side(built, hole), fraction, *v) - want).length();
                assert!(off < 1e-8, "{what}: side {hole} at {fraction}, {v}: {off}");
            }
        }
    }
}

/// A ring of radius 1 about the start of `path`, square to it, with a hole of
/// radius `inner` about the same point.
fn tube(origin: Point3, along: Vector3, inner: f64) -> Profile {
    profile_with(ring(origin, along, 1.0), vec![ring(origin, along, inner)])
}

const OUTER: [(usize, f64); 3] = [(0, 0.0), (0, 1.0 / 3.0), (0, 2.0 / 3.0)];

/// The S bend in many places and directions: near the origin with frames that
/// turn as little as they can, from many starts, and far from it with a fixed
/// direction.
#[test]
fn a_thin_walled_tube_keeps_its_wall_whichever_way_it_sets_off() {
    let tolerance = Tolerance::default();
    let origin = p(0.0, 0.0, 0.0);
    let mut places = Placements::new(413, 40.0, tolerance).unwrap();
    for case in 0..10 {
        let mut frame = places.general();
        let near = case % 2 == 0;
        if near {
            frame =
                geometry::Frame::new(origin, frame.z_axis(), frame.x_axis(), tolerance).unwrap();
        }
        let to = RigidTransform::new(frame);
        let path = s_bend().moved(&to).unwrap();
        let rule = if near {
            FrameRule::RotationMinimising {
                start: places.general().z_axis(),
            }
        } else {
            FrameRule::FixedDirection(frame.z_axis())
        };
        let start = path.evaluate(path.domain().start()).unwrap();
        let along = path.tangent(path.domain().start(), tolerance).unwrap();
        for walls in WALLS {
            let what = format!("case {case}, {walls} tolerances");
            let outline = tube(start, along, 1.0 - walls * SWEEP);
            let built = solid(&outline, &*path, options(rule, SWEEP));
            check(&built, BodyKind::Solid, 2, 2, &what);
            assert_wall_kept(&built, OUTER, &[1], &what);
        }
    }
}

#[test]
fn a_sheet_keeps_its_wall_too() {
    let path = s_bend();
    let outline = tube(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), 1.0 - 0.5 * SWEEP);
    let rule = FrameRule::FixedDirection(v(0.0, 0.0, 1.0));
    let built = sheet(&outline, &path, options(rule, SWEEP));
    check(&built, BodyKind::Sheet, 2, 2, "sheet");
    assert_wall_kept(&built, OUTER, &[1], "sheet");
}

/// Two holes of other sizes than the outside, which would each get sections of
/// their own.
#[test]
fn holes_beside_each_other_move_as_one_with_the_outside() {
    let path = s_bend();
    let centre = |y: f64| p(0.0, y, 0.0);
    let along = v(1.0, 0.0, 0.0);
    let outline = profile_with(
        ring(centre(0.0), along, 1.0),
        vec![
            ring(centre(0.5), along, 0.4),
            ring(centre(-0.5), along, 0.05),
        ],
    );
    let rule = FrameRule::FixedDirection(v(0.0, 0.0, 1.0));
    let built = solid(&outline, &path, options(rule, SWEEP));
    check(&built, BodyKind::Solid, 3, 3, "two holes");
    assert_wall_kept(&built, OUTER, &[1, 2], "two holes");
}

#[test]
fn a_square_tube_keeps_its_wall() {
    let square = |r: f64| {
        let corners = [[-r, -r], [r, -r], [r, r], [-r, r]];
        polygon(&corners.map(|[y, z]| p(0.0, y, z)))
    };
    let path = s_bend();
    for walls in WALLS {
        let what = format!("{walls} tolerances");
        let inner = 1.0 - walls * SWEEP;
        let outline = profile_with(square(1.0), vec![square(inner)]);
        let rule = FrameRule::FixedDirection(v(0.0, 0.0, 1.0));
        let built = solid(&outline, &path, options(rule, SWEEP));
        check(&built, BodyKind::Solid, 8, 2, &what);
        assert_wall_kept(&built, [(0, 0.0), (1, 0.0), (2, 0.0)], &[4, 5, 6, 7], &what);
    }
}

/// A spring of five turns given as one curve: the volume of a tube by the
/// theorem of Pappus and Guldin, its centroid on the path.
#[test]
fn a_thin_walled_spring_in_one_piece_is_a_solid() {
    let helix = Helix::turns(5.0);
    let (start, along) = helix.start();
    let along = along * (1.0 / along.length());
    let inner = 1.0 - 0.5 * 1e-2;
    let outline = tube(start, along, inner);
    let rule = FrameRule::FixedDirection(v(0.0, 0.0, 1.0));
    let built = solid(&outline, &helix, options(rule, 1e-2));
    check(&built, BodyKind::Solid, 2, 2, "spring");
    assert_wall_kept(&built, OUTER, &[1], "spring");
    let area = PI * (1.0 - inner * inner);
    assert_volume_of_tube(&built, area * helix.length(), 1e-2, "spring");
}
