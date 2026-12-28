//! S8: the path along a collapsed side is one more piece of the loop, of any
//! type, so a curved one adds its area between it and its chord. Only the
//! winding is at stake: these paths need not stay at their vertex.

use crate::collapsed_bodies::{
    H, Pcurve, cone, face, mark, marked, path, sphere, spline_sphere, tol, twin,
};
use crate::collapsed_side_records::Unrecorded;
use geometry::{
    Circle, Circle2, Ellipse2, ParameterRange, Plane, Point2, Point3, SignedArea, Vector2, Winding,
};
use nurbs::{KnotVector, NurbsCurve2};
use rcad_topology::{
    Body, Corner, EdgeGeometry, Entity, Fault, Handle, IdSource, Loop, ValidationError,
};
use std::f64::consts::PI;
use std::sync::Arc;
use test_bodies::world;

#[derive(Debug, Clone, Copy)]
enum Kind {
    Arc,
    Ellipse,
    Spline,
    Rational,
}

const KINDS: [Kind; 4] = [Kind::Arc, Kind::Ellipse, Kind::Spline, Kind::Rational];

fn quadratic(points: [Point2; 3], middle: f64) -> NurbsCurve2 {
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    NurbsCurve2::new(knots, points.to_vec(), vec![1.0, middle, 1.0]).unwrap()
}

/// A path from `a` to `b`, at one `v`, that is `rise` above them halfway, and
/// the area between it and its chord.
fn bulge(kind: Kind, a: Point2, b: Point2, rise: f64) -> (Pcurve, SignedArea) {
    let half = (b.u - a.u) / 2.0;
    let middle = Point2::new(a.u + half, a.v);
    let area = |spline: &NurbsCurve2| spline.chord_area().unwrap();
    match kind {
        Kind::Arc => {
            let radius = (half * half + rise * rise) / (2.0 * rise.abs());
            let below = radius - rise.abs();
            let centre = Point2::new(middle.u, a.v - below * rise.signum());
            let start = Vector2::new(a.u - centre.u, a.v - centre.v);
            let turn = if half * rise > 0.0 {
                Winding::Clockwise
            } else {
                Winding::CounterClockwise
            };
            let sweep = 2.0 * half.abs().atan2(below);
            let domain = ParameterRange::new(0.0, sweep).unwrap();
            let arc = Circle2::new(centre, start, turn, domain).unwrap();
            let area = arc.chord_area();
            (Arc::new(arc), area)
        }
        Kind::Ellipse => {
            let start = Vector2::new(-half, 0.0);
            let quarter = Vector2::new(0.0, rise);
            let domain = ParameterRange::new(0.0, PI).unwrap();
            let ellipse = Ellipse2::new(middle, start, quarter, domain, tol()).unwrap();
            let area = ellipse.chord_area();
            (Arc::new(ellipse), area)
        }
        Kind::Spline => {
            let top = Point2::new(middle.u, a.v + 2.0 * rise);
            let spline = quadratic([a, top, b], 1.0);
            let area = area(&spline);
            (Arc::new(spline), area)
        }
        Kind::Rational => {
            let top = Point2::new(middle.u, a.v + 3.0 * rise);
            let spline = quadratic([a, top, b], 0.5);
            let area = area(&spline);
            (Arc::new(spline), area)
        }
    }
}

/// Replaces the straight path of the marker on `h` by one of `kind` between the
/// same ends, `rise` above them in `v`. `backwards` writes the same path from
/// the other end, with the flag flipped.
fn bend(body: &mut Body, h: H, kind: Kind, rise: f64, backwards: bool) {
    let marker = body.remove_collapsed_side(h).unwrap().unwrap();
    let line = marker.pcurve();
    let domain = line.domain();
    let [mut a, mut b] = [domain.start(), domain.end()].map(|t| line.evaluate(t).unwrap());
    if backwards {
        (a, b) = (b, a);
    }
    let (pcurve, _) = bulge(kind, a, b, rise);
    mark(body, h, pcurve, marker.is_reversed() != backwards);
}

fn outer(body: &Body, h: H) -> Handle<Loop> {
    body.halfedges().get(h).unwrap().parent_loop().unwrap()
}

fn wrong(body: &Body, h: H) -> Result<(), ValidationError> {
    Err(ValidationError {
        fault: Fault::WrongLoopWinding,
        entity: Entity::Loop(outer(body, h)),
    })
}

fn flip_sense(body: &mut Body, h: H) {
    let face = face(body, h);
    let sense = body.faces().get(face).unwrap().same_sense();
    body.set_face_sense(face, !sense).unwrap();
}

/// The verdict on the loop of `h` is that it winds anticlockwise about its
/// face's normal, if `kept`, or the other way, and the same after saving.
fn assert_winds(body: &Body, h: H, kept: bool, what: &str) {
    let mut turned = body.duplicate();
    flip_sense(&mut turned, h);
    let (sound, bad) = if kept {
        (body, &turned)
    } else {
        (&turned, body)
    };
    assert_eq!(sound.validate(tol()), Ok(()), "{what}");
    assert_eq!(bad.validate(tol()), wrong(bad, h), "{what}");
    for body in [sound, bad] {
        let record = body.record().unwrap();
        let loaded = Body::from_record(&record, IdSource::new(), tol()).unwrap();
        let found = loaded.validate(tol()).map_err(|error| error.fault);
        let expected = body.validate(tol()).map_err(|error| error.fault);
        assert_eq!(found, expected, "{what}");
    }
}

/// How tall the loop of a face with collapsed sides is in `v`.
fn height(body: &Body) -> f64 {
    let v = body.halfedges().iter().filter_map(|(_, halfedge)| {
        let marker = halfedge.collapsed_side()?;
        let pcurve = marker.pcurve();
        Some(pcurve.evaluate(pcurve.domain().start()).unwrap().v)
    });
    let (low, high) = v.fold((f64::MAX, f64::MIN), |(low, high), v| {
        (low.min(v), high.max(v))
    });
    high - low
}

// The cone's loop is the rectangle `2 pi` by 4, anticlockwise, with the marker
// along its foot. A path 1 above or below the foot leaves it so. One 10 above
// takes more than the rectangle away, which its chord would not.
#[test]
fn a_cone_is_judged_with_a_curved_marker_path_either_way_it_bulges() {
    for kind in KINDS {
        for (rise, kept) in [(1.0, true), (-1.0, true), (10.0, false), (-10.0, true)] {
            for backwards in [false, true] {
                let mut body = cone();
                let h = marked(&body)[0];
                bend(&mut body, h, kind, rise, backwards);
                let what = format!("{kind:?} {rise} {backwards}");
                assert_winds(&body, h, kept, &what);
            }
        }
    }
}

// Each path takes less than the whole rectangle from it, and the two together
// take more. So the answer is right only if both are added.
#[test]
fn two_curved_marker_paths_in_one_loop_are_both_added() {
    for (name, sound) in [("sphere", sphere()), ("spline sphere", spline_sphere())] {
        let rise = 0.9 * height(&sound);
        for kind in KINDS {
            let sides = marked(&sound);
            let mut body = sound.duplicate();
            for (&h, rise) in sides.iter().zip([rise, -rise]) {
                let mut one = sound.duplicate();
                bend(&mut one, h, kind, rise, false);
                assert_winds(&one, h, true, &format!("{name} {kind:?} one"));
                bend(&mut body, h, kind, rise, false);
            }
            assert_winds(&body, sides[0], false, &format!("{name} {kind:?} both"));
        }
    }
}

/// Two faces that share one closed edge, with `along` as its p-curve on both,
/// each loop closed by the path `back`, from the end of `along` to its start.
/// The senses are those of a loop of `with` that winds `turn`. Returns the
/// halfedge that runs with `along`.
fn closed_by_a_marker(along: &Pcurve, back: &Pcurve, backwards: bool, turn: Winding) -> (Body, H) {
    let square = ParameterRange::new(-1.0, 1.0).unwrap();
    let surface = Plane::new(world(), square, square, tol()).unwrap();
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(Point3::new(1.0, 0.0, 0.0), Arc::new(surface))
        .unwrap();
    let geometry = EdgeGeometry {
        curve: Arc::new(Circle::new(world(), 1e6, along.domain(), tol()).unwrap()),
        along: along.clone(),
        against: along.clone(),
    };
    let corner = Corner::LoneVertex(lone);
    let with = body.make_edge_face(corner, corner, geometry, None).unwrap();
    let against = twin(&body, with);
    flip_sense(&mut body, against);
    mark(&mut body, with, back.clone(), backwards);
    mark(&mut body, against, back.clone(), !backwards);
    if turn == Winding::Clockwise {
        flip_sense(&mut body, with);
        flip_sense(&mut body, against);
    }
    (body, with)
}

/// The points where the shared edge's p-curve starts and ends.
const A: Point2 = Point2::new(1.0, 0.0);
const B: Point2 = Point2::new(-1.0, 0.0);

// From `A` along the straight side to `B` there is no area at all without the
// marker's path back.
#[test]
fn a_loop_whose_only_area_is_its_marker_path_winds_as_the_path_bulges() {
    let along = path([A.u, A.v], [B.u, B.v]);
    for kind in KINDS {
        for rise in [0.5, -0.5] {
            for (from, to, backwards) in [(B, A, false), (A, B, true)] {
                let (back, _) = bulge(kind, from, to, rise);
                let turn = if rise > 0.0 {
                    Winding::Clockwise
                } else {
                    Winding::CounterClockwise
                };
                let (body, with) = closed_by_a_marker(&along, &back, backwards, turn);
                let what = format!("{kind:?} {rise} {backwards}");
                assert_winds(&body, with, true, &what);
                assert_winds(&body, twin(&body, with), true, &what);
            }
        }
    }
}

// The shared edge bulges up by 0.25 from `A` to `B`. A path back above it makes
// the loop clockwise, and one below it anticlockwise. Its chord would give
// anticlockwise for both.
#[test]
fn the_chord_of_a_marker_path_would_give_the_wrong_sign() {
    for first in KINDS {
        let (along, _) = bulge(first, A, B, 0.25);
        for kind in KINDS {
            for (rise, turn) in [
                (1.0, Winding::Clockwise),
                (0.1, Winding::CounterClockwise),
                (-1.0, Winding::CounterClockwise),
            ] {
                let (back, _) = bulge(kind, B, A, rise);
                let (body, with) = closed_by_a_marker(&along, &back, false, turn);
                let what = format!("{first:?} {kind:?} {rise}");
                assert_winds(&body, with, true, &what);
            }
        }
    }
}

// The path back is the shared edge's own, raised by a sliver: at the rise
// where the area leaves its bound, on each side of it, the next `f64` in is
// refused and the next one out is judged. An area equal to its bound is refused
// by `SignedArea::winding`, which has its own tests.
#[test]
fn a_marker_path_is_judged_just_past_the_bound_and_refused_just_within() {
    const RISE: f64 = 0.25;
    for kind in KINDS {
        let (along, along_area) = bulge(kind, A, B, RISE);
        let end = along.evaluate(along.domain().end()).unwrap();
        let sum = |rise| {
            let (back, area) = bulge(kind, end, A, rise);
            let polygon = SignedArea::polygon(&[A, end]);
            (back, polygon.plus(area).plus(along_area))
        };
        for (far, winding) in [
            (RISE + 1e-9, Winding::Clockwise),
            (RISE - 1e-9, Winding::CounterClockwise),
        ] {
            assert_eq!(sum(far).1.winding(), Some(winding), "{kind:?}");
            let (mut within, mut past) = (RISE, far);
            while within.next_up() != past && within.next_down() != past {
                let middle = within + (past - within) / 2.0;
                if sum(middle).1.winding().is_some() {
                    past = middle;
                } else {
                    within = middle;
                }
            }
            let (back, area) = sum(past);
            assert!(area.value().abs() > area.bound(), "{kind:?}");
            let (body, with) = closed_by_a_marker(&along, &back, false, winding);
            assert_winds(&body, with, true, &format!("{kind:?} past {past:e}"));

            let (back, area) = sum(within);
            assert!(area.value().abs() <= area.bound(), "{kind:?}");
            let (body, _) = closed_by_a_marker(&along, &back, false, winding);
            let expected = Err(ValidationError {
                fault: Fault::LoopTooThin,
                entity: Entity::Loop(body.faces().iter().next().unwrap().1.outer_loop()),
            });
            assert_eq!(body.validate(tol()), expected, "{kind:?} within {within:e}");
        }
    }
}

// Only a path of an outside type is left: it has no record and no area to add,
// so its loop cannot be judged, as `validate` states.
#[test]
fn a_marker_path_with_no_record_leaves_its_loop_unjudged() {
    let mut body = cone();
    let h = marked(&body)[0];
    mark(&mut body, h, Arc::new(Unrecorded), false);
    assert_eq!(body.validate(tol()), Ok(()));
    flip_sense(&mut body, h);
    assert_eq!(body.validate(tol()), Ok(()));
}

#[test]
fn a_marker_path_whose_area_cannot_be_had_is_too_thin() {
    let points = [(0.0, 0.0), (PI, 1.0), (2.0 * PI, 0.0)].map(|(u, v)| Point2::new(u, v));
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let weights = vec![5e-324, f64::MAX, 5e-324];
    let spline = NurbsCurve2::new(knots, points.to_vec(), weights).unwrap();
    assert!(spline.chord_area().is_err());
    let mut body = cone();
    let h = marked(&body)[0];
    mark(&mut body, h, Arc::new(spline), false);
    let found = body.validate(tol()).map_err(|error| error.fault);
    assert_eq!(found, Err(Fault::LoopTooThin));
}
