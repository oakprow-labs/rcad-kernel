//! `test_bodies::same`: every kind of difference between a body and a damaged
//! copy of it is told apart. Each copy is the body's record with one thing
//! changed, loaded again.

use geometry::{Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use records::{Curve2Record, CurveRecord, KnotVectorRecord, SurfaceRecord};
use test_bodies::same::compare_shapes;
use test_bodies::{block, world};
use topology::{Body, BodyRecord, CollapsedSideRecord, IdSource};

fn tolerance() -> Tolerance {
    Tolerance::default()
}

fn load(record: &BodyRecord) -> Body {
    Body::from_record(record, IdSource::new(), tolerance()).expect("the record loads")
}

fn knots(degree: usize, values: &[f64]) -> KnotVectorRecord {
    KnotVectorRecord {
        degree,
        values: values.to_vec(),
    }
}

/// The line of a halfedge's p-curve, as a spline of degree 1 with one knot in
/// the middle of it.
fn splined_pcurve(record: &Curve2Record) -> Curve2Record {
    let Curve2Record::Line2 {
        origin,
        velocity,
        domain,
    } = record
    else {
        panic!("a block has lines for p-curves");
    };
    let (a, b) = (domain.start, domain.end);
    let middle = (a + b) / 2.0;
    let at = |t: f64| Point2::new(origin.u + velocity.u * t, origin.v + velocity.v * t);
    Curve2Record::NurbsCurve2 {
        knots: knots(1, &[a, a, middle, b, b]),
        control_points: vec![at(a), at(middle), at(b)],
        weights: vec![1.0; 3],
    }
}

/// A block whose first edge is a spline, and whose first face is a spline
/// surface with spline p-curves.
fn splined_block() -> BodyRecord {
    let body = block([10.0, 20.0, 30.0], &world(), tolerance())
        .expect("a block")
        .body;
    let mut record = body.record().expect("a record");
    let CurveRecord::Line {
        origin,
        direction,
        domain,
    } = record.edges[0].curve
    else {
        panic!("a block has lines for edges");
    };
    let (a, b) = (domain.start, domain.end);
    let middle = (a + b) / 2.0;
    record.edges[0].curve = CurveRecord::NurbsCurve {
        knots: knots(1, &[a, a, middle, b, b]),
        control_points: [a, middle, b].map(|t| origin + direction * t).to_vec(),
        weights: vec![1.0; 3],
    };

    let plane = body.faces().iter().find_map(|(handle, face)| {
        (body.faces().id(handle).ok()? == record.faces[0].id).then_some(face.surface())
    });
    let plane = plane.expect("the first face");
    let (u, v) = (plane.u_domain(), plane.v_domain());
    let us = [u.start(), (u.start() + u.end()) / 2.0, u.end()];
    let control_points = us
        .iter()
        .flat_map(|&s| [v.start(), v.end()].map(|t| plane.evaluate(s, t).expect("in it")))
        .collect();
    record.faces[0].surface = SurfaceRecord::NurbsSurface {
        u_knots: knots(1, &[us[0], us[0], us[1], us[2], us[2]]),
        v_knots: knots(1, &[v.start(), v.start(), v.end(), v.end()]),
        control_points,
        weights: vec![1.0; 6],
    };
    let outer = record.faces[0].outer;
    for halfedge in &mut record.halfedges {
        if halfedge.parent_loop == Some(outer) {
            halfedge.pcurve = halfedge.pcurve.as_ref().map(splined_pcurve);
        }
    }
    record
}

fn difference(saved: &BodyRecord, change: impl FnOnce(&mut BodyRecord)) -> Result<(), String> {
    let mut damaged = saved.clone();
    change(&mut damaged);
    compare_shapes(&load(saved), &load(&damaged), tolerance())
}

fn reports(saved: &BodyRecord, what: &str, change: impl FnOnce(&mut BodyRecord)) {
    let found = difference(saved, change).expect_err(what);
    assert!(found.contains(what), "{what}: {found}");
}

fn edge_spline(record: &mut BodyRecord) -> (&mut KnotVectorRecord, &mut [Point3], &mut [f64]) {
    match &mut record.edges[0].curve {
        CurveRecord::NurbsCurve {
            knots,
            control_points,
            weights,
        } => (knots, control_points, weights),
        _ => panic!("the first edge is a spline"),
    }
}

type SurfaceParts<'a> = (&'a mut KnotVectorRecord, &'a mut [Point3], &'a mut [f64]);

fn face_spline(record: &mut BodyRecord) -> SurfaceParts<'_> {
    match &mut record.faces[0].surface {
        SurfaceRecord::NurbsSurface {
            u_knots,
            control_points,
            weights,
            ..
        } => (u_knots, control_points, weights),
        _ => panic!("the first face is a spline"),
    }
}

#[test]
fn a_copy_is_the_same() {
    let record = splined_block();
    assert_eq!(difference(&record, |_| {}), Ok(()));
}

#[test]
fn a_spline_of_an_edge_one_bit_off_is_told_apart() {
    let record = splined_block();
    reports(&record, "curve of edge", |r| {
        let knot = &mut edge_spline(r).0.values[2];
        *knot = knot.next_up();
    });
    reports(&record, "curve of edge", |r| {
        let weight = &mut edge_spline(r).2[1];
        *weight = weight.next_up();
    });
    reports(&record, "curve of edge", |r| {
        let point = &mut edge_spline(r).1[1];
        point.x = point.x.next_up();
    });
}

#[test]
fn a_spline_of_a_face_one_bit_off_is_told_apart() {
    let record = splined_block();
    reports(&record, "surface of face", |r| {
        let knot = &mut face_spline(r).0.values[2];
        *knot = knot.next_up();
    });
    reports(&record, "surface of face", |r| {
        let weight = &mut face_spline(r).2[2];
        *weight = weight.next_up();
    });
    reports(&record, "surface of face", |r| {
        let point = &mut face_spline(r).1[2];
        point.z = point.z.next_up();
    });
}

#[test]
fn a_vertex_one_bit_off_is_told_apart() {
    reports(&splined_block(), "position of vertex", |r| {
        r.vertices[1].position.x = r.vertices[1].position.x.next_up();
    });
}

/// Moves the line of the first edge off itself by `distance`.
fn move_a_line(record: &mut BodyRecord, distance: f64) {
    let CurveRecord::Line {
        origin, direction, ..
    } = &mut record.edges[1].curve
    else {
        panic!("the second edge is a line");
    };
    if direction.x.abs() < 0.5 {
        origin.x += distance;
    } else {
        origin.y += distance;
    }
}

#[test]
fn an_analytic_curve_has_to_agree_within_rounding() {
    let record = splined_block();
    reports(&record, "curve of edge", |r| move_a_line(r, 1e-10));
    assert_eq!(difference(&record, |r| move_a_line(r, 1e-14)), Ok(()));
}

#[test]
fn a_curve_of_another_kind_is_told_apart() {
    let line = block([10.0, 20.0, 30.0], &world(), tolerance())
        .expect("a block")
        .body
        .record()
        .expect("a record");
    let spline = splined_block();
    reports(&line, "curve of edge", |r| {
        r.edges[0].curve = spline.edges[0].curve.clone();
    });
}

/// A block with one side's p-curve `along`, at `v = 0` on a plane through the
/// origin, so that a step in `v` is exactly that far on the surface. Loading
/// does not check that the two fit the edge. Returns the halfedge's place.
fn flat_side(along: Curve2Record) -> (BodyRecord, usize) {
    let mut record = block([10.0, 20.0, 30.0], &world(), tolerance())
        .expect("a block")
        .body
        .record()
        .expect("a record");
    let wide = records::RangeRecord {
        start: -100.0,
        end: 100.0,
    };
    record.faces[0].surface = SurfaceRecord::Plane {
        frame: records::FrameRecord {
            origin: Point3::new(0.0, 0.0, 0.0),
            z_axis: Vector3::new(0.0, 0.0, 1.0),
            x_axis: Vector3::new(1.0, 0.0, 0.0),
        },
        u_domain: wide,
        // The side is on the edge of the domain, so a step down leaves it.
        v_domain: records::RangeRecord {
            start: 0.0,
            end: 100.0,
        },
    };
    let outer = record.faces[0].outer;
    let side = record
        .halfedges
        .iter()
        .position(|h| h.parent_loop == Some(outer))
        .expect("a side");
    record.halfedges[side].pcurve = Some(along);
    (record, side)
}

fn u_line() -> Curve2Record {
    Curve2Record::Line2 {
        origin: Point2::new(0.0, 0.0),
        velocity: Vector2::new(1.0, 0.0),
        domain: records::RangeRecord {
            start: 0.0,
            end: 10.0,
        },
    }
}

/// `moved` accepts the distance `same` and tells apart `other`, to either side.
fn differs_between(same: f64, other: f64, moved: impl Fn(f64) -> Result<(), String>) {
    for sign in [1.0, -1.0] {
        assert_eq!(moved(sign * same), Ok(()));
        let found = moved(sign * other).expect_err("moved too far");
        assert!(found.contains("p-curve of halfedge"), "{found}");
    }
}

#[test]
fn a_spline_pcurve_may_move_by_less_than_the_import_tolerance() {
    let limit = tolerance().max_entity_linear();
    assert_eq!(limit, 1e-4);
    let (record, side) = flat_side(splined_pcurve(&u_line()));
    let moved = |distance: f64| {
        difference(&record, |r| match &mut r.halfedges[side].pcurve {
            Some(Curve2Record::NurbsCurve2 { control_points, .. }) => {
                control_points[1].v += distance;
            }
            _ => panic!("a spline p-curve"),
        })
    };
    differs_between(limit * (1.0 - 1e-9), limit, moved);
    differs_between(limit * (1.0 - 1e-9), limit * (1.0 + 1e-9), moved);
}

#[test]
fn a_bump_in_a_spline_pcurve_between_even_samples_is_found() {
    let points = [0.0, 1.0, 1.25, 1.5, 10.0].map(|u| Point2::new(u, 0.0));
    let along = Curve2Record::NurbsCurve2 {
        knots: knots(1, &[0.0, 0.0, 1.0, 1.25, 1.5, 10.0, 10.0]),
        control_points: points.to_vec(),
        weights: vec![1.0; 5],
    };
    let (record, side) = flat_side(along);
    let found = difference(&record, |r| match &mut r.halfedges[side].pcurve {
        Some(Curve2Record::NurbsCurve2 { control_points, .. }) => control_points[2].v += 1.0,
        _ => panic!("a spline p-curve"),
    });
    let found = found.expect_err("a bump");
    assert!(found.contains("p-curve of halfedge"), "{found}");
}

#[test]
fn an_analytic_pcurve_has_to_agree_within_rounding() {
    let (record, side) = flat_side(u_line());
    differs_between(1e-12, 1.001e-12, |distance| {
        difference(&record, |r| match &mut r.halfedges[side].pcurve {
            Some(Curve2Record::Line2 { origin, .. }) => origin.v += distance,
            _ => panic!("a line"),
        })
    });
}

/// The block with a marker on its first halfedge. Loading keeps it as it is.
fn marked_block() -> BodyRecord {
    let mut record = splined_block();
    record.halfedges[0].collapsed_side = Some(CollapsedSideRecord {
        pcurve: Curve2Record::Line2 {
            origin: Point2::new(0.0, 0.0),
            velocity: Vector2::new(1.0, 0.0),
            domain: records::RangeRecord {
                start: 0.0,
                end: 1.0,
            },
        },
        reversed: false,
    });
    record
}

#[test]
fn a_marker_that_is_lost_or_changed_is_told_apart() {
    let record = marked_block();
    assert_eq!(difference(&record, |_| {}), Ok(()));
    let what = "marker of halfedge";
    reports(&record, what, |r| r.halfedges[0].collapsed_side = None);
    reports(&record, what, |r| {
        r.halfedges[0]
            .collapsed_side
            .as_mut()
            .expect("marked")
            .reversed = true;
    });
    reports(&record, what, |r| {
        match &mut r.halfedges[0]
            .collapsed_side
            .as_mut()
            .expect("marked")
            .pcurve
        {
            Curve2Record::Line2 { origin, .. } => origin.u = origin.u.next_up(),
            _ => panic!("a line"),
        }
    });
}

#[test]
fn a_missing_face_is_told_apart() {
    reports(&splined_block(), "face count", |r| {
        let face = r.faces.pop().expect("a face");
        r.loops.retain(|l| l.id != face.outer);
        for shell in &mut r.shells {
            shell.faces.retain(|&id| id != face.id);
        }
        for halfedge in &mut r.halfedges {
            if halfedge.parent_loop == Some(face.outer) {
                halfedge.parent_loop = None;
                halfedge.pcurve = None;
            }
        }
    });
}

#[test]
fn a_swapped_orientation_is_told_apart() {
    reports(&splined_block(), "sense of face", |r| {
        r.faces[1].same_sense = !r.faces[1].same_sense;
    });
}
