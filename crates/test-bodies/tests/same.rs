//! `test_bodies::same`: every kind of difference between a body and a damaged
//! copy of it is told apart. Each copy is the body's record with one thing
//! changed, loaded again.

use geometry::{Frame, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use records::{
    Curve2Record, CurveRecord, FrameRecord, KnotVectorRecord, RangeRecord, SurfaceRecord,
};
use test_bodies::same::{compare, compare_edges, compare_faces, compare_shapes};
use test_bodies::{block, cylinder, half_cylinder, world};
use topology::{Body, BodyRecord, BoundaryRecord, CollapsedSideRecord, IdSource};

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
    // The plane's domain reaches 100 mm, the largest length in the body.
    let limit = 1e-12 * 100.0;
    differs_between(limit, limit * 1.001, |distance| {
        difference(&record, |r| move_pcurve(r, side, distance))
    });
}

fn move_pcurve(record: &mut BodyRecord, side: usize, distance: f64) {
    match &mut record.halfedges[side].pcurve {
        Some(Curve2Record::Line2 { origin, .. }) => origin.v += distance,
        _ => panic!("a line"),
    }
}

fn frame_at(x: f64) -> FrameRecord {
    FrameRecord {
        origin: Point3::new(x, 0.0, 0.0),
        z_axis: Vector3::new(0.0, 0.0, 1.0),
        x_axis: Vector3::new(1.0, 0.0, 0.0),
    }
}

fn range(end: f64) -> RangeRecord {
    RangeRecord { start: 0.0, end }
}

type Change<'a> = &'a dyn Fn(&mut BodyRecord);

#[test]
fn the_rounding_limit_follows_the_largest_coordinate_of_the_body() {
    let (record, side) = flat_side(u_line());
    let far: [(&str, Change); 3] = [
        ("a vertex", &|r| r.vertices[0].position.x = -1000.0),
        ("a frame's origin", &|r| {
            r.faces[1].surface = SurfaceRecord::Plane {
                frame: frame_at(-1000.0),
                u_domain: range(1.0),
                v_domain: range(1.0),
            };
        }),
        ("a radius", &|r| {
            r.faces[1].surface = SurfaceRecord::Cylinder {
                frame: frame_at(0.0),
                radius: 1000.0,
                u_domain: range(1.0),
                v_domain: range(1.0),
            };
        }),
    ];
    let limit = 1e-12 * 1000.0;
    for (what, enlarge) in far {
        let mut large = record.clone();
        enlarge(&mut large);
        let moved = |distance: f64| difference(&large, |r| move_pcurve(r, side, distance)).is_ok();
        assert!(moved(limit), "{what}");
        assert!(!moved(limit * 1.001), "{what}");
    }
}

fn record_of(body: &Body) -> BodyRecord {
    body.record().expect("a record")
}

/// What `check` finds between `saved` and a copy with one thing changed.
fn found_by(
    check: fn(&Body, &Body, Tolerance) -> Result<(), String>,
    saved: &BodyRecord,
    change: impl FnOnce(&mut BodyRecord),
) -> Result<(), String> {
    let mut damaged = saved.clone();
    change(&mut damaged);
    check(&load(saved), &load(&damaged), tolerance())
}

#[test]
fn a_moved_plane_with_the_same_domain_is_told_apart() {
    let record = record_of(
        &block([10.0, 20.0, 30.0], &world(), tolerance())
            .expect("a block")
            .body,
    );
    // The face at x = 0, so that a step in x is exactly that far.
    let at_zero = |surface: &SurfaceRecord| match surface {
        SurfaceRecord::Plane { frame, .. } => frame.origin.x == 0.0,
        _ => false,
    };
    let face = record.faces.iter().position(|f| at_zero(&f.surface));
    let face = face.expect("a face at x = 0");
    let limit = 1e-12 * 30.0;
    let moved = |distance: f64| {
        found_by(compare_faces, &record, |r| {
            match &mut r.faces[face].surface {
                SurfaceRecord::Plane { frame, .. } => frame.origin.x += distance,
                _ => panic!("a plane"),
            }
        })
    };
    for sign in [1.0, -1.0] {
        assert_eq!(moved(sign * limit), Ok(()));
        let found = moved(sign * limit * 1.001).expect_err("moved too far");
        assert!(found.contains("surface of face"), "{found}");
    }
}

#[test]
fn an_analytic_shape_of_another_radius_is_told_apart() {
    let record = record_of(
        &cylinder(4.0, 9.0, &world(), tolerance())
            .expect("a cylinder")
            .body,
    );
    // The height is the largest length in the body.
    let limit = 1e-12 * 9.0;
    for (sign, factor) in [(1.0, 0.99), (-1.0, 0.99), (1.0, 1.01), (-1.0, 1.01)] {
        let step = sign * factor * limit;
        let surface = found_by(compare_faces, &record, |r| match &mut r.faces[0].surface {
            SurfaceRecord::Cylinder { radius, .. } => *radius += step,
            _ => panic!("the side"),
        });
        let curve = found_by(compare_edges, &record, |r| match &mut r.edges[0].curve {
            CurveRecord::Circle { radius, .. } => *radius += step,
            _ => panic!("a rim"),
        });
        for (result, what) in [(surface, "surface of face"), (curve, "curve of edge")] {
            if factor < 1.0 {
                assert_eq!(result, Ok(()), "{step}");
            } else {
                let found = result.expect_err(what);
                assert!(found.contains(what), "{what}: {found}");
            }
        }
    }
}

/// Rounding grows with the size of a shape, so a point near the origin of a
/// large tilted body can move further than one of a small body.
#[test]
fn a_large_tilted_body_is_the_same_after_loading() {
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(
            0.47426927558178367,
            -0.023485933005013004,
            0.4281492263339364,
        ),
        Vector3::new(
            -0.3166628154799096,
            -0.7254554319300801,
            -0.4651225063399602,
        ),
        tolerance(),
    )
    .expect("a frame");
    for s in [1e4, 1e5, 1e6] {
        for body in [
            block([s, s, s], &frame, tolerance()),
            half_cylinder(s / 2.0, s, &frame, tolerance()),
        ] {
            let saved = body.expect("a body").body;
            let loaded = load(&record_of(&saved));
            assert_eq!(compare(&saved, &loaded, tolerance()), Ok(()), "{s}");
        }
    }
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

fn plain_block() -> BodyRecord {
    record_of(
        &block([10.0, 20.0, 30.0], &world(), tolerance())
            .expect("a block")
            .body,
    )
}

#[test]
fn a_changed_link_is_told_apart() {
    let record = plain_block();
    reports(&record, "links of vertex", |r| {
        let origin = r.vertices[0].id;
        let other = r
            .halfedges
            .iter()
            .find(|h| h.origin == origin && Some(h.id) != r.vertices[0].outgoing);
        r.vertices[0].outgoing = Some(other.expect("three leave a corner").id);
    });
    reports(&record, "links of halfedge", |r| {
        let (a, b) = (r.edges[0].id, r.edges[1].id);
        for halfedge in &mut r.halfedges {
            if halfedge.edge == a {
                halfedge.edge = b;
            } else if halfedge.edge == b {
                halfedge.edge = a;
            }
        }
        let first = r.edges[0].halfedge;
        r.edges[0].halfedge = r.edges[1].halfedge;
        r.edges[1].halfedge = first;
    });
    reports(&record, "links of edge", |r| {
        let first = r.edges[0].halfedge;
        let other = r.halfedges.iter().find(|h| h.id == first);
        r.edges[0].halfedge = other.expect("its halfedge").twin;
    });
    reports(&record, "links of loop", |r| {
        let BoundaryRecord::HalfEdges(first) = r.loops[0].boundary else {
            panic!("a loop of halfedges");
        };
        let first = r.halfedges.iter().find(|h| h.id == first);
        r.loops[0].boundary = BoundaryRecord::HalfEdges(first.expect("its halfedge").next);
    });
    reports(&record, "links of shell", |r| r.shells[0].faces.reverse());
    let found = found_by(compare_faces, &record, |r| {
        let (a, b) = (r.faces[0].outer, r.faces[1].outer);
        (r.faces[0].outer, r.faces[1].outer) = (b, a);
        for l in &mut r.loops {
            if l.id == a {
                l.face = r.faces[1].id;
            } else if l.id == b {
                l.face = r.faces[0].id;
            }
        }
    });
    let found = found.expect_err("swapped loops");
    assert!(found.contains("links of face"), "{found}");
}

#[test]
fn a_domain_with_the_same_samples_is_still_compared() {
    let round = record_of(
        &cylinder(4.0, 9.0, &world(), tolerance())
            .expect("a cylinder")
            .body,
    );
    let found = found_by(compare_edges, &round, |r| match &mut r.edges[0].curve {
        CurveRecord::Circle { domain, .. } => {
            domain.start += std::f64::consts::TAU;
            domain.end += std::f64::consts::TAU;
        }
        _ => panic!("a rim"),
    });
    let found = found.expect_err("a turn further on");
    assert!(found.contains("curve of edge"), "{found}");

    let flat = plain_block();
    for along_u in [true, false] {
        let found = found_by(compare_faces, &flat, |r| match &mut r.faces[0].surface {
            SurfaceRecord::Plane {
                u_domain, v_domain, ..
            } => {
                let domain = if along_u { u_domain } else { v_domain };
                domain.end += 1.0;
            }
            _ => panic!("a plane"),
        });
        let found = found.expect_err("a wider plane");
        assert!(found.contains("surface of face"), "{found}");
    }
}

#[test]
fn a_pcurve_on_another_range_is_told_apart() {
    let (record, side) = flat_side(u_line());
    reports(&record, "p-curve of halfedge", |r| {
        match &mut r.halfedges[side].pcurve {
            Some(Curve2Record::Line2 { origin, domain, .. }) => {
                origin.u -= 1.0;
                domain.start += 1.0;
                domain.end += 1.0;
            }
            _ => panic!("a line"),
        }
    });
}

#[test]
fn the_same_points_as_another_kind_of_shape_are_told_apart() {
    let round = record_of(
        &cylinder(4.0, 9.0, &world(), tolerance())
            .expect("a cylinder")
            .body,
    );
    let found = found_by(compare_edges, &round, |r| {
        let CurveRecord::Circle {
            frame,
            radius,
            domain,
        } = r.edges[0].curve
        else {
            panic!("a rim");
        };
        r.edges[0].curve = CurveRecord::Ellipse {
            frame,
            x_radius: radius,
            y_radius: radius,
            domain,
        };
    });
    let found = found.expect_err("an ellipse");
    assert!(found.contains("curve of edge"), "{found}");

    let spline = splined_block();
    let found = found_by(compare_faces, &plain_block(), |r| {
        r.faces[0].surface = spline.faces[0].surface.clone();
    });
    let found = found.expect_err("a spline surface");
    assert!(found.contains("surface of face"), "{found}");

    let (record, side) = flat_side(u_line());
    reports(&record, "p-curve of halfedge", |r| {
        r.halfedges[side].pcurve = Some(splined_pcurve(&u_line()));
    });
}

#[test]
fn a_bump_between_the_spans_of_the_saved_pcurve_is_found() {
    let spline = |us: &[f64], inner: &[f64]| {
        let mut values = vec![0.0, 0.0];
        values.extend_from_slice(inner);
        values.extend([10.0, 10.0]);
        Curve2Record::NurbsCurve2 {
            knots: knots(1, &values),
            control_points: us.iter().map(|&u| Point2::new(u, 0.0)).collect(),
            weights: vec![1.0; us.len()],
        }
    };
    let (record, side) = flat_side(spline(&[0.0, 10.0], &[]));
    reports(&record, "p-curve of halfedge", |r| {
        let mut bumped = spline(&[0.0, 1.0, 1.25, 1.5, 10.0], &[1.0, 1.25, 1.5]);
        if let Curve2Record::NurbsCurve2 { control_points, .. } = &mut bumped {
            control_points[2].v = 1.0;
        }
        r.halfedges[side].pcurve = Some(bumped);
    });
}

/// Loading must not give out again an ID that the saved body had given out.
#[test]
fn a_forgotten_last_id_is_told_apart() {
    let mut record = plain_block();
    record.last_id = Some(serde_json::from_str("1000").expect("an ID"));
    let (saved, forgot) = (load(&record), load(&plain_block()));
    let found = compare_shapes(&saved, &forgot, tolerance()).expect_err("IDs given out again");
    assert!(found.contains("last ID"), "{found}");
    assert_eq!(compare_shapes(&forgot, &saved, tolerance()), Ok(()));
}
