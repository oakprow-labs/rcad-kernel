//! P4-19: `validate_geometry` checks that the surface stays at the vertex all
//! along a collapsed side's marker. Written before the code.
//!
//! The path has to be in the surface's domain, and every point of it strictly
//! within the vertex's own tolerance of the vertex. The faults are at the
//! halfedge the marker is on, and `parameter` is where that halfedge starts.

use crate::collapsed_bodies::{
    Along, H, Pcurve, Row, bent_tube, clamped, cone, cone_from, cylinder_from,
    cylinder_without_a_rim, flip, line2, mark, marked, path, prev, sheet, sound_bodies, sphere,
    sphere_from, tol, twin,
};
use geometry::{Curve2, Curve2Derivatives, GeometryError, ParameterRange, Point2, Point3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2};
use rcad_topology::{Body, Entity, GeometricError, Misfit, MisfitKind};
use std::any::Any;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, PI, TAU};
use std::sync::Arc;
use test_bodies::placements::Rng;

/// The session's tolerance, exact in binary.
const S: f64 = 1.0 / 4096.0;
const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);
/// Half the angle between two samples of a full turn.
const HALF_STEP: f64 = PI / 16.0;

fn session() -> Tolerance {
    Tolerance::new(S, 1e-11).unwrap()
}

fn misfit(body: &Body) -> Misfit {
    match body.validate_geometry(session()) {
        Err(GeometricError::Misfit(found)) => found,
        other => panic!("{other:?}"),
    }
}

/// That the path on `h` is off its vertex, by `distance` to within rounding.
fn assert_off(body: &Body, h: H, distance: f64) {
    let found = misfit(body);
    assert_eq!(found.kind, MisfitKind::CollapsedSideOffVertex);
    assert_eq!(found.entity, Entity::HalfEdge(h));
    assert!((found.distance - distance).abs() < 1e-12, "{found:?}");
}

/// The vertex where `h` starts stores twice the session's tolerance.
fn loosen_vertex(body: &mut Body, h: H) {
    let vertex = body.halfedges().get(h).unwrap().origin();
    body.set_vertex_tolerance(vertex, Some(2.0 * S)).unwrap();
}

/// The edges on either side of the marker on `h` store twice the session's
/// tolerance, so that their ends may be that far from the vertex.
fn loosen_edges(body: &mut Body, h: H) {
    for h in [h, prev(body, h)] {
        let edge = body.halfedges().get(h).unwrap().edge();
        body.set_edge_tolerance(edge, Some(2.0 * S)).unwrap();
    }
}

fn each_way_round(mut body: Body, check: impl Fn(&Body, H)) {
    let first = marked(&body)[0];
    check(&body, first);
    let before = prev(&body, first);
    body.invert().unwrap();
    check(&body, before);
}

fn at_height(z: f64) -> Point3 {
    Point3::new(0.0, 0.0, z)
}

/// A straight side at `y = 1`, over a row with these knots.
fn across(knots: &KnotVector) -> Vec<Point3> {
    let (degree, all) = (knots.degree(), knots.as_slice());
    (0..knots.control_point_count())
        .map(|i| all[i + 1..=i + degree].iter().sum::<f64>() / degree as f64)
        .map(|x| Point3::new(x, 1.0, 0.0))
        .collect()
}

/// A sheet whose collapsed side has its control points on the z axis at these
/// heights.
fn raised(knots: KnotVector, heights: &[f64], width: f64, along: Along) -> (Body, H) {
    let far = across(&knots);
    let near = Row {
        points: heights.iter().map(|&z| at_height(z)).collect(),
        weights: vec![1.0; heights.len()],
        knots,
    };
    sheet(&near, &far, ORIGIN, width, along)
}

/// A flat fan whose apex is at the origin, with its vertex at `apex`.
fn fan_with_vertex_at(apex: Point3) -> (Body, H) {
    let knots = clamped(1, &[]);
    let far = across(&knots);
    let near = Row {
        knots,
        points: vec![ORIGIN; 2],
        weights: vec![1.0; 2],
    };
    sheet(&near, &far, apex, 1.0, Along::U)
}

#[test]
fn a_vertex_off_the_point_is_held_to_the_tolerance() {
    let (mut body, up) = fan_with_vertex_at(at_height(S.next_down()));
    loosen_edges(&mut body, up);
    assert_eq!(body.validate_geometry(session()), Ok(()));
    for off in [S, S.next_up()] {
        let (mut body, up) = fan_with_vertex_at(at_height(off));
        loosen_edges(&mut body, up);
        let expected = Misfit {
            kind: MisfitKind::CollapsedSideOffVertex,
            entity: Entity::HalfEdge(up),
            distance: off,
            parameter: 0.0,
        };
        assert_eq!(misfit(&body), expected);
        each_way_round(body, |body, h| assert_off(body, h, off));
    }
}

// The same on a cone, whose apex is at the origin exactly.
#[test]
fn a_cone_is_held_to_the_same_limit() {
    for (off, fits) in [(S.next_down(), true), (S, false), (S.next_up(), false)] {
        let mut body = cone_from(0.0, at_height(-off), 1.0);
        let h = marked(&body)[0];
        loosen_edges(&mut body, h);
        if fits {
            assert_eq!(body.validate_geometry(session()), Ok(()));
        } else {
            let found = misfit(&body);
            assert_eq!(found.kind, MisfitKind::CollapsedSideOffVertex);
            assert_eq!(found.distance, off);
        }
    }
}

// Where a loose edge reaches a vertex is that edge's business. How far a face
// may be from its vertex is not.
#[test]
fn only_the_vertex_can_allow_a_wider_path() {
    let off = 1.5 * S;
    let (mut body, up) = fan_with_vertex_at(at_height(off));
    loosen_vertex(&mut body, up);
    assert_eq!(body.validate_geometry(session()), Ok(()));

    let (mut body, up) = fan_with_vertex_at(at_height(off));
    loosen_edges(&mut body, up);
    assert_off(&body, up, off);

    let (mut body, up) = fan_with_vertex_at(at_height(2.0 * S));
    loosen_edges(&mut body, up);
    loosen_vertex(&mut body, up);
    assert_eq!(misfit(&body).kind, MisfitKind::VertexOffCurve);
}

#[test]
fn the_parameter_is_where_the_marked_halfedge_starts() {
    // Out of the domain by one step at the end of the path.
    let long = ParameterRange::new(0.0, TAU.next_up()).unwrap();
    for (k, v, reversed) in [(0, -FRAC_PI_2, false), (1, FRAC_PI_2, true)] {
        let mut body = sphere();
        let h = marked(&body)[k];
        mark(&mut body, h, line2([0.0, v], [1.0, 0.0], long), reversed);
        let found = misfit(&body);
        assert_eq!(found.kind, MisfitKind::PcurveOutsideSurface);
        assert_eq!(found.entity, Entity::HalfEdge(h));
        assert_eq!(found.distance, TAU.next_up() - TAU);
        assert_eq!(found.parameter, v);
    }
}

#[test]
fn a_path_outside_the_domain_by_one_step_is_a_fault() {
    let below = -f64::MIN_POSITIVE;
    for (path, by) in [
        (path([-f64::EPSILON, 0.0], [TAU, 0.0]), f64::EPSILON),
        (path([0.0, below], [TAU, below]), -below),
    ] {
        let mut body = cone();
        let h = marked(&body)[0];
        mark(&mut body, h, path, false);
        let expected = Misfit {
            kind: MisfitKind::PcurveOutsideSurface,
            entity: Entity::HalfEdge(h),
            distance: by,
            parameter: 0.0,
        };
        assert_eq!(misfit(&body), expected);
    }
}

// The path meets both its neighbours, but goes round a circle of radius 3.
#[test]
fn a_marker_laid_along_a_real_side_is_a_fault() {
    each_way_round(cylinder_without_a_rim(), |body, h| assert_off(body, h, 6.0));
}

#[test]
fn a_tiny_circle_about_the_vertex_is_collapsed() {
    let latitude = |radius: f64| radius - FRAC_PI_2;
    let ball = |radius| {
        let south = latitude(radius);
        sphere_from(south, at_height(south.sin()))
    };
    let cone = |radius| cone_from(radius, ORIGIN, 1.0);
    for (near, far) in [
        (cone(0.9 * S), cone(1.1 * S)),
        (ball(0.9 * S), ball(1.1 * S)),
    ] {
        assert_eq!(near.validate_geometry(session()), Ok(()));
        let mut far = far;
        let h = marked(&far)[0];
        loosen_edges(&mut far, h);
        each_way_round(far, |body, h| {
            let found = misfit(body);
            assert_eq!(found.kind, MisfitKind::CollapsedSideOffVertex);
            assert_eq!(found.entity, Entity::HalfEdge(h));
            assert!((found.distance - 1.1 * S).abs() < S * S);
        });
    }
}

/// The far side of a circle of radius `r` from a point on it is `2 r` away.
/// With these radii that is just under and just over the tolerance. The
/// samples see at most `2 r cos(pi / 32)`, which is under it for both.
const UNDER: f64 = 511.0 / 1024.0 * S;
const OVER: f64 = 513.0 / 1024.0 * S;

/// The point of the circle of radius `r` about the z axis, half a step round:
/// the point across from it is between two samples.
fn half_a_step_round(r: f64, z: f64) -> Point3 {
    Point3::new(r * HALF_STEP.cos(), r * HALF_STEP.sin(), z)
}

#[test]
fn the_farthest_point_of_an_arc_is_found_between_samples() {
    assert!(2.0 * OVER * (PI / 32.0).cos() < S);
    let south = |r: f64| r - FRAC_PI_2;
    let cone = |r| cone_from(r, half_a_step_round(r, 0.0), 1.0);
    let ball = |r| sphere_from(south(r), half_a_step_round(r, south(r).sin()));
    let pipe = |r| cylinder_from(r, half_a_step_round(r, 0.0));
    let tube = |r: f64| {
        let round = half_a_step_round(r, 0.0);
        bent_tube(r, Point3::new(1.0 + round.x, 0.0, round.y))
    };
    for (near, far) in [
        (cone(UNDER), cone(OVER)),
        (ball(UNDER), ball(OVER)),
        (pipe(UNDER), pipe(OVER)),
        (tube(UNDER), tube(OVER)),
    ] {
        assert_eq!(near.validate_geometry(session()), Ok(()));
        each_way_round(far, |body, h| assert_off(body, h, 2.0 * OVER));
    }
}

#[test]
fn the_farthest_point_is_found_whichever_way_the_path_is_written() {
    for (r, fits) in [(UNDER, true), (OVER, false)] {
        let mut body = cone_from(r, half_a_step_round(r, 0.0), 1.0);
        let h = marked(&body)[0];
        mark(&mut body, h, path([TAU, 0.0], [0.0, 0.0]), true);
        if fits {
            assert_eq!(body.validate_geometry(session()), Ok(()));
        } else {
            assert_off(&body, h, 2.0 * OVER);
        }
    }
}

/// Half a turn of a circle of radius `r` about the origin, as two arcs.
fn half_circle(r: f64) -> Row {
    let w = FRAC_1_SQRT_2;
    let points = [[1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [-1.0, 1.0], [-1.0, 0.0]];
    Row {
        knots: clamped(2, &[0.5, 0.5]),
        points: points.map(|[x, y]| Point3::new(r * x, r * y, 0.0)).to_vec(),
        weights: vec![1.0, w, 1.0, w, 1.0],
    }
}

fn half_spline_cone(r: f64, along: Along) -> (Body, H) {
    let far = half_circle(1.0).points;
    let far: Vec<_> = far.iter().map(|p| Point3::new(p.x, p.y, 1.0)).collect();
    sheet(&half_circle(r), &far, ORIGIN, 1.0, along)
}

// The control points of the circle are outside the tolerance from
// `r = S / sqrt(2)`, but the circle itself is not.
#[test]
fn a_tiny_spline_circle_about_the_vertex_is_collapsed() {
    for along in [Along::U, Along::V] {
        for r in [0.5, 0.72, 0.9, 1.0 - 1e-9] {
            let (body, _) = half_spline_cone(r * S, along);
            assert_eq!(body.validate_geometry(session()), Ok(()), "{r} {along:?}");
        }
        for r in [1.0 + 1e-9, 1.1] {
            let (mut body, up) = half_spline_cone(r * S, along);
            loosen_edges(&mut body, up);
            each_way_round(body, |body, h| assert_off(body, h, r * S));
        }
    }
}

// The circle is inside by less than the proof can tell, so the side is refused
// though it is collapsed.
#[test]
fn a_spline_side_that_cannot_be_proved_is_refused() {
    let (body, up) = half_spline_cone(S * (1.0 - 1e-15), Along::U);
    let found = misfit(&body);
    assert_eq!(found.kind, MisfitKind::CollapsedSideOffVertex);
    assert_eq!(found.entity, Entity::HalfEdge(up));
    assert!((S..1.01 * S).contains(&found.distance), "{found:?}");
}

// With the middle of three control points at height `h`, the row rises to
// `h / 2`.
#[test]
fn a_raised_control_point_counts_for_what_it_does_to_the_side() {
    let row = |height, along| raised(clamped(2, &[]), &[0.0, height, 0.0], 1.0, along);
    let twice = 2.0 * S;
    for along in [Along::U, Along::V] {
        for height in [S, 1.99 * S, twice.next_down()] {
            let (body, _) = row(height, along);
            assert_eq!(body.validate_geometry(session()), Ok(()), "{height}");
        }
        for height in [twice, twice.next_up(), 3.0 * S] {
            let (body, _) = row(height, along);
            each_way_round(body, |body, h| assert_off(body, h, height / 2.0));
        }
    }
}

/// The farthest point from zero of the parabola with these Bezier heights.
fn farthest([a, b, c]: [f64; 3]) -> f64 {
    let bend = a - 2.0 * b + c;
    let t = (a - b) / bend;
    assert!((0.0..=1.0).contains(&t));
    let peak = a - (a - b) * t;
    a.abs().max(c.abs()).max(peak.abs())
}

// A side is halved at most four times. Both sides here are collapsed: the
// first is proved by the fourth halving and not by the third, and the second
// would need a fifth.
#[test]
fn a_side_is_halved_four_times_and_no_more() {
    let row = |heights: [f64; 3], along| {
        let heights = heights.map(|h| h / 64.0 * S);
        assert!(farthest(heights) < S);
        raised(clamped(2, &[]), &heights, 1.0, along)
    };
    for along in [Along::U, Along::V] {
        let (body, _) = row([-60.0, 120.0, 38.0], along);
        assert_eq!(body.validate_geometry(session()), Ok(()), "{along:?}");
        let (body, _) = row([-57.0, 127.0, 31.0], along);
        each_way_round(body, |body, h| {
            let found = misfit(body);
            assert_eq!(found.kind, MisfitKind::CollapsedSideOffVertex);
            assert_eq!(found.entity, Entity::HalfEdge(h));
            assert!((S..1.01 * S).contains(&found.distance), "{found:?}");
        });
    }
}

// The peak is at 1 / 32 of the side, between the first two samples.
#[test]
fn a_bump_between_two_samples_is_found() {
    let row = |height, along| {
        let knots = clamped(1, &[1.0 / 64.0, 1.0 / 32.0, 3.0 / 64.0]);
        raised(knots, &[0.0, 0.0, height, 0.0, 0.0], 1.0, along)
    };
    for along in [Along::U, Along::V] {
        let (body, _) = row(S.next_down(), along);
        assert_eq!(body.validate_geometry(session()), Ok(()));
        for height in [S, 2.0 * S] {
            let (body, _) = row(height, along);
            each_way_round(body, |body, h| assert_off(body, h, height));
        }
    }
}

// The row is flat up to 1 / 2 and rises after it.
#[test]
fn only_the_part_of_a_side_under_the_path_counts() {
    let row = |width, along| {
        let knots = clamped(1, &[0.5, 0.75]);
        raised(knots, &[0.0, 0.0, 4.0 * S, 0.0], width, along)
    };
    for along in [Along::U, Along::V] {
        for width in [0.25, 0.5] {
            let (body, _) = row(width, along);
            assert_eq!(body.validate_geometry(session()), Ok(()), "{width}");
        }
        let (body, _) = row(1.0, along);
        each_way_round(body, |body, h| assert_off(body, h, 4.0 * S));
    }
}

// Halving brings the light control point's weight back to a usual size.
#[test]
fn weights_far_apart_do_not_stop_the_proof() {
    let knots = clamped(2, &[]);
    let far = across(&knots);
    let near = Row {
        knots,
        points: vec![ORIGIN, at_height(1.5 * S), ORIGIN],
        weights: vec![1.0, 1e-100, 1.0],
    };
    let (body, _) = sheet(&near, &far, ORIGIN, 1.0, Along::U);
    assert_eq!(body.validate_geometry(session()), Ok(()));
}

// The path goes up the cone and back. It is not a line, so it is only sampled.
// Its highest point is at a break, where a piece ends.
#[test]
fn a_path_of_another_type_is_sampled() {
    let spline = |height: f64| {
        let points = [[0.0, 0.0], [PI, height], [TAU, 0.0]];
        let points = points.map(|[u, v]| Point2::new(u, v)).to_vec();
        let knots = clamped(1, &[1.0 / 3.0]);
        Arc::new(NurbsCurve2::new(knots, points, vec![1.0; 3]).unwrap())
    };
    // The cone's ruling is 5 long for a height of 4.
    for (height, fits) in [(0.79 * S, true), (0.81 * S, false)] {
        let mut body = cone();
        let h = marked(&body)[0];
        mark(&mut body, h, spline(height), false);
        if fits {
            assert_eq!(body.validate_geometry(session()), Ok(()));
        } else {
            assert_off(&body, h, 1.25 * height);
        }
    }
}

// The path is slanted by less than the tolerance, across a flat fan.
#[test]
fn a_slanted_path_is_sampled() {
    for (slant, fits) in [(0.5 * S, true), (S, false)] {
        let (mut body, up) = fan_with_vertex_at(ORIGIN);
        body.set_edge_tolerance(body.halfedges().get(up).unwrap().edge(), Some(4.0 * S))
            .unwrap();
        mark(&mut body, up, path([0.0, 0.0], [1.0, slant]), false);
        let found = body.validate_geometry(session());
        if fits {
            assert_eq!(found, Ok(()));
        } else {
            assert_off(&body, up, 2.0f64.sqrt() * slant);
        }
    }
}

/// A path that is `path([0, 0], [2 pi, 0])` near its ends, and has no value
/// between them.
struct Broken;

impl Curve2 for Broken {
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 1.0).unwrap()
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        if (0.25..0.75).contains(&t) {
            return Err(GeometryError::Overflow);
        }
        Ok(Point2::new(t * TAU, 0.0))
    }

    fn derivatives(&self, _: f64, _: usize) -> Result<Curve2Derivatives, GeometryError> {
        Err(GeometryError::Overflow)
    }

    fn restricted(&self, _: ParameterRange) -> Result<Pcurve, GeometryError> {
        Err(GeometryError::Overflow)
    }
}

#[test]
fn a_path_that_cannot_be_evaluated_is_a_fault() {
    let mut body = cone();
    let h = marked(&body)[0];
    mark(&mut body, h, Arc::new(Broken), false);
    let expected = Misfit {
        kind: MisfitKind::NotEvaluable,
        entity: Entity::HalfEdge(h),
        distance: f64::INFINITY,
        parameter: 0.0,
    };
    assert_eq!(misfit(&body), expected);
}

// Against 2,001 samples of the side itself. A side that reaches the tolerance
// at one of them is always refused, and one that stays well inside passes.
#[test]
fn the_proof_agrees_with_dense_samples() {
    let mut rng = Rng::new(7);
    let (mut inside, mut outside) = (0, 0);
    for case in 0..600 {
        let degree = 1 + case % 4;
        let knots = clamped(degree, if case % 3 == 0 { &[0.375] } else { &[] });
        let count = knots.control_point_count();
        let mut coordinate = || 0.75 * S * (2.0 * rng.unit() - 1.0);
        let points: Vec<_> = (0..count)
            .map(|_| Point3::new(coordinate(), coordinate(), coordinate()))
            .collect();
        let weights: Vec<_> = (0..count).map(|_| 0.2 + 4.8 * rng.unit()).collect();
        let side = NurbsCurve::new(knots.clone(), points.clone(), weights.clone()).unwrap();
        let reach = (0..=2000)
            .map(|i| side.point_at(f64::from(i) / 2000.0).unwrap())
            .map(|p| (p - ORIGIN).length())
            .fold(0.0, f64::max);

        let far = across(&knots);
        let near = Row {
            knots,
            points,
            weights,
        };
        let along = if case % 2 == 0 { Along::U } else { Along::V };
        let (mut body, up) = sheet(&near, &far, ORIGIN, 1.0, along);
        for h in [up, prev(&body, up)] {
            let edge = body.halfedges().get(h).unwrap().edge();
            body.set_edge_tolerance(edge, Some(3.0 * S)).unwrap();
        }
        if reach >= S {
            let found = misfit(&body);
            assert_eq!(found.kind, MisfitKind::CollapsedSideOffVertex, "{case}");
            assert!(found.distance >= S, "{case}: {found:?}");
            outside += 1;
        } else if reach < 0.99 * S {
            assert_eq!(body.validate_geometry(session()), Ok(()), "{case}");
            inside += 1;
        }
    }
    assert!(inside > 100 && outside > 100, "{inside} {outside}");
}

// Check 3, then check 5, then this one, each over the whole body.
#[test]
fn the_path_is_checked_last() {
    let off = at_height(1.5 * S);
    let (mut body, up) = fan_with_vertex_at(off);
    assert_eq!(misfit(&body).kind, MisfitKind::VertexOffCurve);
    loosen_edges(&mut body, up);
    assert_off(&body, up, 1.5 * S);
    flip(&mut body, up);
    assert_eq!(misfit(&body).kind, MisfitKind::PcurvesApart);

    // The first marker is off its vertex, and the second path is missing.
    let mut body = sphere_from(1.1 * S - FRAC_PI_2, at_height(-1.0));
    let [first, second] = marked(&body)[..] else {
        panic!("a sphere has two poles");
    };
    loosen_edges(&mut body, first);
    assert_eq!(misfit(&body).entity, Entity::HalfEdge(first));
    body.remove_collapsed_side(second).unwrap();
    assert_eq!(misfit(&body).kind, MisfitKind::PcurvesApart);
}

// One path: the domain before the distance. Several: in storage order.
#[test]
fn the_domain_comes_before_the_distance_and_the_first_marker_before_the_next() {
    let long = ParameterRange::new(0.0, TAU.next_up()).unwrap();
    let mut body = cone_from(1.1 * S, ORIGIN, 1.0);
    let h = marked(&body)[0];
    loosen_edges(&mut body, h);
    mark(&mut body, h, line2([0.0, 0.0], [1.0, 0.0], long), false);
    assert_eq!(misfit(&body).kind, MisfitKind::PcurveOutsideSurface);

    let mut body = sphere_from(1.1 * S - FRAC_PI_2, at_height(-1.0));
    let [first, second] = marked(&body)[..] else {
        panic!("a sphere has two poles");
    };
    assert_eq!(second, twin(&body, first));
    loosen_edges(&mut body, first);
    let north = line2([0.0, FRAC_PI_2], [1.0, 0.0], long);
    mark(&mut body, second, north, true);
    let found = misfit(&body);
    assert_eq!(found.kind, MisfitKind::CollapsedSideOffVertex);
    assert_eq!(found.entity, Entity::HalfEdge(first));
}

#[test]
fn sound_bodies_pass_far_inside_the_default_tolerance() {
    let tight = Tolerance::new(1e-12, 1e-11).unwrap();
    for (name, body) in sound_bodies() {
        assert_eq!(body.validate_geometry(tol()), Ok(()), "{name}");
        assert_eq!(body.validate_geometry(tight), Ok(()), "{name}");
    }
}

#[test]
fn the_message_says_what_is_off() {
    let (mut body, up) = fan_with_vertex_at(at_height(S));
    loosen_edges(&mut body, up);
    let message = body.validate_geometry(session()).unwrap_err().to_string();
    assert!(
        message.contains("collapsed side leaves its vertex"),
        "{message}"
    );
}
