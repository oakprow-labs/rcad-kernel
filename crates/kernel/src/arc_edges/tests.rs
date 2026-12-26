use super::*;
use crate::new_arcs::new_arcs;
use crate::new_vertices::new_vertices;
use geometry::{Frame, Line, Vector2, Vector3};
use std::f64::consts::PI;
use test_bodies::{block, cylinder};
use topology::IdSource;

const T: f64 = 1.0 / 1024.0;

fn tolerance() -> Tolerance {
    Tolerance::new(T, 1e-11).unwrap()
}

fn frame(origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [o, z, x] = [origin, z, x].map(|[x, y, z]| Vector3::new(x, y, z));
    Frame::new(Point3::new(o.x, o.y, o.z), z, x, tolerance()).unwrap()
}

/// A drum of radius 2 and height 8 with its seam at `seam` radians, and a box
/// that covers it above a plane through (0, 0, 3), square to it or leaning.
fn drum_and_box(seam: f64, leans: bool) -> (Body, Body) {
    let (sin, cos) = seam.sin_cos();
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [cos, sin, 0.0]);
    let drum = cylinder(2.0, 8.0, &place, tolerance()).unwrap().body;
    let (s, c) = if leans { (0.28, 0.96) } else { (0.0, 1.0) };
    // The corner is 9 back along both axes of the plane.
    let place = frame([-9.0 * c, -9.0, 3.0 + 9.0 * s], [s, 0.0, c], [c, 0.0, -s]);
    let cover = block([18.0, 18.0, 12.0], &place, tolerance()).unwrap().body;
    let ids = IdSource::new();
    let copy = |from: &Body| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(from).unwrap();
        body
    };
    (copy(&drum), copy(&cover))
}

/// How far the surface at each p-curve is from the curve, at the worst of the
/// places looked at, all of which must be in the domains.
fn worst(edge: &ArcEdge, bodies: [&Body; 2]) -> f64 {
    let domain = edge.curve.domain();
    let mut worst: f64 = 0.0;
    for side in 0..2 {
        let pcurve = &edge.pcurves[side];
        assert_eq!(pcurve.domain(), domain);
        let face = bodies[side].faces().get(edge.faces[side]).unwrap();
        for i in 0..=256 {
            let t = domain.start() + domain.length() * f64::from(i) / 256.0;
            let t = t.min(domain.end());
            let at = pcurve.evaluate(t).unwrap();
            let on = face.surface().evaluate(at.u, at.v).unwrap();
            worst = worst.max((on - edge.curve.evaluate(t).unwrap()).length());
        }
    }
    worst
}

#[test]
fn an_arc_from_seam_to_seam_is_one_edge_wherever_its_curve_starts() {
    let mut run_on = 0;
    for seam in [0.0, 1.0, 0.5 * PI, 3.0, PI, 5.0] {
        for leans in [false, true] {
            let (a, b) = drum_and_box(seam, leans);
            let vertices = new_vertices(&a, &b, tolerance()).unwrap();
            let arcs = new_arcs(&a, &b, &vertices, tolerance()).unwrap();
            let edges = arc_edges(&a, &b, &arcs, tolerance()).unwrap();
            assert_eq!(edges.len(), 1);
            let edge = &edges[0];
            assert!(worst(edge, [&a, &b]) < T);
            let domain = edge.curve.domain();
            assert!((domain.length() - TAU).abs() < 1e-3);
            run_on += u32::from(domain.end() > TAU + 0.1);
            let seam = vertices[edge.ends.unwrap()[0]].position;
            for t in [domain.start(), domain.end()] {
                assert!((edge.curve.evaluate(t).unwrap() - seam).length() < T);
            }
            let [u, w] =
                [domain.start(), domain.end()].map(|t| edge.pcurves[0].evaluate(t).unwrap().u);
            assert!((w - u).abs() > TAU - 1e-3);
        }
    }
    assert!(run_on > 0);
}

/// The drum of [`drum_and_box`] and an arc up its side, `past` its lower end.
fn up_the_side(past: f64) -> Result<ArcEdge, SplitFaceError> {
    let (a, b) = drum_and_box(0.0, false);
    let is_side = |f: &Face| f.surface().as_any().is::<Cylinder>();
    let side = a.faces().iter().find(|(_, f)| is_side(f)).unwrap().0;
    let other = b.faces().iter().next().unwrap().0;
    let foot = Point3::new(-2.0, 0.0, -1.0);
    let domain = ParameterRange::new(0.0, 9.0).unwrap();
    let up = Vector3::new(0.0, 0.0, 1.0);
    let line = Line::new(foot, up, domain, tolerance()).unwrap();
    // A turn below the side's domain; on the other face it may lie anywhere.
    let on_side = Line2::new(Point2::new(-PI, -1.0), Vector2::new(0.0, 1.0), domain).unwrap();
    let on_other = Line2::new(Point2::new(0.0, 0.0), Vector2::new(0.0, 0.1), domain).unwrap();
    let curve = Arc::new(line);
    let curve = IntersectionCurve::new(curve, Arc::new(on_side), Arc::new(on_other), 0.0, false);
    let arc = NewArc {
        faces: [side, other],
        curve,
        from: 1.0 - past,
        to: 4.0,
        ends: None,
        tolerance: None,
    };
    arc_edges(&a, &b, &[arc], tolerance()).map(|mut edges| edges.remove(0))
}

#[test]
fn an_end_past_its_patch_is_drawn_in_by_less_than_the_tolerance_only() {
    let start = |edge: &ArcEdge| edge.curve.domain().start();
    assert_eq!(start(&up_the_side(0.0).unwrap()), 1.0);
    assert_eq!(start(&up_the_side(-0.5).unwrap()), 1.5);
    for past in [f64::EPSILON, 1e-9, 0.6 * T, T - T / 1024.0] {
        let edge = up_the_side(past).unwrap();
        assert!((0.0..1e-15).contains(&(start(&edge) - 1.0)), "{past}");
        assert_eq!(edge.pcurves[0].evaluate(2.0).unwrap().u, PI);
    }
    for past in [T, T + T / 1024.0, 0.5] {
        let found = up_the_side(past).map(|_| ()).unwrap_err();
        assert!(
            matches!(found, SplitFaceError::OffPatch { .. }),
            "{past}: {found:?}"
        );
    }
}

/// A closed spline in (u, v) round a unit square, which starts at `(0, 0)` and
/// ends `gap` from there.
fn square(gap: f64) -> NurbsCurve2 {
    let knots = [0.0, 0.0, 1.0, 2.0, 3.0, TAU, TAU];
    let points = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0], [0.0, gap]];
    let points = points.map(|[u, v]| Point2::new(u, v)).to_vec();
    let weights = vec![1.0, 1.0, 1.0, 1.0, 2.0];
    let knots = nurbs::KnotVector::new(1, knots.to_vec()).unwrap();
    NurbsCurve2::new(knots, points, weights).unwrap()
}

#[test]
fn a_closed_spline_is_run_on_past_its_end_with_the_gap_it_had() {
    let any = ParameterRange::new(-9.0, 9.0).unwrap();
    let plane = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = geometry::Plane::new(plane, any, any, tolerance()).unwrap();
    let range = ParameterRange::new(2.5, TAU + 1.5).unwrap();
    for gap in [0.0, T] {
        let spline = square(gap);
        let (joined, found) = across_end(&spline, range, &plane).unwrap().unwrap();
        assert_eq!(joined.domain(), range);
        assert_eq!(found, gap);
        for (t, want) in [(2.5, 2.5), (TAU, TAU), (TAU + 1.0, 1.0), (TAU + 1.5, 1.5)] {
            let [a, b] = [joined.point_at(t).unwrap(), spline.point_at(want).unwrap()];
            assert!((a.u - b.u).hypot(a.v - b.v) < 1e-12, "{t}");
        }
    }
}
