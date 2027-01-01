use super::*;
use crate::Operand;
use crate::edge_contacts::{edge_contacts, labelled_contacts, touching_contacts};
use crate::face_groups::face_of;
use crate::locate::parameter_on;
use crate::new_arcs::new_arcs;
use crate::new_vertices::new_vertices;
use crate::split_edges::split_edges;
use geometry::{Cylinder, Frame, Line, Plane, Vector2, Vector3};
use nurbs::NurbsCurve;
use std::f64::consts::{PI, TAU};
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
            let arcs = new_arcs(&a, &b, (&vertices, &[]), tolerance()).unwrap();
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
    up_the_side_but(|arc| arc.from = 1.0 - past)
}

/// An arc up the side of the drum from its lower end, changed by `change`.
fn up_the_side_but(change: impl Fn(&mut NewArc)) -> Result<ArcEdge, SplitFaceError> {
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
    let mut arc = NewArc {
        faces: [side, other],
        curve,
        from: 1.0,
        to: 4.0,
        ends: None,
        tolerance: None,
    };
    change(&mut arc);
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

#[test]
fn an_arc_a_rounding_past_the_end_of_its_curve_ends_there() {
    let edge = up_the_side_but(|arc| arc.to = 9.0_f64.next_up()).unwrap();
    assert_eq!(edge.curve.domain().end(), 9.0);
    let found = up_the_side_but(|arc| arc.to = 9.1).map(|_| ()).unwrap_err();
    assert!(
        matches!(found, SplitFaceError::UnsupportedCurve { .. }),
        "{found:?}"
    );
}

#[test]
fn an_edge_stores_an_error_of_the_tolerance_or_what_its_arc_needs_if_more() {
    let stored = |error: f64, needs: Option<f64>| {
        let edge = up_the_side_but(|arc| {
            arc.curve.error = error;
            arc.tolerance = needs;
        });
        edge.unwrap().tolerance
    };
    assert_eq!(stored(T.next_down(), None), None);
    assert_eq!(stored(T, None), Some(T.next_up()));
    assert_eq!(stored(0.0, Some(3.0 * T)), Some(3.0 * T));
    assert_eq!(stored(2.0 * T, Some(3.0 * T)), Some(3.0 * T));
    assert_eq!(stored(2.0 * T, Some(1.5 * T)), Some((2.0 * T).next_up()));
}

/// A closed spline in (u, v) round a unit square, which starts at `(0, 0)` and
/// ends `gap` from there.
fn square(gap: f64) -> NurbsCurve2 {
    square_from(0.0, gap)
}

/// The [`square`] whose parameter starts at `start`.
fn square_from(start: f64, gap: f64) -> NurbsCurve2 {
    let knots = [0.0, 0.0, 1.0, 2.0, 3.0, TAU, TAU].map(|t| start + t);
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

/// The ends of ranges past `start + TAU` that are at an inner knot of a [`square_from`]
/// `start`, once rounded, and the next numbers to both sides. The last two values are
/// the end in the first turn and the knot.
fn ends_at_knots(start: f64) -> Vec<[f64; 3]> {
    let close = start + TAU;
    let mut ends = Vec::new();
    for knot in [1.0, 2.0, 3.0].map(|t| start + t) {
        let end = close + (knot - start);
        for end in [end.next_down(), end, end.next_up()] {
            ends.push([end, start + (end - close), knot]);
        }
    }
    ends
}

// Past the end of the domain the parameters are larger and so further apart, and an end
// just past a knot can round to the same place as the knot.
#[test]
fn a_closed_spline_is_run_on_to_an_end_a_rounding_from_a_knot() {
    let any = ParameterRange::new(-9.0, 9.0).unwrap();
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = geometry::Plane::new(place, any, any, tolerance()).unwrap();
    let mut as_one = 0;
    for start in [0.0, 0.7, -2.6] {
        let flat = square_from(start, 0.0);
        let points = flat.control_points().iter();
        let points = points.map(|p| Point3::new(p.u, p.v, 0.0)).collect();
        let weights = flat.weights().to_vec();
        let solid = NurbsCurve::new(flat.knots().clone(), points, weights).unwrap();
        for [end, later, knot] in ends_at_knots(start) {
            let close = flat.domain().end();
            as_one += u32::from(later > knot && close + (knot - start) == end);
            let range = ParameterRange::new(start + 3.5, end).unwrap();
            let (joined, _) = across_end(&flat, range, &plane).unwrap().unwrap();
            assert_eq!(joined.domain(), range);
            let [a, b] = [joined.point_at(end), flat.point_at(later)].map(Result::unwrap);
            assert!((a.u - b.u).hypot(a.v - b.v) < 1e-14, "{start} {end}");
            let (joined, _) = curve_across_end(&solid, range, tolerance())
                .unwrap()
                .unwrap();
            assert_eq!(joined.domain(), range);
            let [a, b] = [joined.evaluate(end), solid.evaluate(later)].map(Result::unwrap);
            assert!((a - b).length() < 1e-14, "{start} {end}");
        }
    }
    assert!(as_one > 0);
}

#[test]
fn a_gap_of_the_tolerance_in_a_closed_p_curve_is_not_joined() {
    let any = ParameterRange::new(-9.0, 9.0).unwrap();
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = geometry::Plane::new(place, any, any, tolerance()).unwrap();
    let circle = Circle::new(place, 1.0, ParameterRange::FULL_TURN, tolerance()).unwrap();
    let range = ParameterRange::new(2.5, TAU + 1.5).unwrap();
    let joined = |gaps: [f64; 2]| {
        let [first, second] = gaps.map(|gap| Arc::new(square(gap)));
        let whole = IntersectionCurve::new(Arc::new(circle), first, second, 0.0, true);
        let found = run_on(&whole, range, [&plane, &plane], tolerance()).unwrap();
        found.map(|(_, gap)| gap)
    };
    let under = T.next_down();
    assert_eq!(joined([0.0, under]), Some(under));
    assert_eq!(joined([under, 0.0]), Some(under));
    assert_eq!(joined([0.0, T]), None);
    assert_eq!(joined([T, 0.0]), None);
}

/// [`square`] in space, in the plane `z = 0`.
fn square_in_space(gap: f64) -> NurbsCurve {
    let flat = square(gap);
    let points = flat.control_points().iter();
    let points = points.map(|p| Point3::new(p.u, p.v, 0.0)).collect();
    NurbsCurve::new(flat.knots().clone(), points, flat.weights().to_vec()).unwrap()
}

// The fitted curve of two cylinders is a closed spline, and an arc of it can run
// past where it starts.
#[test]
fn a_closed_spline_in_space_is_run_on_with_a_gap_under_the_tolerance_only() {
    let any = ParameterRange::new(-9.0, 9.0).unwrap();
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = geometry::Plane::new(place, any, any, tolerance()).unwrap();
    let range = ParameterRange::new(2.5, TAU + 1.5).unwrap();
    let joined = |gap: f64, closed: bool| {
        let [first, second] = [0.0; 2].map(|gap| Arc::new(square(gap)));
        let curve = Arc::new(square_in_space(gap));
        let whole = IntersectionCurve::new(curve, first, second, 0.0, closed);
        let found = run_on(&whole, range, [&plane, &plane], tolerance()).unwrap();
        found.map(|(shapes, gap)| (shapes.curve, gap))
    };
    for gap in [0.0, T.next_down()] {
        let (curve, found) = joined(gap, true).unwrap();
        assert_eq!(curve.domain(), range);
        assert_eq!(found, gap);
        let whole = square_in_space(gap);
        for (t, want) in [(2.5, 2.5), (TAU, TAU), (TAU + 1.0, 1.0), (TAU + 1.5, 1.5)] {
            let off = curve.evaluate(t).unwrap() - whole.evaluate(want).unwrap();
            assert!(off.length() <= 2.0 * gap + 1e-12, "{t}");
        }
    }
    assert!(joined(T, true).is_none());
    assert!(joined(0.0, false).is_none());
}

/// An arc from `from` to `to` on a circle round the end of the drum, whose
/// parameter starts at `start`. Its p-curves have an `error` and a `gap`.
fn round_the_end(start: f64, [from, to]: [f64; 2], error: f64, gap: f64) -> ArcEdge {
    let (a, b) = drum_and_box(0.0, false);
    let flat = |body: &Body| {
        let mut faces = body.faces().iter();
        let found = faces.find(|(_, f)| !f.surface().as_any().is::<Cylinder>());
        found.unwrap().0
    };
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let turn = ParameterRange::new(start, start + TAU).unwrap();
    let circle = Circle::new(place, 1.0, turn, tolerance()).unwrap();
    let [first, second] = [0.0, gap].map(|gap| Arc::new(square_from(start, gap)));
    let arc = NewArc {
        faces: [flat(&a), flat(&b)],
        curve: IntersectionCurve::new(Arc::new(circle), first, second, error, true),
        from,
        to,
        ends: None,
        tolerance: None,
    };
    arc_edges(&a, &b, &[arc], tolerance()).unwrap().remove(0)
}

#[test]
fn an_edge_stores_the_error_of_its_p_curves_with_the_gap_that_a_join_closed() {
    let stored = |error, gap| round_the_end(0.0, [2.5, TAU + 1.5], error, gap).tolerance;
    assert_eq!(stored(0.5 * T, 0.5 * T), Some(T.next_up()));
    assert_eq!(stored(0.5 * T, 0.75 * T), Some((1.25 * T).next_up()));
    assert_eq!(stored(0.5 * T, T.next_down() - 0.5 * T), None);
}

// A circle cut a little short of a turn is closed too, and starts anywhere. A
// join moves the knots past the end there and back, which rounds these ends to
// another number.
#[test]
fn an_arc_is_run_on_from_a_curve_that_starts_anywhere() {
    for (start, to) in [
        (6.32554060401062, 14.45474583206349),
        (6.954062199738883, 15.253131307183745),
        (6.627058626505028, 14.99474437940311),
        (6.195548974539942, 14.956206102330478),
        (1.0, 8.0),
    ] {
        let edge = round_the_end(start, [start + 3.5, to], 0.0, 0.0);
        let domain = edge.curve.domain();
        assert!((domain.end() - to).abs() < 1e-14, "{start}");
        assert!(edge.pcurves.iter().all(|p| p.domain() == domain));
    }
}

// The part of a spline is drawn in to where the whole is inside. That its own
// last point could round to the other side is guarded against, and not seen here.
#[test]
fn a_part_of_a_spline_is_inside_its_patch_to_the_last_bit() {
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let heights = ParameterRange::new(0.0, 8.0).unwrap();
    let turn = ParameterRange::FULL_TURN;
    let side = Cylinder::new(place, 2.0, turn, heights, tolerance()).unwrap();
    let wide = ParameterRange::new(0.0, 1.0).unwrap();
    let circle = Circle::new(place, 2.0, wide, tolerance()).unwrap();
    for i in 1..200 {
        let part = |k: f64| (f64::from(i) * k).fract();
        // It passes the seam by up to 1e-5 at its end.
        let past = 1e-5 * part(0.618);
        let points = [
            3.0 + part(0.414),
            4.0 + part(0.732),
            5.0 + part(0.236),
            TAU + past,
        ];
        let points = points.map(|u| Point2::new(u, 1.0 + part(0.303))).to_vec();
        let knots = nurbs::KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
        let spline: SharedPcurve = Arc::new(NurbsCurve2::new(knots, points, vec![1.0; 4]).unwrap());
        let shapes = Shapes {
            curve: Arc::new(circle),
            pcurves: [spline.clone(), spline],
        };
        let id = topology::StableId::new(1).unwrap();
        let names = [EntityRef::face(id); 2];
        let surfaces: [&dyn Surface; 2] = [&side, &side];
        let held = held(shapes, names, surfaces, tolerance()).unwrap();
        let domain = held.curve.domain();
        for t in [domain.start(), domain.end()] {
            assert!(!held.outside(surfaces, t).unwrap(), "{i}");
        }
    }
}

// A boolean has no `NonManifoldResult` that names such an arc, as each operand
// keeps one side of an arc where they cross, so its names are read here.
#[test]
fn an_arc_that_is_an_edge_names_the_edge_and_the_face_it_is_in() {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let base = block(
        [8.0; 3],
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        tolerance(),
    );
    // One face at the edge on the y axis of the wedge rises and one falls.
    let place = frame([4.0, 2.0, 8.0], [half, 0.0, half], [half, 0.0, -half]);
    let wedge = block([2.0, 4.0, 1.0], &place, tolerance());
    let ids = IdSource::new();
    let [base, wedge] = [base.unwrap().body, wedge.unwrap().body].map(|from| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(&from).unwrap();
        body
    });
    let top = base.faces().iter().find(|(_, face)| {
        let plane = face.surface().as_any().downcast_ref::<Plane>().unwrap();
        plane.frame().origin().z == 8.0 && plane.frame().z_axis().z == 1.0
    });
    let top = EntityRef::face(base.faces().id(top.unwrap().0).unwrap());
    let ridge = wedge.edges().iter().find(|(_, edge)| {
        let domain = edge.curve().domain();
        [domain.start(), domain.end()].iter().all(|&t| {
            let end = edge.curve().evaluate(t).unwrap();
            (end.x - 4.0).abs() < T && (end.z - 8.0).abs() < T
        })
    });
    let ridge = EntityRef::edge(wedge.edges().id(ridge.unwrap().0).unwrap());
    for (operands, want) in [
        ([&base, &wedge], [top, ridge]),
        ([&wedge, &base], [ridge, top]),
    ] {
        let [first, second] = operands;
        let (new, contacts) = touching_contacts(first, second, tolerance()).unwrap();
        let cuts = [
            split_edges(first, Operand::First, &new, tolerance()).unwrap(),
            split_edges(second, Operand::Second, &new, tolerance()).unwrap(),
        ];
        let edges = contact_edges(operands, [&cuts[0], &cuts[1]], &contacts, tolerance()).unwrap();
        assert_eq!(edges.len(), 1);
        assert_eq!(edges[0].names, want);
    }
}

// The far end of the prism's edge at x = 0 is half a tolerance off the edge of
// the cube. No contact is found further off than the tolerance, so the arcs are
// made at tighter ones than the one the contact was found at.
#[test]
fn a_merged_edge_stores_a_gap_from_the_tolerance_up_to_the_growth_limit() {
    let corners = [[0.0, 8.0], [2.0, 10.0], [4.0, 8.0], [2.0, 6.0]];
    let at = |i: usize| {
        let [x, z] = corners[i % 4];
        Point3::new(x, 2.0, z)
    };
    let curves = (0..4)
        .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
        .map(construct::ProfileCurve::Line)
        .collect();
    let angle = tolerance().angular();
    let profile = construct::Profile::new(curves, Vec::new(), angle, tolerance()).unwrap();
    let by = Vector3::new(0.0, 4.0, T / 2.0);
    let prism = crate::extrude_solid(&profile, by, tolerance(), IdSource::new()).unwrap();
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cube = block([8.0; 3], &place, tolerance()).unwrap().body;
    let ids = IdSource::new();
    // The prism is first, so the gap is measured on the faces of the cube.
    let [a, b] = [prism.body(), &cube].map(|from| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(from).unwrap();
        body
    });
    let (new, contacts) = touching_contacts(&a, &b, tolerance()).unwrap();
    let cuts = [
        split_edges(&a, Operand::First, &new, tolerance()).unwrap(),
        split_edges(&b, Operand::Second, &new, tolerance()).unwrap(),
    ];
    let made = |linear: f64| {
        let at = Tolerance::new(linear, angle).unwrap();
        let edges = contact_edges([&a, &b], [&cuts[0], &cuts[1]], &contacts, at);
        edges.map(|edges| {
            let both = |edge: &&ArcEdge| matches!(edge.held, Some(Held::Both { .. }));
            edges.iter().find(both).unwrap().tolerance
        })
    };
    let gap = T / 2.0;
    assert_eq!(made(gap.next_up()).unwrap(), None);
    assert_eq!(made(gap).unwrap(), Some(gap.next_up()));
    assert_eq!(made(T / 19.0).unwrap(), Some(gap.next_up()));
    let past = made(T / 21.0);
    let fault = matches!(
        past,
        Err(SplitFaceError::Fault(
            BooleanFault::ToleranceExceeded { .. }
        ))
    );
    assert!(fault, "{:?}", past.map(|_| ()));
}

// The top rim of the flush pocket is tilted by half a tolerance. No contact is
// found further off than the tolerance, so its arc is made at tighter ones.
#[test]
fn a_rim_off_its_plane_by_a_tighter_tolerance_stores_the_gap() {
    let gap = T / 2.0;
    let (sin, cos) = (gap / 2.0).atan().sin_cos();
    let cube = block(
        [8.0; 3],
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        tolerance(),
    );
    let place = frame(
        [4.0 - 3.0 * sin, 4.0, 8.0 - 3.0 * cos],
        [sin, 0.0, cos],
        [cos, 0.0, -sin],
    );
    let drum = cylinder(2.0, 3.0, &place, tolerance());
    let ids = IdSource::new();
    let [a, b] = [drum.unwrap().body, cube.unwrap().body].map(|from| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(&from).unwrap();
        body
    });
    let (new, contacts) = touching_contacts(&a, &b, tolerance()).unwrap();
    let cuts = [
        split_edges(&a, Operand::First, &new, tolerance()).unwrap(),
        split_edges(&b, Operand::Second, &new, tolerance()).unwrap(),
    ];
    let made = |linear: f64| {
        let at = Tolerance::new(linear, tolerance().angular()).unwrap();
        let edges = contact_edges([&a, &b], [&cuts[0], &cuts[1]], &contacts, at).unwrap();
        assert!(!edges.is_empty());
        edges
            .iter()
            .filter_map(|edge| edge.tolerance)
            .reduce(f64::max)
    };
    assert_eq!(made(tolerance().linear()), None);
    let stored = made(T / 4.0).unwrap();
    assert!((stored - gap).abs() < 1e-3 * gap, "{stored} not {gap}");
}

fn two_names() -> [EntityRef; 2] {
    let ids = IdSource::new();
    let body = block(
        [1.0; 3],
        &frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        tolerance(),
    );
    let mut copy = Body::new(ids);
    copy.copy_from_with_new_ids(&body.unwrap().body).unwrap();
    let mut faces = copy.faces().iter().map(|(face, _)| face);
    let mut name = || EntityRef::face(copy.faces().id(faces.next().unwrap()).unwrap());
    [name(), name()]
}

#[test]
fn an_edge_stores_an_error_from_the_tolerance_up_to_the_growth_limit() {
    let limit = tolerance().max_entity_linear();
    let names = two_names();
    let of = |off| stored(off, names, tolerance());
    assert_eq!(of(T.next_down()), Ok(None));
    assert_eq!(of(T), Ok(Some(T.next_up())));
    assert_eq!(of(limit.next_down()), Ok(Some(limit)));
    let from = names.to_vec();
    let past = SplitFaceError::Fault(BooleanFault::ToleranceExceeded { from });
    assert_eq!(of(limit), Err(past));
}

// The p-curve of a tilted circle is a circle of the same radius on the plane,
// farthest from it a quarter turn from the line that the two planes share: by
// the chord of the tilt at that radius.
#[test]
fn a_rim_is_measured_where_it_is_farthest_from_the_plane() {
    let (sin, cos) = 0.01f64.sin_cos();
    let chord = 4.0 * 0.005f64.sin();
    let tilted = frame([0.0; 3], [0.0, -sin, cos], [1.0, 0.0, 0.0]);
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let any = ParameterRange::new(-4.0, 4.0).unwrap();
    let plane = Plane::new(place, any, any, tolerance()).unwrap();
    // From before the top at a quarter turn to after it, and short of it.
    for (to, want) in [(3.0, chord), (1.0, chord * 1.0f64.sin())] {
        let range = ParameterRange::new(0.0, to).unwrap();
        let circle = Circle::new(tilted, 2.0, range, tolerance()).unwrap();
        let curve: SharedCurve = Arc::new(circle);
        let (_, off) = pcurve_on_plane(&plane, &curve, two_names(), tolerance()).unwrap();
        assert!((off - want).abs() < 1e-12, "{off} not {want}");
    }
}

/// A drum of radius 2 pushed out of a circle whose parameter starts at `from`.
/// Its caps end twice the linear tolerance of `at` past its rims.
fn pushed(height: f64, place: Frame, from: f64, at: Tolerance) -> Body {
    let range = ParameterRange::new(from, from + TAU).unwrap();
    let circle = Circle::new(place, 2.0, range, at).unwrap();
    let curves = vec![construct::ProfileCurve::Circle(circle)];
    let profile = construct::Profile::new(curves, Vec::new(), at.angular(), at).unwrap();
    let up = place.z_axis() * height;
    let made = crate::extrude_solid(&profile, up, at, IdSource::new()).unwrap();
    made.body().duplicate()
}

/// A tolerance that leaves the caps of a drum that is pushed with it 2e-5 past
/// its rims, which is far less than the drums here are moved by.
fn fine() -> Tolerance {
    Tolerance::new(1e-5, tolerance().angular()).unwrap()
}

/// The two drums as bodies that share one source of names.
fn together(drums: [Body; 2]) -> (Body, Body) {
    let ids = IdSource::new();
    let [a, b] = drums.map(|drum| {
        let mut body = Body::new(ids.clone());
        body.copy_from_with_new_ids(&drum).unwrap();
        body
    });
    (a, b)
}

/// Drums of radius 2, 0 to 3 and on it one to 5, its base at `over` from the
/// top of the first. Its seam is `seam` radians round, and it is upside down if
/// `down` is set. Its caps end just past its rims if `tight` is set.
fn stacked(seam: f64, down: bool, over: f64, tight: bool) -> (Body, Body) {
    let low = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let (sin, cos) = seam.sin_cos();
    let (z, up) = if down { (5.0, -1.0) } else { (3.0, 1.0) };
    let high = frame([over, 0.0, z], [0.0, 0.0, up], [cos, sin, 0.0]);
    let low = cylinder(2.0, 3.0, &low, tolerance()).unwrap().body;
    let high = if tight {
        pushed(2.0, high, 0.0, fine())
    } else {
        cylinder(2.0, 2.0, &high, tolerance()).unwrap().body
    };
    together([low, high])
}

/// The edges that are of both bodies where the rims of `a` and `b` run along
/// one another, made at the linear tolerance `linear`, and the second body cut.
fn rims_joined(a: &Body, b: &Body, linear: f64) -> (Vec<ArcEdge>, SplitEdges) {
    let (new, contacts) = edge_contacts(a, b, tolerance()).unwrap();
    let cuts = [
        split_edges(a, Operand::First, &new, tolerance()).unwrap(),
        split_edges(b, Operand::Second, &new, tolerance()).unwrap(),
    ];
    let at = Tolerance::new(linear, tolerance().angular()).unwrap();
    let edges = contact_edges([a, b], [&cuts[0], &cuts[1]], &contacts, at).unwrap();
    let [_, second] = cuts;
    (edges, second)
}

/// That each p-curve of the second body is inside its face's domain and no
/// further than `reach` from the arc's curve, and that its halfedge runs the
/// way the curve does.
#[track_caller]
fn assert_along(edge: &ArcEdge, second: &SplitEdges, reach: f64) {
    let Some(Held::Both { halfedges, pcurves }) = &edge.held else {
        panic!("not an edge of both");
    };
    let body = &second.body;
    let own = body.halfedges().get(halfedges[1]).unwrap();
    let domain = edge.curve.domain();
    for (halfedge, pcurve) in [halfedges[1], own.twin()].into_iter().zip(pcurves) {
        let face = face_of(body, halfedge).unwrap();
        let surface = body.faces().get(face).unwrap().surface();
        for i in 0..=1024 {
            let t = domain.start() + domain.length() * f64::from(i) / 1024.0;
            let at = pcurve.evaluate(t.min(domain.end())).unwrap();
            assert!(surface.u_domain().check(at.u).is_ok(), "u {}", at.u);
            assert!(surface.v_domain().check(at.v).is_ok(), "v {}", at.v);
            let on = surface.evaluate(at.u, at.v).unwrap();
            let gap = (on - edge.curve.evaluate(t.min(domain.end())).unwrap()).length();
            assert!(gap <= reach, "{gap} over {reach}");
        }
    }
    let theirs = body.edges().get(own.edge()).unwrap();
    let middle = 0.5 * (domain.start() + domain.end());
    let at = edge.curve.evaluate(middle).unwrap();
    let t = parameter_on(theirs.curve(), at, tolerance()).unwrap();
    let ways = theirs.curve().tangent(t, tolerance()).unwrap();
    let dot = ways.dot(edge.curve.tangent(middle, tolerance()).unwrap());
    assert_eq!(dot > 0.0, theirs.halfedge() == halfedges[1]);
}

#[test]
fn a_rim_on_a_rim_is_one_edge_of_both() {
    // In line there is one arc, from the seam round to it, and else two.
    let turns = [(0.0, 1), (1.0, 2), (PI, 2)];
    for (seam, arcs) in turns {
        for down in [false, true] {
            let (a, b) = stacked(seam, down, 0.0, false);
            for (a, b) in [(&a, &b), (&b, &a)] {
                let (edges, second) = rims_joined(a, b, T);
                assert_eq!(edges.len(), arcs, "{seam} {down}");
                // Two arcs have the same ends, and are two pieces all the same.
                if let [one, two] = &edges[..] {
                    let of = |edge: &ArcEdge| edge.held.as_ref().and_then(|held| held.of(1));
                    assert_ne!(of(one), of(two), "{seam} {down}");
                    assert_ne!(one.curve.domain(), two.curve.domain(), "{seam} {down}");
                }
                for edge in &edges {
                    let [one, two] = edge.names;
                    assert!(one.kind == crate::Kind::Edge && two.kind == one.kind && one != two);
                    assert_eq!(edge.tolerance, None, "{seam} {down}");
                    assert_along(edge, &second, 1e-9);
                }
            }
        }
    }
}

// The second drum is half a tolerance to the side. Where its caps end just past
// its rims, the first's circle leaves the domain of one.
#[test]
fn a_rim_beside_the_other_stores_the_gap_from_a_tighter_tolerance_on() {
    let off = T / 2.0;
    for (seam, tight) in [(0.0, false), (1.0, false), (0.0, true), (1.0, true)] {
        let (a, b) = stacked(seam, false, off, tight);
        let (edges, second) = rims_joined(&a, &b, T);
        assert!(!edges.is_empty());
        for edge in &edges {
            assert_eq!(edge.tolerance, None, "{seam}");
            assert_along(edge, &second, T);
        }
        let (edges, second) = rims_joined(&a, &b, T / 4.0);
        for edge in &edges {
            // With the seams apart the ends on the wall are not quite at the
            // angles of the arc's ends, which adds to the bound.
            let stored = edge.tolerance.unwrap();
            assert!(
                off * (1.0 - 1e-9) <= stored && stored < 2.0 * off,
                "{stored}"
            );
            // The bound of a circle that is drawn as the cap has it has no
            // slack here, so a gap that is found can be a rounding over it.
            assert_along(edge, &second, stored * (1.0 + 1e-9));
        }
    }
}

// A quarter of a tilted rim, whose height runs from 0 to its highest: no turn
// of the height is inside it, and both ends are on the wall. The chord is
// farthest where the sine is as steep as it, at `cos t = 2 / pi`.
#[test]
fn a_tilted_rim_on_a_wall_is_measured_where_it_is_as_steep_as_the_chord() {
    let (sin, cos) = 1e-3f64.sin_cos();
    let height = 2.0 * sin;
    let tilted = frame([0.0; 3], [0.0, -sin, cos], [1.0, 0.0, 0.0]);
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let along = ParameterRange::new(-4.0, 4.0).unwrap();
    let wall = Cylinder::new(place, 2.0, ParameterRange::FULL_TURN, along, tolerance()).unwrap();
    let most = 2.0 / PI;
    let far = (1.0 - most * most).sqrt() - most * most.acos();
    assert!((far - 0.2105).abs() < 1e-4);
    // Up the first quarter, and down the second, on parameters that are whole
    // turns from the wall's angles, up to near the largest that are allowed.
    let quarters = [(0.0, [0.0, height]), (PI / 2.0, [height, 0.0])];
    for ((from, v), turns) in quarters
        .into_iter()
        .flat_map(|q| [0.0, 4.0, -5.0, 1303.0, -1303.0].map(|n| (q, n)))
    {
        let start = from + turns * TAU;
        let range = ParameterRange::new(start, start + PI / 2.0).unwrap();
        let circle = Circle::new(tilted, 2.0, range, tolerance()).unwrap();
        let curve: SharedCurve = Arc::new(circle);
        let places = [Point2::new(from, v[0]), Point2::new(from + PI / 2.0, v[1])];
        let (_, off) = pcurve_on_wall(&wall, &curve, places, two_names()).unwrap();
        let want = far * height;
        assert!((off - want).abs() < 1e-4 * want, "{off} not {want}");
    }
}

#[test]
fn a_rim_on_a_wall_is_measured_across_the_axis_too() {
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let along = ParameterRange::new(-4.0, 4.0).unwrap();
    let wall = Cylinder::new(place, 2.0, ParameterRange::FULL_TURN, along, tolerance()).unwrap();
    let places = [Point2::new(0.0, 0.0), Point2::new(TAU, 0.0)];
    // A rim that is wider, and one whose centre is to the side, by the same.
    let off = T / 2.0;
    for (centre, radius) in [(0.0, 2.0 + off), (off, 2.0)] {
        let at = frame([centre, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let circle = Circle::new(at, radius, ParameterRange::FULL_TURN, tolerance()).unwrap();
        let curve: SharedCurve = Arc::new(circle);
        let (_, found) = pcurve_on_wall(&wall, &curve, places, two_names()).unwrap();
        assert!((found - off).abs() < 1e-9, "{found} not {off}");
    }
}

// A rim whose parameter starts far from zero is followed to the same places.
#[test]
fn a_rim_far_from_the_zero_of_its_parameter_stays_on_a_tight_cap() {
    let off = 0.6 * T;
    let low = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let high = frame([off, 0.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    for from in [20.0, 100.0, -30.0] {
        let low = pushed(3.0, low, from, tolerance());
        let (a, b) = together([low, pushed(2.0, high, 0.0, fine())]);
        let (edges, second) = rims_joined(&a, &b, T);
        assert!(!edges.is_empty());
        for edge in &edges {
            assert_along(edge, &second, T);
        }
    }
}

#[test]
fn a_rim_is_measured_at_its_turns_however_far_its_parameter_is_from_zero() {
    let (sin, cos) = 0.01f64.sin_cos();
    let chord = 4.0 * 0.005f64.sin();
    let tilted = frame([0.0; 3], [0.0, -sin, cos], [1.0, 0.0, 0.0]);
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let any = ParameterRange::new(-4.0, 4.0).unwrap();
    let plane = Plane::new(place, any, any, tolerance()).unwrap();
    for turns in [4.0, -5.0, 1303.0, -1303.0] {
        let start = turns * TAU;
        let range = ParameterRange::new(start, start + 3.0).unwrap();
        let circle = Circle::new(tilted, 2.0, range, tolerance()).unwrap();
        let curve: SharedCurve = Arc::new(circle);
        let (_, off) = pcurve_on_plane(&plane, &curve, two_names(), tolerance()).unwrap();
        assert!((off - chord).abs() < 1e-9, "{off} not {chord}");
    }
}

// The centre below the plane puts the largest height at one of the two turns,
// and above it at the other.
#[test]
fn a_rim_is_measured_at_the_turn_below_the_plane_as_above_it() {
    let (sin, cos) = 0.001f64.sin_cos();
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let any = ParameterRange::new(-4.0, 4.0).unwrap();
    let plane = Plane::new(place, any, any, tolerance()).unwrap();
    for above in [-0.001, 0.001] {
        let tilted = frame([0.0, 0.0, above], [0.0, -sin, cos], [1.0, 0.0, 0.0]);
        let circle = Circle::new(tilted, 2.0, ParameterRange::FULL_TURN, tolerance()).unwrap();
        let curve: SharedCurve = Arc::new(circle);
        let (_, off) = pcurve_on_plane(&plane, &curve, two_names(), tolerance()).unwrap();
        let want = 0.001 + 2.0 * sin;
        assert!((off - want).abs() < 1e-9, "{above}: {off} not {want}");
    }
}

/// How far the surface at `pcurve` is from `curve`, at the most of many places.
fn farthest(surface: &dyn Surface, curve: &SharedCurve, pcurve: &SharedPcurve) -> f64 {
    let domain = curve.domain();
    (0..=4096).fold(0.0, |most: f64, i| {
        let t = domain.start() + domain.length() * f64::from(i) / 4096.0;
        let t = t.min(domain.end());
        let at = pcurve.evaluate(t).unwrap();
        let on = surface.evaluate(at.u, at.v).unwrap();
        most.max((on - curve.evaluate(t).unwrap()).length())
    })
}

fn wall_of_radius_2() -> Cylinder {
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let along = ParameterRange::new(-4.0, 4.0).unwrap();
    Cylinder::new(place, 2.0, ParameterRange::FULL_TURN, along, tolerance()).unwrap()
}

/// The stored bound of a whole rim on `wall_of_radius_2` whose line runs from
/// the angle `from` to `to`, and the largest gap found along it.
fn on_wall(circle: Circle, from: f64, to: f64) -> (f64, f64) {
    let wall = wall_of_radius_2();
    let curve: SharedCurve = Arc::new(circle);
    let places = [Point2::new(from, 0.0), Point2::new(to, 0.0)];
    let (line, bound) = pcurve_on_wall(&wall, &curve, places, two_names()).unwrap();
    (bound, farthest(&wall, &curve, &line))
}

// Narrower than the wall by as much as its centre is to the side: the two
// cancel at both ends of the arc, and add half way round.
#[test]
fn a_rim_off_in_centre_and_radius_is_measured_between_its_ends() {
    let off = T / 4.0;
    let at = frame([off, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = Circle::new(at, 2.0 - off, ParameterRange::FULL_TURN, tolerance()).unwrap();
    let (bound, gap) = on_wall(circle, 0.0, TAU);
    assert!((gap - 2.0 * off).abs() < 1e-9, "{gap}");
    assert!((bound - 2.0 * off).abs() < 1e-9, "{bound}");
}

// A tilted rim is narrower across the axis along one of its axes only, where it
// is also highest: the two add.
#[test]
fn a_tilted_rim_on_a_wall_is_narrower_across_the_axis() {
    let angle = 0.03f64;
    let (sin, cos) = angle.sin_cos();
    let tilted = frame([0.0; 3], [0.0, -sin, cos], [1.0, 0.0, 0.0]);
    let circle = Circle::new(tilted, 2.0, ParameterRange::FULL_TURN, tolerance()).unwrap();
    let (bound, gap) = on_wall(circle, 0.0, TAU);
    let want = 4.0 * (angle / 2.0).sin();
    assert!((gap - want).abs() < 1e-6, "{gap} not {want}");
    assert!((bound - want).abs() < 1e-9, "{bound} not {want}");
}

// The line's ends are each off in angle, towards one another, and the centre is
// to the side: between the ends the two add to more than at either.
#[test]
fn a_line_whose_angles_are_off_adds_to_the_gap() {
    let angle = T / 4.0;
    let at = frame([2.0 * angle, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = Circle::new(at, 2.0, ParameterRange::FULL_TURN, tolerance()).unwrap();
    let (bound, gap) = on_wall(circle, angle, TAU - angle);
    let ends = 2.0 * angle * 2.0f64.sqrt();
    assert!(gap > 1.05 * ends, "{gap} {ends}");
    assert!(
        gap <= bound && bound < 4.0 * angle * (1.0 + 1e-3),
        "{gap} {bound}"
    );
}

// The line ends short of a whole turn, so it falls behind the rim all the way
// round, and the centre is to the side that adds to that three quarters round,
// where the gap is more than at either end.
#[test]
fn a_line_that_falls_behind_its_rim_adds_to_the_gap() {
    let angle = T / 16.0;
    let at = frame([4.0 * angle, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let circle = Circle::new(at, 2.0, ParameterRange::FULL_TURN, tolerance()).unwrap();
    let (bound, gap) = on_wall(circle, 0.0, TAU - 2.0 * angle);
    assert!(gap > 6.9 * angle, "{gap}");
    assert!(
        gap <= bound && bound < 8.0 * angle * (1.0 + 1e-3),
        "{gap} {bound}"
    );
}

/// A rim of radius 2 about the wall's axis, tilted by `tilt` and turned in its
/// own plane: its height is `2 sin(tilt) sin(t + phase)`, and it is about
/// `t + phase` round.
fn turned_rim(tilt: f64, phase: f64, range: [f64; 2]) -> SharedCurve {
    let (sin, cos) = tilt.sin_cos();
    let (s, c) = phase.sin_cos();
    let tilted = frame([0.0; 3], [0.0, -sin, cos], [c, s * cos, s * sin]);
    let range = ParameterRange::new(range[0], range[1]).unwrap();
    Arc::new(Circle::new(tilted, 2.0, range, tolerance()).unwrap())
}

// The chord of an arc this long is farthest from the rim at one of the two
// places a turn where the rim is as steep as it: which one differs from arc to
// arc. The rim's parameter is not the angle from where it is level.
#[test]
fn a_turned_rim_on_a_wall_is_measured_at_both_steep_places() {
    let (tilt, along) = (1e-3f64, ParameterRange::new(-4.0, 4.0).unwrap());
    let height = 2.0 * tilt.sin();
    for phase in [1.0, -2.0] {
        for (from, length) in [-2.0, -1.0, 0.0, 1.0, 2.0, 3.0]
            .into_iter()
            .flat_map(|from: f64| [4.0, 5.0].map(|length: f64| (from, length)))
        {
            // The wall's angle is from where the arc starts.
            let (sin, cos) = from.sin_cos();
            let place = frame([0.0; 3], [0.0, 0.0, 1.0], [cos, sin, 0.0]);
            let turn = ParameterRange::FULL_TURN;
            let wall = Cylinder::new(place, 2.0, turn, along, tolerance()).unwrap();
            let places = [(0.0, from), (length, from + length)]
                .map(|(u, at)| Point2::new(u, height * at.sin()));
            for turns in [0.0, 4.0] {
                let start = from - phase + turns * TAU;
                let curve = turned_rim(tilt, phase, [start, start + length]);
                let (line, bound) = pcurve_on_wall(&wall, &curve, places, two_names()).unwrap();
                let gap = farthest(&wall, &curve, &line);
                assert!(
                    gap <= bound + 1e-12 && bound < gap + 1e-8,
                    "{phase} {from} {length}: {gap} {bound}"
                );
            }
        }
    }
}

// A whole turned rim is narrower across the axis, along a line that is neither
// of its own axes, where it is also highest: the two add.
#[test]
fn a_turned_rim_is_narrower_across_the_axis_between_its_axes() {
    let tilt = 0.03f64;
    let wall = wall_of_radius_2();
    let places = [Point2::new(0.0, 0.0), Point2::new(TAU, 0.0)];
    let want = 4.0 * (tilt / 2.0).sin();
    for phase in [1.0, -2.0] {
        let curve = turned_rim(tilt, phase, [-phase, TAU - phase]);
        let (line, bound) = pcurve_on_wall(&wall, &curve, places, two_names()).unwrap();
        assert!((bound - want).abs() < 1e-9, "{phase}: {bound} not {want}");
        assert!(farthest(&wall, &curve, &line) <= bound + 1e-12);
    }
}

// The cap ends at its own rim, a hair inside the circle that is followed. The
// other rim is tilted, so it is also narrower on the cap than that circle,
// where it is highest.
#[test]
fn a_tilted_rim_that_would_leave_a_tight_cap_is_bounded_in_its_plane_too() {
    let (narrow, angle) = (1e-6, 0.03f64);
    let cap = cap_along([narrow - 2.0, 2.0]);
    let own = Circle2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(2.0 - narrow, 0.0),
        Winding::CounterClockwise,
        ParameterRange::FULL_TURN,
    )
    .unwrap();
    for phase in [0.0, 1.0, -2.0] {
        let curve = turned_rim(angle, phase, [0.0, TAU]);
        let (made, found) = rim_on_cap(&cap, &curve, &own, two_names(), tolerance()).unwrap();
        let gap = farthest(&cap, &curve, &made);
        assert!(gap <= found, "{phase}: {gap} over {found}");
        assert!(found < 4.0 * angle.sin(), "{found}");
    }
}

/// A cap of the plane at height 0 whose `u` runs over `along`.
fn cap_along(along: [f64; 2]) -> Plane {
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let along = ParameterRange::new(along[0], along[1]).unwrap();
    let across = ParameterRange::new(-2.0, 2.0).unwrap();
    Plane::new(place, along, across, tolerance()).unwrap()
}

// The circle that is followed turns clockwise on the cap and starts a radian
// round, so that the place where it leaves is not at a turn of the other way.
#[test]
fn a_clockwise_rim_that_would_leave_a_tight_cap_is_drawn_as_the_cap_has_it() {
    let off = T / 2.0;
    let cap = cap_along([off - 2.0, off + 2.0]);
    let (sin, cos) = 1.0f64.sin_cos();
    let under = frame([0.0; 3], [0.0, 0.0, -1.0], [cos, sin, 0.0]);
    let own = Circle2::new(
        Point2::new(off, 0.0),
        Vector2::new(2.0, 0.0),
        Winding::CounterClockwise,
        ParameterRange::FULL_TURN,
    )
    .unwrap();
    // The angle on the cap is `1 - t`: half a turn round at `t = 1 + PI`.
    for turns in [0.0, 4.0, -5.0] {
        let far = turns * TAU;
        let range = ParameterRange::new(far + 3.5, far + 4.8).unwrap();
        let circle = Circle::new(under, 2.0, range, tolerance()).unwrap();
        let curve: SharedCurve = Arc::new(circle);
        let (made, found) = rim_on_cap(&cap, &curve, &own, two_names(), tolerance()).unwrap();
        assert!((found - off).abs() < 1e-9, "{found} not {off}");
        let at = made.evaluate(far + 1.0 + PI).unwrap();
        assert!((at.u - (off - 2.0)).abs() < 1e-9, "{at:?}");
        assert!(farthest(&cap, &curve, &made) <= found + 1e-9);
    }
}

// As above, where it is `v` that the circle leaves the domain in, between two
// ends that are inside it.
#[test]
fn a_rim_that_would_leave_a_cap_tight_in_v_is_drawn_as_the_cap_has_it() {
    let off = T / 2.0;
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let along = ParameterRange::new(-4.0, 4.0).unwrap();
    let across = ParameterRange::new(off - 2.0, off + 2.0).unwrap();
    let cap = Plane::new(place, along, across, tolerance()).unwrap();
    let (sin, cos) = 1.0f64.sin_cos();
    let under = frame([0.0; 3], [0.0, 0.0, -1.0], [cos, sin, 0.0]);
    let own = Circle2::new(
        Point2::new(0.0, off),
        Vector2::new(2.0, 0.0),
        Winding::CounterClockwise,
        ParameterRange::FULL_TURN,
    )
    .unwrap();
    // The angle on the cap is `1 - t`: at the bottom at `t = 1 + PI / 2`.
    for turns in [0.0, 4.0, -5.0] {
        let far = turns * TAU;
        let range = ParameterRange::new(far + 2.0, far + 3.2).unwrap();
        let circle = Circle::new(under, 2.0, range, tolerance()).unwrap();
        let curve: SharedCurve = Arc::new(circle);
        let (made, found) = rim_on_cap(&cap, &curve, &own, two_names(), tolerance()).unwrap();
        assert!((found - off).abs() < 1e-9, "{found} not {off}");
        let at = made.evaluate(far + 1.0 + PI / 2.0).unwrap();
        assert!((at.v - (off - 2.0)).abs() < 1e-9, "{at:?}");
        assert!(farthest(&cap, &curve, &made) <= found + 1e-9);
    }
}

// The cap's own rim is narrower than the other, which is also above the cap and
// tilted over it: the bound has all three, and the circle is of the cap's
// radius.
#[test]
fn a_narrower_tight_cap_under_a_raised_and_tilted_rim_keeps_its_radius() {
    let (narrow, above, angle) = (T / 2.0, T / 4.0, T / 16.0);
    let cap = cap_along([narrow - 2.0, 2.0]);
    let (sin, cos) = angle.sin_cos();
    let raised = frame([0.0, 0.0, above], [0.0, -sin, cos], [1.0, 0.0, 0.0]);
    let circle = Circle::new(raised, 2.0, ParameterRange::FULL_TURN, tolerance()).unwrap();
    let curve: SharedCurve = Arc::new(circle);
    let own = Circle2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(2.0 - narrow, 0.0),
        Winding::CounterClockwise,
        ParameterRange::FULL_TURN,
    )
    .unwrap();
    let (made, found) = rim_on_cap(&cap, &curve, &own, two_names(), tolerance()).unwrap();
    let want = narrow + above + 2.0 * sin;
    assert!((found - want).abs() < 1e-7, "{found} not {want}");
    assert!(farthest(&cap, &curve, &made) <= found);
    let at = made.evaluate(PI).unwrap();
    assert!((at.u - (narrow - 2.0)).abs() < 1e-7, "{at:?}");
}

// A cap that ends at its own rim, whose centre is half a tolerance along `x`
// from that of the circle that is followed. The circle leaves the domain at
// its far side only, where an arc round half a turn has no end.
#[test]
fn a_rim_that_would_leave_a_tight_cap_is_drawn_as_the_cap_has_it() {
    let off = T / 2.0;
    let place = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let along = ParameterRange::new(off - 2.0, off + 2.0).unwrap();
    let across = ParameterRange::new(-2.0, 2.0).unwrap();
    let cap = Plane::new(place, along, across, tolerance()).unwrap();
    let range = ParameterRange::new(PI / 2.0, 3.0 * PI / 2.0).unwrap();
    let circle = Circle::new(place, 2.0, range, tolerance()).unwrap();
    let curve: SharedCurve = Arc::new(circle);
    let start = Vector2::new(2.0, 0.0);
    let way = Winding::CounterClockwise;
    let centre = Point2::new(off, 0.0);
    let own = Circle2::new(centre, start, way, ParameterRange::FULL_TURN).unwrap();
    let (made, found) = rim_on_cap(&cap, &curve, &own, two_names(), tolerance()).unwrap();
    assert!((found - off).abs() < 1e-12, "{found} not {off}");
    assert_eq!(made.domain(), range);
    let at = made.evaluate(PI).unwrap();
    assert!(
        (at.u - (off - 2.0)).abs() < 1e-12 && at.v.abs() < 1e-12,
        "{at:?}"
    );
    // Where the circle that is followed stays inside, it is drawn.
    let wide = ParameterRange::new(-2.0, off + 2.0).unwrap();
    let cap = Plane::new(place, wide, across, tolerance()).unwrap();
    let (made, found) = rim_on_cap(&cap, &curve, &own, two_names(), tolerance()).unwrap();
    assert!(found < 1e-12, "{found}");
    assert!((made.evaluate(PI).unwrap().u + 2.0).abs() < 1e-12);
}

// The cap's own circle, of radius 2, is the one that is followed, and reaches
// `u = -2`. Where the cap ends before that there is no circle left to draw.
#[test]
fn a_rim_whose_own_circle_leaves_its_cap_is_refused() {
    let own = Circle2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(2.0, 0.0),
        Winding::CounterClockwise,
        ParameterRange::FULL_TURN,
    )
    .unwrap();
    let curve = turned_rim(0.0, 0.0, [0.0, 4.0]);
    let hair = 1e-12;
    for low in [-2.0 - hair, -2.0 + hair] {
        let cap = cap_along([low, 2.0 + hair]);
        let found = rim_on_cap(&cap, &curve, &own, two_names(), tolerance());
        if low < -2.0 {
            assert!(found.is_ok(), "{:?}", found.err());
        } else {
            let Err(SplitFaceError::OffPatch { faces, at }) = found else {
                panic!("{:?}", found.map(|found| found.1));
            };
            assert_eq!(faces, two_names());
            assert!((at - Point3::new(2.0, 0.0, 0.0)).length() < 1e-9, "{at:?}");
        }
    }
}

#[test]
fn the_turns_within_a_domain_leave_out_its_ends() {
    for (from, to, want) in [
        (0.0, TAU, vec![PI]),
        (0.0f64.next_down(), PI.next_up(), vec![0.0, PI]),
        (0.0f64.next_up(), PI.next_down(), vec![]),
    ] {
        let domain = ParameterRange::new(from, to).unwrap();
        let found: Vec<f64> = turns_within(0.0, PI, domain).collect();
        assert_eq!(found, want, "{from} {to}");
    }
}

/// A drum of radius 2 from `foot` up to `top`, its seam at `seam` radians, its
/// axis moved `off` along x.
fn upright(foot: f64, top: f64, seam: f64, off: f64) -> Body {
    let (sin, cos) = seam.sin_cos();
    let place = frame([off, 0.0, foot], [0.0, 0.0, 1.0], [cos, sin, 0.0]);
    cylinder(2.0, top - foot, &place, tolerance()).unwrap().body
}

/// The arcs of the contacts of two walls on one another, which no boolean takes
/// yet, made at the linear tolerance `linear`.
fn on_one_wall(a: &Body, b: &Body, linear: f64) -> Result<Vec<ArcEdge>, SplitFaceError> {
    let (new, contacts) = labelled_contacts(a, b, tolerance(), |_, _| Ok(())).unwrap();
    let cuts = [
        split_edges(a, Operand::First, &new, tolerance()).unwrap(),
        split_edges(b, Operand::Second, &new, tolerance()).unwrap(),
    ];
    let at = Tolerance::new(linear, tolerance().angular()).unwrap();
    contact_edges([a, b], [&cuts[0], &cuts[1]], &contacts, at)
}

// The second's seam is 1 rad on, so that the first's rim from its own seam to
// that one is at -1 to 0 as the closed form has it.
#[test]
fn a_rim_inside_a_wall_is_drawn_on_the_turn_of_its_face() {
    for seam in [1.0, -1.0, PI] {
        let (a, b) = together([upright(0.0, 3.0, 0.0, 0.0), upright(1.0, 5.0, seam, 0.0)]);
        for (a, b) in [(&a, &b), (&b, &a)] {
            let mut rims = 0;
            for edge in on_one_wall(a, b, T).unwrap() {
                let Some(Held::One(side, _)) = edge.held else {
                    continue;
                };
                let domain = edge.curve.domain();
                if !edge.curve.as_any().is::<Circle>() {
                    continue;
                }
                rims += 1;
                let face = [a, b][1 - side].faces().get(edge.faces[0]).unwrap();
                let [from, to] =
                    [domain.start(), domain.end()].map(|t| edge.pcurves[0].evaluate(t).unwrap().u);
                assert!(from.min(to) >= 0.0 && from.max(to) <= TAU, "{from} {to}");
                assert!(((to - from).abs() - domain.length()).abs() < 1e-9);
                let off = farthest(face.surface().as_ref(), &edge.curve, &edge.pcurves[0]);
                assert!(off < 1e-9, "{off}");
                assert_eq!(edge.tolerance, None);
            }
            assert_eq!(rims, 4, "{seam}");
        }
    }
}

// The walls are half a tolerance apart, and not one at a quarter of it.
#[test]
fn a_rim_is_drawn_inside_a_wall_only_where_the_walls_are_one() {
    let (a, b) = together([upright(0.0, 3.0, 0.0, 0.0), upright(1.0, 5.0, 1.0, 0.5 * T)]);
    assert!(on_one_wall(&a, &b, T).is_ok());
    let found = on_one_wall(&a, &b, 0.25 * T).map(|edges| edges.len());
    assert!(
        matches!(
            found,
            Err(SplitFaceError::Fault(BooleanFault::EdgeOnFace { .. }))
        ),
        "{found:?}"
    );
}

#[test]
fn a_rim_past_the_end_of_a_wall_is_drawn_in() {
    let wall = wall_of_radius_2();
    for (past, stored_too) in [(63.0 / 64.0 * T, false), (2.0 * T, true)] {
        let place = frame([0.0, 0.0, 4.0 + past], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let range = ParameterRange::new(1.0, 2.0).unwrap();
        let rim: SharedCurve = Arc::new(Circle::new(place, 2.0, range, tolerance()).unwrap());
        let (line, off) = rim_in_wall(&wall, &rim, two_names(), tolerance()).unwrap();
        assert!((off - past).abs() < 1e-9, "{off} not {past}");
        for t in [1.0, 2.0] {
            let at = line.evaluate(t).unwrap();
            assert!(at.v <= 4.0 && at.v > 4.0 - 1e-9, "{}", at.v);
        }
        let kept = stored(off, two_names(), tolerance()).unwrap();
        assert_eq!(kept.is_some(), stored_too);
    }
}

// The closed form has the height of the centre all along, and the rim runs from
// it to `amplitude` above it or below.
#[test]
fn a_tilted_rim_in_a_wall_stores_what_its_chord_misses() {
    let wall = wall_of_radius_2();
    let amplitude = 20.0 * T;
    let sin = amplitude / 2.0;
    let tilted = frame(
        [0.0; 3],
        [0.0, -sin, (1.0 - sin * sin).sqrt()],
        [1.0, 0.0, 0.0],
    );
    for quarter in 0..4 {
        let from = f64::from(quarter) * PI / 2.0;
        let range = ParameterRange::new(from, from + PI / 2.0).unwrap();
        let rim: SharedCurve = Arc::new(Circle::new(tilted, 2.0, range, tolerance()).unwrap());
        let (line, off) = rim_in_wall(&wall, &rim, two_names(), tolerance()).unwrap();
        assert!(farthest(&wall, &rim, &line) <= off);
        assert!(off >= 0.21 * amplitude && off < 0.22 * amplitude, "{off}");
        let kept = stored(off, two_names(), tolerance()).unwrap().unwrap();
        assert!(kept >= off);
    }
}

#[test]
fn a_rim_off_its_wall_by_more_than_an_edge_may_store_is_refused() {
    let wall = wall_of_radius_2();
    let place = frame([0.0, 0.0, 4.0 + 11.0 * T], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let range = ParameterRange::new(1.0, 2.0).unwrap();
    let rim: SharedCurve = Arc::new(Circle::new(place, 2.0, range, tolerance()).unwrap());
    let (_, off) = rim_in_wall(&wall, &rim, two_names(), tolerance()).unwrap();
    let found = stored(off, two_names(), tolerance());
    assert!(
        matches!(
            found,
            Err(SplitFaceError::Fault(
                BooleanFault::ToleranceExceeded { .. }
            ))
        ),
        "{found:?}"
    );
}
