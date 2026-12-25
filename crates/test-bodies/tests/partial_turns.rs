//! The oracle on quarter and half turns, analytic and spline, with the
//! reference point on the axis, and on a ball whose only vertices are its poles.

use geometry::{
    Circle, Curve, Curve2, Cylinder, Frame, Line, Line2, ParameterRange, Point2, Point3, Sphere,
    Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;
use test_bodies::measure::{area, face_integral, volume};
use test_bodies::world;
use topology::{Body, Corner, EdgeGeometry, FaceGeometry, IdSource};

type Edge2 = Arc<dyn Curve2 + Send + Sync>;

fn line(from: Point2, way: Vector2, range: ParameterRange) -> Edge2 {
    Arc::new(Line2::new(from, way, range).unwrap())
}

fn edge(curve: Arc<dyn Curve + Send + Sync>, pcurve: Edge2) -> EdgeGeometry {
    EdgeGeometry {
        curve,
        along: pcurve.clone(),
        against: pcurve,
    }
}

/// The rectangle of a surface's domain, as the two faces of a sheet.
fn sheet(surface: &Arc<dyn Surface + Send + Sync>) -> Body {
    let (us, vs) = (surface.u_domain(), surface.v_domain());
    let corners = [
        (us.start(), vs.start()),
        (us.end(), vs.start()),
        (us.end(), vs.end()),
        (us.start(), vs.end()),
    ];
    let at = |(u, v): (f64, f64)| surface.evaluate(u, v).unwrap();
    let side = |i: usize| {
        let (from, to) = (corners[i], corners[(i + 1) % 4]);
        let chord = Line::between(at(from), at(to), Tolerance::default()).unwrap();
        let range = chord.domain();
        let way = Vector2::new(
            (to.0 - from.0) / range.length(),
            (to.1 - from.1) / range.length(),
        );
        // The oracle reads the p-curves and the surface, not the edge's curve.
        edge(
            Arc::new(chord),
            line(Point2::new(from.0, from.1), way, range),
        )
    };
    let face = || FaceGeometry {
        surface: surface.clone(),
        pcurves: Vec::new(),
    };
    let mut body = Body::new(IdSource::new());
    let start = body
        .make_vertex_face_shell(at(corners[0]), face().surface)
        .unwrap();
    let mut corner = Corner::LoneVertex(start);
    let mut first = None;
    for i in 0..3 {
        let made = body
            .make_edge_vertex(corner, at(corners[i + 1]), side(i))
            .unwrap();
        first.get_or_insert(made);
        corner = Corner::Before(body.halfedges().get(made).unwrap().twin());
    }
    let back = Corner::Before(first.unwrap());
    body.make_edge_face(corner, back, side(3), None).unwrap();
    body
}

/// A cylinder of radius 2 and height 3 about z, from angle 0 to `turn`, as an
/// analytic surface or a spline one.
fn barrel(turn: f64, spline: bool, place: &Frame, s: f64) -> Arc<dyn Surface + Send + Sync> {
    let tolerance = Tolerance::default();
    let round = ParameterRange::new(0.0, turn).unwrap();
    let height = ParameterRange::new(0.0, 3.0 * s).unwrap();
    if !spline {
        let surface = Cylinder::new(*place, 2.0 * s, round, height, tolerance).unwrap();
        return Arc::new(surface);
    }
    let circle = Circle::new(*place, 2.0 * s, round, tolerance).unwrap();
    let low = NurbsCurve::from_circle(&circle).unwrap();
    let lift = place.z_axis() * (3.0 * s);
    let points = low.control_points().iter().flat_map(|&p| [p, p + lift]);
    let weights = low.weights().iter().flat_map(|&w| [w, w]);
    let up = KnotVector::new(1, vec![0.0, 0.0, 3.0 * s, 3.0 * s]).unwrap();
    let surface = NurbsSurface::new(low.knots().clone(), up, points.collect(), weights.collect());
    Arc::new(surface.unwrap())
}

fn placements() -> [Frame; 3] {
    let at = |[x, y, z]: [f64; 3]| {
        Frame::new(
            Point3::new(x, y, z),
            Vector3::new(1.0, -2.0, 0.5),
            Vector3::new(0.3, 0.7, 2.0),
            Tolerance::default(),
        )
        .unwrap()
    };
    [world(), at([-4.0, 0.1, 7.0]), at([1e6, -7e5, 4e5])]
}

const SCALES: [f64; 4] = [1e-2, 1.0, 1e2, 1e4];

fn allowed(place: &Frame, scale: f64) -> f64 {
    let o = place.origin();
    let far = o.x.abs().max(o.y.abs()).max(o.z.abs());
    1e-9 + 16.0 * f64::EPSILON * far / scale
}

/// From a point of the axis the flux of `p - c` out of a cylinder's side is
/// its radius times its area, and `z²` over it is the area times `h² / 3`.
#[test]
fn a_part_of_a_turn_seen_from_the_axis_is_the_closed_form() {
    for turn in [FRAC_PI_2, PI] {
        for spline in [false, true] {
            for (i, place) in placements().iter().enumerate() {
                for s in SCALES {
                    let body = sheet(&barrel(turn, spline, place, s));
                    let side = body.faces().iter().next().unwrap().0;
                    let over = |f: &dyn Fn(Point3, Vector3) -> f64| {
                        face_integral(&body, side, f).unwrap().abs()
                    };
                    let (r, h) = (2.0 * s, 3.0 * s);
                    let c = place.origin();
                    let area = turn * r * h;
                    let height = |p: Point3| (p - c).dot(place.z_axis());
                    for (what, found, wanted) in [
                        ("area", over(&|_, n| n.length()), area),
                        ("flux", over(&|p, n| (p - c).dot(n)), r * area),
                        (
                            "moment",
                            over(&|p, n| height(p) * height(p) * n.length()),
                            area * h * h / 3.0,
                        ),
                    ] {
                        assert!(
                            (found - wanted).abs() <= allowed(place, s) * wanted,
                            "{what} {turn} {spline} {i} at {s}: {found}, not {wanted}"
                        );
                    }
                }
            }
        }
    }
}

/// A ball with one edge, a meridian from pole to pole.
fn ball(r: f64, place: &Frame) -> Body {
    let tolerance = Tolerance::default();
    let latitude = ParameterRange::new(-FRAC_PI_2, FRAC_PI_2).unwrap();
    let turn = ParameterRange::FULL_TURN;
    let sphere = Sphere::new(*place, r, turn, latitude, tolerance).unwrap();
    let (c, x, z) = (place.origin(), place.x_axis(), place.z_axis());
    let frame = Frame::new(c, x.cross(z), x, tolerance).unwrap();
    let meridian = Circle::new(frame, r, latitude, tolerance).unwrap();
    let up = Vector2::new(0.0, 1.0);
    let seam = EdgeGeometry {
        curve: Arc::new(meridian),
        along: line(Point2::new(TAU, 0.0), up, latitude),
        against: line(Point2::new(0.0, 0.0), up, latitude),
    };
    let mut body = Body::new(IdSource::new());
    let south = body
        .make_vertex_face_shell(c - z * r, Arc::new(sphere))
        .unwrap();
    body.make_edge_vertex(Corner::LoneVertex(south), c + z * r, seam)
        .unwrap();
    body
}

#[test]
fn a_ball_measured_from_its_pole_is_the_closed_form() {
    for place in &placements() {
        for s in SCALES {
            let r = 2.0 * s;
            let body = ball(r, place);
            for (what, found, wanted) in [
                ("volume", volume(&body), 4.0 / 3.0 * PI * r * r * r),
                ("area", area(&body), 4.0 * PI * r * r),
            ] {
                assert!(
                    found.is_ok_and(|x| (x - wanted).abs() <= allowed(place, s) * wanted),
                    "{what} at {s}: {found:?}, not {wanted}"
                );
            }
        }
    }
}
