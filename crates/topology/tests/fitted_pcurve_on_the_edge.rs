//! `Body::validate_geometry` on a body whose edges run along the edge of their
//! surface's domain, with p-curves that `fit_pcurve` made. The check evaluates the
//! surface at each p-curve, and a point one ulp outside the domain is a fault there.
//!
//! The surface is part of a cone as a revolved spline, as P4-26a makes it. Its rims
//! are arcs of circles, whose parameter is the angle. The spline's is not, so their
//! p-curves are fitted, through the inverse of the angle map. The body is the
//! pillow of `geometric_rounding.rs`: two faces on the one surface, back to back,
//! with the same four edges.

use fit::{FitTolerance, PcurveLimits, fit_pcurve};
use geometry::{Circle, Curve, Frame, Line, ParameterRange, Point2, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{AngleMap, KnotVector, NurbsCurve, NurbsCurve2, NurbsSurface};
use std::sync::Arc;
use topology::{Body, Corner, EdgeGeometry, IdSource};

/// The angle that the cone is swept through, from 0.
const END: f64 = 2.0;

/// The radius and the height of the cone's rims.
const LOWER: (f64, f64) = (12.0, 0.0);
const UPPER: (f64, f64) = (8.0, 4.0);

fn tol() -> Tolerance {
    Tolerance::default()
}

/// The arc of a rim from the angle 0 to `END`, or from there back to 0.
fn rim((radius, height): (f64, f64), back: bool) -> Circle {
    let origin = Point3::new(0.0, 0.0, height);
    let (up, x) = match back {
        false => (1.0, Vector3::new(1.0, 0.0, 0.0)),
        true => (-1.0, Vector3::new(END.cos(), END.sin(), 0.0)),
    };
    let frame = Frame::new(origin, Vector3::new(0.0, 0.0, up), x, tol()).unwrap();
    let domain = ParameterRange::new(0.0, END).unwrap();
    Circle::new(frame, radius, domain, tol()).unwrap()
}

/// The cone over `[v0, v1]`: the two rims as splines, and straight between them.
fn cone(v0: f64, v1: f64) -> NurbsSurface {
    let [lower, upper] = [LOWER, UPPER].map(|r| NurbsCurve::from_circle(&rim(r, false)).unwrap());
    let rows = lower.control_points().iter().zip(upper.control_points());
    let net = rows.flat_map(|(&a, &b)| [a, b]).collect();
    let weights = lower.weights().iter().flat_map(|&w| [w, w]).collect();
    let v_knots = KnotVector::new(1, vec![v0, v0, v1, v1]).unwrap();
    NurbsSurface::new(lower.knots().clone(), v_knots, net, weights).unwrap()
}

/// An edge along the rim at `v`, on the edge of the domain of `surface`.
fn rim_edge(surface: &NurbsSurface, size: (f64, f64), v: f64, back: bool) -> EdgeGeometry {
    let circle = rim(size, back);
    let angles = AngleMap::from_circle(&rim(size, false));
    let map = |t: f64| {
        let angle = if back { END - t } else { t };
        Point2::new(angles.parameter_at(angle).unwrap(), v)
    };
    let limits = PcurveLimits::new(FitTolerance::new(1e-6).unwrap());
    let fit = fit_pcurve(&circle, surface, Some(&map), limits).unwrap();
    let pcurve = Arc::new(fit.curve);
    EdgeGeometry {
        curve: Arc::new(circle),
        along: pcurve.clone(),
        against: pcurve,
    }
}

/// An edge along the straight side at `u`, from one point to another.
fn side_edge(u: f64, (from, v_from): (Point3, f64), (to, v_to): (Point3, f64)) -> EdgeGeometry {
    let line = Line::between(from, to, tol()).unwrap();
    let (a, b) = (line.domain().start(), line.domain().end());
    let pcurve = NurbsCurve2::new(
        KnotVector::new(1, vec![a, a, b, b]).unwrap(),
        vec![Point2::new(u, v_from), Point2::new(u, v_to)],
        vec![1.0; 2],
    );
    let pcurve = Arc::new(pcurve.unwrap());
    EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    }
}

/// Two faces on the cone over `[v0, v1]`, bounded by its two rims and two sides.
fn pillow(v0: f64, v1: f64) -> Body {
    let surface = cone(v0, v1);
    let corner = |(radius, height): (f64, f64), angle: f64| {
        Point3::new(radius * angle.cos(), radius * angle.sin(), height)
    };
    let corners = [
        corner(LOWER, 0.0),
        corner(LOWER, END),
        corner(UPPER, END),
        corner(UPPER, 0.0),
    ];
    let sides = [
        rim_edge(&surface, LOWER, v0, false),
        side_edge(END, (corners[1], v0), (corners[2], v1)),
        rim_edge(&surface, UPPER, v1, true),
    ];
    let closing = side_edge(0.0, (corners[3], v1), (corners[0], v0));

    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(corners[0], Arc::new(surface))
        .unwrap();
    let twin = |body: &Body, h| body.halfedges().get(h).unwrap().twin();
    let (mut last, mut first) = (Corner::LoneVertex(lone), None);
    for (geometry, &to) in sides.into_iter().zip(&corners[1..]) {
        let made = body.make_edge_vertex(last, to, geometry).unwrap();
        last = Corner::Before(twin(&body, made));
        first.get_or_insert(made);
    }
    let made = body
        .make_edge_face(last, Corner::Before(first.unwrap()), closing, None)
        .unwrap();
    let other = body.halfedges().get(twin(&body, made)).unwrap();
    let other = body
        .loops()
        .get(other.parent_loop().unwrap())
        .unwrap()
        .face();
    body.set_face_sense(other, false).unwrap();
    body
}

/// Both rims are edges of the domain. Its ends are positive, negative and 0, and the
/// `v` of the first is one that rounding put a fitted p-curve outside of.
#[test]
fn a_body_with_edges_along_the_edge_of_the_domain_passes_the_check() {
    for (v0, v1) in [(0.0, 3.7), (0.3, 7.3), (-3.7, 0.0), (-7.3, -0.3)] {
        let checked = pillow(v0, v1).validate_geometry(tol());
        assert_eq!(checked, Ok(()), "over [{v0}, {v1}]");
    }
}
