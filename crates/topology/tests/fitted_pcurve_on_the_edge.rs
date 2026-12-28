//! `Body::validate_geometry` on a body whose edges run along the edge of their
//! surface's domain, with p-curves that `fit_pcurve` made. The check evaluates the
//! surface at each p-curve, and a point one ulp outside the domain is a fault there.
//!
//! The surfaces are:
//!
//! - part of a cone as a revolved spline, as P4-26a makes it. Its rims are arcs of
//!   circles, whose parameter is the angle. The spline's is not, so their p-curves are
//!   fitted, through the inverse of the angle map;
//! - a plane that is just the rectangle, so that all four edges are straight and on
//!   the edge of its domain;
//! - a cylinder that is just as high as an oblique cut of it is low, so that the
//!   path of the cut touches the edge of the domain between its ends;
//! - tilted planes and cylinders up to 10 m from the origin that are just the face. The
//!   fit works out `(u, v)` itself there, from points that round by far more than the size
//!   of the face would.
//!
//! The body is the pillow of `geometric_rounding.rs`: two faces on the one surface,
//! back to back, with the same four edges.

use fit::{FitTolerance, PcurveLimits, fit_pcurve};
use geometry::{
    Circle, Curve, Cylinder, Ellipse, Frame, Line, ParameterRange, Plane, Point2, Point3, Surface,
    Vector3,
};
use numeric::Tolerance;
use nurbs::{AngleMap, KnotVector, NurbsCurve, NurbsCurve2, NurbsSurface};
use rcad_topology::{Body, BodyKind, Corner, EdgeGeometry, IdSource};
use std::f64::consts::PI;
use std::sync::Arc;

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

fn edge(curve: impl Curve + Send + Sync + 'static, pcurve: NurbsCurve2) -> EdgeGeometry {
    let pcurve = Arc::new(pcurve);
    EdgeGeometry {
        curve: Arc::new(curve),
        along: pcurve.clone(),
        against: pcurve,
    }
}

/// An edge along `curve`, with a p-curve of `degree` that is fitted to `map`.
fn fitted_edge(
    curve: impl Curve + Send + Sync + 'static,
    surface: &dyn Surface,
    degree: usize,
    map: impl Fn(f64) -> Point2,
) -> EdgeGeometry {
    let limits = PcurveLimits::new(FitTolerance::new(1e-6).unwrap()).with_degree(degree);
    let fit = fit_pcurve(&curve, surface, Some(&map), limits).unwrap();
    edge(curve, fit.curve)
}

/// The same without a map, on a plane or a cylinder.
fn own_edge(
    curve: impl Curve + Send + Sync + 'static,
    surface: &dyn Surface,
    degree: usize,
) -> EdgeGeometry {
    let limits = PcurveLimits::new(FitTolerance::new(1e-6).unwrap()).with_degree(degree);
    let fit = fit_pcurve(&curve, surface, None, limits);
    let fit = fit.unwrap_or_else(|error| panic!("degree {degree}: {error}"));
    edge(curve, fit.curve)
}

/// An edge along the rim at `v`, on the edge of the domain of `surface`.
fn rim_edge(surface: &NurbsSurface, size: (f64, f64), v: f64, back: bool) -> EdgeGeometry {
    let angles = AngleMap::from_circle(&rim(size, false));
    fitted_edge(rim(size, back), surface, 3, |t| {
        let angle = if back { END - t } else { t };
        Point2::new(angles.parameter_at(angle).unwrap(), v)
    })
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
    edge(line, pcurve.unwrap())
}

/// The straight path from `a` to `b` over `[0, end]`, exact at both.
fn straight(a: Point2, b: Point2, end: f64) -> impl Fn(f64) -> Point2 {
    move |t| {
        let share = t / end;
        let blend = |a: f64, b: f64| a * (1.0 - share) + b * share;
        Point2::new(blend(a.u, b.u), blend(a.v, b.v))
    }
}

/// A straight edge from the point of `surface` at `a` to that at `b`, with a p-curve
/// of `degree` that is fitted.
fn straight_edge(surface: &dyn Surface, degree: usize, a: Point2, b: Point2) -> EdgeGeometry {
    wavy_edge(surface, degree, a, b, |_| 0.0)
}

/// The same for a map that is `off` the path between its two ends, across it. The path
/// runs along `u` or along `v`.
fn wavy_edge(
    surface: &dyn Surface,
    degree: usize,
    a: Point2,
    b: Point2,
    off: impl Fn(f64) -> f64,
) -> EdgeGeometry {
    let [from, to] = [a, b].map(|p| surface.evaluate(p.u, p.v).unwrap());
    let line = Line::between(from, to, tol()).unwrap();
    let end = line.domain().end();
    let path = straight(a, b, end);
    fitted_edge(line, surface, degree, |t| {
        let p = path(t);
        if t == 0.0 || t == end {
            p
        } else if a.u == b.u {
            Point2::new(p.u + off(t), p.v)
        } else {
            Point2::new(p.u, p.v + off(t))
        }
    })
}

/// Two faces on `surface`, bounded by `sides`, of which each goes from one of
/// `corners` to the next.
fn pillow(
    surface: impl Surface + Send + Sync + 'static,
    corners: [Point3; 4],
    sides: [EdgeGeometry; 4],
) -> Body {
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(corners[0], Arc::new(surface))
        .unwrap();
    // It encloses nothing, which a solid may not (S9).
    body.set_kind(BodyKind::Sheet);
    let twin = |body: &Body, h| body.halfedges().get(h).unwrap().twin();
    let (mut last, mut first) = (Corner::LoneVertex(lone), None);
    let [a, b, c, closing] = sides;
    for (geometry, &to) in [a, b, c].into_iter().zip(&corners[1..]) {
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

/// The cone over `[v0, v1]`, bounded by its two rims and two sides.
fn cone_body(v0: f64, v1: f64) -> Body {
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
        side_edge(0.0, (corners[3], v1), (corners[0], v0)),
    ];
    pillow(surface, corners, sides)
}

/// The rectangle `[u0, u1] x [v0, v1]` of the plane `z = 0`, which ends there.
fn rectangle_body(u: (f64, f64), v: (f64, f64), degree: usize) -> Body {
    wavy_rectangle_body(u, v, degree, |_| 0.0)
}

/// The same with maps that are `off` the four sides between the corners.
fn wavy_rectangle_body(
    (u0, u1): (f64, f64),
    (v0, v1): (f64, f64),
    degree: usize,
    off: impl Fn(f64) -> f64,
) -> Body {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (up, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let frame = Frame::new(origin, up, x, tol()).unwrap();
    let range = |a, b| ParameterRange::new(a, b).unwrap();
    let plane = Plane::new(frame, range(u0, u1), range(v0, v1), tol()).unwrap();
    let corners = [(u0, v0), (u1, v0), (u1, v1), (u0, v1)].map(|(u, v)| Point2::new(u, v));
    let side = |i: usize| wavy_edge(&plane, degree, corners[i], corners[(i + 1) % 4], &off);
    let sides = [0, 1, 2, 3].map(side);
    let corners = corners.map(|p| plane.evaluate(p.u, p.v).unwrap());
    pillow(plane, corners, sides)
}

/// The cylinder of radius 10 over 2 rad on either side of the angle pi, from an
/// oblique cut at a tilt of `degrees` up to the height 20. The cut is
/// `10 tan(tilt) cos(t)` high at the angle `t`, so it is lowest at pi, and the domain
/// starts at that height. The other three edges are all along the edge of the domain.
fn cut_cylinder_body(degrees: f64, degree: usize) -> Body {
    let origin = Point3::new(0.0, 0.0, 0.0);
    let (up, x) = (Vector3::new(0.0, 0.0, 1.0), Vector3::new(1.0, 0.0, 0.0));
    let range = |a, b| ParameterRange::new(a, b).unwrap();
    let frame = |origin, z, x| Frame::new(origin, z, x, tol()).unwrap();
    let (r, top) = (10.0, 20.0);
    let (sin, cos) = f64::to_radians(degrees).sin_cos();
    let height = |t: f64| r * sin / cos * t.cos();
    let (a, b) = (PI - 2.0, PI + 2.0);
    let heights = range(height(PI), top);
    let cylinder = Cylinder::new(frame(origin, up, x), r, range(a, b), heights, tol()).unwrap();

    let tilted = frame(
        origin,
        Vector3::new(-sin, 0.0, cos),
        Vector3::new(cos, 0.0, sin),
    );
    let cut = Ellipse::new(tilted, r / cos, r, range(a, b), tol()).unwrap();
    // From the angle `b` back to `a`.
    let above = Point3::new(0.0, 0.0, top);
    let backwards = frame(above, up * -1.0, Vector3::new(b.cos(), b.sin(), 0.0));
    let rim = Circle::new(backwards, r, range(0.0, 4.0), tol()).unwrap();

    let corners = [(a, height(a)), (b, height(b)), (b, top), (a, top)];
    let corners = corners.map(|(u, v)| Point2::new(u, v));
    let back = straight(corners[2], corners[3], 4.0);
    let sides = [
        fitted_edge(cut, &cylinder, degree, |t| Point2::new(t, height(t))),
        straight_edge(&cylinder, 1, corners[1], corners[2]),
        fitted_edge(rim, &cylinder, 1, back),
        straight_edge(&cylinder, 1, corners[3], corners[0]),
    ];
    let corners = corners.map(|p| cylinder.evaluate(p.u, p.v).unwrap());
    pillow(cylinder, corners, sides)
}

/// Calls `check` with `count` random frames up to 10 m from the origin along each axis, and
/// two ranges of 1 to 6 up to 20 from 0.
fn far_from_the_origin(count: usize, mut check: impl FnMut(Frame, [ParameterRange; 2])) {
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut between = |low: f64, high: f64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        low + (high - low) * ((state >> 11) as f64 / (1_u64 << 53) as f64)
    };
    for _ in 0..count {
        let [origin, z, x] = [1e4, 1.0, 1.0].map(|size| [(); 3].map(|()| between(-size, size)));
        let vector = |[x, y, z]: [f64; 3]| Vector3::new(x, y, z);
        let origin = Point3::new(origin[0], origin[1], origin[2]);
        let frame = Frame::new(origin, vector(z), vector(x), tol()).unwrap();
        let ranges = [(); 2].map(|()| {
            let start = between(-20.0, 20.0);
            ParameterRange::new(start, start + between(1.0, 6.0)).unwrap()
        });
        check(frame, ranges);
    }
}

/// The corners of the domain of `surface` in order, in space.
fn domain_corners(surface: &dyn Surface) -> [Point3; 4] {
    let (u, v) = (surface.u_domain(), surface.v_domain());
    let corners = [
        (u.start(), v.start()),
        (u.end(), v.start()),
        (u.end(), v.end()),
        (u.start(), v.end()),
    ];
    corners.map(|(u, v)| surface.evaluate(u, v).unwrap())
}

/// Both rims are edges of the domain. Its ends are positive, negative and 0, and the
/// `v` of the first is one that rounding put a fitted p-curve outside of.
#[test]
fn a_body_with_edges_along_the_edge_of_the_domain_passes_the_check() {
    for (v0, v1) in [(0.0, 3.7), (0.3, 7.3), (-3.7, 0.0), (-7.3, -0.3)] {
        let checked = cone_body(v0, v1).validate_geometry(tol());
        assert_eq!(checked, Ok(()), "over [{v0}, {v1}]");
    }
}

/// A straight p-curve of degree 1 has no control point between its ends unless it is
/// given one, and blending two equal end values can round past them. The first is a
/// rectangle where that is met 11.1125 along the side of 25.4.
#[test]
fn a_rectangle_with_all_its_edges_on_the_edge_of_the_domain_passes_the_check() {
    for (u, v) in [
        ((0.3, 7.3), (0.0, 25.4)),
        ((-7.3, -0.3), (0.1, 12.7)),
        ((1000.1, 1003.3), (-3.7, 0.0)),
        ((-19.9, 11.7), (-0.7, 0.6)),
    ] {
        for degree in 1..=3 {
            let checked = rectangle_body(u, v, degree).validate_geometry(tol());
            assert_eq!(checked, Ok(()), "{u:?} by {v:?}, degree {degree}");
        }
    }
}

/// The maps are past the edge by up to 1.2e-13 between the corners. That is some 1.7 times
/// what counts as rounding here, so a p-curve is not moved where they are farthest out. It
/// is an ulp or more outside there in a third of these, if the fit leaves it at that.
#[test]
fn a_rectangle_whose_maps_are_off_by_more_than_rounding_passes_the_check() {
    for i in 0..60_u8 {
        let i = f64::from(i);
        let u = (0.0, 5.0 + 0.01 * i);
        for degree in [3, 5] {
            let off = |t: f64| 1.2e-13 * (3.0 * t + i).sin();
            let body = wavy_rectangle_body(u, (0.0, 7.0), degree, off);
            let checked = body.validate_geometry(tol());
            assert_eq!(checked, Ok(()), "case {i}, degree {degree}");
        }
    }
}

/// The error of the fit alone would put the p-curve outside at the lowest point.
#[test]
fn a_cut_that_touches_the_edge_of_the_domain_passes_the_check() {
    for degrees in [20.0, 30.0, 45.0, 60.0] {
        for degree in [3, 5, 7] {
            let checked = cut_cylinder_body(degrees, degree).validate_geometry(tol());
            assert_eq!(checked, Ok(()), "{degrees} degrees, degree {degree}");
        }
    }
}

#[test]
fn a_tilted_rectangle_far_from_the_origin_passes_the_check_without_a_map() {
    far_from_the_origin(60, |frame, [u, v]| {
        let plane = Plane::new(frame, u, v, tol()).unwrap();
        let corners = domain_corners(&plane);
        for degree in [1, 3, 5] {
            let side = |i: usize| {
                let line = Line::between(corners[i], corners[(i + 1) % 4], tol()).unwrap();
                own_edge(line, &plane, degree)
            };
            let body = pillow(plane, corners, [0, 1, 2, 3].map(side));
            let what = format!("{frame:?}, {u:?} by {v:?}, degree {degree}");
            assert_eq!(body.validate_geometry(tol()), Ok(()), "{what}");
        }
    });
}

/// The rims are arcs about the axis, and the sides are lines along it.
#[test]
fn a_tilted_cylinder_far_from_the_origin_passes_the_check_without_a_map() {
    far_from_the_origin(60, |frame, [u, v]| {
        for radius in [0.5, 30.0] {
            let cylinder = Cylinder::new(frame, radius, u, v, tol()).unwrap();
            let corners = domain_corners(&cylinder);
            let (z, ends) = (frame.z_axis(), [u.start(), u.end()]);
            // The arc at the height `v`, forwards, or backwards from the other end of `u`.
            let rim = |v: f64, back: bool| {
                let (sin, cos) = ends[usize::from(back)].sin_cos();
                let x = frame.x_axis() * cos + frame.y_axis() * sin;
                let up = if back { z * -1.0 } else { z };
                let own = Frame::new(frame.origin() + z * v, up, x, tol()).unwrap();
                let arc = ParameterRange::new(0.0, u.length()).unwrap();
                Circle::new(own, radius, arc, tol()).unwrap()
            };
            let side = |i: usize, j: usize| Line::between(corners[i], corners[j], tol()).unwrap();
            for degree in [1, 3, 5] {
                let sides = [
                    own_edge(rim(v.start(), false), &cylinder, degree),
                    own_edge(side(1, 2), &cylinder, degree),
                    own_edge(rim(v.end(), true), &cylinder, degree),
                    own_edge(side(3, 0), &cylinder, degree),
                ];
                let body = pillow(cylinder, corners, sides);
                let what = format!("{frame:?}, {u:?} by {v:?}, r = {radius}, degree {degree}");
                assert_eq!(body.validate_geometry(tol()), Ok(()), "{what}");
            }
        }
    });
}

/// `fit_pcurve` holds a p-curve inside at the points that the check samples. `fit` does
/// not depend on this crate, so it has the number of steps again, as `CHECK_STEPS`.
#[test]
fn the_check_takes_the_steps_that_the_fit_counts_on() {
    assert_eq!(Body::GEOMETRY_SAMPLES_PER_PIECE, 16);
}
