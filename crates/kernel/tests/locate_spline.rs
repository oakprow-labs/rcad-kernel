//! P5-18: where a point is with respect to a face on a spline surface, with
//! straight and spline edges, through the public API on bodies built here from
//! the Euler operators. `test-bodies` has none on splines.

use geometry::{
    Curve, Curve2, Line, Line2, ParameterRange, Point2, Point3, Surface, Vector2, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsSurface};
use rcad_kernel::{PointInFace, locate_in_face};
use std::sync::Arc;
use topology::{Body, Corner, EdgeGeometry, Face, Handle, IdSource, LoopBoundary};

type Pcurve = Arc<dyn Curve2 + Send + Sync>;

fn fine() -> Tolerance {
    Tolerance::new(0.25, 1e-11).unwrap()
}

/// A tolerance that is exact in binary, so that a gap can be exactly at it.
fn wide() -> Tolerance {
    Tolerance::new(5.0, 1e-11).unwrap()
}

/// A gap a little under and a little over the tolerance of 0.25, by more than
/// the rounding of a coordinate of 5 or so.
const UNDER: f64 = 0.25 - 1e-12;
const OVER: f64 = 0.25 + 1e-12;

fn just_under(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

fn just_over(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}

fn locate(body: &Body, face: Handle<Face>, at: Point3, tol: Tolerance) -> PointInFace {
    locate_in_face(body, face, at, tol).unwrap()
}

fn is_edge(r: PointInFace) -> bool {
    matches!(r, PointInFace::OnEdge(_))
}

fn is_vertex(r: PointInFace) -> bool {
    matches!(r, PointInFace::OnVertex(_))
}

#[derive(Clone, Copy)]
struct Rect {
    u0: f64,
    u1: f64,
    v0: f64,
    v1: f64,
}

fn rect(u0: f64, u1: f64, v0: f64, v1: f64) -> Rect {
    Rect { u0, u1, v0, v1 }
}

/// A spline surface and the edges that run in it: straight ones for a flat
/// patch whose `(u, v)` is affine, else pieces of its isoparametric curves.
struct Patch {
    spline: NurbsSurface,
    straight: bool,
}

impl Patch {
    fn surface(&self) -> Arc<dyn Surface + Send + Sync> {
        Arc::new(self.spline.clone())
    }

    fn at(&self, u: f64, v: f64) -> Point3 {
        self.spline.point_at(u, v).unwrap()
    }

    /// The point moved off the surface along its normal by `by`.
    fn above(&self, u: f64, v: f64, by: f64) -> Point3 {
        self.at(u, v) + self.spline.normal(u, v).unwrap() * by
    }

    /// The edge from `a` to `b` in `(u, v)`, which differ in one coordinate,
    /// increasing.
    fn edge(&self, a: (f64, f64), b: (f64, f64)) -> EdgeGeometry {
        if self.straight {
            let line =
                Line::between(self.at(a.0, a.1), self.at(b.0, b.1), Tolerance::default()).unwrap();
            let length = line.domain().length();
            let velocity = Vector2::new((b.0 - a.0) / length, (b.1 - a.1) / length);
            let pcurve: Pcurve =
                Arc::new(Line2::new(Point2::new(a.0, a.1), velocity, line.domain()).unwrap());
            return EdgeGeometry {
                curve: Arc::new(line),
                along: pcurve.clone(),
                against: pcurve,
            };
        }
        let (curve, pcurve): (NurbsCurve, Line2) = if a.1 == b.1 {
            let whole = self.spline.curve_at_v(a.1).unwrap();
            let span = range(a.0, b.0);
            (
                whole.restrict(span).unwrap(),
                Line2::new(Point2::new(0.0, a.1), Vector2::new(1.0, 0.0), span).unwrap(),
            )
        } else {
            let whole = self.spline.curve_at_u(a.0).unwrap();
            let span = range(a.1, b.1);
            (
                whole.restrict(span).unwrap(),
                Line2::new(Point2::new(a.0, 0.0), Vector2::new(0.0, 1.0), span).unwrap(),
            )
        };
        let pcurve: Pcurve = Arc::new(pcurve);
        EdgeGeometry {
            curve: Arc::new(curve),
            along: pcurve.clone(),
            against: pcurve,
        }
    }
}

/// The edges of `r` from its corner `(u0, v0)`: a bottom, a left and a right
/// side, and the top that closes it. Returns the halfedge of the top.
fn close_rect(body: &mut Body, start: Corner, patch: &Patch, r: Rect) {
    let (a, b, c, d) = ((r.u0, r.v0), (r.u1, r.v0), (r.u1, r.v1), (r.u0, r.v1));
    let at = |q: (f64, f64)| patch.at(q.0, q.1);
    let ab = body
        .make_edge_vertex(start, at(b), patch.edge(a, b))
        .unwrap();
    let ad = body
        .make_edge_vertex(Corner::Before(ab), at(d), patch.edge(a, d))
        .unwrap();
    let twin = |h| body.halfedges().get(h).unwrap().twin();
    let before_b = Corner::Before(twin(ab));
    let before_d = Corner::Before(twin(ad));
    let bc = body
        .make_edge_vertex(before_b, at(c), patch.edge(b, c))
        .unwrap();
    let before_c = Corner::Before(body.halfedges().get(bc).unwrap().twin());
    body.make_edge_face(before_d, before_c, patch.edge(d, c), None)
        .unwrap();
}

/// The face on `patch` bounded by the rectangle `outer` of `(u, v)`, and by
/// the rectangle `hole` inside it if there is one. The other faces that the
/// operators make lie on the same surface and are not asked about.
fn rect_face(patch: &Patch, outer: Rect, hole: Option<Rect>) -> (Body, Handle<Face>) {
    let mut body = Body::new(IdSource::new());
    let bound = body
        .make_vertex_face_shell(patch.at(outer.u0, outer.v0), patch.surface())
        .unwrap();
    let face = body.loops().get(bound).unwrap().face();
    close_rect(&mut body, Corner::LoneVertex(bound), patch, outer);
    let Some(hole) = hole else {
        return (body, face);
    };
    // An edge from the corner `(u0, v0)` of the outer loop to the hole's, which
    // is taken away again and leaves its end as a hole. Its geometry is never
    // read: a straight line in space, not on the surface.
    let corner = patch.at(outer.u0, outer.v0);
    let mut at_corner = None;
    let LoopBoundary::HalfEdges(first) = body
        .loops()
        .get(body.faces().get(face).unwrap().outer_loop())
        .unwrap()
        .boundary()
    else {
        panic!("a loop with edges");
    };
    let mut at = first;
    loop {
        let halfedge = body.halfedges().get(at).unwrap();
        let origin = body.vertices().get(halfedge.origin()).unwrap().position();
        if origin == corner {
            at_corner = Some(at);
        }
        at = halfedge.next();
        if at == first {
            break;
        }
    }
    let target = patch.at(hole.u0, hole.v0);
    let line = Line::between(corner, target, Tolerance::default()).unwrap();
    let length = line.domain().length();
    let velocity = Vector2::new((hole.u0 - outer.u0) / length, (hole.v0 - outer.v0) / length);
    let pcurve: Pcurve =
        Arc::new(Line2::new(Point2::new(outer.u0, outer.v0), velocity, line.domain()).unwrap());
    let bridge = EdgeGeometry {
        curve: Arc::new(line),
        along: pcurve.clone(),
        against: pcurve,
    };
    let bridge = body
        .make_edge_vertex(Corner::Before(at_corner.unwrap()), target, bridge)
        .unwrap();
    let lone = Corner::LoneVertex(body.kill_edge_make_hole(bridge).unwrap());
    close_rect(&mut body, lone, patch, hole);
    (body, face)
}

// --- the patches ---------------------------------------------------------------

/// A biquadratic Bezier patch `(6u, 4v, z(u, v))`, a dome whose height rises
/// from 0 at the corners to 1.75 at the middle, so `(u, v)` is known from
/// `(x, y)` and every point has a closed form.
fn curved() -> Patch {
    let knots = || KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let z = [[0.0, 1.0, 0.0], [2.0, 4.0, 2.0], [0.0, 1.0, 0.0]];
    let mut net = Vec::new();
    for (i, row) in z.iter().enumerate() {
        for (j, height) in row.iter().enumerate() {
            net.push(p(3.0 * i as f64, 2.0 * j as f64, *height));
        }
    }
    Patch {
        spline: NurbsSurface::new(knots(), knots(), net, vec![1.0; 9]).unwrap(),
        straight: false,
    }
}

/// A parallelogram `O + u (40, 0, 30) + v (0, 40, 0)`, as a bilinear spline
/// with straight edges. Its sides are 50 and 40, at right angles, and its
/// unit normal is `(-0.6, 0, 0.8)`.
fn flat() -> Patch {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = vec![
        p(0.0, 0.0, 0.0),
        p(0.0, 40.0, 0.0),
        p(40.0, 0.0, 30.0),
        p(40.0, 40.0, 30.0),
    ];
    Patch {
        spline: NurbsSurface::new(knots(), knots(), net, vec![1.0; 4]).unwrap(),
        straight: true,
    }
}

/// The unit normal of [`flat`].
fn up() -> Vector3 {
    Vector3::new(-0.6, 0.0, 0.8)
}

/// A fan of one triangle `(0, 0, 0) (4, 0, 0) (0, 4, 0)`, with its side `u = 0`
/// collapsed to the first corner.
fn fan() -> Patch {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = vec![
        p(0.0, 0.0, 0.0),
        p(0.0, 0.0, 0.0),
        p(4.0, 0.0, 0.0),
        p(0.0, 4.0, 0.0),
    ];
    Patch {
        spline: NurbsSurface::new(knots(), knots(), net, vec![1.0; 4]).unwrap(),
        straight: false,
    }
}

/// A cylinder of radius 2 and height 3 about the z axis, as a rational spline
/// whose turn is the whole of `u`.
fn round() -> Patch {
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        (2.0, 0.0, 1.0),
        (2.0, 2.0, w),
        (0.0, 2.0, 1.0),
        (-2.0, 2.0, w),
        (-2.0, 0.0, 1.0),
        (-2.0, -2.0, w),
        (0.0, -2.0, 1.0),
        (2.0, -2.0, w),
        (2.0, 0.0, 1.0),
    ];
    let mut net = Vec::new();
    let mut weights = Vec::new();
    for (x, y, weight) in ring {
        for z in [0.0, 3.0] {
            net.push(p(x, y, z));
            weights.push(weight);
        }
    }
    let u = KnotVector::new(
        2,
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    Patch {
        spline: NurbsSurface::new(u, v, net, weights).unwrap(),
        straight: false,
    }
}

// --- the dome: closed-form insides -------------------------------------------------

const DOME: Rect = Rect {
    u0: 0.15,
    u1: 0.85,
    v0: 0.2,
    v1: 0.8,
};

#[test]
fn the_dome_is_a_graph_over_x_and_y_so_its_points_are_known() {
    let patch = curved();
    // The closed form of the height at the middle: 0.0625 * (0 + 2*1 + 0 +
    // 2*2 + 4*4 + 2*2 + 0 + 2*1 + 0) = 1.75.
    let mid = patch.at(0.5, 0.5);
    assert!((mid.x - 3.0).abs() < 1e-12 && (mid.y - 2.0).abs() < 1e-12);
    assert!((mid.z - 1.75).abs() < 1e-12);
    let at = patch.at(0.25, 0.75);
    assert!((at.x - 1.5).abs() < 1e-12 && (at.y - 3.0).abs() < 1e-12);
}

#[test]
fn a_dome_face_is_inside_over_its_rectangle_and_outside_beyond_it() {
    let patch = curved();
    let (body, face) = rect_face(&patch, DOME, None);
    for u in [0.25, 0.35, 0.45, 0.55, 0.65, 0.75] {
        for v in [0.3, 0.4, 0.5, 0.6, 0.7] {
            assert_eq!(
                locate(&body, face, patch.at(u, v), fine()),
                PointInFace::Inside,
                "{u} {v}"
            );
        }
    }
    for (u, v) in [
        (0.05, 0.5),
        (0.95, 0.5),
        (0.5, 0.05),
        (0.5, 0.95),
        (0.05, 0.05),
        (0.95, 0.95),
        (0.0, 1.0),
    ] {
        assert_eq!(
            locate(&body, face, patch.at(u, v), fine()),
            PointInFace::Outside,
            "{u} {v}"
        );
    }
}

#[test]
fn a_point_off_the_dome_is_outside_unless_within_the_tolerance() {
    let patch = curved();
    let (body, face) = rect_face(&patch, DOME, None);
    for by in [0.1, -0.1] {
        assert_eq!(
            locate(&body, face, patch.above(0.5, 0.5, by), fine()),
            PointInFace::Inside,
            "{by}"
        );
    }
    for by in [0.4, -0.4, 3.0] {
        assert_eq!(
            locate(&body, face, patch.above(0.5, 0.5, by), fine()),
            PointInFace::Outside,
            "{by}"
        );
    }
    // The gap that decides is the one to the surface.
    assert_eq!(
        locate(&body, face, patch.above(0.5, 0.5, UNDER), fine()),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&body, face, patch.above(0.5, 0.5, OVER), fine()),
        PointInFace::Outside
    );
}

#[test]
fn a_dome_side_has_the_tolerance_from_it_strictly_and_each_side_is_its_own_edge() {
    let patch = curved();
    let (body, face) = rect_face(&patch, DOME, None);
    let sides = [
        (DOME.u0, 0.5),
        (DOME.u1, 0.5),
        (0.5, DOME.v0),
        (0.5, DOME.v1),
    ];
    let mut found = Vec::new();
    for (u, v) in sides {
        let PointInFace::OnEdge(edge) = locate(&body, face, patch.above(u, v, UNDER), fine())
        else {
            panic!("an edge at {u} {v}");
        };
        assert!(!found.contains(&edge));
        found.push(edge);
        assert_eq!(
            locate(&body, face, patch.above(u, v, OVER), fine()),
            PointInFace::Outside,
            "{u} {v}"
        );
    }
}

#[test]
fn a_dome_corner_has_the_tolerance_from_it_strictly_and_wins_over_its_edges() {
    let patch = curved();
    let (body, face) = rect_face(&patch, DOME, None);
    for (u, v) in [
        (DOME.u0, DOME.v0),
        (DOME.u1, DOME.v0),
        (DOME.u1, DOME.v1),
        (DOME.u0, DOME.v1),
    ] {
        assert!(is_vertex(locate(
            &body,
            face,
            patch.above(u, v, UNDER),
            fine()
        )));
        assert_eq!(
            locate(&body, face, patch.above(u, v, OVER), fine()),
            PointInFace::Outside,
            "{u} {v}"
        );
    }
}

#[test]
fn a_stored_tolerance_widens_the_reach_of_a_dome_edge() {
    let patch = curved();
    let (mut body, face) = rect_face(&patch, DOME, None);
    let near = patch.above(DOME.u0, 0.5, 0.4);
    assert_eq!(locate(&body, face, near, fine()), PointInFace::Outside);
    let edge = body
        .edges()
        .iter()
        .map(|(handle, _)| handle)
        .find(|&handle| {
            let curve = body.edges().get(handle).unwrap().curve();
            let start = curve.evaluate(curve.domain().start()).unwrap();
            (start - patch.at(DOME.u0, DOME.v0)).length() < 1e-9
                && (curve.evaluate(curve.domain().end()).unwrap() - patch.at(DOME.u0, DOME.v1))
                    .length()
                    < 1e-9
        })
        .unwrap();
    body.set_edge_tolerance(edge, Some(0.5)).unwrap();
    assert_eq!(locate(&body, face, near, fine()), PointInFace::OnEdge(edge));
}

#[test]
fn a_dome_hole_is_outside_and_a_ray_through_its_corner_counts_it_once() {
    let patch = curved();
    let hole = rect(0.4, 0.6, 0.35, 0.65);
    let (body, face) = rect_face(&patch, DOME, Some(hole));
    assert_eq!(
        locate(&body, face, patch.at(0.5, 0.5), fine()),
        PointInFace::Outside
    );
    for (u, v) in [(0.3, 0.5), (0.7, 0.5), (0.5, 0.275), (0.5, 0.725)] {
        assert_eq!(
            locate(&body, face, patch.at(u, v), fine()),
            PointInFace::Inside,
            "{u} {v}"
        );
    }
    // On the row of the hole's bottom and of its top, either side of it.
    for v in [hole.v0, hole.v1] {
        for u in [0.25, 0.3, 0.7, 0.75] {
            assert_eq!(
                locate(&body, face, patch.at(u, v), fine()),
                PointInFace::Inside,
                "{u} {v}"
            );
        }
    }
    for (u, v) in [
        (hole.u0, 0.5),
        (0.5, hole.v0),
        (hole.u1, 0.5),
        (0.5, hole.v1),
    ] {
        assert!(is_edge(locate(
            &body,
            face,
            patch.above(u, v, UNDER),
            fine()
        )));
        assert_eq!(
            locate(&body, face, patch.above(u, v, OVER), fine()),
            PointInFace::Outside
        );
    }
    assert!(is_vertex(locate(
        &body,
        face,
        patch.above(hole.u0, hole.v0, UNDER),
        fine()
    )));
}

// --- the flat patch: closed-form distances ---------------------------------------

const WHOLE: Rect = Rect {
    u0: 0.0,
    u1: 1.0,
    v0: 0.0,
    v1: 1.0,
};

#[test]
fn a_flat_patch_is_inside_over_its_domain_and_outside_beyond_it() {
    let patch = flat();
    let (body, face) = rect_face(&patch, WHOLE, None);
    for u in [0.1, 0.3, 0.5, 0.7, 0.9] {
        for v in [0.1, 0.3, 0.5, 0.7, 0.9] {
            assert_eq!(
                locate(&body, face, patch.at(u, v), fine()),
                PointInFace::Inside,
                "{u} {v}"
            );
        }
    }
    for (u, v) in [(-0.2, 0.5), (1.2, 0.5), (0.5, -0.2), (0.5, 1.2), (1.3, 1.3)] {
        let at = p(40.0 * u, 40.0 * v, 30.0 * u);
        assert_eq!(
            locate(&body, face, at, fine()),
            PointInFace::Outside,
            "{u} {v}"
        );
    }
}

#[test]
fn a_point_off_the_flat_patch_is_outside_unless_within_the_tolerance() {
    let patch = flat();
    let (body, face) = rect_face(&patch, WHOLE, None);
    let centre = patch.at(0.5, 0.5);
    for by in [0.1, -0.1] {
        assert_eq!(
            locate(&body, face, centre + up() * by, fine()),
            PointInFace::Inside,
            "{by}"
        );
    }
    for by in [0.4, -0.4, 3.0, -3.0] {
        assert_eq!(
            locate(&body, face, centre + up() * by, fine()),
            PointInFace::Outside,
            "{by}"
        );
    }
}

#[test]
fn a_flat_edge_has_exactly_the_tolerance_apart_on_both_sides() {
    let patch = flat();
    let (body, face) = rect_face(&patch, WHOLE, None);
    // The side `u = 0` is the line from the origin along y. Across it in the
    // plane, `(4, 0, 3)` is 5 away, a 3-4-5 triangle.
    let on_edge = p(0.0, 20.0, 0.0);
    for (sign, inside) in [(1.0, PointInFace::Inside), (-1.0, PointInFace::Outside)] {
        let at = |x: f64, z: f64| on_edge + Vector3::new(sign * x, 0.0, sign * z);
        assert_eq!(locate(&body, face, at(4.0, 3.0), wide()), inside);
        assert!(is_edge(locate(
            &body,
            face,
            at(just_under(4.0), just_under(3.0)),
            wide()
        )));
        assert_eq!(
            locate(&body, face, at(just_over(4.0), just_over(3.0)), wide()),
            inside
        );
    }
}

#[test]
fn a_flat_corner_has_exactly_the_tolerance_apart() {
    let patch = flat();
    let (body, face) = rect_face(&patch, WHOLE, None);
    let at = |x: f64| p(-x, 0.0, 0.0);
    assert_eq!(locate(&body, face, at(5.0), wide()), PointInFace::Outside);
    assert!(is_vertex(locate(&body, face, at(just_under(5.0)), wide())));
    assert_eq!(
        locate(&body, face, at(just_over(5.0)), wide()),
        PointInFace::Outside
    );
}

#[test]
fn a_flat_hole_has_exactly_the_tolerance_from_it_on_both_sides() {
    let patch = flat();
    let hole = rect(0.25, 0.75, 0.25, 0.75);
    let (body, face) = rect_face(&patch, WHOLE, Some(hole));
    // The hole's side `u = 0.25` is at (10, y, 7.5), `10 <= y <= 30`. Across
    // it in the plane, 4 along x and 3 along z is 5 away. The coordinates are
    // written out, since 10 - 4 + 1 ulp does not round to what 6 + 1 ulp is.
    let left = |x: f64, z: f64| p(x, 20.0, z);
    assert_eq!(
        locate(&body, face, left(6.0, 4.5), wide()),
        PointInFace::Inside
    );
    assert!(is_edge(locate(
        &body,
        face,
        left(just_over(6.0), just_over(4.5)),
        wide()
    )));
    assert_eq!(
        locate(&body, face, left(just_under(6.0), just_under(4.5)), wide()),
        PointInFace::Inside
    );
    // And the other way, in the hole.
    assert_eq!(
        locate(&body, face, left(14.0, 10.5), wide()),
        PointInFace::Outside
    );
    assert!(is_edge(locate(
        &body,
        face,
        left(just_under(14.0), just_under(10.5)),
        wide()
    )));
    assert_eq!(
        locate(&body, face, left(just_over(14.0), just_over(10.5)), wide()),
        PointInFace::Outside
    );
}

#[test]
fn a_ray_through_the_corner_of_a_flat_hole_counts_it_once() {
    let patch = flat();
    let hole = rect(0.25, 0.75, 0.25, 0.75);
    let (body, face) = rect_face(&patch, WHOLE, Some(hole));
    for v in [0.25, 0.75] {
        for u in [0.05, 0.1, 0.9, 0.95] {
            assert_eq!(
                locate(&body, face, patch.at(u, v), fine()),
                PointInFace::Inside,
                "{u} {v}"
            );
        }
        assert!(is_edge(locate(&body, face, patch.at(0.5, v), fine())));
    }
    assert_eq!(
        locate(&body, face, patch.at(0.5, 0.5), fine()),
        PointInFace::Outside
    );
    for (u, v) in [(0.5, 0.1), (0.5, 0.9), (0.1, 0.5), (0.9, 0.5)] {
        assert_eq!(
            locate(&body, face, patch.at(u, v), fine()),
            PointInFace::Inside,
            "{u} {v}"
        );
    }
}

// --- a face on a surface with no single nearest point -------------------------------

#[test]
fn a_point_whose_nearest_foot_is_a_collapsed_side_is_outside_not_an_error() {
    let patch = fan();
    let (body, face) = rect_face(&patch, rect(0.4, 0.9, 0.1, 0.9), None);
    let tol = fine();
    assert_eq!(
        locate(&body, face, patch.at(0.7, 0.5), tol),
        PointInFace::Inside
    );
    for at in [p(0.0, 0.0, 0.0), p(-1.0, -1.0, 0.0), p(0.0, 0.0, 2.0)] {
        assert_eq!(locate(&body, face, at, tol), PointInFace::Outside, "{at:?}");
    }
    // Near the collapsed side but on the surface, beyond the face's edge.
    assert_eq!(
        locate(&body, face, patch.at(0.2, 0.5), tol),
        PointInFace::Outside
    );
}

#[test]
fn a_face_on_a_round_spline_is_inside_over_its_rectangle_and_outside_beyond_it() {
    let patch = round();
    let (body, face) = rect_face(&patch, rect(0.1, 0.4, 0.2, 0.8), None);
    let tol = fine();
    assert_eq!(
        locate(&body, face, patch.at(0.25, 0.5), tol),
        PointInFace::Inside
    );
    assert_eq!(
        locate(&body, face, patch.at(0.25, 0.05), tol),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&body, face, patch.at(0.75, 0.5), tol),
        PointInFace::Outside
    );
}

// --- a face bounded by a spline edge ------------------------------------------------

/// The control points in `(u, v)` of a closed cubic Bezier loop, star-shaped
/// about its first point: from there it runs out to the right, up and back.
const LOOP: [(f64, f64); 4] = [(0.3, 0.3), (0.95, 0.25), (0.9, 0.95), (0.3, 0.3)];

fn bezier() -> KnotVector {
    KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap()
}

struct Loop {
    patch: Patch,
    body: Body,
    face: Handle<Face>,
    curve: NurbsCurve,
    pcurve: NurbsCurve2,
}

/// The face of the flat patch bounded by the loop alone, a closed spline edge
/// at the first control point.
fn looped() -> Loop {
    looped_by(LOOP)
}

fn looped_by(ctrl: [(f64, f64); 4]) -> Loop {
    let patch = flat();
    let net: Vec<Point3> = ctrl.iter().map(|&(u, v)| patch.at(u, v)).collect();
    let curve = NurbsCurve::new(bezier(), net, vec![1.0; 4]).unwrap();
    let uv: Vec<Point2> = ctrl.iter().map(|&(u, v)| Point2::new(u, v)).collect();
    let pcurve = NurbsCurve2::new(bezier(), uv, vec![1.0; 4]).unwrap();
    let mut body = Body::new(IdSource::new());
    let bound = body
        .make_vertex_face_shell(patch.at(ctrl[0].0, ctrl[0].1), patch.surface())
        .unwrap();
    let face = body.loops().get(bound).unwrap().face();
    let along: Pcurve = Arc::new(pcurve.clone());
    let edge = EdgeGeometry {
        curve: Arc::new(curve.clone()),
        along: along.clone(),
        against: along,
    };
    let lone = Corner::LoneVertex(bound);
    body.make_edge_face(lone, lone, edge, None).unwrap();
    Loop {
        patch,
        body,
        face,
        curve,
        pcurve,
    }
}

/// Whether `(u, v)` is inside the loop, by counting the crossings of a ray with
/// a polygon of 4000 pieces of it.
fn inside_the_loop(l: &Loop, u: f64, v: f64) -> bool {
    let n = 4000;
    let points: Vec<Point2> = (0..=n)
        .map(|i| l.pcurve.evaluate(f64::from(i) / f64::from(n)).unwrap())
        .collect();
    let mut odd = false;
    for pair in points.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        if (a.v > v) != (b.v > v) && u < a.u + (v - a.v) / (b.v - a.v) * (b.u - a.u) {
            odd = !odd;
        }
    }
    odd
}

/// The distance in space from `at` to the nearest of 1000 points of the loop,
/// 0.04 apart at most, so within 0.02 of the loop.
fn gap_to_the_loop(l: &Loop, at: Point3) -> f64 {
    (0..=1000)
        .map(|i| {
            let on = l.curve.evaluate(f64::from(i) / 1000.0).unwrap();
            (on - at).length()
        })
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn a_face_inside_a_spline_loop_agrees_with_a_polygon_of_it_away_from_the_edge() {
    let l = looped();
    let tol = fine();
    let (mut inside, mut outside, mut near) = (0, 0, 0);
    for i in 0..=40 {
        for j in 0..=40 {
            let (u, v) = (f64::from(i) / 40.0, f64::from(j) / 40.0);
            let at = l.patch.at(u, v);
            let gap = gap_to_the_loop(&l, at);
            let found = locate(&l.body, l.face, at, tol);
            if gap < tol.linear() - 0.1 {
                assert!(is_edge(found) || is_vertex(found), "{u} {v} {found:?}");
                near += 1;
            } else if gap > tol.linear() + 0.1 {
                let expected = if inside_the_loop(&l, u, v) {
                    inside += 1;
                    PointInFace::Inside
                } else {
                    outside += 1;
                    PointInFace::Outside
                };
                assert_eq!(found, expected, "{u} {v}");
            }
        }
    }
    assert!(
        inside > 50 && outside > 100 && near > 10,
        "{inside} {outside} {near}"
    );
}

#[test]
fn a_spline_edge_has_the_tolerance_from_it_strictly() {
    let l = looped();
    for t in [0.2, 0.35, 0.5, 0.65, 0.8] {
        let on = l.curve.evaluate(t).unwrap();
        assert!(
            is_edge(locate(&l.body, l.face, on + up() * UNDER, fine())),
            "{t}"
        );
        assert!(
            is_edge(locate(&l.body, l.face, on - up() * UNDER, fine())),
            "{t}"
        );
        assert_eq!(
            locate(&l.body, l.face, on + up() * OVER, fine()),
            PointInFace::Outside,
            "{t}"
        );
    }
}

#[test]
fn the_vertex_of_a_spline_loop_has_the_tolerance_from_it_strictly() {
    let l = looped();
    let corner = l.curve.evaluate(0.0).unwrap();
    assert!(is_vertex(locate(
        &l.body,
        l.face,
        corner + up() * UNDER,
        fine()
    )));
    assert_eq!(
        locate(&l.body, l.face, corner + up() * OVER, fine()),
        PointInFace::Outside
    );
}

/// How many points of a grid over `(u, v)` have a spline edge whose nearest
/// point is ambiguous, and how many of those are within the tolerance of it.
/// Each is placed as the polygon of the loop says, away from the tolerance.
fn place_the_tied_points(l: &Loop, us: (f64, f64), vs: (f64, f64), steps: u32) -> (u32, u32) {
    let tol = fine();
    let (mut tied, mut near) = (0, 0);
    for i in 0..=steps {
        for j in 0..=steps {
            let u = us.0 + (us.1 - us.0) * f64::from(i) / f64::from(steps);
            let v = vs.0 + (vs.1 - vs.0) * f64::from(j) / f64::from(steps);
            let at = l.patch.at(u, v);
            if l.curve.nearest_point(at, tol).is_ok() {
                continue;
            }
            tied += 1;
            let found = locate_in_face(&l.body, l.face, at, tol).unwrap();
            let gap = gap_to_the_loop(l, at);
            if gap < tol.linear() - 0.1 {
                assert!(is_edge(found) || is_vertex(found), "{at:?} {found:?}");
                near += 1;
            } else if gap > tol.linear() + 0.1 {
                assert!(!is_edge(found) && !is_vertex(found), "{at:?} {found:?}");
            }
        }
    }
    (tied, near)
}

#[test]
fn a_point_with_two_near_feet_on_a_spline_edge_is_still_placed() {
    let (tied, _) = place_the_tied_points(&looped(), (0.0, 1.0), (0.0, 1.0), 80);
    assert!(tied > 5, "{tied}");
}

#[test]
fn the_nearer_of_two_near_feet_decides_whether_a_point_is_on_a_spline_edge() {
    // A loop whose two legs are 0.4 apart at the widest, so that between them
    // a point 0.1 from one leg is 0.3 from the other: the feet are tied
    // within the tolerance, and only the nearer is within it.
    let thin = looped_by([(0.3, 0.5), (0.9, 0.483), (0.9, 0.517), (0.3, 0.5)]);
    let (tied, near) = place_the_tied_points(&thin, (0.3, 0.9), (0.48, 0.52), 120);
    assert!(tied > 20 && near > 3, "{tied} {near}");
}
