//! P5-18: where a point is with respect to a face on a cone, a sphere or a
//! torus, through the public API on bodies built here from the Euler
//! operators. `test-bodies` has none on these surfaces.

use geometry::{
    Circle, Circle2, Cone, Curve, Curve2, Ellipse, Ellipse2, Frame, Line, Line2, ParameterRange,
    Plane, Point2, Point3, Sphere, Surface, Torus, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use rcad_kernel::{PointInFace, locate_in_face};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;
use topology::{Body, Corner, EdgeGeometry, Face, FaceGeometry, Handle, IdSource};

type Pcurve = Arc<dyn Curve2 + Send + Sync>;
type Shared = Arc<dyn Curve + Send + Sync>;

fn fine() -> Tolerance {
    Tolerance::new(0.25, 1e-11).unwrap()
}

/// A gap a little under and a little over the tolerance of 0.25, by more than
/// the rounding of a coordinate of 5 or so.
const UNDER: f64 = 0.25 - 1e-12;
const OVER: f64 = 0.25 + 1e-12;

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn frame(origin: Point3, z: Vector3, x: Vector3) -> Frame {
    Frame::new(origin, z, x, Tolerance::default()).unwrap()
}

fn world() -> Frame {
    frame(
        p(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
    )
}

fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}

fn straight(origin: Point2, velocity: Vector2, domain: ParameterRange) -> Pcurve {
    Arc::new(Line2::new(origin, velocity, domain).unwrap())
}

/// A closed edge round a flat cap: the circle about the cap's origin that is
/// anticlockwise seen from outside, its p-curve on the cap, and `on_side`, its
/// p-curve on the curved face.
struct Rim {
    cap: Arc<dyn Surface + Send + Sync>,
    curve: Shared,
    on_cap: Pcurve,
    on_side: Pcurve,
}

fn rim(at: Frame, radius: f64, on_side: Pcurve) -> Rim {
    let turn = ParameterRange::FULL_TURN;
    let cap = Plane::new(
        at,
        range(-2.0 * radius, 2.0 * radius),
        range(-2.0 * radius, 2.0 * radius),
        Tolerance::default(),
    )
    .unwrap();
    let curve = Circle::new(at, radius, turn, Tolerance::default()).unwrap();
    let on_cap = Circle2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(radius, 0.0),
        Winding::CounterClockwise,
        turn,
    )
    .unwrap();
    Rim {
        cap: Arc::new(cap),
        curve: Arc::new(curve),
        on_cap: Arc::new(on_cap),
        on_side,
    }
}

/// The seam: its curve and its p-curves on the curved face, the one that the
/// halfedge running along the curve has and the one that the other has.
struct Seam {
    curve: Shared,
    along: Pcurve,
    against: Pcurve,
}

/// The curved face, bounded by a lone vertex at `start`; a closed edge cuts
/// off the cap at `first`, the seam climbs to `end`, and a closed edge there
/// cuts off the cap at `last`. The same order as `test_bodies::cylinder`.
fn capped(
    side: Arc<dyn Surface + Send + Sync>,
    start: Point3,
    end: Point3,
    first: Rim,
    seam: Seam,
    last: Rim,
) -> (Body, Handle<Face>) {
    let edge = |rim: Rim| {
        (
            FaceGeometry {
                surface: rim.cap,
                pcurves: Vec::new(),
            },
            EdgeGeometry {
                curve: rim.curve,
                along: rim.on_cap,
                against: rim.on_side,
            },
        )
    };
    let mut body = Body::new(IdSource::new());
    let bound = body.make_vertex_face_shell(start, side).unwrap();
    let face = body.loops().get(bound).unwrap().face();
    let lone = Corner::LoneVertex(bound);
    let (cap, rim) = edge(first);
    let base = body.make_edge_face(lone, lone, rim, Some(cap)).unwrap();
    let on_side = body.halfedges().get(base).unwrap().twin();
    let geometry = EdgeGeometry {
        curve: seam.curve,
        along: seam.along,
        against: seam.against,
    };
    let rising = body
        .make_edge_vertex(Corner::Before(on_side), end, geometry)
        .unwrap();
    let at_top = Corner::Before(body.halfedges().get(rising).unwrap().twin());
    let (cap, rim) = edge(last);
    body.make_edge_face(at_top, at_top, rim, Some(cap)).unwrap();
    (body, face)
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

fn up() -> Vector3 {
    Vector3::new(0.0, 0.0, 1.0)
}

fn down() -> Vector3 {
    Vector3::new(0.0, 0.0, -1.0)
}

fn east() -> Vector3 {
    Vector3::new(1.0, 0.0, 0.0)
}

// --- the cone: a frustum of radius 3 at the base, 5 at height 4 ----------------

const SLOPE: f64 = 0.5;
const HEIGHT: f64 = 4.0;

struct Frustum {
    body: Body,
    wall: Handle<Face>,
}

fn frustum() -> Frustum {
    let tol = Tolerance::default();
    let (r0, r1) = (3.0, 3.0 + SLOPE * HEIGHT);
    let wall = Cone::new(
        world(),
        3.0,
        SLOPE.atan(),
        ParameterRange::FULL_TURN,
        range(0.0, HEIGHT),
        tol,
    )
    .unwrap();
    let turn = ParameterRange::FULL_TURN;
    let bottom = rim(
        frame(p(0.0, 0.0, 0.0), down(), east()),
        r0,
        straight(Point2::new(TAU, 0.0), Vector2::new(-1.0, 0.0), turn),
    );
    let top = rim(
        frame(p(0.0, 0.0, HEIGHT), up(), east()),
        r1,
        straight(Point2::new(0.0, HEIGHT), Vector2::new(1.0, 0.0), turn),
    );
    let line = Line::between(p(r0, 0.0, 0.0), p(r1, 0.0, HEIGHT), tol).unwrap();
    let climb = HEIGHT / line.domain().length();
    let on = |u: f64| straight(Point2::new(u, 0.0), Vector2::new(0.0, climb), line.domain());
    let seam = Seam {
        along: on(TAU),
        against: on(0.0),
        curve: Arc::new(line),
    };
    let (body, face) = capped(
        Arc::new(wall),
        p(r0, 0.0, 0.0),
        p(r1, 0.0, HEIGHT),
        bottom,
        seam,
        top,
    );
    Frustum { body, wall: face }
}

/// The point of the cone at angle `u` and height `v`.
fn on_cone(u: f64, v: f64) -> Point3 {
    let r = 3.0 + SLOPE * v;
    p(r * u.cos(), r * u.sin(), v)
}

/// The point of the cone's surface moved along its normal by `by`, positive
/// away from the axis.
fn off_cone(u: f64, v: f64, by: f64) -> Point3 {
    let scale = by / (1.0 + SLOPE * SLOPE).sqrt();
    on_cone(u, v) + Vector3::new(u.cos() * scale, u.sin() * scale, -SLOPE * scale)
}

#[test]
fn the_body_of_the_cone_is_a_valid_one() {
    let made = frustum();
    made.body.validate(Tolerance::default()).unwrap();
    made.body.validate_geometry(Tolerance::default()).unwrap();
}

#[test]
fn a_cone_wall_is_inside_across_its_seam_and_outside_beyond_its_rims() {
    let made = frustum();
    let tol = fine();
    for (u, v) in [
        (1.0, 2.0),
        (5.0, 2.0),
        (0.2, 2.0),
        (TAU - 0.2, 2.0),
        (3.0, 0.5),
    ] {
        assert_eq!(
            locate(&made.body, made.wall, on_cone(u, v), tol),
            PointInFace::Inside,
            "{u} {v}"
        );
    }
    for v in [-1.0, 5.0, 8.0] {
        assert_eq!(
            locate(&made.body, made.wall, on_cone(2.0, v), tol),
            PointInFace::Outside,
            "{v}"
        );
    }
}

/// A point 0.998 tolerances over the bottom cap, whose foot is 0.08 tolerances
/// inside its rim: the polyline along the rim cuts further into the cap.
#[test]
fn a_foot_between_a_curved_p_curve_and_its_polyline_is_on_the_face() {
    let made = frustum();
    let level = |face: &Face| {
        let plane = face.surface().as_any().downcast_ref::<Plane>();
        plane.is_some_and(|plane| plane.frame().origin().z == 0.0)
    };
    let base = made.body.faces().iter().find(|(_, f)| level(f)).unwrap().0;
    for step in 0..400 {
        let u = TAU * f64::from(step) / 400.0;
        for (radius, expected) in [(2.98, PointInFace::Inside), (3.02, PointInFace::Outside)] {
            let at = p(radius * u.cos(), radius * u.sin(), 0.2495);
            let found = locate(&made.body, base, at, fine());
            // Beyond the rim the point may be within the tolerance of its edge.
            if expected == PointInFace::Outside && is_edge(found) {
                continue;
            }
            assert_eq!(found, expected, "{u}");
        }
    }
}

#[test]
fn a_grid_of_the_cone_wall_is_inside_and_a_grid_beyond_it_is_outside() {
    let made = frustum();
    let tol = Tolerance::new(1e-3, 1e-11).unwrap();
    for i in 0..48 {
        let u = (f64::from(i) + 0.5) / 48.0 * TAU;
        for j in 0..20 {
            let v = (f64::from(j) + 0.5) / 20.0 * HEIGHT;
            let at = on_cone(u, v);
            assert_eq!(
                locate(&made.body, made.wall, at, tol),
                PointInFace::Inside,
                "{u} {v}"
            );
        }
        for v in [-0.5, HEIGHT + 0.5] {
            assert_eq!(
                locate(&made.body, made.wall, on_cone(u, v), tol),
                PointInFace::Outside,
                "{u} {v}"
            );
        }
    }
}

#[test]
fn a_point_off_the_cone_is_outside_unless_within_the_tolerance() {
    let made = frustum();
    let tol = fine();
    for by in [0.1, -0.1] {
        assert_eq!(
            locate(&made.body, made.wall, off_cone(1.0, 2.0, by), tol),
            PointInFace::Inside,
            "{by}"
        );
    }
    for by in [0.4, -0.4, 3.0] {
        assert_eq!(
            locate(&made.body, made.wall, off_cone(1.0, 2.0, by), tol),
            PointInFace::Outside,
            "{by}"
        );
    }
}

#[test]
fn a_cone_seam_has_the_tolerance_across_it_on_both_sides() {
    let made = frustum();
    let tol = fine();
    // At height 2 the section has radius 4, so the distance to the seam is
    // `4 sin(angle)`.
    assert!(is_edge(locate(
        &made.body,
        made.wall,
        on_cone(0.0, 2.0),
        tol
    )));
    for sign in [1.0, -1.0] {
        let at = |angle: f64| on_cone((sign * angle).rem_euclid(TAU), 2.0);
        assert!(is_edge(locate(&made.body, made.wall, at(0.0624), tol)));
        assert_eq!(
            locate(&made.body, made.wall, at(0.0626), tol),
            PointInFace::Inside
        );
    }
}

#[test]
fn a_cone_rim_has_the_tolerance_from_it_strictly_in_space_and_on_the_surface() {
    let made = frustum();
    let tol = fine();
    // From each rim in its plane, away from the wall, where the foot is exact:
    // in at the bottom, out at the top.
    for (radius, z, away) in [(3.0, 0.0, -1.0), (5.0, HEIGHT, 1.0)] {
        let at = |d: f64| p(-(radius + away * d), 0.0, z);
        assert!(is_edge(locate(&made.body, made.wall, at(UNDER), tol)));
        assert_eq!(
            locate(&made.body, made.wall, at(0.25), tol),
            PointInFace::Outside
        );
        assert_eq!(
            locate(&made.body, made.wall, at(OVER), tol),
            PointInFace::Outside
        );
    }
    // Along the wall from the bottom rim, `d` a distance in space.
    let along = |d: f64| on_cone(PI, d / (1.0 + SLOPE * SLOPE).sqrt());
    assert!(is_edge(locate(
        &made.body,
        made.wall,
        along(0.25 - 1e-6),
        tol
    )));
    assert_eq!(
        locate(&made.body, made.wall, along(0.25 + 1e-6), tol),
        PointInFace::Inside
    );
}

#[test]
fn a_cone_vertex_has_the_tolerance_from_it_strictly_and_wins_over_its_edges() {
    let made = frustum();
    let tol = fine();
    let probes = [
        (p(3.0, 0.0, 0.0), [0.0, 0.0, -1.0]),
        (p(5.0, 0.0, HEIGHT), [0.0, 0.0, 1.0]),
    ];
    for (corner, away) in probes {
        let at = |d: f64| corner + Vector3::new(away[0] * d, away[1] * d, away[2] * d);
        assert!(is_vertex(locate(&made.body, made.wall, corner, tol)));
        assert!(is_vertex(locate(&made.body, made.wall, at(UNDER), tol)));
        assert_eq!(
            locate(&made.body, made.wall, at(0.25), tol),
            PointInFace::Outside
        );
        assert_eq!(
            locate(&made.body, made.wall, at(OVER), tol),
            PointInFace::Outside
        );
    }
    // On the wall, a little way from the corner: the vertex, not the seam or
    // the rim.
    assert!(is_vertex(locate(
        &made.body,
        made.wall,
        on_cone(0.01, 0.01),
        tol
    )));
}

#[test]
fn a_point_on_the_axis_or_the_apex_of_a_cone_is_outside_not_an_error() {
    let made = frustum();
    let tol = fine();
    let apex = -3.0 / SLOPE;
    for z in [apex, -1.0, 2.0, 6.0] {
        assert_eq!(
            locate(&made.body, made.wall, p(0.0, 0.0, z), tol),
            PointInFace::Outside,
            "{z}"
        );
    }
    assert_eq!(
        locate(&made.body, made.wall, p(0.1, -0.1, 2.0), tol),
        PointInFace::Outside
    );
}

// --- the sphere: a belt of radius 5 between the equator and latitude 1 ---------

const RADIUS: f64 = 5.0;
const NORTH: f64 = 1.0;

struct Belt {
    body: Body,
    wall: Handle<Face>,
}

fn belt() -> Belt {
    let tol = Tolerance::default();
    let turn = ParameterRange::FULL_TURN;
    let wall = Sphere::new(world(), RADIUS, turn, range(0.0, NORTH), tol).unwrap();
    let ring = RADIUS * NORTH.cos();
    let height = RADIUS * NORTH.sin();
    let bottom = rim(
        frame(p(0.0, 0.0, 0.0), down(), east()),
        RADIUS,
        straight(Point2::new(TAU, 0.0), Vector2::new(-1.0, 0.0), turn),
    );
    let top = rim(
        frame(p(0.0, 0.0, height), up(), east()),
        ring,
        straight(Point2::new(0.0, NORTH), Vector2::new(1.0, 0.0), turn),
    );
    let meridian = Circle::new(
        frame(p(0.0, 0.0, 0.0), Vector3::new(0.0, -1.0, 0.0), east()),
        RADIUS,
        range(0.0, NORTH),
        tol,
    )
    .unwrap();
    let on = |u: f64| {
        straight(
            Point2::new(u, 0.0),
            Vector2::new(0.0, 1.0),
            meridian.domain(),
        )
    };
    let seam = Seam {
        along: on(TAU),
        against: on(0.0),
        curve: Arc::new(meridian),
    };
    let (body, face) = capped(
        Arc::new(wall),
        p(RADIUS, 0.0, 0.0),
        p(ring, 0.0, height),
        bottom,
        seam,
        top,
    );
    Belt { body, wall: face }
}

/// The point of the sphere at longitude `u` and latitude `v`, scaled
/// away from the centre by `scale`.
fn on_sphere(u: f64, v: f64, scale: f64) -> Point3 {
    let r = RADIUS * scale;
    p(r * v.cos() * u.cos(), r * v.cos() * u.sin(), r * v.sin())
}

#[test]
fn the_belt_of_the_sphere_is_a_valid_one() {
    let made = belt();
    made.body.validate(Tolerance::default()).unwrap();
    made.body.validate_geometry(Tolerance::default()).unwrap();
}

#[test]
fn a_sphere_belt_is_inside_across_its_seam_and_outside_beyond_its_rims() {
    let made = belt();
    let tol = fine();
    for (u, v) in [
        (1.0, 0.5),
        (5.0, 0.5),
        (0.2, 0.5),
        (TAU - 0.2, 0.5),
        (3.0, 0.9),
    ] {
        assert_eq!(
            locate(&made.body, made.wall, on_sphere(u, v, 1.0), tol),
            PointInFace::Inside,
            "{u} {v}"
        );
    }
    for v in [-0.5, 1.3, FRAC_PI_2, -FRAC_PI_2] {
        assert_eq!(
            locate(&made.body, made.wall, on_sphere(2.0, v, 1.0), tol),
            PointInFace::Outside,
            "{v}"
        );
    }
}

#[test]
fn a_grid_of_the_sphere_belt_is_inside_and_a_grid_beyond_it_is_outside() {
    let made = belt();
    let tol = Tolerance::new(1e-3, 1e-11).unwrap();
    for i in 0..48 {
        let u = (f64::from(i) + 0.5) / 48.0 * TAU;
        for j in 0..20 {
            let v = (f64::from(j) + 0.5) / 20.0 * NORTH;
            assert_eq!(
                locate(&made.body, made.wall, on_sphere(u, v, 1.0), tol),
                PointInFace::Inside,
                "{u} {v}"
            );
        }
        for v in [-0.3, NORTH + 0.3] {
            assert_eq!(
                locate(&made.body, made.wall, on_sphere(u, v, 1.0), tol),
                PointInFace::Outside,
                "{u} {v}"
            );
        }
    }
}

#[test]
fn a_point_off_the_sphere_is_outside_unless_within_the_tolerance() {
    let made = belt();
    let tol = fine();
    for by in [0.1, -0.1] {
        let scale = 1.0 + by / RADIUS;
        assert_eq!(
            locate(&made.body, made.wall, on_sphere(1.0, 0.5, scale), tol),
            PointInFace::Inside,
            "{by}"
        );
    }
    for by in [0.4, -0.4, 3.0] {
        let scale = 1.0 + by / RADIUS;
        assert_eq!(
            locate(&made.body, made.wall, on_sphere(1.0, 0.5, scale), tol),
            PointInFace::Outside,
            "{by}"
        );
    }
}

#[test]
fn a_sphere_seam_has_the_tolerance_across_it_on_both_sides() {
    let made = belt();
    let tol = fine();
    // At latitude 0.5 the parallel has radius `5 cos(0.5)`, and the seam is
    // at that distance times `sin(angle)`.
    let reach = RADIUS * 0.5_f64.cos();
    assert!(is_edge(locate(
        &made.body,
        made.wall,
        on_sphere(0.0, 0.5, 1.0),
        tol
    )));
    for sign in [1.0, -1.0] {
        let at = |d: f64| {
            let angle = (sign * (d / reach).asin()).rem_euclid(TAU);
            on_sphere(angle, 0.5, 1.0)
        };
        assert!(is_edge(locate(&made.body, made.wall, at(0.2499), tol)));
        assert_eq!(
            locate(&made.body, made.wall, at(0.2501), tol),
            PointInFace::Inside
        );
    }
}

#[test]
fn a_sphere_rim_has_the_tolerance_from_it_strictly() {
    let made = belt();
    let tol = fine();
    let at = |d: f64| p(-(RADIUS + d), 0.0, 0.0);
    assert!(is_edge(locate(&made.body, made.wall, at(UNDER), tol)));
    assert_eq!(
        locate(&made.body, made.wall, at(0.25), tol),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made.body, made.wall, at(OVER), tol),
        PointInFace::Outside
    );
    // Along the meridian from the top rim, a distance in space `d` on the
    // sphere is `d / 5` of latitude to within `d^3`.
    let along = |d: f64| on_sphere(PI, NORTH - 2.0 * (d / (2.0 * RADIUS)).asin(), 1.0);
    assert!(is_edge(locate(
        &made.body,
        made.wall,
        along(0.25 - 1e-6),
        tol
    )));
    assert_eq!(
        locate(&made.body, made.wall, along(0.25 + 1e-6), tol),
        PointInFace::Inside
    );
}

#[test]
fn a_sphere_vertex_has_the_tolerance_from_it_strictly() {
    let made = belt();
    let tol = fine();
    let corner = p(RADIUS, 0.0, 0.0);
    let at = |d: f64| p(RADIUS, 0.0, -d);
    assert!(is_vertex(locate(&made.body, made.wall, corner, tol)));
    assert!(is_vertex(locate(&made.body, made.wall, at(UNDER), tol)));
    assert_eq!(
        locate(&made.body, made.wall, at(0.25), tol),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made.body, made.wall, at(OVER), tol),
        PointInFace::Outside
    );
}

#[test]
fn a_pole_or_the_centre_of_a_sphere_is_outside_a_belt_that_does_not_reach_it() {
    let made = belt();
    let tol = fine();
    for at in [
        p(0.0, 0.0, RADIUS),
        p(0.0, 0.0, -RADIUS),
        p(0.0, 0.0, 0.0),
        p(0.1, 0.0, 4.9),
        p(0.0, 0.0, RADIUS * NORTH.sin()),
    ] {
        assert_eq!(
            locate(&made.body, made.wall, at, tol),
            PointInFace::Outside,
            "{at:?}"
        );
    }
}

// --- the torus: a sector of major radius 4 and minor radius 1, 0 to 1.5 turns of angle ---------

const MAJOR: f64 = 4.0;
const MINOR: f64 = 1.0;
const SWEEP: f64 = 1.5;

struct Sector {
    body: Body,
    wall: Handle<Face>,
}

fn sector() -> Sector {
    let tol = Tolerance::default();
    let turn = ParameterRange::FULL_TURN;
    let wall = Torus::new(world(), MAJOR, MINOR, range(0.0, SWEEP), turn, tol).unwrap();
    let (c, s) = (SWEEP.cos(), SWEEP.sin());
    let start = frame(p(MAJOR, 0.0, 0.0), Vector3::new(0.0, -1.0, 0.0), east());
    let end = frame(
        p(MAJOR * c, MAJOR * s, 0.0),
        Vector3::new(-s, c, 0.0),
        Vector3::new(c, s, 0.0),
    );
    let first = rim(
        start,
        MINOR,
        straight(Point2::new(0.0, 0.0), Vector2::new(0.0, 1.0), turn),
    );
    let last = rim(
        end,
        MINOR,
        straight(Point2::new(SWEEP, TAU), Vector2::new(0.0, -1.0), turn),
    );
    let arc = Circle::new(world(), MAJOR + MINOR, range(0.0, SWEEP), tol).unwrap();
    let on = |v: f64| straight(Point2::new(0.0, v), Vector2::new(1.0, 0.0), arc.domain());
    let seam = Seam {
        along: on(0.0),
        against: on(TAU),
        curve: Arc::new(arc),
    };
    let (body, face) = capped(
        Arc::new(wall),
        p(MAJOR + MINOR, 0.0, 0.0),
        p((MAJOR + MINOR) * c, (MAJOR + MINOR) * s, 0.0),
        first,
        seam,
        last,
    );
    Sector { body, wall: face }
}

/// The point of the torus at angle `u` round the axis and `v` round the tube.
fn on_torus(u: f64, v: f64) -> Point3 {
    let rho = MAJOR + MINOR * v.cos();
    p(rho * u.cos(), rho * u.sin(), MINOR * v.sin())
}

#[test]
fn the_sector_of_the_torus_is_a_valid_one() {
    let made = sector();
    made.body.validate(Tolerance::default()).unwrap();
    made.body.validate_geometry(Tolerance::default()).unwrap();
}

#[test]
fn a_torus_sector_is_inside_across_its_seam_and_outside_beyond_its_ends() {
    let made = sector();
    let tol = fine();
    for (u, v) in [
        (0.7, 1.0),
        (0.7, TAU - 1.0),
        (0.7, PI),
        (0.7, 0.3),
        (0.7, -0.3),
        (0.7, TAU - 0.3),
        (0.5, FRAC_PI_2),
    ] {
        assert_eq!(
            locate(&made.body, made.wall, on_torus(u, v), tol),
            PointInFace::Inside,
            "{u} {v}"
        );
    }
    for u in [-0.3, SWEEP + 0.3, -2.0, 3.0] {
        for v in [0.0, 1.0, PI] {
            assert_eq!(
                locate(&made.body, made.wall, on_torus(u, v), tol),
                PointInFace::Outside,
                "{u} {v}"
            );
        }
    }
}

#[test]
fn a_grid_of_the_torus_sector_is_inside_and_a_grid_beyond_it_is_outside() {
    let made = sector();
    let tol = Tolerance::new(1e-3, 1e-11).unwrap();
    for i in 0..30 {
        let u = (f64::from(i) + 0.5) / 30.0 * SWEEP;
        for j in 0..40 {
            let v = (f64::from(j) + 0.5) / 40.0 * TAU;
            assert_eq!(
                locate(&made.body, made.wall, on_torus(u, v), tol),
                PointInFace::Inside,
                "{u} {v}"
            );
        }
    }
    for j in 0..40 {
        let v = (f64::from(j) + 0.5) / 40.0 * TAU;
        for u in [-0.3, SWEEP + 0.3] {
            assert_eq!(
                locate(&made.body, made.wall, on_torus(u, v), tol),
                PointInFace::Outside,
                "{u} {v}"
            );
        }
    }
}

#[test]
fn a_point_off_the_torus_is_outside_unless_within_the_tolerance() {
    let made = sector();
    let tol = fine();
    let moved = |by: f64| {
        let (u, v): (f64, f64) = (0.7, 1.0);
        let rho = MAJOR + (MINOR + by) * v.cos();
        p(rho * u.cos(), rho * u.sin(), (MINOR + by) * v.sin())
    };
    for by in [0.1, -0.1] {
        assert_eq!(
            locate(&made.body, made.wall, moved(by), tol),
            PointInFace::Inside,
            "{by}"
        );
    }
    for by in [0.4, -0.4, 0.9] {
        assert_eq!(
            locate(&made.body, made.wall, moved(by), tol),
            PointInFace::Outside,
            "{by}"
        );
    }
}

#[test]
fn a_torus_seam_round_the_tube_has_the_tolerance_across_it_on_both_sides() {
    let made = sector();
    let tol = fine();
    assert!(is_edge(locate(
        &made.body,
        made.wall,
        on_torus(0.7, 0.0),
        tol
    )));
    for sign in [1.0, -1.0] {
        let at = |d: f64| on_torus(0.7, (sign * 2.0 * (d / 2.0).asin()).rem_euclid(TAU));
        assert!(is_edge(locate(&made.body, made.wall, at(0.2499), tol)));
        assert_eq!(
            locate(&made.body, made.wall, at(0.2501), tol),
            PointInFace::Inside
        );
    }
}

#[test]
fn a_torus_end_has_the_tolerance_from_it_in_space() {
    let made = sector();
    let tol = fine();
    // Round the inner equator of the tube, where the section has radius 3 and
    // the nearest point of the end's circle is in the end's plane: a chord of
    // `6 sin(angle / 2)`.
    let top = PI;
    let chord = |d: f64| 2.0 * (d / 6.0).asin();
    assert!(is_edge(locate(
        &made.body,
        made.wall,
        on_torus(chord(0.2499), top),
        tol
    )));
    assert_eq!(
        locate(&made.body, made.wall, on_torus(chord(0.2501), top), tol),
        PointInFace::Inside
    );
    let at_end = |u: f64| on_torus(SWEEP - u, top);
    assert!(is_edge(locate(
        &made.body,
        made.wall,
        at_end(chord(0.2499)),
        tol
    )));
    assert_eq!(
        locate(&made.body, made.wall, at_end(chord(0.2501)), tol),
        PointInFace::Inside
    );
}

#[test]
fn a_torus_vertex_has_the_tolerance_from_it_strictly_and_wins_over_its_edges() {
    let made = sector();
    let tol = fine();
    let corner = p(MAJOR + MINOR, 0.0, 0.0);
    let at = |d: f64| p(MAJOR + MINOR + d, 0.0, 0.0);
    assert!(is_vertex(locate(&made.body, made.wall, corner, tol)));
    assert!(is_vertex(locate(&made.body, made.wall, at(UNDER), tol)));
    assert_eq!(
        locate(&made.body, made.wall, at(0.25), tol),
        PointInFace::Outside
    );
    assert_eq!(
        locate(&made.body, made.wall, at(OVER), tol),
        PointInFace::Outside
    );
    // Inside the tolerance of the vertex and of both edges at it.
    assert!(is_vertex(locate(
        &made.body,
        made.wall,
        on_torus(0.01, 0.01),
        tol
    )));
}

#[test]
fn a_point_on_the_axis_or_the_centre_circle_of_a_torus_is_outside_not_an_error() {
    let made = sector();
    let tol = fine();
    for at in [
        p(0.0, 0.0, 0.0),
        p(0.0, 0.0, 3.0),
        p(0.1, 0.0, 0.5),
        p(MAJOR * 0.7_f64.cos(), MAJOR * 0.7_f64.sin(), 0.0),
        p(MAJOR, 0.0, 0.0),
        p(MAJOR * 2.0_f64.cos(), MAJOR * 2.0_f64.sin(), 0.0),
    ] {
        assert_eq!(
            locate(&made.body, made.wall, at, tol),
            PointInFace::Outside,
            "{at:?}"
        );
    }
}

#[test]
fn a_cone_sphere_or_torus_face_with_only_a_vertex_has_that_vertex_and_nothing_inside() {
    let tol = fine();
    let turn = ParameterRange::FULL_TURN;
    let default = Tolerance::default();
    let surfaces: [(Arc<dyn Surface + Send + Sync>, Point3, Point3); 3] = [
        (
            Arc::new(Cone::new(world(), 2.0, 0.3, turn, range(0.0, 3.0), default).unwrap()),
            p(2.0, 0.0, 0.0),
            p(0.0, 2.0 + 3.0 * 0.3_f64.tan(), 3.0),
        ),
        (
            Arc::new(Sphere::new(world(), 2.0, turn, range(-1.0, 1.0), default).unwrap()),
            p(2.0 * 1.0_f64.cos(), 0.0, 2.0 * 1.0_f64.sin()),
            p(0.0, 2.0, 0.0),
        ),
        (
            Arc::new(Torus::new(world(), 4.0, 1.0, turn, turn, default).unwrap()),
            p(5.0, 0.0, 0.0),
            p(0.0, 3.0, 0.0),
        ),
    ];
    for (surface, corner, elsewhere) in surfaces {
        let mut body = Body::new(IdSource::new());
        let lone = body.make_vertex_face_shell(corner, surface).unwrap();
        let face = body.loops().get(lone).unwrap().face();
        assert!(is_vertex(locate(&body, face, corner, tol)));
        assert!(is_vertex(locate(
            &body,
            face,
            corner + Vector3::new(0.0, 0.1, 0.0),
            tol
        )));
        assert_eq!(locate(&body, face, elsewhere, tol), PointInFace::Outside);
    }
}

// --- a flat face bounded by an ellipse -------------------------------------------

/// The face in the plane of `at` bounded by one ellipse about its origin.
fn oval_face(at: Frame, x_radius: f64, y_radius: f64) -> (Body, Handle<Face>) {
    let turn = ParameterRange::FULL_TURN;
    let side = range(-2.0 * x_radius, 2.0 * x_radius);
    let across = range(-2.0 * y_radius, 2.0 * y_radius);
    let plane = Plane::new(at, side, across, Tolerance::default()).unwrap();
    let plane: Arc<dyn Surface + Send + Sync> = Arc::new(plane);
    let curve = Ellipse::new(at, x_radius, y_radius, turn, Tolerance::default()).unwrap();
    let pcurve: Pcurve = Arc::new(
        Ellipse2::new(
            Point2::new(0.0, 0.0),
            Vector2::new(x_radius, 0.0),
            Vector2::new(0.0, y_radius),
            turn,
            Tolerance::default(),
        )
        .unwrap(),
    );
    let mut body = Body::new(IdSource::new());
    let start = curve.evaluate(0.0).unwrap();
    let bound = body
        .make_vertex_face_shell(start, Arc::clone(&plane))
        .unwrap();
    let face = body.loops().get(bound).unwrap().face();
    let lone = Corner::LoneVertex(bound);
    let geometry = EdgeGeometry {
        curve: Arc::new(curve),
        along: Arc::clone(&pcurve),
        against: pcurve,
    };
    let other = FaceGeometry {
        surface: plane,
        pcurves: Vec::new(),
    };
    body.make_edge_face(lone, lone, geometry, Some(other))
        .unwrap();
    (body, face)
}

/// On the longer axis of an ellipse, between the centres of curvature of its
/// ends, two places of it are as near.
#[test]
fn a_point_with_two_places_of_an_elliptic_edge_as_near_is_placed() {
    for (long, short) in [(5.0, 3.0), (5.0, 0.3)] {
        for lengthways in [false, true] {
            let (a, b) = if lengthways {
                (long, short)
            } else {
                (short, long)
            };
            let (body, face) = oval_face(world(), a, b);
            let on_axis = |t: f64, z: f64| {
                if lengthways {
                    p(t, 0.0, z)
                } else {
                    p(0.0, t, z)
                }
            };
            for t in [0.0, 1.0, -3.0] {
                // As far from the edge as this, at both places.
                let gap = short * (1.0 - t * t / (long * long - short * short)).sqrt();
                let flat = locate(&body, face, on_axis(t, 0.0), fine());
                if gap < 0.25 {
                    assert!(is_edge(flat), "{a} {b} {t}: {flat:?}");
                } else {
                    assert_eq!(flat, PointInFace::Inside, "{a} {b} {t}");
                }
                let over = locate(&body, face, on_axis(t, 1.0), fine());
                assert_eq!(over, PointInFace::Outside, "{a} {b} {t}");
            }
        }
    }
}
