//! A point level with a corner where two p-curves do not quite meet in
//! `(u, v)`, as `validate_geometry` allows, through the public API.

use geometry::{
    Circle, Curve, Cylinder, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface,
    Torus, Vector2, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsSurface};
use rcad_kernel::{PointInFace, locate_in_face};
use std::f64::consts::TAU;
use std::sync::Arc;
use test_bodies::{BlindHole, block_with_blind_hole, cylinder, half_cylinder, world};
use topology::{
    Body, CollapsedSideMarker, Corner, EdgeGeometry, Face, HalfEdge, Handle, IdSource, LoopBoundary,
};

type Shared = Arc<dyn Surface + Send + Sync>;

const TOLERANCE: f64 = 0.25;

fn fine() -> Tolerance {
    Tolerance::new(TOLERANCE, 1e-11).unwrap()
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

fn plane_at(body: &Body, z: f64) -> Handle<Face> {
    let level = |face: &Face| {
        let plane = face.surface().as_any().downcast_ref::<Plane>()?;
        let frame = plane.frame();
        (frame.z_axis().z.abs() > 0.5).then_some(frame.origin().z)
    };
    body.faces()
        .iter()
        .find(|(_, face)| level(face) == Some(z))
        .expect("a horizontal face")
        .0
}

fn halfedges_of(body: &Body, face: Handle<Face>) -> Vec<Handle<HalfEdge>> {
    let face = body.faces().get(face).unwrap();
    let mut found = Vec::new();
    for bound in std::iter::once(face.outer_loop()).chain(face.inner_loops().iter().copied()) {
        let LoopBoundary::HalfEdges(first) = body.loops().get(bound).unwrap().boundary() else {
            continue;
        };
        let mut at = first;
        loop {
            found.push(at);
            at = body.halfedges().get(at).unwrap().next();
            if at == first {
                break;
            }
        }
    }
    found
}

/// Both ends of the span from `a` to `b`, its middle, and the numbers just
/// under and just over each end.
fn around(a: f64, b: f64) -> [f64; 7] {
    let (low, high) = (a.min(b), a.max(b));
    [
        low.next_down(),
        low,
        low.next_up(),
        0.5 * (low + high),
        high.next_down(),
        high,
        high.next_up(),
    ]
}

/// The `v` at which a p-curve of the face starts or ends, and the numbers
/// beside each.
fn corner_levels(body: &Body, face: Handle<Face>) -> Vec<f64> {
    let mut levels = Vec::new();
    for handle in halfedges_of(body, face) {
        let pcurve = body.halfedges().get(handle).unwrap().pcurve().unwrap();
        let domain = pcurve.domain();
        let ends = [domain.start(), domain.end()].map(|t| pcurve.evaluate(t).unwrap().v);
        levels.extend(ends.into_iter().flat_map(|v| around(v, v)));
    }
    levels
}

/// Asks about points level with every corner of a flat face, across the whole
/// width of its plane, and checks those clear of the boundary against `within`.
/// Returns how many were inside and outside.
fn sweep(body: &Body, face: Handle<Face>, within: impl Fn(Point3) -> bool) -> (u32, u32) {
    let surface = body.faces().get(face).unwrap().surface();
    let u = surface.u_domain();
    let (mut inside, mut outside) = (0, 0);
    for v in corner_levels(body, face) {
        for i in 0..=32 {
            let at = u.start() + u.length() * f64::from(i) / 32.0;
            let at = surface.evaluate(at, v).unwrap();
            let expected = if within(at) {
                PointInFace::Inside
            } else {
                PointInFace::Outside
            };
            let found = locate(body, face, at, Tolerance::default());
            if !matches!(found, PointInFace::Inside | PointInFace::Outside) {
                continue;
            }
            assert_eq!(found, expected, "{at:?}");
            if expected == PointInFace::Inside {
                inside += 1;
            } else {
                outside += 1;
            }
        }
    }
    (inside, outside)
}

// --- the bodies of test support ----------------------------------------------

#[test]
fn a_point_beside_a_half_disc_level_with_its_chord_is_outside() {
    let tol = Tolerance::default();
    let body = half_cylinder(1.0, 1.0, &world(), tol).unwrap().body;
    let (base, top) = (plane_at(&body, 0.0), plane_at(&body, 1.0));
    for x in [-2.0, -1.5, -1.001, -1.00002, 1.00002, 1.001, 1.5, 2.0] {
        for y in [0.0, 1e-17, 1e-16, 1.3e-16, -1e-17, -1e-16, -1.3e-16] {
            for (face, z) in [(base, 0.0), (top, 1.0)] {
                assert_eq!(
                    locate(&body, face, p(x, y, z), tol),
                    PointInFace::Outside,
                    "{x} {y} {z}"
                );
            }
        }
    }
    let body = half_cylinder(4.0, 8.0, &world(), tol).unwrap().body;
    let top = plane_at(&body, 8.0);
    assert_eq!(
        locate(&body, top, p(-8.0, 0.0, 8.0), tol),
        PointInFace::Outside
    );
}

#[test]
fn half_discs_of_any_size_are_right_level_with_their_corners() {
    for r in [0.01, 0.3, 1.0, 3.0, 4.0, 30.0] {
        let body = half_cylinder(r, 2.0, &world(), Tolerance::default())
            .unwrap()
            .body;
        for z in [0.0, 2.0] {
            let within = |at: Point3| at.x.hypot(at.y) < r && at.y > 0.0;
            let (_, outside) = sweep(&body, plane_at(&body, z), within);
            assert!(outside > 50, "{r} {z}: {outside}");
        }
    }
}

#[test]
fn a_disc_is_right_level_with_the_corner_of_its_one_edge() {
    for r in [0.01, 0.3, 1.0, 3.0, 4.0, 30.0] {
        let body = cylinder(r, 2.0, &world(), Tolerance::default())
            .unwrap()
            .body;
        for z in [0.0, 2.0] {
            let (inside, outside) = sweep(&body, plane_at(&body, z), |at| at.x.hypot(at.y) < r);
            assert!(inside > 100 && outside > 100, "{r} {z}: {inside} {outside}");
        }
    }
}

#[test]
fn a_face_with_a_round_hole_is_right_level_with_the_corner_of_the_hole() {
    for (radius, centre) in [(2.0, [4.0, 2.25]), (1.0, [5.0, 3.0]), (2.5, [3.0, 3.0])] {
        let hole = BlindHole {
            centre,
            radius,
            depth: 1.0,
        };
        let size = [10.0, 6.0, 4.0];
        let made = block_with_blind_hole(size, hole, &world(), Tolerance::default()).unwrap();
        let within = |at: Point3| {
            (0.0..10.0).contains(&at.x)
                && (0.0..6.0).contains(&at.y)
                && (at.x - centre[0]).hypot(at.y - centre[1]) > radius
        };
        let (inside, outside) = sweep(&made.body, plane_at(&made.body, 4.0), within);
        assert!(inside > 50 && outside > 50, "{inside} {outside}");
    }
}

// --- a rectangle with a gap of a chosen size -----------------------------------

/// Where the p-curve of an edge starts and ends.
type Ends = [[f64; 2]; 2];

/// The p-curve that runs over `domain` between the two ends.
fn between([a, b]: Ends, domain: ParameterRange) -> Arc<Line2> {
    let length = domain.length();
    let velocity = Vector2::new((b[0] - a[0]) / length, (b[1] - a[1]) / length);
    let origin = Point2::new(
        a[0] - velocity.u * domain.start(),
        a[1] - velocity.v * domain.start(),
    );
    Arc::new(Line2::new(origin, velocity, domain).unwrap())
}

/// The two faces back to back on `surface` whose one loop goes through
/// `corners`, along the edges in turn. The first runs along every edge and the
/// second against it.
fn two_sided(
    surface: Shared,
    corners: &[Point3],
    mut edges: Vec<EdgeGeometry>,
) -> (Body, [Handle<Face>; 2]) {
    let closing = edges.pop().unwrap();
    let mut body = Body::new(IdSource::new());
    let bound = body.make_vertex_face_shell(corners[0], surface).unwrap();
    // It encloses nothing, which a solid may not (S9).
    body.set_kind(topology::BodyKind::Sheet);
    let back = body.loops().get(bound).unwrap().face();
    let mut at = Corner::LoneVertex(bound);
    let mut first = None;
    for (&corner, edge) in corners[1..].iter().zip(edges) {
        let made = body.make_edge_vertex(at, corner, edge).unwrap();
        first.get_or_insert(made);
        at = Corner::Before(body.halfedges().get(made).unwrap().twin());
    }
    let start = Corner::Before(first.unwrap());
    let last = body.make_edge_face(at, start, closing, None).unwrap();
    let bound = body.halfedges().get(last).unwrap().parent_loop().unwrap();
    let front = body.loops().get(bound).unwrap().face();
    body.set_face_sense(back, false).unwrap();
    (body, [front, back])
}

/// A surface with a rectangle of `(u, v)` on it, 8 high.
struct Sheet {
    surface: Shared,
    /// The `u` of the two upright sides.
    sides: [f64; 2],
    inside: [f64; 3],
    outside: [f64; 2],
    /// The curve between two corners at one `v`.
    level: fn([f64; 2], [f64; 2]) -> EdgeCurve,
}

type EdgeCurve = Arc<dyn Curve + Send + Sync>;

fn flat() -> Sheet {
    let plane = Plane::new(world(), range(-16.0, 16.0), range(-16.0, 16.0), fine()).unwrap();
    Sheet {
        surface: Arc::new(plane),
        sides: [0.0, 8.0],
        inside: [1.0, 4.0, 7.0],
        outside: [-1.0, 9.0],
        level: |a, b| {
            let ends = [a, b].map(|[u, v]| p(u, v, 0.0));
            Arc::new(Line::between(ends[0], ends[1], fine()).unwrap())
        },
    }
}

/// A window of a whole turn of a cylinder of radius 2.
fn wall() -> Sheet {
    let turn = ParameterRange::FULL_TURN;
    Sheet {
        surface: Arc::new(Cylinder::new(world(), 2.0, turn, range(-1.0, 9.0), fine()).unwrap()),
        sides: [1.0, 3.0],
        inside: [1.5, 2.0, 2.5],
        outside: [0.5, 3.5],
        level: |a, b| {
            let way = (b[0] - a[0]).signum();
            let frame = Frame::new(
                p(0.0, 0.0, a[1]),
                Vector3::new(0.0, 0.0, way),
                Vector3::new(a[0].cos(), a[0].sin(), 0.0),
                fine(),
            );
            let sweep = range(0.0, (b[0] - a[0]).abs());
            Arc::new(Circle::new(frame.unwrap(), 2.0, sweep, fine()).unwrap())
        },
    }
}

impl Sheet {
    /// The rectangle, each upright side in two edges that meet at `v = 4`. On
    /// the side `at`, the p-curve of the lower edge stops `gap` under there, or
    /// over it if `gap` is negative.
    fn with_gap(&self, at: usize, gap: f64) -> (Body, [Handle<Face>; 2]) {
        let [left, right] = self.sides;
        let stop = [0, 1].map(|side| if side == at { 4.0 - gap } else { 4.0 });
        let corners = [
            [left, 0.0],
            [right, 0.0],
            [right, 4.0],
            [right, 8.0],
            [left, 8.0],
            [left, 4.0],
        ];
        let points = corners.map(|[u, v]| self.surface.evaluate(u, v).unwrap());
        let mut ends: Vec<Ends> = (0..6).map(|i| [corners[i], corners[(i + 1) % 6]]).collect();
        ends[1][1] = [right, stop[1]];
        ends[5][0] = [left, stop[0]];
        let edges = ends.into_iter().enumerate().map(|(i, ends)| {
            let curve: EdgeCurve = if i % 3 == 0 {
                (self.level)(corners[i], corners[i + 1])
            } else {
                Arc::new(Line::between(points[i], points[(i + 1) % 6], fine()).unwrap())
            };
            let pcurve = between(ends, curve.domain());
            EdgeGeometry {
                curve,
                along: pcurve.clone(),
                against: pcurve,
            }
        });
        two_sided(self.surface.clone(), &points, edges.collect())
    }
}

/// A gap a little under the tolerance, one that 4 less it still holds exactly.
const UNDER: f64 = TOLERANCE - 4.0 * f64::EPSILON;
const OVER: f64 = TOLERANCE + 4.0 * f64::EPSILON;

fn assert_right_across_the_gap(sheet: &Sheet, gap: f64, valid: bool) {
    for (side, gap) in [(0, gap), (0, -gap), (1, gap), (1, -gap)] {
        let (body, faces) = sheet.with_gap(side, gap);
        assert_eq!(body.validate(fine()), Ok(()));
        let checked = body.validate_geometry(fine());
        assert_eq!(checked.is_ok(), valid, "{side} {gap} {checked:?}");
        for face in faces {
            for v in around(4.0 - gap, 4.0) {
                let place = |u| {
                    let at = sheet.surface.evaluate(u, v).unwrap();
                    locate(&body, face, at, fine())
                };
                for u in sheet.inside {
                    assert_eq!(place(u), PointInFace::Inside, "{side} {gap} {u} {v}");
                }
                for u in sheet.outside {
                    assert_eq!(place(u), PointInFace::Outside, "{side} {gap} {u} {v}");
                }
            }
        }
    }
}

#[test]
fn a_gap_that_the_geometric_check_allows_does_not_change_the_answer() {
    for sheet in [flat(), wall()] {
        for gap in [0.0, 4.0 * f64::EPSILON, 1e-9, 0.125, UNDER] {
            assert_right_across_the_gap(&sheet, gap, true);
        }
    }
}

#[test]
fn a_gap_that_the_geometric_check_refuses_does_not_change_the_answer_either() {
    for sheet in [flat(), wall()] {
        for gap in [OVER, 0.5, 2.0] {
            assert_right_across_the_gap(&sheet, gap, false);
        }
    }
}

#[test]
fn a_corner_with_a_gap_has_the_tolerance_from_it_strictly() {
    let gaps = [4.0 * f64::EPSILON, 0.125, UNDER];
    for gap in gaps.into_iter().flat_map(|gap| [gap, -gap]) {
        let (body, faces) = flat().with_gap(1, gap);
        for face in faces {
            let (right, left) = (8.0 + TOLERANCE, 8.0 - TOLERANCE);
            for x in [right.next_down(), left.next_up()] {
                let found = locate(&body, face, p(x, 4.0, 0.0), fine());
                assert!(matches!(found, PointInFace::OnVertex(_)), "{gap} {x}");
            }
            for (x, clear) in [
                (right, PointInFace::Outside),
                (right.next_up(), PointInFace::Outside),
                (left, PointInFace::Inside),
                (left.next_down(), PointInFace::Inside),
            ] {
                let found = locate(&body, face, p(x, 4.0, 0.0), fine());
                assert_eq!(found, clear, "{gap} {x}");
            }
        }
    }
}

// --- loops that wind round the surface --------------------------------------------

/// Two loops that each go once round the tube of a torus have no corner where
/// they come back to `v = 0` from `v = 2 pi`. `validate_geometry` wants a seam
/// there, but the band between them is still found.
#[test]
fn a_band_between_two_loops_round_a_tube_is_inside() {
    let turn = ParameterRange::FULL_TURN;
    let torus = Torus::new(world(), 4.0, 1.0, turn, turn, fine()).unwrap();
    let on = |u: f64, v: f64| torus.evaluate(u, v).unwrap();
    let ring = |u: f64| {
        let frame = Frame::new(
            p(4.0 * u.cos(), 4.0 * u.sin(), 0.0),
            Vector3::new(u.sin(), -u.cos(), 0.0),
            Vector3::new(u.cos(), u.sin(), 0.0),
            fine(),
        );
        let pcurve = between([[u, 0.0], [u, TAU]], turn);
        EdgeGeometry {
            curve: Arc::new(Circle::new(frame.unwrap(), 1.0, turn, fine()).unwrap()),
            along: pcurve.clone(),
            against: pcurve,
        }
    };
    let mut body = Body::new(IdSource::new());
    let bound = body
        .make_vertex_face_shell(on(1.0, 0.0), Arc::new(torus))
        .unwrap();
    let face = body.loops().get(bound).unwrap().face();
    let lone = Corner::LoneVertex(bound);
    let first = body.make_edge_face(lone, lone, ring(1.0), None).unwrap();
    let back = body.halfedges().get(first).unwrap().twin();
    let chord = Line::between(on(1.0, 0.0), on(3.0, 0.0), fine()).unwrap();
    let pcurve = between([[1.0, 0.0], [3.0, 0.0]], chord.domain());
    let link = EdgeGeometry {
        curve: Arc::new(chord),
        along: pcurve.clone(),
        against: pcurve,
    };
    let link = body
        .make_edge_vertex(Corner::Before(back), on(3.0, 0.0), link)
        .unwrap();
    let lone = Corner::LoneVertex(body.kill_edge_make_hole(link).unwrap());
    body.make_edge_face(lone, lone, ring(3.0), None).unwrap();
    assert!(body.validate_geometry(fine()).is_err());
    assert_eq!(body.faces().get(face).unwrap().inner_loops().len(), 1);
    for v in [0.5, 1.0, 3.0, 6.0] {
        assert_eq!(locate(&body, face, on(2.0, v), fine()), PointInFace::Inside);
        for u in [0.5, 3.5, 5.0] {
            assert_eq!(
                locate(&body, face, on(u, v), fine()),
                PointInFace::Outside,
                "{u} {v}"
            );
        }
    }
}

// --- a side collapsed at constant u ------------------------------------------------

/// The two sides of the triangle `(40, 0) (0, 40) (0, 0)` cut down to `v` from
/// `low` to `1 - low`. The side `u = 1` of its surface is collapsed to the
/// origin, and the path of the marker there is run from its end if `turned`.
fn fan(low: f64, turned: bool) -> (NurbsSurface, Body, [Handle<Face>; 2]) {
    let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let apex = p(0.0, 0.0, 0.0);
    let net = vec![p(40.0, 0.0, 0.0), p(0.0, 40.0, 0.0), apex, apex];
    let surface = NurbsSurface::new(knots(), knots(), net, vec![1.0; 4]).unwrap();
    let high = 1.0 - low;
    let points = [(0.0, low), (1.0, low), (0.0, high)].map(|(u, v)| surface.evaluate(u, v));
    let points = points.map(Result::unwrap);
    let ends = [
        [[0.0, low], [1.0, low]],
        [[1.0, high], [0.0, high]],
        [[0.0, high], [0.0, low]],
    ];
    let edges = ends.into_iter().enumerate().map(|(i, ends)| {
        let line = Line::between(points[i], points[(i + 1) % 3], fine()).unwrap();
        let pcurve = between(ends, line.domain());
        EdgeGeometry {
            curve: Arc::new(line),
            along: pcurve.clone(),
            against: pcurve,
        }
    });
    let shared = Arc::new(surface.clone());
    let (mut body, faces) = two_sided(shared, &points, edges.collect());
    for (face, [from, to]) in faces.into_iter().zip([[low, high], [high, low]]) {
        let from_apex = halfedges_of(&body, face).into_iter().find(|&h| {
            let origin = body.halfedges().get(h).unwrap().origin();
            body.vertices().get(origin).unwrap().position() == apex
        });
        let mut path = [[1.0, from], [1.0, to]];
        if turned {
            path.reverse();
        }
        let marker = CollapsedSideMarker::new(between(path, range(0.0, 1.0)), turned);
        body.set_collapsed_side(from_apex.unwrap(), marker).unwrap();
    }
    (surface, body, faces)
}

#[test]
fn a_face_with_a_side_collapsed_at_constant_u_is_inside_between_its_two_edges() {
    // The path along the collapsed side is under, at and over half the domain.
    for low in [0.375, 0.25_f64.next_up(), 0.25, 0.25_f64.next_down(), 0.125] {
        for turned in [false, true] {
            let (surface, body, faces) = fan(low, turned);
            assert_eq!(body.validate_geometry(fine()), Ok(()));
            for face in faces {
                let place = |u, v| locate(&body, face, surface.evaluate(u, v).unwrap(), fine());
                for u in [0.1, 0.5, 0.9] {
                    assert_eq!(place(u, 0.5), PointInFace::Inside, "{low} {turned} {u}");
                    for v in [0.0, 1.0] {
                        assert_eq!(place(u, v), PointInFace::Outside, "{low} {turned} {u} {v}");
                    }
                }
            }
        }
    }
}
