//! S9: `Body::signed_shell_volume`, and `Body::validate_geometry` on a solid
//! that is inside out, through the public API only. Written before the code.

use crate::collapsed_bodies::{self, clamped, line2, sound_bodies, spline_sphere, tol, twin};
use geometry::{
    BoundingBox, Circle, Circle2, Curve, Frame, GeometryError, Line, ParameterRange, Plane, Point2,
    Point3, RigidTransform, Surface, SurfaceDerivatives, Torus, Vector2, Vector3, Winding,
};
use nurbs::{KnotVector, NurbsSurface};
use rcad_topology::{
    Body, BodyKind, Corner, EdgeGeometry, FaceGeometry, Fault, GeometricError, Handle, IdSource,
    Measure, MeasureError, MisfitKind, Shell, TopologyError,
};
use std::any::Any;
use std::f64::consts::{PI, TAU};
use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use test_bodies::{BlindHole, block, block_with_blind_hole, cylinder, half_cylinder, world};

pub type Shape = Arc<dyn Surface + Send + Sync>;

const X: Vector3 = Vector3::new(1.0, 0.0, 0.0);
const Y: Vector3 = Vector3::new(0.0, 1.0, 0.0);
const Z: Vector3 = Vector3::new(0.0, 0.0, 1.0);

pub fn shells(body: &Body) -> Vec<Handle<Shell>> {
    body.shells().iter().map(|(shell, _)| shell).collect()
}

/// Of a body with one shell.
pub fn signed_volume(body: &Body) -> Result<Measure, MeasureError> {
    let all = shells(body);
    assert_eq!(all.len(), 1);
    body.signed_shell_volume(all[0])
}

/// The one shell that `validate_geometry` calls inside out, and its volume.
fn inside_out(body: &Body) -> (Handle<Shell>, Measure) {
    match body.validate_geometry(tol()) {
        Err(GeometricError::ShellInsideOut { shell, volume, .. }) => (shell, volume),
        other => panic!("{other:?}"),
    }
}

/// Tilted, 1 mm and about 900 mm and 900 m from the origin of the model.
pub fn placements() -> Vec<Frame> {
    let tilted = |x, y, z| {
        let origin = Point3::new(x, y, z);
        let (normal, x) = (Vector3::new(1.0, 2.0, 2.0), Vector3::new(2.0, 1.0, -2.0));
        Frame::new(origin, normal, x, tol()).unwrap()
    };
    vec![
        world(),
        tilted(1.0, 0.0, 0.0),
        tilted(700.0, -500.0, 300.0),
        tilted(-700_000.0, 500_000.0, 300_000.0),
    ]
}

/// The bulge of `z = 1` over the unit square, 0 all along its sides: the inner
/// control heights of a Bézier patch of this degree are 1.
pub fn bulge(degree: usize) -> impl Fn(usize, usize) -> f64 {
    let inner = 1..degree;
    move |i, j| f64::from(u8::from(inner.contains(&i) && inner.contains(&j)))
}

/// Over the unit square, at the height `at` times a bulge. The integral of the
/// height is the mean of the control heights.
pub fn patch(degree: usize, at: f64) -> Shape {
    let knots = clamped(degree, &[]);
    let bulge = bulge(degree);
    let along = |i: usize| i as f64 / degree as f64;
    let net = (0..=degree).flat_map(|i| (0..=degree).map(move |j| (i, j)));
    let net: Vec<_> = net
        .map(|(i, j)| Point3::new(along(i), along(j), at * bulge(i, j)))
        .collect();
    let weights = vec![1.0; net.len()];
    Arc::new(NurbsSurface::new(knots.clone(), knots, net, weights).unwrap())
}

/// The solid over the unit square between `under`, whose face looks down, and
/// `over`, both flat on the square's sides.
pub fn between(under: Shape, over: Shape) -> Body {
    between_on([1.0, 1.0], under, over)
}

/// The same over a rectangle of this size.
pub fn between_on(size: [f64; 2], under: Shape, over: Shape) -> Body {
    let corners = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
    let point = |i: usize| {
        let [x, y] = corners[i % 4];
        Point3::new(x * size[0], y * size[1], 0.0)
    };
    let side = |i: usize| {
        let (a, b) = (corners[i], corners[(i + 1) % 4]);
        let curve = Line::between(point(i), point(i + 1), tol()).unwrap();
        let long = curve.domain().length();
        let on = line2(
            a,
            [(b[0] - a[0]) / long, (b[1] - a[1]) / long],
            curve.domain(),
        );
        EdgeGeometry {
            curve: Arc::new(curve),
            along: on.clone(),
            against: on,
        }
    };
    let mut body = Body::new(IdSource::new());
    let lone = body.make_vertex_face_shell(point(0), under).unwrap();
    let mut last = Corner::LoneVertex(lone);
    let mut first = None;
    for i in 0..3 {
        let made = body.make_edge_vertex(last, point(i + 1), side(i)).unwrap();
        first = first.or(Some(made));
        last = Corner::Before(twin(&body, made));
    }
    let over = FaceGeometry {
        surface: over,
        pcurves: (0..3).map(|i| side(i).along).collect(),
    };
    let first = Corner::Before(first.unwrap());
    let made = body.make_edge_face(last, first, side(3), Some(over));
    let under = collapsed_bodies::face(&body, twin(&body, made.unwrap()));
    body.set_face_sense(under, false).unwrap();
    body
}

/// Two spline faces `thick` apart over a dome `tall` high, and the volume.
pub fn lens(tall: f64, thick: f64) -> (Body, f64) {
    const DEGREE: usize = 9;
    let body = between(patch(DEGREE, tall), patch(DEGREE, tall + thick));
    let inner = (DEGREE - 1).pow(2) as f64 / (DEGREE + 1).pow(2) as f64;
    (body, (tall + thick - tall) * inner)
}

/// Half a ring of tube radius 1 bent along a circle of radius 3, closed by two
/// discs.
fn half_ring() -> Body {
    let half = ParameterRange::new(0.0, PI).unwrap();
    let turn = ParameterRange::FULL_TURN;
    let torus = Torus::new(world(), 3.0, 1.0, half, turn, tol()).unwrap();
    let disc = |start: bool| {
        let side = if start { 1.0 } else { -1.0 };
        let centre = Point3::new(3.0 * side, 0.0, 0.0);
        let frame = Frame::new(centre, Y * -1.0, X * side, tol()).unwrap();
        let circle = Circle::new(frame, 1.0, turn, tol()).unwrap();
        let reach = ParameterRange::new(-2.0, 2.0).unwrap();
        let plane = Plane::new(frame, reach, reach, tol()).unwrap();
        let on_disc = Circle2::new(
            Point2::new(0.0, 0.0),
            Vector2::new(1.0, 0.0),
            Winding::CounterClockwise,
            turn,
        );
        // The frame's third axis is `+z` at the start and `-z` at the end.
        let on_side = if start {
            line2([0.0, 0.0], [0.0, 1.0], turn)
        } else {
            line2([PI, TAU], [0.0, -1.0], turn)
        };
        let rim = EdgeGeometry {
            curve: Arc::new(circle),
            along: Arc::new(on_disc.unwrap()),
            against: on_side,
        };
        let face = FaceGeometry {
            surface: Arc::new(plane),
            pcurves: Vec::new(),
        };
        (face, rim)
    };
    let seam = Circle::new(world(), 4.0, half, tol()).unwrap();
    let ends = [half.start(), half.end()].map(|u| seam.evaluate(u).unwrap());
    let seam = EdgeGeometry {
        curve: Arc::new(seam),
        along: line2([0.0, 0.0], [1.0, 0.0], half),
        against: line2([0.0, TAU], [1.0, 0.0], half),
    };
    let mut body = Body::new(IdSource::new());
    let lone = body
        .make_vertex_face_shell(ends[0], Arc::new(torus))
        .unwrap();
    let lone = Corner::LoneVertex(lone);
    let (face, rim) = disc(true);
    let start = body.make_edge_face(lone, lone, rim, Some(face)).unwrap();
    let on_side = Corner::Before(twin(&body, start));
    let along = body.make_edge_vertex(on_side, ends[1], seam).unwrap();
    let at_end = Corner::Before(twin(&body, along));
    let (face, rim) = disc(false);
    body.make_edge_face(at_end, at_end, rim, Some(face))
        .unwrap();
    body
}

/// Every kind of face that a test body has: planes, cylinders, cones, spheres,
/// a torus and splines. With the volume of each in closed form.
fn solids() -> Vec<(String, Body, f64)> {
    let t = tol();
    let mut all = Vec::new();
    for (i, frame) in placements().iter().enumerate() {
        let hole = BlindHole {
            centre: [5.0, 6.0],
            radius: 1.5,
            depth: 2.0,
        };
        // Three quarters of the block, so that its rim counts for much.
        let cup = BlindHole {
            centre: [5.0, 5.0],
            radius: 4.9,
            depth: 5.9,
        };
        for (name, made) in [
            ("block", block([3.0, 4.0, 5.0], frame, t)),
            ("cylinder", cylinder(2.0, 7.0, frame, t)),
            ("half cylinder", half_cylinder(2.0, 7.0, frame, t)),
            (
                "block with a blind hole",
                block_with_blind_hole([10.0, 12.0, 6.0], hole, frame, t),
            ),
            (
                "cup",
                block_with_blind_hole([10.0, 10.0, 6.0], cup, frame, t),
            ),
        ] {
            let made = made.unwrap();
            all.push((format!("{name} at {i}"), made.body, made.facts.volume));
        }
        let ball = 4.0 * PI / 3.0;
        // In the order of `sound_bodies`: three cones of radius 3 and height 4,
        // a sphere of radius 1 and two halves of one.
        let volumes = [
            12.0 * PI,
            12.0 * PI,
            12.0 * PI,
            ball,
            ball / 2.0,
            ball / 2.0,
        ];
        let marked = sound_bodies().into_iter().zip(volumes);
        let marked = marked.map(|((name, body), volume)| (name, body, volume));
        let (dome, under_dome) = lens(2.0, 0.5);
        let others = [
            ("spline sphere", spline_sphere(), ball),
            ("half ring", half_ring(), 3.0 * PI * PI),
            ("two splines", dome, under_dome),
        ];
        let go = RigidTransform::new(*frame);
        for (name, mut body, volume) in marked.chain(others) {
            body.transform(&go, t).unwrap();
            all.push((format!("{name} at {i}"), body, volume));
        }
    }
    all
}

#[test]
fn a_solid_passes_and_the_same_solid_inside_out_does_not() {
    for (name, mut body, volume) in solids() {
        assert_eq!(body.validate_geometry(tol()), Ok(()), "{name}");
        let outward = signed_volume(&body).unwrap();
        assert!(
            (outward.value() - volume).abs() <= outward.error(),
            "{name}"
        );

        body.invert().unwrap();
        assert_eq!(body.validate(tol()), Ok(()), "{name}");
        let (shell, inward) = inside_out(&body);
        assert_eq!(shells(&body), [shell], "{name}");
        assert_eq!(signed_volume(&body), Ok(inward), "{name}");
        assert!((inward.value() + volume).abs() <= inward.error(), "{name}");

        body.invert().unwrap();
        assert_eq!(body.validate_geometry(tol()), Ok(()), "{name}");
    }
}

#[test]
fn a_volume_is_measured_to_an_eighth_of_itself() {
    for (name, body, volume) in solids() {
        let measured = signed_volume(&body).unwrap();
        assert!(measured.error() <= measured.value() / 8.0, "{name}");
        assert!(measured.value() >= volume * 0.875, "{name}");
    }
}

/// A block of side `size` at `at` on each axis.
fn cube(at: f64, size: f64, ids: &IdSource) -> Body {
    let corner = Point3::new(at, at, at);
    let frame = Frame::new(corner, Z, X, tol()).unwrap();
    let made = block([size; 3], &frame, tol()).unwrap().body;
    let mut body = Body::new(ids.clone());
    body.copy_from_with_new_ids(&made).unwrap();
    body
}

/// Two cubes in one body, each turned inside out if asked, and their shells.
fn pair(cubes: [(f64, f64, bool); 2]) -> (Body, [Handle<Shell>; 2]) {
    let ids = IdSource::new();
    let mut both = Body::new(ids.clone());
    for (at, size, turned) in cubes {
        let mut one = cube(at, size, &ids);
        if turned {
            one.invert().unwrap();
        }
        both.copy_from(&one).unwrap();
    }
    let shells = shells(&both).try_into().unwrap();
    (both, shells)
}

fn assert_volume(body: &Body, shell: Handle<Shell>, expected: f64) {
    let measured = body.signed_shell_volume(shell).unwrap();
    let off = (measured.value() - expected).abs();
    assert!(off <= measured.error(), "off by {off}, {measured:?}");
}

// Until voids are modelled (V1) every shell counts as an outer one. So a cavity
// is a fault here, and a cube inside another, facing out, is not.
#[test]
fn a_box_in_a_box_is_judged_shell_by_shell() {
    for (outer, inner) in [(false, false), (false, true), (true, false), (true, true)] {
        let (body, found) = pair([(0.0, 10.0, outer), (3.0, 4.0, inner)]);
        let sign = |turned| if turned { -1.0 } else { 1.0 };
        assert_volume(&body, found[0], sign(outer) * 1000.0);
        assert_volume(&body, found[1], sign(inner) * 64.0);
        let expected = match (outer, inner) {
            (false, false) => None,
            (false, true) => Some(found[1]),
            (true, _) => Some(found[0]),
        };
        match expected {
            None => assert_eq!(body.validate_geometry(tol()), Ok(())),
            Some(shell) => assert_eq!(inside_out(&body).0, shell),
        }
    }
}

#[test]
fn a_cavity_is_found_though_the_whole_volume_is_positive() {
    let (body, [_, cavity]) = pair([(0.0, 10.0, false), (3.0, 4.0, true)]);
    let whole = body.volume(&Default::default()).unwrap();
    assert!((whole.value() - 936.0).abs() <= whole.error());
    let (shell, volume) = inside_out(&body);
    assert_eq!(shell, cavity);
    assert!((volume.value() + 64.0).abs() <= volume.error());
}

#[test]
fn of_two_separate_shells_the_one_that_is_turned_is_named() {
    for turned in 0..2 {
        let (body, found) = pair([(0.0, 2.0, turned == 0), (5.0, 2.0, turned == 1)]);
        assert_eq!(inside_out(&body).0, found[turned]);
    }
    let (body, found) = pair([(0.0, 2.0, true), (5.0, 2.0, true)]);
    assert_eq!(inside_out(&body).0, found[0], "the first in storage");
}

#[test]
fn a_sheet_is_not_judged() {
    let mut closed = block([1.0, 2.0, 3.0], &world(), tol()).unwrap().body;
    closed.invert().unwrap();
    inside_out(&closed);
    closed.set_kind(BodyKind::Sheet);
    assert_eq!(closed.validate_geometry(tol()), Ok(()));
    assert_eq!(signed_volume(&closed), Err(MeasureError::NoVolume));
}

#[test]
fn a_shell_that_is_open_or_not_there_has_no_signed_volume() {
    let mut body = block([1.0, 2.0, 3.0], &world(), tol()).unwrap().body;
    let shell = shells(&body)[0];
    let (face, _) = body.faces().iter().next().unwrap();
    body.remove_face(face).unwrap();
    let open = body.signed_shell_volume(shell);
    assert_eq!(open, Err(MeasureError::NoVolume));

    let mut body = Body::new(IdSource::new());
    let plane = patch(1, 0.0);
    let lone = body.make_vertex_face_shell(Point3::new(0.0, 0.0, 0.0), plane);
    let shell = shells(&body)[0];
    body.kill_vertex_face_shell(lone.unwrap()).unwrap();
    let stale = MeasureError::Topology(TopologyError::StaleHandle);
    assert_eq!(body.signed_shell_volume(shell), Err(stale));
}

#[test]
fn a_solid_with_no_shells_passes() {
    let body = Body::new(IdSource::new());
    assert_eq!(body.validate_geometry(tol()), Ok(()));
}

/// The measure that `validate_geometry` found no larger than its error, in the
/// body's only shell.
pub fn undecided(body: &Body, tolerance: numeric::Tolerance) -> Measure {
    match body.validate_geometry(tolerance) {
        Err(GeometricError::ShellUndecided { shell, error, .. }) => {
            assert_eq!(shells(body), [shell]);
            assert_eq!(body.signed_shell_volume(shell), Err(error));
            match error {
                MeasureError::ErrorNotReached(best) => best,
                other => panic!("{other:?}"),
            }
        }
        other => panic!("{other:?}"),
    }
}

// The same surface on both sides, so nothing in between.
#[test]
fn a_solid_that_encloses_nothing_is_undecided() {
    for degree in [1, 9] {
        let mut body = between(patch(degree, 2.0), patch(degree, 2.0));
        for _ in 0..2 {
            let best = undecided(&body, tol());
            assert!(best.value().abs() <= best.error());
            body.invert().unwrap();
        }
        body.set_kind(BodyKind::Sheet);
        assert_eq!(body.validate_geometry(tol()), Ok(()));
    }
}

/// `shape`, which cannot be evaluated where `u` is in `blind`, and counts how
/// often its derivatives are asked for, wherever it is moved.
pub struct Probe {
    shape: Shape,
    blind: Range<f64>,
    calls: Arc<AtomicUsize>,
}

impl Probe {
    pub fn new(shape: Shape, blind: Range<f64>) -> Arc<Self> {
        Arc::new(Self {
            shape,
            blind,
            calls: Arc::default(),
        })
    }

    pub fn calls(&self) -> usize {
        self.calls.load(Ordering::Relaxed)
    }

    fn check(&self, u: f64) -> Result<(), GeometryError> {
        if self.blind.contains(&u) {
            Err(GeometryError::Overflow)
        } else {
            Ok(())
        }
    }
}

impl Surface for Probe {
    fn u_domain(&self) -> ParameterRange {
        self.shape.u_domain()
    }

    fn v_domain(&self) -> ParameterRange {
        self.shape.v_domain()
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.check(u)?;
        self.shape.evaluate(u, v)
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.check(u)?;
        self.calls.fetch_add(1, Ordering::Relaxed);
        self.shape.derivatives(u, v, order)
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        self.shape.normal(u, v)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.shape.bounding_box()
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(&self, transform: &RigidTransform) -> Result<Shape, GeometryError> {
        Ok(Arc::new(Self {
            shape: self.shape.moved(transform)?,
            blind: self.blind.clone(),
            calls: self.calls.clone(),
        }))
    }
}

// The edges are sampled where `u` is a multiple of a sixteenth, so nothing
// before the volume looks between 5 / 16 and 6 / 16.
#[test]
fn a_shell_on_a_surface_that_cannot_be_evaluated_is_undecided() {
    let error = MeasureError::Geometry(GeometryError::Overflow);
    for blind in [0.0..0.0, 0.32..0.36] {
        let sees = blind.is_empty();
        let body = between(patch(9, 1.0), Probe::new(patch(9, 2.0), blind));
        let expected = (!sees).then(|| (shells(&body)[0], error));
        let found = match body.validate_geometry(tol()) {
            Ok(()) => None,
            Err(GeometricError::ShellUndecided { shell, error, .. }) => Some((shell, error)),
            other => panic!("{other:?}"),
        };
        assert_eq!(found, expected);
        assert_eq!(signed_volume(&body).err(), expected.map(|(_, error)| error));
    }
}

/// How often a face of the solid under `over` looks at its surface for the
/// volume.
fn calls(under: Shape, over: Shape) -> usize {
    calls_at(&world(), under, over)
}

/// The same with the solid moved here.
fn calls_at(frame: &Frame, under: Shape, over: Shape) -> usize {
    let probe = Probe::new(under, 0.0..0.0);
    let mut body = between(probe.clone(), over);
    let go = RigidTransform::new(*frame);
    body.transform(&go, tol()).unwrap();
    let before = probe.calls();
    let _ = signed_volume(&body);
    probe.calls() - before
}

/// What a face of `between` is asked in all for these counts of points: `n` by
/// `n` for each of the two sides along `v`, and `n` along each of the four sides
/// at every count but the first.
pub fn looks(counts: &[usize]) -> usize {
    let over: usize = counts.iter().map(|n| 2 * n * n).sum();
    let along: usize = counts[1..].iter().map(|n| 4 * n).sum();
    over + along
}

// The third count, 16, is only for a volume that is not yet 8 times its error,
// and not for one that more points do not change.
#[test]
fn the_sign_costs_two_counts_of_points_where_they_are_enough() {
    let (two, three) = (looks(&[4, 8]), looks(&[4, 8, 16]));
    assert_eq!(calls(patch(1, 0.0), patch(1, 0.0)), two);
    assert_eq!(calls(patch(9, 1.0), patch(9, 2.0)), two);
    assert_eq!(calls(patch(9, 1000.0), patch(9, 1000.001)), three);
    assert_eq!(calls(patch(9, 1000.0), patch(9, 1000.0)), three);
}

// Nothing in between again, but thin. In units of its least side the rounding
// of its coordinates counts a million times and more, and yet is no reason for
// more points.
#[test]
fn more_points_are_not_asked_for_what_only_rounds() {
    for frame in placements() {
        let thin = || patch(9, 1e-6);
        let calls = calls_at(&frame, thin(), thin());
        assert!(calls <= looks(&[4, 8, 16]), "{calls}");
    }
}

#[test]
fn a_shell_that_is_only_a_point_is_undecided() {
    for x in [0.0, 1000.0] {
        let mut body = Body::new(IdSource::new());
        body.make_vertex_face_shell(Point3::new(x, 0.0, 0.0), patch(1, 0.0))
            .unwrap();
        match signed_volume(&body) {
            Err(MeasureError::ErrorNotReached(best)) => assert_eq!(best.value(), 0.0),
            other => panic!("{other:?}"),
        }
    }
}

// The floor is flat and through the vertex that it is measured from, so at any
// count its part of the volume is 0. But it goes fast over a small part of its
// parameters. At 8 points the integrals that show whether it closes with its
// loop are off by more than the volume over it, and at 16 they are exact.
#[test]
fn a_flat_face_gets_the_points_that_it_needs_to_close() {
    const DEGREE: usize = 15;
    let along = |i: usize| if i < 2 { 0.0 } else { 1.0 };
    let net = (0..=DEGREE).flat_map(|i| (0..=DEGREE).map(move |j| (i, j)));
    let net: Vec<_> = net
        .map(|(i, j)| Point3::new(along(i), along(j), 0.0))
        .collect();
    let (knots, weights) = (clamped(DEGREE, &[]), vec![1.0; net.len()]);
    let floor = NurbsSurface::new(knots.clone(), knots, net, weights);
    let floor: Shape = Arc::new(floor.unwrap());
    let over = spike([0.5, 0.5]);
    assert_eq!(calls(floor.clone(), over.clone()), looks(&[4, 8, 16]));
    let measured = signed_volume(&between(floor, over)).unwrap();
    assert!((measured.value() - SPIKE).abs() <= measured.error());
}

/// The volume under a [`spike`].
const SPIKE: f64 = 0.05 * 0.05;

/// Flat over the unit square but for a square of side 0.1 about this place,
/// where it goes up to 1 in the middle.
fn spike(at: [f64; 2]) -> Shape {
    let along = at.map(|at| [0.0, at - 0.05, at, at + 0.05, 1.0]);
    let [u, v] = along.map(|along| clamped(1, &along[1..4]));
    raised([u, v], |i, j| [along[0][i], along[1][j]], 5, (2, 2))
}

/// A patch of this degree over the unit square, 0 but for the control point
/// `up`, which is at 1. The volume under it is `1 / (degree + 1)²`.
fn hill(degree: usize, up: (usize, usize)) -> Shape {
    let along = |i: usize| i as f64 / degree as f64;
    let knots = [clamped(degree, &[]), clamped(degree, &[])];
    raised(knots, |i, j| [along(i), along(j)], degree + 1, up)
}

/// A surface with `n` by `n` control points over these places, all at 0 but the
/// one at 1.
fn raised(
    [u, v]: [KnotVector; 2],
    place: impl Fn(usize, usize) -> [f64; 2],
    n: usize,
    up: (usize, usize),
) -> Shape {
    let net = (0..n * n).map(|k| (k / n, k % n));
    let net = net.map(|at| {
        let [x, y] = place(at.0, at.1);
        Point3::new(x, y, f64::from(u8::from(at == up)))
    });
    Arc::new(NurbsSurface::new(u, v, net.collect(), vec![1.0; n * n]).unwrap())
}

// Nothing on the loop of either face shows how high the solid is.
#[test]
fn a_solid_that_is_flat_but_in_one_place_is_decided() {
    let spikes = [[0.5, 0.5], [0.2, 0.9], [0.93, 0.06]].map(|at| (spike(at), SPIKE));
    let hills =
        [(12, 12), (1, 1), (23, 1), (1, 23), (23, 23)].map(|up| (hill(24, up), 1.0 / 625.0));
    for (i, (over, volume)) in spikes.into_iter().chain(hills).enumerate() {
        let mut body = between(patch(1, 0.0), over);
        for sign in [1.0, -1.0] {
            let measured = signed_volume(&body).unwrap();
            assert!((measured.value() - sign * volume).abs() <= measured.error());
            assert!(8.0 * measured.error() <= volume, "{i} {measured:?}");
            body.invert().unwrap();
        }
    }
}

/// Over the unit square, with one point pulled up to 1: flat pieces that meet
/// where `u` or `v` is 0.3.
fn tent() -> Shape {
    let knots = clamped(1, &[0.3]);
    let along = [0.0, 0.3, 1.0];
    let height = bulge(2);
    let net = (0..9).map(|k| (k / 3, k % 3));
    let net = net.map(|(i, j)| Point3::new(along[i], along[j], height(i, j)));
    let net: Vec<_> = net.collect();
    let weights = vec![1.0; net.len()];
    Arc::new(NurbsSurface::new(knots.clone(), knots, net, weights).unwrap())
}

// Where the breaks of a surface are not told, its measure hardly gets better,
// and every count is taken up to 128 by 128.
#[test]
fn points_are_added_up_to_128_a_piece() {
    let hidden = Probe::new(tent(), 0.0..0.0);
    let all = looks(&[4, 8, 16, 32, 64, 128]);
    assert_eq!(calls(tent(), hidden.clone()), all);
    let body = between(hidden.clone(), hidden);
    let best = undecided(&body, tol());
    assert!(best.value().abs() <= best.error());
}

#[test]
fn the_other_checks_come_first() {
    let mut body = block([1.0, 2.0, 3.0], &world(), tol()).unwrap().body;
    body.invert().unwrap();
    inside_out(&body);

    let mut record = body.record().unwrap();
    record.vertices[0].position.x += 1.0 / 64.0;
    let moved = Body::from_record(&record, IdSource::new(), tol()).unwrap();
    match moved.validate_geometry(tol()) {
        Err(GeometricError::Misfit(found)) => assert_eq!(found.kind, MisfitKind::VertexOffCurve),
        other => panic!("{other:?}"),
    }

    let (face, sense) = body
        .faces()
        .iter()
        .map(|(face, f)| (face, f.same_sense()))
        .next()
        .unwrap();
    body.set_face_sense(face, !sense).unwrap();
    match body.validate_geometry(tol()) {
        Err(GeometricError::Structure(error)) => assert_eq!(error.fault, Fault::WrongLoopWinding),
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_messages_name_the_shell_and_its_volume() {
    let mut body = block([1.0, 2.0, 3.0], &world(), tol()).unwrap().body;
    body.invert().unwrap();
    let message = body.validate_geometry(tol()).unwrap_err().to_string();
    let shell = format!("{:?}", shells(&body)[0]);
    assert!(message.contains(&shell), "{message}");
    assert!(message.contains("inside out"), "{message}");
    assert!(message.contains("-6"), "{message}");

    let flat = between(patch(1, 0.0), patch(1, 0.0));
    let message = flat.validate_geometry(tol()).unwrap_err().to_string();
    let shell = format!("{:?}", shells(&flat)[0]);
    assert!(message.contains(&shell), "{message}");
    assert!(message.contains("which way out"), "{message}");
    assert!(message.contains("may still be good"), "{message}");
}
