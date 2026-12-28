//! Swept solids and sheets (P4-30).
//!
//! Oracles, none of them taken from the code under test: the part turn of
//! `revolve_solid` for a path that is a quarter of a circle; the theorem of
//! Pappus and Guldin for a tube, whose volume is its area times the length of
//! the path through its centroid, times `1 - curvature * offset` if the centroid
//! is off a path of constant curvature; and the counts of a tube with a hole.

use crate::extrude::{counts, edge_id, face, get, line, middle, normal_at, placed, polygon};
use crate::layered::made;
use crate::round_trip::round_trip_unmeasured;
use construct::{FrameRule, Profile, ProfileCurve, SweepLimits};
use fit::FitTolerance;
use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Cylinder, Frame, GeometryError, Line,
    ParameterRange, Plane, Point3, RigidTransform, Surface, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsSurface};
use rcad_kernel::{
    Inventory, Kind, LayeredBody, LayeredRole, SweepBodyOptions, SweepPlacement, revolve_solid,
    sweep_sheet, sweep_solid,
};
use std::any::Any;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;
use test_bodies::placements::Placements;
use topology::{BodyKind, IdSource, MeasureOptions};

pub fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

/// Rotation-minimising frames. A profile in place gives the same body whatever
/// direction they start from.
pub fn carried() -> FrameRule {
    FrameRule::RotationMinimising {
        start: v(0.3, 0.5, 0.8),
    }
}

pub fn options(rule: FrameRule, tolerance: f64) -> SweepBodyOptions {
    SweepBodyOptions::new(
        rule,
        SweepLimits::new(FitTolerance::new(tolerance).unwrap()),
    )
}

pub fn solid(profile: &Profile, path: &dyn Curve, options: SweepBodyOptions) -> LayeredBody {
    sweep_solid(
        profile,
        path,
        options.clone(),
        Tolerance::default(),
        IdSource::new(),
    )
    .unwrap()
}

pub fn sheet(profile: &Profile, path: &dyn Curve, options: SweepBodyOptions) -> LayeredBody {
    sweep_sheet(
        profile,
        path,
        options.clone(),
        Tolerance::default(),
        IdSource::new(),
    )
    .unwrap()
}

pub fn profile_with(outer: Vec<ProfileCurve>, holes: Vec<Vec<ProfileCurve>>) -> Profile {
    let tolerance = Tolerance::default();
    Profile::new(outer, holes, tolerance.angular(), tolerance).unwrap()
}

/// A full circle of `radius` about `centre`, square to `normal`.
pub fn ring(centre: Point3, normal: Vector3, radius: f64) -> Vec<ProfileCurve> {
    let tolerance = Tolerance::default();
    let hint = if normal.x.abs() < 0.5 * normal.length() {
        v(1.0, 0.0, 0.0)
    } else {
        v(0.0, 1.0, 0.0)
    };
    let frame = Frame::new(centre, normal, hint, tolerance).unwrap();
    let turn = ParameterRange::new(0.0, TAU).unwrap();
    vec![ProfileCurve::Circle(
        Circle::new(frame, radius, turn, tolerance).unwrap(),
    )]
}

/// A cubic in the xy plane that leaves the origin along x, bends one way and
/// then the other, and arrives along x at (20, 10).
pub fn s_bend() -> NurbsCurve {
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [20.0, 10.0]];
    let poles = poles.map(|[x, y]| p(x, y, 0.0)).to_vec();
    NurbsCurve::new(knots, poles, vec![1.0; 4]).unwrap()
}

/// Simpson's rule on the speed of the curve.
pub fn length(path: &dyn Curve) -> f64 {
    let domain = path.domain();
    let steps = 2000;
    let step = (domain.end() - domain.start()) / f64::from(steps);
    let speed = |k: i32| {
        let u = domain.start() + step * f64::from(k);
        let derivatives = path.derivatives(u.min(domain.end()), 1).unwrap();
        derivatives.get(1).unwrap().length()
    };
    let inner: f64 = (1..steps)
        .map(|k| if k % 2 == 1 { 4.0 } else { 2.0 } * speed(k))
        .sum();
    (speed(0) + inner + speed(steps)) * step / 3.0
}

/// A helix about the z axis of `place`: `(a cos u, a sin u, rise u)` in it.
#[derive(Clone, Copy)]
pub struct Helix {
    pub radius: f64,
    pub rise: f64,
    pub domain: ParameterRange,
    pub place: RigidTransform,
}

impl Helix {
    /// Radius 10, rising 0.5 a radian.
    pub fn turns(turns: f64) -> Self {
        Self {
            radius: 10.0,
            rise: 0.5,
            domain: ParameterRange::new(0.0, turns * TAU).unwrap(),
            place: RigidTransform::IDENTITY,
        }
    }

    pub fn length(&self) -> f64 {
        self.domain.end() * self.radius.hypot(self.rise)
    }

    pub fn curvature(&self) -> f64 {
        self.radius / (self.radius * self.radius + self.rise * self.rise)
    }

    /// The start, and the direction there.
    pub fn start(&self) -> (Point3, Vector3) {
        let derivatives = self.derivatives(0.0, 1).unwrap();
        (derivatives.point(), derivatives.get(1).unwrap())
    }
}

impl Curve for Helix {
    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        let (sin, cos) = u.sin_cos();
        let local = p(self.radius * cos, self.radius * sin, self.rise * u);
        self.place.apply_point(local)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        let (sin, cos) = u.sin_cos();
        let turning = [[-sin, cos], [-cos, -sin], [sin, -cos], [cos, sin]];
        let vectors: Vec<_> = (1..=order)
            .map(|k| {
                let [x, y] = turning[(k - 1) % 4];
                let rise = if k == 1 { self.rise } else { 0.0 };
                self.place
                    .apply_vector(v(self.radius * x, self.radius * y, rise))
            })
            .collect::<Result<_, _>>()?;
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| vectors[k - 1])
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let far = self.radius + self.rise * self.domain.end();
        let centre = self.place.apply_point(p(0.0, 0.0, 0.0))?;
        let reach = v(far, far, far) * 2.0;
        BoundingBox::from_corners(centre + reach * -1.0, centre + reach)
    }

    fn restricted(
        &self,
        _: ParameterRange,
        _: Tolerance,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("a sweep does not split its path")
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(&self, to: &RigidTransform) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        Ok(Arc::new(Self {
            place: to.compose(&self.place)?,
            ..*self
        }))
    }
}

/// The counts, the report and the checks of a body with `loops` closed rings of
/// `edges` edges in all, in one layer.
pub fn check(built: &LayeredBody, kind: BodyKind, edges: usize, loops: usize, what: &str) {
    let body = built.body();
    let caps = if kind == BodyKind::Solid { 2 } else { 0 };
    let shells = if kind == BodyKind::Solid { 1 } else { loops };
    let faces = edges + caps;
    let expected = [
        2 * edges,
        3 * edges,
        faces,
        faces + caps * (loops - 1),
        shells,
    ];
    assert_eq!(body.kind(), kind, "{what}");
    assert_eq!(counts(body), expected, "{what}");
    built
        .report()
        .check(&[], &Inventory::of(body), edges)
        .unwrap();
    body.validate(Tolerance::default()).unwrap();
    body.validate_geometry(Tolerance::default()).unwrap();
}

/// The volume of the body is `expected` within the sweep's tolerance over its
/// whole area, and the error of the integration.
pub fn assert_volume_of_tube(built: &LayeredBody, expected: f64, tolerance: f64, what: &str) {
    // Asking much less than the sweep may be off by: far from the origin a
    // closer volume takes very long.
    let options = MeasureOptions::default().with_error(tolerance);
    let volume = built.body().volume(&options).unwrap();
    let area = built.body().area(&MeasureOptions::default()).unwrap();
    let allowed = tolerance * area.value() + volume.error();
    let off = (volume.value() - expected).abs();
    assert!(off <= allowed, "{what}: {volume:?} {expected} {allowed}");
}

/// The quarter of a circle of radius 2 about the y axis, at the height 1: it
/// turns the way a part turn about +y does.
fn quarter() -> Circle {
    let tolerance = Tolerance::default();
    let frame = Frame::new(
        p(0.0, 1.0, 0.0),
        v(0.0, 1.0, 0.0),
        v(1.0, 0.0, 0.0),
        tolerance,
    )
    .unwrap();
    let turn = ParameterRange::new(0.0, FRAC_PI_2).unwrap();
    Circle::new(frame, 2.0, turn, tolerance).unwrap()
}

/// The distance of `point` from the plane or the cylinder about the y axis.
fn distance(surface: &dyn Surface, point: Point3) -> f64 {
    if let Some(plane) = surface.as_any().downcast_ref::<Plane>() {
        let frame = plane.frame();
        return (point - frame.origin()).dot(frame.z_axis()).abs();
    }
    let cylinder = surface.as_any().downcast_ref::<Cylinder>().unwrap();
    (point.x.hypot(point.z) - cylinder.radius()).abs()
}

#[test]
fn a_quarter_circle_path_is_the_part_turn_as_a_point_set() {
    let tolerance = Tolerance::default();
    let corners = [p(1.0, 0.0, 0.0), p(3.0, 0.0, 0.0), p(3.0, 2.0, 0.0)];
    let corners = [corners[0], corners[1], corners[2], p(1.0, 2.0, 0.0)];
    let square = profile_with(polygon(&corners), vec![]);
    let turned = revolve_solid(
        &square,
        p(0.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
        FRAC_PI_2,
        tolerance,
        IdSource::new(),
    )
    .unwrap();
    let swept = solid(&square, &quarter(), options(carried(), 1e-6));
    check(&swept, BodyKind::Solid, 4, 1, "quarter");
    assert_eq!(counts(swept.body()), counts(turned.body()));

    // The same corners.
    for (_, vertex) in swept.body().vertices().iter() {
        let near = turned.body().vertices().iter();
        let near = near.map(|(_, other)| (other.position() - vertex.position()).length());
        assert!(near.fold(f64::INFINITY, f64::min) < 1e-6);
    }
    // Every point of a side is on the side of the part turn that the same edge of
    // the profile made, within the quarter turn and between the edge's ends.
    for segment in 0..4 {
        let role = LayeredRole::Side { layer: 0 };
        let ours = face(&swept, role, Some(segment));
        let theirs = face(&turned, role, Some(segment));
        let ours = swept.body().faces().get(ours).unwrap().surface();
        let ours = ours.as_any().downcast_ref::<NurbsSurface>().unwrap();
        let theirs = turned.body().faces().get(theirs).unwrap().surface();
        let edge = square.outer().edges()[segment].curve();
        let ends = [edge.domain().start(), edge.domain().end()];
        let ends = ends.map(|u| edge.evaluate(u).unwrap());
        let between = |x: f64, a: f64, b: f64| a.min(b) - 1e-6 <= x && x <= a.max(b) + 1e-6;
        for i in 0..=20 {
            for j in 0..=100 {
                let at = |domain: ParameterRange, k: i32, n: i32| {
                    let step = (domain.end() - domain.start()) / f64::from(n);
                    (domain.start() + step * f64::from(k)).min(domain.end())
                };
                let point = ours
                    .point_at(at(ours.u_domain(), i, 20), at(ours.v_domain(), j, 100))
                    .unwrap();
                assert!(distance(theirs, point) < 1e-6, "{segment}: {point:?}");
                let angle = (-point.z).atan2(point.x);
                assert!(-1e-6 < angle && angle < FRAC_PI_2 + 1e-6, "{angle}");
                assert!(between(point.x.hypot(point.z), ends[0].x, ends[1].x));
                assert!(between(point.y, ends[0].y, ends[1].y));
            }
        }
    }
    // Area 4, and the centroid goes a quarter of a circle of radius 2.
    assert_volume_of_tube(&swept, 4.0 * PI, 1e-6, "quarter");
}

#[test]
fn a_pipe_with_a_hole_has_genus_1() {
    let (origin, along) = (p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    let pipe = profile_with(ring(origin, along, 1.0), vec![ring(origin, along, 0.5)]);
    let path = s_bend();
    let built = solid(&pipe, &path, options(carried(), 1e-4));
    check(&built, BodyKind::Solid, 2, 2, "pipe");
    let [vertices, edges, faces, loops, shells] = counts(built.body());
    // Euler and Poincare: V - E + F - (L - F) = 2 (S - G).
    let genus =
        shells as isize - (vertices + 2 * faces) as isize / 2 + (edges + loops) as isize / 2;
    assert_eq!(genus, 1);
    assert_volume_of_tube(&built, 0.75 * PI * length(&path), 1e-4, "pipe");

    let open = sheet(&pipe, &path, options(carried(), 1e-4));
    check(&open, BodyKind::Sheet, 2, 2, "open pipe");

    // The report gives the outer loop's segments first, and then the hole's. The
    // front of a sheet is the outside of the solid: away from the path on the
    // outer tube and toward it in the tunnel.
    for built in [&built, &open] {
        for (segment, out) in [(0, 1.0), (1, -1.0)] {
            let side = face(built, LayeredRole::Side { layer: 0 }, Some(segment));
            let edge = edge_id(built, LayeredRole::RingEdge { ring: 0 }, segment);
            let normal = normal_at(built.body(), side, edge);
            let curve = get(built.body().edges(), edge).curve();
            let from_path = curve.evaluate(middle(curve)).unwrap() - origin;
            assert!(normal.dot(from_path) * out > 0.0, "{segment}");
        }
    }
}

/// A profile's normal is along +x here, whichever way its circles are drawn, so a
/// path that sets off along -x goes against it. The front of the sheet is still
/// the outside of the solid.
#[test]
fn a_sheet_from_a_profile_that_faces_back_still_faces_out() {
    let (origin, along) = (p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    let pipe = profile_with(ring(origin, along, 1.0), vec![ring(origin, along, 0.5)]);
    assert!(pipe.frame().z_axis().x > 0.0);
    // The S bend, mirrored in x.
    let knots = KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
    let poles = [[0.0, 0.0], [-10.0, 0.0], [-10.0, 10.0], [-20.0, 10.0]];
    let poles = poles.map(|[x, y]| p(x, y, 0.0)).to_vec();
    let path = NurbsCurve::new(knots, poles, vec![1.0; 4]).unwrap();
    let open = sheet(&pipe, &path, options(carried(), 1e-4));
    check(&open, BodyKind::Sheet, 2, 2, "facing back");
    for (segment, out) in [(0, 1.0), (1, -1.0)] {
        let side = face(&open, LayeredRole::Side { layer: 0 }, Some(segment));
        let edge = edge_id(&open, LayeredRole::RingEdge { ring: 0 }, segment);
        let normal = normal_at(open.body(), side, edge);
        let curve = get(open.body().edges(), edge).curve();
        let from_path = curve.evaluate(middle(curve)).unwrap() - origin;
        assert!(normal.dot(from_path) * out > 0.0, "{segment}");
    }
}

/// A half disc, and a parabola on its chord, each with its centroid on the path:
/// curves of two degrees in one loop.
#[test]
fn arcs_and_splines_in_one_loop() {
    let tolerance = Tolerance::default();
    let path = s_bend();
    // The plane x = 0, square to the start of the path: `(a, b)` in it.
    let at = |a: f64, b: f64| p(0.0, a, b);
    let half = 4.0 / (3.0 * PI);
    let frame = Frame::new(
        at(0.0, -half),
        v(1.0, 0.0, 0.0),
        v(0.0, 1.0, 0.0),
        tolerance,
    );
    let turn = ParameterRange::new(0.0, PI).unwrap();
    let arc = Circle::new(frame.unwrap(), 1.0, turn, tolerance).unwrap();
    let flat = line(at(-1.0, -half), at(1.0, -half));
    let half_disc = profile_with(vec![flat, ProfileCurve::Circle(arc)], vec![]);
    // Two thirds of the triangle of its poles, with its centroid two fifths of
    // the way up to its top at 1.5.
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let poles = vec![at(1.0, -0.6), at(0.0, 2.4), at(-1.0, -0.6)];
    let arch = NurbsCurve::new(knots, poles, vec![1.0; 3]).unwrap();
    let flat = line(at(-1.0, -0.6), at(1.0, -0.6));
    let arched = profile_with(vec![flat, ProfileCurve::Spline(arch)], vec![]);
    for (outline, area) in [(half_disc, PI / 2.0), (arched, 2.0)] {
        let built = solid(&outline, &path, options(carried(), 1e-4));
        check(&built, BodyKind::Solid, 2, 1, "two curves");
        assert_volume_of_tube(&built, area * length(&path), 1e-4, "two curves");
    }
}

/// The edges are on the stored surfaces themselves, not on the exact sweep.
#[test]
fn the_edges_come_from_the_stored_surfaces() {
    let (origin, along) = (p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    let corners = [p(0.0, -1.0, -1.0), p(0.0, 1.0, -1.0), p(0.0, 0.0, 1.0)];
    let outline = profile_with(polygon(&corners), vec![ring(origin, along, 0.25)]);
    // A loose sweep, so that the stored surface is well off the exact one.
    let built = solid(&outline, &s_bend(), options(carried(), 0.5));
    for segment in 0..4 {
        let side = face(&built, LayeredRole::Side { layer: 0 }, Some(segment));
        let side = built.body().faces().get(side).unwrap().surface();
        let side = side.as_any().downcast_ref::<NurbsSurface>().unwrap();
        for (ring, at) in [(0, side.v_domain().start()), (1, side.v_domain().end())] {
            let edge = edge_id(&built, LayeredRole::RingEdge { ring }, segment);
            let edge = get(built.body().edges(), edge).curve();
            let edge = edge.as_any().downcast_ref::<NurbsCurve>().unwrap();
            assert_eq!(edge, &side.curve_at_v(at).unwrap());
        }
    }
}

#[test]
fn a_helix_passes_the_checks_by_every_frame_rule() {
    let helix = Helix::turns(2.0);
    let (start, along) = helix.start();
    let rod = profile_with(ring(start, along, 1.0), vec![]);
    let upright = FrameRule::FixedDirection(v(0.0, 0.0, 1.0));
    for rule in [carried(), FrameRule::Frenet, upright] {
        let built = solid(&rod, &helix, options(rule, 1e-4));
        check(&built, BodyKind::Solid, 1, 1, "helix");
        assert_volume_of_tube(&built, PI * helix.length(), 1e-4, "helix");
    }
}

/// Drawn about the origin and put on the start frame, whose x axis is the
/// principal normal, toward the helix's axis, by Frenet's rule. A centroid 2
/// along it goes a shorter way, by the factor `1 - 2 * curvature`.
#[test]
fn a_profile_in_the_frame_is_put_on_the_start_of_the_path() {
    let helix = Helix::turns(1.0);
    let off = |x: f64| profile_with(ring(p(x, 0.0, 0.0), v(0.0, 0.0, 1.0), 1.0), vec![]);
    let in_frame = options(FrameRule::Frenet, 1e-4).with_placement(SweepPlacement::InFrame);
    for x in [-2.0, 0.0, 2.0] {
        let built = solid(&off(x), &helix, in_frame.clone());
        check(&built, BodyKind::Solid, 1, 1, "in frame");
        let expected = PI * helix.length() * (1.0 - x * helix.curvature());
        assert_volume_of_tube(&built, expected, 1e-4, "in frame");
    }
}

#[test]
fn in_the_frame_and_in_place_give_the_same_body() {
    // The path leaves along x and the rule's x axis starts along z, so that the
    // frame's x is world z and its y is world -y.
    let path = s_bend();
    let rule = FrameRule::RotationMinimising {
        start: v(0.0, 0.0, 1.0),
    };
    let corners = [[1.0, 0.0], [3.0, 0.0], [1.0, 1.0]];
    let drawn = profile_with(polygon(&corners.map(|[x, y]| p(x, y, 0.0))), vec![]);
    let there = profile_with(polygon(&corners.map(|[x, y]| p(0.0, -y, x))), vec![]);
    let in_frame = options(rule, 1e-4).with_placement(SweepPlacement::InFrame);
    let (ours, theirs) = (
        solid(&drawn, &path, in_frame.clone()),
        solid(&there, &path, options(rule, 1e-4)),
    );
    for segment in 0..3 {
        for ring in 0..2 {
            let ends = |built: &LayeredBody| {
                let role = LayeredRole::RingVertex { ring };
                let id = made(built, Kind::Vertex, role, Some(segment)).id;
                get(built.body().vertices(), id).position()
            };
            assert!((ends(&ours) - ends(&theirs)).length() < 1e-9);
        }
    }
}

/// A profile drawn behind the start of the path stays as far behind it in every
/// frame, and the volume is still the area times the length of the path.
#[test]
fn a_profile_behind_the_start_is_carried_as_it_is() {
    let path = quarter();
    let behind = ring(p(2.0, 1.0, 0.5), v(0.0, 0.0, -1.0), 0.5);
    let built = solid(
        &profile_with(behind, vec![]),
        &path,
        options(carried(), 1e-4),
    );
    check(&built, BodyKind::Solid, 1, 1, "behind");
    assert_volume_of_tube(&built, 0.25 * PI * PI, 1e-4, "behind");
}

/// A straight path is a push, whichever way the profile faces.
#[test]
fn a_straight_path_gives_a_prism_facing_out_either_way() {
    let tolerance = Tolerance::default();
    let corners = [p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0), p(2.0, 3.0, 0.0)];
    let outline = profile_with(polygon(&corners), vec![]);
    for height in [5.0, -5.0] {
        let path = Line::between(p(0.0, 0.0, 0.0), p(0.0, 0.0, height), tolerance).unwrap();
        let rule = FrameRule::FixedDirection(v(1.0, 0.0, 0.0));
        let built = solid(&outline, &path, options(rule, 1e-6));
        check(&built, BodyKind::Solid, 3, 1, "prism");
        // A solid whose normals point in has a negative volume.
        assert_volume_of_tube(&built, 15.0, 1e-6, "prism");
    }
}

#[test]
fn turned_and_a_kilometre_away() {
    let tolerance = Tolerance::default();
    let (origin, along) = (p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    let side = [p(0.0, -0.5, -0.5), p(0.0, 0.5, -0.5), p(0.0, 0.0, 0.5)];
    let hole = ring(origin, along, 0.125);
    let path = s_bend();
    // Out to 1 km, for bodies within 30 mm of their own origin.
    let mut places = Placements::new(430, 30.0, tolerance).unwrap();
    for round in 0..4 {
        let to = RigidTransform::new(places.general());
        let moved = |curves: &[ProfileCurve]| curves.iter().map(|c| placed(c, &to)).collect();
        let outline = profile_with(moved(&polygon(&side)), vec![moved(&hole)]);
        let path = path.moved(&to).unwrap();
        let rule = FrameRule::RotationMinimising {
            start: to.apply_vector(v(0.0, 0.0, 1.0)).unwrap(),
        };
        let what = format!("round {round}");
        let built = solid(&outline, path.as_ref(), options(rule, 1e-4));
        check(&built, BodyKind::Solid, 4, 2, &what);
        let area = 0.5 - PI / 64.0;
        // The triangle's centroid is below the path, a sixth of its height, and
        // the hole's is on it, so only the whole is held to a band.
        let volume = built.body().volume(&MeasureOptions::default()).unwrap();
        let straight = area * length(&s_bend());
        assert!(
            (volume.value() / straight - 1.0).abs() < 0.05,
            "{what}: {volume:?}"
        );

        // On the centroid, to the tolerance.
        let rod = profile_with(moved(&ring(origin, along, 0.5)), vec![]);
        let built = solid(&rod, path.as_ref(), options(rule, 1e-4));
        assert_volume_of_tube(&built, 0.25 * PI * length(&s_bend()), 1e-4, &what);
    }
}

#[test]
fn a_swept_body_saves_and_loads() {
    let (origin, along) = (p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0));
    let pipe = profile_with(ring(origin, along, 1.0), vec![ring(origin, along, 0.5)]);
    let corners = [p(0.0, -1.0, -1.0), p(0.0, 1.0, -1.0), p(0.0, 0.0, 1.0)];
    let bar = profile_with(polygon(&corners), vec![]);
    for outline in [pipe, bar] {
        for built in [
            solid(&outline, &s_bend(), options(carried(), 1e-3)),
            sheet(&outline, &s_bend(), options(carried(), 1e-3)),
        ] {
            let loaded = round_trip_unmeasured(built.body(), Tolerance::default());
            let measure = MeasureOptions::default();
            let area = |body: &topology::Body| body.area(&measure).unwrap().value();
            let (saved, loaded) = (area(built.body()), area(&loaded));
            assert!((saved - loaded).abs() <= 1e-9 * saved, "{saved} {loaded}");
        }
    }
}

/// The open ends of a sheet are the rings themselves, and a line of the profile
/// stays a side of its own.
#[test]
fn a_sheet_is_open_at_both_ends() {
    let tolerance = Tolerance::default();
    let corners = [p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0), p(2.0, 3.0, 0.0)];
    let mut outline: Vec<_> = polygon(&corners);
    outline[0] = line(corners[0], corners[1]);
    let path = Line::between(p(0.0, 0.0, 0.0), p(0.0, 0.0, 4.0), tolerance).unwrap();
    let built = sheet(
        &profile_with(outline, vec![]),
        &path,
        options(carried(), 1e-6),
    );
    check(&built, BodyKind::Sheet, 3, 1, "open");
    let halfedges = built.body().halfedges().iter();
    let free = halfedges.filter(|(_, halfedge)| halfedge.parent_loop().is_none());
    assert_eq!(free.count(), 6);
}
