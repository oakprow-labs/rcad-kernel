//! The layered builder on rings of one closed edge, whose side faces each have
//! a seam, and of two edges: circles in one, two or three arcs, on cylinders
//! and cones, half a cylinder, and two straight edges back to back.

use crate::layered::{Layer, Parts, Ring, Stack, build_and_check, made, volume};
use crate::layered_sheet;
use crate::layered_stack::{assert_close, zigzag};
use geometry::{
    Circle, Circle2, Cone, Curve, Curve2, Cylinder, Frame, Line, Line2, ParameterRange, Plane,
    Point2, Point3, Surface, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2};
use rcad_kernel::{
    EntityRef, Inventory, Kind, LayeredBody, LayeredError, LayeredRole, LayeredSurface,
};
use std::f64::consts::{PI, SQRT_2, TAU};
use std::sync::Arc;
use topology::{
    Body, EdgeGeometry, Entity, Fault, GeometricError, IdSource, MeasureOptions, Misfit, MisfitKind,
};

/// Circles about the z axis, each cut into equal arcs from the +x side. `u`
/// goes round every side face from there, with the arcs' own parameter, or
/// against it on a cone that opens downwards.
struct Round {
    arcs: usize,
    /// The radius and height of each ring. A radius of 0 gives curves that stay
    /// at one point.
    rings: Vec<[f64; 2]>,
}

/// Cylinders and cones in turn, each cone wider at its end.
fn flared(arcs: usize, layers: usize) -> Round {
    let ring = |k: usize| [2.0 + (k / 2) as f64, 1.5 * k as f64];
    Round {
        arcs,
        rings: (0..=layers).map(ring).collect(),
    }
}

/// A cylinder of radius 2.
fn upright(arcs: usize, heights: &[f64]) -> Round {
    let rings = heights.iter().map(|&z| [2.0, z]).collect();
    Round { arcs, rings }
}

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

/// At a height on the z axis, with z up or down.
fn level(height: f64, way: f64) -> Frame {
    let (origin, z) = (Point3::new(0.0, 0.0, height), Vector3::new(0.0, 0.0, way));
    Frame::new(origin, z, Vector3::new(1.0, 0.0, 0.0), Tolerance::default()).unwrap()
}

fn line2([u, v]: [f64; 2], [du, dv]: [f64; 2], parameter: ParameterRange) -> Arc<Line2> {
    Arc::new(Line2::new(Point2::new(u, v), Vector2::new(du, dv), parameter).unwrap())
}

/// The knots of a line that takes `parameter`.
fn straight_knots(parameter: ParameterRange) -> KnotVector {
    let (start, end) = (parameter.start(), parameter.end());
    KnotVector::new(1, vec![start, start, end, end]).unwrap()
}

fn arc(height: f64, radius: f64, turn: ParameterRange) -> Arc<dyn Curve + Send + Sync> {
    if radius == 0.0 {
        let point = Point3::new(0.0, 0.0, height);
        let curve = NurbsCurve::new(straight_knots(turn), vec![point; 2], vec![1.0; 2]);
        return Arc::new(curve.unwrap());
    }
    Arc::new(Circle::new(level(height, 1.0), radius, turn, Tolerance::default()).unwrap())
}

/// An arc on a cap, which sees it go round one way or the other.
fn arc_on_cap(radius: f64, way: Winding, turn: ParameterRange) -> Arc<dyn Curve2 + Send + Sync> {
    let centre = Point2::new(0.0, 0.0);
    if radius == 0.0 {
        let curve = NurbsCurve2::new(straight_knots(turn), vec![centre; 2], vec![1.0; 2]);
        return Arc::new(curve.unwrap());
    }
    Arc::new(Circle2::new(centre, Vector2::new(radius, 0.0), way, turn).unwrap())
}

impl Round {
    /// Where arc `i` starts. Exactly a full turn for the one past the last.
    fn angle(&self, i: usize) -> f64 {
        TAU * (i as f64 / self.arcs as f64)
    }

    /// The radii at both ends of a layer, and its height, less than 0 for one
    /// that goes down.
    fn layer(&self, layer: usize) -> ([f64; 2], f64) {
        let ([from, bottom], [to, top]) = (self.rings[layer], self.rings[layer + 1]);
        ([from, to], top - bottom)
    }

    /// 1 if the axis of a layer's surface points up and -1 if down, since a cone
    /// widens along its axis.
    fn way(&self, layer: usize) -> f64 {
        let ([from, to], rise) = self.layer(layer);
        if (to - from) * rise < 0.0 { -1.0 } else { 1.0 }
    }

    /// Where a layer's surface has the point at an angle, `climb` above the
    /// layer's start.
    fn on_side(&self, layer: usize, angle: f64, climb: f64) -> [f64; 2] {
        let way = self.way(layer);
        [if way > 0.0 { angle } else { TAU - angle }, way * climb]
    }

    fn ring(&self, ring: usize) -> Ring {
        let [radius, height] = self.rings[ring];
        let edge = |i| {
            let turn = range(self.angle(i), self.angle(i + 1));
            let on_side = |layer, climb| {
                let start = self.on_side(layer, 0.0, climb);
                line2(start, [self.way(layer), 0.0], turn)
            };
            let along: Arc<dyn Curve2 + Send + Sync> = if ring < self.layers() {
                on_side(ring, 0.0)
            } else {
                arc_on_cap(radius, Winding::CounterClockwise, turn)
            };
            let against: Arc<dyn Curve2 + Send + Sync> = match ring.checked_sub(1) {
                Some(layer) => on_side(layer, self.layer(layer).1),
                None => arc_on_cap(radius, Winding::Clockwise, turn),
            };
            EdgeGeometry {
                curve: arc(height, radius, turn),
                along,
                against,
            }
        };
        let points = (0..self.arcs).map(|i| self.corner(i, ring)).collect();
        (points, (0..self.arcs).map(edge).collect())
    }

    /// The sides of a layer, all on one cylinder or cone with `v = 0` at its
    /// start, and the ring at its end.
    fn sides(&self, layer: usize) -> Layer {
        let ([from, to], rise) = self.layer(layer);
        let (way, turn) = (self.way(layer), ParameterRange::FULL_TURN);
        let frame = level(self.rings[layer][1], way);
        let reach = range((way * rise).min(0.0), (way * rise).max(0.0));
        let tolerance = Tolerance::default();
        let surface: Arc<dyn Surface + Send + Sync> = if from == to {
            Arc::new(Cylinder::new(frame, from, turn, reach, tolerance).unwrap())
        } else {
            let half_angle = ((to - from) / rise).abs().atan();
            Arc::new(Cone::new(frame, from, half_angle, turn, reach, tolerance).unwrap())
        };
        let upright = |i| {
            let [foot, head] = [layer, layer + 1].map(|ring| self.corner(i, ring));
            let line = Line::between(foot, head, tolerance).unwrap();
            let climb = [0.0, way * rise / line.domain().length()];
            // Upright 0 ends the last side and starts the first.
            let end = if i == 0 { self.arcs } else { i };
            EdgeGeometry {
                along: line2(
                    self.on_side(layer, self.angle(end), 0.0),
                    climb,
                    line.domain(),
                ),
                against: line2(
                    self.on_side(layer, self.angle(i), 0.0),
                    climb,
                    line.domain(),
                ),
                curve: Arc::new(line),
            }
        };
        let side = LayeredSurface::new(surface, rise > 0.0);
        Layer {
            uprights: (0..self.arcs).map(upright).collect(),
            sides: vec![side; self.arcs],
            end: self.ring(layer + 1),
        }
    }
}

impl Stack for Round {
    fn count(&self) -> usize {
        self.arcs
    }

    fn layers(&self) -> usize {
        self.rings.len() - 1
    }

    fn corner(&self, i: usize, ring: usize) -> Point3 {
        let ([radius, height], angle) = (self.rings[ring], self.angle(i % self.arcs));
        Point3::new(radius * angle.cos(), radius * angle.sin(), height)
    }

    /// Of a frustum for each layer.
    fn volume(&self) -> f64 {
        let frustum = |layer| {
            let ([a, b], rise) = self.layer(layer);
            PI * rise * (a * a + a * b + b * b) / 3.0
        };
        (0..self.layers()).map(frustum).sum()
    }

    fn parts(&self) -> Parts {
        let cap = |ring: usize, way| {
            let reach = range(-50.0, 50.0);
            let frame = level(self.rings[ring][1], way);
            let plane = Plane::new(frame, reach, reach, Tolerance::default()).unwrap();
            LayeredSurface::new(Arc::new(plane), true)
        };
        let first = self.sides(0);
        Parts {
            start: self.ring(0),
            end: first.end,
            uprights: first.uprights,
            sides: first.sides,
            caps: [cap(0, -1.0), cap(self.layers(), 1.0)],
            more: (1..self.layers()).map(|layer| self.sides(layer)).collect(),
        }
    }
}

/// Half of a cylinder in two arcs: its second arc is replaced by a chord, with a
/// flat side on y = 0 that faces -y. So the two sides of a layer are on
/// different surfaces.
struct Half(Round);

impl Half {
    /// The flat side of a layer, with `u` along x and `v = 0` at its start.
    fn flat_side(&self, layer: usize) -> LayeredSurface {
        let origin = Point3::new(0.0, 0.0, self.0.rings[layer][1]);
        let (out, x) = (Vector3::new(0.0, -1.0, 0.0), Vector3::new(1.0, 0.0, 0.0));
        let (reach, tolerance) = (range(-50.0, 50.0), Tolerance::default());
        let frame = Frame::new(origin, out, x, tolerance).unwrap();
        let plane = Plane::new(frame, reach, reach, tolerance).unwrap();
        LayeredSurface::new(Arc::new(plane), self.0.layer(layer).1 > 0.0)
    }

    /// The edge from the point at -x to the one at +x. Both caps have it on
    /// their `v = 0`.
    fn chord(&self, ring: usize) -> EdgeGeometry {
        let [from, to] = [1, 2].map(|i| self.corner(i, ring));
        let line = Line::between(from, to, Tolerance::default()).unwrap();
        let across = |v| line2([-self.0.rings[ring][0], v], [1.0, 0.0], line.domain());
        let climbed = ring
            .checked_sub(1)
            .map_or(0.0, |layer| self.0.layer(layer).1);
        EdgeGeometry {
            along: across(0.0),
            against: across(climbed),
            curve: Arc::new(line),
        }
    }
}

impl Stack for Half {
    fn count(&self) -> usize {
        self.0.count()
    }

    fn layers(&self) -> usize {
        self.0.layers()
    }

    fn corner(&self, i: usize, ring: usize) -> Point3 {
        self.0.corner(i, ring)
    }

    fn volume(&self) -> f64 {
        self.0.volume() / 2.0
    }

    fn parts(&self) -> Parts {
        let mut parts = self.0.parts();
        parts.start.1[1] = self.chord(0);
        let first = (&mut parts.uprights, &mut parts.sides, &mut parts.end);
        let more = parts.more.iter_mut();
        let more = more.map(|layer| (&mut layer.uprights, &mut layer.sides, &mut layer.end));
        for (layer, (uprights, sides, end)) in std::iter::once(first).chain(more).enumerate() {
            let ([radius, _], rise) = self.0.layer(layer);
            let up =
                |x, edge: &EdgeGeometry| line2([x, 0.0], [0.0, rise.signum()], edge.curve.domain());
            uprights[0].along = up(radius, &uprights[0]);
            uprights[1].against = up(-radius, &uprights[1]);
            sides[1] = self.flat_side(layer);
            end.1[1] = self.chord(layer + 1);
        }
        parts
    }
}

fn build(parts: Parts) -> LayeredBody {
    parts.build(IdSource::new()).unwrap()
}

/// The face whose loop `validate` refuses, and why.
fn refused_loop(built: &LayeredBody) -> (Fault, EntityRef) {
    let body = built.body();
    let error = body.validate(Tolerance::default()).unwrap_err();
    let Entity::Loop(bound) = error.entity else {
        panic!("{error}");
    };
    let face = body.loops().get(bound).unwrap().face();
    (error.fault, EntityRef::face(body.faces().id(face).unwrap()))
}

/// What the geometric check finds in a body whose structure is sound.
fn misfit(built: &LayeredBody) -> Misfit {
    let body = built.body();
    body.validate(Tolerance::default()).unwrap();
    match body.validate_geometry(Tolerance::default()) {
        Err(GeometricError::Misfit(misfit)) => misfit,
        found => panic!("{found:?}"),
    }
}

fn area(body: &Body) -> f64 {
    body.area(&MeasureOptions::default()).unwrap().value()
}

#[test]
fn rings_of_one_two_and_three_arcs() {
    for arcs in [1, 2, 3] {
        for layers in [1, 2, 3, 4] {
            build_and_check(&flared(arcs, layers));
            layered_sheet::build_and_check(&flared(arcs, layers));
        }
    }
}

/// Vertices, edges and faces worked by hand; and for the sheet, faces and free
/// halfedges.
#[test]
fn counts_of_small_rings() {
    for (arcs, layers, solid, [faces, free]) in [
        (1, 1, [2, 3, 3], [1, 2]),
        (1, 2, [3, 5, 4], [2, 2]),
        (2, 1, [4, 6, 4], [2, 4]),
        (2, 2, [6, 10, 6], [4, 4]),
        (3, 1, [6, 9, 5], [3, 6]),
        (3, 2, [9, 15, 8], [6, 6]),
    ] {
        let count = |body: &Body| {
            let inventory = Inventory::of(body);
            [Kind::Vertex, Kind::Edge, Kind::Face].map(|kind| inventory.count(kind))
        };
        let round = flared(arcs, layers);
        assert_eq!(count(build(round.parts()).body()), solid, "{arcs} {layers}");
        let sheet = round.parts().build_sheet(IdSource::new()).unwrap();
        let [v, e, _] = solid;
        assert_eq!(count(sheet.body()), [v, e, faces], "{arcs} {layers}");
        let halfedges = sheet.body().halfedges().iter();
        let found = halfedges.filter(|(_, h)| h.parent_loop().is_none()).count();
        assert_eq!(found, free, "{arcs} {layers}");
    }
}

/// `V = 2`, `E = 3` and `F = 3`, a volume of 4 pi * 5 and an area of
/// 4 pi * 5 + 2 * 4 pi.
#[test]
fn one_circle_gives_the_test_cylinder() {
    let built = build_and_check(&upright(1, &[0.0, 5.0]));
    let (world, tolerance) = (test_bodies::world(), Tolerance::default());
    let facts = test_bodies::cylinder(2.0, 5.0, &world, tolerance).unwrap();
    let facts = facts.facts;
    let body = built.body();
    let counts = [
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
    ];
    assert_eq!(counts, [facts.vertices, facts.edges, facts.faces]);
    assert_eq!(counts, [2, 3, 3]);
    assert_close(volume(&built), 20.0 * PI);
    assert_close(area(body), 28.0 * PI);
}

/// One closed edge or several arcs give the same solid.
#[test]
fn a_circle_in_arcs_has_the_volume_of_the_whole() {
    for arcs in [2, 3] {
        let built = build_and_check(&upright(arcs, &[0.0, 5.0]));
        assert_close(volume(&built), 20.0 * PI);
        assert_close(area(built.body()), 28.0 * PI);
    }
}

/// A round side and a flat one, against the same body made another way.
#[test]
fn half_a_cylinder_has_each_side_on_its_own_surface() {
    let (world, tolerance) = (test_bodies::world(), Tolerance::default());
    let facts = test_bodies::half_cylinder(2.0, 3.0, &world, tolerance).unwrap();
    let facts = facts.facts;
    for heights in [&[0.0, 3.0][..], &[0.0, 1.0, 3.0], &[0.0, -3.0]] {
        let half = Half(upright(2, heights));
        layered_sheet::build_and_check(&half);
        let built = build_and_check(&half);
        assert_close(volume(&built).abs(), facts.volume);
        assert_close(area(built.body()), facts.area);
    }
    let built = build(Half(upright(2, &[0.0, 3.0])).parts());
    let body = built.body();
    let counts = [
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
    ];
    assert_eq!(counts, [facts.vertices, facts.edges, facts.faces]);
}

/// The upright of a ring of one edge has the side on both its sides: at the
/// end of the turn going up, and at the start coming down.
#[test]
fn one_circle_gives_each_side_a_seam() {
    let built = build_and_check(&flared(1, 2));
    let body = built.body();
    for layer in 0..2 {
        let seam = made(&built, Kind::Edge, LayeredRole::Upright { layer }, Some(0));
        let seam = body.edges().get(body.edges().handle(seam.id).unwrap());
        let up = body.halfedges().get(seam.unwrap().halfedge()).unwrap();
        let down = body.halfedges().get(up.twin()).unwrap();
        assert_eq!(up.parent_loop(), down.parent_loop());
        let [up, down] = [up, down].map(|h| h.pcurve().unwrap().evaluate(0.0).unwrap().u);
        assert_eq!([up, down], [TAU, 0.0]);
    }
}

#[test]
fn a_seam_with_its_pcurves_swapped_is_refused_by_the_check() {
    let mut parts = upright(1, &[0.0, 5.0]).parts();
    let seam = &mut parts.uprights[0];
    std::mem::swap(&mut seam.along, &mut seam.against);
    let built = build(parts);
    let side = made(&built, Kind::Face, LayeredRole::Side { layer: 0 }, Some(0));
    assert_eq!(refused_loop(&built), (Fault::DegenerateLoop, side));
}

/// The loop still winds the right way, so only the geometric check finds that
/// it does not close: by a full turn, 2 pi * 2.
#[test]
fn a_seam_with_one_pcurve_twice_is_refused_by_the_geometric_check() {
    let at_the_end = |seam: &mut EdgeGeometry| seam.against = seam.along.clone();
    let at_the_start = |seam: &mut EdgeGeometry| seam.along = seam.against.clone();
    for spoil in [&at_the_end as &dyn Fn(&mut EdgeGeometry), &at_the_start] {
        let mut parts = upright(1, &[0.0, 5.0]).parts();
        spoil(&mut parts.uprights[0]);
        let misfit = misfit(&build(parts));
        assert_eq!(misfit.kind, MisfitKind::PcurvesApart);
        assert_close(misfit.distance, 4.0 * PI);
    }
}

/// A circle that starts a quarter turn away from the ring's point.
#[test]
fn a_closed_edge_must_start_at_the_foot_of_the_seam() {
    for end in [false, true] {
        let round = upright(1, &[0.0, 5.0]);
        let mut parts = round.parts();
        let y = Vector3::new(0.0, 1.0, 0.0);
        let (ring, height) = if end {
            (&mut parts.end, 5.0)
        } else {
            (&mut parts.start, 0.0)
        };
        let turned = level(height, 1.0);
        let tolerance = Tolerance::default();
        let turned = Frame::new(turned.origin(), turned.z_axis(), y, tolerance).unwrap();
        let circle = Circle::new(turned, 2.0, ParameterRange::FULL_TURN, tolerance);
        ring.1[0].curve = Arc::new(circle.unwrap());
        let misfit = misfit(&build(parts));
        assert_eq!(misfit.kind, MisfitKind::VertexOffCurve);
        assert_close(misfit.distance, 2.0 * SQRT_2);
    }
}

/// Stacking downwards turns the solid inside out. `invert` puts it right, with
/// its report still true.
#[test]
fn a_round_stack_downwards_is_inside_out() {
    for arcs in [1, 2] {
        let round = upright(arcs, &[0.0, -5.0, -7.0]);
        layered_sheet::build_and_check(&round);
        let built = build_and_check(&round);
        assert_close(volume(&built), -28.0 * PI);
        let (mut body, report) = built.into_parts();
        body.invert().unwrap();
        body.validate_geometry(Tolerance::default()).unwrap();
        let volume = body.volume(&MeasureOptions::default()).unwrap();
        assert_close(volume.value(), 28.0 * PI);
        report.check(&[], &Inventory::of(&body), arcs).unwrap();
    }
}

/// Two straight edges between the same two points enclose nothing. A solid has
/// no winding there. A sheet passes as two faces back to back, since nothing
/// checks that faces do not overlap.
#[test]
fn two_straight_edges_make_a_sheet_and_no_solid() {
    for layers in [1, 2] {
        let flat = zigzag(2, layers);
        layered_sheet::build_and_check(&flat);
        let solid = build(flat.parts());
        let cap = made(&solid, Kind::Face, LayeredRole::StartCap, None);
        assert_eq!(refused_loop(&solid), (Fault::DegenerateLoop, cap));
    }
}

/// Cones whose apex is given as a ring, at either end. The cap there shows it
/// in a solid, but a sheet passes every check.
#[test]
fn a_ring_that_stays_at_one_point_is_refused_only_at_a_cap() {
    let point = [0.0, 3.0];
    for arcs in [1, 2, 3] {
        for (rings, role) in [
            ([point, [2.0, 6.0]], LayeredRole::StartCap),
            ([[2.0, 0.0], point], LayeredRole::EndCap),
        ] {
            let rings = rings.to_vec();
            let cone = Round { arcs, rings };
            layered_sheet::build_and_check(&cone);
            let solid = build(cone.parts());
            let cap = made(&solid, Kind::Face, role, None);
            assert_eq!(refused_loop(&solid), (Fault::LoopTooThin, cap));
        }
    }
}

/// Two cones tip to tip. No cap is there to show the point between them, so a
/// solid passes every check too, with the volume of both: 2 * 4 pi * 3 / 3.
#[test]
fn a_ring_that_stays_at_one_point_passes_inside_a_solid() {
    for arcs in [1, 2, 3] {
        let rings = vec![[2.0, 0.0], [0.0, 3.0], [2.0, 6.0]];
        let tips = Round { arcs, rings };
        layered_sheet::build_and_check(&tips);
        assert_close(volume(&build_and_check(&tips)), 8.0 * PI);
    }
}

/// A point end given as one, with no edges, does not match the other ring.
#[test]
fn a_ring_of_one_point_without_edges_is_refused() {
    let message = |arcs, spoil: &dyn Fn(&mut Parts)| {
        let mut parts = upright(arcs, &[0.0, 5.0]).parts();
        spoil(&mut parts);
        let error = parts.build(IdSource::new()).unwrap_err();
        assert!(matches!(error, LayeredError::WrongCount { .. }));
        error.to_string()
    };
    let start = message(1, &|parts| parts.start.1.clear());
    assert_eq!(start, "0 edges of ring 0, expected 1");
    let end = message(1, &|parts| parts.end.1.clear());
    assert_eq!(end, "0 edges of ring 1, expected 1");
    let end = message(3, &|parts| {
        parts.end.0.truncate(1);
        parts.end.1.clear();
    });
    assert_eq!(end, "1 points of ring 1, expected 3");
}
