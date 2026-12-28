//! The layered builder: capped solids of one layer, on prisms whose faces are
//! all planes. Its helpers describe any number of layers, for
//! `layered_stack.rs`, sheets, for `layered_sheet.rs`, and any stack of rings,
//! for `layered_small.rs`.

use geometry::{Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use rcad_kernel::{
    EntityRef, Entry, Inventory, Kind, LayeredBody, LayeredError, LayeredGeometry, LayeredPart,
    LayeredRing, LayeredRole, LayeredSides, LayeredSurface, build_layered,
};
use std::collections::BTreeSet;
use std::sync::Arc;
use topology::{
    Body, BodyKind, EdgeGeometry, GeometricError, IdSource, MeasureOptions, TopologyError,
};

/// A stack of rings that the checks can compare a body with.
pub trait Stack {
    /// The number of points in each ring.
    fn count(&self) -> usize;
    fn layers(&self) -> usize;
    /// Point `i` of a ring, where point `count()` is point 0 again.
    fn corner(&self, i: usize, ring: usize) -> Point3;
    fn volume(&self) -> f64;
    fn parts(&self) -> Parts;
}

/// A corner outline on z = 0, anticlockwise seen from above, and the rings
/// made from it.
pub struct Prism {
    pub outline: Vec<[f64; 2]>,
    /// How much each ring scales the outline, and then how far it moves it.
    pub rings: Vec<(f64, Vector3)>,
    /// The face, by role and segment, whose surface has its normal pointing
    /// into the solid. A cap's segment is 0.
    pub inward: Option<(LayeredRole, usize)>,
    /// Draws the p-curves of every layer on the planes of layer 0.
    pub flush: bool,
}

pub type Ring = (Vec<Point3>, Vec<EdgeGeometry>);

/// The parts of the builder's input, so that a test can spoil one.
pub struct Parts {
    pub start: Ring,
    pub end: Ring,
    pub uprights: Vec<EdgeGeometry>,
    pub sides: Vec<LayeredSurface>,
    pub caps: [LayeredSurface; 2],
    /// The layers past `end`.
    pub more: Vec<Layer>,
}

pub struct Layer {
    pub uprights: Vec<EdgeGeometry>,
    pub sides: Vec<LayeredSurface>,
    pub end: Ring,
}

/// Every body is built here, and has its report checked.
impl Parts {
    pub fn build(self, ids: IdSource) -> Result<LayeredBody, LayeredError> {
        self.build_as(BodyKind::Solid, ids)
    }

    /// Without the caps.
    pub fn build_sheet(self, ids: IdSource) -> Result<LayeredBody, LayeredError> {
        self.build_as(BodyKind::Sheet, ids)
    }

    fn build_as(self, kind: BodyKind, ids: IdSource) -> Result<LayeredBody, LayeredError> {
        let segments = self.start.0.len();
        let [start_cap, end_cap] = self.caps;
        let start = LayeredRing::new(self.start.0, self.start.1);
        let sides = LayeredSides::new(self.uprights, self.sides);
        let end = LayeredRing::new(self.end.0, self.end.1);
        let mut geometry = match kind {
            BodyKind::Sheet => LayeredGeometry::sheet(start, sides, end),
            _ => LayeredGeometry::solid(start, start_cap, sides, end, end_cap),
        };
        for layer in self.more {
            let sides = LayeredSides::new(layer.uprights, layer.sides);
            geometry = geometry.with_layer(sides, LayeredRing::new(layer.end.0, layer.end.1));
        }
        let built = build_layered(geometry, ids)?;
        let inventory = Inventory::of(built.body());
        built.report().check(&[], &inventory, segments).unwrap();
        Ok(built)
    }
}

pub fn regular(corners: usize) -> Vec<[f64; 2]> {
    (0..corners)
        .map(|i| {
            let angle = std::f64::consts::TAU * i as f64 / corners as f64;
            [3.0 * angle.cos(), 3.0 * angle.sin()]
        })
        .collect()
}

/// An outline with a corner that turns the other way.
fn l_shape() -> Vec<[f64; 2]> {
    vec![
        [0.0, 0.0],
        [4.0, 0.0],
        [4.0, 1.0],
        [1.0, 1.0],
        [1.0, 3.0],
        [0.0, 3.0],
    ]
}

/// The outline carried along a vector, in one layer.
fn prism(outline: Vec<[f64; 2]>, along: [f64; 3]) -> Prism {
    stack(outline, &[(1.0, [0.0; 3]), (1.0, along)])
}

pub fn stack(outline: Vec<[f64; 2]>, rings: &[(f64, [f64; 3])]) -> Prism {
    let rings = rings
        .iter()
        .map(|&(scale, [x, y, z])| (scale, Vector3::new(x, y, z)));
    Prism {
        outline,
        rings: rings.collect(),
        inward: None,
        flush: false,
    }
}

impl Stack for Prism {
    fn count(&self) -> usize {
        self.outline.len()
    }

    fn layers(&self) -> usize {
        self.rings.len() - 1
    }

    fn corner(&self, i: usize, ring: usize) -> Point3 {
        let [x, y] = self.outline[i % self.count()];
        let (scale, shift) = self.rings[ring];
        Point3::new(scale * x, scale * y, 0.0) + shift
    }

    /// The outline's area times the integral of the square of the scale, which
    /// is linear in z, over each layer.
    fn volume(&self) -> f64 {
        let n = self.count();
        let twice: f64 = (0..n)
            .map(|i| {
                let ([ax, ay], [bx, by]) = (self.outline[i], self.outline[(i + 1) % n]);
                ax * by - bx * ay
            })
            .sum();
        let layer = |pair: &[(f64, Vector3)]| {
            let ((a, from), (b, to)) = (pair[0], pair[1]);
            (to.z - from.z) * (a * a + a * b + b * b) / 3.0
        };
        twice / 2.0 * self.rings.windows(2).map(layer).sum::<f64>()
    }

    fn parts(&self) -> Parts {
        let first = self.layer(0);
        Parts {
            start: self.ring(0),
            end: first.end,
            uprights: first.uprights,
            sides: first.sides,
            caps: [LayeredRole::StartCap, LayeredRole::EndCap].map(|role| self.surface(role, 0)),
            more: (1..self.layers()).map(|layer| self.layer(layer)).collect(),
        }
    }
}

impl Prism {
    /// The plane of a face, as a frame with z out of the solid or into it.
    fn frame(&self, role: LayeredRole, segment: usize) -> (Frame, bool) {
        let up = Vector3::new(0.0, 0.0, 1.0);
        let step = |i: usize| self.corner(i + 1, 0) - self.corner(i, 0);
        let (origin, out, x) = match role {
            LayeredRole::StartCap => (self.corner(0, 0), up * -1.0, step(0)),
            LayeredRole::EndCap => (self.corner(0, self.layers()), up, step(0)),
            LayeredRole::Side { layer } => {
                let ring = if self.flush { 0 } else { layer };
                let foot = self.corner(segment, ring);
                let rise = self.corner(segment, ring + 1) - foot;
                (foot, step(segment).cross(rise), step(segment))
            }
            _ => unreachable!("{role:?} is not a face"),
        };
        let same_sense = self.inward != Some((role, segment));
        let z = if same_sense { out } else { out * -1.0 };
        let frame = Frame::new(origin, z, x, Tolerance::default()).unwrap();
        (frame, same_sense)
    }

    fn surface(&self, role: LayeredRole, segment: usize) -> LayeredSurface {
        let (frame, same_sense) = self.frame(role, segment);
        let reach = ParameterRange::new(-50.0, 50.0).unwrap();
        let plane = Plane::new(frame, reach, reach, Tolerance::default()).unwrap();
        LayeredSurface::new(Arc::new(plane), same_sense)
    }

    /// The line between two corners, with its p-curves on the face to its left
    /// and the face to its right, seen from outside.
    fn edge(
        &self,
        from: Point3,
        to: Point3,
        left: (LayeredRole, usize),
        right: (LayeredRole, usize),
    ) -> EdgeGeometry {
        let line = Line::between(from, to, Tolerance::default()).unwrap();
        let length = (to - from).length();
        let parameter = ParameterRange::new(0.0, length).unwrap();
        let on = |(role, segment)| {
            let (frame, _) = self.frame(role, segment);
            let uv = |p: Point3| {
                let offset = p - frame.origin();
                [offset.dot(frame.x_axis()), offset.dot(frame.y_axis())]
            };
            let ([au, av], [bu, bv]) = (uv(from), uv(to));
            let velocity = Vector2::new((bu - au) / length, (bv - av) / length);
            Arc::new(Line2::new(Point2::new(au, av), velocity, parameter).unwrap())
        };
        EdgeGeometry {
            curve: Arc::new(line),
            along: on(left),
            against: on(right),
        }
    }

    fn ring(&self, ring: usize) -> Ring {
        let n = self.count();
        let points = (0..n).map(|i| self.corner(i, ring)).collect();
        let edges = (0..n).map(|i| {
            let left = if ring == self.layers() {
                (LayeredRole::EndCap, 0)
            } else {
                (LayeredRole::Side { layer: ring }, i)
            };
            let right = if ring == 0 {
                (LayeredRole::StartCap, 0)
            } else {
                (LayeredRole::Side { layer: ring - 1 }, i)
            };
            self.edge(self.corner(i, ring), self.corner(i + 1, ring), left, right)
        });
        (points, edges.collect())
    }

    fn layer(&self, layer: usize) -> Layer {
        let n = self.count();
        let side = LayeredRole::Side { layer };
        let upright = |i| {
            let (from, to) = (self.corner(i, layer), self.corner(i, layer + 1));
            self.edge(from, to, (side, (i + n - 1) % n), (side, i))
        };
        Layer {
            uprights: (0..n).map(upright).collect(),
            sides: (0..n).map(|i| self.surface(side, i)).collect(),
            end: self.ring(layer + 1),
        }
    }
}

/// Counts by formula, `validate()`, the geometric check and the volume.
fn check(prism: &impl Stack, built: &LayeredBody) {
    let (n, m) = (prism.count(), prism.layers());
    let body = built.body();
    let counts = (
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
        body.loops().len(),
        body.shells().len(),
    );
    let faces = n * m + 2;
    assert_eq!(counts, (n * (m + 1), n * (2 * m + 1), faces, faces, 1));
    assert_eq!(body.kind(), BodyKind::Solid);
    body.validate(Tolerance::default()).unwrap();
    let (volume, expected) = (volume(built), prism.volume());
    assert_eq!(is_right_way_out(body), expected > 0.0);
    assert!(
        (volume - expected).abs() <= 1e-9 * expected.abs(),
        "{volume} {expected}"
    );
}

/// Whether the solid passes `validate_geometry`, or is only inside out.
fn is_right_way_out(body: &Body) -> bool {
    match body.validate_geometry(Tolerance::default()) {
        Ok(()) => true,
        Err(GeometricError::ShellInsideOut { .. }) => false,
        Err(error) => panic!("{error}"),
    }
}

pub fn volume(built: &LayeredBody) -> f64 {
    let volume = built.body().volume(&MeasureOptions::default()).unwrap();
    volume.value()
}

/// The ID of the one entity made for `role` and entry `index` of the request.
pub fn made(built: &LayeredBody, kind: Kind, role: LayeredRole, index: Option<usize>) -> EntityRef {
    let expected = Entry::Made {
        role,
        from: BTreeSet::new(),
        request: index.into_iter().collect(),
    };
    let found: Vec<_> = built
        .report()
        .entries()
        .filter(|(entity, entry)| entity.kind == kind && **entry == expected)
        .map(|(entity, _)| entity)
        .collect();
    assert_eq!(found.len(), 1, "{kind:?} {role:?} {index:?}");
    found[0]
}

/// Each entry of the report against where its entity is in the body: every
/// vertex by position, every edge by its ends and the faces on its two sides,
/// and every face by the vertices round it.
pub fn check_report(prism: &impl Stack, built: &LayeredBody) {
    let (n, m) = (prism.count(), prism.layers());
    let body = built.body();
    let vertex = |ring: usize, i: usize| {
        let role = LayeredRole::RingVertex { ring };
        made(built, Kind::Vertex, role, Some(i % n)).id
    };
    for ring in 0..=m {
        for i in 0..n {
            let handle = body.vertices().handle(vertex(ring, i)).unwrap();
            let position = body.vertices().get(handle).unwrap().position();
            assert_eq!(position, prism.corner(i, ring));
        }
    }
    let halfedges = |role, i| {
        let id = made(built, Kind::Edge, role, Some(i)).id;
        let edge = body.edges().handle(id).unwrap();
        let out = body.edges().get(edge).unwrap().halfedge();
        let out = body.halfedges().get(out).unwrap();
        let back = body.halfedges().get(out.twin()).unwrap();
        [out, back]
    };
    let ends = |role, i| halfedges(role, i).map(|h| body.vertices().id(h.origin()).unwrap());
    let beside = |role, i| {
        halfedges(role, i).map(|h| {
            let bound = body.loops().get(h.parent_loop()?).unwrap();
            Some(body.faces().id(bound.face()).unwrap())
        })
    };
    let cap = |role| {
        let capped = body.kind() == BodyKind::Solid;
        capped.then(|| made(built, Kind::Face, role, None).id)
    };
    let side = |layer, i| {
        let role = LayeredRole::Side { layer };
        Some(made(built, Kind::Face, role, Some(i % n)).id)
    };
    let round = |role, index| {
        let id = made(built, Kind::Face, role, index).id;
        let face = body.faces().handle(id).unwrap();
        body.halfedges()
            .iter()
            .filter(|(_, h)| {
                let bound = h
                    .parent_loop()
                    .map(|bound| body.loops().get(bound).unwrap());
                bound.is_some_and(|bound| bound.face() == face)
            })
            .map(|(_, h)| body.vertices().id(h.origin()).unwrap())
            .collect::<BTreeSet<_>>()
    };
    for i in 0..n {
        for ring in 0..=m {
            let role = LayeredRole::RingEdge { ring };
            assert_eq!(ends(role, i), [vertex(ring, i), vertex(ring, i + 1)]);
            let after = if ring < m {
                side(ring, i)
            } else {
                cap(LayeredRole::EndCap)
            };
            let before = match ring.checked_sub(1) {
                Some(layer) => side(layer, i),
                None => cap(LayeredRole::StartCap),
            };
            assert_eq!(beside(role, i), [after, before]);
        }
        for layer in 0..m {
            let role = LayeredRole::Upright { layer };
            assert_eq!(ends(role, i), [vertex(layer, i), vertex(layer + 1, i)]);
            assert_eq!(beside(role, i), [side(layer, i + n - 1), side(layer, i)]);
            let corners = [
                vertex(layer, i),
                vertex(layer, i + 1),
                vertex(layer + 1, i),
                vertex(layer + 1, i + 1),
            ];
            assert_eq!(round(LayeredRole::Side { layer }, Some(i)), corners.into());
        }
    }
    if body.kind() == BodyKind::Sheet {
        return;
    }
    for (role, ring) in [(LayeredRole::StartCap, 0), (LayeredRole::EndCap, m)] {
        assert_eq!(round(role, None), (0..n).map(|i| vertex(ring, i)).collect());
    }
}

pub fn build_and_check(prism: &impl Stack) -> LayeredBody {
    let built = prism.parts().build(IdSource::new()).unwrap();
    check(prism, &built);
    check_report(prism, &built);
    built
}

/// One and two are in `layered_small.rs`.
#[test]
fn three_segments_and_more() {
    for n in [3, 4, 5, 17] {
        build_and_check(&prism(regular(n), [0.0, 0.0, 2.0]));
    }
}

#[test]
fn a_box_has_the_counts_of_the_test_box() {
    let outline = vec![[0.0, 0.0], [2.0, 0.0], [2.0, 3.0], [0.0, 3.0]];
    let built = build_and_check(&prism(outline, [0.0, 0.0, 5.0]));
    let (size, tolerance) = ([2.0, 3.0, 5.0], Tolerance::default());
    let expected = test_bodies::block(size, &test_bodies::world(), tolerance).unwrap();
    for kind in [Kind::Vertex, Kind::Edge, Kind::Face] {
        let count = |body| Inventory::of(body).count(kind);
        assert_eq!(count(built.body()), count(&expected.body));
    }
}

#[test]
fn a_reflex_corner_and_leaning_sides() {
    build_and_check(&prism(l_shape(), [0.5, -0.75, 2.0]));
}

/// Each face keeps the sense given for it: turning one plane round, with its
/// p-curves, leaves the solid the same.
#[test]
fn surfaces_facing_into_the_solid() {
    let sides = (0..4).map(|i| (LayeredRole::Side { layer: 0 }, i, Some(i)));
    let caps = [LayeredRole::StartCap, LayeredRole::EndCap].map(|role| (role, 0, None));
    for (role, segment, index) in sides.chain(caps) {
        let mut prism = prism(regular(4), [0.0, 0.0, 2.0]);
        prism.inward = Some((role, segment));
        let built = build_and_check(&prism);
        let turned = made(&built, Kind::Face, role, index).id;
        let faces = built.body().faces();
        for (handle, face) in faces.iter() {
            assert_eq!(face.same_sense(), faces.id(handle).unwrap() != turned);
        }
    }
}

/// Stacking downwards turns the whole solid inside out. `validate` passes, and
/// `validate_geometry` finds the sign of the volume.
#[test]
fn an_inside_out_solid_passes_the_checks_with_a_negative_volume() {
    let outline = vec![[0.0, 0.0], [2.0, 0.0], [2.0, 3.0], [0.0, 3.0]];
    let prism = prism(outline, [0.0, 0.0, -5.0]);
    let built = prism.parts().build(IdSource::new()).unwrap();
    let body = built.body();
    body.validate(Tolerance::default()).unwrap();
    assert!(!is_right_way_out(body));
    let volume = body.volume(&MeasureOptions::default()).unwrap().value();
    assert!((volume + 30.0).abs() <= 1e-9 * 30.0);
}

#[test]
fn a_ring_without_points_is_refused() {
    let mut parts = prism(regular(3), [0.0, 0.0, 2.0]).parts();
    for (points, edges) in [&mut parts.start, &mut parts.end] {
        points.clear();
        edges.clear();
    }
    parts.uprights.clear();
    parts.sides.clear();
    let error = parts.build(IdSource::new()).unwrap_err();
    assert!(matches!(error, LayeredError::TooFewSegments { .. }));
    let message = "ring has 0 segments, expected at least 1";
    assert_eq!(error.to_string(), message);
}

/// One too few and one too many of each list, against the start ring's points.
#[test]
fn lists_of_different_lengths_are_refused() {
    let parts = |n| prism(regular(n), [0.0, 0.0, 2.0]).parts();
    for count in [4, 6] {
        let spoilt = [
            (LayeredPart::RingEdges { ring: 0 }, "edges of ring 0"),
            (LayeredPart::RingPoints { ring: 1 }, "points of ring 1"),
            (LayeredPart::RingEdges { ring: 1 }, "edges of ring 1"),
            (LayeredPart::Uprights { layer: 0 }, "uprights of layer 0"),
            (LayeredPart::Sides { layer: 0 }, "sides of layer 0"),
        ];
        for (expected, name) in spoilt {
            let (mut given, other) = (parts(5), parts(count));
            match expected {
                LayeredPart::RingEdges { ring: 0 } => given.start.1 = other.start.1,
                LayeredPart::RingPoints { .. } => given.end.0 = other.end.0,
                LayeredPart::RingEdges { .. } => given.end.1 = other.end.1,
                LayeredPart::Uprights { .. } => given.uprights = other.uprights,
                _ => given.sides = other.sides,
            }
            let error = given.build(IdSource::new()).unwrap_err();
            assert!(matches!(error, LayeredError::WrongCount { part, .. } if part == expected));
            assert_eq!(error.to_string(), format!("{count} {name}, expected 5"));
        }
    }
}

#[test]
fn a_failed_operator_is_passed_on() {
    for (ring, i) in [(0, 0), (0, 2), (1, 0), (1, 2)] {
        let mut parts = prism(regular(3), [0.0, 0.0, 2.0]).parts();
        [&mut parts.start.0, &mut parts.end.0][ring][i].x = f64::NAN;
        let error = parts.build(IdSource::new()).unwrap_err();
        assert_eq!(error, TopologyError::NonFinitePosition.into());
    }
}

/// Bodies of one model must not share IDs.
#[test]
fn ids_come_from_the_source_given() {
    let ids = IdSource::new();
    let prism = prism(regular(3), [0.0, 0.0, 2.0]);
    let first = prism.parts().build(ids.clone()).unwrap();
    let last = ids.last().unwrap();
    let (body, report) = prism.parts().build(ids).unwrap().into_parts();
    assert!(Inventory::of(first.body()).iter().all(|e| e.id <= last));
    assert!(Inventory::of(&body).iter().all(|e| e.id > last));
    report.check(&[], &Inventory::of(&body), 3).unwrap();
}
