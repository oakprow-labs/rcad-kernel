//! The layered builder: capped solids of one layer, on prisms whose faces are
//! all planes.

use geometry::{Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3};
use kernel::{
    EntityRef, Entry, Inventory, Kind, LayeredBody, LayeredError, LayeredGeometry, LayeredPart,
    LayeredRing, LayeredRole, LayeredSides, LayeredSurface, build_layered,
};
use numeric::Tolerance;
use std::collections::BTreeSet;
use std::sync::Arc;
use topology::{BodyKind, EdgeGeometry, IdSource, MeasureOptions, TopologyError};

/// A corner outline on z = 0, anticlockwise seen from above, and the vector it
/// is carried along.
struct Prism {
    outline: Vec<[f64; 2]>,
    along: Vector3,
    /// The face, by role and segment, whose surface has its normal pointing
    /// into the solid. A cap's segment is 0.
    inward: Option<(LayeredRole, usize)>,
}

/// The four parts of the builder's input, so that a test can spoil one.
struct Parts {
    start: (Vec<Point3>, Vec<EdgeGeometry>),
    end: (Vec<Point3>, Vec<EdgeGeometry>),
    uprights: Vec<EdgeGeometry>,
    sides: Vec<LayeredSurface>,
    caps: [LayeredSurface; 2],
}

impl Parts {
    fn build(self, ids: IdSource) -> Result<LayeredBody, LayeredError> {
        let [start_cap, end_cap] = self.caps;
        let start = LayeredRing::new(self.start.0, self.start.1);
        let sides = LayeredSides::new(self.uprights, self.sides);
        let end = LayeredRing::new(self.end.0, self.end.1);
        let geometry = LayeredGeometry::solid(start, start_cap, sides, end, end_cap);
        build_layered(geometry, ids)
    }
}

fn regular(corners: usize) -> Vec<[f64; 2]> {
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

fn prism(outline: Vec<[f64; 2]>, along: [f64; 3]) -> Prism {
    Prism {
        outline,
        along: Vector3::new(along[0], along[1], along[2]),
        inward: None,
    }
}

impl Prism {
    fn count(&self) -> usize {
        self.outline.len()
    }

    /// Corner `i` of ring 0 or 1.
    fn corner(&self, i: usize, ring: usize) -> Point3 {
        let [x, y] = self.outline[i % self.count()];
        Point3::new(x, y, 0.0) + self.along * ring as f64
    }

    fn volume(&self) -> f64 {
        let n = self.count();
        let twice: f64 = (0..n)
            .map(|i| {
                let ([ax, ay], [bx, by]) = (self.outline[i], self.outline[(i + 1) % n]);
                ax * by - bx * ay
            })
            .sum();
        twice / 2.0 * self.along.z
    }

    /// The plane of a face, as a frame with z out of the solid or into it.
    fn frame(&self, role: LayeredRole, segment: usize) -> (Frame, bool) {
        let up = Vector3::new(0.0, 0.0, 1.0);
        let step = |i: usize| self.corner(i + 1, 0) - self.corner(i, 0);
        let (origin, out, x) = match role {
            LayeredRole::StartCap => (self.corner(0, 0), up * -1.0, step(0)),
            LayeredRole::EndCap => (self.corner(0, 1), up, step(0)),
            _ => {
                let step = step(segment);
                (self.corner(segment, 0), step.cross(self.along), step)
            }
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

    fn parts(&self) -> Parts {
        const SIDE: LayeredRole = LayeredRole::Side { layer: 0 };
        let n = self.count();
        let ring = |ring: usize| {
            let points = (0..n).map(|i| self.corner(i, ring)).collect();
            let edges = (0..n).map(|i| {
                let (left, right) = if ring == 0 {
                    ((SIDE, i), (LayeredRole::StartCap, 0))
                } else {
                    ((LayeredRole::EndCap, 0), (SIDE, i))
                };
                self.edge(self.corner(i, ring), self.corner(i + 1, ring), left, right)
            });
            (points, edges.collect())
        };
        Parts {
            start: ring(0),
            end: ring(1),
            uprights: (0..n)
                .map(|i| {
                    let before = (SIDE, (i + n - 1) % n);
                    self.edge(self.corner(i, 0), self.corner(i, 1), before, (SIDE, i))
                })
                .collect(),
            sides: (0..n).map(|i| self.surface(SIDE, i)).collect(),
            caps: [LayeredRole::StartCap, LayeredRole::EndCap].map(|role| self.surface(role, 0)),
        }
    }
}

/// Counts by formula, `validate()`, the geometric check, the volume and the
/// report's checker.
fn check(prism: &Prism, built: &LayeredBody) {
    let n = prism.count();
    let body = built.body();
    let counts = (
        body.vertices().len(),
        body.edges().len(),
        body.faces().len(),
        body.loops().len(),
        body.shells().len(),
    );
    assert_eq!(counts, (2 * n, 3 * n, n + 2, n + 2, 1));
    assert_eq!(body.kind(), BodyKind::Solid);
    body.validate(Tolerance::default()).unwrap();
    body.validate_geometry(Tolerance::default()).unwrap();
    let volume = body.volume(&MeasureOptions::default()).unwrap().value();
    let expected = prism.volume();
    assert!(
        (volume - expected).abs() <= 1e-9 * expected,
        "{volume} {expected}"
    );
    let inventory = Inventory::of(body);
    built.report().check(&[], &inventory, n).unwrap();
}

/// The ID of the one entity made for `role` and entry `index` of the request.
fn made(built: &LayeredBody, kind: Kind, role: LayeredRole, index: Option<usize>) -> EntityRef {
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
/// vertex by position, and every edge and face by the vertices round it.
fn check_report(prism: &Prism, built: &LayeredBody) {
    let n = prism.count();
    let body = built.body();
    let vertex = |ring: usize, i: usize| {
        let role = LayeredRole::RingVertex { ring };
        made(built, Kind::Vertex, role, Some(i % n)).id
    };
    for ring in 0..2 {
        for i in 0..n {
            let handle = body.vertices().handle(vertex(ring, i)).unwrap();
            let position = body.vertices().get(handle).unwrap().position();
            assert_eq!(position, prism.corner(i, ring));
        }
    }
    let ends = |role, i| {
        let id = made(built, Kind::Edge, role, Some(i)).id;
        let edge = body.edges().handle(id).unwrap();
        let out = body.edges().get(edge).unwrap().halfedge();
        let out = body.halfedges().get(out).unwrap();
        let back = body.halfedges().get(out.twin()).unwrap();
        [out, back].map(|h| body.vertices().id(h.origin()).unwrap())
    };
    let round = |role, index| {
        let id = made(built, Kind::Face, role, index).id;
        let face = body.faces().handle(id).unwrap();
        body.halfedges()
            .iter()
            .filter(|(_, h)| {
                let bound = body.loops().get(h.parent_loop().unwrap()).unwrap();
                bound.face() == face
            })
            .map(|(_, h)| body.vertices().id(h.origin()).unwrap())
            .collect::<BTreeSet<_>>()
    };
    let layer = 0;
    for i in 0..n {
        for ring in 0..2 {
            let role = LayeredRole::RingEdge { ring };
            assert_eq!(ends(role, i), [vertex(ring, i), vertex(ring, i + 1)]);
        }
        let role = LayeredRole::Upright { layer };
        assert_eq!(ends(role, i), [vertex(0, i), vertex(1, i)]);
        let corners = [
            vertex(0, i),
            vertex(0, i + 1),
            vertex(1, i),
            vertex(1, i + 1),
        ];
        assert_eq!(round(LayeredRole::Side { layer }, Some(i)), corners.into());
    }
    for (role, ring) in [(LayeredRole::StartCap, 0), (LayeredRole::EndCap, 1)] {
        assert_eq!(round(role, None), (0..n).map(|i| vertex(ring, i)).collect());
    }
}

fn build_and_check(prism: &Prism) -> LayeredBody {
    let built = prism.parts().build(IdSource::new()).unwrap();
    check(prism, &built);
    check_report(prism, &built);
    built
}

/// Three segments are the fewest accepted.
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

/// Stacking downwards turns the whole solid inside out: only the sign of the
/// volume shows it.
#[test]
fn an_inside_out_solid_passes_the_checks_with_a_negative_volume() {
    let outline = vec![[0.0, 0.0], [2.0, 0.0], [2.0, 3.0], [0.0, 3.0]];
    let prism = prism(outline, [0.0, 0.0, -5.0]);
    let built = prism.parts().build(IdSource::new()).unwrap();
    let body = built.body();
    body.validate(Tolerance::default()).unwrap();
    body.validate_geometry(Tolerance::default()).unwrap();
    let volume = body.volume(&MeasureOptions::default()).unwrap().value();
    assert!((volume + 30.0).abs() <= 1e-9 * 30.0);
}

#[test]
fn fewer_than_three_segments_are_refused() {
    for segments in [0, 1, 2] {
        let mut parts = prism(regular(3), [0.0, 0.0, 2.0]).parts();
        for (points, edges) in [&mut parts.start, &mut parts.end] {
            points.truncate(segments);
            edges.truncate(segments);
        }
        parts.uprights.truncate(segments);
        parts.sides.truncate(segments);
        let error = parts.build(IdSource::new()).unwrap_err();
        let message = format!("ring has {segments} segments, expected at least 3");
        assert!(matches!(error, LayeredError::TooFewSegments { .. }));
        assert_eq!(error.to_string(), message);
    }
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
