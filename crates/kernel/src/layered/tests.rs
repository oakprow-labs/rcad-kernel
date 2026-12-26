//! Holes through several layers, which no operation makes yet, and wrong lists in
//! them, and rings that are points. Extruded profiles with holes are tested in
//! `tests/extrude_holes.rs`, and lofts to a point in `tests/loft_point.rs`.

use super::*;
use crate::{Inventory, Kind};
use geometry::{Frame, Line, Line2, ParameterRange, Plane, Point2, Vector2, Vector3};
use numeric::Tolerance;
use topology::MeasureOptions;

const LAYER_HEIGHT: f64 = 2.0;

/// A polygon whose rings are scaled about its centre, so that no two layers have a
/// plane in common.
struct Walls {
    centre: [f64; 2],
    /// From the centre: anticlockwise for the outer loop, clockwise for a hole.
    corners: Vec<[f64; 2]>,
    /// Of each ring.
    scales: Vec<f64>,
}

impl Walls {
    /// Point `i` of a ring, where the point after the last one is point 0 again.
    fn corner(&self, i: usize, ring: usize) -> Point3 {
        let ([x, y], scale) = (self.corners[i % self.corners.len()], self.scales[ring]);
        let [cx, cy] = self.centre;
        Point3::new(cx + scale * x, cy + scale * y, LAYER_HEIGHT * ring as f64)
    }

    /// Negative for a hole.
    fn volume(&self) -> f64 {
        let next = self.corners.iter().cycle().skip(1);
        let twice: f64 = self
            .corners
            .iter()
            .zip(next)
            .map(|([ax, ay], [bx, by])| ax * by - ay * bx)
            .sum();
        let layers = self.scales.windows(2);
        let layers = layers.map(|s| s[0] * s[0] + s[0] * s[1] + s[1] * s[1]);
        twice / 2.0 * LAYER_HEIGHT / 3.0 * layers.sum::<f64>()
    }

    /// Of side `i`, or for no layer of the cap on ring `ring`.
    fn frame(&self, layer: Option<usize>, i: usize, ring: usize) -> Frame {
        let (origin, x, z) = match layer {
            Some(layer) => {
                let foot = self.corner(i, layer);
                let step = self.corner(i + 1, layer) - foot;
                let rise = self.corner(i, layer + 1) - foot;
                (foot, step, step.cross(rise))
            }
            None => (
                Point3::new(0.0, 0.0, LAYER_HEIGHT * ring as f64),
                Vector3::new(1.0, 0.0, 0.0),
                Vector3::new(0.0, 0.0, 1.0),
            ),
        };
        Frame::new(origin, z, x, Tolerance::default()).unwrap()
    }

    fn ring(&self, ring: usize) -> LayeredRing {
        let n = self.corners.len();
        let edges = (0..n).map(|i| {
            let after = (ring + 1 < self.scales.len()).then_some(ring);
            let on = [after, ring.checked_sub(1)].map(|layer| self.frame(layer, i, ring));
            edge(self.corner(i, ring), self.corner(i + 1, ring), on)
        });
        LayeredRing::new(
            (0..n).map(|i| self.corner(i, ring)).collect(),
            edges.collect(),
        )
    }

    fn tube(&self) -> Tube {
        let n = self.corners.len();
        let layers = (0..self.scales.len() - 1).map(|layer| {
            let frame = |i| self.frame(Some(layer), i, layer);
            let uprights = (0..n).map(|i| {
                let (from, to) = (self.corner(i, layer), self.corner(i, layer + 1));
                edge(from, to, [frame((i + n - 1) % n), frame(i)])
            });
            let sides = (0..n).map(|i| plane(frame(i), true));
            let sides = LayeredSides::new(uprights.collect(), sides.collect());
            (sides, self.ring(layer + 1))
        });
        Tube {
            start: self.ring(0),
            layers: layers.collect(),
        }
    }
}

fn plane(frame: Frame, same_sense: bool) -> LayeredSurface {
    let reach = ParameterRange::new(-50.0, 50.0).unwrap();
    let plane = Plane::new(frame, reach, reach, Tolerance::default()).unwrap();
    LayeredSurface::new(Arc::new(plane), same_sense)
}

/// A line with its p-curves on the planes of two frames: `along`, then `against`.
fn edge(from: Point3, to: Point3, on: [Frame; 2]) -> EdgeGeometry {
    let line = Line::between(from, to, Tolerance::default()).unwrap();
    let length = (to - from).length();
    let domain = ParameterRange::new(0.0, length).unwrap();
    let [along, against] = on.map(|frame| {
        let part = |v: Vector3| (v.dot(frame.x_axis()), v.dot(frame.y_axis()));
        let ((u, v), (du, dv)) = (part(from - frame.origin()), part(to - from));
        let velocity = Vector2::new(du / length, dv / length);
        Arc::new(Line2::new(Point2::new(u, v), velocity, domain).unwrap())
    });
    EdgeGeometry {
        curve: Arc::new(line),
        along,
        against,
    }
}

/// A square with up to two holes in it, each getting wider and narrower.
fn walls(layers: usize, holes: usize) -> Vec<Walls> {
    let scales = |odd: f64| {
        let scale = move |ring: usize| if ring % 2 == 1 { odd } else { 1.0 };
        (0..=layers).map(scale).collect()
    };
    let square = vec![[-6.0, -6.0], [6.0, -6.0], [6.0, 6.0], [-6.0, 6.0]];
    let all = [
        ([0.0, 0.0], square, 1.25),
        (
            [-3.0, 0.0],
            vec![[-1.0, -1.0], [0.0, 1.0], [1.0, -1.0]],
            1.5,
        ),
        (
            [3.0, 1.0],
            vec![
                [1.0, 1.0],
                [1.5, 0.0],
                [0.0, -1.0],
                [-1.0, 0.0],
                [-0.5, 1.0],
            ],
            0.5,
        ),
    ];
    let all = all.into_iter().map(|(centre, corners, odd)| Walls {
        centre,
        corners,
        scales: scales(odd),
    });
    all.take(1 + holes).collect()
}

fn geometry(walls: &[Walls], kind: BodyKind) -> LayeredGeometry {
    let (outer, last) = (&walls[0], walls[0].scales.len() - 1);
    let Tube { start, layers } = outer.tube();
    let ends = [(0, false), (last, true)];
    let caps = ends.map(|(ring, out)| plane(outer.frame(None, 0, ring), out));
    let mut geometry = LayeredGeometry::stack(start, layers, caps);
    if kind == BodyKind::Sheet {
        geometry.caps = None;
    }
    for hole in &walls[1..] {
        let Tube { start, layers } = hole.tube();
        geometry = geometry.with_hole(start, layers);
    }
    geometry
}

fn position(point: Point3) -> [i64; 3] {
    [point.x, point.y, point.z].map(|c| (c * 1e6).round() as i64)
}

/// The report names every vertex, edge and side of every loop by its number, which
/// goes on from one loop to the next.
fn check_names(walls: &[Walls], built: &LayeredBody) {
    let body = built.body();
    let mut found = Vec::new();
    for (entity, entry) in built.report().entries() {
        let Entry::Made { role, request, .. } = entry else {
            panic!("{entry:?}");
        };
        let start = match entity.kind {
            Kind::Vertex => {
                let vertex = body.vertices().handle(entity.id).unwrap();
                body.vertices().get(vertex).unwrap().position()
            }
            Kind::Edge => {
                let edge = body.edges().handle(entity.id).unwrap();
                let curve = body.edges().get(edge).unwrap().curve();
                curve.evaluate(curve.domain().start()).unwrap()
            }
            Kind::Face => {
                let face = body.faces().handle(entity.id).unwrap();
                let surface = body.faces().get(face).unwrap().surface();
                surface.evaluate(0.0, 0.0).unwrap()
            }
        };
        if let Some(&i) = request.first() {
            found.push((*role, i, position(start)));
        }
    }
    let mut expected = Vec::new();
    let mut first = 0;
    for walls in walls {
        for i in 0..walls.corners.len() {
            for ring in 0..walls.scales.len() {
                let (number, start) = (first + i, position(walls.corner(i, ring)));
                expected.push((LayeredRole::RingVertex { ring }, number, start));
                expected.push((LayeredRole::RingEdge { ring }, number, start));
                if ring + 1 < walls.scales.len() {
                    expected.push((LayeredRole::Upright { layer: ring }, number, start));
                    expected.push((LayeredRole::Side { layer: ring }, number, start));
                }
            }
        }
        first += walls.corners.len();
    }
    found.sort();
    expected.sort();
    assert_eq!(found, expected);
    let inventory = Inventory::of(body);
    built.report().check(&[], &inventory, first).unwrap();
}

/// With `n` segments in all, `m` layers and `h` holes: as many faces and edges as
/// without holes, and a loop in each cap for each hole.
#[test]
fn holes_through_several_layers() {
    for (m, h) in [1, 2, 3, 6]
        .into_iter()
        .flat_map(|m| (0..3).map(move |h| (m, h)))
    {
        let walls = walls(m, h);
        let n: usize = walls.iter().map(|walls| walls.corners.len()).sum();
        for (kind, ends, loops, shells) in [
            (BodyKind::Solid, 2, 2 * h, 1),
            (BodyKind::Sheet, 0, 0, 1 + h),
        ] {
            let built = build_layered(geometry(&walls, kind), IdSource::new()).unwrap();
            let body = built.body();
            assert_eq!(body.kind(), kind);
            assert_eq!(body.vertices().len(), n * (m + 1));
            assert_eq!(body.edges().len(), n * (2 * m + 1));
            assert_eq!(body.faces().len(), n * m + ends);
            assert_eq!(body.loops().len(), n * m + ends + loops);
            assert_eq!(body.shells().len(), shells);
            body.validate(Tolerance::default()).unwrap();
            body.validate_geometry(Tolerance::default()).unwrap();
            check_names(&walls, &built);
            if kind == BodyKind::Solid {
                let volume = body.volume(&MeasureOptions::default()).unwrap().value();
                let expected: f64 = walls.iter().map(Walls::volume).sum();
                assert!((volume - expected).abs() < 1e-9, "{volume} {expected}");
            }
        }
    }
}

fn refused(geometry: LayeredGeometry) -> String {
    let error = build_layered(geometry, IdSource::new()).unwrap_err();
    error.to_string()
}

/// The second hole has five segments.
#[test]
fn the_lists_of_a_hole_are_counted() {
    type Spoil = fn(&mut Tube);
    let spoils: [(Spoil, &str); 5] = [
        (|tube| tube.start.edges.truncate(4), "edges of ring 0"),
        (
            |tube| tube.layers[1].1.points.truncate(4),
            "points of ring 2",
        ),
        (|tube| tube.layers[1].1.edges.truncate(4), "edges of ring 2"),
        (
            |tube| tube.layers[1].0.uprights.truncate(4),
            "uprights of layer 1",
        ),
        (
            |tube| tube.layers[1].0.surfaces.truncate(4),
            "sides of layer 1",
        ),
    ];
    for (spoil, name) in spoils {
        let mut geometry = geometry(&walls(3, 2), BodyKind::Solid);
        spoil(&mut geometry.holes[1]);
        assert_eq!(refused(geometry), format!("4 {name}, expected 5"));
    }
}

/// The first hole has three segments and the outer loop four.
#[test]
fn a_hole_has_as_many_layers_as_the_outer_loop() {
    let mut short = geometry(&walls(3, 2), BodyKind::Solid);
    short.holes[0].layers.pop();
    assert_eq!(refused(short), "0 points of ring 3, expected 3");
    let mut long = geometry(&walls(3, 2), BodyKind::Solid);
    long.outer.layers.pop();
    assert_eq!(refused(long), "0 points of ring 3, expected 4");
}

#[test]
fn a_hole_without_points_is_refused() {
    let mut geometry = geometry(&walls(1, 1), BodyKind::Solid);
    geometry.holes[0].start.points.clear();
    assert_eq!(
        refused(geometry),
        "ring has 0 segments, expected at least 1"
    );
}

fn apex(markers: usize) -> LayeredRing {
    let path = Line2::new(
        Point2::new(0.0, 0.0),
        Vector2::new(1.0, 0.0),
        ParameterRange::new(0.0, 1.0).unwrap(),
    );
    let marker = CollapsedSideMarker::new(Arc::new(path.unwrap()), true);
    LayeredRing::apex(Point3::new(0.0, 0.0, 4.0), vec![marker; markers])
}

/// The outer loop has four segments.
#[test]
fn a_ring_that_is_a_point_is_allowed_at_the_end_of_a_stack_alone() {
    let mut ends = geometry(&walls(2, 0), BodyKind::Sheet);
    ends.outer.layers[1].1 = apex(4);
    assert!(build_layered(ends, IdSource::new()).is_ok());

    let mut middle = geometry(&walls(2, 0), BodyKind::Sheet);
    middle.outer.layers[0].1 = apex(4);
    assert_eq!(refused(middle), "1 points of ring 1, expected 0");

    let mut with_hole = geometry(&walls(2, 1), BodyKind::Solid);
    with_hole.outer.layers[1].1 = apex(4);
    assert_eq!(refused(with_hole), "1 points of ring 2, expected 0");
}

#[test]
fn a_ring_that_is_a_point_has_a_marker_for_each_side() {
    for markers in [3, 5] {
        let mut geometry = geometry(&walls(2, 0), BodyKind::Sheet);
        geometry.outer.layers[1].1 = apex(markers);
        let expected = format!("{markers} edges of ring 2, expected 4");
        assert_eq!(refused(geometry), expected);
    }
}

/// The outer loop has four segments.
#[test]
fn a_ring_that_is_a_point_is_allowed_at_the_start_of_a_stack_alone() {
    let mut start = geometry(&walls(2, 0), BodyKind::Sheet);
    start.outer.start = apex(4);
    assert!(build_layered(start, IdSource::new()).is_ok());

    let mut with_hole = geometry(&walls(2, 1), BodyKind::Solid);
    with_hole.outer.start = apex(4);
    assert_eq!(refused(with_hole), "1 points of ring 0, expected 0");

    let mut hole = geometry(&walls(2, 1), BodyKind::Solid);
    hole.holes[0].start = apex(3);
    assert_eq!(refused(hole), "1 points of ring 0, expected 0");
}

#[test]
fn a_ring_that_is_a_point_at_the_start_sets_the_number_of_sides() {
    for markers in [3, 5] {
        let mut geometry = geometry(&walls(2, 0), BodyKind::Sheet);
        geometry.outer.start = apex(markers);
        let expected = format!("4 points of ring 1, expected {markers}");
        assert_eq!(refused(geometry), expected);
    }
    let mut none = geometry(&walls(2, 0), BodyKind::Sheet);
    none.outer.start = apex(0);
    assert_eq!(refused(none), "ring has 0 segments, expected at least 1");
}

/// The sides of a start that is a point are cut off the first layer, so without one
/// there is nothing to build.
#[test]
fn a_ring_that_is_a_point_at_the_start_needs_a_layer() {
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        let mut geometry = geometry(&walls(1, 0), kind);
        geometry.outer.start = apex(4);
        geometry.outer.layers.clear();
        assert_eq!(
            refused(geometry),
            "0 points of ring 1, expected 4",
            "{kind:?}"
        );
    }
}

/// One layer from a point to a point has no ring: its sides are as many lunes
/// between the two vertices, and an upright for each.
#[test]
fn a_layer_may_run_from_a_point_to_a_point() {
    for kind in [BodyKind::Solid, BodyKind::Sheet] {
        for n in [1, 4] {
            let mut geometry = geometry(&walls(1, 0), kind);
            geometry.outer.start = apex(n);
            geometry.outer.layers[0].1 = apex(n);
            geometry.outer.layers[0].0.uprights.truncate(n);
            geometry.outer.layers[0].0.surfaces.truncate(n);
            let built = build_layered(geometry, IdSource::new()).unwrap();
            let body = built.body();
            assert_eq!(body.kind(), kind, "{n}");
            assert_eq!(body.vertices().len(), 2, "{n}");
            assert_eq!(body.edges().len(), n, "{n}");
            assert_eq!(body.faces().len(), n, "{n}");
        }
    }
}
