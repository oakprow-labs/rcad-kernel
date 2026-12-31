//! Solids for the tests, each with what is inside it from sizes and placements
//! alone.

use super::{T, tolerance};
use geometry::{
    Circle, Circle2, Curve, Curve2, Curve2Derivatives, Cylinder, Ellipse, Ellipse2, Frame,
    GeometryError, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3, Winding,
};
use numeric::Tolerance;
use std::any::Any;
use std::f64::consts::TAU;
use std::sync::Arc;
use test_bodies::membership::{Membership, Primitive};
use test_bodies::{BlindHole, block, block_with_blind_hole, cylinder};
use topology::{Body, EdgeGeometry, Face, GeometricError, Handle, IdSource};

/// A placement far enough under the tolerance to be none.
const LIFT: f64 = T / 8192.0;

/// A solid and where a point is with respect to it, given a band round the
/// boundary that is closed.
pub(super) struct Known {
    pub name: &'static str,
    pub body: Body,
    pub parts: Vec<Part>,
    /// Whether the band is that of the solid's own boundary. It is not where
    /// the boundaries of two parts meet: there a point can be in the band of
    /// each and further from the edge between them.
    pub band_is_its_own: bool,
}

/// A block or a cylinder that is added to what comes before it, or taken away.
pub(super) struct Part {
    shape: Primitive,
    added: bool,
}

impl Known {
    pub fn membership(&self, p: Point3, band: f64) -> Membership {
        let start = Membership::Outside;
        self.parts.iter().fold(start, |before, part| {
            let here = part.shape.classify(p, band).unwrap();
            if part.added {
                before.union(here)
            } else {
                before.difference(here)
            }
        })
    }
}

pub(super) fn world() -> Frame {
    test_bodies::world()
}

/// The point at `[x, y, z]` in the axes of `frame`.
pub(super) fn point_in(frame: &Frame, [x, y, z]: [f64; 3]) -> Point3 {
    frame.origin() + frame.x_axis() * x + frame.y_axis() * y + frame.z_axis() * z
}

/// The axes of `frame` with their origin at `[x, y, z]` in them.
pub(super) fn shifted(frame: &Frame, at: [f64; 3]) -> Frame {
    let origin = point_in(frame, at);
    Frame::new(origin, frame.z_axis(), frame.x_axis(), tolerance()).unwrap()
}

/// All the shells of `bodies` in one body.
pub(super) fn together<'a>(bodies: impl IntoIterator<Item = &'a Body>) -> Body {
    let mut all = Body::new(IdSource::new());
    for body in bodies {
        all.copy_from_with_new_ids(body).unwrap();
    }
    all
}

pub(super) fn inside_out(mut body: Body) -> Body {
    body.invert().unwrap();
    body
}

/// A solid of blocks and cylinders whose boundaries do not touch, each inside
/// the one before it or clear of it.
struct Nest {
    bodies: Vec<Body>,
    parts: Vec<Part>,
}

impl Nest {
    fn new() -> Self {
        let (bodies, parts) = (Vec::new(), Vec::new());
        Self { bodies, parts }
    }

    fn part(mut self, body: Body, shape: Primitive, added: bool) -> Self {
        self.bodies
            .push(if added { body } else { inside_out(body) });
        self.parts.push(Part { shape, added });
        self
    }

    fn block(self, size: [f64; 3], at: &Frame, added: bool) -> Self {
        let body = block(size, at, tolerance()).unwrap().body;
        let shape = Primitive::block(size, at, tolerance()).unwrap();
        self.part(body, shape, added)
    }

    fn cylinder(self, radius: f64, height: f64, at: &Frame, added: bool) -> Self {
        let body = cylinder(radius, height, at, tolerance()).unwrap().body;
        let shape = Primitive::cylinder(radius, height, at, tolerance()).unwrap();
        self.part(body, shape, added)
    }

    fn known(self, name: &'static str) -> Known {
        let body = together(&self.bodies);
        // A void is refused for its shell's way out, the last check there is,
        // until voids are modelled (V1).
        match body.validate_geometry(tolerance()) {
            Ok(()) => assert!(self.parts.iter().all(|part| part.added), "{name}"),
            Err(GeometricError::ShellInsideOut { .. }) => {
                assert!(self.parts.iter().any(|part| !part.added), "{name}");
            }
            Err(e) => panic!("{name}: {e}"),
        }
        Known {
            name,
            body,
            parts: self.parts,
            band_is_its_own: true,
        }
    }
}

/// Every solid of the tests, `12 x 10 x 8` or less, from the origin of `frame`.
pub(super) fn all(frame: &Frame) -> Vec<Known> {
    let at = |x: f64, y: f64, z: f64| shifted(frame, [x, y, z]);
    let size = [12.0, 10.0, 8.0];
    vec![
        Nest::new().block(size, frame, true).known("a block"),
        Nest::new()
            .cylinder(4.0, 8.0, &at(4.0, 4.0, 0.0), true)
            .known("a cylinder"),
        drilled(frame, 5.0),
        drilled(frame, 8.0),
        Nest::new()
            .block(size, frame, true)
            .block([4.0, 5.0, 3.0], &at(2.0, 2.0, 3.0), false)
            .known("a block with a square void"),
        Nest::new()
            .block(size, frame, true)
            .cylinder(3.0, 4.0, &at(5.0, 5.0, 2.0), false)
            .block([1.0, 2.0, 1.0], &at(4.0, 4.0, 3.0), true)
            .known("a block in a round void in a block"),
        Nest::new()
            .block([5.0, 10.0, 8.0], frame, true)
            .cylinder(2.0, 7.0, &at(8.0, 3.0, 1.0), true)
            .known("a block beside a cylinder"),
    ]
}

/// A block with a round hole in its top, `depth` deep. One of its whole height
/// is open at both ends.
fn drilled(frame: &Frame, depth: f64) -> Known {
    let (size, centre, radius) = ([12.0, 10.0, 8.0], [5.0, 4.0], 2.0);
    let through = depth == size[2];
    let hole = BlindHole {
        centre,
        radius,
        depth: if through { depth - LIFT } else { depth },
    };
    let fine = Tolerance::new(LIFT / 2.0, 1e-11).unwrap();
    let mut body = block_with_blind_hole(size, hole, frame, fine).unwrap().body;
    if through {
        open_below(&mut body, frame, size, hole);
    }
    body.validate_geometry(tolerance()).unwrap();
    let [x, y] = centre;
    let over = |z: f64, height: f64| {
        let at = shifted(frame, [x, y, z]);
        Primitive::cylinder(radius, height, &at, tolerance()).unwrap()
    };
    let bore = if through {
        over(-1.0, 10.0)
    } else {
        over(8.0 - depth, depth + 1.0)
    };
    let block = Primitive::block(size, frame, tolerance()).unwrap();
    Known {
        name: if through {
            "a block with a hole through it"
        } else {
            "a block with a blind hole"
        },
        body,
        parts: vec![
            Part {
                shape: block,
                added: true,
            },
            Part {
                shape: bore,
                added: false,
            },
        ],
        band_is_its_own: false,
    }
}

/// Takes away the floor of the hole, which is far less than the tolerance over
/// the base, and makes its edge a hole in the base.
fn open_below(body: &mut Body, frame: &Frame, size: [f64; 3], hole: BlindHole) {
    let [x, y] = hole.centre;
    let middle = [size[0] / 2.0, size[1] / 2.0];
    let base = plane_about(body, point_in(frame, [middle[0], middle[1], 0.0]));
    let floor = plane_about(body, point_in(frame, [x, y, LIFT]));
    let rim = crate::locate::boundary_of(body, floor).unwrap().halfedges[0];
    // The base faces down, with u along x and v against y.
    let on_base = Circle2::new(
        Point2::new(x - middle[0], middle[1] - y),
        Vector2::new(hole.radius, 0.0),
        Winding::Clockwise,
        ParameterRange::FULL_TURN,
    );
    body.kill_face_make_handle(rim, base, Some(vec![Arc::new(on_base.unwrap())]))
        .unwrap();
}

/// The flat face whose plane has its origin at `centre`.
pub(super) fn plane_about(body: &Body, centre: Point3) -> Handle<Face> {
    let about = |face: &Face| {
        let plane = face.surface().as_any().downcast_ref::<Plane>();
        plane.is_some_and(|plane| (plane.frame().origin() - centre).length() < T / 1e4)
    };
    let mut faces = body.faces().iter().filter(|(_, face)| about(face));
    faces.next().expect("a face about the point").0
}

/// The path of an ellipse on its cylinder: `u = t`, `v = height + rise cos t`.
#[derive(Clone, Copy)]
struct Wave {
    height: f64,
    rise: f64,
    domain: ParameterRange,
}

impl Curve2 for Wave {
    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.domain.check(t)?;
        Ok(Point2::new(t, self.height + self.rise * t.cos()))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        Curve2Derivatives::from_fn(self.evaluate(t)?, order, |k| {
            let turned = t + k as f64 * TAU / 4.0;
            Vector2::new(if k == 1 { 1.0 } else { 0.0 }, self.rise * turned.cos())
        })
    }

    fn restricted(
        &self,
        domain: ParameterRange,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, GeometryError> {
        Ok(Arc::new(Self { domain, ..*self }))
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

pub(super) const SLANTED_RADIUS: f64 = 3.0;
pub(super) const SLANTED_HEIGHT: f64 = 6.0;
pub(super) const SLOPE: f64 = 0.75;

/// A cylinder about the z axis from `z = 0` to the plane
/// `z = SLANTED_HEIGHT + SLOPE x`, so with an ellipse for its upper edge.
pub(crate) fn slanted() -> Body {
    let (radius, height, turn) = (SLANTED_RADIUS, SLANTED_HEIGHT, ParameterRange::FULL_TURN);
    let tol = tolerance();
    let range = |a: f64, b: f64| ParameterRange::new(a, b).unwrap();
    let (base, stretch) = (world(), SLOPE.hypot(1.0));
    let tilted = Frame::new(
        Point3::new(0.0, 0.0, height),
        Vector3::new(-SLOPE, 0.0, 1.0),
        Vector3::new(1.0, 0.0, SLOPE),
        tol,
    )
    .unwrap();
    let flat = |frame: Frame| {
        let side = range(-2.0 * radius, 2.0 * radius);
        Arc::new(Plane::new(frame, side, side, tol).unwrap())
    };
    let straight = |from: Point2, velocity: Vector2, domain: ParameterRange| {
        Arc::new(Line2::new(from, velocity, domain).unwrap())
    };
    let origin = Point2::new(0.0, 0.0);
    let foot = EdgeGeometry {
        curve: Arc::new(Circle::new(base, radius, turn, tol).unwrap()),
        along: straight(origin, Vector2::new(1.0, 0.0), turn),
        against: Arc::new(
            Circle2::new(
                origin,
                Vector2::new(radius, 0.0),
                Winding::CounterClockwise,
                turn,
            )
            .unwrap(),
        ),
    };
    let (long, short) = (
        Vector2::new(radius * stretch, 0.0),
        Vector2::new(0.0, radius),
    );
    let head = EdgeGeometry {
        curve: Arc::new(Ellipse::new(tilted, radius * stretch, radius, turn, tol).unwrap()),
        along: Arc::new(Ellipse2::new(origin, long, short, turn, tol).unwrap()),
        against: Arc::new(Wave {
            height,
            rise: SLOPE * radius,
            domain: turn,
        }),
    };
    let top = height + SLOPE * radius;
    let (low, high) = (Point3::new(radius, 0.0, 0.0), Point3::new(radius, 0.0, top));
    let seam = Line::between(low, high, tol).unwrap();
    let up = |u: f64| straight(Point2::new(u, 0.0), Vector2::new(0.0, 1.0), seam.domain());
    let upright = EdgeGeometry {
        curve: Arc::new(seam),
        along: up(TAU),
        against: up(0.0),
    };
    let side = Cylinder::new(base, radius, turn, range(0.0, top + 1.0), tol).unwrap();
    let geometry = crate::LayeredGeometry::solid(
        crate::LayeredRing::new(vec![low], vec![foot]),
        crate::LayeredSurface::new(flat(base), false),
        crate::LayeredSides::new(
            vec![upright],
            vec![crate::LayeredSurface::new(Arc::new(side), true)],
        ),
        crate::LayeredRing::new(vec![high], vec![head]),
        crate::LayeredSurface::new(flat(tilted), true),
    );
    let made = crate::build_layered(geometry, IdSource::new()).unwrap();
    made.body().validate_geometry(tol).unwrap();
    made.into_parts().0
}

/// Whether a point is inside [`slanted`], or `None` within `band` of the
/// boundary or of what it is a part of.
pub(super) fn is_in_slanted(p: Point3, band: f64) -> Option<bool> {
    let past = [
        p.x.hypot(p.y) - SLANTED_RADIUS,
        -p.z,
        (p.z - SLANTED_HEIGHT - SLOPE * p.x) / SLOPE.hypot(1.0),
    ];
    let clear = past.iter().all(|gap| gap.abs() > band);
    clear.then(|| past.iter().all(|gap| *gap < 0.0))
}

/// `body` with every edge and vertex storing `tolerance`, which does not widen
/// what counts as flush.
pub(crate) fn stored(body: &Body, tolerance: f64) -> Body {
    let mut body = body.duplicate();
    let vertices: Vec<_> = body.vertices().iter().map(|(vertex, _)| vertex).collect();
    for vertex in vertices {
        body.set_vertex_tolerance(vertex, Some(tolerance)).unwrap();
    }
    let edges: Vec<_> = body.edges().iter().map(|(edge, _)| edge).collect();
    for edge in edges {
        body.set_edge_tolerance(edge, Some(tolerance)).unwrap();
    }
    body
}
