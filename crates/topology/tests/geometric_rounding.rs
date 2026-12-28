//! `Body::validate_geometry`: the allowance for rounding in the check of the
//! surface at a p-curve against the curve. Written before the code, through the
//! public API only.
//!
//! An imported edge stores the next `f64` above a bound on its curve's distance
//! from its surfaces, worked out in `f64` one way. The check measures the same
//! distance in `f64` another way, so the two differ by a few units in the last
//! place of the coordinates. The check therefore compares the surface at a
//! p-curve with the curve at the edge's effective tolerance plus
//! `64 * f64::EPSILON * max(1, m)`, where `m` is the largest absolute
//! coordinate of the curve's point at that sample, the sum rounded to nearest.
//! The comparison stays strict (`<`): a distance exactly at that sum is a
//! fault, one ulp under it is not. Vertices against the ends of their curves
//! get no allowance.
//!
//! The exact cases use a square of side `1` (or `1/16`) on the plane `z = Z`,
//! `S(u, v) = (u, v, Z)`, whose side 0 runs along `x` at `y = 0`. Its p-curve
//! moved by `d` in `v` puts the surface `d` from the curve in `y`, exactly, and
//! the largest coordinate of the curve's point is `Z` at every sample. `Z` is
//! a power of two, so the allowance `2^-46 * Z` is exact, and so is its sum
//! with the kernel's `1e-5` or with a stored `1e-4` (each has an ulp below
//! `2^-46`); `the_bounds_are_exact` checks it.
//!
//! The other cases are bodies as an import makes them: an edge storing the
//! next `f64` above its bound, on a plane square to no axis, and on a cylinder
//! whose p-curve was moved round it, near the origin and up to 1e5 mm away.
//! They must pass at the kernel's tolerance.

use geometry::{
    Circle, Curve, Cylinder, Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Surface,
    Vector2, Vector3,
};
use numeric::Tolerance;
use rcad_topology::{
    Body, Corner, EdgeGeometry, Entity, Face, GeometricError, HalfEdge, Handle, IdSource, Misfit,
    MisfitKind,
};
use std::f64::consts::PI;
use std::sync::Arc;

type SharedSurface = Arc<dyn Surface + Send + Sync>;

/// The kernel's linear tolerance.
const K: f64 = 1e-5;

/// `64 * f64::EPSILON`, the allowance per unit of the largest coordinate.
const ULPS_64: f64 = 64.0 * f64::EPSILON;

fn kernel() -> Tolerance {
    Tolerance::default()
}

fn prev(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

fn next(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

/// The allowance at a largest coordinate of `m`.
fn allowance(m: f64) -> f64 {
    ULPS_64 * m.max(1.0)
}

// ---------------------------------------------------------------- builder

/// What a four-sided body is made of: corners in 3D, one surface, and the
/// geometry of each side, so that a test can spoil one part.
struct Parts {
    surface: SharedSurface,
    positions: Vec<Point3>,
    sides: Vec<EdgeGeometry>,
}

/// A body of two faces on one surface, bounded by the same four edges.
struct Pillow {
    body: Body,
    /// The halfedge of side `i` that runs with its curve.
    along: Vec<Handle<HalfEdge>>,
}

fn assemble(parts: Parts) -> Pillow {
    let Parts {
        surface,
        positions,
        mut sides,
    } = parts;
    let mut body = Body::new(IdSource::new());
    let lone = body.make_vertex_face_shell(positions[0], surface).unwrap();
    // It encloses nothing, which a solid may not (S9).
    body.set_kind(rcad_topology::BodyKind::Sheet);
    let closing = sides.pop().unwrap();
    let mut last = Corner::LoneVertex(lone);
    let mut along = Vec::new();
    for (i, geometry) in sides.into_iter().enumerate() {
        let made = body
            .make_edge_vertex(last, positions[i + 1], geometry)
            .unwrap();
        last = Corner::Before(twin_of(&body, made));
        along.push(made);
    }
    let made = body
        .make_edge_face(last, Corner::Before(along[0]), closing, None)
        .unwrap();
    along.push(made);
    let other = face_of(&body, twin_of(&body, made));
    body.set_face_sense(other, false).unwrap();
    Pillow { body, along }
}

fn twin_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<HalfEdge> {
    body.halfedges().get(halfedge).unwrap().twin()
}

fn face_of(body: &Body, halfedge: Handle<HalfEdge>) -> Handle<Face> {
    let bound = body
        .halfedges()
        .get(halfedge)
        .unwrap()
        .parent_loop()
        .unwrap();
    body.loops().get(bound).unwrap().face()
}

impl Pillow {
    fn store_on_edge(&mut self, side: usize, value: f64) {
        let edge = self.body.halfedges().get(self.along[side]).unwrap().edge();
        self.body.set_edge_tolerance(edge, Some(value)).unwrap();
    }

    fn check(&self) -> Result<(), GeometricError> {
        self.body.validate_geometry(kernel())
    }
}

/// A p-curve along the straight path from `a` to `b` in (u, v), with the
/// parameter range `domain`, which starts at 0.
fn pline(a: Point2, b: Point2, domain: ParameterRange) -> Arc<Line2> {
    let length = domain.end();
    let velocity = Vector2::new((b.u - a.u) / length, (b.v - a.v) / length);
    Arc::new(Line2::new(a, velocity, domain).unwrap())
}

// ------------------------------------------------- the square at height `z`

/// A square of side `side` with its low corner at `(0, 0, z)`, on the plane
/// `z = z` with `S(u, v) = (u, v, z)`; side 0's p-curve on the halfedge that
/// runs with its curve is moved by `d` in `v`. So that the corners of its loop
/// stay closed to within the tolerance, the ends of sides 1 and 3 that meet it
/// are moved by `d` too, but by no more than `K / 2`: they stay inside the
/// kernel's tolerance, and the gap left at each corner, `|d| - K / 2`, inside
/// the larger of the tolerances there.
fn square(z: f64, side: f64, d: f64) -> Parts {
    let t = kernel();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, z),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let range = ParameterRange::new(-1.0, side + 1.0).unwrap();
    let surface: SharedSurface = Arc::new(Plane::new(frame, range, range, t).unwrap());
    let corners = [(0.0, 0.0), (side, 0.0), (side, side), (0.0, side)];
    let positions: Vec<Point3> = corners.iter().map(|&(x, y)| Point3::new(x, y, z)).collect();
    let meet = d.clamp(-K / 2.0, K / 2.0);
    let sides = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let line = Line::between(positions[i], positions[(i + 1) % 4], t).unwrap();
            let domain = line.domain();
            let (pa, pb) = (Point2::new(a.0, a.1), Point2::new(b.0, b.1));
            let (from, to) = match i {
                0 => (d, d),
                1 => (meet, 0.0),
                3 => (0.0, meet),
                _ => (0.0, 0.0),
            };
            EdgeGeometry {
                curve: Arc::new(line),
                along: pline(
                    Point2::new(pa.u, pa.v + from),
                    Point2::new(pb.u, pb.v + to),
                    domain,
                ),
                against: pline(pa, pb, domain),
            }
        })
        .collect();
    Parts {
        surface,
        positions,
        sides,
    }
}

fn shifted(z: f64, d: f64) -> Pillow {
    let side = if z >= 1.0 { 1.0 } else { 0.0625 };
    assemble(square(z, side, d))
}

fn off_curve(pillow: &Pillow, distance: f64) -> Result<(), GeometricError> {
    Err(GeometricError::Misfit(Misfit {
        kind: MisfitKind::PcurveOffCurve,
        entity: Entity::HalfEdge(pillow.along[0]),
        distance,
        parameter: 0.0,
    }))
}

/// Heights of the square: near the origin, and 1e3 to 1e5 mm away.
const HEIGHTS: [f64; 4] = [1.0, 1024.0, 65536.0, 131072.0];

#[test]
fn the_bounds_are_exact() {
    assert_eq!(kernel().linear(), K);
    assert_eq!(ULPS_64, 2f64.powi(-46));
    let stored = kernel().max_entity_linear();
    for z in HEIGHTS {
        let a = allowance(z);
        assert_eq!(a, 2f64.powi(-46) * z);
        assert_eq!((K + a) - K, a, "{z}");
        assert_eq!((stored + a) - stored, a, "{z}");
    }
    assert_eq!(allowance(0.0625), 2f64.powi(-46));
}

#[test]
fn an_honest_square_passes_at_every_height() {
    for z in [0.0, 1.0, 1024.0, 65536.0, 131072.0] {
        assert_eq!(shifted(z, 0.0).check(), Ok(()), "{z}");
    }
}

// The bound is `K + A`, strictly: one ulp under passes, exactly at it and one
// ulp over fail. The distance is reported as measured.
#[test]
fn at_the_kernel_tolerance_the_bound_is_the_tolerance_plus_the_allowance() {
    for z in HEIGHTS {
        let bound = K + allowance(z);
        assert_eq!(shifted(z, prev(bound)).check(), Ok(()), "{z}");
        let at = shifted(z, bound);
        assert_eq!(at.check(), off_curve(&at, bound), "{z}");
        let over = shifted(z, next(bound));
        assert_eq!(over.check(), off_curve(&over, next(bound)), "{z}");
    }
}

// The allowance is what lets a distance over `K` pass: a gap of
// `K + A / 2` would fail without it.
#[test]
fn a_distance_over_the_tolerance_by_less_than_the_allowance_passes() {
    for z in HEIGHTS {
        let d = K + allowance(z) / 2.0;
        assert!(d > K);
        assert_eq!(shifted(z, d).check(), Ok(()), "{z}");
    }
}

// The allowance grows with the coordinates: what passes at 2^16 mm fails at
// 1 mm, and what passes at 2^17 fails at 2^16.
#[test]
fn the_allowance_scales_with_the_largest_coordinate() {
    for (near, far) in [(1.0, 65536.0), (1024.0, 65536.0), (65536.0, 131072.0)] {
        let d = prev(K + allowance(far));
        assert_eq!(shifted(far, d).check(), Ok(()), "{far}");
        let fails = shifted(near, d);
        assert_eq!(fails.check(), off_curve(&fails, d), "{near}");
    }
}

// Near the origin the allowance does not shrink with the coordinates: it is at
// least that of a coordinate of 1. The square here is 1/16 on a side at z = 0,
// so no coordinate is over 1/16.
#[test]
fn near_the_origin_the_allowance_is_that_of_a_coordinate_of_one() {
    let bound = K + allowance(1.0);
    assert_eq!(shifted(0.0, prev(bound)).check(), Ok(()));
    let at = shifted(0.0, bound);
    assert_eq!(at.check(), off_curve(&at, bound));
}

// An edge's stored value moves the bound to that value plus the allowance; at
// the growth limit too.
#[test]
fn a_stored_value_moves_the_bound_by_the_allowance_too() {
    for stored in [4e-5, kernel().max_entity_linear()] {
        for z in HEIGHTS {
            let bound = stored + allowance(z);
            let mut under = shifted(z, prev(bound));
            under.store_on_edge(0, stored);
            assert_eq!(under.check(), Ok(()), "{stored} at {z}");
            let mut at = shifted(z, bound);
            at.store_on_edge(0, stored);
            assert_eq!(at.check(), off_curve(&at, bound), "{stored} at {z}");
        }
    }
}

// The allowance does not hide a real gap: one well over the stored value
// fails, at every height.
#[test]
fn a_real_gap_over_the_stored_value_still_fails() {
    for stored in [K, 4e-5, kernel().max_entity_linear()] {
        for z in HEIGHTS {
            for d in [2.0 * stored, stored + 1e-7, stored + 1e-8] {
                let mut gap = shifted(z, d);
                gap.store_on_edge(0, stored);
                assert_eq!(gap.check(), off_curve(&gap, d), "{d} over {stored} at {z}");
            }
        }
    }
}

// The vertex check has no allowance: a vertex `K` off the end of its curve
// fails, and so does one off by just under `K + A`, at every height.
#[test]
fn a_vertex_off_its_curve_gets_no_allowance() {
    for z in HEIGHTS {
        for d in [K, prev(K + allowance(z))] {
            let mut parts = square(z, 1.0, 0.0);
            parts.positions[1] = Point3::new(1.0, d, z);
            let pillow = assemble(parts);
            let Err(GeometricError::Misfit(found)) = pillow.check() else {
                panic!("a misfit at {z}");
            };
            assert_eq!(found.kind, MisfitKind::VertexOffCurve, "{d} at {z}");
            assert_eq!(found.distance, d, "{z}");
        }
        let mut parts = square(z, 1.0, 0.0);
        parts.positions[1] = Point3::new(1.0, prev(K), z);
        assert_eq!(assemble(parts).check(), Ok(()), "{z}");
    }
}

// ------------------------------------------- bodies as an import makes them

/// Where the imported-style bodies are put: at the origin, and about 1e3 and
/// 4e4 mm away, at coordinates that do not add up exactly.
const PLACES: [[f64; 3]; 3] = [
    [0.0, 0.0, 0.0],
    [1000.3, -250.7, 37.1],
    [-3.5e4 + 0.1, 1.25e4 + 0.3, -7.0e3 + 0.7],
];

/// Gaps from the kernel's tolerance to just under the growth limit.
const GAPS: [f64; 7] = [1e-5, 1.01e-5, 1.1e-5, 2e-5, 3.3e-5, 7.7e-5, 9.9e-5];

/// A square of side 2 on a plane through `at` square to no axis, whose
/// edges' curves are lifted `h` off the plane along its normal, as a file's
/// can be. Each edge stores the next `f64` above its distance from the plane,
/// worked out from its ends as the import works it out for a line on a plane.
fn lifted(at: [f64; 3], normal: Vector3, h: f64) -> Pillow {
    let t = kernel();
    let origin = Point3::new(at[0], at[1], at[2]);
    let frame = Frame::new(origin, normal, Vector3::new(1.0, 0.0, 0.0), t).unwrap();
    let (x, y, n) = (frame.x_axis(), frame.y_axis(), frame.z_axis());
    let range = ParameterRange::new(-1.0, 3.0).unwrap();
    let surface: SharedSurface = Arc::new(Plane::new(frame, range, range, t).unwrap());
    let corners = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)];
    let positions: Vec<Point3> = corners
        .iter()
        .map(|&(u, v)| origin + x * u + y * v + n * h)
        .collect();
    let height = |p: Point3| (p - origin).dot(n).abs();
    let mut stored = Vec::new();
    let sides = (0..4)
        .map(|i| {
            let (a, b) = (corners[i], corners[(i + 1) % 4]);
            let line = Line::between(positions[i], positions[(i + 1) % 4], t).unwrap();
            let domain = line.domain();
            let ends = [line.evaluate(domain.start()), line.evaluate(domain.end())];
            let bound = height(ends[0].unwrap()).max(height(ends[1].unwrap()));
            stored.push(bound.next_up());
            let p = pline(Point2::new(a.0, a.1), Point2::new(b.0, b.1), domain);
            EdgeGeometry {
                curve: Arc::new(line),
                along: p.clone(),
                against: p,
            }
        })
        .collect();
    let mut pillow = assemble(Parts {
        surface,
        positions,
        sides,
    });
    for (i, value) in stored.into_iter().enumerate() {
        if value >= K {
            pillow.store_on_edge(i, value);
        }
    }
    pillow
}

#[test]
fn an_edge_storing_its_bound_on_a_plane_square_to_no_axis_passes() {
    let normals = [
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(-0.3, 0.7, 0.2),
        Vector3::new(0.6, -0.8, 1e-3),
    ];
    for at in PLACES {
        for normal in normals {
            for h in GAPS {
                for h in [h, -h] {
                    let pillow = lifted(at, normal, h);
                    assert_eq!(
                        pillow.check(),
                        Ok(()),
                        "lifted {h} off {normal:?} at {at:?}"
                    );
                }
            }
        }
    }
}

/// Half a cylinder's side of radius `r` about the axis through `at` along z,
/// from height 0 to 1: the bottom arc, the line up at -x, the top arc back and
/// the line down at +x. The p-curve of the bottom arc on the halfedge that runs
/// with it is moved by `delta` round the axis, and the edge stores the next
/// `f64` above the arc it was moved, as the import stores it. The ends of the
/// two lines that meet it are moved round the axis too, by an arc of no more
/// than `K / 2`, so that the corners stay closed to within their tolerances.
fn turned(at: [f64; 3], r: f64, delta: f64) -> Pillow {
    let t = kernel();
    let o = Point3::new(at[0], at[1], at[2]);
    let up = Vector3::new(0.0, 0.0, 1.0);
    let frame = Frame::new(o, up, Vector3::new(1.0, 0.0, 0.0), t).unwrap();
    let half = ParameterRange::new(0.0, PI).unwrap();
    let surface = Cylinder::new(
        frame,
        r,
        ParameterRange::new(-1.0, PI + 1.0).unwrap(),
        ParameterRange::new(-1.0, 2.0).unwrap(),
        t,
    )
    .unwrap();
    let top = Frame::new(
        o + up,
        Vector3::new(0.0, 0.0, -1.0),
        Vector3::new(-1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let line2 = |from: Point2, velocity: (f64, f64), domain| {
        Arc::new(Line2::new(from, Vector2::new(velocity.0, velocity.1), domain).unwrap())
    };
    let point = |x: f64, z: f64| o + Vector3::new(x, 0.0, z);
    let rim = |circle: Circle, from: Point2, velocity: (f64, f64), moved: f64| EdgeGeometry {
        curve: Arc::new(circle),
        along: line2(Point2::new(from.u + moved, from.v), velocity, half),
        against: line2(from, velocity, half),
    };
    let wall = |from: Point3, to: Point3, uv: Point2, velocity: (f64, f64), moved: (f64, f64)| {
        let line = Line::between(from, to, t).unwrap();
        let domain = line.domain();
        let turning = (moved.1 - moved.0) / domain.end();
        EdgeGeometry {
            curve: Arc::new(line),
            along: line2(
                Point2::new(uv.u + moved.0, uv.v),
                (velocity.0 + turning, velocity.1),
                domain,
            ),
            against: line2(uv, velocity, domain),
        }
    };
    let meet = (r * delta).clamp(-K / 2.0, K / 2.0) / r;
    let sides = vec![
        rim(
            Circle::new(frame, r, half, t).unwrap(),
            Point2::new(0.0, 0.0),
            (1.0, 0.0),
            delta,
        ),
        wall(
            point(-r, 0.0),
            point(-r, 1.0),
            Point2::new(PI, 0.0),
            (0.0, 1.0),
            (meet, 0.0),
        ),
        rim(
            Circle::new(top, r, half, t).unwrap(),
            Point2::new(PI, 1.0),
            (-1.0, 0.0),
            0.0,
        ),
        wall(
            point(r, 1.0),
            point(r, 0.0),
            Point2::new(0.0, 1.0),
            (0.0, -1.0),
            (0.0, meet),
        ),
    ];
    let mut pillow = assemble(Parts {
        surface: Arc::new(surface),
        positions: vec![point(r, 0.0), point(-r, 0.0), point(-r, 1.0), point(r, 1.0)],
        sides,
    });
    let slide = r * delta.abs();
    if slide >= K {
        pillow.store_on_edge(0, slide.next_up());
    }
    pillow
}

#[test]
fn an_edge_storing_its_move_round_a_cylinder_passes() {
    for at in PLACES {
        for r in [1.0, 2.0, 0.75] {
            for arc in GAPS {
                for arc in [arc, -arc] {
                    let pillow = turned(at, r, arc / r);
                    assert_eq!(
                        pillow.check(),
                        Ok(()),
                        "moved {arc} round a cylinder of radius {r} at {at:?}"
                    );
                }
            }
        }
    }
}
