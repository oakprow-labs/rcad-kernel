//! `tangent_mismatch` on NURBS surfaces: exact spline spheres against each
//! other and against closed forms, patches moved apart by a known vector, and
//! a creased surface against itself along its break line, where the angle must
//! be the one `find_surface_creases` reports. Every expected value is worked
//! out by hand in the comment beside it. Each success is also run with the two
//! sides swapped, which must give an equal result, bit for bit.

use geometry::{
    BoundarySide, Curve2, Curve2Derivatives, Frame, GeometryError, Line2, NormalScale,
    ParameterRange, PathSide, Plane, Point2, Point3, Surface, TangentMismatch, Vector2, Vector3,
    curvature_mismatch, tangent_mismatch,
};
use numeric::Tolerance;
use rcad_nurbs::{KnotVector, NurbsSurface, find_surface_creases};
use std::f64::consts::FRAC_1_SQRT_2;
use std::f64::consts::FRAC_PI_2 as H;

use PathSide::{Left, Right};

const RADII: [f64; 4] = [1e-2, 1.0, 7.0, 1e6];
const FAR: f64 = 1e5;
const EPS: f64 = f64::EPSILON;

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn tol() -> Tolerance {
    Tolerance::default()
}

fn near(actual: f64, expected: f64, bound: f64) {
    assert!(
        (actual - expected).abs() <= bound,
        "{actual} is not within {bound} of {expected}"
    );
}

/// The knots of one polynomial piece over `[a, b]`.
fn piece(degree: usize, (a, b): (f64, f64)) -> KnotVector {
    let mut t = vec![a; degree + 1];
    t.extend(vec![b; degree + 1]);
    KnotVector::new(degree, t).unwrap()
}

fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

fn line(origin: (f64, f64), velocity: (f64, f64), (a, b): (f64, f64)) -> Line2 {
    Line2::new(
        Point2::new(origin.0, origin.1),
        Vector2::new(velocity.0, velocity.1),
        range(a, b),
    )
    .unwrap()
}

fn side<'a>(
    surface: &'a dyn Surface,
    path: &'a dyn Curve2,
    interior: PathSide,
    scale: NormalScale,
) -> BoundarySide<'a> {
    BoundarySide {
        surface,
        path,
        interior,
        scale,
    }
}

/// The result, after checking that swapping the sides gives an equal one,
/// bit for bit.
fn run(
    a: &BoundarySide,
    b: &BoundarySide,
    range: ParameterRange,
    n: usize,
) -> Result<TangentMismatch, GeometryError> {
    let forward = tangent_mismatch(a, b, range, n, tol());
    let backward = tangent_mismatch(b, a, range, n, tol());
    assert_eq!(
        forward, backward,
        "the result depends on the order of the sides"
    );
    if let Ok(x) = &forward {
        assert_eq!(
            x.gap.value.to_bits(),
            backward.as_ref().unwrap().gap.value.to_bits()
        );
    }
    forward
}

fn angle(m: &TangentMismatch) -> f64 {
    m.angle.expect("a normal pair was compared").value
}

/// A scale that is generous: the undefined-normal rule is not under test.
fn scale(size: f64) -> NormalScale {
    NormalScale::new(size, 4.0 * size, 4.0 * size).unwrap()
}

/// The rational quadratic arc of angle `phi` from `(1, 0)`.
fn arc(phi: f64) -> ([(f64, f64); 3], [f64; 3]) {
    if phi == H {
        return (
            [(1.0, 0.0), (1.0, 1.0), (0.0, 1.0)],
            [1.0, FRAC_1_SQRT_2, 1.0],
        );
    }
    (
        [(1.0, 0.0), (1.0, (phi / 2.0).tan()), (phi.cos(), phi.sin())],
        [1.0, (phi / 2.0).cos(), 1.0],
    )
}

/// The angle of the patch's point at `(t, 0)` about the axis: with `(x, y)`
/// that point, `atan2(y, x)`, and the derivative `(x y' - y x') / (x^2 + y^2)`.
struct Angle {
    patch: NurbsSurface,
}

impl Curve2 for Angle {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        self.patch.u_domain()
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        let p = self.patch.evaluate(t, 0.0)?;
        Ok(Point2::new(p.y.atan2(p.x), 0.0))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        let d = self.patch.derivatives(t, 0.0, 1)?;
        let (p, su) = (d.point(), d.get(1, 0).unwrap());
        let speed = (p.x * su.y - p.y * su.x) / (p.x * p.x + p.y * p.y);
        Curve2Derivatives::from_fn(self.evaluate(t)?, order, |k| {
            if k == 1 {
                Vector2::new(speed, 0.0)
            } else {
                Vector2::ZERO
            }
        })
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
    ) -> Result<std::sync::Arc<dyn Curve2 + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// `r (cos v cos u, cos v sin u, sin v)`, outwards, as a closed form.
struct Sphere {
    r: f64,
    u: ParameterRange,
    v: ParameterRange,
}

impl Surface for Sphere {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Surface + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn u_domain(&self) -> ParameterRange {
        self.u
    }

    fn v_domain(&self) -> ParameterRange {
        self.v
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        Ok(self.derivatives(u, v, 0)?.point())
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<geometry::SurfaceDerivatives, GeometryError> {
        self.u.check(u)?;
        self.v.check(v)?;
        let (su, cu, sv, cv, r) = (u.sin(), u.cos(), v.sin(), v.cos(), self.r);
        let point = Point3::new(r * cu * cv, r * su * cv, r * sv);
        geometry::SurfaceDerivatives::from_fn(point, order, |i, j| match (i, j) {
            (1, 0) => Vector3::new(-su * cv, cu * cv, 0.0) * r,
            (0, 1) => Vector3::new(-cu * sv, -su * sv, cv) * r,
            (2, 0) => Vector3::new(-cu * cv, -su * cv, 0.0) * r,
            (1, 1) => Vector3::new(su * sv, -cu * sv, 0.0) * r,
            (0, 2) => Vector3::new(-cu * cv, -su * cv, -sv) * r,
            _ => Vector3::ZERO,
        })
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        let d = self.derivatives(u, v, 0)?.point();
        Vector3::new(d.x, d.y, d.z).normalized()
    }

    fn bounding_box(&self) -> Result<geometry::BoundingBox, GeometryError> {
        Err(GeometryError::NonFiniteBoundingBox)
    }
}

// ---- exact spline spheres ----

/// A latitude circle: the `(cos, sin)` of the angle, then weights, then knots.
type Latitude = (Vec<(f64, f64)>, Vec<f64>, KnotVector);

/// Latitude 0 to `phi` as one rational quadratic arc.
fn quarter(phi: f64) -> Latitude {
    let (pts, w) = arc(phi);
    (pts.to_vec(), w.to_vec(), piece(2, (0.0, 1.0)))
}

/// Latitude -pi/2 to pi/2 as two quadratic arcs, a double knot at 1/2: the
/// points `(0, -1), (1, -1), (1, 0), (1, 1), (0, 1)` with weights
/// `1, sqrt(1/2), 1, sqrt(1/2), 1`, which is a half circle of radius 1.
fn half() -> Latitude {
    (
        vec![(0.0, -1.0), (1.0, -1.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)],
        vec![1.0, FRAC_1_SQRT_2, 1.0, FRAC_1_SQRT_2, 1.0],
        knots(2, &[0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0]),
    )
}

/// The sphere of radius `r` as the product of a longitude arc `0` to `phi.0`
/// in `u` and a latitude, as `r (c X, c Y, z)` with `(c, z)` the latitude's
/// point and `(X, Y)` the longitude's, then moved by `shift`. `flip_y` and
/// `flip_z` reflect it, which turns its normal inwards.
fn globe(
    r: f64,
    longitude: f64,
    du: (f64, f64),
    (lat, lat_weights, v_knots): Latitude,
    shift: f64,
    flip_y: bool,
    flip_z: bool,
) -> NurbsSurface {
    let (pts, wu) = arc(longitude);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for ((x, y), wa) in pts.into_iter().zip(wu) {
        for (&(c, z), &wb) in lat.iter().zip(&lat_weights) {
            let (y, z) = (if flip_y { -y } else { y }, if flip_z { -z } else { z });
            points.push(Point3::new(
                shift + r * (c * x),
                shift + r * (c * y),
                shift + r * z,
            ));
            weights.push(wa * wb);
        }
    }
    NurbsSurface::new(piece(2, du), v_knots, points, weights).unwrap()
}

fn sized(patch: &NurbsSurface, r: f64) -> NormalScale {
    NormalScale::from_samples(patch, r, patch.u_domain(), patch.v_domain(), 11).unwrap()
}

#[test]
fn two_spline_halves_of_a_sphere_along_the_equator_match() {
    for r in RADII {
        let du = (0.0, 1.0);
        // The lower half is the upper one with z negated, so its normal points
        // in, and its `v` runs down: its interior is on the left of a path
        // along +u too. Same side on both, so the second normal is turned
        // round and the two are the outward one.
        let upper = globe(r, H, du, quarter(H), 0.0, false, false);
        let lower = globe(r, H, du, quarter(H), 0.0, false, true);
        let path = line((0.0, 0.0), (1.0, 0.0), du);
        let a = side(&upper, &path, Left, sized(&upper, r));
        let b = side(&lower, &path, Left, sized(&lower, r));
        let m = run(&a, &b, range(0.0, 1.0), 33).unwrap();
        // The same points, up to the sign of a zero, from the same weights:
        // the gap is a few ulps of r, and the normals agree to rounding.
        assert!(m.gap.value <= 8.0 * EPS * r, "{r}: {}", m.gap.value);
        assert!(angle(&m) <= 1e-15, "{r}: {}", angle(&m));
        assert_eq!((m.compared, m.skipped), (33, 0));
    }
}

#[test]
fn two_spline_halves_along_a_meridian_skip_the_two_poles() {
    for r in RADII {
        let du = (0.0, 1.0);
        let right = globe(r, H, du, half(), 0.0, false, false);
        let left = globe(r, H, du, half(), 0.0, true, false);
        // The path `u = 0` runs from pole to pole in `v`. Both halves have
        // their interior at `u > 0`, to the right of it; the left one is the
        // other's mirror, so its normal is in and the rule turns it round.
        let path = line((0.0, 0.0), (0.0, 1.0), (0.0, 1.0));
        let a = side(&right, &path, Right, sized(&right, r));
        let b = side(&left, &path, Right, sized(&left, r));
        // The double knot at v = 1/2 cuts the path in two pieces of 33
        // samples each: the two poles are the only undefined normals.
        let m = run(&a, &b, range(0.0, 1.0), 33).unwrap();
        assert_eq!((m.compared, m.skipped), (64, 2), "{r}");
        assert!(m.gap.value <= 8.0 * EPS * r, "{r}: {}", m.gap.value);
        assert!(angle(&m) <= 1e-15, "{r}: {}", angle(&m));
        // With two samples per piece they are the ends of the two pieces:
        // pole, equator, equator, pole.
        let m = run(&a, &b, range(0.0, 1.0), 2).unwrap();
        assert_eq!((m.compared, m.skipped), (2, 2), "{r}");
        // Where both measures apply, they leave out the same samples.
        let k = curvature_mismatch(&a, &b, range(0.0, 1.0), 33, tol()).unwrap();
        assert_eq!((k.compared, k.skipped), (64, 2), "{r}");
    }
}

#[test]
fn a_spline_sphere_against_the_closed_form_sphere_matches() {
    for r in RADII {
        let du = (2.0, 5.0);
        let top = globe(r, 2.0, du, quarter(1.0), 0.0, false, false);
        let angle_path = Angle { patch: top.clone() };
        let along = line((0.0, 0.0), (1.0, 0.0), du);
        let below = Sphere {
            r,
            u: range(-4.0, 4.0),
            v: range(-H, 0.0),
        };
        let a = side(&top, &along, Left, sized(&top, r));
        let b = side(&below, &angle_path, Right, scale(r));
        let m = run(&a, &b, range(du.0, du.1), 33).unwrap();
        // The closed form is evaluated at the angle of the spline's point,
        // which is good to an ulp: so is the gap, in units of r.
        assert!(m.gap.value <= 1e-14 * r, "{r}: {}", m.gap.value);
        assert!(angle(&m) <= 1e-13, "{r}: {}", angle(&m));
        assert_eq!((m.compared, m.skipped), (33, 0));
    }
}

// ---- patches moved apart ----

/// A bicubic Bezier patch from the rows of its net, row `i` at `u` index `i`.
fn bezier(rows: [[Point3; 4]; 4], u: (f64, f64)) -> NurbsSurface {
    let points = rows.iter().flatten().copied().collect();
    NurbsSurface::new(piece(3, u), piece(3, (0.0, 1.0)), points, vec![1.0; 16]).unwrap()
}

/// A flat net at thirds on the strip `x0 <= x <= x0 + 1`, `0 <= y <= 1`,
/// moved by `by`: `S_u = 3 (P_1 - P_0) = (1, 0, 0)` and `S_v = (0, 1, 0)`.
fn flat(x0: f64, by: Vector3) -> NurbsSurface {
    bezier(
        std::array::from_fn(|i| {
            std::array::from_fn(|j| {
                Point3::new(x0 + i as f64 / 3.0 + by.x, j as f64 / 3.0 + by.y, by.z)
            })
        }),
        (0.0, 1.0),
    )
}

#[test]
fn spline_patches_moved_apart_by_a_known_vector() {
    for d in [1e-9, 1e-5, 1.0, 1e3] {
        for (name, dir) in [
            ("along", Vector3::new(1.0, 0.0, 0.0)),
            ("across", Vector3::new(0.0, 1.0, 0.0)),
            ("normal", Vector3::new(0.0, 0.0, 1.0)),
        ] {
            for c in [0.0, FAR] {
                // Both patches share the line `x = 0`, `y = t`, but the second
                // is moved by `(c, c, c) + d dir`, the first by `(c, c, c)`.
                let shift = Vector3::new(c, c, c);
                let a = flat(-1.0, shift);
                let b = flat(
                    0.0,
                    Vector3::new(c + d * dir.x, c + d * dir.y, c + d * dir.z),
                );
                let mine = line((1.0, 0.0), (0.0, 1.0), (0.0, 1.0));
                let theirs = line((0.0, 0.0), (0.0, 1.0), (0.0, 1.0));
                let left = side(&a, &mine, Left, scale(1.0));
                let right = side(&b, &theirs, Right, scale(1.0));
                let m = run(&left, &right, range(0.0, 1.0), 17).unwrap();
                // Control points at thirds are not exact, so each position
                // is good to a few ulps of the largest coordinate.
                near(m.gap.value, d, 16.0 * EPS * (c + d + 2.0));
                // The partials are differences of control points: with a
                // coordinate of `c`, they carry an error of about `c eps`.
                assert!(
                    angle(&m) <= 1e-15 + 8.0 * EPS * c,
                    "{name} {d} {c}: {}",
                    angle(&m)
                );
                assert_eq!((m.compared, m.skipped), (17, 0));
            }
        }
    }
}

#[test]
fn the_worst_parameters_of_a_spline_peak_are_reported() {
    // Along `v = 0`, the second patch is `(u, v, z(u))` with `z` quadratic
    // Bezier from the heights 0, 0.4, 0.1: `z = 0.8 u (1 - u) + 0.1 u^2`,
    // and `x = u` from the net 0, 1/2, 1. Against the flat plane the gap is
    // `z`, and with `S_v = (0, 1, 0)` and `S_u = (1, 0, z')` the angle is
    // `atan |z'|`, `z' = 0.8 - 1.4 u`.
    //   At the 17 samples `u = k / 16` the gap is largest at `u = 9/16`:
    //   z = 0.8 (9/16)(7/16) + 0.1 (81/256) = 0.196875 + 0.031640625
    //     = 0.228515625 (Fractions), against 0.225 at 8/16 and 0.2265625
    //   at 10/16.
    //   The angle is largest at `u = 0`: `|z'| = 0.8` against 0.6 at u = 1,
    //   `atan 0.8 = 0.6747409422235527` (Python, `math.atan`).
    let heights = [0.0, 0.4, 0.1];
    let mut points = Vec::new();
    for (i, z) in heights.into_iter().enumerate() {
        for y in [0.0, 1.0] {
            points.push(Point3::new(i as f64 / 2.0, y, z));
        }
    }
    let peaked = NurbsSurface::new(
        piece(2, (0.0, 1.0)),
        piece(1, (0.0, 1.0)),
        points,
        vec![1.0; 6],
    )
    .unwrap();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let flat = Plane::new(frame, range(0.0, 1.0), range(-1.0, 0.0), tol()).unwrap();
    let path = line((0.0, 0.0), (1.0, 0.0), (0.0, 1.0));
    let a = side(&peaked, &path, Left, scale(1.0));
    let b = side(&flat, &path, Right, scale(1.0));
    let m = run(&a, &b, range(0.0, 1.0), 17).unwrap();
    near(m.gap.value, 0.228515625, 1e-15);
    near(m.gap.parameter, 9.0 / 16.0, 1e-15);
    let worst = m.angle.unwrap();
    near(worst.value, 0.6747409422235527, 1e-15);
    assert_eq!(worst.parameter, 0.0);
}

// ---- a crease against itself ----

/// A degree 1 by 1 surface folded along the line where its profile has a
/// corner: the profile in `y`, `z` goes `(0, 0)`, `(1, 0)`, `(1 + cos phi,
/// sin phi)` over `s = 0, 1, 2`, and it is straight in the other direction.
/// `across_v` puts the profile in `v` (the crease is the line `v = 1`),
/// otherwise in `u` (the line `u = 1`).
fn folded(phi: f64, across_v: bool) -> NurbsSurface {
    let profile = [(0.0, 0.0), (1.0, 0.0), (1.0 + phi.cos(), phi.sin())];
    let (long, short) = (piece(1, (0.0, 1.0)), knots(1, &[0.0, 0.0, 1.0, 2.0, 2.0]));
    let mut points = Vec::new();
    if across_v {
        // Index `i` in `u` (the straight direction), `j` in `v`.
        for x in [0.0, 1.0] {
            for (y, z) in profile {
                points.push(Point3::new(x, y, z));
            }
        }
        NurbsSurface::new(long, short, points, vec![1.0; 6]).unwrap()
    } else {
        for (y, z) in profile {
            for x in [0.0, 1.0] {
                points.push(Point3::new(y, x, z));
            }
        }
        NurbsSurface::new(short, long, points, vec![1.0; 6]).unwrap()
    }
}

#[test]
fn a_creased_spline_surface_against_itself_gives_the_angle_find_creases_reports() {
    for phi in [1e-3, 0.3, 1.0, 2.0, 3.0] {
        for across_v in [true, false] {
            let surface = folded(phi, across_v);
            // Normals from both sides of the line: below it, for the profile
            // in v, `S_u x S_v = X x Y = Z`, and above it
            // `X x (0, cos phi, sin phi) = (0, -sin phi, cos phi)`: phi apart.
            // The profile in u gives the same angle (the surface is the first
            // one turned and reflected, and the angle is not signed).
            let found = find_surface_creases(&surface, phi / 2.0, &scale(1.0), tol()).unwrap();
            assert_eq!(found.creases.len(), 1, "{phi} {across_v}");
            let crease = found.creases[0];
            near(crease.angle, phi, 4e-16 * phi.max(1.0));
            let (path, inside, outside) = if across_v {
                (line((0.0, 1.0), (1.0, 0.0), (0.0, 1.0)), Left, Right)
            } else {
                (line((1.0, 0.0), (0.0, 1.0), (0.0, 1.0)), Right, Left)
            };
            let a = side(&surface, &path, inside, scale(1.0));
            let b = side(&surface, &path, outside, scale(1.0));
            let m = run(&a, &b, range(0.0, 1.0), 9).unwrap();
            // The same angle at every sample: they all agree.
            near(angle(&m), crease.angle, 1e-15);
            near(angle(&m), phi, 4e-16 * phi.max(1.0));
            // One surface at one point: the gap is 0 exactly.
            assert_eq!(m.gap.value, 0.0);
            assert_eq!((m.compared, m.skipped), (9, 0));
        }
    }
}

#[test]
fn a_surface_without_a_crease_against_itself_across_its_break_matches() {
    // The same fold with `phi = 0` is flat, with a break at s = 1 only.
    let surface = folded(0.0, true);
    assert!(
        find_surface_creases(&surface, 0.01, &scale(1.0), tol())
            .unwrap()
            .creases
            .is_empty()
    );
    let path = line((0.0, 1.0), (1.0, 0.0), (0.0, 1.0));
    let a = side(&surface, &path, Left, scale(1.0));
    let b = side(&surface, &path, Right, scale(1.0));
    let m = run(&a, &b, range(0.0, 1.0), 9).unwrap();
    assert_eq!(angle(&m), 0.0);
    assert_eq!(m.gap.value, 0.0);
}
