//! Helpers of the `path_frames_*` and `sweep_rounding` tests: curves given by a
//! function, where they are put, and what their frames are.
//!
//! Oracle: the rotation-minimising equation `x' = -(x . T') T`, integrated here
//! by the fourth-order Runge-Kutta rule from the path's derivatives, and the
//! definitions of the two pointwise rules.

use geometry::{
    BoundingBox, Curve, CurveDerivatives, Frame, GeometryError, ParameterRange, Point3, Vector3,
};
use numeric::Tolerance;
use rcad_construct::{FrameRule, PathFrames};
use std::any::Any;
use std::f64::consts::TAU;

pub fn tol() -> Tolerance {
    Tolerance::default()
}

pub fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

pub fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

pub fn angle(a: Vector3, b: Vector3) -> f64 {
    a.cross(b).length().atan2(a.dot(b))
}

/// Where the paths are put: at the origin and 100 mm, 10 m and 1 km from it.
pub const DISTANCES: [f64; 4] = [0.0, 100.0, 1.0e4, 1.0e6];

pub fn place(distance: f64) -> Point3 {
    p(0.48 * distance, -0.6 * distance, 0.64 * distance)
}

/// The `k`th derivative of a curve's offset at `u`.
pub type Local = fn(f64, usize) -> Vector3;

/// A curve of the test, given by its offset from `origin`.
pub struct Custom<L = Local> {
    pub origin: Point3,
    pub domain: ParameterRange,
    pub local: L,
}

impl<L: Fn(f64, usize) -> Vector3 + 'static> Curve for Custom<L> {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        Ok(self.origin + (self.local)(u, 0))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| (self.local)(u, k))
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let o = self.origin;
        BoundingBox::from_corners(
            p(o.x - 1e5, o.y - 1e5, o.z - 1e5),
            p(o.x + 1e5, o.y + 1e5, o.z + 1e5),
        )
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: ParameterRange,
        _: Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// The unit tangent and its derivative by the parameter.
pub fn tangent_and_rate(path: &dyn Curve, u: f64) -> (Vector3, Vector3) {
    let d = path.derivatives(u, 2).unwrap();
    let first = d.get(1).unwrap();
    let speed = first.length();
    let t = first * (1.0 / speed);
    let second = d.get(2).unwrap();
    (t, (second - t * second.dot(t)) * (1.0 / speed))
}

/// The rotation-minimising `x` at each of `parameters`, ascending, from `start`.
pub fn integrated(path: &dyn Curve, start: Vector3, parameters: &[f64]) -> Vec<Vector3> {
    let largest = path.domain().length() / 4000.0;
    integrated_by(path, start, parameters, |_| largest)
}

/// [`integrated`] with the longest step allowed from each parameter.
pub fn integrated_by(
    path: &dyn Curve,
    start: Vector3,
    parameters: &[f64],
    largest: impl Fn(f64) -> f64,
) -> Vec<Vector3> {
    let domain = path.domain();
    let rate = |u: f64, x: Vector3| {
        let (t, dt) = tangent_and_rate(path, u);
        t * -x.dot(dt)
    };
    let square = |u: f64, x: Vector3| {
        let t = tangent_and_rate(path, u).0;
        (x - t * x.dot(t)).normalized().unwrap()
    };
    let breaks = path.breaks();
    let mut u = domain.start();
    let mut x = square(u, start);
    let mut out = Vec::new();
    for &target in parameters {
        while u < target {
            let mut next = (u + largest(u)).min(target);
            if let Some(&b) = breaks.iter().find(|&&b| u < b && b < next) {
                next = b;
            }
            let h = next - u;
            // Inside the step, so that a break is met from its own side.
            let low = u + h * 1e-9;
            let high = next - h * 1e-9;
            let k1 = rate(low, x);
            let k2 = rate(u + 0.5 * h, x + k1 * (0.5 * h));
            let k3 = rate(u + 0.5 * h, x + k2 * (0.5 * h));
            let k4 = rate(high, x + k3 * h);
            x = x + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6.0);
            u = next;
            x = square(u, x);
        }
        out.push(x);
    }
    out
}

/// `s`, and either side of it: 1 to 8 ulps, and 1e-12 to 1e-5 of `length`.
pub fn around(s: f64, length: f64) -> Vec<f64> {
    let (mut up, mut down) = (s, s);
    let mut out = vec![s];
    for _ in 0..8 {
        up = up.next_up();
        down = down.next_down();
        out.extend([up, down]);
    }
    for k in 5..=12 {
        let step = length * 10f64.powi(-k);
        out.extend([s + step, s - step]);
    }
    out
}

/// Keeps the parameters of `domain`, ascending, each once.
pub fn in_order(mut parameters: Vec<f64>, domain: ParameterRange) -> Vec<f64> {
    parameters.retain(|&u| domain.start() <= u && u <= domain.end());
    parameters.sort_by(f64::total_cmp);
    parameters.dedup();
    parameters
}

/// The samples, three points of every step, and [`around`] each sample.
pub fn around_samples(path: &dyn Curve) -> Vec<f64> {
    let domain = path.domain();
    let start = v(0.3, -1.0, 0.2);
    let frames = PathFrames::new(path, FrameRule::RotationMinimising { start }, tol()).unwrap();
    let mut out = Vec::new();
    for step in frames.samples().windows(2) {
        out.extend([0.2, 0.5, 0.9].map(|f| step[0] + (step[1] - step[0]) * f));
    }
    for &s in frames.samples() {
        out.extend(around(s, domain.length()));
    }
    in_order(out, domain)
}

#[track_caller]
pub fn assert_frame(frame: &Frame, path: &dyn Curve, u: f64, x: Vector3, bound: f64, what: &str) {
    let t = path.tangent(u, tol()).unwrap();
    assert!(angle(frame.z_axis(), t) < 1e-14, "{what}: z at {u}");
    assert!(
        frame.x_axis().dot(frame.z_axis()).abs() < 1e-14,
        "{what}: {u}"
    );
    assert!((frame.x_axis().length() - 1.0).abs() < 1e-14, "{what}: {u}");
    let y = frame.z_axis().cross(frame.x_axis());
    assert!((frame.y_axis() - y).length() < 1e-14, "{what}: y at {u}");
    let off = angle(frame.x_axis(), x);
    assert!(off < bound, "{what}: x is off by {off:e} rad at u = {u:?}");
}

/// Every rule that the path has, at every parameter around the samples.
pub fn check_every_rule(path: &dyn Curve, what: &str, frenet: bool, bound: f64) {
    let start = v(0.3, -1.0, 0.2);
    let asked = around_samples(path);
    let rmf = PathFrames::new(path, FrameRule::RotationMinimising { start }, tol()).unwrap();
    for (&u, x) in asked.iter().zip(integrated(path, start, &asked)) {
        let frame = rmf.frame_at(u).unwrap();
        assert_frame(&frame, path, u, x, bound, what);
    }
    let fixed = PathFrames::new(path, FrameRule::FixedDirection(start), tol()).unwrap();
    let principal = PathFrames::new(path, FrameRule::Frenet, tol()).unwrap();
    for &u in &asked {
        let (t, rate) = tangent_and_rate(path, u);
        let x = (start - t * start.dot(t)).normalized().unwrap();
        assert_frame(&fixed.frame_at(u).unwrap(), path, u, x, 1e-12, what);
        if frenet {
            let x = rate.normalized().unwrap();
            assert_frame(&principal.frame_at(u).unwrap(), path, u, x, 1e-7, what);
        }
    }
}

pub fn in_plane(x: f64, y: f64, z: f64) -> Vector3 {
    let third = 1.0 / 3.0;
    let normal = v(1.0, 2.0, 2.0) * third;
    let along = v(2.0, 1.0, -2.0) * third;
    along * x + normal.cross(along) * y + normal * z
}

/// The rotation-minimising `x` at `u`, from `start`, of a path in the plane
/// square to `normal`: it keeps its components on `normal` and on `normal x t`.
pub fn on_plane(path: &dyn Curve, normal: Vector3, start: Vector3, u: f64) -> Vector3 {
    let tangent = |u: f64| path.tangent(u, tol()).unwrap();
    let first = tangent(path.domain().start());
    let x = (start - first * start.dot(first)).normalized().unwrap();
    normal * x.dot(normal) + normal.cross(tangent(u)) * x.dot(normal.cross(first))
}

/// The `k`th derivative at `u` of the polynomial with these coefficients, the
/// constant first.
pub fn polynomial(coefficients: &[f64], u: f64, k: usize) -> f64 {
    (k..coefficients.len()).rev().fold(0.0, |sum, i| {
        let falling: f64 = (i - k + 1..=i).map(|n| n as f64).product();
        sum * u + falling * coefficients[i]
    })
}

/// Radius 10, rise 3 per radian.
pub fn helix_local(u: f64, k: usize) -> Vector3 {
    let (s, c) = u.sin_cos();
    let rise = match k {
        0 => 3.0 * u,
        1 => 3.0,
        _ => 0.0,
    };
    let (x, y) = match k % 4 {
        0 => (c, s),
        1 => (-s, c),
        2 => (-c, -s),
        _ => (s, -c),
    };
    v(10.0 * x, 10.0 * y, rise)
}

pub fn helix(distance: f64) -> Custom {
    Custom {
        origin: place(distance),
        domain: ParameterRange::new(0.0, 0.7 * TAU).unwrap(),
        local: helix_local,
    }
}

/// `x = u^2 - 1`, `y = k (u^3 - u)` with `k` in tenths, in a tilted plane: the
/// path is at the same point at `u = -1` and `u = 1`, where its tangents are
/// `2 atan(1 / k)` apart.
pub fn crossing_local<const TENTHS: u32>(u: f64, k: usize) -> Vector3 {
    let height = f64::from(TENTHS) / 10.0;
    let (x, y) = match k {
        0 => (u * u - 1.0, u * u * u - u),
        1 => (2.0 * u, 3.0 * u * u - 1.0),
        2 => (2.0, 6.0 * u),
        3 => (0.0, 6.0),
        _ => (0.0, 0.0),
    };
    in_plane(x, height * y, 0.0)
}

/// The `k`th derivative at `u` of `sin(rate * u + phase)`.
pub fn wave(rate: f64, phase: f64, u: f64, k: usize) -> f64 {
    let turned = std::f64::consts::FRAC_PI_2 * k as f64;
    rate.powi(k as i32) * (rate * u + phase + turned).sin()
}

/// Terms `(amplitude, rate, phase)` of a sum of [`wave`]s.
pub type Waves = &'static [(f64, f64, f64)];

pub fn sum_of(waves: Waves, u: f64, k: usize) -> f64 {
    let terms = waves.iter();
    terms
        .map(|&(a, rate, phase)| a * wave(rate, phase, u, k))
        .sum()
}

/// A spiral of so many turns on the sphere of radius 10 about the origin, over
/// `[0, 1]`, its latitude going evenly from -0.9 to 1.
pub fn spiral(turns: f64) -> impl Fn(f64, usize) -> Vector3 {
    let quarter = std::f64::consts::FRAC_PI_2;
    move |u, k| {
        let (up, down) = (1.9 + turns * TAU, 1.9 - turns * TAU);
        let cosine = |rate: f64| wave(rate, quarter - 0.9, u, k);
        let sine = |rate: f64| wave(rate, -0.9, u, k);
        v(
            5.0 * (cosine(up) + cosine(down)),
            5.0 * (sine(up) - sine(down)),
            10.0 * sine(1.9),
        )
    }
}

/// Viviani's curve on the sphere of radius 10 about the origin, closed after two
/// turns: `(5 + 5 cos u, 5 sin u, 10 sin(u / 2))`.
pub fn viviani(u: f64, k: usize) -> Vector3 {
    let quarter = std::f64::consts::FRAC_PI_2;
    let middle = if k == 0 { 5.0 } else { 0.0 };
    v(
        middle + 5.0 * wave(1.0, quarter, u, k),
        5.0 * wave(1.0, 0.0, u, k),
        10.0 * wave(0.5, 0.0, u, k),
    )
}
