//! The surfaces the tests use, and the closed forms they are compared with.

use geometry::Point3;
use rcad_nurbs::{KnotVector, NurbsSurface};
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2};

/// The smallest positive `f64`, a subnormal.
pub const SUB: f64 = 5e-324;

pub fn knots(degree: usize, k: &[f64]) -> KnotVector {
    KnotVector::new(degree, k.to_vec()).unwrap()
}

/// The knots of one polynomial piece over `[a, b]`.
pub fn piece(degree: usize, (a, b): (f64, f64)) -> KnotVector {
    let mut t = vec![a; degree + 1];
    t.extend(vec![b; degree + 1]);
    KnotVector::new(degree, t).unwrap()
}

/// The `i`-th of `n + 1` parameters spread over `[a, b]`, the ends exact.
pub fn grid((a, b): (f64, f64), i: u32, n: u32) -> f64 {
    if i == n {
        b
    } else {
        a + (b - a) * f64::from(i) / f64::from(n)
    }
}

pub fn apart(a: Point3, b: Point3) -> f64 {
    (a - b).length()
}

/// The knots, points and weights of [`net`].
pub fn net_parts(size: f64, param: f64) -> (KnotVector, KnotVector, Vec<Point3>, Vec<f64>) {
    let u = [0.0, 0.0, 0.0, 0.0, 0.75, 0.75, 1.5, 1.5, 1.5, 1.5].map(|t| t * param);
    let v = [0.0, 0.0, 0.0, 0.5, 2.0, 2.0, 2.0].map(|t| t * param);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..6_u32 {
        for j in 0..4_u32 {
            let x = f64::from(2 * i) + f64::from((3 * i + 5 * j) % 7) / 8.0;
            let y = f64::from(3 * j) + f64::from((5 * i + 2 * j) % 5) / 4.0;
            let z = f64::from((2 * i * i + 3 * j) % 9) / 2.0;
            points.push(Point3::new(size * x, size * y, size * z));
            let of = [1.0, 2.0, 0.5, 1.5, 0.75, 3.0, 1.25, 0.625, 2.25];
            weights.push(of[((4 * i + 3 * j + i * j) % 9) as usize]);
        }
    }
    (knots(3, &u), knots(2, &v), points, weights)
}

/// A free-form surface of degrees 3 and 2 with a 6 by 4 net, a double knot in
/// `u`, a single one in `v`, and weights that are not a product of one factor
/// per direction. Its domain is `[0, 1.5 param]` by `[0, 2 param]`. At size
/// and scale 1 every input is an exact binary fraction.
pub fn net(size: f64, param: f64) -> NurbsSurface {
    let (u, v, points, weights) = net_parts(size, param);
    NurbsSurface::new(u, v, points, weights).unwrap()
}

/// [`net`] at size and scale 1, with other weights.
pub fn net_with_weights(weights: Vec<f64>) -> NurbsSurface {
    let (u, v, points, _) = net_parts(1.0, 1.0);
    NurbsSurface::new(u, v, points, weights).unwrap()
}

/// The weights of `net` times `2^e`.
pub fn scaled_weights(e: i32) -> Vec<f64> {
    let scale = f64::from(e).exp2();
    net_parts(1.0, 1.0).3.iter().map(|w| w * scale).collect()
}

/// The control points and weights of the rational quadratic arc of angle
/// `phi` from (1, 0).
pub fn arc_parts(phi: f64) -> ([(f64, f64); 3], [f64; 3]) {
    if phi == FRAC_PI_2 {
        // The quarter's own points, which `tan` and `cos` round.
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

/// A patch of the sphere of radius `r` about the origin, as the product of two
/// arcs: longitude 0 to `phi_u`, latitude 0 to `phi_v`. With the arcs
/// `(X, Y)(u)` and `(R, Z)(v)` it is `r (R X, R Y, Z)`. A `phi_v` of a quarter
/// turn ends at the pole, where the whole side is one point.
pub fn arcs(r: f64, (phi_u, phi_v): (f64, f64), du: (f64, f64), dv: (f64, f64)) -> NurbsSurface {
    let ((a, wa), (b, wb)) = (arc_parts(phi_u), arc_parts(phi_v));
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for ((x, y), wu) in a.into_iter().zip(wa) {
        for ((c, z), wv) in b.into_iter().zip(wb) {
            points.push(Point3::new(r * (c * x), r * (c * y), r * z));
            weights.push(wu * wv);
        }
    }
    NurbsSurface::new(piece(2, du), piece(2, dv), points, weights).unwrap()
}

/// The angles, domains and radii of the sphere patches that are tested.
pub fn sphere_cases() -> impl Iterator<Item = Sphere> {
    let angles = [
        (FRAC_PI_2, FRAC_PI_2),
        (0.5, 0.5),
        (2.0, 1.0),
        (3.0, FRAC_PI_2),
    ];
    let domains = [
        ((0.0, 1.0), (0.0, 1.0)),
        ((-1e3, 1e3), (2.0, 5.0)),
        ((1e-3, 2e-3), (0.0, 1.0)),
    ];
    angles.into_iter().flat_map(move |phi| {
        domains.into_iter().flat_map(move |(du, dv)| {
            [1.0, 1e-3, 1e4]
                .into_iter()
                .map(move |r| Sphere { r, phi, du, dv })
        })
    })
}

#[derive(Debug, Clone, Copy)]
pub struct Sphere {
    pub r: f64,
    pub phi: (f64, f64),
    pub du: (f64, f64),
    pub dv: (f64, f64),
}

impl Sphere {
    pub fn surface(&self) -> NurbsSurface {
        arcs(self.r, self.phi, self.du, self.dv)
    }

    /// An 11 by 11 grid of parameters, and where each is in its domain, as a
    /// fraction.
    pub fn samples(self) -> impl Iterator<Item = ((f64, f64), (f64, f64))> {
        let place = |(a, b): (f64, f64), t: f64| (t - a) / (b - a);
        (0..=10).flat_map(move |i| {
            (0..=10).map(move |j| {
                let (u, v) = (grid(self.du, i, 10), grid(self.dv, j, 10));
                ((u, v), (place(self.du, u), place(self.dv, v)))
            })
        })
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Complex(pub f64, pub f64);

impl Complex {
    pub fn mul(self, o: Self) -> Self {
        Self(self.0 * o.0 - self.1 * o.1, self.0 * o.1 + self.1 * o.0)
    }
    pub fn abs(self) -> f64 {
        self.0.hypot(self.1)
    }
    pub fn div(self, o: Self) -> Self {
        let n = o.0 * o.0 + o.1 * o.1;
        Self(
            (self.0 * o.0 + self.1 * o.1) / n,
            (self.1 * o.0 - self.0 * o.1) / n,
        )
    }
}

/// `c = e^(i phi/2) - 1`, its real part without cancellation.
pub fn arc_constant(phi: f64) -> Complex {
    Complex(-2.0 * (phi / 4.0).sin().powi(2), (phi / 2.0).sin())
}

/// The arc of [`arc_parts`] at `t` in `[0, 1]`. With the plane as complex
/// numbers it is the Moebius map `(1 + c t) / (1 + conj(c) t)`.
pub fn arc_point(phi: f64, t: f64) -> Complex {
    let Complex(x, y) = arc_constant(phi);
    Complex(1.0 + x * t, y * t).div(Complex(1.0 + x * t, -y * t))
}

/// `12 (1, u, v) / (1 + u + v)`, of degree 1 by 1 over the unit square. Its
/// weights are not a product of one factor per direction, none of its partials
/// is ever zero, and it lies in the plane `x + y + z = 12`.
pub fn reciprocal() -> NurbsSurface {
    let points = [
        (12.0, 0.0, 0.0),
        (6.0, 0.0, 6.0),
        (6.0, 6.0, 0.0),
        (4.0, 4.0, 4.0),
    ];
    let points = points.map(|(x, y, z)| Point3::new(x, y, z)).to_vec();
    let unit = || piece(1, (0.0, 1.0));
    NurbsSurface::new(unit(), unit(), points, vec![1.0, 2.0, 2.0, 3.0]).unwrap()
}

/// Knots of degree `p` from 0 to `end` with `inside` there `(p + 1) / 2` times.
fn saddle_knots(p: usize, inside: f64, end: f64) -> KnotVector {
    let mut t = vec![0.0; p + 1];
    t.extend(vec![inside; p.div_ceil(2)]);
    t.extend(vec![end; p + 1]);
    KnotVector::new(p, t).unwrap()
}

/// The Greville abscissae: the control values of the function `t` itself.
fn greville(knots: &KnotVector) -> Vec<f64> {
    let p = knots.degree();
    (0..knots.control_point_count())
        .map(|i| knots.as_slice()[i + 1..=i + p].iter().sum::<f64>() / p as f64)
        .collect()
}

/// `(u, v, u v)` over `[0, 2]` by `[0, 1.5]`, for any degrees: a spline whose
/// control values are the Greville abscissae is its parameter (The NURBS Book,
/// ch. 5). The weights are equal, but not 1.
pub fn saddle(p: usize, q: usize) -> NurbsSurface {
    let (u, v) = (saddle_knots(p, 0.5, 2.0), saddle_knots(q, 1.25, 1.5));
    let eta = greville(&v);
    let points: Vec<Point3> = greville(&u)
        .iter()
        .flat_map(|&x| eta.iter().map(move |&y| Point3::new(x, y, x * y)))
        .collect();
    let weights = vec![0.7; points.len()];
    NurbsSurface::new(u, v, points, weights).unwrap()
}

pub const SADDLE_DEGREES: [(usize, usize); 7] =
    [(1, 1), (1, 4), (5, 2), (3, 3), (25, 1), (2, 25), (25, 25)];

/// A 21 by 21 grid over the saddle's domain.
pub fn saddle_samples() -> impl Iterator<Item = (f64, f64)> {
    (0..=20).flat_map(|i| (0..=20).map(move |j| (grid((0.0, 2.0), i, 20), grid((0.0, 1.5), j, 20))))
}
