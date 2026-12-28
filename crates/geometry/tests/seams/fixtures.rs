//! Shared fixtures: the periodic shapes, the loops of a face built by hand,
//! and the readers of a result.
//!
//! A `Line2` is built by hand, so every end is an exact number: the end at
//! `t` is `origin + velocity * t`, the formula `Line2::evaluate` uses. The
//! surfaces are evaluated from their definitions in plain `f64` (`point`),
//! which accepts any `u` and `v`, so no oracle shares code with `place_loops`.

use numeric::Tolerance;
use rcad_geometry::{
    Cone, Curve2, Cylinder, FaceExtent, Frame, Line2, LoopPcurve, ParameterRange, Point2, Point3,
    SeamError, Sphere, Surface, Torus, Vector2, Vector3, place_loops,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

/// The step to which closed circles' angles are rounded, `2^-47`.
pub const GRID: f64 = 1.0 / (1u64 << 47) as f64;

pub const CYLINDER_RADIUS: f64 = 2.0;
pub const CONE_RADIUS: f64 = 2.0;
pub const CONE_HALF_ANGLE: f64 = 0.5;
pub const SPHERE_RADIUS: f64 = 2.0;
pub const MAJOR: f64 = 3.0;
pub const MINOR: f64 = 1.0;

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Shape {
    Cylinder,
    Cone,
    Sphere,
    Torus,
}

/// The periodic coordinate under test: the loops run along it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Dir {
    U,
    V,
}

#[derive(Debug, Clone, Copy)]
pub struct Case {
    pub shape: Shape,
    pub dir: Dir,
}

const fn case(shape: Shape, dir: Dir) -> Case {
    Case { shape, dir }
}

/// Every periodic direction of every shape.
pub const CASES: [Case; 5] = [
    case(Shape::Cylinder, Dir::U),
    case(Shape::Cone, Dir::U),
    case(Shape::Sphere, Dir::U),
    case(Shape::Torus, Dir::U),
    case(Shape::Torus, Dir::V),
];

pub fn tol(linear: f64) -> Tolerance {
    Tolerance::new(linear, Tolerance::default().angular()).unwrap()
}

pub fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

pub fn world() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap()
}

pub fn tilted() -> Frame {
    Frame::new(
        Point3::new(10.0, -20.0, 30.0),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap()
}

/// `f` turned by `angle` about its own z axis.
pub fn turned(f: &Frame, angle: f64) -> Frame {
    let hint = f.x_axis() * angle.cos() + f.y_axis() * angle.sin();
    Frame::new(f.origin(), f.z_axis(), hint, Tolerance::default()).unwrap()
}

/// The surface of `shape` with placeholder domains, which `place_loops` does
/// not read.
pub fn surface(shape: Shape) -> Box<dyn Surface> {
    let t = Tolerance::default();
    let full = ParameterRange::FULL_TURN;
    match shape {
        Shape::Cylinder => {
            Box::new(Cylinder::new(world(), CYLINDER_RADIUS, full, range(-10.0, 10.0), t).unwrap())
        }
        Shape::Cone => Box::new(
            Cone::new(
                world(),
                CONE_RADIUS,
                CONE_HALF_ANGLE,
                full,
                range(-1.0, 5.0),
                t,
            )
            .unwrap(),
        ),
        Shape::Sphere => Box::new(
            Sphere::new(
                world(),
                SPHERE_RADIUS,
                full,
                range(-FRAC_PI_2, FRAC_PI_2),
                t,
            )
            .unwrap(),
        ),
        Shape::Torus => Box::new(Torus::new(world(), MAJOR, MINOR, full, full, t).unwrap()),
    }
}

/// The surface of `shape` whose slack in the case's direction is `linear /
/// rmax`, for faces over `-0.25..0` across: a cylinder, cone or sphere of
/// radius `rmax`; a torus of major radius `0.75 * rmax` and minor radius
/// `0.25 * rmax` for `u`, whose largest distance from the axis is `rmax`, and
/// of minor radius `rmax` and major radius `3 * rmax` for `v`.
///
/// The surface is built at a tolerance of a thousandth of `rmax`, so that its
/// own checks of size accept a radius at any end of the range; `place_loops`
/// is given its own.
pub fn surface_reaching(case: Case, rmax: f64) -> Box<dyn Surface> {
    let t = Tolerance::new(rmax * 1e-3, Tolerance::default().angular()).unwrap();
    let full = ParameterRange::FULL_TURN;
    match case.shape {
        Shape::Cylinder => {
            Box::new(Cylinder::new(world(), rmax, full, range(-rmax, rmax), t).unwrap())
        }
        Shape::Cone => {
            Box::new(Cone::new(world(), rmax, CONE_HALF_ANGLE, full, range(0.0, rmax), t).unwrap())
        }
        Shape::Sphere => {
            Box::new(Sphere::new(world(), rmax, full, range(-FRAC_PI_2, FRAC_PI_2), t).unwrap())
        }
        Shape::Torus => {
            let minor = if case.dir == Dir::V {
                rmax
            } else {
                0.25 * rmax
            };
            Box::new(Torus::new(world(), 3.0 * minor, minor, full, full, t).unwrap())
        }
    }
}

/// The distance from the axis and the height along it at `v`.
pub fn profile(shape: Shape, v: f64) -> (f64, f64) {
    match shape {
        Shape::Cylinder => (CYLINDER_RADIUS, v),
        Shape::Cone => (CONE_RADIUS + v * CONE_HALF_ANGLE.tan(), v),
        Shape::Sphere => (SPHERE_RADIUS * v.cos(), SPHERE_RADIUS * v.sin()),
        Shape::Torus => (MAJOR + MINOR * v.cos(), MINOR * v.sin()),
    }
}

/// `S(u, v)` from the definition, in the frame `f`, for any `u` and `v`.
pub fn point(shape: Shape, f: &Frame, u: f64, v: f64) -> [f64; 3] {
    let (r, h) = profile(shape, v);
    let (o, x, y, z) = (f.origin(), f.x_axis(), f.y_axis(), f.z_axis());
    let (c, s) = (r * u.cos(), r * u.sin());
    [
        o.x + c * x.x + s * y.x + h * z.x,
        o.y + c * x.y + s * y.y + h * z.y,
        o.z + c * x.z + s * y.z + h * z.z,
    ]
}

pub fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter()
        .zip(&b)
        .map(|(p, q)| (p - q).powi(2))
        .sum::<f64>()
        .sqrt()
}

// ---- Loops ------------------------------------------------------------------

impl Case {
    /// A line whose `along` (the periodic coordinate under test) and `across`
    /// (the other) start at the given values and change at the given rates.
    pub fn line(self, at: (f64, f64), rate: (f64, f64), length: f64, forwards: bool) -> LoopPcurve {
        let (o, w) = match self.dir {
            Dir::U => ((at.0, at.1), (rate.0, rate.1)),
            Dir::V => ((at.1, at.0), (rate.1, rate.0)),
        };
        let line = Line2::new(
            Point2::new(o.0, o.1),
            Vector2::new(w.0, w.1),
            range(0.0, length),
        )
        .unwrap();
        LoopPcurve::new(line, forwards)
    }

    /// The face from `a0` to `a1` along and `c0` to `c1` across: the arc along
    /// at `c0`, the ruling up at `a1`, the arc back at `c1`, the ruling down
    /// at `a0`.
    pub fn patch(self, a0: f64, a1: f64, c0: f64, c1: f64) -> Vec<LoopPcurve> {
        let (w, h) = (a1 - a0, c1 - c0);
        vec![
            self.line((a0, c0), (1.0, 0.0), w, true),
            self.line((a1, c0), (0.0, 1.0), h, true),
            self.line((a0, c1), (1.0, 0.0), w, false),
            self.line((a0, c0), (0.0, 1.0), h, false),
        ]
    }

    /// A window: the same rectangle run the other way round.
    pub fn window(self, a0: f64, a1: f64, c0: f64, c1: f64) -> Vec<LoopPcurve> {
        let (w, h) = (a1 - a0, c1 - c0);
        vec![
            self.line((a0, c0), (0.0, 1.0), h, true),
            self.line((a0, c1), (1.0, 0.0), w, true),
            self.line((a1, c0), (0.0, 1.0), h, false),
            self.line((a0, c0), (1.0, 0.0), w, false),
        ]
    }

    /// `loops` as an importer gives them: each line of constant `along` has
    /// its own value brought into `(-PI, PI]`, whatever turn its neighbours
    /// are in, as `closed_form_pcurve` does for a ruling.
    pub fn wrapped(self, loops: &[Vec<LoopPcurve>]) -> Vec<Vec<LoopPcurve>> {
        let wrap_pi = |x: f64| x - TAU * ((x - PI) / TAU).ceil();
        loops
            .iter()
            .map(|l| {
                l.iter()
                    .map(|p| {
                        let rate = match self.dir {
                            Dir::U => p.pcurve.velocity().u,
                            Dir::V => p.pcurve.velocity().v,
                        };
                        let origin = self.origin(p);
                        if rate == 0.0 {
                            self.turn_origin(p, (wrap_pi(origin) - origin) / TAU)
                        } else {
                            *p
                        }
                    })
                    .collect()
            })
            .collect()
    }

    /// The greatest jump along between one halfedge's end and the next's
    /// start, round each loop.
    pub fn worst_joint(self, loops: &[Vec<LoopPcurve>]) -> f64 {
        let mut worst = 0.0f64;
        for l in loops {
            for (i, p) in l.iter().enumerate() {
                let next = &l[(i + 1) % l.len()];
                worst = worst.max((self.ends(p)[1] - self.ends(next)[0]).abs());
            }
        }
        worst
    }

    pub fn place(
        self,
        loops: &mut [Vec<LoopPcurve>],
        points: &mut [Point2],
        tolerance: Tolerance,
    ) -> Result<FaceExtent, SeamError> {
        place_loops(&*surface(self.shape), loops, points, tolerance)
    }

    /// As [`place`](Self::place), on the surface of `surface_reaching(rmax)`.
    pub fn place_reaching(
        self,
        rmax: f64,
        loops: &mut [Vec<LoopPcurve>],
        points: &mut [Point2],
        tolerance: Tolerance,
    ) -> Result<FaceExtent, SeamError> {
        place_loops(&*surface_reaching(self, rmax), loops, points, tolerance)
    }

    /// The range along the case's periodic coordinate.
    pub fn along(self, r: FaceExtent) -> (f64, f64) {
        match self.dir {
            Dir::U => r.u,
            Dir::V => r.v,
        }
    }

    /// The range across it.
    pub fn across(self, r: FaceExtent) -> (f64, f64) {
        match self.dir {
            Dir::U => r.v,
            Dir::V => r.u,
        }
    }

    /// The periodic coordinate of a point.
    pub fn coord(self, p: Point2) -> f64 {
        match self.dir {
            Dir::U => p.u,
            Dir::V => p.v,
        }
    }

    /// The periodic coordinate of a p-curve's origin.
    pub fn origin(self, p: &LoopPcurve) -> f64 {
        self.coord(p.pcurve.origin())
    }

    /// `p` with `turns` whole turns added to its periodic origin.
    pub fn turn_origin(self, p: &LoopPcurve, turns: f64) -> LoopPcurve {
        let mut o = p.pcurve.origin();
        match self.dir {
            Dir::U => o.u += turns * TAU,
            Dir::V => o.v += turns * TAU,
        }
        let line = Line2::new(o, p.pcurve.velocity(), p.pcurve.domain()).unwrap();
        LoopPcurve::new(line, p.forwards)
    }

    /// The periodic coordinate at both ends of a halfedge, in the order it
    /// is run.
    pub fn ends(self, p: &LoopPcurve) -> [f64; 2] {
        let (o, w, d) = (p.pcurve.origin(), p.pcurve.velocity(), p.pcurve.domain());
        let at = |t: f64| match self.dir {
            Dir::U => o.u + w.u * t,
            Dir::V => o.v + w.v * t,
        };
        let (a, b) = (at(d.start()), at(d.end()));
        if p.forwards { [a, b] } else { [b, a] }
    }

    /// The lowest periodic coordinate over the ends of a loop.
    pub fn lowest(self, l: &[LoopPcurve]) -> f64 {
        l.iter()
            .flat_map(|p| self.ends(p))
            .fold(f64::INFINITY, f64::min)
    }

    /// The largest `rho` that makes the slack exact in the boundary tests:
    /// the distance from the axis at `v = 0`, where every shape is a round
    /// number; for the torus's `v`, its minor radius.
    pub fn exact_slack(self, linear: f64) -> f64 {
        match (self.shape, self.dir) {
            (Shape::Torus, Dir::V) => linear / MINOR,
            (Shape::Torus, Dir::U) => linear / (MAJOR + MINOR),
            (Shape::Cylinder, _) => linear / CYLINDER_RADIUS,
            (Shape::Cone, _) => linear / CONE_RADIUS,
            (Shape::Sphere, _) => linear / SPHERE_RADIUS,
        }
    }
}

pub fn samples(d: ParameterRange) -> Vec<f64> {
    (0..=16)
        .map(|i| {
            if i == 16 {
                d.end()
            } else {
                d.start() + d.length() * f64::from(i) / 16.0
            }
        })
        .collect()
}

/// Every p-curve of `after` draws, at 17 parameters, the model-space points
/// that the one of `before` draws on the frame `f`, within `error`.
pub fn assert_same_model(
    shape: Shape,
    before: &[Vec<LoopPcurve>],
    after: &[Vec<LoopPcurve>],
    f: &Frame,
    error: f64,
    what: &str,
) {
    for (lb, la) in before.iter().zip(after) {
        for (i, (b, a)) in lb.iter().zip(la).enumerate() {
            assert_eq!(b.pcurve.domain(), a.pcurve.domain(), "{what}: domain {i}");
            assert_eq!(
                b.pcurve.velocity(),
                a.pcurve.velocity(),
                "{what}: velocity {i}"
            );
            assert_eq!(b.forwards, a.forwards, "{what}: sense {i}");
            for t in samples(b.pcurve.domain()) {
                let (pb, pa) = (b.pcurve.evaluate(t).unwrap(), a.pcurve.evaluate(t).unwrap());
                let miss = distance(point(shape, f, pb.u, pb.v), point(shape, f, pa.u, pa.v));
                assert!(
                    miss <= error,
                    "{what}: edge {i}, t = {t}: moved by {miss:e}"
                );
            }
        }
    }
}

/// Each loop is continuous (to rounding) and every end lies in `along`.
pub fn assert_continuous_and_inside(
    case: Case,
    placed: &[Vec<LoopPcurve>],
    along: (f64, f64),
    what: &str,
) {
    for (n, l) in placed.iter().enumerate() {
        for (i, p) in l.iter().enumerate() {
            let next = &l[(i + 1) % l.len()];
            let (end, start) = (case.ends(p)[1], case.ends(next)[0]);
            assert!(
                (end - start).abs() < 1e-13,
                "{what}: loop {n} joint {i}: {end} vs {start}"
            );
            for e in case.ends(p) {
                assert!(
                    along.0 <= e && e <= along.1,
                    "{what}: loop {n} edge {i}: end {e} outside {along:?}"
                );
            }
        }
    }
}

/// `x` brought into `[-PI, PI]` by whole turns.
pub fn wrap(x: f64) -> f64 {
    x - TAU * (x / TAU).round()
}

/// The `f64` just above a positive `x`.
pub fn above(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

/// The `f64` just below a positive `x`.
pub fn below(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

/// Turns of the frame that the full-turn tests run over: 65 values from `-PI`
/// to `PI` inclusive, rounded to the grid as a closed form's angles are.
pub fn frame_turns() -> Vec<f64> {
    (0..=64)
        .map(|i| {
            let x = -PI + TAU * f64::from(i) / 64.0;
            (x / GRID).round() * GRID
        })
        .collect()
}
