//! Lines, circles and ellipses written as splines, with the map from their
//! parameters to the spline's, and seeded random numbers.

use crate::curve_roots::point;
use crate::fixtures::{frame, tol};
use geometry::{Circle, Curve, Ellipse, Line, ParameterRange};
use nurbs::{AngleMap, NurbsCurve};

/// A curve that P5-16 solves, and the same points as a spline.
pub struct Twin {
    pub curve: Box<dyn Curve>,
    pub spline: NurbsCurve,
    map: Option<AngleMap>,
}

impl Twin {
    pub fn line(line: Line) -> Self {
        let spline = NurbsCurve::from_line(&line).unwrap();
        Self {
            curve: Box::new(line),
            spline,
            map: None,
        }
    }

    pub fn circle(circle: Circle) -> Self {
        let spline = NurbsCurve::from_circle(&circle).unwrap();
        Self {
            spline,
            map: Some(AngleMap::from_circle(&circle)),
            curve: Box::new(circle),
        }
    }

    /// The spline of a unit circle, stretched along the axes of the ellipse. A
    /// spline moves with its control points under any linear map.
    pub fn ellipse(ellipse: Ellipse) -> Self {
        let flat = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let unit = Circle::new(flat, 1.0, ellipse.domain(), tol()).unwrap();
        let round = NurbsCurve::from_circle(&unit).unwrap();
        let on = ellipse.frame();
        let x = on.x_axis() * ellipse.x_radius();
        let y = on.y_axis() * ellipse.y_radius();
        let points = round.control_points().iter();
        let points = points.map(|p| on.origin() + x * p.x + y * p.y).collect();
        let weights = round.weights().to_vec();
        let spline = NurbsCurve::new(round.knots().clone(), points, weights).unwrap();
        Self {
            spline,
            map: Some(AngleMap::from_circle(&unit)),
            curve: Box::new(ellipse),
        }
    }

    /// The spline's parameter at the curve's.
    pub fn parameter(&self, of: f64) -> f64 {
        self.map.map_or(of, |map| map.parameter_at(of).unwrap())
    }
}

/// `curve` with every control point moved by `by`.
pub fn shifted(curve: &NurbsCurve, by: [f64; 3]) -> NurbsCurve {
    let by = point(by) - point([0.0; 3]);
    let points = curve.control_points().iter().map(|&p| p + by).collect();
    NurbsCurve::new(curve.knots().clone(), points, curve.weights().to_vec()).unwrap()
}

/// xorshift64*: the same numbers in every run.
pub struct Random(pub u64);

impl Random {
    /// A number from `low` up to `high`.
    pub fn between(&mut self, low: f64, high: f64) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        let share = (self.0.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11) as f64 / 2f64.powi(53);
        low + share * (high - low)
    }

    pub fn below(&mut self, count: usize) -> usize {
        (self.between(0.0, count as f64) as usize).min(count - 1)
    }

    pub fn pick<T: Copy>(&mut self, from: &[T]) -> T {
        from[self.below(from.len())]
    }

    /// A direction with no preferred axis.
    pub fn direction(&mut self) -> [f64; 3] {
        loop {
            let v = [0; 3].map(|_| self.between(-1.0, 1.0));
            let square: f64 = v.iter().map(|x| x * x).sum();
            if (0.01..1.0).contains(&square) {
                return v;
            }
        }
    }

    /// A range of angles: a whole turn, or an arc of 0.3 rad or more.
    pub fn arc(&mut self) -> ParameterRange {
        let start = self.between(-3.0, 3.0);
        let length = self.pick(&[std::f64::consts::TAU, 0.0]);
        let length = if length > 0.0 {
            length
        } else {
            self.between(0.3, 6.0)
        };
        ParameterRange::new(start, start + length).unwrap()
    }
}
