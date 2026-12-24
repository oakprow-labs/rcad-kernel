//! What a curve's height is measured from, and a quotient of two polynomials
//! that grows with the height along a spline.
//!
//! The height above a plane is such a quotient itself. The distance from the axis
//! of a cylinder is not, but its square is: `(x^2 + y^2) / w^2`, where `x` and `y`
//! are two coordinates times the weights and `w` is the sum of the weights.

use super::bernstein::product;
use geometry::{Point3, Vector3};

/// A plane or a cylinder through the origin of the points it measures.
#[derive(Clone, Copy)]
pub(super) enum Carrier {
    /// The plane with this normal.
    Plane(Vector3),
    /// The cylinder of this radius about the axis that is square to these two
    /// unit vectors. Its height is positive outside it.
    Cylinder([Vector3; 2], f64),
}

impl Carrier {
    /// The coordinates of `v` that the height depends on.
    pub fn coordinates(&self, v: Vector3) -> Vec<f64> {
        match self {
            Self::Plane(normal) => vec![v.dot(*normal)],
            Self::Cylinder(across, _) => across.iter().map(|&axis| v.dot(axis)).collect(),
        }
    }

    pub fn height(&self, point: Point3) -> f64 {
        let from = self.coordinates(point - Point3::new(0.0, 0.0, 0.0));
        match self {
            Self::Plane(_) => from[0],
            Self::Cylinder(_, radius) => from[0].hypot(from[1]) - radius,
        }
    }

    /// The unit vector at `point` along which the height grows, or zero on the
    /// axis of a cylinder.
    pub fn up(&self, point: Point3) -> Vector3 {
        match self {
            Self::Plane(normal) => *normal,
            Self::Cylinder(across, _) => {
                let from = self.coordinates(point - Point3::new(0.0, 0.0, 0.0));
                let distance = from[0].hypot(from[1]).max(f64::MIN_POSITIVE);
                across[0] * (from[0] / distance) + across[1] * (from[1] / distance)
            }
        }
    }

    /// The two polynomials of the quotient, for a curve with these `rows` of
    /// coordinates times the `weights`.
    pub fn quotient(&self, rows: &[Vec<f64>], weights: &[f64]) -> (Vec<f64>, Vec<f64>) {
        match self {
            Self::Plane(_) => (rows[0].clone(), weights.to_vec()),
            Self::Cylinder(..) => {
                let [x, y] = [0, 1].map(|i| product(&rows[i], &rows[i]));
                let squares = x.iter().zip(&y).map(|(x, y)| x + y).collect();
                (squares, product(weights, weights))
            }
        }
    }

    /// The degree of both, for a curve of this `degree`.
    pub fn quotient_degree(&self, degree: usize) -> usize {
        match self {
            Self::Plane(_) => degree,
            Self::Cylinder(..) => 2 * degree,
        }
    }

    /// The quotient at a height, or `None` if a cylinder has no point that far
    /// inside it.
    pub fn quotient_at(&self, height: f64) -> Option<f64> {
        match self {
            Self::Plane(_) => Some(height),
            Self::Cylinder(_, radius) => {
                let distance = radius + height;
                (distance >= 0.0).then_some(distance * distance)
            }
        }
    }

    /// The height at a quotient, or for a control point a bound on heights. The
    /// quotient of a control point can be negative for a cylinder: the curve may
    /// come as near as the axis then.
    pub fn height_at(&self, quotient: f64) -> f64 {
        match self {
            Self::Plane(_) => quotient,
            Self::Cylinder(_, radius) => quotient.max(0.0).sqrt() - radius,
        }
    }

    /// A bound on the rounding of the quotient's control points, and of the value
    /// `at`, if the coordinates are off by `rounding`. A square is off by twice the
    /// number times that.
    pub fn quotient_rounding(
        &self,
        rounding: f64,
        rows: &[Vec<f64>],
        weights: &[f64],
        at: f64,
    ) -> f64 {
        match self {
            Self::Plane(_) => rounding,
            Self::Cylinder(..) => {
                let points = rows[0].iter().zip(&rows[1]).zip(weights);
                let distances = points.map(|((x, y), w)| x.hypot(*y) / w.abs());
                2.0 * rounding * distances.fold(at.sqrt(), f64::max)
            }
        }
    }
}
