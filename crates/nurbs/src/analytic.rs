//! Lines and circles as splines.

use crate::{AngleMap, KnotVector, NurbsCurve, NurbsCurve2, NurbsError};
use geometry::{Circle, Curve, Frame, Line, Point2, Point3};
use numeric::Tolerance;

impl NurbsCurve {
    /// `line` as a spline of degree 1, with the line's own domain and the same
    /// point at every parameter, up to rounding. The knots are the ends of the
    /// domain, in millimetres, and the weights are 1.
    ///
    /// Alone this gives no p-curve. An edge's curve and its p-curves are
    /// converted together or not at all: use
    /// [`from_line_on_plane`](Self::from_line_on_plane) for an edge.
    ///
    /// Fails with [`NurbsError::KnotOutOfRange`] if an end of the domain is
    /// further from zero than [`MAX_KNOT`](crate::MAX_KNOT) (`MAX_KNOT` itself
    /// is accepted).
    pub fn from_line(line: &Line) -> Result<Self, NurbsError> {
        let (s, e) = (line.domain().start(), line.domain().end());
        // Built first, so that a domain too large is reported as that.
        let knots = KnotVector::new(1, vec![s, s, e, e])?;
        let points = vec![point_on(line, s)?, point_on(line, e)?];
        Self::new(knots, points, vec![1.0, 1.0])
    }

    /// `circle`, or the arc of it, as a rational spline of degree 2, with the
    /// circle's own domain and the same set of points, up to rounding.
    ///
    /// The parameter is **not** the circle's angle: the point at `t` is the
    /// circle's point at [`AngleMap::angle_at(t)`](AngleMap::angle_at). The
    /// domain is cut into the fewest equal arcs of at most a quarter turn
    /// (`<=`), one to four. The knots are the angles where they join, each
    /// interior one twice; the weights are 1 at the joins and the cosine of
    /// half an arc between them. At each join the control point equals
    /// [`Circle::evaluate`](geometry::Curve::evaluate) there. So the two ends
    /// of a full circle coincide up to rounding, not bit for bit, as a
    /// `Circle`'s do.
    ///
    /// Use [`from_circle_on_plane`](Self::from_circle_on_plane) for an edge, as
    /// for [`from_line`](Self::from_line).
    ///
    /// Fails with [`NurbsError::Overflow`] if a control point has a coordinate
    /// too large for an `f64`. A corner lies up to `sqrt(2)` radii from the
    /// centre, so this can happen where every point of the circle is finite.
    ///
    /// ```
    /// use geometry::{Circle, Curve, Frame, ParameterRange, Point3, Vector3};
    /// use numeric::Tolerance;
    /// use rcad_nurbs::{AngleMap, NurbsCurve};
    ///
    /// let tolerance = Tolerance::default();
    /// let frame = Frame::new(
    ///     Point3::new(0.0, 0.0, 0.0),
    ///     Vector3::new(0.0, 0.0, 1.0),
    ///     Vector3::new(1.0, 0.0, 0.0),
    ///     tolerance,
    /// )?;
    /// let circle = Circle::new(frame, 50.0, ParameterRange::FULL_TURN, tolerance)?;
    /// let spline = NurbsCurve::from_circle(&circle)?;
    ///
    /// let p = spline.point_at(1.0)?;
    /// let angle = AngleMap::from_circle(&circle).angle_at(1.0)?;
    /// assert!((p - circle.evaluate(angle)?).length() < 1e-12);
    /// // The circle's own point at 1 rad is over half a millimetre away.
    /// assert!((p - circle.evaluate(1.0)?).length() > 0.5);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn from_circle(circle: &Circle) -> Result<Self, NurbsError> {
        let map = AngleMap::from_circle(circle);
        let joins = map.joins();
        let (start, end) = (joins[0], joins[joins.len() - 1]);

        let mut knots = vec![start; 3];
        let mut points = vec![point_on(circle, start)?];
        let mut weights = vec![1.0];
        for arc in joins.windows(2) {
            let (a, b) = (arc[0], arc[1]);
            let weight = ((b - a) / 2.0).cos();
            knots.extend([b, b]);
            points.extend([corner(circle, a, b, weight)?, point_on(circle, b)?]);
            weights.extend([weight, 1.0]);
        }
        knots.push(end);
        Self::new(KnotVector::new(2, knots)?, points, weights)
    }

    /// [`from_line`](Self::from_line), with its p-curve on a plane.
    ///
    /// `frame` is the plane's: [`Plane::frame`](geometry::Plane::frame). The
    /// p-curve `p` has the same knots and weights as the curve `C`, so
    /// `S(p(t)) = C(t)` at every `t`, up to rounding and to how far `C` is out
    /// of the plane. Its control points are the curve's, in the frame's x and
    /// y axes. A `Plane`'s domain is not an input and is not checked: size the
    /// plane to hold the p-curve. An edge between two planes needs two calls,
    /// and both return the same curve.
    ///
    /// Fails as `from_line` does, first. Then, control point by control point:
    /// with [`NurbsError::Overflow`] if it is too far from the frame's origin
    /// for an `f64`, or with [`NurbsError::NotOnPlane`] if its distance from
    /// the plane is not under `tolerance.linear()` (`<`, so a distance equal to
    /// it is refused).
    pub fn from_line_on_plane(
        line: &Line,
        frame: &Frame,
        tolerance: Tolerance,
    ) -> Result<(Self, NurbsCurve2), NurbsError> {
        let curve = Self::from_line(line)?;
        let pcurve = curve.pcurve_on_plane(frame, tolerance)?;
        Ok((curve, pcurve))
    }

    /// [`from_circle`](Self::from_circle), with its p-curve on a plane, under
    /// the rules of [`from_line_on_plane`](Self::from_line_on_plane).
    ///
    /// The plane may face against the circle's axis; the p-curve then runs
    /// clockwise. The distance is tested at the control points, which hold the
    /// curve between them. A tilted arc whose own points are all within
    /// tolerance can therefore be refused, when a corner, at most `sqrt(2)`
    /// times as far out as its arc, is not.
    pub fn from_circle_on_plane(
        circle: &Circle,
        frame: &Frame,
        tolerance: Tolerance,
    ) -> Result<(Self, NurbsCurve2), NurbsError> {
        let curve = Self::from_circle(circle)?;
        let pcurve = curve.pcurve_on_plane(frame, tolerance)?;
        Ok((curve, pcurve))
    }

    /// The curve's p-curve on the plane of `frame`: the same knots and
    /// weights, and the control points in the frame's x and y axes.
    ///
    /// A plane is affine in its parameters, and a point of the curve is a
    /// weighted mean of the control points. So at any parameter the two differ
    /// by the same mean of the control points' distances from the plane, which
    /// is at most the largest of them.
    ///
    /// Fails with [`NurbsError::NotOnPlane`] for the first control point whose
    /// distance from the plane is not under `tolerance.linear()` (`<`), so a
    /// distance equal to it is refused, and with [`NurbsError::Overflow`] if a
    /// coordinate in the frame is not finite. The p-curve's parameter is the
    /// curve's own, so it runs the way the curve does.
    ///
    /// ```
    /// use geometry::{Frame, Point3, Vector3};
    /// use numeric::Tolerance;
    /// use rcad_nurbs::{KnotVector, NurbsCurve};
    ///
    /// let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0])?;
    /// let line = NurbsCurve::new(
    ///     knots,
    ///     vec![Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, 1.0, 0.0)],
    ///     vec![1.0, 1.0],
    /// )?;
    /// let tolerance = Tolerance::default();
    /// let xy = Frame::new(
    ///     Point3::new(0.0, 0.0, 0.0),
    ///     Vector3::new(0.0, 0.0, 1.0),
    ///     Vector3::new(1.0, 0.0, 0.0),
    ///     tolerance,
    /// )?;
    /// let pcurve = line.pcurve_on_plane(&xy, tolerance)?;
    /// assert_eq!(pcurve.control_points()[1].u, 2.0);
    /// assert_eq!(pcurve.control_points()[1].v, 1.0);
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn pcurve_on_plane(
        &self,
        frame: &Frame,
        tolerance: Tolerance,
    ) -> Result<NurbsCurve2, NurbsError> {
        let mut points = Vec::with_capacity(self.control_points().len());
        for (index, &p) in self.control_points().iter().enumerate() {
            let arm = p - frame.origin();
            let u = arm.dot(frame.x_axis());
            let v = arm.dot(frame.y_axis());
            let height = arm.dot(frame.z_axis());
            if ![u, v, height].iter().all(|c| c.is_finite()) {
                return Err(NurbsError::Overflow);
            }
            if !tolerance.is_zero(height) {
                return Err(NurbsError::NotOnPlane {
                    index,
                    distance: height.abs(),
                });
            }
            points.push(Point2::new(u, v));
        }
        NurbsCurve2::new(self.knots().clone(), points, self.weights().to_vec())
    }
}

/// The curve's point at `u`, which must be in its domain.
fn point_on(curve: &impl Curve, u: f64) -> Result<Point3, NurbsError> {
    // With `u` in the domain, the point can only be too large.
    curve.evaluate(u).map_err(|_| NurbsError::Overflow)
}

/// Where the circle's tangents at the angles `a` and `b` meet; `cos_half` is
/// the cosine of half the angle between them.
///
/// This is `radius / cos_half` out along the bisector, whose direction is the
/// sum of the two end directions over `2 cos_half`. Not the direction of
/// `(a + b) / 2`: far from zero that angle is rounded by enough to slide the
/// corner sideways, and the spline would no longer be a circle.
fn corner(circle: &Circle, a: f64, b: f64, cos_half: f64) -> Result<Point3, NurbsError> {
    let frame = circle.frame();
    let ((sin_a, cos_a), (sin_b, cos_b)) = (a.sin_cos(), b.sin_cos());
    let scale = 2.0 * cos_half * cos_half;
    let arm =
        frame.x_axis() * ((cos_a + cos_b) / scale) + frame.y_axis() * ((sin_a + sin_b) / scale);
    let corner = frame.origin() + arm * circle.radius();
    if corner.is_finite() {
        Ok(corner)
    } else {
        Err(NurbsError::Overflow)
    }
}
