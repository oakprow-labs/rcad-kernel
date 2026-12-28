use crate::restrict::restrict_error;
use crate::shared::{Coords, Core, Derivatives};
use crate::{KnotVector, NurbsError};
use geometry::{Curve2, Curve2Derivatives, GeometryError, ParameterRange, Point2, Side, Vector2};
use std::any::Any;
use std::sync::Arc;

impl Coords<2> for Point2 {
    fn to_array(self) -> [f64; 2] {
        [self.u, self.v]
    }

    fn from_array([u, v]: [f64; 2]) -> Self {
        Point2::new(u, v)
    }
}

/// A rational B-spline curve in the (u, v) parameter space of a surface: a
/// p-curve.
///
/// The same storage, checks and evaluation as [`NurbsCurve`](crate::NurbsCurve),
/// which it shares a private core with, but a separate type: it implements
/// [`Curve2`], never [`Curve`](geometry::Curve), so a parameter-space curve
/// cannot be passed where a model-space one is expected.
///
/// ```compile_fail
/// use geometry::{Curve, Point2};
/// use rcad_nurbs::{KnotVector, NurbsCurve2};
///
/// fn model_space(_: &dyn Curve) {}
///
/// let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
/// let pcurve = NurbsCurve2::new(
///     knots,
///     vec![Point2::new(0.0, 0.0), Point2::new(1.0, 1.0)],
///     vec![1.0, 1.0],
/// )
/// .unwrap();
/// model_space(&pcurve); // a p-curve is not a `Curve`
/// ```
///
/// Its knots are kept exactly, so it shares its edge's parameter. As a
/// [`Curve2`] it lists every distinct interior knot as a break, as
/// `NurbsCurve` does.
#[derive(Debug, Clone, PartialEq)]
pub struct NurbsCurve2 {
    pub(crate) core: Core<Point2, 2>,
}

impl NurbsCurve2 {
    /// Fails if there is not one finite point and one weight per control
    /// point of `knots`, or a weight is not a positive finite number.
    pub fn new(
        knots: KnotVector,
        points: Vec<Point2>,
        weights: Vec<f64>,
    ) -> Result<Self, NurbsError> {
        Ok(Self {
            core: Core::new(knots, points, weights)?,
        })
    }

    /// The clamped curve with the shape and the parameter of an unclamped
    /// one, to within rounding. `knots` is any non-decreasing list of
    /// `points.len() + degree + 1` knots, such as a uniform or periodic one,
    /// and the curve's domain is
    /// `[knots[degree], knots[points.len()]]`. Input that is already clamped
    /// comes back exactly.
    ///
    /// A control point that has no effect inside the domain is dropped, so
    /// the knot at an end of the domain may be repeated any number of times,
    /// and so may those outside it. If a new weight would be subnormal, all
    /// weights are first scaled by 2^52, which leaves the curve alone.
    ///
    /// Checks, in this order: the degree, the number of knots, their size
    /// and their order, as [`KnotVector::new`] does; that the domain is not
    /// empty ([`NurbsError::EmptyDomain`]); that no knot strictly inside it is
    /// repeated more than `degree` times; then the control points and
    /// weights, as [`new`](Self::new) does. Indices in errors are those of the
    /// input. Last, it can fail with [`NurbsError::WeightsTooFarApart`].
    pub fn from_unclamped(
        degree: usize,
        knots: Vec<f64>,
        points: Vec<Point2>,
        weights: Vec<f64>,
    ) -> Result<Self, NurbsError> {
        Ok(Self {
            core: Core::from_unclamped(degree, knots, points, weights)?,
        })
    }

    pub fn degree(&self) -> usize {
        self.core.knots().degree()
    }

    pub fn knots(&self) -> &KnotVector {
        self.core.knots()
    }

    pub fn control_points(&self) -> &[Point2] {
        self.core.points()
    }

    pub fn weights(&self) -> &[f64] {
        self.core.weights()
    }

    /// The first and last knot.
    pub fn domain(&self) -> ParameterRange {
        self.core.knots().domain()
    }

    /// The point at `t`, by de Boor's algorithm, as
    /// [`NurbsCurve::point_at`](crate::NurbsCurve::point_at).
    ///
    /// Fails if `t` is NaN or outside the domain.
    pub fn point_at(&self, t: f64) -> Result<Point2, NurbsError> {
        Ok(self.core.point_at(t)?)
    }

    /// The same curve with `t` added `times` times to its knots. The shape,
    /// the parameter and the derivatives stay as they are, to within
    /// rounding; `times` more control points describe them. Control points
    /// that the new knot doesn't affect are kept exactly. If a new weight
    /// would be subnormal, all weights are first scaled by 2^52, which leaves
    /// the curve alone.
    ///
    /// Fails if `t` is not strictly inside the domain, if it would then be
    /// there more than `degree` times, or with
    /// [`NurbsError::WeightsTooFarApart`].
    pub fn insert_knot(&self, t: f64, times: usize) -> Result<Self, NurbsError> {
        Ok(Self {
            core: self.core.insert_knot(t, times)?,
        })
    }

    /// The part of the curve before `t` and the part after it. Each keeps
    /// the curve's parameter: the first is over `[start, t]`, the second over
    /// `[t, end]`, and the knots between are kept exactly. The first piece's
    /// last control point and weight are the second's first, bit for bit.
    ///
    /// Shape, derivatives and weights are kept as
    /// [`insert_knot`](Self::insert_knot) keeps them; a scaling of the
    /// weights is the same in both pieces.
    ///
    /// Fails if `t` is not strictly inside the domain
    /// ([`NurbsError::KnotNotInside`]), or with
    /// [`NurbsError::WeightsTooFarApart`].
    pub fn split(&self, t: f64) -> Result<(Self, Self), NurbsError> {
        let (before, after) = self.core.split(t)?;
        Ok((Self { core: before }, Self { core: after }))
    }

    /// The part of the curve over `range`, as a clamped curve with `range` as
    /// its domain. The parameter is kept, and so are the knots inside the
    /// range, exactly. The whole domain gives the same curve exactly.
    ///
    /// Shape, derivatives and weights are kept as
    /// [`insert_knot`](Self::insert_knot) keeps them; only weights that act
    /// on the range count.
    ///
    /// Fails if an end of `range` is outside the domain
    /// ([`NurbsError::ParameterOutOfDomain`], the start checked first), or
    /// with [`NurbsError::WeightsTooFarApart`].
    pub fn restrict(&self, range: ParameterRange) -> Result<Self, NurbsError> {
        Ok(Self {
            core: self.core.restrict(range)?,
        })
    }

    fn package(
        &self,
        t: f64,
        order: usize,
        side: Option<Side>,
    ) -> Result<Curve2Derivatives, GeometryError> {
        let (point, ders): (Point2, Derivatives<2>) =
            self.core.checked_derivatives(t, order, side)?;
        Curve2Derivatives::from_fn(point, order, |k| {
            let [u, v] = ders[k];
            Vector2::new(u, v)
        })
    }
}

impl Curve2 for NurbsCurve2 {
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        self.core.knots().domain()
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        Ok(self.core.point_at(t)?)
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        self.package(t, order, None)
    }

    fn derivatives_from(
        &self,
        t: f64,
        order: usize,
        side: Side,
    ) -> Result<Curve2Derivatives, GeometryError> {
        self.package(t, order, Some(side))
    }

    fn breaks(&self) -> Vec<f64> {
        self.core.breaks()
    }

    /// [`restrict`](Self::restrict), as for
    /// [`NurbsCurve`](crate::NurbsCurve)'s `restricted`.
    fn restricted(
        &self,
        range: ParameterRange,
    ) -> Result<Arc<dyn Curve2 + Send + Sync>, GeometryError> {
        Ok(Arc::new(self.restrict(range).map_err(restrict_error)?))
    }
}
