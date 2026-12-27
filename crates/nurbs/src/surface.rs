use crate::curve::control_box;
use crate::deboor::{self, Weight};
use crate::insert::{self, Polygon};
use crate::shared::{EvalError, FAST_RATIO_MIN, SMALL_DEGREE, check_points};
use crate::wide::{Real, Wide};
use crate::{KnotVector, MAX_DEGREE, NurbsCurve, NurbsError};
use geometry::{
    BoundingBox, GeometryError, MAX_DERIVATIVE_ORDER, ParameterRange, Point3, RigidTransform, Side,
    Surface, SurfaceDerivatives, Vector3,
};
use std::any::Any;
use std::sync::Arc;

/// One more than the highest order: how many there are, with 0.
const ORDERS: usize = MAX_DERIVATIVE_ORDER + 1;

/// `[i][j]` is the partial taken `i` times in `u` and `j` times in `v`. Those
/// above the order asked for, and `[0][0]`, are not used.
type Partials<const O: usize> = [[[f64; 3]; O]; O];

/// Orders below this are worked out in small tables.
const SMALL_ORDERS: usize = 3;

/// `[n][k]` is `n` over `k`, exact in an `f64`.
pub(crate) const BINOMIAL: [[f64; ORDERS]; ORDERS] = {
    let mut table = [[0.0; ORDERS]; ORDERS];
    let mut n = 0;
    while n < ORDERS {
        table[n][0] = 1.0;
        let mut k = 1;
        while k <= n {
            table[n][k] = table[n - 1][k - 1] + table[n - 1][k];
            k += 1;
        }
        n += 1;
    }
    table
};

/// The largest sine of the angle between `S_u` and `S_v` for which the normal
/// is undefined. Each partial is off by at least a few units in the last
/// place, so below this no digit of the direction of `S_u x S_v` is sure.
const PARALLEL_SINE: f64 = 16.0 * f64::EPSILON;

/// A rational tensor-product B-spline surface in model space.
///
/// It has its own degree and knots in each parameter, and a net of `nu` by
/// `nv` control points, where `nu` is
/// [`u_knots().control_point_count()`](KnotVector::control_point_count) and
/// `nv` likewise. Control point `(i, j)`, with `i < nu` and `j < nv`, is at
/// index `i * nv + j`: `v` runs fastest. The weights are in the same order.
///
/// Control points (in mm) and weights are kept as a pair, never
/// pre-multiplied, so positions read back exactly. Weights are strictly
/// positive. The surface is clamped: its corners are the corner control
/// points, and each of its four sides is the NURBS curve of that side's
/// control points.
///
/// As a [`Surface`], it lists every distinct interior knot as a break
/// ([`u_breaks`](Surface::u_breaks), [`v_breaks`](Surface::v_breaks)), and
/// [`derivatives_from`](Surface::derivatives_from) takes the polynomial piece
/// on the requested side in each parameter. Partials are rational and do not
/// vanish above the degrees, so every total order up to
/// [`MAX_DERIVATIVE_ORDER`] is computed, whatever the degrees.
/// [`bounding_box`](Surface::bounding_box) is the box of the control points,
/// which holds the surface because the weights are positive.
#[derive(Debug, Clone, PartialEq)]
pub struct NurbsSurface {
    u_knots: KnotVector,
    v_knots: KnotVector,
    points: Vec<Point3>,
    weights: Vec<f64>,
}

impl NurbsSurface {
    /// Checks, in this order, that there are `nu * nv` control points, as
    /// many weights, that every coordinate is finite, and that every weight
    /// is positive and finite. An error about a control point or a weight
    /// carries the first bad index, `i * nv + j`.
    ///
    /// Only the product of the counts is checked, so a net given with `u` and
    /// `v` exchanged is not detected.
    pub fn new(
        u_knots: KnotVector,
        v_knots: KnotVector,
        points: Vec<Point3>,
        weights: Vec<f64>,
    ) -> Result<Self, NurbsError> {
        // No list is as long as a saturated product.
        let expected = u_knots
            .control_point_count()
            .saturating_mul(v_knots.control_point_count());
        check_points(expected, &points, &weights)?;
        Ok(Self {
            u_knots,
            v_knots,
            points,
            weights,
        })
    }

    pub fn u_degree(&self) -> usize {
        self.u_knots.degree()
    }

    pub fn v_degree(&self) -> usize {
        self.v_knots.degree()
    }

    pub fn u_knots(&self) -> &KnotVector {
        &self.u_knots
    }

    pub fn v_knots(&self) -> &KnotVector {
        &self.v_knots
    }

    /// The net, with control point `(i, j)` at index `i * nv + j`.
    pub fn control_points(&self) -> &[Point3] {
        &self.points
    }

    /// The weights, in the order of [`control_points`](Self::control_points).
    pub fn weights(&self) -> &[f64] {
        &self.weights
    }

    /// The first and last knot in `u`.
    pub fn u_domain(&self) -> ParameterRange {
        self.u_knots.domain()
    }

    /// The first and last knot in `v`.
    pub fn v_domain(&self) -> ParameterRange {
        self.v_knots.domain()
    }

    /// The point at `(u, v)`, by de Boor's algorithm in `v` and then in `u`.
    ///
    /// At an interior knot the span to its right is used, and at the last
    /// knot the span to its left, as in [`KnotVector::find_span`]. The surface
    /// is continuous, so the value is the same either way. At a corner the
    /// control point comes back exactly, except that a coordinate of -0.0 can
    /// come back as 0.0.
    ///
    /// Fails with [`NurbsError::ParameterOutOfDomain`] if `u`, which is
    /// checked first, or `v` is NaN or outside its domain. The ends are
    /// inside. The error carries that parameter and its own domain.
    pub fn point_at(&self, u: f64, v: f64) -> Result<Point3, NurbsError> {
        Ok(self.point(u, v)?)
    }

    /// The same surface with `u` added `times` times to its `u` knots. The
    /// shape, the parameters and the derivatives stay as they are, to within
    /// rounding; `times` more rows of control points describe them. Control
    /// points that the new knot doesn't affect are kept exactly. If a new
    /// weight would be subnormal, all weights are first scaled by 2^52, which
    /// leaves the surface alone.
    ///
    /// Fails, in this order: if `u` is not strictly inside the `u` domain,
    /// even for 0 times ([`NurbsError::KnotNotInside`]); if it would then be
    /// there more than the `u` degree times
    /// ([`NurbsError::InteriorMultiplicityTooHigh`]); or with
    /// [`NurbsError::WeightsTooFarApart`].
    pub fn insert_knot_u(&self, u: f64, times: usize) -> Result<Self, NurbsError> {
        let (knots, lines) = insert::insert_knot(&self.u_knots, &self.u_lines(), u, times)?;
        let (points, weights) = across_u(&lines);
        Self::new(knots, self.v_knots.clone(), points, weights)
    }

    /// [`insert_knot_u`](Self::insert_knot_u) for `v`.
    pub fn insert_knot_v(&self, v: f64, times: usize) -> Result<Self, NurbsError> {
        let (knots, lines) = insert::insert_knot(&self.v_knots, &self.v_lines(), v, times)?;
        let (points, weights): (Vec<_>, Vec<_>) = lines.into_iter().unzip();
        let (points, weights) = (points.concat(), weights.concat());
        Self::new(self.u_knots.clone(), knots, points, weights)
    }

    /// The curve `v -> S(u, v)` at constant `u`. It has the surface's `v`
    /// knots exactly, and so its `v` parameter, degree and breaks. At either
    /// end of the `u` domain its control points and weights are the surface's
    /// own side, bit for bit.
    ///
    /// Where a side of the surface is collapsed, all its control points are
    /// equal: a curve that stays at one point and has no tangent.
    ///
    /// Fails if `u` is NaN or outside the `u` domain, ends included in it
    /// ([`NurbsError::ParameterOutOfDomain`]), or with
    /// [`NurbsError::WeightsTooFarApart`], never at the ends.
    pub fn curve_at_u(&self, u: f64) -> Result<NurbsCurve, NurbsError> {
        let (points, weights) = at_parameter(&self.u_knots, &self.u_lines(), u)?;
        NurbsCurve::new(self.v_knots.clone(), points, weights)
    }

    /// The curve `u -> S(u, v)` at constant `v`, as
    /// [`curve_at_u`](Self::curve_at_u).
    pub fn curve_at_v(&self, v: f64) -> Result<NurbsCurve, NurbsError> {
        let (points, weights) = at_parameter(&self.v_knots, &self.v_lines(), v)?;
        NurbsCurve::new(self.u_knots.clone(), points, weights)
    }

    /// The control polygons along `u`, one for each `j`.
    fn u_lines(&self) -> Vec<Polygon<Point3>> {
        let nv = self.v_knots.control_point_count();
        (0..nv)
            .map(|j| {
                let at = |i: usize| i * nv + j;
                let nu = self.u_knots.control_point_count();
                (
                    (0..nu).map(|i| self.points[at(i)]).collect(),
                    (0..nu).map(|i| self.weights[at(i)]).collect(),
                )
            })
            .collect()
    }

    /// The control polygons along `v`, one for each `i`.
    fn v_lines(&self) -> Vec<Polygon<Point3>> {
        let nv = self.v_knots.control_point_count();
        self.points
            .chunks(nv)
            .zip(self.weights.chunks(nv))
            .map(|(p, w)| (p.to_vec(), w.to_vec()))
            .collect()
    }

    /// Where the control points that act on a pair of spans start in the net,
    /// in the `i`-th of their `u_degree + 1` rows. Each row has
    /// `v_degree + 1` of them, side by side.
    fn local_row(&self, (u_span, v_span): (usize, usize), i: usize) -> usize {
        let row = u_span - self.u_degree() + i;
        row * self.v_knots.control_point_count() + v_span - self.v_degree()
    }

    /// The weights that act on a pair of spans, row by row.
    fn local_weights(&self, spans: (usize, usize)) -> impl Iterator<Item = &[f64]> {
        (0..=self.u_degree()).map(move |i| {
            let first = self.local_row(spans, i);
            &self.weights[first..=first + self.v_degree()]
        })
    }

    fn point(&self, u: f64, v: f64) -> Result<Point3, EvalError> {
        let spans = (self.u_knots.span(u)?, self.v_knots.span(v)?);
        // One choice does for both passes: a blend of weights never leaves
        // their range.
        let wide = self.local_weights(spans).any(deboor::need_wide);
        let small = self.u_degree().max(self.v_degree()) <= SMALL_DEGREE;
        let at = (u, v);
        let [x, y, z] = match (wide, small) {
            (false, true) => self.point_in::<f64, { SMALL_DEGREE + 1 }>(spans, at),
            (false, false) => self.point_in::<f64, { MAX_DEGREE + 1 }>(spans, at),
            (true, true) => self.point_in::<Wide, { SMALL_DEGREE + 1 }>(spans, at),
            (true, false) => self.point_in::<Wide, { MAX_DEGREE + 1 }>(spans, at),
        }?;
        Ok(Point3::new(x, y, z))
    }

    /// De Boor's algorithm in `v` on each row, and then in `u` on the points
    /// and weights that gives, with the weights in `W` throughout: the weight
    /// of a row can be too small to keep its digits in an `f64`.
    fn point_in<W: Weight, const D: usize>(
        &self,
        spans: (usize, usize),
        (u, v): (f64, f64),
    ) -> Result<[f64; 3], EvalError> {
        let (p, q) = (self.u_degree(), self.v_degree());
        let mut d = [[0.0; 3]; D];
        let mut w = [W::ZERO; D];
        for i in 0..=p {
            let first = self.local_row(spans, i);
            let mut row = [[0.0; 3]; D];
            let mut row_weights = [W::ZERO; D];
            for j in 0..=q {
                let c = self.points[first + j];
                row[j] = [c.x, c.y, c.z];
                row_weights[j] = W::of(self.weights[first + j]);
            }
            deboor::run(&self.v_knots, spans.1, &mut row, &mut row_weights, v);
            d[i] = row[q];
            w[i] = row_weights[q];
        }
        deboor::run(&self.u_knots, spans.0, &mut d, &mut w, u);
        deboor::finite(d[p])
    }

    /// The point and the partials up to `order`, each from the side given, or
    /// from the one [`Surface::derivatives`] means when it is `None`. Checks
    /// `u`'s domain and side, then `v`'s, then the order.
    fn package(
        &self,
        (u, v): (f64, f64),
        order: usize,
        (u_side, v_side): (Option<Side>, Option<Side>),
    ) -> Result<SurfaceDerivatives, GeometryError> {
        let u_side = self.u_knots.side_at(u, u_side)?;
        let v_side = self.v_knots.side_at(v, v_side)?;
        if order > MAX_DERIVATIVE_ORDER {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: MAX_DERIVATIVE_ORDER,
            });
        }
        // The point is the same from every side, and is always the one
        // `point_at` gives, bit for bit.
        let point = self.point(u, v)?;
        let at = (u, v);
        let sides = (u_side, v_side);
        if order < SMALL_ORDERS && self.u_degree().max(self.v_degree()) <= SMALL_DEGREE {
            let partials = self.partials::<SMALL_ORDERS, { SMALL_DEGREE + 1 }>(at, order, sides)?;
            Self::packed(point, order, &partials)
        } else {
            let partials = self.partials::<ORDERS, { MAX_DEGREE + 1 }>(at, order, sides)?;
            Self::packed(point, order, &partials)
        }
    }

    fn packed<const O: usize>(
        point: Point3,
        order: usize,
        partials: &Partials<O>,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        SurfaceDerivatives::from_fn(point, order, |i, j| {
            let [x, y, z] = partials[i][j];
            Vector3::new(x, y, z)
        })
    }

    /// The partials of total order `1..=order` at `(u, v)`. `order` is at most
    /// [`MAX_DERIVATIVE_ORDER`] and below `O`. `D` is above both degrees.
    ///
    /// Where the weights are further apart than [`FAST_RATIO_MIN`], or an
    /// `f64` overflows on the way, the steps are taken in [`Wide`] numbers.
    /// That bound suits a surface as it does a curve: a partial of total order
    /// 16 is divided by a knot interval at most 16 times.
    fn partials<const O: usize, const D: usize>(
        &self,
        (u, v): (f64, f64),
        order: usize,
        (u_side, v_side): (Side, Side),
    ) -> Result<Partials<O>, EvalError> {
        if order == 0 {
            return Ok([[[0.0; 3]; O]; O]);
        }
        let spans = (
            self.u_knots.span_from(u, u_side)?,
            self.v_knots.span_from(v, v_side)?,
        );
        let finite = |out: &Partials<O>| {
            (0..=order).all(|i| out[i][..=order - i].iter().flatten().all(|c| c.is_finite()))
        };
        let weights = || self.local_weights(spans).flatten();
        let largest = weights().fold(0.0, |a: f64, &b| a.max(b));
        if weights().all(|&w| w / largest >= FAST_RATIO_MIN) {
            let out = self.partials_in::<f64, O, D>((u, v), order, spans, largest);
            if finite(&out) {
                return Ok(out);
            }
        }
        let out = self.partials_in::<Wide, O, D>((u, v), order, spans, largest);
        if finite(&out) {
            Ok(out)
        } else {
            Err(EvalError::Overflow)
        }
    }

    /// The steps of [`partials`](Self::partials), in `R`, by the quotient-rule
    /// recurrence on the homogeneous surface (The NURBS Book, ch. 4).
    /// `largest` is the largest weight that acts on `spans`.
    ///
    /// The surface is `S = A / W`, with `A = sum N_i M_j w_ij P_ij` and
    /// `W = sum N_i M_j w_ij` polynomial on each pair of spans. Their partials
    /// come from control points differenced in `v` and then in `u` (The NURBS
    /// Book, ch. 3). Then, from `A = W S` by Leibniz's rule in each parameter,
    /// `S^(k,l) = (A^(k,l) - sum binom(k, i) binom(l, j) W^(i,j) S^(k-i,l-j)) / W`
    /// over `0 <= i <= k` and `0 <= j <= l` but not `i = j = 0`.
    ///
    /// The weights are divided by their largest, and the points are taken
    /// relative to one of them, which only moves `S`. That one is the point
    /// with the largest share of the result, `N_i M_j w_ij`, so that the terms
    /// that remain are small. On a side whose control points are all equal it
    /// is their common point, and every partial along the side is exactly 0.
    fn partials_in<R: Real, const O: usize, const D: usize>(
        &self,
        (u, v): (f64, f64),
        order: usize,
        spans: (usize, usize),
        largest: f64,
    ) -> Partials<O> {
        let (p, q) = (self.u_degree(), self.v_degree());
        let u_rows = self.u_knots.basis_rows::<R, D>(spans.0, u);
        let v_rows = self.v_knots.basis_rows::<R, D>(spans.1, v);
        let weight = |index: usize| R::of(self.weights[index]).div(R::of(largest));

        let mut base = self.points[self.local_row(spans, 0)];
        let mut most = R::ZERO;
        for (i, n) in u_rows[p][..=p].iter().enumerate() {
            let first = self.local_row(spans, i);
            for (j, m) in v_rows[q][..=q].iter().enumerate() {
                let share = n.mul(*m).mul(weight(first + j));
                if share.exceeds(most) {
                    most = share;
                    base = self.points[first + j];
                }
            }
        }
        let base = [base.x, base.y, base.z].map(R::of);

        // `across[j][i]` is the `j`-th derivative in `v` of local row `i`, as
        // `[w (P - base), w]`. Above a degree, derivatives are 0.
        let (u_top, v_top) = (order.min(p), order.min(q));
        let mut across = [[[R::ZERO; 4]; D]; O];
        for i in 0..=p {
            let first = self.local_row(spans, i);
            let mut row = [[R::ZERO; 4]; D];
            for j in 0..=q {
                let w = weight(first + j);
                let c = self.points[first + j];
                let moved = |c: usize, of: f64| w.mul(R::of(of).sub(base[c]));
                row[j] = [moved(0, c.x), moved(1, c.y), moved(2, c.z), w];
            }
            let row: [_; O] = self.v_knots.differentiate(spans.1, &v_rows, row, v_top);
            for (to, from) in across.iter_mut().zip(row) {
                to[i] = from;
            }
        }
        // `h[j][i]` is `[A, W]` taken `i` times in `u` and `j` times in `v`.
        let mut h = [[[R::ZERO; 4]; O]; O];
        for j in 0..=v_top {
            let top = u_top.min(order - j);
            h[j] = self.u_knots.differentiate(spans.0, &u_rows, across[j], top);
        }

        let w0 = h[0][0][3];
        // `s[0][0]` is the moved point.
        let mut s = [[[R::ZERO; 3]; O]; O];
        let mut out = [[[0.0; 3]; O]; O];
        for k in 0..=order {
            for l in 0..=order - k {
                let [x, y, z, _] = h[l][k];
                let mut a = [x, y, z];
                for i in 0..=k.min(u_top) {
                    for j in 0..=l.min(v_top) {
                        if i + j == 0 {
                            continue;
                        }
                        let f = R::of(BINOMIAL[k][i] * BINOMIAL[l][j]).mul(h[j][i][3]);
                        for c in 0..3 {
                            a[c] = a[c].sub(f.mul(s[k - i][l - j][c]));
                        }
                    }
                }
                s[k][l] = a.map(|c| c.div(w0));
                out[k][l] = s[k][l].map(R::to_f64);
            }
        }
        out
    }
}

/// The net and weights, in the order of [`NurbsSurface::new`], of polygons
/// along `u`, one for each `j`.
fn across_u(lines: &[Polygon<Point3>]) -> (Vec<Point3>, Vec<f64>) {
    let rows = lines.first().map_or(0, |line| line.0.len());
    let points = (0..rows)
        .flat_map(|i| lines.iter().map(move |line| line.0[i]))
        .collect();
    let weights = (0..rows)
        .flat_map(|i| lines.iter().map(move |line| line.1[i]))
        .collect();
    (points, weights)
}

/// The control points and weights of the curve at `t`, with one of each from
/// every one of `lines`, which are control polygons on `knots`.
///
/// At an end of the domain that is the first or last of each line. Elsewhere
/// `t` is inserted until it is a knot of full multiplicity, where each line
/// passes through a control point.
fn at_parameter(
    knots: &KnotVector,
    lines: &[Polygon<Point3>],
    t: f64,
) -> Result<Polygon<Point3>, NurbsError> {
    knots.find_span(t)?;
    let domain = knots.domain();
    fn pick(lines: &[Polygon<Point3>], index: impl Fn(usize) -> usize) -> Polygon<Point3> {
        lines
            .iter()
            .map(|(points, weights)| {
                let i = index(points.len());
                (points[i], weights[i])
            })
            .unzip()
    }
    if t == domain.start() {
        return Ok(pick(lines, |_| 0));
    }
    if t == domain.end() {
        return Ok(pick(lines, |len| len - 1));
    }
    let times = knots.degree() - knots.multiplicity(t);
    let (knots, lines) = insert::insert_knot(knots, lines, t, times)?;
    // `t` is there `degree` times, and each curve passes through the control
    // point before the first knot that is not below it.
    let below = knots.as_slice().partition_point(|&k| k < t);
    Ok(pick(&lines, |_| below - 1))
}

impl Surface for NurbsSurface {
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn u_domain(&self) -> ParameterRange {
        self.u_knots.domain()
    }

    fn v_domain(&self) -> ParameterRange {
        self.v_knots.domain()
    }

    /// [`point_at`](NurbsSurface::point_at), with the trait's error.
    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        Ok(self.point(u, v)?)
    }

    /// The partials from `After` in each parameter, and from `Before` at that
    /// parameter's end. The point is the one that
    /// [`evaluate`](Surface::evaluate) gives, to the bit, at every order.
    ///
    /// Checks `u`, `v` and then the order. Fails with
    /// [`GeometryError::Overflow`] if any partial of total order up to `order`,
    /// or the rounding error of the terms it is summed from, is too large for
    /// an `f64`. A lower order may still succeed. Weights of any positive
    /// finite size work.
    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.package((u, v), order, (None, None))
    }

    /// Checks `u` and its side, `v` and its side, and then the order.
    /// Overflows as [`derivatives`](Surface::derivatives) does, and gives the
    /// same point.
    fn derivatives_from(
        &self,
        u: f64,
        v: f64,
        order: usize,
        u_side: Side,
        v_side: Side,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.package((u, v), order, (Some(u_side), Some(v_side)))
    }

    /// The distinct interior knots in `u`, ascending.
    fn u_breaks(&self) -> Vec<f64> {
        self.u_knots.interior()
    }

    /// The distinct interior knots in `v`, ascending.
    fn v_breaks(&self) -> Vec<f64> {
        self.v_knots.interior()
    }

    /// The unit vector along `S_u x S_v`, from the partials that
    /// [`derivatives`](Surface::derivatives) gives, so on a break from the
    /// ones after it.
    ///
    /// Fails with [`GeometryError::UndefinedNormal`] where `S_u` or `S_v` is
    /// exactly zero, as it is all along a side whose control points are all
    /// equal, and where the sine of the angle between them is at most
    /// `16 * f64::EPSILON`, since then no digit of the direction is sure.
    /// Before that it fails wherever `derivatives` does.
    ///
    /// The direction is only as good as `S_u` and `S_v`. Each loses digits
    /// where the terms it is summed from cancel, most of all where one weight
    /// far outweighs the others. Two parallel partials can then look as if they
    /// were not, as on a surface whose points all lie on one line, and the
    /// direction returned is noise.
    ///
    /// This says whether there is a direction to return, not whether a face is
    /// degenerate within a modelling tolerance. For that, use
    /// [`checked_normal`](Surface::checked_normal).
    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        let d = self.derivatives(u, v, 1)?;
        let undefined = GeometryError::UndefinedNormal { u, v };
        // Unit vectors first, so that the product of two tiny or two huge
        // partials doesn't leave the range of an `f64`.
        let unit = |i: usize, j: usize| {
            let partial = d.get(i, j).ok_or(undefined)?;
            partial.normalized().map_err(|_| undefined)
        };
        let cross = unit(1, 0)?.cross(unit(0, 1)?);
        if cross.length() <= PARALLEL_SINE {
            return Err(undefined);
        }
        cross.normalized().map_err(|_| undefined)
    }

    /// The box of all the control points, exactly. It is not padded.
    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        control_box(&self.points)
    }

    /// Each control point is moved, in index order, and the weights and
    /// knots are kept, which moves a rational surface exactly. The only error
    /// is [`GeometryError::Overflow`].
    fn moved(
        &self,
        transform: &RigidTransform,
    ) -> Result<Arc<dyn Surface + Send + Sync>, GeometryError> {
        Ok(Arc::new(Self {
            u_knots: self.u_knots.clone(),
            v_knots: self.v_knots.clone(),
            points: self
                .points
                .iter()
                .map(|p| transform.apply_point(*p))
                .collect::<Result<_, _>>()?,
            weights: self.weights.clone(),
        }))
    }
}
