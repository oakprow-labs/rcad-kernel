use crate::least_squares::point_rows;
use crate::parameters::distance;
use crate::schoenberg_whitney::check_columns;
use crate::{EndCondition, FitError, Parameterization, least_squares_control_points};
use geometry::Point3;
use nurbs::{KnotVector, NurbsSurface};
use std::fmt;

/// One of a surface's two parameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Direction {
    U,
    V,
}

impl fmt::Display for Direction {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::U => "u",
            Self::V => "v",
        })
    }
}

/// What was wrong with the parameters of one direction of a grid.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ParameterFault {
    /// Parameter `index` is NaN or infinite.
    NonFinite { index: usize },
    /// Parameter `index` is smaller than the one before it.
    NotSorted { index: usize },
    /// Parameter `index` is outside the knots' domain, or NaN.
    OutOfDomain { index: usize, parameter: f64 },
    /// The first and last parameter are equal.
    EmptyDomain { parameter: f64 },
    /// Basis function `basis` has no parameter of its own in its support.
    SchoenbergWhitney { basis: usize },
    /// The parameters barely determine control point `column`.
    RankDeficient { ratio: f64, column: usize },
    /// Parameter `index` came out equal to the one before it: the two lines of
    /// the grid are the same points, or nearly so beside its size.
    Coincident { index: usize },
}

impl fmt::Display for ParameterFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonFinite { index } => write!(f, "parameter {index} is not finite"),
            Self::NotSorted { index } => {
                write!(f, "parameter {index} is less than the one before it")
            }
            Self::OutOfDomain { index, parameter } => {
                write!(
                    f,
                    "parameter {index}, {parameter}, is outside the knots' domain"
                )
            }
            Self::EmptyDomain { parameter } => {
                write!(f, "the first and last parameter are both {parameter}")
            }
            Self::SchoenbergWhitney { basis } => {
                write!(f, "basis function {basis} has no parameter of its own")
            }
            Self::RankDeficient { ratio, column } => write!(
                f,
                "the parameters barely determine control point {column}: \
                 the rank ratio is {ratio}"
            ),
            Self::Coincident { index } => {
                write!(f, "parameter {index} equals the one before it")
            }
        }
    }
}

/// The parameters of a grid's lines in each direction.
#[derive(Debug, Clone, PartialEq)]
pub struct GridParameters {
    pub u: Vec<f64>,
    pub v: Vec<f64>,
}

/// Parameters for a grid of points, `points[k * v_count + l]` being the point
/// at `u` index `k` and `v` index `l`.
///
/// The whole grid shares one list in each direction. A step from one line of
/// points to the next counts as the sum, over every pair of points it joins,
/// of their distance raised to the exponent of `parameterization`. The running
/// sums are divided by the total, as for a curve. The first parameter is
/// exactly 0, the last exactly 1, and each is strictly greater than the one
/// before.
///
/// With an exponent over 0, a longer line thus has more say than a short one,
/// and a line that is one point, such as a pole, has none. If rounding has
/// spread the points of a pole, it still has next to none with
/// centripetal parameters or chord length. With exponent 0 every step counts
/// the same. Points may be equal within a line as long as each step moves some
/// point.
///
/// Fails, in this order, with:
///
/// 1. [`FitError::TooFewPoints`] if a count is under 2, `u_count` first;
/// 2. [`FitError::GridCountMismatch`] if `points.len()` is not
///    `u_count * v_count`;
/// 3. [`FitError::NonFinitePoint`], with the index into `points`;
/// 4. for `u`, then for `v`:
///    - [`FitError::Overflow`] if a distance or the total is not finite;
///    - [`FitError::CollapsedGrid`] if no step moves any point;
///    - [`FitError::GridParameters`] with [`ParameterFault::Coincident`] at
///      the first step that moves no point, or is so small beside the total
///      that two parameters come out equal.
pub fn grid_parameters(
    points: &[Point3],
    u_count: usize,
    v_count: usize,
    parameterization: Parameterization,
) -> Result<GridParameters, FitError> {
    for count in [u_count, v_count] {
        if count < 2 {
            return Err(FitError::TooFewPoints { count });
        }
    }
    check_grid_count(u_count, v_count, points.len())?;
    if let Some(index) = points
        .iter()
        .position(|p| !(p.x.is_finite() && p.y.is_finite() && p.z.is_finite()))
    {
        return Err(FitError::NonFinitePoint { index });
    }
    // The points that step `i` joins, one pair for each line.
    let u_step = |i: usize| {
        (0..v_count).map(move |l| (&points[(i - 1) * v_count + l], &points[i * v_count + l]))
    };
    let v_step = |i: usize| {
        (0..u_count).map(move |k| (&points[k * v_count + i - 1], &points[k * v_count + i]))
    };
    Ok(GridParameters {
        u: shared_parameters(u_count, u_step, parameterization, Direction::U)?,
        v: shared_parameters(v_count, v_step, parameterization, Direction::V)?,
    })
}

fn shared_parameters<'a, I: Iterator<Item = (&'a Point3, &'a Point3)>>(
    count: usize,
    step: impl Fn(usize) -> I,
    parameterization: Parameterization,
    direction: Direction,
) -> Result<Vec<f64>, FitError> {
    let mut sums = vec![0.0];
    // The first step that moves no point.
    let mut still = None;
    let mut collapsed = true;
    let mut total = 0.0;
    for i in 1..count {
        let mut moves = false;
        let mut sum = 0.0;
        for (a, b) in step(i) {
            let d = distance(a, b);
            if !d.is_finite() {
                return Err(FitError::Overflow);
            }
            moves |= a != b;
            sum += parameterization.weigh(d);
        }
        if moves {
            collapsed = false;
        } else if still.is_none() {
            still = Some(i);
        }
        total += sum;
        sums.push(total);
    }
    if !total.is_finite() {
        return Err(FitError::Overflow);
    }
    if collapsed {
        return Err(FitError::CollapsedGrid { direction });
    }
    let mut parameters: Vec<f64> = sums.iter().map(|s| s / total).collect();
    parameters[count - 1] = 1.0;
    match (1..count).find(|&i| still == Some(i) || parameters[i] <= parameters[i - 1]) {
        Some(index) => Err(FitError::GridParameters {
            direction,
            fault: ParameterFault::Coincident { index },
        }),
        None => Ok(parameters),
    }
}

pub(crate) fn check_grid_count(
    u_count: usize,
    v_count: usize,
    found: usize,
) -> Result<(), FitError> {
    let expected = u_count.saturating_mul(v_count);
    if found != expected {
        return Err(FitError::GridCountMismatch { expected, found });
    }
    Ok(())
}

/// The control net on exactly `u_knots` and `v_knots`, with weights all 1,
/// that is nearest to a grid of rows: it minimises the sum over the grid of
/// `|S(u_k, v_l) - rows[k * v_count + l]|^2`, where `v_count` is the number of
/// `v_parameters`.
///
/// Control point `(i, j)` is at `i * nv + j` for `nv` control points along
/// `v`, as in [`NurbsSurface`]. A row is `K` numbers, such as the coordinates
/// of a point.
///
/// Every line along `v` is fitted first, then every column of the result along
/// `u`. The matrix of the whole problem is the Kronecker product of the two
/// directions' matrices, so this is the exact minimiser. No boundary is fixed:
/// the corners of the surface are near the grid's and not on them. That holds
/// for a side of equal rows too, which need not be a point: it can be the level
/// edge of a height field. [`least_squares_surface`] keeps a side that is one
/// point.
///
/// The parameters of each direction are non-decreasing and in its knots'
/// domain, both ends included. The first and last need not be the domain's
/// ends. Every row counts, also at equal parameters. Each column of the rows is
/// fitted on its own, as by [`least_squares_control_points`]: it gives the same
/// bits whatever the others hold, and a constant column gives its constant, bit
/// for bit.
///
/// Fails, in this order, with:
///
/// 1. [`FitError::GridCountMismatch`] unless `rows.len()` is the product of
///    the parameter counts;
/// 2. [`FitError::NonFinitePoint`], with the index into `rows`;
/// 3. [`FitError::GridParameters`] for `u`, then for `v`: the first parameter
///    that is [`OutOfDomain`](ParameterFault::OutOfDomain) (NaN too) or
///    [`NotSorted`](ParameterFault::NotSorted), then
///    [`SchoenbergWhitney`](ParameterFault::SchoenbergWhitney);
/// 4. [`FitError::Overflow`], or [`FitError::GridParameters`] with
///    [`RankDeficient`](ParameterFault::RankDeficient), from the fit of the
///    lines along `v`, then of the columns along `u`.
pub fn least_squares_surface_control_points<const K: usize>(
    u_knots: &KnotVector,
    v_knots: &KnotVector,
    u_parameters: &[f64],
    v_parameters: &[f64],
    rows: &[[f64; K]],
) -> Result<Vec<[f64; K]>, FitError> {
    check_grid_count(u_parameters.len(), v_parameters.len(), rows.len())?;
    check_finite(rows)?;
    fit_net(
        [u_knots, v_knots],
        [u_parameters, v_parameters],
        rows,
        &HeldSides::default(),
    )
}

pub(crate) fn check_finite<const K: usize>(rows: &[[f64; K]]) -> Result<(), FitError> {
    match rows.iter().position(|r| r.iter().any(|x| !x.is_finite())) {
        Some(index) => Err(FitError::NonFinitePoint { index }),
        None => Ok(()),
    }
}

/// How far a point of a side may be from the first one, in each coordinate, as
/// a share of the largest coordinate of the grid, for the side to be one point:
/// at most this. Rounding spreads the pole of a sphere that was turned and moved
/// by less, unless numbers on the way were about ten times that coordinate or
/// more.
const ONE_POINT_SPREAD: f64 = 16.0 * f64::EPSILON;

/// The point that every control point of a side is held at, for the sides at
/// the start and the end of `u` and of `v`. `None` is a free side.
#[derive(Debug, Clone, Copy)]
pub(crate) struct HeldSides<const K: usize> {
    u: [Option<[f64; K]>; 2],
    v: [Option<[f64; K]>; 2],
}

impl<const K: usize> Default for HeldSides<K> {
    fn default() -> Self {
        Self {
            u: [None; 2],
            v: [None; 2],
        }
    }
}

impl<const K: usize> HeldSides<K> {
    /// The sides of a grid of finite points that are one point to rounding.
    /// `domains` holds the ends of each direction's domain. Only the lines
    /// whose parameter is exactly an end are on that side, and a side without
    /// one is free.
    pub(crate) fn of_points(
        domains: [[f64; 2]; 2],
        [u_parameters, v_parameters]: [&[f64]; 2],
        points: &[[f64; K]],
    ) -> Self {
        let size = points.iter().flatten().fold(0.0f64, |m, x| m.max(x.abs()));
        let spread = ONE_POINT_SPREAD * size;
        let mv = v_parameters.len();
        let u = domains[0].map(|end| {
            let on_side = |&(q, _): &(usize, _)| u_parameters[q / mv] == end;
            one_point(points.iter().enumerate().filter(on_side), spread)
        });
        let v = domains[1].map(|end| {
            let on_side = |&(q, _): &(usize, _)| v_parameters[q % mv] == end;
            one_point(points.iter().enumerate().filter(on_side), spread)
        });
        // Sides that meet share a corner of the grid, so all of them are one
        // point. One set of bits for it gives each corner of the net one value.
        match u[0].or(u[1]) {
            Some(point) if v != [None; 2] => Self {
                u: u.map(|side| side.map(|_| point)),
                v: v.map(|side| side.map(|_| point)),
            },
            _ => Self { u, v },
        }
    }
}

/// The first point, if there is one and no other is further from it than
/// `spread` in a coordinate.
fn one_point<'a, const K: usize>(
    points: impl Iterator<Item = (usize, &'a [f64; K])>,
    spread: f64,
) -> Option<[f64; K]> {
    let mut points = points.map(|(_, p)| p);
    let first = points.next()?;
    points
        .all(|p| p.iter().zip(first).all(|(x, y)| (x - y).abs() <= spread))
        .then_some(*first)
}

/// The net of [`least_squares_surface_control_points`], but with the control
/// points of the held sides given. The number of rows and that they are finite
/// is for the caller to check.
///
/// The held control points move to the right-hand side. What is left has the
/// Kronecker product of the two directions' free columns as its matrix, so two
/// passes still give the exact minimiser.
pub(crate) fn fit_net<const K: usize>(
    [u_knots, v_knots]: [&KnotVector; 2],
    [u_parameters, v_parameters]: [&[f64]; 2],
    rows: &[[f64; K]],
    held: &HeldSides<K>,
) -> Result<Vec<[f64; K]>, FitError> {
    let (mu, mv) = (u_parameters.len(), v_parameters.len());
    let (nu, nv) = (u_knots.control_point_count(), v_knots.control_point_count());
    // A held side has a line at the end of the domain, where only its own basis
    // function is non-zero. So all the functions pass if the free ones do.
    check_columns(u_knots, u_parameters, 0..nu).map_err(|e| in_grid(Direction::U, e))?;
    check_columns(v_knots, v_parameters, 0..nv).map_err(|e| in_grid(Direction::V, e))?;

    let [u_start, u_end] = held.u.map(end_condition);
    let [v_start, v_end] = held.v.map(end_condition);
    let mut across = vec![[0.0; K]; mu * nv];
    for (k, line) in rows.chunks(mv).enumerate() {
        let control = least_squares_control_points(v_knots, v_parameters, line, v_start, v_end)
            .map_err(|e| in_grid(Direction::V, e))?;
        across[k * nv..(k + 1) * nv].copy_from_slice(&control);
    }
    let mut net = vec![[0.0; K]; nu * nv];
    for j in 0..nv {
        let column: Vec<[f64; K]> = (0..mu).map(|k| across[k * nv + j]).collect();
        let control = least_squares_control_points(u_knots, u_parameters, &column, u_start, u_end)
            .map_err(|e| in_grid(Direction::U, e))?;
        for (i, c) in control.into_iter().enumerate() {
            net[i * nv + j] = c;
        }
    }
    Ok(net)
}

fn end_condition<const K: usize>(held: Option<[f64; K]>) -> EndCondition<'static, [f64; K]> {
    match held {
        None => EndCondition::Free,
        Some(position) => EndCondition::Fixed {
            position,
            derivatives: &[],
        },
    }
}

/// The surface on exactly `u_knots` and `v_knots`, with weights all 1, that is
/// nearest to a grid of points in the sense of
/// [`least_squares_surface_control_points`], but for a side of the grid that is
/// one point, such as a pole: the surface keeps it.
///
/// Every control point of such a side is that point, bit for bit, and the
/// others are the exact minimiser for it. A side is at one end of one
/// direction's domain. It is one point if every point on the lines whose
/// parameter is exactly that end differs from the first of them by at most
/// `16 * f64::EPSILON` times the largest absolute coordinate of the grid, in
/// each coordinate. A side with no line at the end of the domain is free, as is
/// every other boundary. Where sides that are held meet, all of them are the
/// first point of the one at the start of `u`, or else at its end.
///
/// Holding a side can make the largest distance to a point larger than that of
/// the free fit. It does not make the surface smooth there: the normal is
/// undefined on the side, and beside it changes along the side. At the tip of a
/// cone that is the shape's own change. At the pole of a sphere it is an error
/// of the fit. Knots in the direction that runs into the side can make that
/// error smaller, but where the points have noise they can make it larger.
///
/// A surface that misses the points is not an error, and is not reported. On few
/// knots, or with parameters that do not suit the data, the nearest one can be
/// far off. [`approximate_surface`](crate::approximate_surface) holds a tolerance
/// at every point, and says how large the largest miss is and where.
///
/// The errors are those of [`least_squares_surface_control_points`], in that
/// order, with [`FitError::Nurbs`] for any the surface itself refuses. The same
/// parameters pass its check for
/// [`SchoenbergWhitney`](ParameterFault::SchoenbergWhitney). The one for
/// [`RankDeficient`](ParameterFault::RankDeficient) looks at the free control
/// points alone, so parameters very near its limit can pass here and not there,
/// or the other way about.
pub fn least_squares_surface(
    u_knots: KnotVector,
    v_knots: KnotVector,
    u_parameters: &[f64],
    v_parameters: &[f64],
    points: &[Point3],
) -> Result<NurbsSurface, FitError> {
    let rows = point_rows(points);
    check_grid_count(u_parameters.len(), v_parameters.len(), rows.len())?;
    check_finite(&rows)?;
    let parameters = [u_parameters, v_parameters];
    let domains = [&u_knots, &v_knots].map(|k| [k.domain().start(), k.domain().end()]);
    let held = HeldSides::of_points(domains, parameters, &rows);
    let net = fit_net([&u_knots, &v_knots], parameters, &rows, &held)?;
    surface_from_rows(u_knots, v_knots, &net)
}

pub(crate) fn surface_from_rows(
    u_knots: KnotVector,
    v_knots: KnotVector,
    net: &[[f64; 3]],
) -> Result<NurbsSurface, FitError> {
    let weights = vec![1.0; net.len()];
    let points = net.iter().map(|c| Point3::new(c[0], c[1], c[2])).collect();
    Ok(NurbsSurface::new(u_knots, v_knots, points, weights)?)
}

/// Gives a parameter error of one direction its direction.
fn in_grid(direction: Direction, error: FitError) -> FitError {
    let fault = match error {
        FitError::ParameterOutOfDomain { index, parameter } => {
            ParameterFault::OutOfDomain { index, parameter }
        }
        FitError::ParametersNotSorted { index } => ParameterFault::NotSorted { index },
        FitError::SchoenbergWhitney { basis } => ParameterFault::SchoenbergWhitney { basis },
        FitError::RankDeficient { ratio, column } => {
            ParameterFault::RankDeficient { ratio, column }
        }
        other => return other,
    };
    FitError::GridParameters { direction, fault }
}
