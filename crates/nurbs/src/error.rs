use geometry::ParameterRange;
use std::fmt;

/// Error returned by fallible operations in the `nurbs` crate.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum NurbsError {
    /// The degree was 0 or above [`MAX_DEGREE`](crate::MAX_DEGREE).
    InvalidDegree { degree: usize },
    /// There were fewer than `2 * (degree + 1)` knots.
    TooFewKnots { degree: usize, len: usize },
    /// A knot was NaN or infinite.
    KnotNotFinite { index: usize, value: f64 },
    /// A knot was further from zero than [`MAX_KNOT`](crate::MAX_KNOT).
    KnotOutOfRange { index: usize, value: f64 },
    /// A knot was smaller than the one before it.
    KnotsDecreasing { index: usize },
    /// The knots are not clamped: each end must hold exactly `degree + 1`
    /// equal knots, and the two end values must differ. A
    /// [`KnotVector`](crate::KnotVector) is never converted, since that also
    /// changes the control points: use
    /// [`NurbsCurve::from_unclamped`](crate::NurbsCurve::from_unclamped) or
    /// [`NurbsCurve2::from_unclamped`](crate::NurbsCurve2::from_unclamped).
    NotClamped,
    /// The domain of an unclamped curve, from knot `degree` to the knot
    /// `degree` from the last, started and ended at the same knot.
    EmptyDomain { knot: f64 },
    /// An interior knot was repeated more than `degree` times.
    InteriorMultiplicityTooHigh {
        knot: f64,
        multiplicity: usize,
        max: usize,
    },
    /// A knot to insert or remove, or a parameter to split at, was at an end of
    /// the domain, outside it, or NaN. The ends of a clamped knot vector already
    /// hold all the knots they may.
    KnotNotInside { knot: f64, domain: ParameterRange },
    /// The number of control points did not match the knots.
    ControlPointCountMismatch { expected: usize, found: usize },
    /// The number of weights did not match the knots.
    WeightCountMismatch { expected: usize, found: usize },
    /// A control point had a NaN or infinite coordinate. In a surface's net,
    /// the index of control point `(i, j)` is `i * nv + j`.
    NonFinitePoint { index: usize },
    /// A weight was zero, negative, NaN or infinite. In a surface's net, the
    /// index of weight `(i, j)` is `i * nv + j`.
    InvalidWeight { index: usize, weight: f64 },
    /// A control point was not within the linear tolerance of the plane its
    /// p-curve was asked for on. `distance` is in millimetres and not negative.
    NotOnPlane { index: usize, distance: f64 },
    /// A new weight would be subnormal, which has too few digits to keep the
    /// shape, and the largest weight leaves no room to scale all of them up.
    /// The new weight can be one that a split, a restriction or a curve at a
    /// constant parameter would go on to drop. From knot insertion, a split or
    /// a restriction, it takes a subnormal weight on the same curve or surface
    /// as one above about `f64::MAX / 2^52`.
    ///
    /// From `join`, it means a weight of the second curve, scaled to meet the
    /// first, is above `f64::MAX`, or still subnormal after scaling every
    /// weight up by `2^52`. Ordinary weights far apart on the two curves are
    /// enough.
    WeightsTooFarApart,
    /// A parameter was outside its knot vector's domain, or NaN.
    ParameterOutOfDomain {
        parameter: f64,
        domain: ParameterRange,
    },
    /// A result was not finite although every input was: a point or derivative,
    /// or the rounding error of the terms it is summed from, is too large for
    /// an `f64`. Weights of any positive finite size work there. A bound on a
    /// derivative can be too large where the derivative is not, if the weights
    /// are far apart.
    Overflow,
    /// Two neighbouring knots of an input curve, `first` below `second`, are
    /// so close that rounding their new values loses their order. Merging
    /// them would change a knot's multiplicity. The ends of the domain count,
    /// and so does the start asked for when a closed curve's start moves.
    KnotsCollide { first: f64, second: f64 },
    /// The two curves to join have different degrees.
    DegreeMismatch { first: usize, second: usize },
    /// The end of the first curve and the start of the second are `distance`
    /// apart, which is not under the tolerance. Between p-curves any gap
    /// counts.
    JoinGap { distance: f64 },
    /// The curve's end is `distance` from its start, which is not under the
    /// tolerance. Between a p-curve's ends any gap counts.
    NotClosed { distance: f64 },
    /// The first derivative is zero at `parameter`, an end of the domain, so
    /// the curve has no tangent there to compare.
    UndefinedTangent { parameter: f64 },
    /// The tangents where the closed curve ends and starts differ by `angle`
    /// radians, which is not under the angular tolerance. Moving the start
    /// would put this crease inside the curve.
    Crease { angle: f64 },
    /// The largest change a knot removal may make was negative or NaN.
    InvalidTolerance { distance: f64 },
    /// A degree elevation could not take out again the copies of `knot` that
    /// its route puts in: only `removed` of the `needed` came out. Rounding
    /// can refuse a copy, which happens at a high degree with several knots
    /// and uneven weights.
    ElevationFailed {
        knot: f64,
        removed: usize,
        needed: usize,
    },
}

impl fmt::Display for NurbsError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidDegree { degree } => {
                write!(
                    f,
                    "degree {degree} is not between 1 and {}",
                    crate::MAX_DEGREE
                )
            }
            Self::TooFewKnots { degree, len } => write!(
                f,
                "{len} knots are too few for degree {degree}, which needs {}",
                2 * (degree + 1)
            ),
            Self::KnotNotFinite { index, value } => {
                write!(f, "knot {index} is {value}, which is not finite")
            }
            Self::KnotOutOfRange { index, value } => write!(
                f,
                "knot {index} is {value}, further from zero than {}",
                crate::MAX_KNOT
            ),
            Self::KnotsDecreasing { index } => {
                write!(f, "knot {index} is smaller than the knot before it")
            }
            Self::NotClamped => write!(
                f,
                "knots are not clamped: each end needs exactly degree + 1 equal knots"
            ),
            Self::EmptyDomain { knot } => {
                write!(f, "the domain is empty: it starts and ends at knot {knot}")
            }
            Self::InteriorMultiplicityTooHigh {
                knot,
                multiplicity,
                max,
            } => write!(
                f,
                "interior knot {knot} is repeated {multiplicity} times, more than the degree {max}"
            ),
            Self::ControlPointCountMismatch { expected, found } => {
                write!(f, "expected {expected} control points, found {found}")
            }
            Self::WeightCountMismatch { expected, found } => {
                write!(f, "expected {expected} weights, found {found}")
            }
            Self::NonFinitePoint { index } => {
                write!(
                    f,
                    "control point {index} has a coordinate that is not finite"
                )
            }
            Self::InvalidWeight { index, weight } => {
                write!(
                    f,
                    "weight {index} is {weight}, not a positive finite number"
                )
            }
            Self::NotOnPlane { index, distance } => write!(
                f,
                "control point {index} is {distance} mm from the plane, not within the linear tolerance"
            ),
            Self::KnotNotInside { knot, domain } => write!(
                f,
                "knot {knot} is not strictly inside the domain [{}, {}]",
                domain.start(),
                domain.end()
            ),
            Self::WeightsTooFarApart => {
                write!(f, "the weights are too far apart to store the result")
            }
            Self::ParameterOutOfDomain { parameter, domain } => write!(
                f,
                "parameter {parameter} is outside the domain [{}, {}]",
                domain.start(),
                domain.end()
            ),
            Self::Overflow => write!(f, "a result was not finite"),
            Self::KnotsCollide { first, second } => write!(
                f,
                "knots {first} and {second} are too close: their new values are not in increasing order"
            ),
            Self::DegreeMismatch { first, second } => write!(
                f,
                "the curves have degrees {first} and {second}, and joining needs them equal"
            ),
            Self::JoinGap { distance } => write!(
                f,
                "the first curve ends {distance} from where the second starts"
            ),
            Self::NotClosed { distance } => {
                write!(f, "the curve is not closed: its ends are {distance} apart")
            }
            Self::UndefinedTangent { parameter } => write!(
                f,
                "the curve has no tangent at {parameter}: its first derivative there is zero"
            ),
            Self::Crease { angle } => write!(
                f,
                "the curve has a crease of {angle} radians where its end meets its start"
            ),
            Self::InvalidTolerance { distance } => {
                write!(f, "tolerance {distance} is not a distance of zero or more")
            }
            Self::ElevationFailed {
                knot,
                removed,
                needed,
            } => write!(
                f,
                "degree elevation took only {removed} of {needed} copies of knot {knot} out again"
            ),
        }
    }
}

impl std::error::Error for NurbsError {}
