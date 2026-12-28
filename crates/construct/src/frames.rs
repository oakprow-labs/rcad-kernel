use geometry::{Curve, Frame, GeometryError, Point3, Vector3};
use numeric::Tolerance;
use std::fmt;

/// Why a frame along a path could not be made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FrameError {
    /// A break of the path where the tangents of the two sides meet at
    /// `tol.angular()` or more. Nothing is smooth there for a frame to follow.
    /// A swept body reports a path that stops and turns back between its breaks
    /// the same way.
    Crease {
        /// The parameter of the break, or near which the path turns back.
        parameter: f64,
        /// The angle between the two one-sided tangents, in radians.
        angle: f64,
    },
    /// The Frenet frame was asked for where the curvature vanishes: at an
    /// inflection, or anywhere on a straight path.
    NoCurvature {
        /// The parameter that was asked.
        parameter: f64,
    },
    /// The fixed direction, or the rotation-minimising start direction, is
    /// parallel or antiparallel to the tangent within `tol.angular()`.
    DirectionAlongTangent {
        /// The parameter at which the tangent was found.
        parameter: f64,
    },
    /// The rotation-minimising sampling needs more steps than the limit.
    TooManySteps {
        /// The limit that was exceeded.
        limit: usize,
    },
    /// A point, direction or parameter was refused, or the path could not be
    /// evaluated.
    Geometry(GeometryError),
}

impl From<GeometryError> for FrameError {
    fn from(error: GeometryError) -> Self {
        Self::Geometry(error)
    }
}

impl fmt::Display for FrameError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Crease { parameter, angle } => write!(
                f,
                "the path has a crease of {angle} rad at parameter {parameter}"
            ),
            Self::NoCurvature { parameter } => {
                write!(f, "the path has no curvature at parameter {parameter}")
            }
            Self::DirectionAlongTangent { parameter } => write!(
                f,
                "the direction lies along the tangent at parameter {parameter}"
            ),
            Self::TooManySteps { limit } => {
                write!(f, "the frames need more than {limit} steps")
            }
            Self::Geometry(error) => error.fmt(f),
        }
    }
}

impl std::error::Error for FrameError {}

/// The angle in `[0, pi]` between two unit vectors.
pub(crate) fn angle_between_units(a: Vector3, b: Vector3) -> f64 {
    a.cross(b).length().atan2(a.dot(b))
}

/// The Frenet frame of `path` at `u`: the origin is the point, `z` the unit
/// tangent, `x` the principal normal (the direction of the part of the second
/// derivative square to the tangent) and `y` the binormal.
///
/// The curvature vanishes, and the frame is refused, when the size of that
/// part, times the domain's length squared over two, is at most
/// `tol.linear()`. This is the same form and the same side as the rule by which
/// [`Curve::tangent`] decides that a derivative vanishes. A straight path has
/// no frame at any parameter. Where the first derivative vanishes and the
/// tangent comes from the second, there is no part square to the tangent, so
/// the frame is refused too.
///
/// Fails, in this order, with [`FrameError::Geometry`] for a parameter outside
/// the domain, an undefined tangent or a derivative that cannot be found, and
/// then with [`FrameError::NoCurvature`].
pub fn frenet_frame(path: &dyn Curve, u: f64, tol: Tolerance) -> Result<Frame, FrameError> {
    let tangent = path.tangent(u, tol)?;
    let derivatives = path.derivatives(u, 2)?;
    let second = derivatives
        .get(2)
        .ok_or(GeometryError::UnsupportedDerivativeOrder {
            requested: 2,
            max: 1,
        })?;
    let normal = second - tangent * second.dot(tangent);
    let length = path.domain().length();
    if normal.length() * length * length / 2.0 <= tol.linear() {
        return Err(FrameError::NoCurvature { parameter: u });
    }
    Frame::new(derivatives.point(), tangent, normal, tol).map_err(|error| match error {
        GeometryError::ParallelAxes => FrameError::NoCurvature { parameter: u },
        other => other.into(),
    })
}

/// The frame of `path` at `u` whose `x` axis is `direction` made square to the
/// tangent: the origin is the point, `z` the unit tangent and `y` is `z` cross
/// `x`.
///
/// The direction is refused when its angle to the tangent is within
/// `tol.angular()` of 0 or of pi. Exactly at the tolerance it is accepted, as
/// [`Frame::new`] does.
///
/// Fails, in this order, with [`GeometryError::InvalidDirection`] for a zero or
/// non-finite direction, with the other [`FrameError::Geometry`] errors of the
/// path (the parameter first), and then with
/// [`FrameError::DirectionAlongTangent`].
pub fn fixed_direction_frame(
    path: &dyn Curve,
    u: f64,
    direction: Vector3,
    tol: Tolerance,
) -> Result<Frame, FrameError> {
    let direction = direction.normalized()?;
    let tangent = path.tangent(u, tol)?;
    let origin = path.evaluate(u)?;
    if tol.is_parallel(angle_between_units(tangent, direction)) {
        return Err(FrameError::DirectionAlongTangent { parameter: u });
    }
    Frame::new(origin, tangent, direction, tol).map_err(|error| match error {
        GeometryError::ParallelAxes => FrameError::DirectionAlongTangent { parameter: u },
        other => other.into(),
    })
}

/// Reflects `vector` in the plane square to `mirror`, whose dot product with
/// itself is `mirror_squared`. A zero mirror leaves it as it was.
fn reflect(vector: Vector3, mirror: Vector3, mirror_squared: f64) -> Vector3 {
    if mirror_squared == 0.0 {
        vector
    } else {
        vector - mirror * (2.0 / mirror_squared * mirror.dot(vector))
    }
}

/// The difference of the new tangent and the old one reflected in the plane
/// square to `chord`: what the second reflection of a step is made with.
fn second_mirror(before: Vector3, after: Vector3, chord: Vector3) -> Vector3 {
    after - reflect(before, chord, chord.dot(chord))
}

/// The two reflections of a step to the unit `tangent` at `point`, the first in
/// the plane square to `chord`.
fn reflect_twice(
    from: &Frame,
    point: Point3,
    tangent: Vector3,
    chord: Vector3,
    tol: Tolerance,
) -> Result<Frame, FrameError> {
    let normal = reflect(from.x_axis(), chord, chord.dot(chord));
    let mirror = second_mirror(from.z_axis(), tangent, chord);
    let normal = reflect(normal, mirror, mirror.dot(mirror));
    Ok(Frame::new(point, tangent, normal, tol)?)
}

/// The length of the second mirror of the step from `from` to the unit `tangent`
/// at `point`, at most 2; or 0 where the two ends give the step no direction,
/// because the chord, or the chord times that length, is at most (`<=`) the
/// linear tolerance. An end that is off by some distance turns the frame by up to
/// four times that distance over this product.
pub(crate) fn mirror_length(from: &Frame, point: Point3, tangent: Vector3, tol: Tolerance) -> f64 {
    let chord = point - from.origin();
    let mirror = second_mirror(from.z_axis(), tangent, chord).length();
    if chord.length().min(chord.length() * mirror) <= tol.linear() {
        0.0
    } else {
        mirror
    }
}

/// The farthest apart (`<=`) that two tangents may be for a chord along their sum
/// to be used although it may be only rounding.
const CLOSE_TANGENTS: f64 = 0.1;

/// How many roundings of the largest coordinate a chord between tangents farther
/// apart must be longer than (`>`) to show the way round a bend.
const CHORD_ROUNDINGS: f64 = 1e3;

/// Whether a chord to `point` between the unit tangents `before` and `after` is
/// used although the step has no direction (see [`mirror_length`]). It must point
/// along the sum of the tangents, as that of a short arc does: off it by an angle
/// whose tangent is below (`<`) the length of their difference. The farther apart
/// the tangents are, the more a chord that is only rounding passes that by chance
/// and the more it twists the frame, so past [`CLOSE_TANGENTS`] it must be longer
/// than its rounding too.
fn is_along(before: Vector3, after: Vector3, chord: Vector3, point: Point3) -> bool {
    let sum = before + after;
    let apart = (after - before).length();
    let largest = point.x.abs().max(point.y.abs()).max(point.z.abs());
    chord.cross(sum).length() < chord.dot(sum) * apart
        && (apart <= CLOSE_TANGENTS || chord.length() > CHORD_ROUNDINGS * f64::EPSILON * largest)
}

/// [`double_reflection`] to the unit `tangent` at `point`, except where the step
/// has no direction (see [`mirror_length`]) and its chord is not along the
/// tangents (see [`is_along`]). There the sum of the two tangents takes the
/// chord's place, which gives the smallest rotation between them. Where these are
/// reversed the sum is only rounding too, and `x` stays.
pub(crate) fn carry(
    from: &Frame,
    point: Point3,
    tangent: Vector3,
    tol: Tolerance,
) -> Result<Frame, FrameError> {
    let before = from.z_axis();
    let chord = point - from.origin();
    let sum = before + tangent;
    if is_along(before, tangent, chord, point) || mirror_length(from, point, tangent, tol) > 0.0 {
        return double_reflection(from, point, tangent, tol);
    }
    let mean = if sum.length() <= tol.angular() {
        Vector3::ZERO
    } else {
        sum
    };
    reflect_twice(from, point, tangent, mean, tol)
}

/// One step of the double-reflection method (Wang, Juttler, Zheng and Liu,
/// 2008) from `from` to the point and tangent of the next sample.
///
/// The result has `point` as its origin, the unit `tangent` as `z`, and as `x`
/// the previous `x` carried over by two reflections: the first in the plane
/// square to the chord, the second in the plane square to the difference of the
/// new tangent and the reflected old one. On a plane path the frame so turns
/// with the tangent only, and the step is exact.
///
/// The step is as good as the directions of its two mirrors, the chord and that
/// difference. Where either is only rounding the step can turn `x` by any
/// angle: to a point at almost the same place, or along a chord square to the
/// sum of the two tangents. [`PathFrames`](crate::PathFrames) goes round such
/// steps.
///
/// The result is a pure function of its arguments, bit for bit.
///
/// Fails with [`GeometryError::InvalidDirection`] for a zero or non-finite
/// tangent, then with [`GeometryError::NonFinitePoint`]. In exact arithmetic the
/// new `x` is square to the tangent; if rounding ever left them parallel
/// the error is [`GeometryError::ParallelAxes`].
pub fn double_reflection(
    from: &Frame,
    point: Point3,
    tangent: Vector3,
    tol: Tolerance,
) -> Result<Frame, FrameError> {
    let tangent = tangent.normalized()?;
    if !point.is_finite() {
        return Err(GeometryError::NonFinitePoint.into());
    }
    reflect_twice(from, point, tangent, point - from.origin(), tol)
}
