use geometry::{Curve, Frame, GeometryError, Point3, Vector3};
use numeric::Tolerance;
use std::fmt;

/// Why a frame along a path could not be made.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum FrameError {
    /// A break of the path where the tangents of the two sides meet at
    /// `tol.angular()` or more. Nothing is smooth there for a frame to follow.
    Crease {
        /// The parameter of the break.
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

/// A second mirror no longer than this (`<=`) has no direction to rely on:
/// the chord is then all but square to the sum of the two tangents, and the
/// first reflection alone has nearly made the turn. An ordinary step has a
/// second mirror of length near 2.
const SHORT_MIRROR: f64 = 0.1;

/// The difference of the new tangent and the old one reflected in the plane
/// square to `chord`: what the second reflection of a step is made with.
fn second_mirror(before: Vector3, after: Vector3, chord: Vector3) -> Vector3 {
    after - reflect(before, chord, chord.dot(chord))
}

/// The direction of the sum of the unit tangents, or zero where they are
/// reversed within the angular tolerance and the sum is only rounding.
fn mean_tangent(before: Vector3, after: Vector3, tol: Tolerance) -> Vector3 {
    let sum = before + after;
    let length = sum.length();
    if length <= tol.angular() {
        Vector3::ZERO
    } else {
        sum * (1.0 / length)
    }
}

/// What the first reflection of a step takes for a `chord` within the linear
/// tolerance, between the unit tangents `before` and `after`. See
/// [`double_reflection`].
fn short_chord(chord: Vector3, before: Vector3, after: Vector3, tol: Tolerance) -> Vector3 {
    let mean = mean_tangent(before, after, tol);
    if chord.cross(mean).length() < chord.dot(mean) * (after - before).length() {
        chord
    } else {
        mean
    }
}

/// The two reflections of a step, the first in the plane square to `chord`, to
/// the unit `tangent` at `point`.
fn reflect_twice(
    from: &Frame,
    point: Point3,
    tangent: Vector3,
    chord: Vector3,
    tol: Tolerance,
) -> Result<Frame, FrameError> {
    let normal = reflect(from.x_axis(), chord, chord.dot(chord));
    let difference = second_mirror(from.z_axis(), tangent, chord);
    let normal = reflect(normal, difference, difference.dot(difference));
    Ok(Frame::new(point, tangent, normal, tol)?)
}

/// The unit tangent of a step to `point`, both checked.
fn checked(point: Point3, tangent: Vector3) -> Result<Vector3, FrameError> {
    let tangent = tangent.normalized()?;
    if !point.is_finite() {
        return Err(GeometryError::NonFinitePoint.into());
    }
    Ok(tangent)
}

/// [`double_reflection`] as a path's frames are carried: a step with no chord,
/// or with no second mirror, turns with the tangent too.
pub(crate) fn carry_along(
    from: &Frame,
    point: Point3,
    tangent: Vector3,
    tol: Tolerance,
) -> Result<Frame, FrameError> {
    let tangent = checked(point, tangent)?;
    let before = from.z_axis();
    let mut chord = point - from.origin();
    if chord.length() <= tol.linear() {
        chord = short_chord(chord, before, tangent, tol);
    }
    if second_mirror(before, tangent, chord).length() <= SHORT_MIRROR {
        chord = mean_tangent(before, tangent, tol);
    }
    reflect_twice(from, point, tangent, chord, tol)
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
/// Where the second mirror, that difference, is no longer than 0.1 (`<=`), the
/// chord is all but square to the sum of the two tangents, the difference has
/// no direction to rely on, and `x` takes the smallest rotation from the old
/// tangent to the new one. The one exception is a chord longer than
/// `tol.linear()` whose second mirror is exactly zero, as for a step square to
/// an unchanged tangent: the first reflection is then the whole step.
///
/// A chord of length at most `tol.linear()` (`<=`) may be only rounding, with
/// no direction to speak of. It is taken for rounding unless it points along
/// the sum of the two tangents, which a chord does in the limit: off it by an
/// angle whose tangent is below (`<`) the length of the difference of the two
/// unit tangents. In place of a chord that is rounding the step uses that sum,
/// so `x` takes the smallest rotation from the old tangent to the new one. Where
/// the length of the sum is at most `tol.angular()` (`<=`) the tangents are
/// reversed, the sum is only rounding, and the first reflection is left out, so
/// `x` stays. A chord of exactly zero from a right angle between the tangents on
/// is left out too: only the second reflection is made, which turns the part of
/// `x` in the plane of the tangents the other way round.
///
/// [`PathFrames`](crate::PathFrames) keeps neither exact answer, the zero chord
/// nor the zero second mirror: its steps take the smallest rotation there too.
/// Two ends cannot show a path that leaves and comes back between them, whose
/// short chord may pass the test by chance, so it also steps through a point in
/// between there.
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
    let unit = checked(point, tangent)?;
    let before = from.z_axis();
    let chord = point - from.origin();
    let exact = if chord == Vector3::ZERO {
        before.dot(unit) <= 0.0
    } else {
        chord.length() > tol.linear() && second_mirror(before, unit, chord) == Vector3::ZERO
    };
    if exact {
        reflect_twice(from, point, unit, chord, tol)
    } else {
        carry_along(from, point, tangent, tol)
    }
}
