use crate::frames::{
    FrameError, angle_between_units, carry_along, fixed_direction_frame, frenet_frame,
};
use geometry::{Curve, Frame, GeometryError, Point3, Vector3};
use numeric::Tolerance;
use nurbs::break_angle;

/// How many equal steps each smooth piece of the path starts with, before the
/// error estimate halves any of them.
pub const INITIAL_STEPS_PER_PIECE: usize = 4;

/// The largest difference, in radians, that one step of the rotation-minimising
/// sampling may have from two half steps. A step with a larger one is halved.
pub const STEP_ERROR: f64 = 1e-12;

/// The most steps the rotation-minimising sampling takes over one path. Exactly
/// this many are allowed; one more is [`FrameError::TooManySteps`].
pub const MAX_STEPS: usize = 1 << 18;

/// The rule that gives the frame at each parameter of a path.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FrameRule {
    /// The frame turns as little as it can (Wang et al. 2008, by double
    /// reflection). Its `x` axis at the start of the path is `start` made
    /// square to the tangent there.
    RotationMinimising {
        /// The direction `x` starts near; not parallel to the start tangent.
        start: Vector3,
    },
    /// `x` is the given direction made square to the tangent, at every
    /// parameter. The direction must not lie along the tangent where a frame is
    /// asked for.
    FixedDirection(Vector3),
    /// `x` is the principal normal and `y` the binormal. There is no frame where
    /// the curvature vanishes.
    Frenet,
}

/// Frames along a smooth path, by one of the [`FrameRule`]s.
///
/// Every frame is a [`Frame`] whose origin is `path.evaluate(u)`, whose `z` is
/// the unit tangent of [`Curve::tangent`], whose `x` is the rule's normal and
/// whose `y` is `z` cross `x`. At a break of the path the tangent is the one
/// `Curve::tangent` gives, the `After` side, or `Before` at the end of the
/// domain; there is one frame per parameter.
///
/// # Rotation-minimising sampling
///
/// The frames of the rotation-minimising rule are carried from the start by
/// double-reflection steps between samples. A step is
/// [`double_reflection`](crate::double_reflection), except that a step with no
/// chord or no second mirror at all takes the smallest rotation too. The samples are fixed by the path
/// and the tolerance alone, never by the start direction, nor by which
/// parameters are asked for afterwards:
///
/// - The domain is cut at the path's breaks, and each piece starts as
///   [`INITIAL_STEPS_PER_PIECE`] equal steps in the parameter.
/// - For a step from `a` to `b`, one double-reflection step from `a` to `b`
///   is compared with two, from `a` to a probe `q` and from `q` to `b`, all
///   from a reference frame at `a` whose `x` hint is the coordinate axis along
///   which the tangent is smallest (the lowest index on a tie). The estimate is
///   the angle between the two `x` axes that result. In exact arithmetic it is
///   a turn about the tangent at `b` that does not depend on the reference `x`.
/// - There are two probes: the midpoint `m = 0.5 a + 0.5 b`, and
///   `a + (b - a) (3 - sqrt 5) / 2`. One probe alone reads no twist on a helix
///   step that holds a whole number of turns, and so does its half: the
///   tangents and chords at `a`, the probe and `b` then match. The second probe
///   is an irrational fraction of the step, so it cannot also land on a whole
///   turn. A probe that is not strictly between `a` and `b` is skipped.
/// - A step is accepted when `m` is not strictly between `a` and `b`. Else, when
///   the chord from `a` to `b` is at most `tol.linear()`, it is accepted if
///   every probe is within `tol.linear()` of the point at `a` too; a path that
///   leaves and comes back is not resolved by its ends. Else it is accepted when
///   the estimate of every probe is at most [`STEP_ERROR`]. A step that is not
///   accepted is halved at `m`, depth first, left first.
/// - There are at most [`MAX_STEPS`] steps.
///
/// The frame at a sample is one double-reflection step from the frame at the
/// sample before it. The frame at a parameter between two samples is one step
/// from the frame at the sample before it. Where its point is within
/// `tol.linear()` of that sample's but a probe between them is not, the path has
/// left and come back, and the frame takes two steps, through the probe that is
/// farthest away. So a frame, once given, is the same
/// for any other parameters asked, in any order, and for a second `PathFrames`
/// built the same way, bit for bit.
///
/// A loop smaller than `tol.linear()` is not seen as one: at the parameter
/// where such a path returns, the frame can be turned by radians.
///
/// # Other rules
///
/// Fixed direction and Frenet frames are pointwise: they are found, and
/// refused, only at the parameters asked.
pub struct PathFrames<'a> {
    path: &'a dyn Curve,
    rule: FrameRule,
    tol: Tolerance,
    /// The samples of the rotation-minimising rule and their frames, in
    /// ascending order. Empty for the other rules.
    frames: Vec<(f64, Frame)>,
    parameters: Vec<f64>,
}

impl<'a> PathFrames<'a> {
    /// Frames along `path` by `rule`.
    ///
    /// Fails, in this order, with:
    /// 1. [`GeometryError::InvalidDirection`] for a zero or non-finite `start`
    ///    or fixed direction;
    /// 2. [`FrameError::Crease`] for the lowest break at which the tangents of
    ///    the two sides meet at `tol.angular()` or more (a reversal is a
    ///    crease), for any rule; or [`FrameError::Geometry`] if the angle of a
    ///    break below any crease cannot be found;
    /// 3. [`FrameError::DirectionAlongTangent`] if `start` is parallel or
    ///    antiparallel to the tangent at the start of the path (rotation
    ///    minimising only);
    /// 4. [`FrameError::Geometry`] from the first evaluation of the sampling
    ///    that fails, and then [`FrameError::TooManySteps`] when it would need
    ///    more than [`MAX_STEPS`] steps (rotation minimising only).
    ///
    /// The fixed-direction and Frenet rules check nothing else here: a frame
    /// that has no direction or no curvature is refused by
    /// [`frame_at`](Self::frame_at).
    pub fn new(path: &'a dyn Curve, rule: FrameRule, tol: Tolerance) -> Result<Self, FrameError> {
        if let FrameRule::RotationMinimising { start: vector } | FrameRule::FixedDirection(vector) =
            rule
        {
            vector.normalized()?;
        }
        check_creases(path, tol)?;
        let mut frames = Vec::new();
        if let FrameRule::RotationMinimising { start } = rule {
            frames = carried_frames(path, start, tol)?;
        }
        let parameters = frames.iter().map(|&(u, _)| u).collect();
        Ok(Self {
            path,
            rule,
            tol,
            frames,
            parameters,
        })
    }

    /// The frame at `u`.
    ///
    /// Fails, in this order, with [`GeometryError::ParameterOutOfDomain`], then
    /// with the other failures of evaluating the path, then with the rule's own:
    /// [`FrameError::DirectionAlongTangent`] or [`FrameError::NoCurvature`].
    pub fn frame_at(&self, u: f64) -> Result<Frame, FrameError> {
        let domain = self.path.domain();
        domain.check(u)?;
        match self.rule {
            FrameRule::FixedDirection(direction) => {
                fixed_direction_frame(self.path, u, direction, self.tol)
            }
            FrameRule::Frenet => frenet_frame(self.path, u, self.tol),
            FrameRule::RotationMinimising { .. } => {
                let after = self.frames.partition_point(|&(s, _)| s < u);
                if let Some(&(s, frame)) = self.frames.get(after)
                    && s == u
                {
                    return Ok(frame);
                }
                let Some(&(s, before)) = after.checked_sub(1).and_then(|k| self.frames.get(k))
                else {
                    return Err(GeometryError::ParameterOutOfDomain {
                        parameter: u,
                        domain,
                    }
                    .into());
                };
                let point = self.path.evaluate(u)?;
                let tangent = self.path.tangent(u, self.tol)?;
                let from = if (point - before.origin()).length() <= self.tol.linear() {
                    through_excursion(self.path, &before, s, u, self.tol)?
                } else {
                    before
                };
                carry_along(&from, point, tangent, self.tol)
            }
        }
    }

    /// The parameters of the rotation-minimising samples, ascending, with the
    /// start and the end of the domain included. Empty for the other rules.
    pub fn samples(&self) -> &[f64] {
        &self.parameters
    }
}

/// Fails at the lowest break that is a crease or whose angle cannot be found,
/// with that crease or that error. Breaks above it are not looked at.
fn check_creases(path: &dyn Curve, tol: Tolerance) -> Result<(), FrameError> {
    for parameter in path.breaks() {
        let angle = break_angle(path, parameter, tol)?;
        if angle >= tol.angular() {
            return Err(FrameError::Crease { parameter, angle });
        }
    }
    Ok(())
}

/// The tangent's smallest coordinate axis, the lowest index on a tie.
fn smallest_axis(tangent: Vector3) -> Vector3 {
    let (x, y, z) = (tangent.x.abs(), tangent.y.abs(), tangent.z.abs());
    if x <= y && x <= z {
        Vector3::new(1.0, 0.0, 0.0)
    } else if y <= z {
        Vector3::new(0.0, 1.0, 0.0)
    } else {
        Vector3::new(0.0, 0.0, 1.0)
    }
}

/// Where in a step the second probe of the estimate sits, as a fraction of the
/// step: `(3 - sqrt 5) / 2`. It is irrational, so the probe and the midpoint
/// cannot both lie a whole number of periods of a periodic path from `a`.
const SECOND_PROBE: f64 = 0.381_966_011_250_105_1;

/// The parameters between `a` and `b` at which a step is looked into.
fn probes(a: f64, b: f64) -> [f64; 2] {
    [0.5 * a + 0.5 * b, a + (b - a) * SECOND_PROBE]
}

/// `from`, the frame at `a`, carried to the probe towards `b` that is farthest
/// from it, if any is farther than `tol.linear()`; else `from` itself.
fn through_excursion(
    path: &dyn Curve,
    from: &Frame,
    a: f64,
    b: f64,
    tol: Tolerance,
) -> Result<Frame, FrameError> {
    let mut farthest = None;
    let mut distance = tol.linear();
    for probe in probes(a, b) {
        let point = path.evaluate(probe)?;
        let away = (point - from.origin()).length();
        if away > distance {
            (farthest, distance) = (Some((probe, point)), away);
        }
    }
    match farthest {
        Some((probe, point)) => carry_along(from, point, path.tangent(probe, tol)?, tol),
        None => Ok(*from),
    }
}

/// Whether the step from `a` to `b` is accepted as one. See [`PathFrames`].
fn accept_step(path: &dyn Curve, a: f64, b: f64, tol: Tolerance) -> Result<bool, FrameError> {
    let middle = 0.5 * a + 0.5 * b;
    let tangent_a = path.tangent(a, tol)?;
    let point_a = path.evaluate(a)?;
    let point_b = path.evaluate(b)?;
    let tangent_b = path.tangent(b, tol)?;
    if !(a < middle && middle < b) {
        return Ok(true);
    }
    let probes = probes(a, b);
    // There and back again is no turn, so the estimate cannot judge a step whose
    // ends meet.
    if (point_b - point_a).length() <= tol.linear() {
        return stays_at(path, point_a, probes, tol);
    }
    let reference = Frame::new(point_a, tangent_a, smallest_axis(tangent_a), tol)?;
    let one = carry_along(&reference, point_b, tangent_b, tol)?;
    for probe in probes {
        if !(a < probe && probe < b) {
            continue;
        }
        let point = path.evaluate(probe)?;
        let tangent = path.tangent(probe, tol)?;
        let part = carry_along(&reference, point, tangent, tol)?;
        let two = carry_along(&part, point_b, tangent_b, tol)?;
        if angle_between_units(one.x_axis(), two.x_axis()) > STEP_ERROR {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the path at every one of `probes` is within `tol.linear()` of
/// `point`.
fn stays_at(
    path: &dyn Curve,
    point: Point3,
    probes: [f64; 2],
    tol: Tolerance,
) -> Result<bool, FrameError> {
    for probe in probes {
        if (path.evaluate(probe)? - point).length() > tol.linear() {
            return Ok(false);
        }
    }
    Ok(true)
}

/// The parameters of the samples: the domain start, then the end of each
/// accepted step in order.
fn sample_parameters(path: &dyn Curve, tol: Tolerance) -> Result<Vec<f64>, FrameError> {
    let domain = path.domain();
    let mut cuts = vec![domain.start()];
    cuts.extend(path.breaks());
    cuts.push(domain.end());
    let mut parameters = vec![domain.start()];
    // Steps still to decide, the next one on top.
    let mut pending = Vec::new();
    for piece in cuts.windows(2) {
        let (low, high) = (piece[0], piece[1]);
        let at = |k: usize| match k {
            0 => low,
            INITIAL_STEPS_PER_PIECE => high,
            _ => low + (high - low) * (k as f64 / INITIAL_STEPS_PER_PIECE as f64),
        };
        for k in (0..INITIAL_STEPS_PER_PIECE).rev() {
            pending.push((at(k), at(k + 1)));
        }
        while let Some((a, b)) = pending.pop() {
            if accept_step(path, a, b, tol)? {
                if parameters.len() > MAX_STEPS {
                    return Err(FrameError::TooManySteps { limit: MAX_STEPS });
                }
                parameters.push(b);
            } else {
                let middle = 0.5 * a + 0.5 * b;
                pending.push((middle, b));
                pending.push((a, middle));
            }
        }
    }
    Ok(parameters)
}

/// The frame at each sample, each one double-reflection step from the one
/// before.
fn carried_frames(
    path: &dyn Curve,
    start: Vector3,
    tol: Tolerance,
) -> Result<Vec<(f64, Frame)>, FrameError> {
    let first = path.domain().start();
    let tangent = path.tangent(first, tol)?;
    if tol.is_parallel(angle_between_units(tangent, start.normalized()?)) {
        return Err(FrameError::DirectionAlongTangent { parameter: first });
    }
    let parameters = sample_parameters(path, tol)?;
    let mut frame =
        Frame::new(path.evaluate(first)?, tangent, start, tol).map_err(|error| match error {
            GeometryError::ParallelAxes => FrameError::DirectionAlongTangent { parameter: first },
            other => other.into(),
        })?;
    let mut frames = Vec::with_capacity(parameters.len());
    frames.push((first, frame));
    for &u in parameters.iter().skip(1) {
        frame = carry_along(&frame, path.evaluate(u)?, path.tangent(u, tol)?, tol)?;
        frames.push((u, frame));
    }
    Ok(frames)
}
