use crate::frames::{
    FrameError, angle_between_units, carry, double_reflection, fixed_direction_frame, frenet_frame,
    mirror_length,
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
/// double-reflection steps between samples. The samples are fixed by the path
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
/// - A step has a direction when its chord, and its chord times the length of its
///   second mirror (see [`double_reflection`](crate::double_reflection)), are
///   longer than `tol.linear()`. The ends of any other step do not fix the turn
///   between them: the chord may be only rounding, or it is all but square to the
///   sum of the two tangents. A step is firm when it has a direction and its
///   second mirror is longer than 0.1, of at most 2.
/// - A step is accepted when `m` is not strictly between `a` and `b`, or when it
///   is firm and the estimate of every probe is at most [`STEP_ERROR`]. A step
///   that is not firm is accepted only when the points at `b` and at both probes
///   are within `tol.linear()` of the point at `a`. Otherwise the step is halved
///   at `m`, depth first, left first.
/// - There are at most [`MAX_STEPS`] steps.
///
/// The frame at a sample is one step from the frame at the sample before it. So
/// is the frame at a parameter between two samples, if that step is firm. If it
/// is not, the frame comes by one of four ways: that step all the same, one step
/// from the sample after it, or two from the sample before through one of the two
/// probes between that sample and the parameter. Of those whose steps have a
/// direction it is the one with the longest second mirror, the shorter of a
/// probe's two counting, and the first on a tie.
/// So a frame, once given, is the same for any other parameters asked, in any
/// order, and for a second `PathFrames` built the same way, bit for bit.
///
/// Where no way has a direction, as where the path stays within the tolerance,
/// `x` takes the smallest rotation from the tangent of the sample before to the
/// new one, or stays where the tangent is reversed: where the sum of the two is at
/// most `tol.angular()` long. A chord is still used there only if it points along
/// that sum, as that of a short arc does, and the tangents are at most 0.1 apart
/// or it is longer than 1000 times the rounding of the largest coordinate.
///
/// # What is not followed
///
/// The smallest rotation is right on a plane path, so the frames of one are right
/// after a cusp, or a bend tighter than the tolerance, too. That is up to
/// rounding, which after such a bend was up to 5e-4 rad 10 m from the origin and
/// 1.2e-3 rad at 1 km, with these exceptions:
///
/// - Where the tangent is reversed from one sample to the next within the
///   tolerance, `x` stays and does not turn half round in the plane. Where it is
///   reversed but for rounding, `x` can end on either side.
/// - Where a spline goes round a corner between knots a few ulps apart, the chords
///   are only rounding. Each step there between tangents at most 0.1 apart can
///   turn `x` by up to 0.01 rad, and every later frame with it.
///
/// On any other path, what it does within the tolerance is not followed. After a
/// cusp, or a bend tighter than the tolerance, every later frame is off: by some
/// 1e-5 rad for a radius of half the tolerance, and by any angle for a bend that is
/// all but a cusp. Where a loop smaller than the tolerance returns, the frame can
/// be off by any angle too.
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
                let (Some(before), Some(after)) = (
                    after.checked_sub(1).and_then(|k| self.frames.get(k)),
                    self.frames.get(after),
                ) else {
                    return Err(GeometryError::ParameterOutOfDomain {
                        parameter: u,
                        domain,
                    }
                    .into());
                };
                let point = self.path.evaluate(u)?;
                let tangent = self.path.tangent(u, self.tol)?;
                let from = self.carried_from(before, after, u, point, tangent)?;
                carry(&from, point, tangent, self.tol)
            }
        }
    }

    /// The frame that the one at `u`, between the samples `before` and `after`,
    /// is one step from. See [`PathFrames`].
    fn carried_from(
        &self,
        &(a, before): &(f64, Frame),
        &(_, after): &(f64, Frame),
        u: f64,
        point: Point3,
        tangent: Vector3,
    ) -> Result<Frame, FrameError> {
        let mirror_from = |from: &Frame| mirror_length(from, point, tangent, self.tol);
        let (mut best, mut longest) = (before, mirror_from(&before));
        if longest > SHORT_MIRROR {
            return Ok(best);
        }
        let back = mirror_from(&after);
        if back > longest {
            (best, longest) = (after, back);
        }
        for probe in probes(a, u) {
            let through = self.path.evaluate(probe)?;
            let along = self.path.tangent(probe, self.tol)?;
            let frame = double_reflection(&before, through, along, self.tol)?;
            let shorter = mirror_length(&before, through, along, self.tol).min(mirror_from(&frame));
            if shorter > longest {
                (best, longest) = (frame, shorter);
            }
        }
        Ok(best)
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

/// The longest second mirror (`<=`) of a step that is not firm. That of an
/// ordinary step has a length near 2, so rounding turns the frame of a firm step
/// at most twenty times as far as that of an ordinary one.
const SHORT_MIRROR: f64 = 0.1;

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
    let reference = Frame::new(point_a, tangent_a, smallest_axis(tangent_a), tol)?;
    if mirror_length(&reference, point_b, tangent_b, tol) <= SHORT_MIRROR {
        let parameters = probes(a, b).into_iter().chain([b]);
        return stays_at(path, point_a, parameters, tol);
    }
    let one = double_reflection(&reference, point_b, tangent_b, tol)?;
    for probe in probes(a, b) {
        if !(a < probe && probe < b) {
            continue;
        }
        let point = path.evaluate(probe)?;
        let tangent = path.tangent(probe, tol)?;
        let part = double_reflection(&reference, point, tangent, tol)?;
        let two = double_reflection(&part, point_b, tangent_b, tol)?;
        if angle_between_units(one.x_axis(), two.x_axis()) > STEP_ERROR {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether the path at every one of `parameters` is within `tol.linear()` of
/// `point`.
fn stays_at(
    path: &dyn Curve,
    point: Point3,
    parameters: impl Iterator<Item = f64>,
    tol: Tolerance,
) -> Result<bool, FrameError> {
    for u in parameters {
        if (path.evaluate(u)? - point).length() > tol.linear() {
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

/// The frame at each sample, each one step from the one before.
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
        frame = carry(&frame, path.evaluate(u)?, path.tangent(u, tol)?, tol)?;
        frames.push((u, frame));
    }
    Ok(frames)
}
