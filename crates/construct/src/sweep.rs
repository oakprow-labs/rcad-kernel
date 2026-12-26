//! Swept surfaces: a profile carried along a path, to a tolerance.
//!
//! The profile is placed by the path's frames at some parameters, a loft is
//! fitted through the placed sections, and sections are added where the loft
//! strays furthest from the exact placement.
use crate::loft::loft_at;
use crate::{ConstructError, FrameRule, INITIAL_STEPS_PER_PIECE, Loft, PathFrames};
use fit::FitTolerance;
use geometry::{Curve, Frame, Point3, Side};
use numeric::Tolerance;
use nurbs::NurbsCurve;
use std::fmt;

/// The fractions of a span at which the error of a sweep is measured.
const SAMPLE_FRACTIONS: [f64; 3] = [0.25, 0.5, 0.75];

/// One more fraction, `(3 - sqrt 5) / 2`, looked at before a sweep is accepted.
/// It is irrational, so a path that comes back to the same place a whole number
/// of times between the samples cannot also do so up to here.
const CHECK_FRACTION: f64 = 0.381_966_011_250_105_1;

/// How many times the tolerance the loft may be off at [`CHECK_FRACTION`]
/// (`>` is refused). A loft that follows the path is no worse there than at the
/// samples, so this only finds one that missed it.
const CHECK_MARGIN: f64 = 2.0;

/// When a sweep is good enough, and how many sections it may add to get there.
///
/// There is no `Default`: the tolerance has none (PR #87), and a made-up one
/// would be a silent promise. Build one with [`new`](Self::new) and grow it with
/// the `with_` setters.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub struct SweepLimits {
    /// The largest sampled error accepted. An error equal to it is accepted.
    pub tolerance: FitTolerance,
    /// The most sections that may be added to the initial layout. 0 allows the
    /// layout alone. [`new`](Self::new) sets no limit, so only a stall stops the
    /// loop.
    pub max_added_sections: usize,
}

impl SweepLimits {
    /// Limits that accept a sampled error of at most `tolerance`, with no limit
    /// on the sections added.
    pub fn new(tolerance: FitTolerance) -> Self {
        Self {
            tolerance,
            max_added_sections: usize::MAX,
        }
    }

    /// Sets the most sections that may be added to the initial layout.
    #[must_use]
    pub fn with_max_added_sections(mut self, count: usize) -> Self {
        self.max_added_sections = count;
        self
    }
}

/// Why a sweep stopped short of its tolerance.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum SweepStop {
    /// [`SweepLimits::max_added_sections`] sections were added and the error was
    /// still above the tolerance.
    Budget,
    /// More sections would not help: the error stopped halving as sections were
    /// added, or the next section would be closer than the linear tolerance to
    /// its neighbour, or the parameter between two sections is not a number
    /// between them.
    Stalled,
}

impl fmt::Display for SweepStop {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Budget => write!(f, "the budget of added sections was used"),
            Self::Stalled => write!(f, "more sections would not reduce the error"),
        }
    }
}

/// A swept surface: a loft through the profile placed at a row of parameters of
/// the path, and the error it was measured to have.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub struct Sweep {
    /// The loft through the placed sections. It has one piece. Its `v` of
    /// section `k` is `(t_k - t_0) / (t_last - t_0)`, `t` being
    /// [`section_parameters`](Self::section_parameters).
    pub loft: Loft,
    /// The path parameter of each section, ascending. The first and last are the
    /// ends of the path's domain, exactly.
    pub section_parameters: Vec<f64>,
    /// The largest error found at the sampled parameters, at most the
    /// tolerance. Between the samples it is not proved.
    pub max_sampled_error: f64,
    /// The path parameter of the sample that has `max_sampled_error`; the lowest
    /// one on a tie.
    pub worst_parameter: f64,
}

/// The surface swept by `profile` along `path`, to `limits.tolerance`.
///
/// `profile` is the segments of one section, end to start, given in place at the
/// start of the path: a point of it has the coordinates it has in the frame the
/// rule gives at the start, and keeps them in the frame at any other parameter.
/// Its knots and weights are unchanged by the placement.
///
/// # Method
///
/// The domain of the path is cut at its breaks, and each piece starts as
/// [`INITIAL_STEPS_PER_PIECE`] equal steps, so the first layout has one section
/// at each end of a step. The first section is `profile` bit for bit and the
/// last is its placement at the end of the path. A [`loft`](crate::loft) through
/// them is fitted with the sections' `v` given by their path parameters, so the
/// loft's `v` at any path parameter is known exactly.
///
/// The error is measured at three parameters in every span between sections, at
/// the fractions 0.25, 0.5 and 0.75 of it. At a sample `t`, the error is the
/// largest distance, over every control point of the first section, between the
/// point of the loft's column at that `v` and the control point placed by the
/// frame at `t`. Every point of the placed profile, at any `u`, is within that
/// distance of the surface point at the same `(u, v)`: both are the same convex
/// combination of the control points' columns, because a rigid placement keeps
/// the weights and knots. **The error is measured at those samples, against the
/// placement by [`PathFrames`], and is not proved between them.** The frames'
/// own error is not part of it.
///
/// Three samples can all miss a path that repeats itself between them, such as a
/// helix of many turns. So before a sweep is accepted, the loft is also looked at
/// once in every span at the fraction `(3 - sqrt 5) / 2`. Where it is more than
/// twice the tolerance off there, that error counts and the span is split.
///
/// The span holding the worst sample is split at its midpoint, the loft is
/// fitted again and the error is measured again, one section at a time, until
/// the sampled error is at most the tolerance (`<=`: equal passes), the budget is
/// spent, or the sweep stalls. Only the first is a success: the others are
/// [`ConstructError::SweepToleranceNotMet`]. A section already placed is never
/// moved, since the frames are fixed by the path alone.
///
/// A sweep stalls when:
/// - the error has not halved within as many additions as there were sections
///   when it last halved (the first fit counts as that), or
/// - the midpoint of the worst span is not strictly between its ends, or
/// - a section there would be closer than the linear tolerance (`<`; the largest
///   distance between corresponding control points) to a neighbour.
///
/// # Errors
///
/// Fails, in this order, with: no segments (`NoSegments`); the frames of the path
/// (`Frame`, in `PathFrames::new`'s order, then the frame at each section in
/// ascending order); the loft's own errors, such as `SectionNotJoined` or
/// `SectionsTooClose`; the frame at a sample, in ascending order (a Frenet
/// frame at an inflection or a fixed direction along the tangent between two
/// sections is found here); once the samples meet the tolerance, the frame at
/// each check in ascending order; then the stops above
/// (`SweepToleranceNotMet`). A loft or frame error after a section is added is
/// returned as it is.
pub fn sweep(
    profile: &[NurbsCurve],
    path: &dyn Curve,
    rule: FrameRule,
    limits: SweepLimits,
    tolerance: Tolerance,
) -> Result<Sweep, ConstructError> {
    if profile.is_empty() {
        return Err(ConstructError::NoSegments);
    }
    let frames = PathFrames::new(path, rule, tolerance)?;
    let domain = path.domain();
    let start = frames.frame_at(domain.start())?;
    let folds = FoldCheck::new(path, profile, &start)?;

    let mut layout = Layout {
        parameters: initial_parameters(path),
        curves: Vec::new(),
        frames: Vec::new(),
        samples: Vec::new(),
    };
    for (k, &t) in layout.parameters.iter().enumerate() {
        let frame = frames.frame_at(t)?;
        folds.check(t, &frame)?;
        layout.curves.push(if k == 0 {
            profile.to_vec()
        } else {
            place(profile, &start, &frame)?
        });
        layout.frames.push(frame);
    }
    layout.samples = vec![None; layout.parameters.len() - 1];

    let goal = limits.tolerance.distance();
    let initial = layout.parameters.len();
    let mut added = 0;
    let mut reference = f64::INFINITY;
    let mut since = 0;
    let mut sections_at_reset = initial;
    loop {
        let loft = loft_at(&layout.curves, &layout.v(), tolerance)?;
        let measured = layout.measure(&loft, &frames, &start, &folds, goal)?;
        let sections = layout.parameters.len();
        if added == 0 {
            reference = measured.error;
        } else if measured.error <= reference / 2.0 {
            reference = measured.error;
            since = 0;
            sections_at_reset = sections;
        } else {
            since += 1;
        }
        if measured.error <= goal {
            return Ok(Sweep {
                loft,
                section_parameters: layout.parameters,
                max_sampled_error: measured.error,
                worst_parameter: measured.parameter,
            });
        }
        let not_met = |reason| ConstructError::SweepToleranceNotMet {
            reason,
            achieved: measured.error,
            tolerance: goal,
            sections,
        };
        if added == limits.max_added_sections {
            return Err(not_met(SweepStop::Budget));
        }
        if since >= sections_at_reset {
            return Err(not_met(SweepStop::Stalled));
        }
        let (a, b) = (
            layout.parameters[measured.span],
            layout.parameters[measured.span + 1],
        );
        let middle = a + (b - a) * 0.5;
        if !(a < middle && middle < b) {
            return Err(not_met(SweepStop::Stalled));
        }
        let frame = frames.frame_at(middle)?;
        folds.check(middle, &frame)?;
        let curves = place(profile, &start, &frame)?;
        let nearest = distance(&curves, &layout.curves[measured.span])
            .min(distance(&curves, &layout.curves[measured.span + 1]));
        if nearest < tolerance.linear() {
            return Err(not_met(SweepStop::Stalled));
        }
        layout.insert(measured.span + 1, middle, curves, frame);
        added += 1;
    }
}

/// The number of points per knot span at which the profile's reach is sampled
/// before the best of them is refined.
const REACH_SAMPLES: usize = 32;

/// The refinement steps of the golden section that follows the sampling.
const REACH_REFINEMENTS: usize = 60;

/// The test for a fold of the swept surface.
///
/// The derivative of the surface along the path is `|C'| (1 - d . K) T` plus
/// parts square to `T`, `d` being the offset of a profile point from the path
/// and `K` the path's curvature vector. It vanishes where `d . K = 1`, so the
/// surface folds where the profile reaches that far toward the centre of
/// curvature. The profile is held in the start frame's coordinates, which every
/// placement keeps.
struct FoldCheck<'a> {
    path: &'a dyn Curve,
    breaks: Vec<f64>,
    /// The profile's segments in the start frame's coordinates.
    local: Vec<NurbsCurve>,
}

impl<'a> FoldCheck<'a> {
    fn new(
        path: &'a dyn Curve,
        profile: &[NurbsCurve],
        start: &Frame,
    ) -> Result<Self, ConstructError> {
        let local = profile
            .iter()
            .map(|curve| {
                let points = curve
                    .control_points()
                    .iter()
                    .map(|&p| {
                        let c = to_local(start, p);
                        Point3::new(c[0], c[1], c[2])
                    })
                    .collect();
                NurbsCurve::new(curve.knots().clone(), points, curve.weights().to_vec())
            })
            .collect::<Result<_, _>>()?;
        Ok(Self {
            path,
            breaks: path.breaks(),
            local,
        })
    }

    /// Fails with `SweepFolds` if the profile placed by `frame` at `t` reaches
    /// the radius of curvature (`>= 1`). At a break of the path the larger of
    /// the two one-sided curvatures counts.
    fn check(&self, t: f64, frame: &Frame) -> Result<(), ConstructError> {
        let sides: &[Option<Side>] = if self.breaks.contains(&t) {
            &[Some(Side::Before), Some(Side::After)]
        } else {
            &[None]
        };
        for &side in sides {
            let derivatives = match side {
                Some(side) => self.path.derivatives_from(t, 2, side)?,
                None => self.path.derivatives(t, 2)?,
            };
            let (Some(d1), Some(d2)) = (derivatives.get(1), derivatives.get(2)) else {
                continue;
            };
            let speed_squared = d1.dot(d1);
            if speed_squared == 0.0 {
                continue;
            }
            let curvature = d1.cross(d2).cross(d1) * (1.0 / (speed_squared * speed_squared));
            let toward = [
                frame.x_axis().dot(curvature),
                frame.y_axis().dot(curvature),
                frame.z_axis().dot(curvature),
            ];
            let mut ratio = f64::NEG_INFINITY;
            for curve in &self.local {
                ratio = ratio.max(reach(curve, toward)?);
            }
            if ratio >= 1.0 {
                return Err(ConstructError::SweepFolds {
                    parameter: t,
                    extent_ratio: ratio,
                });
            }
        }
        Ok(())
    }
}

/// The largest value of `p . toward` over the points `p` of `curve`: sampled in
/// every knot span, the best samples refined by a golden section.
fn reach(curve: &NurbsCurve, toward: [f64; 3]) -> Result<f64, ConstructError> {
    let value = |u: f64| -> Result<f64, ConstructError> {
        let p = curve.point_at(u)?;
        Ok(p.x * toward[0] + p.y * toward[1] + p.z * toward[2])
    };
    let domain = curve.domain();
    let mut cuts = vec![domain.start()];
    cuts.extend(
        curve
            .knots()
            .as_slice()
            .iter()
            .copied()
            .filter(|&k| domain.start() < k && k < domain.end()),
    );
    cuts.push(domain.end());
    cuts.dedup();
    let mut best = f64::NEG_INFINITY;
    for span in cuts.windows(2) {
        let (a, b) = (span[0], span[1]);
        let at = |i: usize| match i {
            0 => a,
            REACH_SAMPLES => b,
            _ => a + (b - a) * (i as f64 / REACH_SAMPLES as f64),
        };
        let mut values = Vec::with_capacity(REACH_SAMPLES + 1);
        for i in 0..=REACH_SAMPLES {
            values.push(value(at(i))?);
        }
        for (i, &v) in values.iter().enumerate() {
            best = best.max(v);
            let rises = i == 0 || values[i - 1] <= v;
            let falls = i == REACH_SAMPLES || values[i + 1] <= v;
            if i == 0 || i == REACH_SAMPLES || !(rises && falls) {
                continue;
            }
            let (mut low, mut high) = (at(i - 1), at(i + 1));
            let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
            for _ in 0..REACH_REFINEMENTS {
                let x1 = high - ratio * (high - low);
                let x2 = low + ratio * (high - low);
                if value(x1)? < value(x2)? {
                    low = x1;
                } else {
                    high = x2;
                }
            }
            best = best.max(value(0.5 * (low + high))?);
        }
    }
    Ok(best)
}

/// The sections placed so far, and the frames at them and at their spans'
/// samples.
struct Layout {
    parameters: Vec<f64>,
    /// `[section][segment]`.
    curves: Vec<Vec<NurbsCurve>>,
    frames: Vec<Frame>,
    /// The frames at the samples of each span, found once the loft is made.
    samples: Vec<Option<[Frame; 3]>>,
}

/// The worst sample of a layout.
struct Measured {
    error: f64,
    parameter: f64,
    span: usize,
}

impl Layout {
    /// The `v` of each section: first exactly 0, last exactly 1.
    fn v(&self) -> Vec<f64> {
        let first = self.parameters[0];
        let last = self.parameters[self.parameters.len() - 1];
        self.parameters
            .iter()
            .map(|&t| (t - first) / (last - first))
            .collect()
    }

    fn insert(&mut self, at: usize, t: f64, curves: Vec<NurbsCurve>, frame: Frame) {
        self.parameters.insert(at, t);
        self.curves.insert(at, curves);
        self.frames.insert(at, frame);
        self.samples[at - 1] = None;
        self.samples.insert(at, None);
    }

    /// The largest error of `loft` at the samples, the lowest one on a tie. If
    /// that meets `goal`, the largest at [`CHECK_FRACTION`] where one is more
    /// than [`CHECK_MARGIN`] times `goal`.
    fn measure(
        &mut self,
        loft: &Loft,
        frames: &PathFrames<'_>,
        start: &Frame,
        folds: &FoldCheck<'_>,
        goal: f64,
    ) -> Result<Measured, ConstructError> {
        let piece = &loft.pieces()[0];
        let first = self.parameters[0];
        let last = self.parameters[self.parameters.len() - 1];
        // `[segment][control point]`: the column of the net across `v`, and the
        // control point of the first section it should follow, in the start
        // frame's coordinates.
        let mut columns = Vec::new();
        for (surface, section) in piece.surfaces.iter().zip(&piece.sections[0]) {
            let points = section.curve.control_points();
            let n_v = piece.parameters.len();
            let mut column = Vec::with_capacity(points.len());
            for (i, &point) in points.iter().enumerate() {
                let net = i * n_v..(i + 1) * n_v;
                let curve = NurbsCurve::new(
                    surface.v_knots().clone(),
                    surface.control_points()[net.clone()].to_vec(),
                    surface.weights()[net].to_vec(),
                )?;
                column.push((curve, to_local(start, point)));
            }
            columns.push(column);
        }
        let mut worst = Measured {
            error: f64::NEG_INFINITY,
            parameter: first,
            span: 0,
        };
        for span in 0..self.parameters.len() - 1 {
            let (a, b) = (self.parameters[span], self.parameters[span + 1]);
            let times = SAMPLE_FRACTIONS.map(|f| a + (b - a) * f);
            let sample_frames = match self.samples[span] {
                Some(found) => found,
                None => {
                    let mut found = [*start; 3];
                    for (slot, &t) in found.iter_mut().zip(&times) {
                        *slot = frames.frame_at(t)?;
                        folds.check(t, slot)?;
                    }
                    self.samples[span] = Some(found);
                    found
                }
            };
            for (&t, frame) in times.iter().zip(&sample_frames) {
                let v = ((t - first) / (last - first)).min(1.0);
                let error = strays(&columns, v, frame)?;
                if error > worst.error {
                    worst = Measured {
                        error,
                        parameter: t,
                        span,
                    };
                }
            }
        }
        if worst.error <= goal {
            for span in 0..self.parameters.len() - 1 {
                let (a, b) = (self.parameters[span], self.parameters[span + 1]);
                let t = a + (b - a) * CHECK_FRACTION;
                let frame = frames.frame_at(t)?;
                folds.check(t, &frame)?;
                let v = ((t - first) / (last - first)).min(1.0);
                let error = strays(&columns, v, &frame)?;
                if error > CHECK_MARGIN * goal && error > worst.error {
                    worst = Measured {
                        error,
                        parameter: t,
                        span,
                    };
                }
            }
        }
        Ok(worst)
    }
}

/// The largest distance, at `v`, between a column of the loft's net and the
/// control point it follows, placed by `frame`.
fn strays(
    columns: &[Vec<(NurbsCurve, [f64; 3])>],
    v: f64,
    frame: &Frame,
) -> Result<f64, ConstructError> {
    let mut error = 0.0_f64;
    for (curve, local) in columns.iter().flatten() {
        let want = from_local(frame, *local);
        error = error.max(distance_between(curve.point_at(v)?, want));
    }
    Ok(error)
}

/// The domain of the path cut at its breaks, each piece in
/// [`INITIAL_STEPS_PER_PIECE`] equal steps; a value not above the one before it
/// is dropped.
fn initial_parameters(path: &dyn Curve) -> Vec<f64> {
    let domain = path.domain();
    let mut cuts = vec![domain.start()];
    cuts.extend(
        path.breaks()
            .into_iter()
            .filter(|&b| domain.start() < b && b < domain.end()),
    );
    cuts.push(domain.end());
    let mut parameters = vec![domain.start()];
    for piece in cuts.windows(2) {
        let (low, high) = (piece[0], piece[1]);
        for k in 1..=INITIAL_STEPS_PER_PIECE {
            let t = match k {
                INITIAL_STEPS_PER_PIECE => high,
                _ => low + (high - low) * (k as f64 / INITIAL_STEPS_PER_PIECE as f64),
            };
            if parameters.last().is_some_and(|&last| t > last) {
                parameters.push(t);
            }
        }
    }
    parameters
}

/// The coordinates of `point` in `frame`.
fn to_local(frame: &Frame, point: Point3) -> [f64; 3] {
    let d = point - frame.origin();
    [
        d.dot(frame.x_axis()),
        d.dot(frame.y_axis()),
        d.dot(frame.z_axis()),
    ]
}

/// The point with coordinates `local` in `frame`.
fn from_local(frame: &Frame, local: [f64; 3]) -> Point3 {
    frame.origin()
        + (frame.x_axis() * local[0] + frame.y_axis() * local[1] + frame.z_axis() * local[2])
}

/// `profile` as it is in the frame `from`, carried to the frame `to`.
fn place(
    profile: &[NurbsCurve],
    from: &Frame,
    to: &Frame,
) -> Result<Vec<NurbsCurve>, ConstructError> {
    profile
        .iter()
        .map(|curve| {
            let points = curve
                .control_points()
                .iter()
                .map(|&p| from_local(to, to_local(from, p)))
                .collect();
            NurbsCurve::new(curve.knots().clone(), points, curve.weights().to_vec())
                .map_err(ConstructError::from)
        })
        .collect()
}

fn distance_between(a: Point3, b: Point3) -> f64 {
    (b.x - a.x).hypot(b.y - a.y).hypot(b.z - a.z)
}

/// The largest distance between corresponding control points of two sections.
fn distance(a: &[NurbsCurve], b: &[NurbsCurve]) -> f64 {
    a.iter()
        .zip(b)
        .flat_map(|(p, q)| p.control_points().iter().zip(q.control_points()))
        .map(|(&p, &q)| distance_between(p, q))
        .fold(0.0, f64::max)
}
