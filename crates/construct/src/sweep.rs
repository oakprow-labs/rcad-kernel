//! Swept surfaces: a profile carried along a path, to a tolerance.
//!
//! The profile is placed by the path's frames at some parameters, a loft is
//! fitted through the placed sections, and sections are added where the loft
//! strays furthest from the exact placement.
use crate::loft::loft_at;
use crate::{ConstructError, FrameRule, INITIAL_STEPS_PER_PIECE, Loft, PathFrames};
use fit::FitTolerance;
use geometry::{Curve, Frame, Point3, Side, Vector3};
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

/// A span is too coarse for its error to show a stall while the path turns by
/// more than this over it (`>`), 60 degrees.
const COARSE_TURN: f64 = std::f64::consts::FRAC_PI_3;

/// So is one while the frame at one of its samples, or at its far end, is turned
/// by more than 60 degrees from the one at its start: the trace of that turn is
/// then under this (`<`).
const COARSE_TRACE: f64 = 2.0;

/// And one whose path bends two ways more than 60 degrees apart at two of its
/// samples: the cosine of the angle between them is then under this (`<`).
const COARSE_COSINE: f64 = 0.5;

/// A tolerance of at most this many epsilons of the largest coordinate of the
/// first sections (`<=`) is under the rounding of the error, so a stall is not
/// put off for it.
const ROUNDING_EPSILONS: f64 = 256.0;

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
    /// between them. [`sweep`] says when the error counts as not halving.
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
///   when it last halved (the first fit counts as that). The error says little
///   yet on a worst span that is too coarse for it, and the count is then also
///   kept from the last such span; both must run out. A span is too coarse when
///   - the path, going by its curvature at the samples, turns more than 60
///     degrees over it (`>`),
///   - the frame at a sample or at its end is turned more than 60 degrees (`>`)
///     from the one at its start,
///   - the path bends toward directions more than 60 degrees apart (`>`) at two
///     of the samples, as a steep spiral does while its tangent and frame barely
///     turn, counting a bend only where it would take the path more than the
///     tolerance from straight over the span (`>`), or
///   - the samples met the tolerance and the check between them did not.
///
///   A tolerance of at most 256 epsilons of the largest coordinate of the first
///   sections (`<=`) is under the rounding of the error and is not waited for in
///   this way, or
/// - the midpoint of the worst span is not strictly between its ends, or
/// - a section there would be closer than the linear tolerance (`<`; the largest
///   distance between corresponding control points) to a neighbour.
///
/// A path that turns a long way needs sections in proportion, and each pass
/// fits them all again, so the time grows with the square of the turning. A
/// tolerance that cannot be met is refused once the error stops falling, which
/// can take as many sections as a sweep to that level;
/// [`SweepLimits::max_added_sections`] bounds both.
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
    let mut swept = sweep_loops(&[profile.to_vec()], path, rule, limits, tolerance)?;
    swept.pop().ok_or(ConstructError::NoSegments)
}

/// The surfaces swept by the loops of one profile along `path`, all at one row
/// of sections.
///
/// Each of `loops` is the segments of one loop, as `profile` is for [`sweep`],
/// and the result has one [`Sweep`] for each, in their order. All have the same
/// `section_parameters`, and `max_sampled_error` and `worst_parameter` are those
/// of all the loops together: a section is added where any loop strays
/// furthest, and a section that would be too close to its neighbour for any one
/// loop is a stall. For one loop this is [`sweep`].
///
/// At each `v`, a point of any loop is then carried by one and the same affine
/// map, the interpolation of the rigid placements at those parameters. So loops
/// that do not cross in the profile's plane do not cross on the surfaces at one
/// `v`, however little is between them, unless that map flattens the plane,
/// which it does not while the error is small beside the profile. Surfaces at
/// different `v` can still cross where the sweep folds between samples or the
/// path comes back beside itself.
///
/// # Errors
///
/// Those of [`sweep`], and `NoSegments` also for no loops at all. An error of
/// the loft, such as `SectionNotJoined`, names the segment within its loop and
/// not the loop.
pub fn sweep_loops(
    loops: &[Vec<NurbsCurve>],
    path: &dyn Curve,
    rule: FrameRule,
    limits: SweepLimits,
    tolerance: Tolerance,
) -> Result<Vec<Sweep>, ConstructError> {
    if loops.is_empty() || loops.iter().any(Vec::is_empty) {
        return Err(ConstructError::NoSegments);
    }
    let frames = PathFrames::new(path, rule, tolerance)?;
    let domain = path.domain();
    let start = frames.frame_at(domain.start())?;
    let folds = FoldCheck::new(path, &loops.concat(), &start)?;

    let mut layout = Layout {
        parameters: initial_parameters(path),
        curves: vec![Vec::new(); loops.len()],
        frames: Vec::new(),
        samples: Vec::new(),
    };
    for (k, &t) in layout.parameters.iter().enumerate() {
        let frame = frames.frame_at(t)?;
        folds.check(t, &frame)?;
        for (sections, profile) in layout.curves.iter_mut().zip(loops) {
            sections.push(if k == 0 {
                profile.clone()
            } else {
                place(profile, &start, &frame)?
            });
        }
        layout.frames.push(frame);
    }
    layout.samples = vec![None; layout.parameters.len() - 1];

    let goal = limits.tolerance.distance();
    let waits = goal > ROUNDING_EPSILONS * f64::EPSILON * layout.largest_coordinate();
    let mut added = 0;
    let mut stall = Stall::NOT_YET;
    loop {
        let v = layout.v();
        let lofts = layout.curves.iter();
        let lofts = lofts
            .map(|sections| loft_at(sections, &v, tolerance))
            .collect::<Result<Vec<_>, _>>()?;
        let measured = layout.measure(&lofts, &frames, &start, &folds, goal)?;
        let sections = layout.parameters.len();
        if measured.error <= goal {
            let swept = lofts.into_iter().map(|loft| Sweep {
                loft,
                section_parameters: layout.parameters.clone(),
                max_sampled_error: measured.error,
                worst_parameter: measured.parameter,
            });
            return Ok(swept.collect());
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
        let coarse = measured.missed || layout.is_coarse(measured.span, goal);
        if stall.count(measured.error, sections, coarse, waits) {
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
        let curves = loops
            .iter()
            .map(|profile| place(profile, &start, &frame))
            .collect::<Result<Vec<_>, _>>()?;
        let nearest = curves
            .iter()
            .zip(&layout.curves)
            .map(|(new, placed)| {
                distance(new, &placed[measured.span]).min(distance(new, &placed[measured.span + 1]))
            })
            .fold(f64::INFINITY, f64::min);
        if nearest < tolerance.linear() {
            return Err(not_met(SweepStop::Stalled));
        }
        layout.insert(measured.span + 1, middle, curves, frame);
        added += 1;
    }
}

/// The two counts of a stall: from the first fit, and from the last span too
/// coarse to judge.
#[derive(Debug, Clone, Copy)]
struct Stall {
    ever: Halved,
    fine: Halved,
}

impl Stall {
    const NOT_YET: Self = Self {
        ever: Halved::NOT_YET,
        fine: Halved::NOT_YET,
    };

    /// Counts a fit that missed the tolerance, and says whether the sweep has
    /// stalled. `waits` is whether a coarse span can put that off.
    fn count(&mut self, error: f64, sections: usize, coarse: bool, waits: bool) -> bool {
        self.ever.count(error, sections);
        self.fine.count(error, sections);
        if coarse {
            self.fine = Halved::at(error, sections);
        }
        self.ever.stalled() && (!waits || self.fine.stalled())
    }
}

/// When the error last halved, and the additions since.
#[derive(Debug, Clone, Copy)]
struct Halved {
    error: f64,
    since: usize,
    /// The sections there were then.
    sections: usize,
}

impl Halved {
    /// No error yet, so that the first one counts as a halving.
    const NOT_YET: Self = Self::at(f64::INFINITY, 0);

    const fn at(error: f64, sections: usize) -> Self {
        Self {
            error,
            since: 0,
            sections,
        }
    }

    fn count(&mut self, error: f64, sections: usize) {
        if error <= self.error / 2.0 {
            *self = Self::at(error, sections);
        } else {
            self.since += 1;
        }
    }

    /// Whether there have been as many additions as there were sections.
    fn stalled(self) -> bool {
        self.since >= self.sections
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
    /// the two one-sided curvatures counts. Returns how the path bends at `t`,
    /// the sharper side of a break.
    fn check(&self, t: f64, frame: &Frame) -> Result<Bend, ConstructError> {
        let sides: &[Option<Side>] = if self.breaks.contains(&t) {
            &[Some(Side::Before), Some(Side::After)]
        } else {
            &[None]
        };
        let mut bend = Bend::STRAIGHT;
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
            let turning = curvature.length() * speed_squared.sqrt();
            if turning > bend.turning {
                bend = Bend {
                    turning,
                    normal: curvature * speed_squared,
                };
            }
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
        Ok(bend)
    }
}

/// How a path bends at one parameter.
#[derive(Debug, Clone, Copy)]
struct Bend {
    /// Radians turned for each unit of the path's parameter.
    turning: f64,
    /// The part of the second derivative square to the path: the curvature
    /// times the speed squared, toward the centre of the bend.
    normal: Vector3,
}

impl Bend {
    const STRAIGHT: Self = Self {
        turning: 0.0,
        normal: Vector3::new(0.0, 0.0, 0.0),
    };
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
    /// `[loop][section][segment]`.
    curves: Vec<Vec<Vec<NurbsCurve>>>,
    frames: Vec<Frame>,
    /// Found for each span once the loft is made.
    samples: Vec<Option<Samples>>,
}

/// What is known at the samples of a span.
#[derive(Debug, Clone, Copy)]
struct Samples {
    frames: [Frame; 3],
    bends: [Bend; 3],
}

/// The worst sample of a layout.
struct Measured {
    error: f64,
    parameter: f64,
    span: usize,
    /// Whether only the check between the samples found it.
    missed: bool,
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

    /// `curves` holds the new section of each loop.
    fn insert(&mut self, at: usize, t: f64, curves: Vec<Vec<NurbsCurve>>, frame: Frame) {
        self.parameters.insert(at, t);
        for (sections, new) in self.curves.iter_mut().zip(curves) {
            sections.insert(at, new);
        }
        self.frames.insert(at, frame);
        self.samples[at - 1] = None;
        self.samples.insert(at, None);
    }

    fn largest_coordinate(&self) -> f64 {
        let segments = self.curves.iter().flatten().flatten();
        segments
            .flat_map(NurbsCurve::control_points)
            .flat_map(|p| [p.x, p.y, p.z])
            .fold(0.0, |largest, x| largest.max(x.abs()))
    }

    /// Whether `span` is too coarse for its error to show a stall.
    fn is_coarse(&self, span: usize, goal: f64) -> bool {
        let length = self.parameters[span + 1] - self.parameters[span];
        let (start, end) = (&self.frames[span], &self.frames[span + 1]);
        self.samples[span].is_some_and(|samples| is_coarse(length, start, end, &samples, goal))
    }

    /// The largest error of `lofts` at the samples, the lowest one on a tie. If
    /// that meets `goal`, the largest at [`CHECK_FRACTION`] where one is more
    /// than [`CHECK_MARGIN`] times `goal`.
    fn measure(
        &mut self,
        lofts: &[Loft],
        frames: &PathFrames<'_>,
        start: &Frame,
        folds: &FoldCheck<'_>,
        goal: f64,
    ) -> Result<Measured, ConstructError> {
        let first = self.parameters[0];
        let last = self.parameters[self.parameters.len() - 1];
        // `[segment][control point]`: the column of the net across `v`, and the
        // control point of the first section it should follow, in the start
        // frame's coordinates.
        let mut columns = Vec::new();
        for piece in lofts.iter().map(|loft| &loft.pieces()[0]) {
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
        }
        let mut worst = Measured {
            error: f64::NEG_INFINITY,
            parameter: first,
            span: 0,
            missed: false,
        };
        for span in 0..self.parameters.len() - 1 {
            let (a, b) = (self.parameters[span], self.parameters[span + 1]);
            let times = SAMPLE_FRACTIONS.map(|f| a + (b - a) * f);
            let sample_frames = match self.samples[span] {
                Some(found) => found.frames,
                None => {
                    let mut found = Samples {
                        frames: [*start; 3],
                        bends: [Bend::STRAIGHT; 3],
                    };
                    let slots = found.frames.iter_mut().zip(&mut found.bends);
                    for ((frame, bend), &t) in slots.zip(&times) {
                        *frame = frames.frame_at(t)?;
                        *bend = folds.check(t, frame)?;
                    }
                    self.samples[span] = Some(found);
                    found.frames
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
                        missed: false,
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
                        missed: true,
                    };
                }
            }
        }
        Ok(worst)
    }
}

/// Whether a span of `length` in the path's parameter, with the frames `start`
/// and `end` at its ends and `samples` within it, is too coarse for its error to
/// show a stall.
fn is_coarse(length: f64, start: &Frame, end: &Frame, samples: &Samples, goal: f64) -> bool {
    let turning = samples.bends.iter().fold(0.0, |t: f64, b| t.max(b.turning));
    let mut frames = samples.frames.iter().chain([end]);
    turns_far(turning, length)
        || frames.any(|to| frame_turns_far(start, to))
        || bends_apart(&samples.bends, length, goal)
}

/// Whether the path bends toward directions more than 60 degrees apart at two of
/// the samples. A bend counts where, kept up over a span of `length`, it would
/// take the path more than `goal` from straight.
fn bends_apart(bends: &[Bend; 3], length: f64, goal: f64) -> bool {
    let counts = |normal: Vector3| normal.length() * length * length / 8.0 > goal;
    [(0, 1), (0, 2), (1, 2)].into_iter().any(|(i, j)| {
        let (a, b) = (bends[i].normal, bends[j].normal);
        // One square root, so that exactly 60 degrees comes out exactly.
        counts(a) && counts(b) && a.dot(b) < COARSE_COSINE * (a.dot(a) * b.dot(b)).sqrt()
    })
}

/// Whether the path, turning at `turning` radians for each unit of its
/// parameter, turns too far over `length` of it.
fn turns_far(turning: f64, length: f64) -> bool {
    turning * length > COARSE_TURN
}

/// Whether `to` is turned more than 60 degrees from `from`.
fn frame_turns_far(from: &Frame, to: &Frame) -> bool {
    let trace = from.x_axis().dot(to.x_axis())
        + from.y_axis().dot(to.y_axis())
        + from.z_axis().dot(to.z_axis());
    trace < COARSE_TRACE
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

#[cfg(test)]
mod tests {
    use super::{
        Bend, COARSE_TURN, FoldCheck, Layout, Samples, Stall, bends_apart, is_coarse, turns_far,
    };
    use geometry::{Circle, Frame, ParameterRange, Point3, Vector3};
    use numeric::Tolerance;
    use nurbs::{KnotVector, NurbsCurve};

    /// A frame at the origin turned `angle` about z.
    fn turned(angle: f64) -> Frame {
        let origin = Point3::new(0.0, 0.0, 0.0);
        let z = Vector3::new(0.0, 0.0, 1.0);
        let x = Vector3::new(angle.cos(), angle.sin(), 0.0);
        Frame::new(origin, z, x, Tolerance::default()).unwrap()
    }

    /// The samples of a straight span with a frame that does not turn.
    fn straight() -> Samples {
        Samples {
            frames: [turned(0.0); 3],
            bends: [Bend::STRAIGHT; 3],
        }
    }

    /// Samples whose paths bend by `a`, `b` and `c`.
    fn bent(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> [Bend; 3] {
        [a, b, c].map(|[x, y, z]| Bend {
            turning: 0.0,
            normal: Vector3::new(x, y, z),
        })
    }

    #[test]
    fn a_span_is_coarse_past_60_degrees_and_not_at_it() {
        assert!((COARSE_TURN.to_degrees() - 60.0).abs() < 1e-12);
        assert!(!turns_far(COARSE_TURN.next_down(), 1.0));
        assert!(!turns_far(COARSE_TURN, 1.0));
        assert!(turns_far(COARSE_TURN.next_up(), 1.0));
        assert!(!turns_far(COARSE_TURN * 4.0, 0.25));
        assert!(turns_far(COARSE_TURN * 4.0, 0.5));
    }

    #[test]
    fn a_frame_turned_only_at_the_far_end_makes_a_span_coarse() {
        let start = turned(0.0);
        assert!(!is_coarse(1.0, &start, &turned(1.0), &straight(), 1e-3));
        assert!(is_coarse(1.0, &start, &turned(1.1), &straight(), 1e-3));
    }

    #[test]
    fn a_frame_turned_at_any_one_sample_makes_a_span_coarse() {
        let start = turned(0.0);
        for k in 0..3 {
            let mut samples = straight();
            samples.frames[k] = turned(1.0);
            assert!(!is_coarse(1.0, &start, &start, &samples, 1e-3), "{k}");
            samples.frames[k] = turned(1.1);
            assert!(is_coarse(1.0, &start, &start, &samples, 1e-3), "{k}");
        }
    }

    #[test]
    fn a_span_of_a_layout_is_judged_by_its_own_length_frames_and_samples() {
        let turning = |turning| {
            let mut samples = straight();
            samples.bends[1].turning = turning;
            Some(samples)
        };
        let mut layout = Layout {
            parameters: vec![10.0, 11.0, 11.5, 13.0],
            curves: Vec::new(),
            frames: vec![turned(0.0); 4],
            samples: vec![turning(0.0), turning(0.8), turning(3.0)],
        };
        assert!(!layout.is_coarse(1, 1e-3));
        assert!(layout.is_coarse(2, 1e-3));

        layout.frames = [0.0, 0.0, 1.1, 1.1].map(turned).to_vec();
        layout.samples = vec![turning(0.0); 3];
        for (span, coarse) in [(0, false), (1, true)] {
            assert_eq!(layout.is_coarse(span, 1e-3), coarse, "{span}");
        }
    }

    #[test]
    fn the_largest_coordinate_is_the_largest_in_magnitude() {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = vec![Point3::new(1.0, -7.0, 3.0), Point3::new(2.0, 4.0, -5.0)];
        let segment = NurbsCurve::new(knots, points, vec![1.0; 2]).unwrap();
        let layout = Layout {
            parameters: Vec::new(),
            curves: vec![vec![vec![segment]]],
            frames: Vec::new(),
            samples: Vec::new(),
        };
        assert_eq!(layout.largest_coordinate(), 7.0);
    }

    #[test]
    fn the_largest_turning_of_the_three_samples_counts() {
        let start = turned(0.0);
        for k in 0..3 {
            let mut samples = straight();
            samples.bends[k].turning = 2.0;
            assert!(is_coarse(1.0, &start, &start, &samples, 1e-3), "{k}");
            assert!(!is_coarse(0.5, &start, &start, &samples, 1e-3), "{k}");
        }
    }

    /// Radius 10 with the angle as parameter: curvature 0.1, speed 10.
    #[test]
    fn the_turning_is_for_each_unit_of_the_parameter() {
        let turn = ParameterRange::new(0.0, 1.0).unwrap();
        let path = Circle::new(turned(0.0), 10.0, turn, Tolerance::default()).unwrap();
        let folds = FoldCheck::new(&path, &[], &turned(0.0)).unwrap();
        let bend = folds.check(0.5, &turned(0.0)).unwrap();
        assert!((bend.turning - 1.0).abs() < 1e-12, "{}", bend.turning);
        let length = bend.normal.length();
        assert!((length - 10.0).abs() < 1e-12, "{length}");
    }

    #[test]
    fn bends_more_than_60_degrees_apart_are_apart_at_any_two_samples() {
        let (ahead, off) = ([1.0, 1.0, 0.0], [0.0, 0.0, 0.0]);
        let at_60 = [0.0, 1.0, 1.0];
        let past = [0.0, 1.0, 1.0 + 1e-9];
        let short = [0.0, 1.0, 1.0 - 1e-9];
        for (other, apart) in [(short, false), (at_60, false), (past, true)] {
            for bends in [
                bent(ahead, other, off),
                bent(ahead, off, other),
                bent(off, ahead, other),
            ] {
                assert_eq!(bends_apart(&bends, 2.0, 1e-3), apart, "{other:?}");
            }
        }
    }

    /// A bend of 2 over a span of 2 takes the path 2 * 2 * 2 / 8 from straight.
    #[test]
    fn a_bend_counts_only_where_it_passes_the_goal() {
        let off = [0.0, 0.0, 0.0];
        let bends = bent([2.0, 0.0, 0.0], [-2.0, 0.0, 0.0], off);
        assert!(bends_apart(&bends, 2.0, 1.0_f64.next_down()));
        assert!(!bends_apart(&bends, 2.0, 1.0));
        assert!(!bends_apart(&bends, 2.0, 1.0_f64.next_up()));
        // Over a span of 4 it takes the path 2 * 4 * 4 / 8 from straight.
        assert!(bends_apart(&bends, 4.0, 4.0_f64.next_down()));
        assert!(!bends_apart(&bends, 4.0, 4.0));
        // One of the two is too slight to count.
        let slight = bent([2.0, 0.0, 0.0], [-1.0, 0.0, 0.0], off);
        assert!(!bends_apart(&slight, 2.0, 0.75));
    }

    /// A count restarted at a coarse span can stand higher than the first one,
    /// and run out while the first has just halved.
    #[test]
    fn a_stall_needs_both_counts_to_run_out() {
        let mut stall = Stall::NOT_YET;
        let mut count = |error, sections, coarse| stall.count(error, sections, coarse, true);
        assert!(!count(16.0, 5, false));
        assert!(!count(14.0, 6, false));
        assert!(!count(10.0, 7, true));
        assert!(!count(8.0, 8, false));
        // The count from 10 at 7 sections runs out at 14, the other at 16.
        for sections in 9..16 {
            assert!(!count(7.0, sections, false), "{sections}");
        }
        assert!(count(7.0, 16, false));
    }

    /// The coarse span has a higher error than the one that last halved, and
    /// more sections.
    #[test]
    fn a_coarse_span_restarts_the_second_count_from_its_error_and_sections() {
        let mut stall = Stall::NOT_YET;
        let mut count = |error, sections, coarse| stall.count(error, sections, coarse, true);
        assert!(!count(4.0, 5, false));
        assert!(!count(10.0, 12, true));
        for sections in 13..20 {
            assert!(!count(6.0, sections, false), "{sections}");
        }
        // Half of 10, so the second count starts again, at 20 sections.
        for sections in 20..40 {
            assert!(!count(5.0, sections, false), "{sections}");
        }
        assert!(count(5.0, 40, false));
    }
}
