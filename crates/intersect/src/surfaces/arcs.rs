//! Which parts of a circle or an ellipse are inside both patches, as ranges of
//! its parameter.

use crate::curve_surface::shift_into;
use geometry::{Cylinder, ParameterRange, Surface, Vector3};
use std::f64::consts::{PI, TAU};

/// A coordinate of a conic, `mean + cos * cos t + sin * sin t`, and the range
/// it is to stay in.
pub(super) struct Wave {
    pub(super) mean: f64,
    pub(super) cos: f64,
    pub(super) sin: f64,
    pub(super) bounds: ParameterRange,
}

/// What rounding allows a coordinate of a conic at an end of its range, as
/// lengths: `graze <= past <= short`.
#[derive(Clone, Copy)]
pub(super) struct Slack {
    /// A conic that stops no further than this short of the range touches it
    /// (`<=`).
    pub(super) short: f64,
    /// A conic that goes no further than this past an end is not cut there
    /// (`<=`).
    pub(super) past: f64,
    /// A conic that comes no further than this into the range from an end only
    /// touches it (`<=`).
    pub(super) graze: f64,
}

/// How far one way from its mean a wave is taken as in its range: up to
/// `level`, and `rounding` more where the arc asked about is shorter than the
/// tolerance, as where two cuts meet.
#[derive(Clone, Copy)]
struct End {
    level: f64,
    rounding: f64,
}

impl End {
    fn holds(self, value: f64, short: bool) -> bool {
        value <= self.level + if short { self.rounding } else { 0.0 }
    }
}

/// A wave, `cos * cos t + sin * sin t` about its mean, and the two ends of
/// its range.
struct Cut {
    cos: f64,
    sin: f64,
    below: End,
    above: End,
}

impl Cut {
    fn holds(&self, t: f64, short: bool) -> bool {
        let value = self.cos * t.cos() + self.sin * t.sin();
        self.above.holds(value, short) && self.below.holds(-value, short)
    }
}

impl Wave {
    /// Adds the parameters where the coordinate is cut, and says what is in
    /// the range between them.
    fn cut(&self, slack: Slack, breaks: &mut Vec<f64>) -> Cut {
        let amplitude = self.cos.hypot(self.sin);
        let peak = self.sin.atan2(self.cos);
        // One end of the range: `rise` from the mean, out of the range, which
        // the coordinate goes furthest towards at `out`.
        let mut end = |rise: f64, out: f64| {
            let past = amplitude - rise;
            let into = amplitude + rise;
            let exactly = |level| End {
                level,
                rounding: 0.0,
            };
            if past <= slack.past {
                return exactly(f64::INFINITY);
            }
            if into < -slack.short {
                return exactly(f64::NEG_INFINITY);
            }
            if into <= slack.graze {
                breaks.push(out + PI);
                return End {
                    level: -amplitude,
                    rounding: slack.graze,
                };
            }
            // The break is where the coordinate is at the end itself: one past
            // it would move the end of a long, flat arc by far more than that.
            let half = 2.0 * past.sqrt().atan2(into.sqrt());
            breaks.extend([out - half, out + half]);
            End {
                level: rise,
                // Also no less than what a touch is given: a circle
                // standing for a tilted cut misses a corner by that much.
                rounding: (slack.past / 4.0).max(slack.graze),
            }
        };
        let above = end(self.bounds.end() - self.mean, peak);
        let below = end(self.mean - self.bounds.start(), peak + PI);
        Cut {
            cos: self.cos,
            sin: self.sin,
            below,
            above,
        }
    }
}

/// A cylinder's `u` domain, for a conic whose point at `t` is at the angle
/// `phase + sense * t` about the conic's centre, with `sense` 1 or -1. The
/// centre may be a little off the cylinder's axis, and the radius that of
/// the conic seen along it, a little off the cylinder's.
pub(super) struct Turn {
    domain: ParameterRange,
    phase: f64,
    sense: f64,
    /// From the axis to the centre, along the frame's x and y axes, over the
    /// radius of the circle.
    off: (f64, f64),
}

impl Turn {
    /// For a conic that is seen along the cylinder's axis as the circle of
    /// this `radius` whose points at the parameters 0 and a quarter turn are
    /// out along `x` and `y` from its centre, which is `off` from the axis in
    /// the cross-section.
    pub(super) fn new(
        cylinder: &Cylinder,
        [x, y]: [Vector3; 2],
        radius: f64,
        off: Vector3,
    ) -> Self {
        let frame = cylinder.frame();
        Self {
            domain: cylinder.u_domain(),
            phase: x.dot(frame.y_axis()).atan2(x.dot(frame.x_axis())),
            sense: x.cross(y).dot(frame.z_axis()).signum(),
            off: (
                off.dot(frame.x_axis()) / radius,
                off.dot(frame.y_axis()) / radius,
            ),
        }
    }

    /// How far the centre is from the line out of the axis at `angle`, over
    /// the circle's radius.
    fn across(&self, angle: f64) -> f64 {
        self.off.1 * angle.cos() - self.off.0 * angle.sin()
    }

    fn holds(&self, t: f64) -> bool {
        // The angle about the centre, and how far off it that about the axis
        // is: nothing for a centre on the axis.
        let angle = self.phase + self.sense * t;
        let along = self.off.0 * angle.cos() + self.off.1 * angle.sin();
        let about_axis = angle + self.across(angle).atan2(1.0 + along);
        shift_into(about_axis, self.domain).is_some()
    }

    fn breaks(&self, out: &mut Vec<f64>) {
        if self.domain.length() < TAU {
            let ends = [self.domain.start(), self.domain.end()];
            out.extend(ends.map(|end| (end - self.across(end).asin() - self.phase) * self.sense));
        }
    }
}

/// The ranges of the parameter where the conic is in every range and in every
/// turn, up to rounding, as [`ranges`] gives them. `short` says whether the
/// conic moves by less than the tolerance from one parameter to another.
pub(super) fn inside(
    waves: &[Wave],
    turns: &[Turn],
    slack: Slack,
    short: impl Fn(f64, f64) -> bool,
) -> Vec<(f64, f64)> {
    let mut breaks = Vec::new();
    let cuts: Vec<Cut> = waves
        .iter()
        .map(|wave| wave.cut(slack, &mut breaks))
        .collect();
    for turn in turns {
        turn.breaks(&mut breaks);
    }
    let holds = |t: f64, short| {
        turns.iter().all(|turn| turn.holds(t)) && cuts.iter().all(|cut| cut.holds(t, short))
    };
    ranges(breaks, holds, short, |_, _| true)
}

/// The ranges of a parameter that goes round in a turn where a curve `holds`,
/// given every `break` where that may change: each starts in `[0, TAU]` and is
/// at most a turn long. One of no length is a single point. `holds` is asked
/// whether what it is asked about is `short`. In a run of intervals between
/// breaks that hold, one that is not `firm` holds only as a short one, and does
/// not lengthen those that are unless the whole run is short.
pub(super) fn ranges(
    mut breaks: Vec<f64>,
    holds: impl Fn(f64, bool) -> bool,
    short: impl Fn(f64, f64) -> bool,
    firm: impl Fn(f64, f64) -> bool,
) -> Vec<(f64, f64)> {
    for t in &mut breaks {
        *t = t.rem_euclid(TAU);
    }
    breaks.sort_by(f64::total_cmp);
    let count = breaks.len();
    if count == 0 {
        return if holds(0.0, false) {
            vec![(0.0, TAU)]
        } else {
            Vec::new()
        };
    }
    // The break `i`, a turn on the second time round.
    let at = |i: usize| {
        if i < count {
            breaks[i]
        } else {
            breaks[i - count] + TAU
        }
    };
    let brief = |i: usize| {
        let (from, to) = (at(i), at(i + 1));
        let middle = (from + to) / 2.0;
        short(from, middle) && short(middle, to)
    };
    // Whether the conic is inside all the way from a break to the next.
    let held: Vec<bool> = (0..count)
        .map(|i| holds((at(i) + at(i + 1)) / 2.0, brief(i)))
        .collect();
    // The run of such intervals that `i` is in.
    let run = |i: usize| {
        let back = (1..count)
            .take_while(|&k| held[(i + count - k) % count])
            .count();
        let first = (i + count - back) % count;
        let length = (0..count)
            .take_while(|&k| held[(first + k) % count])
            .count();
        first..first + length
    };
    let sound = |i: usize| firm(at(i), at(i + 1));
    // Whether the interval from a break to the next is part of a range: what is
    // firm, all of a short run, as at a corner, and in a run with nothing firm
    // what holds at both its ends too.
    let after: Vec<bool> = (0..count)
        .map(|i| {
            let mut all = run(i);
            held[i]
                && (sound(i)
                    || all.clone().all(|j| brief(j % count)) && short(at(all.start), at(all.end))
                    || !all.any(sound) && holds(at(i), true) && holds(at(i + 1), true))
        })
        .collect();
    // Whether a range stands for what holds in the interval `i`.
    let covered = |i: usize| held[i] && run(i).any(|j| after[j % count]);
    if after.iter().all(|&inside| inside) {
        return vec![(0.0, TAU)];
    }
    let mut ranges = Vec::new();
    for start in 0..count {
        if after[(start + count - 1) % count] {
            continue;
        }
        let mut end = start;
        while after[end % count] {
            end += 1;
        }
        // A break with no range to either side may still be a point.
        let alone = !covered((start + count - 1) % count) && !covered(start);
        if end > start || (alone && holds(at(start), true)) {
            ranges.push((at(start), at(end)));
        }
    }
    ranges
}
