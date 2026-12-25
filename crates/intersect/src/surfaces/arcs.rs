//! Which parts of a circle or an ellipse are inside both patches, as ranges of
//! its parameter.

use super::turned_by;
use crate::curve_surface::shift_into;
use geometry::ParameterRange;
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

/// What of a wave is taken as in its range: `cos * cos t + sin * sin t` from
/// `-below` to `above`.
struct Cut {
    cos: f64,
    sin: f64,
    below: f64,
    above: f64,
}

impl Cut {
    fn holds(&self, t: f64) -> bool {
        let value = self.cos * t.cos() + self.sin * t.sin();
        value <= self.above && -value <= self.below
    }
}

impl Wave {
    /// Adds the parameters where the coordinate is cut, and says what is in
    /// the range between them.
    fn cut(&self, slack: Slack, breaks: &mut Vec<f64>) -> Cut {
        let amplitude = self.cos.hypot(self.sin);
        let peak = self.sin.atan2(self.cos);
        // One end of the range: `rise` from the mean, out of the range, which
        // the coordinate goes furthest towards at `out`. Gives how far that
        // way the coordinate is taken as in the range.
        let mut end = |rise: f64, out: f64| {
            let past = amplitude - rise;
            let into = amplitude + rise;
            if past <= slack.past {
                return f64::INFINITY;
            }
            if into < -slack.short {
                return f64::NEG_INFINITY;
            }
            if into <= slack.graze {
                breaks.push(out + PI);
                return -amplitude + slack.graze;
            }
            // Where the coordinate is at the end itself: a level past it would
            // move the end of a long, flat arc by far more than the level.
            let half = 2.0 * past.sqrt().atan2(into.sqrt());
            breaks.extend([out - half, out + half]);
            rise + slack.past / 4.0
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

/// The cylinder's `u` domain, for a conic whose point at `t` is at the angle
/// `phase + t`, to within `slack` radians.
pub(super) struct Turn {
    pub(super) domain: ParameterRange,
    pub(super) phase: f64,
    pub(super) slack: f64,
}

impl Turn {
    fn holds(&self, t: f64) -> bool {
        let angle = self.phase + t;
        shift_into(angle, self.domain).is_some()
            || [self.domain.start(), self.domain.end()]
                .iter()
                .any(|&end| turned_by(angle, end) <= self.slack)
    }

    fn breaks(&self, out: &mut Vec<f64>) {
        if self.domain.length() < TAU {
            out.extend([self.domain.start(), self.domain.end()].map(|end| end - self.phase));
        }
    }
}

/// The ranges of the parameter where the conic is in every range and in the
/// turn, up to rounding: each starts in `[0, TAU]` and is at most a turn
/// long. One of no length is a single point.
pub(super) fn inside(waves: &[Wave], turn: &Turn, slack: Slack) -> Vec<(f64, f64)> {
    let mut breaks = Vec::new();
    let cuts: Vec<Cut> = waves
        .iter()
        .map(|wave| wave.cut(slack, &mut breaks))
        .collect();
    turn.breaks(&mut breaks);
    for t in &mut breaks {
        *t = t.rem_euclid(TAU);
    }
    breaks.sort_by(f64::total_cmp);
    let holds = |t: f64| turn.holds(t) && cuts.iter().all(|cut| cut.holds(t));
    let count = breaks.len();
    if count == 0 {
        return if holds(0.0) {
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
    // Whether the conic is inside all the way from a break to the next.
    let after: Vec<bool> = (0..count)
        .map(|i| holds((at(i) + at(i + 1)) / 2.0))
        .collect();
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
        if end > start || holds(at(start)) {
            ranges.push((at(start), at(end)));
        }
    }
    ranges
}
