//! Which parts of a circle or an ellipse are inside both patches, as ranges of
//! its parameter.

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

/// The cylinder's `u` domain, for a conic whose point at `t` is at the angle
/// `phase + t`.
pub(super) struct Turn {
    pub(super) domain: ParameterRange,
    pub(super) phase: f64,
}

impl Turn {
    fn holds(&self, t: f64) -> bool {
        shift_into(self.phase + t, self.domain).is_some()
    }

    fn breaks(&self, out: &mut Vec<f64>) {
        if self.domain.length() < TAU {
            out.extend([self.domain.start(), self.domain.end()].map(|end| end - self.phase));
        }
    }
}

/// The ranges of the parameter where the conic is in every range and in the
/// turn, up to rounding: each starts in `[0, TAU]` and is at most a turn
/// long. One of no length is a single point. `short` says whether the conic
/// moves by less than the tolerance from one parameter to another.
pub(super) fn inside(
    waves: &[Wave],
    turn: &Turn,
    slack: Slack,
    short: impl Fn(f64, f64) -> bool,
) -> Vec<(f64, f64)> {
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
    let holds = |t: f64, short| turn.holds(t) && cuts.iter().all(|cut| cut.holds(t, short));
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
    // Whether the conic is inside all the way from a break to the next.
    let after: Vec<bool> = (0..count)
        .map(|i| {
            let (from, to) = (at(i), at(i + 1));
            let middle = (from + to) / 2.0;
            holds(middle, short(from, middle) && short(middle, to))
        })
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
        if end > start || holds(at(start), true) {
            ranges.push((at(start), at(end)));
        }
    }
    ranges
}
