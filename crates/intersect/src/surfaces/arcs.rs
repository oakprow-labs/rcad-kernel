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

impl Wave {
    /// How far the coordinate goes to each side of its mean.
    fn amplitude(&self) -> f64 {
        self.cos.hypot(self.sin)
    }

    /// Whether the coordinate at `t` is in its range, to within `slack`. One
    /// that varies by no more than that is taken as constant.
    fn holds(&self, t: f64, slack: f64) -> bool {
        let value = if self.amplitude() <= slack {
            self.mean
        } else {
            self.mean + self.cos * t.cos() + self.sin * t.sin()
        };
        self.bounds.start() - value <= slack && value - self.bounds.end() <= slack
    }

    /// Adds the parameters where the coordinate is at an end of its range.
    fn breaks(&self, slack: f64, out: &mut Vec<f64>) {
        let amplitude = self.amplitude();
        if amplitude <= slack {
            return;
        }
        let peak = self.sin.atan2(self.cos);
        for bound in [self.bounds.start(), self.bounds.end()] {
            let rise = bound - self.mean;
            let depth = amplitude - rise.abs();
            // An end within the rounding of the farthest value is touched
            // there, and not crossed.
            if depth.abs() <= slack {
                out.push(if rise > 0.0 { peak } else { peak + PI });
            } else if depth > 0.0 {
                let half = 2.0 * (amplitude - rise).sqrt().atan2((amplitude + rise).sqrt());
                out.extend([peak - half, peak + half]);
            }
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
pub(super) fn inside(waves: &[Wave], turn: &Turn, slack: f64) -> Vec<(f64, f64)> {
    let mut breaks = Vec::new();
    for wave in waves {
        wave.breaks(slack, &mut breaks);
    }
    turn.breaks(&mut breaks);
    for t in &mut breaks {
        *t = t.rem_euclid(TAU);
    }
    breaks.sort_by(f64::total_cmp);
    let holds = |t: f64| turn.holds(t) && waves.iter().all(|wave| wave.holds(t, slack));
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
