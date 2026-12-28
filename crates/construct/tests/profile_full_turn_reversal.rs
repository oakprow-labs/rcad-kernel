//! Reversing a clockwise loop negates each circle's domain. A full turn that
//! was accepted as `end <= start + TAU` can, once negated, come out a rounding
//! longer than a turn, which `Circle::new` refuses; the reversal cuts it off.

use crate::common;

use common::*;
use geometry::{Circle, ParameterRange};
use rcad_construct::{Profile, ProfileCurve};
use std::f64::consts::{PI, TAU};

/// Clockwise full-turn circles, `z` down, on domains `[s, s + TAU]` for many
/// starts `s`. Each is a domain the circle accepts, and each must be reversed
/// into a profile. A start where negating the domain would give a span over
/// `TAU` is found by the sweep, not named.
#[test]
fn a_full_turn_circle_domain_reverses_whatever_its_start() {
    let tol = tolerance();
    let f = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, -1.0), v(1.0, 0.0, 0.0));
    let mut accepted = 0;
    for k in 0..20000 {
        let s = -PI + (k as f64) * 0.000_317_3 + 1e-7 * (k % 7) as f64;
        let e = s + TAU;
        let Ok(range) = ParameterRange::new(s, e) else {
            continue;
        };
        let Ok(circle) = Circle::new(f, 1.0, range, tol) else {
            continue;
        };
        accepted += 1;
        let profile = Profile::new(
            vec![ProfileCurve::Circle(circle)],
            vec![],
            tol.angular(),
            tol,
        )
        .unwrap_or_else(|err| panic!("s = {s:e}: {err:?}"));
        assert!(profile.outer().reversed());
        let d = profile.outer().edges()[0].curve().domain();
        assert!(d.end() <= d.start() + TAU, "s = {s:e}: {d:?}");
        assert!((profile.outer().area() - PI).abs() < 1e-9, "s = {s:e}");
    }
    assert!(accepted > 1000, "{accepted}");
}
