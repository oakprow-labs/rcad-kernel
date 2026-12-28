//! What a reversed full-turn circle's domain is. Reversing negates the domain,
//! `[s, e]` into `[-e, -s]`, unless that span is longer than `Circle::new`
//! accepts (`end <= start + TAU`, rounded). Then the end is cut back to
//! `-e + TAU`, a rounding short of `-s`, and the point there is the original's
//! at `s` within the linear tolerance.

use crate::common;

use common::*;
use geometry::{Circle, Curve, ParameterRange};
use rcad_construct::{Profile, ProfileCurve};
use std::f64::consts::{PI, TAU};

/// The start the freeze stress test found: its negated domain is a rounding
/// longer than a turn.
const FOUND: f64 = -2.279_692_653_589_793_2;

#[test]
fn a_reversed_full_turn_takes_the_negated_domain_or_ends_a_rounding_short() {
    let tol = tolerance();
    let f = frame(p(0.0, 0.0, 0.0), v(0.0, 0.0, -1.0), v(1.0, 0.0, 0.0));
    let starts = (0..4000).map(|k| -PI + (k as f64) * 0.0013).chain([FOUND]);
    let (mut exact, mut cut) = (0, 0);
    for s in starts {
        let e = s + TAU;
        let Ok(range) = ParameterRange::new(s, e) else {
            continue;
        };
        let Ok(original) = Circle::new(f, 1.0, range, tol) else {
            continue;
        };
        let profile = Profile::new(
            vec![ProfileCurve::Circle(original)],
            vec![],
            tol.angular(),
            tol,
        )
        .unwrap_or_else(|err| panic!("s = {s:e}: {err:?}"));
        assert!(profile.outer().reversed(), "s = {s:e}");
        let reversed = profile.outer().edges()[0].curve();
        let d = reversed.domain();
        assert_eq!(d.start(), -e, "s = {s:e}: {d:?}");
        if -s <= -e + TAU {
            // The negated span is one a circle accepts: taken as it is.
            exact += 1;
            assert_eq!(d.end(), -s, "s = {s:e}: {d:?}");
        } else {
            cut += 1;
            assert_eq!(d.end(), -e + TAU, "s = {s:e}: {d:?}");
            assert!(d.end() < -s, "s = {s:e}: {d:?}");
            let gap =
                (reversed.evaluate(d.end()).unwrap() - original.evaluate(s).unwrap()).length();
            assert!(gap <= tol.linear(), "s = {s:e}: {gap:e}");
        }
        // Everywhere the negated parameter is in the domain, the point at -t
        // is the original's at t.
        for t in spaced(s, e, 9) {
            if d.check(-t).is_err() {
                assert_eq!(t, s, "s = {s:e}: only -s may fall outside");
                continue;
            }
            assert_point(
                reversed.evaluate(-t).unwrap(),
                {
                    let q = original.evaluate(t).unwrap();
                    [q.x, q.y, q.z]
                },
                1e-12,
                &format!("s = {s:e}, t = {t:e}"),
            );
        }
        if s == FOUND {
            assert!(d.end() < -s, "the found start is cut: {d:?}");
        }
    }
    // Both branches must be reached for the sweep to test anything.
    assert!(exact > 1000, "{exact}");
    assert!(cut > 0, "{cut}");
}
