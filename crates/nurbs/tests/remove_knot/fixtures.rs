//! Curves to remove knots from, and the change measured without the crate.

use geometry::{Point2, Point3};
use rcad_nurbs::{KnotRemoval, KnotVector, NurbsCurve, NurbsCurve2};

/// Nothing came out.
pub const NONE: KnotRemoval = KnotRemoval {
    removed: 0,
    bound: 0.0,
};

pub struct Random(pub u64);

impl Random {
    pub fn between(&mut self, lo: f64, hi: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        lo + (hi - lo) * ((self.0 >> 11) as f64 / (1u64 << 53) as f64)
    }
}

pub fn curve(degree: usize, knots: &[f64], points: &[[f64; 3]], weights: &[f64]) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        points
            .iter()
            .map(|&[x, y, z]| Point3::new(x, y, z))
            .collect(),
        weights.to_vec(),
    )
    .unwrap()
}

pub fn curve2(degree: usize, knots: &[f64], points: &[[f64; 2]], weights: &[f64]) -> NurbsCurve2 {
    NurbsCurve2::new(
        KnotVector::new(degree, knots.to_vec()).unwrap(),
        points.iter().map(|&[u, v]| Point2::new(u, v)).collect(),
        weights.to_vec(),
    )
    .unwrap()
}

pub fn coords(c: &NurbsCurve) -> Vec<[f64; 3]> {
    c.control_points().iter().map(|p| [p.x, p.y, p.z]).collect()
}

/// A curve with three interior knots, the first of them double if `double`
/// and the degree allows, control points in `[-1, 1]` and weights in
/// `[lo, hi]`.
pub fn random_curve(r: &mut Random, degree: usize, double: bool, [lo, hi]: [f64; 2]) -> NurbsCurve {
    let mut t = 0.0;
    let mut knots = vec![t; degree + 1];
    for i in 0..3 {
        t += r.between(0.3, 1.3);
        let copies = if i == 0 && double && degree >= 2 {
            2
        } else {
            1
        };
        knots.extend(vec![t; copies]);
    }
    t += r.between(0.3, 1.3);
    knots.extend(vec![t; degree + 1]);
    let n = knots.len() - degree - 1;
    let points: Vec<_> = (0..n)
        .map(|_| [(); 3].map(|()| r.between(-1.0, 1.0)))
        .collect();
    let weights: Vec<_> = (0..n).map(|_| r.between(lo, hi)).collect();
    curve(degree, &knots, &points, &weights)
}

/// The distinct interior knots with their multiplicities.
pub fn interior(c: &NurbsCurve) -> Vec<(f64, usize)> {
    let p = c.degree();
    let k = c.knots().as_slice();
    let mut inside = k[p + 1..k.len() - p - 1].to_vec();
    inside.dedup();
    inside
        .iter()
        .map(|&u| (u, k.iter().filter(|&&x| x == u).count()))
        .collect()
}

/// `N[i, p](t)` by the recursive definition, with 0/0 taken as 0 and the last
/// non-empty span closed at the end of the domain.
fn basis(k: &[f64], i: usize, p: usize, t: f64) -> f64 {
    if p == 0 {
        let last = k[k.len() - 1];
        let inside = k[i] <= t && t < k[i + 1];
        let at_end = t == last && k[i] < k[i + 1] && k[i + 1] == last;
        return if inside || at_end { 1.0 } else { 0.0 };
    }
    let mut sum = 0.0;
    if k[i] <= t && t <= k[i + p] && k[i + p] > k[i] {
        sum += (t - k[i]) / (k[i + p] - k[i]) * basis(k, i, p - 1, t);
    }
    if k[i + 1] <= t && t <= k[i + p + 1] && k[i + p + 1] > k[i + 1] {
        sum += (k[i + p + 1] - t) / (k[i + p + 1] - k[i + 1]) * basis(k, i + 1, p - 1, t);
    }
    sum
}

fn value(c: &NurbsCurve, t: f64) -> [f64; 3] {
    let (mut a, mut w) = ([0.0; 3], 0.0);
    for (j, (p, weight)) in coords(c).iter().zip(c.weights()).enumerate() {
        let b = basis(c.knots().as_slice(), j, c.degree(), t) * weight;
        w += b;
        for k in 0..3 {
            a[k] += b * p[k];
        }
    }
    a.map(|x| x / w)
}

/// The largest distance between the curves at one parameter, over 500 even
/// steps and every knot of either curve.
pub fn change(a: &NurbsCurve, b: &NurbsCurve) -> f64 {
    let (lo, hi) = (a.domain().start(), a.domain().end());
    assert_eq!(a.domain(), b.domain());
    (0..=500)
        .map(|i| lo + (hi - lo) * f64::from(i) / 500.0)
        .chain(a.knots().as_slice().iter().copied())
        .chain(b.knots().as_slice().iter().copied())
        .map(|t| {
            let (p, q) = (value(a, t), value(b, t));
            (p[0] - q[0]).hypot(p[1] - q[1]).hypot(p[2] - q[2])
        })
        .fold(0.0, f64::max)
}

/// The bound is `expected`, or a little more for rounding. `expected` is near
/// 1, and so is the curve's size.
#[track_caller]
pub fn assert_bound(bound: f64, expected: f64) {
    assert!(
        (expected..=expected + 2e-12).contains(&bound),
        "{bound} is not {expected}"
    );
}

/// The control points of `a` are those of `b`, to within `within`, and its
/// weights, relative to their size.
#[track_caller]
pub fn assert_near(a: &NurbsCurve, b: &NurbsCurve, within: f64) {
    assert_eq!(a.knots(), b.knots());
    for (p, q) in coords(a).iter().zip(coords(b)) {
        for k in 0..3 {
            assert!((p[k] - q[k]).abs() <= within, "{p:?} is not {q:?}");
        }
    }
    for (v, w) in a.weights().iter().zip(b.weights()) {
        assert!((v - w).abs() <= within * w, "weight {v} is not {w}");
    }
}
