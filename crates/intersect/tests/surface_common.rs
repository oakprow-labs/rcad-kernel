//! What the tests of `intersect_surfaces` share: running it, checking what it
//! gives, and seeded random placements.

use crate::fixtures::{frame, tol};
use crate::support::{CheckOptions, check_intersection};
use geometry::{Point3, RigidTransform, Surface, Vector3};
use numeric::Tolerance;
use rcad_intersect::{IntersectionCurve, SurfaceIntersection, intersect_surfaces};

/// The result for the two surfaces at the given tolerance.
pub fn solve(first: &dyn Surface, second: &dyn Surface, t: Tolerance) -> SurfaceIntersection {
    intersect_surfaces(first, second, t).unwrap()
}

/// The result at the default tolerance, passed by the checker.
pub fn checked(first: &dyn Surface, second: &dyn Surface) -> SurfaceIntersection {
    let result = solve(first, second, tol());
    check_intersection(first, second, &result, tol(), &CheckOptions::default());
    result
}

pub fn ends(curve: &IntersectionCurve) -> [Point3; 2] {
    let domain = curve.curve.domain();
    [domain.start(), domain.end()].map(|t| curve.curve.evaluate(t).unwrap())
}

/// Each curve of the result is a line with these ends, in either direction,
/// and there are no others.
pub fn expect_lines(result: &SurfaceIntersection, lines: &[[[f64; 3]; 2]]) {
    let expected: Vec<[Point3; 2]> = lines
        .iter()
        .map(|l| l.map(|p| Point3::new(p[0], p[1], p[2])))
        .collect();
    assert!(result.points().is_empty(), "{result:?}");
    assert_same_ends(&all_ends(result), &expected, 1e-9);
}

pub fn all_ends(result: &SurfaceIntersection) -> Vec<[Point3; 2]> {
    result.curves().iter().map(ends).collect()
}

/// The two lists hold the same segments, to within `within`.
pub fn assert_same_ends(found: &[[Point3; 2]], expected: &[[Point3; 2]], within: f64) {
    assert_eq!(found.len(), expected.len(), "{found:?} != {expected:?}");
    let near = |a: Point3, b: Point3| (a - b).length() <= within;
    for [a, b] in expected {
        let matched = found
            .iter()
            .any(|[c, d]| (near(*a, *c) && near(*b, *d)) || (near(*a, *d) && near(*b, *c)));
        assert!(matched, "{a:?} {b:?} not among {found:?}");
    }
}

/// A small seeded generator (xorshift64*).
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Self(seed.max(1))
    }

    /// In `[from, to)`.
    pub fn between(&mut self, from: f64, to: f64) -> f64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        let bits = self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 11;
        from + (to - from) * (bits as f64 / (1_u64 << 53) as f64)
    }

    pub fn direction(&mut self) -> Vector3 {
        loop {
            let v = Vector3::new(
                self.between(-1.0, 1.0),
                self.between(-1.0, 1.0),
                self.between(-1.0, 1.0),
            );
            if (0.1..1.0).contains(&v.length()) {
                return v.normalized().unwrap();
            }
        }
    }

    /// A motion that turns any way and shifts up to 10 m along each axis.
    pub fn motion(&mut self) -> RigidTransform {
        let z = self.direction();
        let x = z.cross(self.direction()).normalized().unwrap();
        let o = [(); 3].map(|()| self.between(-1e4, 1e4));
        RigidTransform::new(frame(o, [z.x, z.y, z.z], [x.x, x.y, x.z]))
    }
}
