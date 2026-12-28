//! Behavioural tests for `Curve::tangent` and `tangent_from`, including where
//! `C'` vanishes, at a corner, and at the edges of the stated rules:
//!
//! * order `k` vanishes when `|C^(k)| * L^k / k! <= tol.linear()`, with `L`
//!   the domain length (the comparison is `<=`);
//! * the first order that does not vanish gives the direction `s * C^(k)`,
//!   with `s = +1` for After and `s = (-1)^(k-1)` for Before;
//! * orders up to `K = 8` are looked at, fewer if the curve supports fewer.
//!
//! Every expected value is derived by hand in the comment beside it.

use numeric::Tolerance;
use rcad_geometry::{
    BoundingBox, Circle2, Curve, Curve2, Curve2Derivatives, CurveDerivatives, GeometryError, Line,
    Line2, ParameterRange, Point2, Point3, Side, Vector2, Vector3, Winding,
};

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn tol() -> Tolerance {
    Tolerance::new(1e-5, 1e-11).unwrap()
}

fn near3(a: Vector3, b: Vector3) -> bool {
    (a - b).length() <= 1e-12
}

fn near2(a: Vector2, b: Vector2) -> bool {
    (a.u - b.u).hypot(a.v - b.v) <= 1e-12
}

const BOTH: [Side; 2] = [Side::Before, Side::After];

/// `C(u) = sum_n coeffs[n] * u^n`, so that
/// `C^(k)(u) = sum_{n >= k} coeffs[n] * n! / (n-k)! * u^(n-k)`.
///
/// Supports derivative orders up to `max_order` and rejects more with
/// `UnsupportedDerivativeOrder`, like an implementor with a limited order.
#[derive(Clone)]
struct Poly {
    domain: ParameterRange,
    coeffs: Vec<[f64; 3]>,
    max_order: usize,
}

impl Poly {
    fn new(domain: ParameterRange, coeffs: Vec<[f64; 3]>, max_order: usize) -> Self {
        Self {
            domain,
            coeffs,
            max_order,
        }
    }

    /// The coefficients of the single term `scale * u^power` along x.
    fn monomial(domain: ParameterRange, power: usize, scale: f64, max_order: usize) -> Self {
        let mut coeffs = vec![[0.0; 3]; power + 1];
        coeffs[power][0] = scale;
        Self::new(domain, coeffs, max_order)
    }

    fn at(&self, u: f64, k: usize) -> [f64; 3] {
        let mut sum = [0.0; 3];
        for (n, c) in self.coeffs.iter().enumerate().skip(k) {
            // n! / (n-k)! = n (n-1) ... (n-k+1)
            let falling: f64 = (0..k).map(|i| (n - i) as f64).product();
            let weight = falling * u.powi((n - k) as i32);
            for axis in 0..3 {
                sum[axis] += c[axis] * weight;
            }
        }
        sum
    }

    fn check_order(&self, order: usize) -> Result<(), GeometryError> {
        if order > self.max_order {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: self.max_order,
            });
        }
        Ok(())
    }
}

impl Curve for Poly {
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn rcad_geometry::Curve + Send + Sync>, rcad_geometry::GeometryError>
    {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        let p = self.at(u, 0);
        Ok(Point3::new(p[0], p[1], p[2]))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        let point = self.evaluate(u)?;
        self.check_order(order)?;
        CurveDerivatives::from_fn(point, order, |k| {
            let d = self.at(u, k);
            Vector3::new(d[0], d[1], d[2])
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        // Not needed by these tests; any valid box over the domain will do
        // for a test-only shape, and the endpoints bound nothing useful, so
        // use a generous one.
        BoundingBox::from_corners(Point3::new(-1e6, -1e6, -1e6), Point3::new(1e6, 1e6, 1e6))
    }

    fn restricted(
        &self,
        _: rcad_geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, rcad_geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// The same polynomial as a curve in parameter space (x and y only).
struct Poly2(Poly);

impl Curve2 for Poly2 {
    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        self.0.domain
    }

    fn evaluate(&self, t: f64) -> Result<Point2, GeometryError> {
        self.0.domain.check(t)?;
        let p = self.0.at(t, 0);
        Ok(Point2::new(p[0], p[1]))
    }

    fn derivatives(&self, t: f64, order: usize) -> Result<Curve2Derivatives, GeometryError> {
        let point = self.evaluate(t)?;
        self.0.check_order(order)?;
        Curve2Derivatives::from_fn(point, order, |k| {
            let d = self.0.at(t, k);
            Vector2::new(d[0], d[1])
        })
    }

    fn restricted(
        &self,
        _: rcad_geometry::ParameterRange,
    ) -> Result<std::sync::Arc<dyn Curve2 + Send + Sync>, rcad_geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// On `[0, 2]`, `(u, 0, 0)` before `u = 1` and `(1, u - 1, 0)` from there on:
/// continuous, with a corner. C' is `(1, 0, 0)` before and `(0, 1, 0)` after;
/// every higher derivative is zero on both sides.
struct Corner;

impl Curve for Corner {
    fn moved(
        &self,
        _: &rcad_geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn rcad_geometry::Curve + Send + Sync>, rcad_geometry::GeometryError>
    {
        unimplemented!("not moved in this test")
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }

    fn domain(&self) -> ParameterRange {
        range(0.0, 2.0)
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain().check(u)?;
        Ok(if u < 1.0 {
            Point3::new(u, 0.0, 0.0)
        } else {
            Point3::new(1.0, u - 1.0, 0.0)
        })
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        // At the corner: After, except at the domain end, where it is Before.
        let side = if u == self.domain().end() {
            Side::Before
        } else {
            Side::After
        };
        self.derivatives_from(u, order, side)
    }

    fn derivatives_from(
        &self,
        u: f64,
        order: usize,
        side: Side,
    ) -> Result<CurveDerivatives, GeometryError> {
        let point = self.evaluate(u)?;
        let d = self.domain();
        if (side == Side::Before && u == d.start()) || (side == Side::After && u == d.end()) {
            return Err(GeometryError::SideOutOfDomain { parameter: u, side });
        }
        if order > 4 {
            return Err(GeometryError::UnsupportedDerivativeOrder {
                requested: order,
                max: 4,
            });
        }
        let after = u > 1.0 || (u == 1.0 && side == Side::After);
        CurveDerivatives::from_fn(point, order, |k| match (k, after) {
            (1, false) => Vector3::new(1.0, 0.0, 0.0),
            (1, true) => Vector3::new(0.0, 1.0, 0.0),
            _ => Vector3::ZERO,
        })
    }

    fn breaks(&self) -> Vec<f64> {
        vec![1.0]
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        BoundingBox::from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(1.0, 1.0, 0.0))
    }

    fn restricted(
        &self,
        _: rcad_geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, rcad_geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

// C = (u^2, u^3, 0), C' = (2u, 3u^2, 0), C'' = (2, 6u, 0).
// At 0: C' = 0 (order 1 vanishes), C'' = (2, 0, 0), and with L = 2 its weight
// |C''| L^2 / 2! = 2 * 4 / 2 = 4 > 1e-5, so k = 2 decides. After: s = +1, so
// (1, 0, 0). Before: s = (-1)^(2-1) = -1, so -(2, 0, 0) -> (-1, 0, 0): the
// curve arrives at the cusp travelling in -x (C'(-h) = (-2h, 3h^2)).
#[test]
fn tangent_through_zero_derivative_uses_one_sided_limit() {
    let c = Poly::new(
        range(-1.0, 1.0),
        vec![[0.0; 3], [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        16,
    );
    assert_eq!(
        c.tangent_from(0.0, Side::After, tol()),
        Ok(Vector3::new(1.0, 0.0, 0.0))
    );
    assert_eq!(
        c.tangent_from(0.0, Side::Before, tol()),
        Ok(Vector3::new(-1.0, 0.0, 0.0))
    );
    // `tangent` is After away from the ends.
    assert_eq!(c.tangent(0.0, tol()), Ok(Vector3::new(1.0, 0.0, 0.0)));
}

// C = (u^3, 0, 0): C' = 3u^2 and C'' = 6u vanish at 0, C''' = 6, weight
// 6 * 2^3 / 3! = 8 > 1e-5. After: s = +1; Before: s = (-1)^(3-1) = +1. Both
// give (1, 0, 0): the curve passes straight through, in +x on both sides.
#[test]
fn tangent_where_c_prime_vanishes_to_second_order() {
    let c = Poly::monomial(range(-1.0, 1.0), 3, 1.0, 16);
    for side in BOTH {
        assert_eq!(
            c.tangent_from(0.0, side, tol()),
            Ok(Vector3::new(1.0, 0.0, 0.0)),
            "{side:?}"
        );
    }
}

#[test]
fn tangent_equals_normalised_derivative_on_smooth_shapes() {
    let t = Tolerance::default();
    let frame = rcad_geometry::Frame::new(
        Point3::new(1.0, -2.0, 3.0),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        t,
    )
    .unwrap();
    let curves: Vec<Box<dyn Curve>> = vec![
        Box::new(
            Line::new(
                Point3::new(1.0, 2.0, 3.0),
                Vector3::new(1.0, -1.0, 0.5),
                range(-2.0, 5.0),
                t,
            )
            .unwrap(),
        ),
        Box::new(rcad_geometry::Circle::new(frame, 2.0, ParameterRange::FULL_TURN, t).unwrap()),
        Box::new(rcad_geometry::Circle::new(frame, 2.0, range(-1.0, 0.5), t).unwrap()),
        Box::new(
            rcad_geometry::Ellipse::new(frame, 3.0, 2.0, ParameterRange::FULL_TURN, t).unwrap(),
        ),
        Box::new(rcad_geometry::Ellipse::new(frame, 3.0, 2.0, range(-1.0, 0.5), t).unwrap()),
    ];
    for c in curves {
        let d = c.domain();
        for i in 0..=16 {
            let u = (d.start() + d.length() * f64::from(i) / 16.0).clamp(d.start(), d.end());
            let expected = c
                .derivatives(u, 1)
                .unwrap()
                .get(1)
                .unwrap()
                .normalized()
                .unwrap();
            assert!(near3(c.tangent(u, t).unwrap(), expected), "tangent u={u}");
            // Where C' does not vanish, k = 1 decides and s = (-1)^0 = +1 on
            // both sides, so each side that exists gives the same vector.
            if u < d.end() {
                assert!(
                    near3(c.tangent_from(u, Side::After, t).unwrap(), expected),
                    "after u={u}"
                );
            }
            if u > d.start() {
                assert!(
                    near3(c.tangent_from(u, Side::Before, t).unwrap(), expected),
                    "before u={u}"
                );
            }
        }
    }
}

// C = (e u, 0, 0) on [0, 1]: L = 1, so order 1 has weight |C'| * 1^1 / 1! = e,
// and every higher derivative is zero. The comparison is `<=`: e = tol
// vanishes, so no direction exists; e just above gives (1, 0, 0). Every
// product here is exact (L = 1, 1! = 1).
#[test]
fn tangent_boundary_on_the_zero_test() {
    let linear: f64 = 1e-5;
    for (e, defined) in [
        (linear.next_down(), false),
        (linear, false),
        (linear.next_up(), true),
    ] {
        let c = Poly::monomial(range(0.0, 1.0), 1, e, 16);
        for side in BOTH {
            let expected = if defined {
                Ok(Vector3::new(1.0, 0.0, 0.0))
            } else {
                Err(GeometryError::UndefinedTangent { parameter: 0.5 })
            };
            assert_eq!(
                c.tangent_from(0.5, side, tol()),
                expected,
                "e={e:e} {side:?}"
            );
        }
        assert_eq!(
            c.tangent(0.5, tol()).is_ok(),
            defined,
            "e={e:e} (default side)"
        );
    }
}

// The weight includes L^k / k!. C = (e u^2 / 2, 0, 0) on [0, 2]: at u = 0,
// C' = e u = 0 vanishes, C'' = e, L = 2, so the weight is
// e * 2^2 / 2! = 2e. With e = 1e-5 / 2 (exactly half the float 1e-5, since
// halving is exact) 2e = 1e-5 exactly: at the threshold, so it vanishes.
// One float above e it does not, and the direction is +x.
#[test]
fn tangent_boundary_on_the_zero_test_at_second_order() {
    let linear: f64 = 1e-5;
    let half = linear / 2.0;
    for (e, defined) in [
        (half.next_down(), false),
        (half, false),
        (half.next_up(), true),
    ] {
        // coefficient of u^2 is e / 2 (exact), so C'' = 2 * (e / 2) = e.
        let c = Poly::monomial(range(0.0, 2.0), 2, e / 2.0, 16);
        let expected = if defined {
            Ok(Vector3::new(1.0, 0.0, 0.0))
        } else {
            Err(GeometryError::UndefinedTangent { parameter: 0.0 })
        };
        assert_eq!(c.tangent_from(0.0, Side::After, tol()), expected, "e={e:e}");
    }
}

#[test]
fn all_zero_derivatives_give_undefined_tangent() {
    // A constant curve: every derivative of every order is zero.
    let c = Poly::new(range(0.0, 1.0), vec![[1.0, 2.0, 3.0]], 16);
    for side in BOTH {
        assert_eq!(
            c.tangent_from(0.5, side, tol()),
            Err(GeometryError::UndefinedTangent { parameter: 0.5 })
        );
    }
    assert_eq!(
        c.tangent(0.5, tol()),
        Err(GeometryError::UndefinedTangent { parameter: 0.5 })
    );
    // At the ends the sides that exist still fail the same way, and `tangent`
    // uses the side that exists there.
    assert_eq!(
        c.tangent(0.0, tol()),
        Err(GeometryError::UndefinedTangent { parameter: 0.0 })
    );
    assert_eq!(
        c.tangent(1.0, tol()),
        Err(GeometryError::UndefinedTangent { parameter: 1.0 })
    );
}

#[test]
fn tangent_from_checks_the_domain_and_the_side_first() {
    let c = Poly::monomial(range(0.0, 1.0), 1, 1.0, 16);
    assert!(matches!(
        c.tangent_from(1.0f64.next_up(), Side::Before, tol()),
        Err(GeometryError::ParameterOutOfDomain { .. })
    ));
    assert_eq!(
        c.tangent_from(0.0, Side::Before, tol()),
        Err(GeometryError::SideOutOfDomain {
            parameter: 0.0,
            side: Side::Before
        })
    );
    assert_eq!(
        c.tangent_from(1.0, Side::After, tol()),
        Err(GeometryError::SideOutOfDomain {
            parameter: 1.0,
            side: Side::After
        })
    );
    // `tangent` picks the side that exists at each end.
    assert_eq!(c.tangent(0.0, tol()), Ok(Vector3::new(1.0, 0.0, 0.0)));
    assert_eq!(c.tangent(1.0, tol()), Ok(Vector3::new(1.0, 0.0, 0.0)));
}

// The search asks for order K = 8 and retries with a smaller order when the
// implementor refuses, so a limited implementor still gets as far as it can.
#[test]
fn tangent_stops_at_the_implementors_maximum_order() {
    let dom = range(-1.0, 1.0);
    // Only orders 1..=2 are available; C = (u^2, 0, 0) has C'' = 2 at 0.
    let c = Poly::monomial(dom, 2, 1.0, 2);
    assert_eq!(
        c.tangent_from(0.0, Side::After, tol()),
        Ok(Vector3::new(1.0, 0.0, 0.0))
    );
    // Before: s = (-1)^(2-1) = -1.
    assert_eq!(
        c.tangent_from(0.0, Side::Before, tol()),
        Ok(Vector3::new(-1.0, 0.0, 0.0))
    );

    // Only order 1: a non-vanishing C' is enough...
    let line = Poly::monomial(dom, 1, 1.0, 1);
    assert_eq!(
        line.tangent_from(0.0, Side::After, tol()),
        Ok(Vector3::new(1.0, 0.0, 0.0))
    );
    // ...but where it vanishes nothing is left to look at, and the answer is
    // an undefined tangent, not an unsupported-order error.
    let flat = Poly::monomial(dom, 2, 1.0, 1);
    assert_eq!(
        flat.tangent_from(0.0, Side::After, tol()),
        Err(GeometryError::UndefinedTangent { parameter: 0.0 })
    );

    // C = (u^4, 0, 0) needs order 4 (C'''' = 24; weight 24 * 2^4 / 4! = 16).
    // An implementor stopping at 3 cannot see it.
    let quartic_limited = Poly::monomial(dom, 4, 1.0, 3);
    assert_eq!(
        quartic_limited.tangent_from(0.0, Side::After, tol()),
        Err(GeometryError::UndefinedTangent { parameter: 0.0 })
    );
    // One that gives order 5 sees it. After: +x. Before: s = (-1)^(4-1) = -1.
    let quartic = Poly::monomial(dom, 4, 1.0, 5);
    assert_eq!(
        quartic.tangent_from(0.0, Side::After, tol()),
        Ok(Vector3::new(1.0, 0.0, 0.0))
    );
    assert_eq!(
        quartic.tangent_from(0.0, Side::Before, tol()),
        Ok(Vector3::new(-1.0, 0.0, 0.0))
    );
}

// Even a curve that supports every order is only searched up to K = 8.
// u^8 at 0 first has a non-zero derivative at k = 8 (8! = 40320; weight
// 40320 * 2^8 / 8! = 256 > 1e-5), found. After: +x; Before: s = (-1)^7 = -1.
// u^9 first does at k = 9, past K, so the tangent is undefined.
#[test]
fn tangent_search_reaches_order_eight_and_no_further() {
    let dom = range(-1.0, 1.0);
    let eighth = Poly::monomial(dom, 8, 1.0, 16);
    assert_eq!(
        eighth.tangent_from(0.0, Side::After, tol()),
        Ok(Vector3::new(1.0, 0.0, 0.0))
    );
    assert_eq!(
        eighth.tangent_from(0.0, Side::Before, tol()),
        Ok(Vector3::new(-1.0, 0.0, 0.0))
    );
    let ninth = Poly::monomial(dom, 9, 1.0, 16);
    for side in BOTH {
        assert_eq!(
            ninth.tangent_from(0.0, side, tol()),
            Err(GeometryError::UndefinedTangent { parameter: 0.0 }),
            "{side:?}"
        );
    }
}

// At the corner on [0, 2]: After is (0, 1, 0), Before is (1, 0, 0), and
// `tangent` is After except at the domain end, where it is Before.
#[test]
fn tangent_at_a_break_is_after_except_at_the_domain_end() {
    let c: &dyn Curve = &Corner;
    assert_eq!(
        c.tangent_from(1.0, Side::After, tol()),
        Ok(Vector3::new(0.0, 1.0, 0.0))
    );
    assert_eq!(
        c.tangent_from(1.0, Side::Before, tol()),
        Ok(Vector3::new(1.0, 0.0, 0.0))
    );
    assert_eq!(c.tangent(1.0, tol()), Ok(Vector3::new(0.0, 1.0, 0.0)));
    // Start: After, the branch (u, 0, 0).
    assert_eq!(c.tangent(0.0, tol()), Ok(Vector3::new(1.0, 0.0, 0.0)));
    // End: Before, the branch (1, u - 1, 0).
    assert_eq!(c.tangent(2.0, tol()), Ok(Vector3::new(0.0, 1.0, 0.0)));
}

#[test]
fn curve2_tangent_matches_curve() {
    // The cusp again, as a curve in parameter space: same answers in (u, v).
    let coeffs = vec![[0.0; 3], [0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
    let c3 = Poly::new(range(-1.0, 1.0), coeffs.clone(), 16);
    let c2 = Poly2(Poly::new(range(-1.0, 1.0), coeffs, 16));
    for side in BOTH {
        let a = c3.tangent_from(0.0, side, tol()).unwrap();
        let b = c2.tangent_from(0.0, side, tol()).unwrap();
        assert_eq!((a.x, a.y), (b.u, b.v), "{side:?}");
    }
    assert_eq!(
        c2.tangent_from(0.0, Side::After, tol()),
        Ok(Vector2::new(1.0, 0.0))
    );
    assert_eq!(
        c2.tangent_from(0.0, Side::Before, tol()),
        Ok(Vector2::new(-1.0, 0.0))
    );
    assert_eq!(c2.tangent(0.0, tol()), Ok(Vector2::new(1.0, 0.0)));
    // The ends use the side that exists.
    assert!(c2.tangent(-1.0, tol()).is_ok());
    assert!(c2.tangent(1.0, tol()).is_ok());

    // The vanishing boundary is the same: C = (e t, 0) on [0, 1].
    for (e, defined) in [(1e-5, false), (1e-5f64.next_up(), true)] {
        let c = Poly2(Poly::monomial(range(0.0, 1.0), 1, e, 16));
        let expected = if defined {
            Ok(Vector2::new(1.0, 0.0))
        } else {
            Err(GeometryError::UndefinedTangent { parameter: 0.5 })
        };
        assert_eq!(c.tangent_from(0.5, Side::After, tol()), expected, "e={e:e}");
    }

    // The constant curve has no tangent.
    let constant = Poly2(Poly::new(range(0.0, 1.0), vec![[1.0, 2.0, 0.0]], 16));
    assert_eq!(
        constant.tangent(0.5, tol()),
        Err(GeometryError::UndefinedTangent { parameter: 0.5 })
    );

    // Unsupported orders retry downwards here too.
    let limited = Poly2(Poly::monomial(range(-1.0, 1.0), 2, 1.0, 2));
    assert_eq!(
        limited.tangent_from(0.0, Side::Before, tol()),
        Ok(Vector2::new(-1.0, 0.0))
    );
}

#[test]
fn curve2_tangent_equals_normalised_derivative_on_smooth_shapes() {
    // Line2 with velocity (3, 4): C' = (3, 4), tangent (3/5, 4/5).
    let line = Line2::new(
        Point2::new(0.5, 1.0),
        Vector2::new(3.0, 4.0),
        range(0.0, 2.0),
    )
    .unwrap();
    for t in [0.0, 0.5, 1.0, 2.0] {
        assert!(
            near2(line.tangent(t, tol()).unwrap(), Vector2::new(0.6, 0.8)),
            "t={t}"
        );
    }
    // Clockwise circle of radius 2 starting at (2, 0): the quarter vector is
    // (start.v, -start.u) = (0, -2), so p'(t) = -start sin t + quarter cos t
    // = (-2 sin t, -2 cos t). At t = 0 that is (0, -2): tangent (0, -1).
    // At t = pi/2 it is (-2, 0): tangent (-1, 0).
    let circle = Circle2::new(
        Point2::new(1.0, 1.0),
        Vector2::new(2.0, 0.0),
        Winding::Clockwise,
        ParameterRange::FULL_TURN,
    )
    .unwrap();
    assert!(near2(
        circle.tangent(0.0, tol()).unwrap(),
        Vector2::new(0.0, -1.0)
    ));
    assert!(near2(
        circle.tangent(std::f64::consts::FRAC_PI_2, tol()).unwrap(),
        Vector2::new(-1.0, 0.0)
    ));
}
