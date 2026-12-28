//! Behavioural tests for break lists and one-sided derivatives, on the smooth
//! shapes (which have no breaks) and on a test-only piecewise curve.

use numeric::Tolerance;
use rcad_geometry::{
    BoundingBox, Circle, Circle2, Curve, Curve2, Cylinder, Ellipse, Ellipse2, Frame, GeometryError,
    Line, Line2, MAX_DERIVATIVE_ORDER, ParameterRange, Plane, Point2, Point3, Side, Surface,
    Vector2, Vector3, Winding,
};

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn frame() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 3.0),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        Tolerance::default(),
    )
    .unwrap()
}

fn curves() -> Vec<Box<dyn Curve>> {
    let t = Tolerance::default();
    vec![
        Box::new(
            Line::new(
                Point3::new(1.0, 2.0, 3.0),
                Vector3::new(1.0, -1.0, 0.5),
                range(-2.0, 5.0),
                t,
            )
            .unwrap(),
        ),
        Box::new(Circle::new(frame(), 2.0, ParameterRange::FULL_TURN, t).unwrap()),
        Box::new(Circle::new(frame(), 2.0, range(-1.0, 0.5), t).unwrap()),
        Box::new(Ellipse::new(frame(), 3.0, 2.0, ParameterRange::FULL_TURN, t).unwrap()),
        Box::new(Ellipse::new(frame(), 3.0, 2.0, range(-1.0, 0.5), t).unwrap()),
    ]
}

fn curves2() -> Vec<Box<dyn Curve2>> {
    vec![
        Box::new(
            Line2::new(
                Point2::new(0.5, 1.0),
                Vector2::new(2.0, -3.0),
                range(-1.0, 4.0),
            )
            .unwrap(),
        ),
        Box::new(
            Circle2::new(
                Point2::new(1.0, 1.0),
                Vector2::new(2.0, 0.0),
                Winding::Clockwise,
                ParameterRange::FULL_TURN,
            )
            .unwrap(),
        ),
        Box::new(
            Ellipse2::new(
                Point2::new(1.0, 1.0),
                Vector2::new(2.0, 0.5),
                Vector2::new(-0.5, 1.5),
                ParameterRange::FULL_TURN,
                Tolerance::default(),
            )
            .unwrap(),
        ),
    ]
}

fn surfaces() -> Vec<Box<dyn Surface>> {
    let t = Tolerance::default();
    vec![
        Box::new(Plane::new(frame(), range(-4.0, 9.0), range(0.0, 3.0), t).unwrap()),
        Box::new(
            Cylinder::new(frame(), 2.0, ParameterRange::FULL_TURN, range(-1.0, 5.0), t).unwrap(),
        ),
    ]
}

/// 33 parameters from the start to the end of `domain`, both exact.
fn samples(domain: ParameterRange, count: usize) -> Vec<f64> {
    let (a, b) = (domain.start(), domain.end());
    (0..count)
        .map(|i| match i {
            0 => a,
            i if i == count - 1 => b,
            i => (a + (b - a) * (i as f64) / ((count - 1) as f64)).clamp(a, b),
        })
        .collect()
}

/// The sides from which `u` can be approached within `domain`: After unless at
/// the end (`u < end`), Before unless at the start (`u > start`).
fn legal_sides(domain: ParameterRange, u: f64) -> Vec<Side> {
    let mut sides = Vec::new();
    if u < domain.end() {
        sides.push(Side::After);
    }
    if u > domain.start() {
        sides.push(Side::Before);
    }
    sides
}

#[test]
fn smooth_shapes_have_an_empty_break_list() {
    for c in curves() {
        assert_eq!(c.breaks(), Vec::<f64>::new());
    }
    for c in curves2() {
        assert_eq!(c.breaks(), Vec::<f64>::new());
    }
    for s in surfaces() {
        assert_eq!(s.u_breaks(), Vec::<f64>::new());
        assert_eq!(s.v_breaks(), Vec::<f64>::new());
    }
    // Also on the concrete types, not only through `dyn`.
    let t = Tolerance::default();
    let circle = Circle::new(frame(), 2.0, ParameterRange::FULL_TURN, t).unwrap();
    assert!(circle.breaks().is_empty());
    let plane = Plane::new(frame(), range(0.0, 1.0), range(0.0, 1.0), t).unwrap();
    assert!(plane.u_breaks().is_empty() && plane.v_breaks().is_empty());
}

#[test]
fn one_sided_derivatives_equal_two_sided_on_smooth_shapes() {
    for c in curves() {
        for u in samples(c.domain(), 33) {
            for order in 0..=3 {
                let two_sided = c.derivatives(u, order).unwrap();
                for side in legal_sides(c.domain(), u) {
                    // `PartialEq` on the derivatives compares every f64 with
                    // `==`, which for finite values is bit equality up to the
                    // sign of zero; a smooth shape returns the same code path.
                    assert_eq!(
                        c.derivatives_from(u, order, side).unwrap(),
                        two_sided,
                        "curve u={u} order={order} {side:?}"
                    );
                }
            }
        }
    }
    for c in curves2() {
        for t in samples(c.domain(), 33) {
            for order in 0..=3 {
                let two_sided = c.derivatives(t, order).unwrap();
                for side in legal_sides(c.domain(), t) {
                    assert_eq!(
                        c.derivatives_from(t, order, side).unwrap(),
                        two_sided,
                        "curve2 t={t} order={order} {side:?}"
                    );
                }
            }
        }
    }
    for s in surfaces() {
        for u in samples(s.u_domain(), 9) {
            for v in samples(s.v_domain(), 9) {
                for order in 0..=3 {
                    let two_sided = s.derivatives(u, v, order).unwrap();
                    for us in legal_sides(s.u_domain(), u) {
                        for vs in legal_sides(s.v_domain(), v) {
                            assert_eq!(
                                s.derivatives_from(u, v, order, us, vs).unwrap(),
                                two_sided,
                                "surface ({u}, {v}) order={order} {us:?} {vs:?}"
                            );
                        }
                    }
                }
            }
        }
    }
}

// After at the end of the domain, or Before at the start, would need values
// outside it.
#[test]
fn side_leaving_the_domain_is_an_error() {
    for c in curves() {
        let d = c.domain();
        assert_eq!(
            c.derivatives_from(d.start(), 1, Side::Before),
            Err(GeometryError::SideOutOfDomain {
                parameter: d.start(),
                side: Side::Before
            })
        );
        assert_eq!(
            c.derivatives_from(d.end(), 1, Side::After),
            Err(GeometryError::SideOutOfDomain {
                parameter: d.end(),
                side: Side::After
            })
        );
        // The sides that stay inside are fine, at the very ends.
        assert!(c.derivatives_from(d.start(), 1, Side::After).is_ok());
        assert!(c.derivatives_from(d.end(), 1, Side::Before).is_ok());
    }
    for c in curves2() {
        let d = c.domain();
        assert_eq!(
            c.derivatives_from(d.start(), 1, Side::Before),
            Err(GeometryError::SideOutOfDomain {
                parameter: d.start(),
                side: Side::Before
            })
        );
        assert_eq!(
            c.derivatives_from(d.end(), 1, Side::After),
            Err(GeometryError::SideOutOfDomain {
                parameter: d.end(),
                side: Side::After
            })
        );
        assert!(c.derivatives_from(d.start(), 1, Side::After).is_ok());
        assert!(c.derivatives_from(d.end(), 1, Side::Before).is_ok());
    }
    for s in surfaces() {
        let (ud, vd) = (s.u_domain(), s.v_domain());
        let (um, vm) = (
            ud.start() + 0.25 * ud.length(),
            vd.start() + 0.5 * vd.length(),
        );
        // One axis at a time: the error names that axis's parameter.
        assert_eq!(
            s.derivatives_from(ud.start(), vm, 1, Side::Before, Side::After),
            Err(GeometryError::SideOutOfDomain {
                parameter: ud.start(),
                side: Side::Before
            })
        );
        assert_eq!(
            s.derivatives_from(ud.end(), vm, 1, Side::After, Side::After),
            Err(GeometryError::SideOutOfDomain {
                parameter: ud.end(),
                side: Side::After
            })
        );
        assert_eq!(
            s.derivatives_from(um, vd.start(), 1, Side::After, Side::Before),
            Err(GeometryError::SideOutOfDomain {
                parameter: vd.start(),
                side: Side::Before
            })
        );
        assert_eq!(
            s.derivatives_from(um, vd.end(), 1, Side::After, Side::After),
            Err(GeometryError::SideOutOfDomain {
                parameter: vd.end(),
                side: Side::After
            })
        );
        assert!(
            s.derivatives_from(ud.start(), vd.start(), 1, Side::After, Side::After)
                .is_ok()
        );
        assert!(
            s.derivatives_from(ud.end(), vd.end(), 1, Side::Before, Side::Before)
                .is_ok()
        );
    }
}

#[test]
fn one_sided_derivatives_reject_outside_domain_and_absurd_order() {
    for c in curves() {
        let d = c.domain();
        for u in [d.start().next_down(), d.end().next_up(), f64::NAN] {
            for side in [Side::Before, Side::After] {
                // The domain check comes before the side check.
                assert!(
                    matches!(
                        c.derivatives_from(u, 1, side),
                        Err(GeometryError::ParameterOutOfDomain { .. })
                    ),
                    "u={u} {side:?}"
                );
            }
        }
        for order in [MAX_DERIVATIVE_ORDER + 1, usize::MAX] {
            assert_eq!(
                c.derivatives_from(d.start() + 0.5 * d.length(), order, Side::After),
                Err(GeometryError::UnsupportedDerivativeOrder {
                    requested: order,
                    max: MAX_DERIVATIVE_ORDER
                })
            );
        }
    }
    for c in curves2() {
        let d = c.domain();
        for t in [d.start().next_down(), d.end().next_up(), f64::NAN] {
            for side in [Side::Before, Side::After] {
                assert!(
                    matches!(
                        c.derivatives_from(t, 1, side),
                        Err(GeometryError::ParameterOutOfDomain { .. })
                    ),
                    "t={t} {side:?}"
                );
            }
        }
        for order in [MAX_DERIVATIVE_ORDER + 1, usize::MAX] {
            assert_eq!(
                c.derivatives_from(d.start() + 0.5 * d.length(), order, Side::After),
                Err(GeometryError::UnsupportedDerivativeOrder {
                    requested: order,
                    max: MAX_DERIVATIVE_ORDER
                })
            );
        }
    }
    for s in surfaces() {
        let (ud, vd) = (s.u_domain(), s.v_domain());
        let (um, vm) = (
            ud.start() + 0.5 * ud.length(),
            vd.start() + 0.5 * vd.length(),
        );
        for (u, v) in [
            (ud.start().next_down(), vm),
            (ud.end().next_up(), vm),
            (um, vd.start().next_down()),
            (um, vd.end().next_up()),
            (f64::NAN, vm),
            (um, f64::NAN),
        ] {
            assert!(
                matches!(
                    s.derivatives_from(u, v, 1, Side::After, Side::Before),
                    Err(GeometryError::ParameterOutOfDomain { .. })
                ),
                "({u}, {v})"
            );
        }
        for order in [MAX_DERIVATIVE_ORDER + 1, usize::MAX] {
            assert_eq!(
                s.derivatives_from(um, vm, order, Side::After, Side::After),
                Err(GeometryError::UnsupportedDerivativeOrder {
                    requested: order,
                    max: MAX_DERIVATIVE_ORDER
                })
            );
        }
    }
}

/// Jump in the third derivative at the knot.
const J: f64 = 1000.0;

/// On `[0, 2]`: `x = u`, `z = 0`, and `y = 0` for `u < 1`, `y = J (u-1)^3 / 6`
/// for `u >= 1`. Position, C' and C'' are continuous at `u = 1` (the `y` terms
/// `J (u-1)^2 / 2` and `J (u-1)` are both 0 there), but C''' jumps from 0 to
/// `J`.
///
/// For `u > 1`:
/// C' = (1, J (u-1)^2 / 2, 0), C'' = (0, J (u-1), 0), C''' = (0, J, 0).
/// C'''' and above are 0. Supports orders up to 4.
struct Kinked;

impl Kinked {
    /// The derivative of order `k >= 1` on the branch `after` (u >= 1) or
    /// before (u < 1), at `u`.
    fn vector(u: f64, k: usize, after: bool) -> Vector3 {
        let s = u - 1.0;
        let y = match (after, k) {
            (false, 1) => return Vector3::new(1.0, 0.0, 0.0),
            (false, _) => 0.0,
            (true, 1) => return Vector3::new(1.0, J * s * s / 2.0, 0.0),
            (true, 2) => J * s,
            (true, 3) => J,
            (true, _) => 0.0,
        };
        Vector3::new(0.0, y, 0.0)
    }
}

impl Curve for Kinked {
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
        let y = if u >= 1.0 {
            J * (u - 1.0).powi(3) / 6.0
        } else {
            0.0
        };
        Ok(Point3::new(u, y, 0.0))
    }

    fn derivatives(
        &self,
        u: f64,
        order: usize,
    ) -> Result<rcad_geometry::CurveDerivatives, GeometryError> {
        // At a break: After, except at the domain end, where it is Before.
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
    ) -> Result<rcad_geometry::CurveDerivatives, GeometryError> {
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
        // The branch is the one the chosen side lies on: At the knot, After
        // is the cubic branch and Before the zero branch.
        let after = u > 1.0 || (u == 1.0 && side == Side::After);
        rcad_geometry::CurveDerivatives::from_fn(point, order, |k| Self::vector(u, k, after))
    }

    fn breaks(&self) -> Vec<f64> {
        vec![1.0]
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        // y peaks at u = 2: J / 6.
        BoundingBox::from_corners(Point3::new(0.0, 0.0, 0.0), Point3::new(2.0, J / 6.0, 0.0))
    }

    fn restricted(
        &self,
        _: rcad_geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, rcad_geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

#[test]
fn piecewise_curve_reports_its_break() {
    assert_eq!(Kinked.breaks(), vec![1.0]);
    let dynamic: &dyn Curve = &Kinked;
    assert_eq!(dynamic.breaks(), vec![1.0]);
    // Strictly interior.
    let d = dynamic.domain();
    assert!(
        dynamic
            .breaks()
            .iter()
            .all(|b| *b > d.start() && *b < d.end())
    );
}

#[test]
fn piecewise_curve_sides_differ_at_the_break() {
    let c: &dyn Curve = &Kinked;
    let before = c.derivatives_from(1.0, 4, Side::Before).unwrap();
    let after = c.derivatives_from(1.0, 4, Side::After).unwrap();

    // The shape is continuous: same point.
    assert_eq!(before.point(), Point3::new(1.0, 0.0, 0.0));
    assert_eq!(after.point(), before.point());
    // C' = (1, J*0/2, 0) and C'' = (0, J*0, 0) on both sides.
    assert_eq!(before.get(1), Some(Vector3::new(1.0, 0.0, 0.0)));
    assert_eq!(after.get(1), before.get(1));
    assert_eq!(before.get(2), Some(Vector3::ZERO));
    assert_eq!(after.get(2), before.get(2));
    // C''' is 0 before and (0, J, 0) after.
    assert_eq!(before.get(3), Some(Vector3::ZERO));
    assert_eq!(after.get(3), Some(Vector3::new(0.0, 1000.0, 0.0)));
    // And 0 beyond on both sides.
    assert_eq!(before.get(4), Some(Vector3::ZERO));
    assert_eq!(after.get(4), Some(Vector3::ZERO));

    // `derivatives` at a break is After...
    assert_eq!(c.derivatives(1.0, 4).unwrap(), after);
    // ...except at the end of the domain, where it is Before.
    assert_eq!(
        c.derivatives(2.0, 4).unwrap(),
        c.derivatives_from(2.0, 4, Side::Before).unwrap()
    );
    assert!(matches!(
        c.derivatives_from(2.0, 1, Side::After),
        Err(GeometryError::SideOutOfDomain { .. })
    ));
    // At the start it is After.
    assert_eq!(
        c.derivatives(0.0, 4).unwrap(),
        c.derivatives_from(0.0, 4, Side::After).unwrap()
    );
}

// One float either side of the break the two sides agree again, because the
// parameter is no longer at the knot.
#[test]
fn piecewise_curve_just_either_side_of_the_break() {
    let c: &dyn Curve = &Kinked;

    // 1 - 2^-53 < 1: the zero branch, so every derivative above 1 is zero.
    let under = 1.0_f64.next_down();
    for side in [Side::Before, Side::After] {
        let d = c.derivatives_from(under, 4, side).unwrap();
        assert_eq!(d.get(1), Some(Vector3::new(1.0, 0.0, 0.0)), "{side:?}");
        assert_eq!(d.get(2), Some(Vector3::ZERO), "{side:?}");
        assert_eq!(d.get(3), Some(Vector3::ZERO), "{side:?}");
    }

    // 1 + 2^-52 > 1: s = u - 1 = 2^-52 exactly, on the cubic branch:
    // C'' = (0, J s, 0), C''' = (0, J, 0), C' = (1, J s^2 / 2, 0).
    let over = 1.0_f64.next_up();
    let s = 2.0_f64.powi(-52);
    for side in [Side::Before, Side::After] {
        let d = c.derivatives_from(over, 4, side).unwrap();
        assert_eq!(
            d.get(1),
            Some(Vector3::new(1.0, 1000.0 * s * s / 2.0, 0.0)),
            "{side:?}"
        );
        assert_eq!(
            d.get(2),
            Some(Vector3::new(0.0, 1000.0 * s, 0.0)),
            "{side:?}"
        );
        assert_eq!(d.get(3), Some(Vector3::new(0.0, 1000.0, 0.0)), "{side:?}");
    }
}
