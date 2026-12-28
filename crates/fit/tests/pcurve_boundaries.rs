//! Boundary cases of `pcurve_error_bound`: the closed break box, the checks on
//! the parameters, the domains, and the order of the errors.
//!
//! Where a threshold appears, the case at it, just under and just over are all
//! here, made with `f64::next_down` and `f64::next_up`, and a comment says
//! whether the comparison is `<` or `<=`.
//!
//! The curves lie in the surface (a line in a plane, a segment in an affine
//! spline surface, an isoline) and most p-curves are exact, so that the bound is
//! what the method adds between samples and nothing else.

use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Frame, GeometryError, Line, ParameterRange,
    Plane, Point2, Point3, RigidTransform, Surface, SurfaceDerivatives, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, NurbsCurve2, NurbsError, NurbsSurface};
use rcad_fit::{FitError, pcurve_error_bound};
use std::any::Any;
use std::sync::Arc;

pub(crate) fn tol() -> Tolerance {
    Tolerance::default()
}

pub(crate) fn range(a: f64, b: f64) -> ParameterRange {
    ParameterRange::new(a, b).unwrap()
}

pub(crate) fn xy_frame() -> Frame {
    Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap()
}

pub(crate) fn plane(u: (f64, f64), v: (f64, f64)) -> Plane {
    Plane::new(xy_frame(), range(u.0, u.1), range(v.0, v.1), tol()).unwrap()
}

/// `C(t) = (t, 0, 0)` over `[a, b]`.
pub(crate) fn x_line(a: f64, b: f64) -> Line {
    Line::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        range(a, b),
        tol(),
    )
    .unwrap()
}

/// The straight p-curve through `(u0, v0)` and `(u1, v1)` over `[a, b]`.
fn straight(a: f64, b: f64, from: (f64, f64), to: (f64, f64)) -> NurbsCurve2 {
    NurbsCurve2::new(
        KnotVector::new(1, vec![a, a, b, b]).unwrap(),
        vec![Point2::new(from.0, from.1), Point2::new(to.0, to.1)],
        vec![1.0, 1.0],
    )
    .unwrap()
}

// ---------------------------------------------------------------------
// (1) The break box is closed.
// ---------------------------------------------------------------------

/// A surface of degree 2 in `u` and 4 in `v`, with an interior `u` knot at
/// 1/2 (a `u` break) and no `v` break. Degree 4 in `v` keeps the fourth
/// derivative of its isolines `u = u0` from vanishing, so their second order
/// bound is not mere rounding.
fn broken_surface() -> NurbsSurface {
    let mut points = Vec::new();
    for i in 0..4 {
        for j in 0..5 {
            points.push(Point3::new(
                1.5 * i as f64 + 0.1 * (j * j) as f64,
                2.0 * j as f64 - 0.3 * i as f64,
                ((7 * i + 3 * j) % 5) as f64 - 2.0,
            ));
        }
    }
    NurbsSurface::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(4, [[0.0; 5], [1.0; 5]].concat()).unwrap(),
        points,
        vec![1.0; 20],
    )
    .unwrap()
}

/// The bound of the p-curve `(u0, t)` of the isoline `u = u0`, which is exact,
/// at `count` equal intervals of `[0, 1]`. Its `u` does not move, so the box
/// of every interval is the single value `u0` in `u`.
fn isoline_bound(u0: f64, count: usize) -> f64 {
    let surface = broken_surface();
    let curve = surface.curve_at_u(u0).unwrap();
    let pcurve = straight(0.0, 1.0, (u0, 0.0), (u0, 1.0));
    let parameters: Vec<f64> = (0..=count).map(|k| k as f64 / count as f64).collect();
    pcurve_error_bound(&curve, &surface, &pcurve, &parameters).unwrap()
}

/// With `u` exactly at the knot, the box holds the break, and the bound is
/// first order: it halves when `h` halves.
#[test]
fn on_a_break_the_bound_halves_with_the_interval() {
    let (a, b, c) = (
        isoline_bound(0.5, 8),
        isoline_bound(0.5, 16),
        isoline_bound(0.5, 32),
    );
    assert!(
        a > 1e-6,
        "a first order bound is far over the rounding: {a}"
    );
    for (coarse, fine) in [(a, b), (b, c)] {
        let ratio = fine / coarse;
        assert!((0.49..=0.51).contains(&ratio), "ratio {ratio}");
    }
}

/// With `u` away from the break, on either side, the bound is second order:
/// the exact p-curve has no second derivative of the error, so it is the
/// `h^4 / 64 M4` term alone and a halving gives a division by 16.
#[test]
fn off_a_break_the_bound_falls_by_about_sixteen() {
    for u0 in [0.6, 0.4] {
        let (a, b, c) = (
            isoline_bound(u0, 8),
            isoline_bound(u0, 16),
            isoline_bound(u0, 32),
        );
        assert!(c > 1e-9, "far over the rounding: {c}");
        for (coarse, fine) in [(a, b), (b, c)] {
            let ratio = fine / coarse;
            assert!(
                (ratio - 1.0 / 16.0).abs() < 1e-4,
                "u0 = {u0}: ratio {ratio}"
            );
        }
    }
}

/// Threshold, with no padding: the isoline's box in `u` is `[u0, u0]`, and
/// the break `1/2` is in it when `u0 <= 1/2 <= u0` (both closed). At `u0 =
/// 1/2`: first order. One ulp under and one ulp over: second order, which is
/// far smaller (here by more than a factor of 20).
#[test]
fn a_box_that_is_exactly_the_break_counts_it() {
    let at = isoline_bound(0.5, 8);
    let under = isoline_bound(0.5_f64.next_down(), 8);
    let over = isoline_bound(0.5_f64.next_up(), 8);
    assert!(
        at > 20.0 * under,
        "at the break {at} against under it {under}"
    );
    assert!(at > 20.0 * over, "at the break {at} against over it {over}");
}

/// Which parameter of the surface has the break.
#[derive(Debug, Clone, Copy)]
enum Across {
    U,
    V,
}

/// The affine spline surface of degree 1 on `[0, 1]^2` with a break at 1/2,
/// though it is smooth across it: `(2u, 3v, 0)` with the break in `u`, or
/// `(3u, 2v, 0)` with it in `v`.
fn affine_broken_surface(across: Across) -> NurbsSurface {
    let broken = KnotVector::new(1, vec![0.0, 0.0, 0.5, 1.0, 1.0]).unwrap();
    let whole = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let (halves, ends) = ([0.0, 0.5, 1.0], [0.0, 1.0]);
    let (knots, points): (_, Vec<Point3>) = match across {
        Across::U => (
            (broken, whole),
            halves
                .iter()
                .flat_map(|u| ends.map(|v| Point3::new(2.0 * u, 3.0 * v, 0.0)))
                .collect(),
        ),
        Across::V => (
            (whole, broken),
            ends.iter()
                .flat_map(|u| halves.map(|v| Point3::new(3.0 * u, 2.0 * v, 0.0)))
                .collect(),
        ),
    };
    NurbsSurface::new(knots.0, knots.1, points, vec![1.0; 6]).unwrap()
}

/// The bound of an exact p-curve that moves across the break from `x0` at the
/// rate `1/16`, and along it from 0 at the rate 1, at 8 equal intervals of
/// `[0, 1]`. Its curve is a spline of degree 1, so that its parameter is `t` (a
/// `Line` is at unit speed).
fn sloped_bound(across: Across, x0: f64) -> f64 {
    let surface = affine_broken_surface(across);
    let x1 = x0 + 1.0 / 16.0;
    let (ends, path) = match across {
        Across::U => ([(2.0 * x0, 0.0), (2.0 * x1, 3.0)], [(x0, 0.0), (x1, 1.0)]),
        Across::V => ([(0.0, 2.0 * x0), (3.0, 2.0 * x1)], [(0.0, x0), (1.0, x1)]),
    };
    let segment = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        ends.map(|(x, y)| Point3::new(x, y, 0.0)).to_vec(),
        vec![1.0, 1.0],
    )
    .unwrap();
    let pcurve = straight(0.0, 1.0, path[0], path[1]);
    let parameters: Vec<f64> = (0..=8).map(|k| k as f64 / 8.0).collect();
    pcurve_error_bound(&segment, &surface, &pcurve, &parameters).unwrap()
}

/// Threshold, with padding: the parameter across the break, `x`, moves at the
/// rate `1/16`, so the box of an interval of length `h = 1/8` reaches
/// `1/16 * h / 2 = 1/256` past the interval's own values. The last interval
/// ends at `x0 + 16/256`, so its box ends at `x0 + 17/256`, and the break `1/2`
/// is in it when `x0 + 17/256 >= 1/2` (closed). At `x0 = 111/256` the box ends
/// exactly on the break: first order. One ulp over: inside, first order. One
/// ulp under: outside, second order, which on this affine surface is rounding
/// alone. All the values here are exact in binary.
#[test]
fn a_padded_box_that_ends_exactly_on_a_break_counts_it() {
    let edge = 111.0 / 256.0;
    for across in [Across::U, Across::V] {
        let at = sloped_bound(across, edge);
        let over = sloped_bound(across, edge.next_up());
        let under = sloped_bound(across, edge.next_down());
        assert!(at > 1e-3, "{across:?}, first order: {at}");
        assert!(over > 1e-3, "{across:?}, first order: {over}");
        assert!(under < 1e-12, "{across:?}, rounding alone: {under}");
    }
}

/// The same at the lower end of the box: the first interval starts at `x0`,
/// so its box starts at `x0 - 1/256`, and the break is in it when
/// `x0 - 1/256 <= 1/2` (closed).
#[test]
fn a_padded_box_that_starts_exactly_on_a_break_counts_it() {
    let edge = 129.0 / 256.0;
    for across in [Across::U, Across::V] {
        let at = sloped_bound(across, edge);
        let under = sloped_bound(across, edge.next_down());
        let over = sloped_bound(across, edge.next_up());
        assert!(at > 1e-3, "{across:?}, first order: {at}");
        assert!(under > 1e-3, "{across:?}, first order: {under}");
        assert!(over < 1e-12, "{across:?}, rounding alone: {over}");
    }
}

// ---------------------------------------------------------------------
// (2) The parameters given to `pcurve_error_bound`.
// ---------------------------------------------------------------------

const A: f64 = 0.25;
const B: f64 = 2.25;

fn line_case() -> (Line, Plane, NurbsCurve2) {
    (
        x_line(A, B),
        plane((-10.0, 10.0), (-10.0, 10.0)),
        straight(A, B, (A, 0.0), (B, 0.0)),
    )
}

fn bound_of(parameters: &[f64]) -> Result<f64, FitError> {
    let (curve, surface, pcurve) = line_case();
    pcurve_error_bound(&curve, &surface, &pcurve, parameters)
}

/// The domain is closed: both ends are in, one ulp outside either is not.
/// Equality with the one before is allowed (`<` refuses, `==` is fine); one
/// ulp under the one before is not.
#[test]
fn parameters_at_the_ends_and_one_ulp_outside() {
    assert!(bound_of(&[]).is_ok());
    assert!(bound_of(&[A]).is_ok());
    assert!(bound_of(&[B]).is_ok());
    assert!(bound_of(&[A, B]).is_ok());
    assert_eq!(
        bound_of(&[B.next_up()]),
        Err(FitError::ParameterOutOfDomain {
            index: 0,
            parameter: B.next_up()
        })
    );
    assert_eq!(
        bound_of(&[A.next_down()]),
        Err(FitError::ParameterOutOfDomain {
            index: 0,
            parameter: A.next_down()
        })
    );
    assert_eq!(
        bound_of(&[1.0, B.next_up()]),
        Err(FitError::ParameterOutOfDomain {
            index: 1,
            parameter: B.next_up()
        })
    );
}

#[test]
fn parameters_equal_to_the_one_before_and_one_ulp_under_it() {
    assert!(bound_of(&[1.0, 1.0]).is_ok());
    assert!(bound_of(&[1.0, 1.0, 1.0]).is_ok());
    assert!(bound_of(&[1.0, 1.0f64.next_up()]).is_ok());
    assert_eq!(
        bound_of(&[1.0, 1.0f64.next_down()]),
        Err(FitError::ParametersNotSorted { index: 1 })
    );
    assert_eq!(
        bound_of(&[0.5, 1.0, 1.0, 1.0f64.next_down()]),
        Err(FitError::ParametersNotSorted { index: 3 })
    );
}

#[test]
fn parameters_that_are_not_finite() {
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            bound_of(&[bad]),
            Err(FitError::NonFiniteParameter { index: 0 })
        );
        assert_eq!(
            bound_of(&[0.5, 1.0, bad]),
            Err(FitError::NonFiniteParameter { index: 2 })
        );
    }
}

/// When several entries are at fault, the first faulty index is the one
/// reported, whatever kind of fault each is.
#[test]
fn the_first_faulty_parameter_is_the_one_reported() {
    let out = B.next_up();
    // not finite at 1, out of domain at 2, unsorted at 3
    assert_eq!(
        bound_of(&[0.5, f64::NAN, out, 0.4]),
        Err(FitError::NonFiniteParameter { index: 1 })
    );
    // out of domain at 1, then not finite at 2
    assert_eq!(
        bound_of(&[0.5, out, f64::NAN]),
        Err(FitError::ParameterOutOfDomain {
            index: 1,
            parameter: out
        })
    );
    // not sorted at 2, then out of domain at 3, then not finite at 4
    assert_eq!(
        bound_of(&[1.0, 1.5, 1.25, out, f64::INFINITY]),
        Err(FitError::ParametersNotSorted { index: 2 })
    );
    // not sorted at 1, then not finite at 2
    assert_eq!(
        bound_of(&[1.0, 0.5, f64::NAN]),
        Err(FitError::ParametersNotSorted { index: 1 })
    );
}

/// `-0.0` and `0.0` are the same parameter, so a break at 0 is still a break
/// when it is given as `-0.0`. Before it the p-curve is exact. After it
/// `v = 3t^2 - t^3`, whose second derivative falls from 6 to 0 at the end of the
/// domain, where `v = 2`. So the bound is `2 + 6/8`, and it would be 2 if the
/// interval after the break started from the second derivative before it.
#[test]
fn a_break_at_zero_given_as_negative_zero_is_still_a_break() {
    let curve = x_line(-1.0, 1.0);
    let surface = plane((-10.0, 10.0), (-10.0, 10.0));
    let v = [0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 2.0];
    let bent = NurbsCurve2::new(
        KnotVector::new(3, [vec![-1.0; 4], vec![0.0; 3], vec![1.0; 4]].concat()).unwrap(),
        (0..7)
            .map(|k| Point2::new(k as f64 / 3.0 - 1.0, v[k]))
            .collect(),
        vec![1.0; 7],
    )
    .unwrap();
    let bound = |parameters: &[f64]| pcurve_error_bound(&curve, &surface, &bent, parameters);
    let plain = bound(&[0.0]).unwrap();
    assert!((plain - 2.75).abs() < 1e-12, "{plain}");
    assert_eq!(bound(&[-0.0]), Ok(plain));
    assert_eq!(bound(&[-0.0, 0.0]), Ok(plain));
    assert_eq!(bound(&[]), Ok(plain));
}

// ---------------------------------------------------------------------
// (3) The p-curve's domain against the curve's.
// ---------------------------------------------------------------------

/// Equal domains are fine; one ulp off at either end, in either direction,
/// is `PcurveDomainMismatch` (an exact comparison), and the check comes
/// before the one on the parameters.
#[test]
fn a_pcurve_domain_one_ulp_off_is_a_mismatch() {
    let (curve, surface, _) = line_case();
    let good = straight(A, B, (A, 0.0), (B, 0.0));
    assert!(pcurve_error_bound(&curve, &surface, &good, &[]).is_ok());
    for (a, b) in [
        (A.next_up(), B),
        (A.next_down(), B),
        (A, B.next_up()),
        (A, B.next_down()),
    ] {
        let off = straight(a, b, (A, 0.0), (B, 0.0));
        let expected = Err(FitError::PcurveDomainMismatch {
            curve: curve.domain(),
            pcurve: off.domain(),
        });
        assert_eq!(
            pcurve_error_bound(&curve, &surface, &off, &[]),
            expected,
            "pcurve over [{a}, {b}]"
        );
        // A bad parameter as well: the domain is reported first.
        assert_eq!(
            pcurve_error_bound(&curve, &surface, &off, &[f64::NAN]),
            expected
        );
    }
}

// ---------------------------------------------------------------------
// (4) The p-curve against the surface's domain edge.
// ---------------------------------------------------------------------

/// `C(t) = (t, 0, 0)` over `[0, 3]` with the p-curve `(t, 1)` built by hand.
/// The edge of the surface's domain is hit exactly at `t = 0` (`v = 1`, the
/// start of the `v` domain) and at `t = 3` (`u = 3`, the end of the `u`
/// domain): the comparison is exact and closed. One ulp inside the domain
/// fails; one ulp past it is fine.
#[test]
fn a_sample_on_the_surface_domain_edge_is_inside_and_an_ulp_past_is_not() {
    let curve = x_line(0.0, 3.0);
    let pcurve = straight(0.0, 3.0, (0.0, 1.0), (3.0, 1.0));
    let check =
        |u: (f64, f64), v: (f64, f64)| pcurve_error_bound(&curve, &plane(u, v), &pcurve, &[]);

    // On the edges: Ok.
    assert!(check((0.0, 3.0), (1.0, 5.0)).is_ok());
    // One ulp further out: Ok.
    assert!(
        check(
            (0.0f64.next_down(), 3.0f64.next_up()),
            (1.0f64.next_down(), 5.0)
        )
        .is_ok()
    );

    // One ulp inside at the end of u: the sample at t = 3 has u = 3.
    let u_end = 3.0f64.next_down();
    assert_eq!(
        check((0.0, u_end), (1.0, 5.0)),
        Err(FitError::Geometry(GeometryError::ParameterOutOfDomain {
            parameter: 3.0,
            domain: range(0.0, u_end),
        }))
    );
    // One ulp inside at the start of v: every sample has v = 1; the first is
    // reported.
    let v_start = 1.0f64.next_up();
    assert_eq!(
        check((0.0, 3.0), (v_start, 5.0)),
        Err(FitError::Geometry(GeometryError::ParameterOutOfDomain {
            parameter: 1.0,
            domain: range(v_start, 5.0),
        }))
    );
    // One ulp inside at the start of u (the first sample has u = 0).
    let u_start = 0.0f64.next_up();
    assert_eq!(
        check((u_start, 3.0), (1.0, 5.0)),
        Err(FitError::Geometry(GeometryError::ParameterOutOfDomain {
            parameter: 0.0,
            domain: range(u_start, 3.0),
        }))
    );
}

// ---------------------------------------------------------------------
// Shapes the bound does not know, for the error order.
// ---------------------------------------------------------------------

/// A line that `fit` does not recognize: the same values, another type.
pub(crate) struct OpaqueCurve(pub(crate) Line);

impl Curve for OpaqueCurve {
    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }
    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.0.evaluate(u)
    }
    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.0.derivatives(u, order)
    }
    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.0.bounding_box()
    }
    fn restricted(
        &self,
        range: ParameterRange,
        tol: Tolerance,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        self.0.restricted(range, tol)
    }
    fn moved(
        &self,
        transform: &RigidTransform,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        self.0.moved(transform)
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
}

/// A plane that `fit` does not recognize.
pub(crate) struct OpaqueSurface(pub(crate) Plane);

impl Surface for OpaqueSurface {
    fn u_domain(&self) -> ParameterRange {
        self.0.u_domain()
    }
    fn v_domain(&self) -> ParameterRange {
        self.0.v_domain()
    }
    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.0.evaluate(u, v)
    }
    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        self.0.derivatives(u, v, order)
    }
    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        self.0.normal(u, v)
    }
    fn moved(
        &self,
        transform: &RigidTransform,
    ) -> Result<Arc<dyn Surface + Send + Sync>, GeometryError> {
        self.0.moved(transform)
    }
    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.0.bounding_box()
    }
    fn as_any(&self) -> &dyn Any {
        self
    }
}

#[test]
fn the_bound_names_the_curve_before_the_surface() {
    let curve = OpaqueCurve(x_line(A, B));
    let surface = OpaqueSurface(plane((-10.0, 10.0), (-10.0, 10.0)));
    let pcurve = straight(A, B, (A, 0.0), (B, 0.0));
    assert_eq!(
        pcurve_error_bound(&curve, &surface, &pcurve, &[f64::NAN]),
        Err(FitError::UnsupportedCurve)
    );
    let (line, _, _) = line_case();
    assert_eq!(
        pcurve_error_bound(&line, &surface, &pcurve, &[f64::NAN]),
        Err(FitError::UnsupportedSurface)
    );
}

/// The p-curve's control points are at `+-1.7e308`, so its derivative bound is
/// too large for an `f64`. It also leaves the surface, which would be a
/// `Geometry` error, but the bounds come first, and a faulty parameter before
/// them.
#[test]
fn an_overflow_in_the_bounds_comes_after_the_parameters_and_before_evaluating() {
    let (curve, surface, _) = line_case();
    let huge = straight(A, B, (-1.7e308, 0.0), (1.7e308, 0.0));
    assert_eq!(
        pcurve_error_bound(&curve, &surface, &huge, &[1.0]),
        Err(FitError::Nurbs(NurbsError::Overflow))
    );
    assert_eq!(
        pcurve_error_bound(&curve, &surface, &huge, &[f64::NAN]),
        Err(FitError::NonFiniteParameter { index: 0 })
    );
}

/// Every bound on a shape is finite, but the fourth power of the p-curve's
/// speed, 1e90, is not.
#[test]
fn a_bound_too_large_for_an_f64_is_an_overflow() {
    let curve = x_line(A, B);
    let surface = plane((-1e91, 1e91), (-1e91, 1e91));
    let fast = straight(A, B, (-1e90, 0.0), (1e90, 0.0));
    assert_eq!(
        pcurve_error_bound(&curve, &surface, &fast, &[]),
        Err(FitError::Overflow)
    );
}

/// The line starts at `-offset` and the plane at `offset`, so the error is twice
/// that, and no derivative is large. At `0.8e308` the error fits an `f64`. At
/// `1.2e308` it is infinite, not NaN, and still an overflow.
#[test]
fn an_error_too_large_for_an_f64_is_an_overflow_and_not_an_infinite_bound() {
    let bound = |offset: f64| {
        let (axes, unit) = (xy_frame(), range(0.0, 1.0));
        let start = Point3::new(-offset, 0.0, 0.0);
        let curve = Line::new(start, axes.x_axis(), unit, tol()).unwrap();
        let origin = Point3::new(offset, 0.0, 0.0);
        let frame = Frame::new(origin, axes.z_axis(), axes.x_axis(), tol()).unwrap();
        let surface = Plane::new(frame, unit, unit, tol()).unwrap();
        let path = straight(0.0, 1.0, (0.0, 0.0), (1.0, 0.0));
        pcurve_error_bound(&curve, &surface, &path, &[])
    };
    let fits = bound(0.8e308).unwrap();
    assert!((1.0..1.0 + 1e-12).contains(&(fits / 1.6e308)), "{fits}");
    assert_eq!(bound(1.2e308), Err(FitError::Overflow));
}

/// The intervals are judged in turn, each once both its ends are evaluated, so
/// of an overflow and a sample outside the surface the first along the domain is
/// returned. `u` runs over `[-speed, speed]`, and `v` from 0 to 20, which is
/// outside the surface at the end only.
#[test]
fn an_overflow_and_a_sample_that_fails_are_returned_in_the_order_they_are_met() {
    let curve = x_line(A, B);
    let surface = plane((-1e91, 1e91), (-15.0, 15.0));
    let bound = |speed: f64, parameters: &[f64]| {
        let path = straight(A, B, (-speed, 0.0), (speed, 20.0));
        pcurve_error_bound(&curve, &surface, &path, parameters)
    };
    let middle = [(A + B) / 2.0];
    let outside = Err(FitError::Geometry(GeometryError::ParameterOutOfDomain {
        parameter: 20.0,
        domain: range(-15.0, 15.0),
    }));
    // The first interval ends inside the surface, and overflows or does not.
    assert_eq!(bound(1e90, &middle), Err(FitError::Overflow));
    assert_eq!(bound(1.0, &middle), outside);
    // The only interval would overflow, but its end is evaluated first.
    assert_eq!(bound(1e90, &[]), outside);
}

/// At the first sample the circle is too far out for an `f64`, and the p-curve
/// is outside the surface.
#[test]
fn at_one_sample_the_curve_is_evaluated_before_the_surface() {
    let axes = xy_frame();
    let centre = Point3::new(1.5e308, 0.0, 0.0);
    let frame = Frame::new(centre, axes.z_axis(), axes.x_axis(), tol()).unwrap();
    let circle = Circle::new(frame, 1e308, range(A, B), tol()).unwrap();
    let surface = plane((-15.0, 15.0), (-15.0, 15.0));
    let outside = straight(A, B, (0.0, 20.0), (1.0, 20.0));
    assert_eq!(
        pcurve_error_bound(&circle, &surface, &outside, &[]),
        Err(FitError::Geometry(GeometryError::Overflow))
    );
}

/// At the start alone, two terms of the second derivative of the error are
/// infinite with opposite signs, and their sum is not a number. That is an
/// overflow, not a sample to leave out. `S = (1e304 (u - v), u, 0)`, and `p` runs
/// along `u = v` so fast that `S_u u''` is `1e304 * 6e6` there and 0 at the end.
#[test]
fn a_second_derivative_that_overflows_at_one_sample_is_an_overflow() {
    let unit = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let corner = |u: f64, v: f64| Point3::new(1e304 * (u - v), u, 0.0);
    let net = [(0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)].map(|(u, v)| corner(u, v));
    let surface = NurbsSurface::new(unit(), unit(), net.to_vec(), vec![1.0; 4]).unwrap();
    let knots = || KnotVector::new(3, [[0.0; 4], [1e-3; 4]].concat()).unwrap();
    let heights = [0.0, 0.0, 0.5, 1.0];
    let curve = NurbsCurve::new(
        knots(),
        heights.map(|y| Point3::new(0.0, y, 0.0)).to_vec(),
        vec![1.0; 4],
    )
    .unwrap();
    let path = heights.map(|u| Point2::new(u, u)).to_vec();
    let pcurve = NurbsCurve2::new(knots(), path, vec![1.0; 4]).unwrap();
    assert_eq!(
        pcurve_error_bound(&curve, &surface, &pcurve, &[]),
        Err(FitError::Overflow)
    );
}

#[test]
fn the_messages_of_the_new_errors_name_the_fault() {
    let domains = FitError::PcurveDomainMismatch {
        curve: range(0.0, 1.0),
        pcurve: range(0.0, 2.0),
    };
    let geometry = GeometryError::NonFinitePoint;
    for (error, text) in [
        (
            FitError::UnsupportedCurve,
            "no bound on the derivatives of a curve of this type is known".to_string(),
        ),
        (
            FitError::UnsupportedSurface,
            "no bound on the derivatives of a surface of this type is known".to_string(),
        ),
        (
            domains,
            "the p-curve's domain [0, 2] is not the curve's [0, 1]".to_string(),
        ),
        (FitError::from(geometry), geometry.to_string()),
    ] {
        assert_eq!(error.to_string(), text);
    }
}
