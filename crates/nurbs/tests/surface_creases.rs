//! Creases of surfaces, on a test-only surface whose one-sided derivatives
//! across `u = 1` are chosen, so every expected angle is worked out by hand.
//! The crease of a surface along a break is the angle between its one-sided
//! normals `S_u x S_v`, largest over the samples on that break.
//!
//! `Fold`: `S_u = (1, 0, 0)` before `u = 1` and `after(v)` after it;
//! `S_v = sv` everywhere (`(0, 1, 0)` unless a test says otherwise).
//! With `after = (a, b, c)` and `S_v = (0, 1, 0)` the normal after the break
//! is `(-c, 0, a)` and the one before is `(0, 0, 1)`, so the angle between
//! them is that between `(a, c)` and `(1, 0)` in the `xz` plane.

use geometry::{
    BoundingBox, GeometryError, NormalScale, ParameterRange, Point3, Side, Surface,
    SurfaceDerivatives, Vector3,
};
use numeric::Tolerance;
use rcad_nurbs::{
    CREASE_SAMPLES_PER_SPAN, CreaseError, SurfaceCrease, SurfaceCreases, SurfaceDirection,
};
use std::cell::RefCell;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

fn up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

/// With a face of size 1 whose largest partials are 1, and the default
/// tolerance: a normal is undefined where `|S_u x S_v| <= 1e-5`.
fn find_surface_creases(surface: &dyn Surface, angle: f64) -> Result<SurfaceCreases, CreaseError> {
    let scale = NormalScale::new(1.0, 1.0, 1.0).unwrap();
    rcad_nurbs::find_surface_creases(surface, angle, &scale, Tolerance::default())
}

/// `S_u` after the break, at a `v`.
type After = fn(f64) -> Vector3;
type Call = (f64, f64, Side, Side);

struct Fold {
    after: After,
    sv: Vector3,
    v_breaks: Vec<f64>,
    /// `S_v` is zero along `v = 0`.
    collapse_v0: bool,
    fail: bool,
    calls: RefCell<Vec<Call>>,
    plain_calls: RefCell<usize>,
}

impl Fold {
    fn new(after: fn(f64) -> Vector3) -> Self {
        Self {
            after,
            sv: Vector3::new(0.0, 1.0, 0.0),
            v_breaks: Vec::new(),
            collapse_v0: false,
            fail: false,
            calls: RefCell::new(Vec::new()),
            plain_calls: RefCell::new(0),
        }
    }

    fn partials(&self, u: f64, v: f64, u_side: Side) -> (Vector3, Vector3) {
        let before = u < 1.0 || (u == 1.0 && u_side == Side::Before);
        let su = if before {
            Vector3::new(1.0, 0.0, 0.0)
        } else {
            (self.after)(v)
        };
        let sv = if self.collapse_v0 && v == 0.0 {
            Vector3::ZERO
        } else {
            self.sv
        };
        (su, sv)
    }
}

impl Surface for Fold {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Surface + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn u_domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 2.0).unwrap()
    }

    fn v_domain(&self) -> ParameterRange {
        ParameterRange::new(0.0, 3.0).unwrap()
    }

    fn evaluate(&self, u: f64, v: f64) -> Result<Point3, GeometryError> {
        self.u_domain().check(u)?;
        self.v_domain().check(v)?;
        let (su, _) = self.partials(u, v, Side::After);
        let t = (u - 1.0).max(0.0);
        Ok(Point3::new(u.min(1.0) + t * su.x, v + t * su.y, t * su.z))
    }

    fn derivatives(
        &self,
        u: f64,
        v: f64,
        order: usize,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        *self.plain_calls.borrow_mut() += 1;
        let u_side = if u == 2.0 { Side::Before } else { Side::After };
        let v_side = if v == 3.0 { Side::Before } else { Side::After };
        self.derivatives_from(u, v, order, u_side, v_side)
    }

    fn derivatives_from(
        &self,
        u: f64,
        v: f64,
        order: usize,
        u_side: Side,
        v_side: Side,
    ) -> Result<SurfaceDerivatives, GeometryError> {
        let (ud, vd) = (self.u_domain(), self.v_domain());
        ud.check(u)?;
        vd.check(v)?;
        if (u_side == Side::Before && u == ud.start()) || (u_side == Side::After && u == ud.end()) {
            return Err(GeometryError::SideOutOfDomain {
                parameter: u,
                side: u_side,
            });
        }
        if (v_side == Side::Before && v == vd.start()) || (v_side == Side::After && v == vd.end()) {
            return Err(GeometryError::SideOutOfDomain {
                parameter: v,
                side: v_side,
            });
        }
        if self.fail {
            return Err(GeometryError::Overflow);
        }
        self.calls.borrow_mut().push((u, v, u_side, v_side));
        let (su, sv) = self.partials(u, v, u_side);
        SurfaceDerivatives::from_fn(self.evaluate(u, v)?, order, |i, j| match (i, j) {
            (1, 0) => su,
            (0, 1) => sv,
            _ => Vector3::ZERO,
        })
    }

    fn normal(&self, u: f64, v: f64) -> Result<Vector3, GeometryError> {
        let d = self.derivatives(u, v, 1)?;
        let c = d.get(1, 0).unwrap().cross(d.get(0, 1).unwrap());
        c.normalized()
            .map_err(|_| GeometryError::UndefinedNormal { u, v })
    }

    fn u_breaks(&self) -> Vec<f64> {
        vec![1.0]
    }

    fn v_breaks(&self) -> Vec<f64> {
        self.v_breaks.clone()
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        BoundingBox::from_corners(
            Point3::new(-10.0, -10.0, -10.0),
            Point3::new(10.0, 10.0, 10.0),
        )
    }

    fn as_any(&self) -> &dyn std::any::Any {
        self
    }
}

fn after_x(_: f64) -> Vector3 {
    Vector3::new(0.0, 0.0, 1.0)
}

fn only(found: rcad_nurbs::SurfaceCreases) -> SurfaceCrease {
    assert_eq!(found.creases.len(), 1, "{found:?}");
    found.creases[0]
}

/// The angle between the normals, from values worked out by hand
/// (see the header), for the `after` directions below. The first three are
/// exact in the arithmetic; the fourth is `atan2(4, 3)`.
/// Every sample along the line gives the same angle, so the first is `at`.
#[test]
fn fold_angles() {
    let cases: [(After, f64, f64); 4] = [
        (after_x, FRAC_PI_2, 0.0),
        (|_| Vector3::new(-1.0, 0.0, 0.0), PI, 0.0),
        (|_| Vector3::new(1.0, 0.0, 1e-11), 1e-11, 0.0),
        (|_| Vector3::new(3.0, 0.0, 4.0), 0.9272952180016122, 0.0),
    ];
    for (after, angle, at) in cases {
        let surface = Fold::new(after);
        let found = only(find_surface_creases(&surface, angle.min(1e-12)).unwrap());
        assert_eq!(found.direction, SurfaceDirection::U);
        assert_eq!(found.parameter, 1.0);
        assert!(
            (found.angle - angle).abs() <= 4e-16,
            "{} vs {angle}",
            found.angle
        );
        assert_eq!(found.at, at);
    }
}

/// The threshold is `>=`, at angles the arithmetic makes exact: at it is a
/// crease, one ulp more of crease angle is smooth, one less is a crease.
#[test]
fn threshold_is_at_or_above() {
    let cases: [(After, f64); 3] = [
        (after_x, FRAC_PI_2),
        (|_| Vector3::new(-1.0, 0.0, 0.0), PI),
        (|_| Vector3::new(1.0, 0.0, 1e-11), 1e-11),
    ];
    for (after, angle) in cases {
        let surface = Fold::new(after);
        assert_eq!(
            find_surface_creases(&surface, angle).unwrap().creases.len(),
            1
        );
        assert_eq!(
            find_surface_creases(&surface, down(angle))
                .unwrap()
                .creases
                .len(),
            1
        );
        if angle < PI {
            assert!(
                find_surface_creases(&surface, up(angle))
                    .unwrap()
                    .creases
                    .is_empty()
            );
        }
    }
    // 180 degrees is a crease at the largest crease angle.
    let reversal = Fold::new(|_| Vector3::new(-1.0, 0.0, 0.0));
    assert_eq!(
        find_surface_creases(&reversal, PI).unwrap().creases.len(),
        1
    );
}

/// The rejected reading: the angle between the one-sided `S_u`. Here
/// `S_u` is `(1,0,0)` before and `(1,1,0)` after, 45 degrees apart, but both
/// lie in the same tangent plane and the normals are equal: a shear of the
/// parameters, not a crease.
#[test]
fn a_shear_of_the_parameters_is_not_a_crease() {
    let shear = Fold::new(|_| Vector3::new(1.0, 1.0, 0.0));
    let before = shear
        .derivatives_from(1.0, 1.0, 1, Side::Before, Side::After)
        .unwrap();
    let after = shear
        .derivatives_from(1.0, 1.0, 1, Side::After, Side::After)
        .unwrap();
    let apart =
        rcad_nurbs::angle_between(before.get(1, 0).unwrap(), after.get(1, 0).unwrap()).unwrap();
    assert_eq!(apart, FRAC_PI_4);
    let found = find_surface_creases(&shear, 5e-324).unwrap();
    assert!(found.creases.is_empty());
    assert_eq!(found.skipped, 0);
}

/// The angle varies along the break: `after(v) = (cos f, 0, sin f)`
/// with `f = v pi / 6`, so the angle is `f(v)`, `0` at `v = 0` and `pi/2` at
/// `v = 3`. The report has the largest, and where it is. A crease angle that
/// only the last sample reaches (1.5 against 1.4726 one sample before) is found.
#[test]
fn the_largest_sample_is_reported() {
    let mut surface = Fold::new(|v| {
        let f = v * PI / 6.0;
        Vector3::new(f.cos(), 0.0, f.sin())
    });
    surface.v_breaks = vec![1.5];
    let found = only(find_surface_creases(&surface, 1.5).unwrap());
    assert_eq!(
        (found.direction, found.parameter, found.at),
        (SurfaceDirection::U, 1.0, 3.0)
    );
    assert!((found.angle - FRAC_PI_2).abs() <= 1e-15, "{}", found.angle);
    assert!(
        find_surface_creases(&surface, 1.6)
            .unwrap()
            .creases
            .is_empty()
    );
    // The v break at 1.5 is smooth: S_v is the same on both sides.
    assert!(
        find_surface_creases(&surface, 5e-324)
            .unwrap()
            .creases
            .iter()
            .all(|c| c.direction == SurfaceDirection::U)
    );
}

/// Which samples are taken, and with which sides. Lines `u = 1` and
/// `v = 1.5` each have two spans of `CREASE_SAMPLES_PER_SPAN + 1` positions,
/// two evaluations each; only `derivatives_from` is used. At the ends of a
/// span the side stays inside it; at the domain ends only the inner one is used.
#[test]
fn samples_and_sides() {
    assert_eq!(CREASE_SAMPLES_PER_SPAN, 8);
    let mut surface = Fold::new(after_x);
    surface.v_breaks = vec![1.5];
    find_surface_creases(&surface, 1.0).unwrap();
    assert_eq!(*surface.plain_calls.borrow(), 0);
    let calls = surface.calls.borrow();
    let per_line = 2 * 2 * (CREASE_SAMPLES_PER_SPAN + 1);
    assert_eq!(calls.len(), 2 * per_line);
    // The `u` breaks come first, then the `v` breaks; on a line, positions
    // ascend, and `Before` is asked before `After`.
    let (u_line, v_line) = calls.split_at(per_line);
    assert!(u_line.iter().all(|c| c.0 == 1.0));
    assert!(v_line.iter().all(|c| c.1 == 1.5));
    let at = |v: f64| -> Vec<(Side, Side)> {
        u_line
            .iter()
            .filter(|c| c.1 == v)
            .map(|c| (c.2, c.3))
            .collect()
    };
    // v = 0: After only. v = 3: Before only. v = 1.5: both, for each u side.
    assert_eq!(
        at(0.0),
        vec![(Side::Before, Side::After), (Side::After, Side::After)]
    );
    assert_eq!(
        at(3.0),
        vec![(Side::Before, Side::Before), (Side::After, Side::Before)]
    );
    assert_eq!(at(1.5).len(), 4);
    assert!(at(1.5).contains(&(Side::After, Side::Before)));
    assert!(at(1.5).contains(&(Side::After, Side::After)));
    // The same on the line v = 1.5, with the parameters exchanged: the u side
    // stays inside the span and the v sides are Before, then After.
    let on_v = |u: f64| -> Vec<(Side, Side)> {
        v_line
            .iter()
            .filter(|c| c.0 == u)
            .map(|c| (c.2, c.3))
            .collect()
    };
    assert_eq!(
        on_v(0.0),
        vec![(Side::After, Side::Before), (Side::After, Side::After)]
    );
    assert_eq!(
        on_v(2.0),
        vec![(Side::Before, Side::Before), (Side::Before, Side::After)]
    );
    // Spacing within the first span: v = 1.5 k / 8 for k = 0..=8.
    let mut seen: Vec<f64> = u_line.iter().map(|c| c.1).collect();
    seen.dedup();
    assert_eq!(seen.len(), 2 * (CREASE_SAMPLES_PER_SPAN + 1) - 1);
    assert_eq!(seen[1], 0.1875);
    assert_eq!(seen[8], 1.5);
    assert_eq!(*seen.last().unwrap(), 3.0);
}

/// Where the normal is undefined the sample is left out and counted.
/// `S_v` is zero along `v = 0`: that one position is skipped, and `at` is the
/// next sample, `3/8`.
#[test]
fn undefined_normals_are_skipped_and_counted() {
    let mut surface = Fold::new(after_x);
    surface.collapse_v0 = true;
    let found = find_surface_creases(&surface, 1.0).unwrap();
    assert_eq!(found.skipped, 1);
    let crease = only(found);
    assert_eq!(crease.at, 0.375);
    assert_eq!(crease.angle, FRAC_PI_2);
}

/// "Undefined" is the shared rule (`normal_is_undefined`), `<=`. With
/// `NormalScale::new(4, 2, 8)` and a linear tolerance of 1 the limit is
/// `|S_u x S_v| = 4`. Here that length is `t` on both sides, exactly.
#[test]
fn undefined_rule_boundary() {
    let scale = NormalScale::new(4.0, 2.0, 8.0).unwrap();
    let tolerance = Tolerance::new(1.0, 1e-11).unwrap();
    for (t, skipped) in [(down(4.0), 9), (4.0, 9), (up(4.0), 0)] {
        let mut surface = Fold::new(after_x);
        surface.sv = Vector3::new(0.0, t, 0.0);
        let found = rcad_nurbs::find_surface_creases(&surface, 1.0, &scale, tolerance).unwrap();
        assert_eq!(found.skipped, skipped, "t {t}");
        assert_eq!(found.creases.len(), usize::from(skipped == 0), "t {t}");
    }
}

/// A normal that is undefined on one side only is enough to leave
/// the sample out. After the break `S_u` is 0.
#[test]
fn one_undefined_side_is_enough() {
    let surface = Fold::new(|v| Vector3::new(0.0, 0.0, if v < 1.0 { 0.0 } else { 1.0 }));
    let found = find_surface_creases(&surface, 1.0).unwrap();
    // v = 0, 0.375 and 0.75.
    assert_eq!(found.skipped, 3);
    assert_eq!(only(found).at, 1.125);
    // Undefined all along the line: nothing to judge, and the count says so.
    let surface = Fold::new(|_| Vector3::ZERO);
    let found = find_surface_creases(&surface, 1.0).unwrap();
    assert_eq!((found.creases.len(), found.skipped), (0, 9));
}

/// The crease angle's range, and its order before everything else;
/// then an error from the surface passes through.
#[test]
fn angle_range_and_errors() {
    let mut surface = Fold::new(after_x);
    for angle in [0.0, -0.0, -1.0, f64::NAN, f64::INFINITY, up(PI), 4.0] {
        assert!(
            matches!(
                find_surface_creases(&surface, angle),
                Err(CreaseError::InvalidAngle { .. })
            ),
            "{angle}"
        );
    }
    for angle in [PI, down(PI), 5e-324] {
        assert!(find_surface_creases(&surface, angle).is_ok(), "{angle}");
    }
    surface.fail = true;
    assert!(matches!(
        find_surface_creases(&surface, f64::NAN),
        Err(CreaseError::InvalidAngle { .. })
    ));
    assert_eq!(
        find_surface_creases(&surface, 1.0).unwrap_err(),
        CreaseError::Geometry(GeometryError::Overflow)
    );
}

/// Shapes with no breaks have no creases and nothing skipped.
#[test]
fn smooth_surfaces_have_none() {
    use geometry::{Frame, Plane};
    let tol = Tolerance::default();
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol,
    )
    .unwrap();
    let range = ParameterRange::new(0.0, 1.0).unwrap();
    let plane = Plane::new(frame, range, range, tol).unwrap();
    let found = find_surface_creases(&plane, 5e-324).unwrap();
    assert!(found.creases.is_empty());
    assert_eq!(found.skipped, 0);
}
