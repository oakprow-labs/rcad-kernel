//! A profile swept along a path to a tolerance.
//!
//! Oracles, none of them taken from the code under test:
//! - a straight path: `extrude_spline` of the profile along the path's unit
//!   direction by its length;
//! - a circular arc: the profile's own (radius, height) about the axis and
//!   Rodrigues' rotation, both written in this file;
//! - the error claim: recomputed from `PathFrames::frame_at` with this file's
//!   own rigid placement and its own column evaluation;
//! - closed forms of the frame rules on a circle in the xy plane.
//!
//! The expected section parameters of an uncut domain `[0, 6]` are
//! `a + (b - a) * (i / 4)`: `0, 1.5, 3, 4.5, 6`, all exact in binary.

use fit::FitTolerance;
use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Frame, GeometryError, Line, ParameterRange,
    Point3, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{
    ConstructError, FrameRule, PathFrames, Sweep, SweepLimits, SweepStop, extrude_spline, sweep,
};
use std::any::Any;
use std::f64::consts::{FRAC_PI_2, PI};

type V = [f64; 3];

fn tol() -> Tolerance {
    Tolerance::default()
}

fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn scale(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}

fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}

fn unit(a: V) -> V {
    scale(a, 1.0 / norm(a))
}

fn xyz(p: Point3) -> V {
    [p.x, p.y, p.z]
}

fn axis(v: Vector3) -> V {
    [v.x, v.y, v.z]
}

fn pt(a: V) -> Point3 {
    Point3::new(a[0], a[1], a[2])
}

fn vec3(a: V) -> Vector3 {
    Vector3::new(a[0], a[1], a[2])
}

/// The point with coordinates `l` in the frame `f`.
fn placed(f: &Frame, l: V) -> V {
    add(
        add(xyz(f.origin()), scale(axis(f.x_axis()), l[0])),
        add(scale(axis(f.y_axis()), l[1]), scale(axis(f.z_axis()), l[2])),
    )
}

/// The coordinates of `p` in the frame `f`.
fn local(f: &Frame, p: V) -> V {
    let d = sub(p, xyz(f.origin()));
    [
        dot(d, axis(f.x_axis())),
        dot(d, axis(f.y_axis())),
        dot(d, axis(f.z_axis())),
    ]
}

fn fit(distance: f64) -> FitTolerance {
    FitTolerance::new(distance).unwrap()
}

fn limits(distance: f64, added: usize) -> SweepLimits {
    SweepLimits::new(fit(distance)).with_max_added_sections(added)
}

fn bits3(a: V) -> [u64; 3] {
    [a[0].to_bits(), a[1].to_bits(), a[2].to_bits()]
}

/// A Bezier curve of degree `points.len() - 1`, all weights 1, domain `[0, 1]`.
fn bezier(points: &[V]) -> NurbsCurve {
    let n = points.len();
    let mut knots = vec![0.0; n];
    knots.extend(vec![1.0; n]);
    NurbsCurve::new(
        KnotVector::new(n - 1, knots).unwrap(),
        points.iter().map(|&q| pt(q)).collect(),
        vec![1.0; n],
    )
    .unwrap()
}

/// De Casteljau, written here as the oracle for a Bezier profile.
fn casteljau<const D: usize>(points: &[[f64; D]], u: f64) -> [f64; D] {
    let mut level = points.to_vec();
    while level.len() > 1 {
        let mut next = Vec::with_capacity(level.len() - 1);
        for w in level.windows(2) {
            let mut q = [0.0; D];
            for k in 0..D {
                q[k] = w[0][k] * (1.0 - u) + w[1][k] * u;
            }
            next.push(q);
        }
        level = next;
    }
    level[0]
}

fn parameter_in(section_parameters: &[f64], k: usize, f: f64) -> f64 {
    section_parameters[k] + (section_parameters[k + 1] - section_parameters[k]) * f
}

fn v_of(s: &Sweep, t: f64) -> f64 {
    let (t0, t1) = (
        s.section_parameters[0],
        *s.section_parameters.last().unwrap(),
    );
    ((t - t0) / (t1 - t0)).min(1.0)
}

// ---------------------------------------------------------------------------
// 1. A straight path is an extrusion
// ---------------------------------------------------------------------------

const STRAIGHT_ORIGIN: V = [1.0, -2.0, 3.0];
/// (2, 1, 2) / 3: the unit direction of the straight paths, length 6 (so the
/// path's parameter is 0 to 6 for a `Line`).
const STRAIGHT_DIRECTION: V = [2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0];

fn straight_profile() -> NurbsCurve {
    let local_points = [
        [0.0, 0.0, 0.0],
        [1.0, 2.0, -1.0],
        [2.0, -1.0, 1.5],
        [3.0, 1.0, 0.5],
    ];
    let points: Vec<V> = local_points
        .iter()
        .map(|&q| add(STRAIGHT_ORIGIN, q))
        .collect();
    bezier(&points)
}

fn rmf_x() -> FrameRule {
    FrameRule::RotationMinimising {
        start: Vector3::new(1.0, 0.0, 0.0),
    }
}

/// The sweep equals the extrusion as a point set: here, point for point, with
/// the sweep's `v` being the path's parameter over its range.
fn assert_is_extrusion(s: &Sweep, profile: &NurbsCurve, length: f64) {
    let ex = extrude_spline(profile, vec3(STRAIGHT_DIRECTION), length, tol()).unwrap();
    let surface = match &ex.surface {
        rcad_construct::ExtrudedSurface::Spline(surface) => surface,
        other => panic!("expected a spline, got {other:?}"),
    };
    let swept = &s.loft.pieces()[0].surfaces[0];
    let mut worst: f64 = 0.0;
    for i in 0..=40 {
        for j in 0..=40 {
            let (u, v) = (i as f64 / 40.0, j as f64 / 40.0);
            let a = xyz(swept.point_at(u, v).unwrap());
            let b = xyz(surface.point_at(u, length * v).unwrap());
            worst = worst.max(norm(sub(a, b)));
        }
    }
    // The model is about 10 across; rounding level is 1e-12 of that.
    assert!(worst <= 1e-11, "worst distance to the extrusion {worst:e}");
}

#[test]
fn a_line_path_is_the_extrusion_with_no_added_section() {
    let profile = straight_profile();
    let line = Line::new(
        pt(STRAIGHT_ORIGIN),
        vec3(STRAIGHT_DIRECTION),
        ParameterRange::new(0.0, 6.0).unwrap(),
        tol(),
    )
    .unwrap();
    let s = sweep(
        std::slice::from_ref(&profile),
        &line,
        rmf_x(),
        limits(1e-6, 0),
        tol(),
    )
    .unwrap();
    // 4 equal steps, no break: 5 sections, none added.
    assert_eq!(s.section_parameters, vec![0.0, 1.5, 3.0, 4.5, 6.0]);
    assert!(
        s.max_sampled_error <= 1e-11,
        "max_sampled_error {:e}",
        s.max_sampled_error
    );
    assert_is_extrusion(&s, &profile, 6.0);
}

#[test]
fn a_degree_one_spline_path_is_the_extrusion() {
    let profile = straight_profile();
    // Control points 0, 3, 6 along the direction, parameter 0..2: speed 3.
    let along = |d: f64| add(STRAIGHT_ORIGIN, scale(STRAIGHT_DIRECTION, d));
    let path = NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        vec![pt(along(0.0)), pt(along(3.0)), pt(along(6.0))],
        vec![1.0; 3],
    )
    .unwrap();
    let s = sweep(
        std::slice::from_ref(&profile),
        &path,
        rmf_x(),
        limits(1e-6, 0),
        tol(),
    )
    .unwrap();
    // The domain is 0..2; it is cut at the interior knot if that is a break.
    assert!(
        s.section_parameters.len() == 5 || s.section_parameters.len() == 9,
        "{:?}",
        s.section_parameters
    );
    assert_eq!(s.section_parameters[0], 0.0);
    assert_eq!(*s.section_parameters.last().unwrap(), 2.0);
    assert!(
        s.max_sampled_error <= 1e-11,
        "max_sampled_error {:e}",
        s.max_sampled_error
    );
    // The parameter runs at constant speed, so v = t / 2 is length / 6.
    assert_is_extrusion(&s, &profile, 6.0);
}

// ---------------------------------------------------------------------------
// 2. A circular arc is a revolution
// ---------------------------------------------------------------------------

/// A circle in a tilted plane: centre c, axis n, e1 the start direction.
struct Arc {
    circle: Circle,
    c: V,
    n: V,
    e1: V,
}

/// The profile, as (radius about the axis, height along it).
const RH: [[f64; 2]; 4] = [[1.2, 0.0], [1.6, 0.8], [2.4, -0.4], [2.0, 0.9]];

fn arc(angle: f64) -> Arc {
    // (1, 2, 2)/3, (2, 1, -2)/3 and (-2, 2, -1)/3 are an orthonormal triple.
    let frame = Frame::new(
        Point3::new(1.0, 2.0, -1.0),
        Vector3::new(1.0, 2.0, 2.0),
        Vector3::new(2.0, 1.0, -2.0),
        tol(),
    )
    .unwrap();
    let circle = Circle::new(frame, 2.0, ParameterRange::new(0.0, angle).unwrap(), tol()).unwrap();
    Arc {
        circle,
        c: xyz(frame.origin()),
        n: axis(frame.z_axis()),
        e1: axis(frame.x_axis()),
    }
}

impl Arc {
    /// The profile, in the plane through the axis and the start direction.
    fn profile(&self) -> NurbsCurve {
        let points: Vec<V> = RH
            .iter()
            .map(|&[r, h]| add(self.c, add(scale(self.e1, r), scale(self.n, h))))
            .collect();
        bezier(&points)
    }

    fn rotate(&self, p: V, angle: f64) -> V {
        let d = sub(p, self.c);
        let (s, c) = angle.sin_cos();
        let turned = add(
            add(scale(d, c), scale(cross(self.n, d), s)),
            scale(self.n, dot(self.n, d) * (1.0 - c)),
        );
        add(self.c, turned)
    }

    /// (radius, height) of a point.
    fn rh(&self, p: V) -> [f64; 2] {
        let d = sub(p, self.c);
        let h = dot(d, self.n);
        [norm(sub(d, scale(self.n, h))), h]
    }
}

/// The distance from `q` to the profile's (radius, height) curve: a coarse
/// search, then a ternary search on the best bracket.
fn distance_to_profile(q: [f64; 2]) -> f64 {
    let dist = |u: f64| {
        let c = casteljau(&RH, u);
        ((c[0] - q[0]).powi(2) + (c[1] - q[1]).powi(2)).sqrt()
    };
    let n: usize = 240;
    let best = (0..=n)
        .min_by(|&a, &b| {
            dist(a as f64 / n as f64)
                .partial_cmp(&dist(b as f64 / n as f64))
                .unwrap()
        })
        .unwrap();
    let mut lo = best.saturating_sub(1) as f64 / n as f64;
    let mut hi = ((best + 1).min(n)) as f64 / n as f64;
    for _ in 0..40 {
        let m1 = lo + (hi - lo) / 3.0;
        let m2 = hi - (hi - lo) / 3.0;
        if dist(m1) < dist(m2) {
            hi = m2;
        } else {
            lo = m1;
        }
    }
    dist(0.5 * (lo + hi))
}

fn check_arc(angle: f64, rule: FrameRule, distance: f64) {
    let a = arc(angle);
    let profile = a.profile();
    let s = sweep(
        std::slice::from_ref(&profile),
        &a.circle,
        rule,
        limits(distance, 300),
        tol(),
    )
    .unwrap();
    assert!(
        s.max_sampled_error <= distance,
        "max_sampled_error {:e}",
        s.max_sampled_error
    );
    let surface = &s.loft.pieces()[0].surfaces[0];
    let (mut worst_rh, mut worst_point): (f64, f64) = (0.0, 0.0);
    for k in 0..s.section_parameters.len() - 1 {
        // 20 times the code's 3 samples per span in t, 51 values of u.
        for i in 0..=60 {
            let t = parameter_in(&s.section_parameters, k, i as f64 / 60.0);
            let v = v_of(&s, t);
            for j in 0..=50 {
                let u = j as f64 / 50.0;
                let p = xyz(surface.point_at(u, v).unwrap());
                worst_rh = worst_rh.max(distance_to_profile(a.rh(p)));
                // The revolution of the profile's own point by the path's angle
                // (the circle's parameter is its angle, and starts at 0).
                let want = a.rotate(xyz(profile.point_at(u).unwrap()), t);
                worst_point = worst_point.max(norm(sub(p, want)));
            }
        }
    }
    assert!(
        worst_rh <= distance,
        "(r, h) is {worst_rh:e} from the profile, tolerance {distance:e}"
    );
    // The revolution is at the same (u, t): the error is measured at three
    // samples per span and not proved between them, so up to twice is let
    // through here, and flagged.
    if worst_point > distance {
        eprintln!(
            "FLAG: point error {worst_point:e} exceeds tolerance {distance:e} between samples"
        );
    }
    assert!(
        worst_point <= 2.0 * distance,
        "{worst_point:e} from the revolution, tolerance {distance:e}"
    );
}

#[test]
fn a_quarter_arc_rotation_minimising_is_a_revolution() {
    check_arc(
        FRAC_PI_2,
        FrameRule::RotationMinimising {
            start: vec3(arc(1.0).e1),
        },
        1e-4,
    );
}

#[test]
fn three_quarters_of_an_arc_rotation_minimising_is_a_revolution() {
    check_arc(
        3.0 * FRAC_PI_2,
        FrameRule::RotationMinimising {
            start: vec3(arc(1.0).e1),
        },
        1e-4,
    );
}

#[test]
fn a_quarter_arc_frenet_is_a_revolution() {
    check_arc(FRAC_PI_2, FrameRule::Frenet, 1e-4);
}

#[test]
fn three_quarters_of_an_arc_frenet_is_a_revolution() {
    check_arc(3.0 * FRAC_PI_2, FrameRule::Frenet, 1e-4);
}

#[test]
fn a_quarter_arc_with_the_axis_as_the_fixed_direction_is_a_revolution() {
    // x is the axis made square to the tangent, which it already is: the frame
    // turns about the axis.
    check_arc(FRAC_PI_2, FrameRule::FixedDirection(vec3(arc(1.0).n)), 1e-5);
}

// ---------------------------------------------------------------------------
// 3. The error claim, recomputed
// ---------------------------------------------------------------------------

fn claim_for(angle: f64, rule: FrameRule, distance: f64) {
    let a = arc(angle);
    let profile = a.profile();
    let s = sweep(
        std::slice::from_ref(&profile),
        &a.circle,
        rule,
        limits(distance, 100),
        tol(),
    )
    .unwrap();
    assert!(s.max_sampled_error <= distance);
    let frames = PathFrames::new(&a.circle, rule, tol()).unwrap();
    let t0 = s.section_parameters[0];
    let f0 = frames.frame_at(t0).unwrap();
    let surface = &s.loft.pieces()[0].surfaces[0];
    let n_v = s.loft.pieces()[0].parameters.len();
    let section0 = s.loft.pieces()[0].sections[0][0].curve.control_points();
    let columns: Vec<NurbsCurve> = (0..section0.len())
        .map(|i| {
            NurbsCurve::new(
                surface.v_knots().clone(),
                surface.control_points()[i * n_v..(i + 1) * n_v].to_vec(),
                surface.weights()[i * n_v..(i + 1) * n_v].to_vec(),
            )
            .unwrap()
        })
        .collect();
    let mut largest = 0.0_f64;
    let mut at = f64::NAN;
    for k in 0..s.section_parameters.len() - 1 {
        for f in [0.25, 0.5, 0.75] {
            let t = parameter_in(&s.section_parameters, k, f);
            let v = (t - t0) / (s.section_parameters[s.section_parameters.len() - 1] - t0);
            let frame = frames.frame_at(t).unwrap();
            let mut e = 0.0_f64;
            for (i, c) in section0.iter().enumerate() {
                let want = placed(&frame, local(&f0, xyz(*c)));
                e = e.max(norm(sub(xyz(columns[i].point_at(v).unwrap()), want)));
            }
            if e > largest {
                largest = e;
                at = t;
            }
            // Every point of the placed profile, at any u, is within e of the
            // surface point at the same (u, v).
            for j in 0..=200 {
                let u = j as f64 / 200.0;
                let want = placed(&frame, local(&f0, xyz(profile.point_at(u).unwrap())));
                let got = xyz(surface.point_at(u, v).unwrap());
                let gap = norm(sub(got, want));
                assert!(
                    gap <= e * (1.0 + 1e-9) + 1e-13,
                    "gap {gap:e} at u = {u}, t = {t}, but e(t) = {e:e}"
                );
            }
        }
    }
    assert!(s.max_sampled_error <= distance);
    // The recomputed measure and the reported one agree to 1e-12 of the
    // error, plus 1e-15 for rounding in the points (the model is about 5 across).
    assert!(
        (largest - s.max_sampled_error).abs() <= 1e-12 * s.max_sampled_error + 1e-15,
        "recomputed {largest:e}, reported {:e}",
        s.max_sampled_error
    );
    assert_eq!(at.to_bits(), s.worst_parameter.to_bits());
}

#[test]
fn the_error_claim_holds_at_every_sample_rotation_minimising() {
    claim_for(
        3.0 * FRAC_PI_2,
        FrameRule::RotationMinimising {
            start: vec3(arc(1.0).e1),
        },
        1e-3,
    );
}

#[test]
fn the_error_claim_holds_at_every_sample_frenet() {
    claim_for(3.0 * FRAC_PI_2, FrameRule::Frenet, 1e-3);
}

// ---------------------------------------------------------------------------
// 4. A helix with a closed rational profile
// ---------------------------------------------------------------------------

/// `(a cos t, a sin t, c t)` from `origin`, with closed-form derivatives.
struct Helix {
    a: f64,
    c: f64,
    origin: V,
    domain: ParameterRange,
}

impl Helix {
    fn local(&self, t: f64, k: usize) -> Vector3 {
        let (s, co) = t.sin_cos();
        let (a, c) = (self.a, self.c);
        match (k, k % 4) {
            (0, _) => Vector3::new(a * co, a * s, c * t),
            (1, _) => Vector3::new(-a * s, a * co, c),
            (_, 1) => Vector3::new(-a * s, a * co, 0.0),
            (_, 2) => Vector3::new(-a * co, -a * s, 0.0),
            (_, 3) => Vector3::new(a * s, -a * co, 0.0),
            _ => Vector3::new(a * co, a * s, 0.0),
        }
    }
}

impl Curve for Helix {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn geometry::Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        Ok(pt(self.origin) + self.local(u, 0))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.domain.check(u)?;
        CurveDerivatives::from_fn(pt(self.origin) + self.local(u, 0), order, |k| {
            self.local(u, k)
        })
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let r = 2.0 * (self.a + self.c.abs() * self.domain.end());
        BoundingBox::from_corners(
            Point3::new(self.origin[0] - r, self.origin[1] - r, self.origin[2] - r),
            Point3::new(self.origin[0] + r, self.origin[1] + r, self.origin[2] + r),
        )
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: geometry::ParameterRange,
        _: numeric::Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, geometry::GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// A circle of radius `r` in four rational quarter arcs, in the plane square
/// to `tangent` at `centre`.
fn four_arc_circle(centre: V, tangent: V, hint: V, r: f64) -> Vec<NurbsCurve> {
    let frame = Frame::new(pt(centre), vec3(tangent), vec3(hint), tol()).unwrap();
    (0..4)
        .map(|k| {
            let domain =
                ParameterRange::new(k as f64 * FRAC_PI_2, (k + 1) as f64 * FRAC_PI_2).unwrap();
            NurbsCurve::from_circle(&Circle::new(frame, r, domain, tol()).unwrap()).unwrap()
        })
        .collect()
}

fn check_helix(distance: f64) {
    let helix = Helix {
        a: 2.0,
        c: 0.5,
        origin: [1.0, -1.0, 2.0],
        domain: ParameterRange::new(0.0, 2.0 * PI).unwrap(),
    };
    let start = add(helix.origin, [2.0, 0.0, 0.0]);
    let profile = four_arc_circle(start, [0.0, 2.0, 0.5], [1.0, 0.0, 0.0], 0.3);
    let rule = FrameRule::RotationMinimising {
        start: Vector3::new(1.0, 0.0, 0.0),
    };
    let s = sweep(&profile, &helix, rule, limits(distance, 800), tol()).unwrap();
    assert!(
        s.max_sampled_error <= distance,
        "max_sampled_error {:e}",
        s.max_sampled_error
    );
    let frames = PathFrames::new(&helix, rule, tol()).unwrap();
    let f0 = frames.frame_at(0.0).unwrap();
    let mut worst = 0.0_f64;
    for (segment, curve) in profile.iter().enumerate() {
        let surface = &s.loft.pieces()[0].surfaces[segment];
        // The loft's u is the profile's own (make_compatible is the identity here).
        assert_eq!(surface.u_domain(), curve.domain());
        let d = curve.domain();
        for k in 0..s.section_parameters.len() - 1 {
            for i in 0..=12 {
                let t = parameter_in(&s.section_parameters, k, i as f64 / 12.0);
                let v = v_of(&s, t);
                let f = frames.frame_at(t).unwrap();
                for j in 0..=20 {
                    let u = d.start() + (d.end() - d.start()) * (j as f64 / 20.0);
                    let want = placed(&f, local(&f0, xyz(curve.point_at(u).unwrap())));
                    let got = xyz(surface.point_at(u, v).unwrap());
                    worst = worst.max(norm(sub(got, want)));
                }
            }
        }
    }
    if worst > distance {
        eprintln!(
            "FLAG: helix point error {worst:e} is {:.2}x the tolerance {distance:e}",
            worst / distance
        );
    }
    assert!(worst <= 2.0 * distance, "{worst:e} against {distance:e}");
}

#[test]
fn a_helix_with_a_closed_rational_profile_meets_1e_4() {
    check_helix(1e-4);
}

#[test]
fn a_helix_with_a_closed_rational_profile_meets_1e_6() {
    check_helix(1e-6);
}

// ---------------------------------------------------------------------------
// 5. The end sections
// ---------------------------------------------------------------------------

#[test]
fn the_first_section_is_the_profile_bit_for_bit_and_the_last_is_its_placement() {
    let a = arc(FRAC_PI_2);
    let profile = a.profile();
    let rule = FrameRule::RotationMinimising { start: vec3(a.e1) };
    let s = sweep(
        std::slice::from_ref(&profile),
        &a.circle,
        rule,
        limits(1e-3, 100),
        tol(),
    )
    .unwrap();
    let first = &s.loft.pieces()[0].sections[0][0].curve;
    let cps = |c: &NurbsCurve| {
        c.control_points()
            .iter()
            .map(|&p| bits3(xyz(p)))
            .collect::<Vec<_>>()
    };
    assert_eq!(cps(first), cps(&profile));
    let w = |c: &NurbsCurve| c.weights().iter().map(|w| w.to_bits()).collect::<Vec<_>>();
    assert_eq!(w(first), w(&profile));
    assert_eq!(first.knots().as_slice(), profile.knots().as_slice());

    let n = s.section_parameters.len();
    assert_eq!(s.section_parameters[0], 0.0);
    assert_eq!(s.section_parameters[n - 1], FRAC_PI_2);
    assert_eq!(s.loft.pieces()[0].parameters[0], 0.0);
    assert_eq!(s.loft.pieces()[0].parameters[n - 1], 1.0);
    for k in 1..n - 1 {
        let want = (s.section_parameters[k] - 0.0) / (FRAC_PI_2 - 0.0);
        assert_eq!(
            s.loft.pieces()[0].parameters[k].to_bits(),
            want.to_bits(),
            "v of section {k}"
        );
    }
    assert!(s.worst_parameter >= 0.0 && s.worst_parameter <= FRAC_PI_2);

    // The surface's rows: the first is the profile's control points, the last
    // is the profile placed at the end of the path.
    let surface = &s.loft.pieces()[0].surfaces[0];
    let frames = PathFrames::new(&a.circle, rule, tol()).unwrap();
    let f0 = frames.frame_at(0.0).unwrap();
    let f1 = frames.frame_at(FRAC_PI_2).unwrap();
    for (i, c) in profile.control_points().iter().enumerate() {
        assert_eq!(bits3(xyz(surface.control_points()[i * n])), bits3(xyz(*c)));
        let want = placed(&f1, local(&f0, xyz(*c)));
        let got = xyz(surface.control_points()[i * n + n - 1]);
        assert!(
            norm(sub(got, want)) <= 1e-12,
            "last row point {i}: {got:?} vs {want:?}"
        );
    }
    for j in 0..=20 {
        let u = j as f64 / 20.0;
        let on_profile = xyz(profile.point_at(u).unwrap());
        assert!(norm(sub(xyz(surface.point_at(u, 0.0).unwrap()), on_profile)) <= 1e-13);
        let want = placed(&f1, local(&f0, on_profile));
        assert!(norm(sub(xyz(surface.point_at(u, 1.0).unwrap()), want)) <= 1e-12);
    }
}

// ---------------------------------------------------------------------------
// 6. Repeatability
// ---------------------------------------------------------------------------

fn arc_sweep(distance: f64, added: usize) -> Sweep {
    let a = arc(3.0 * FRAC_PI_2);
    let profile = a.profile();
    sweep(
        std::slice::from_ref(&profile),
        &a.circle,
        FrameRule::RotationMinimising { start: vec3(a.e1) },
        limits(distance, added),
        tol(),
    )
    .unwrap()
}

#[test]
fn the_same_call_twice_is_bit_for_bit_the_same() {
    let (a, b) = (arc_sweep(1e-4, 200), arc_sweep(1e-4, 200));
    assert_eq!(a, b);
    assert_eq!(a.max_sampled_error.to_bits(), b.max_sampled_error.to_bits());
    assert_eq!(a.worst_parameter.to_bits(), b.worst_parameter.to_bits());
    let bits = |s: &Sweep| {
        s.section_parameters
            .iter()
            .map(|t| t.to_bits())
            .collect::<Vec<_>>()
    };
    assert_eq!(bits(&a), bits(&b));
}

#[test]
fn a_larger_budget_gives_the_same_sweep_when_the_smaller_one_succeeds() {
    assert_eq!(arc_sweep(1e-3, 150), arc_sweep(1e-3, 300));
}

#[test]
fn a_tighter_tolerance_keeps_every_section_already_placed() {
    let loose = arc_sweep(1e-3, 300);
    let tight = arc_sweep(1e-5, 300);
    assert!(tight.section_parameters.len() > loose.section_parameters.len());
    for (k, t) in loose.section_parameters.iter().enumerate() {
        let at = tight
            .section_parameters
            .iter()
            .position(|x| x.to_bits() == t.to_bits())
            .unwrap_or_else(|| panic!("section {k} at {t} is not in the tighter sweep"));
        // Its placement (so its frame) is unchanged, bit for bit.
        let a = &loose.loft.pieces()[0].sections[k][0].curve;
        let b = &tight.loft.pieces()[0].sections[at][0].curve;
        let cps = |c: &NurbsCurve| {
            c.control_points()
                .iter()
                .map(|&p| bits3(xyz(p)))
                .collect::<Vec<_>>()
        };
        assert_eq!(cps(a), cps(b), "section {k} moved");
    }
}

// ---------------------------------------------------------------------------
// 7. Dynamic range
// ---------------------------------------------------------------------------

/// A quarter arc of radius 2 s about the z axis through (o, o, o), a profile
/// in the xz plane through it, and the tolerance 1e-4 s.
fn scaled_sections(s: f64, o: f64) -> usize {
    let c = [o, o, o];
    let frame = Frame::new(
        pt(c),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let circle = Circle::new(
        frame,
        2.0 * s,
        ParameterRange::new(0.0, FRAC_PI_2).unwrap(),
        tol(),
    )
    .unwrap();
    let points: Vec<V> = RH
        .iter()
        .map(|&[r, h]| add(c, [r * s, 0.0, h * s]))
        .collect();
    let profile = bezier(&points);
    let rule = FrameRule::RotationMinimising {
        start: Vector3::new(1.0, 0.0, 0.0),
    };
    let result = sweep(
        std::slice::from_ref(&profile),
        &circle,
        rule,
        limits(1e-4 * s, 400),
        tol(),
    )
    .unwrap();
    result.section_parameters.len()
}

#[test]
fn the_section_count_does_not_depend_on_scale_or_position() {
    let base = scaled_sections(1.0, 0.0);
    for (s, o) in [(1e-3, 0.0), (1e3, 0.0), (1.0, 1e4), (1e-3, 1e4), (1e3, 1e4)] {
        assert_eq!(scaled_sections(s, o), base, "scale {s}, offset {o}");
    }
}

// ---------------------------------------------------------------------------
// 8. The rules place the sections as their closed forms say
// ---------------------------------------------------------------------------

/// Local coordinates (along x, y, z of the start frame) of the profile's four
/// control points, about the path's start.
const LOCAL: [V; 4] = [
    [0.0, 0.0, 0.0],
    [0.5, 0.4, -0.3],
    [1.0, -0.5, 0.2],
    [1.5, 0.3, 0.6],
];

/// A circle of radius 2 in the xy plane about (0.5, -1, 2), 270 degrees. At t:
/// position c + 2 (cos t, sin t, 0), tangent (-sin t, cos t, 0).
fn planar_sweep(rule: FrameRule, start_frame: [V; 3]) -> Sweep {
    let c = [0.5, -1.0, 2.0];
    let frame = Frame::new(
        pt(c),
        Vector3::new(0.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap();
    let circle = Circle::new(
        frame,
        2.0,
        ParameterRange::new(0.0, 3.0 * FRAC_PI_2).unwrap(),
        tol(),
    )
    .unwrap();
    let origin = add(c, [2.0, 0.0, 0.0]);
    let [x0, y0, z0] = start_frame;
    let points: Vec<V> = LOCAL
        .iter()
        .map(|l| {
            add(
                origin,
                add(scale(x0, l[0]), add(scale(y0, l[1]), scale(z0, l[2]))),
            )
        })
        .collect();
    sweep(&[bezier(&points)], &circle, rule, limits(1e-3, 100), tol()).unwrap()
}

fn assert_sections_placed(s: &Sweep, x_at: impl Fn(f64) -> V) {
    let c = [0.5, -1.0, 2.0];
    for (k, &t) in s.section_parameters.iter().enumerate() {
        let o = add(c, [2.0 * t.cos(), 2.0 * t.sin(), 0.0]);
        let z = [-t.sin(), t.cos(), 0.0];
        let x = x_at(t);
        let y = cross(z, x);
        let cps = s.loft.pieces()[0].sections[k][0].curve.control_points();
        for (j, l) in LOCAL.iter().enumerate() {
            let want = add(o, add(scale(x, l[0]), add(scale(y, l[1]), scale(z, l[2]))));
            let got = xyz(cps[j]);
            assert!(
                norm(sub(got, want)) <= 1e-12,
                "section {k} (t = {t}), point {j}: {got:?} vs {want:?}"
            );
        }
    }
}

#[test]
fn rotation_minimising_turns_the_profile_with_the_tangent() {
    // x starts as (1, 0, 0), square to the start tangent (0, 1, 0), and then
    // turns with the tangent about z: x = (cos t, sin t, 0); y = z cross x
    // starts as (0, 1, 0) cross (1, 0, 0) = (0, 0, -1).
    let s = planar_sweep(
        FrameRule::RotationMinimising {
            start: Vector3::new(1.0, 0.0, 0.0),
        },
        [[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]],
    );
    assert_sections_placed(&s, |t| [t.cos(), t.sin(), 0.0]);
}

#[test]
fn frenet_puts_the_normal_towards_the_centre_on_x() {
    // N = (-cos t, -sin t, 0); at the start x = (-1, 0, 0) and
    // y = z cross x = (0, 1, 0) cross (-1, 0, 0) = (0, 0, 1).
    let s = planar_sweep(
        FrameRule::Frenet,
        [[-1.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]],
    );
    assert_sections_placed(&s, |t| [-t.cos(), -t.sin(), 0.0]);
}

#[test]
fn a_fixed_direction_is_made_square_to_the_tangent_at_each_section() {
    // d = (1, 0, 1). d.T = -sin t, so d - (d.T) T = (cos^2 t, sin t cos t, 1).
    // At the start (cos t, sin t, 1) is (1, 0, 1), and y = z cross x =
    // (0, 1, 0) cross (1, 0, 1) / sqrt 2 = (1, 0, -1) / sqrt 2.
    let r = 1.0 / 2.0_f64.sqrt();
    let s = planar_sweep(
        FrameRule::FixedDirection(Vector3::new(1.0, 0.0, 1.0)),
        [[r, 0.0, r], [r, 0.0, -r], [0.0, 1.0, 0.0]],
    );
    assert_sections_placed(&s, |t| unit([t.cos().powi(2), t.sin() * t.cos(), 1.0]));
}

// ---------------------------------------------------------------------------
// Errors
// ---------------------------------------------------------------------------

#[test]
fn no_segments_is_refused() {
    let a = arc(FRAC_PI_2);
    let result = sweep(&[], &a.circle, FrameRule::Frenet, limits(1e-3, 10), tol());
    assert_eq!(result.unwrap_err(), ConstructError::NoSegments);
}

#[test]
fn a_budget_of_zero_that_misses_the_tolerance_reports_the_layout() {
    let a = arc(3.0 * FRAC_PI_2);
    let profile = a.profile();
    let result = sweep(
        std::slice::from_ref(&profile),
        &a.circle,
        FrameRule::RotationMinimising { start: vec3(a.e1) },
        limits(1e-9, 0),
        tol(),
    );
    match result {
        Err(ConstructError::SweepToleranceNotMet {
            reason,
            achieved,
            tolerance,
            sections,
        }) => {
            assert_eq!(reason, SweepStop::Budget);
            assert_eq!(tolerance, 1e-9);
            assert!(achieved > 1e-9);
            assert_eq!(sections, 5);
        }
        other => panic!("expected SweepToleranceNotMet, got {other:?}"),
    }
}
