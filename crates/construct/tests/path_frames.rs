//! Frames along a whole path: the rotation-minimising default, the fixed
//! direction and Frenet through [`PathFrames`], and the sampling rule that
//! fixes where the rotation-minimising frames are stored.
//!
//! Oracles: the helix, whose rotation-minimising frame has a closed form;
//! planar paths, whose frame turns with the tangent only; the free functions
//! of the pointwise frames; and the sampling rule itself, which the spec gives
//! step by step (so the stored chain can be rebuilt here, bit for bit).

use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Ellipse, Frame, GeometryError, Line,
    ParameterRange, Point3, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{
    FrameError, FrameRule, INITIAL_STEPS_PER_PIECE, MAX_STEPS, PathFrames, STEP_ERROR,
    double_reflection, fixed_direction_frame, frenet_frame,
};
use std::any::Any;
use std::f64::consts::PI;

fn tol() -> Tolerance {
    Tolerance::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

fn angle(a: Vector3, b: Vector3) -> f64 {
    a.cross(b).length().atan2(a.dot(b))
}

fn max_diff(a: Vector3, b: Vector3) -> f64 {
    (a.x - b.x)
        .abs()
        .max((a.y - b.y).abs())
        .max((a.z - b.z).abs())
}

fn bits(f: &Frame) -> [u64; 12] {
    let o = f.origin();
    let mut out = [
        o.x.to_bits(),
        o.y.to_bits(),
        o.z.to_bits(),
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
        0,
    ];
    for (k, a) in [f.x_axis(), f.y_axis(), f.z_axis()].into_iter().enumerate() {
        out[3 + 3 * k] = a.x.to_bits();
        out[4 + 3 * k] = a.y.to_bits();
        out[5 + 3 * k] = a.z.to_bits();
    }
    out
}

fn sample_bits(samples: &[f64]) -> Vec<u64> {
    samples.iter().map(|s| s.to_bits()).collect()
}

/// `(a cos u, a sin u, c u)` from `origin`, with closed-form derivatives.
struct Helix {
    a: f64,
    c: f64,
    origin: Point3,
    domain: ParameterRange,
}

impl Helix {
    fn new(a: f64, c: f64, origin: Point3, turns: f64) -> Self {
        Self {
            a,
            c,
            origin,
            domain: ParameterRange::new(0.0, turns * 2.0 * PI).unwrap(),
        }
    }

    fn end(&self) -> f64 {
        self.domain.end()
    }

    fn speed(&self) -> f64 {
        self.a.hypot(self.c)
    }

    fn local(&self, u: f64, k: usize) -> Vector3 {
        let (s, co) = u.sin_cos();
        let (a, c) = (self.a, self.c);
        match (k, k % 4) {
            (0, _) => v(a * co, a * s, c * u),
            (1, _) => v(-a * s, a * co, c),
            (_, 1) => v(-a * s, a * co, 0.0),
            (_, 2) => v(-a * co, -a * s, 0.0),
            (_, 3) => v(a * s, -a * co, 0.0),
            _ => v(a * co, a * s, 0.0),
        }
    }

    /// The Frenet normal, towards the axis.
    fn normal(&self, u: f64) -> Vector3 {
        v(-u.cos(), -u.sin(), 0.0)
    }

    fn binormal(&self, u: f64) -> Vector3 {
        (self.local(u, 1) * (1.0 / self.speed())).cross(self.normal(u))
    }

    /// The closed-form rotation-minimising x axis for the start x equal to the
    /// Frenet normal at 0: measured from N towards B the angle is
    /// `phi(u) = -tau s(u)`, `tau = c / (a^2 + c^2)`, `s = u sqrt(a^2 + c^2)`.
    fn rmf_x(&self, u: f64) -> Vector3 {
        let tau = self.c / (self.a * self.a + self.c * self.c);
        let phi = -tau * (u * self.speed());
        self.normal(u) * phi.cos() + self.binormal(u) * phi.sin()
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
        Ok(self.origin + self.local(u, 0))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.domain.check(u)?;
        CurveDerivatives::from_fn(self.origin + self.local(u, 0), order, |k| self.local(u, k))
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let r = 2.0 * (self.a + self.c.abs() * self.end());
        BoundingBox::from_corners(
            p(self.origin.x - r, self.origin.y - r, self.origin.z - r),
            p(self.origin.x + r, self.origin.y + r, self.origin.z + r),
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

fn rmf(start: Vector3) -> FrameRule {
    FrameRule::RotationMinimising { start }
}

/// Parameters to ask: every sample, the midpoint of every interval, and two
/// other fractions of it.
fn probes(samples: &[f64]) -> Vec<f64> {
    let mut out = samples.to_vec();
    for w in samples.windows(2) {
        for f in [0.5, 0.2, 0.9] {
            out.push(w[0] + (w[1] - w[0]) * f);
        }
    }
    out
}

fn steps(frames: &PathFrames) -> usize {
    frames.samples().len() - 1
}

// ---------------------------------------------------------------------------
// The helix: closed form, at the samples and between them
// ---------------------------------------------------------------------------

/// The worst angle to the closed form over `probes`, for 2 turns.
fn helix_worst_error(helix: &Helix) -> (f64, usize) {
    let frames = PathFrames::new(helix, rmf(helix.normal(0.0)), tol()).unwrap();
    let mut worst: f64 = 0.0;
    for u in probes(frames.samples()) {
        let f = frames.frame_at(u).unwrap();
        worst = worst.max(angle(f.x_axis(), helix.rmf_x(u)));
    }
    (worst, steps(&frames))
}

#[test]
fn the_helix_frame_matches_the_closed_form_to_5e_minus_10() {
    // Measured by the prototype with the rule: a = c = 1: 1024 steps and 7.0e-11
    // rad; c = 0.2 a: 512 steps and 4.6e-11; c = 5 a: 512 steps and 2.3e-10;
    // a = 0.01, c = 1: 256 steps and 1.0e-11. Same to two digits far from the
    // origin.
    let cases = [
        (1.0, 1.0, p(0.0, 0.0, 0.0), 1024),
        (1.0, 0.2, p(0.0, 0.0, 0.0), 512),
        (1.0, 5.0, p(0.0, 0.0, 0.0), 512),
        (0.01, 1.0, p(0.0, 0.0, 0.0), 256),
        (1.0, 1.0, p(1.0e4, -2.0e4, 3.0e4), 1024),
    ];
    for (a, c, origin, expected_steps) in cases {
        let (worst, n) = helix_worst_error(&Helix::new(a, c, origin, 2.0));
        assert!(
            worst < 5e-10,
            "a = {a}, c = {c}, origin {origin:?}: {worst:e} rad"
        );
        assert_eq!(n, expected_steps, "a = {a}, c = {c}: step count");
    }
}

#[test]
fn a_helix_whose_intervals_hold_whole_turns_is_still_resolved() {
    // 8 and 16 turns: each of the four initial intervals holds a whole number
    // of turns, and so does its half, so a single step and two half steps see
    // the same tangent and a chord along the axis. An estimate built from those
    // two alone reads zero twist and accepts the interval, which leaves the
    // frames meaningless (4 steps for 8 turns). The frames must stay on the
    // closed form: the error scales with the length, 7e-11 per two turns for
    // a = c.
    for turns in [8.0, 16.0] {
        let helix = Helix::new(1.0, 1.0, p(0.0, 0.0, 0.0), turns);
        let (worst, n) = helix_worst_error(&helix);
        assert!(
            worst < 5e-10 * (turns / 2.0),
            "{turns} turns: {worst:e} rad in {n} steps"
        );
        assert!(n >= 2048, "{turns} turns: only {n} steps");
    }
}

#[test]
fn the_error_is_not_zero_so_the_oracle_is_not_vacuous() {
    // The helix does twist: 2 turns of c = a turn the frame by
    // c * 4 pi / sqrt(2) = 8.9 rad relative to Frenet. A frame that ignored the
    // twist (constant in the Frenet frame) is far from the closed form.
    let helix = Helix::new(1.0, 1.0, p(0.0, 0.0, 0.0), 2.0);
    let end = helix.end();
    let frenet = frenet_frame(&helix, end, tol()).unwrap();
    assert!(angle(frenet.x_axis(), helix.rmf_x(end)) > 1.0);
}

#[test]
fn the_constants_are_the_ones_the_rule_is_built_on() {
    assert_eq!(INITIAL_STEPS_PER_PIECE, 4);
    assert_eq!(STEP_ERROR, 1e-12);
    assert_eq!(MAX_STEPS, 1 << 18);
}

// ---------------------------------------------------------------------------
// Plane paths: the frame turns with the tangent only
// ---------------------------------------------------------------------------

fn tilted() -> Frame {
    Frame::new(p(1.0, 2.0, 3.0), v(1.0, 2.0, 2.0), v(2.0, 1.0, -2.0), tol()).unwrap()
}

/// A planar cubic spline with `spans` smooth C1 spans in the plane through
/// (1, 2, 3) with normal (1, 2, 2): control points
/// `O + a (2, 1, -2) + b (-2, 2, -1)` for integer (a, b), so the net is exactly
/// planar. Interior knots are doubled (C1, tangent continuous). The curvature
/// changes sign within each span.
fn planar_spans(spans: usize) -> NurbsCurve {
    assert!((1..=3).contains(&spans));
    let pairs = [
        (0.0, 0.0),
        (1.0, 2.0),
        (2.0, -2.0),
        (3.0, 0.0),
        (4.0, 3.0),
        (5.0, -1.0),
        (6.0, 2.0),
        (7.0, 0.0),
    ];
    // spans = 1: 4 points, knots 0 0 0 0 1 1 1 1.
    // spans = k: 4 + 2 (k - 1) points; interior knots 1..k-1 twice.
    let count = 4 + 2 * (spans - 1);
    let mut knots = vec![0.0; 4];
    for k in 1..spans {
        knots.extend([k as f64, k as f64]);
    }
    knots.extend(vec![spans as f64; 4]);
    let points = pairs[..count]
        .iter()
        .map(|&(a, b)| {
            p(
                1.0 + 2.0 * a - 2.0 * b,
                2.0 + a + 2.0 * b,
                3.0 - 2.0 * a - b,
            )
        })
        .collect();
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, vec![1.0; count]).unwrap()
}

fn plane_normal() -> Vector3 {
    v(1.0, 2.0, 2.0).normalized().unwrap()
}

/// With the start x in the plane (the normal crossed with the tangent), every
/// frame has the axis square to the plane equal to the normal and x in the
/// plane, turning with the tangent: x = n x T.
#[track_caller]
fn assert_plane_path(path: &dyn Curve, normal: Vector3) {
    let t = tol();
    let u0 = path.domain().start();
    let start = normal.cross(path.tangent(u0, t).unwrap());
    let frames = PathFrames::new(path, rmf(start), t).unwrap();
    for u in probes(frames.samples()) {
        let f = frames.frame_at(u).unwrap();
        let tangent = path.tangent(u, t).unwrap();
        assert!(
            max_diff(f.y_axis(), normal) < 2e-15,
            "u = {u}: y = {:?}",
            f.y_axis()
        );
        assert!(
            f.x_axis().dot(normal).abs() < 2e-15,
            "u = {u}: x left the plane"
        );
        assert!(
            max_diff(f.x_axis(), normal.cross(tangent)) < 5e-15,
            "u = {u}: x is not n x T"
        );
    }
}

#[test]
fn a_circle_turns_with_the_tangent_only() {
    let frame = tilted();
    let circle = Circle::new(frame, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    assert_plane_path(&circle, frame.z_axis());
}

#[test]
fn an_ellipse_turns_with_the_tangent_only() {
    let frame = tilted();
    let ellipse = Ellipse::new(frame, 3.0, 1.5, ParameterRange::FULL_TURN, tol()).unwrap();
    assert_plane_path(&ellipse, frame.z_axis());
}

#[test]
fn a_planar_spline_turns_with_the_tangent_only_across_its_inflections() {
    for spans in 1..=3 {
        assert_plane_path(&planar_spans(spans), plane_normal());
    }
}

#[test]
fn frenet_flips_across_an_inflection_where_the_rotation_minimising_frame_does_not() {
    let curve = planar_spans(1);
    // The curvature changes sign: the principal normal, and so the binormal,
    // reverses between the two bends. y is the binormal for Frenet.
    let early = frenet_frame(&curve, 0.1, tol()).unwrap();
    let late = frenet_frame(&curve, 0.9, tol()).unwrap();
    assert!(
        early.y_axis().dot(late.y_axis()) < -0.999,
        "Frenet y should flip"
    );

    let start = plane_normal().cross(curve.tangent(0.0, tol()).unwrap());
    let frames = PathFrames::new(&curve, rmf(start), tol()).unwrap();
    let a = frames.frame_at(0.1).unwrap();
    let b = frames.frame_at(0.9).unwrap();
    assert!(
        a.y_axis().dot(b.y_axis()) > 0.999,
        "the rotation-minimising y does not flip"
    );
}

#[test]
fn a_planar_closed_path_comes_back_to_its_start_frame() {
    // A plane curve has no holonomy: a full turn of a circle returns x.
    let frame = tilted();
    let circle = Circle::new(frame, 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let start = frame.z_axis().cross(circle.tangent(0.0, tol()).unwrap());
    let frames = PathFrames::new(&circle, rmf(start), tol()).unwrap();
    let first = frames.frame_at(0.0).unwrap();
    let last = frames.frame_at(2.0 * PI).unwrap();
    assert!(max_diff(first.x_axis(), last.x_axis()) < 1e-14);
    assert!(max_diff(first.y_axis(), last.y_axis()) < 1e-14);
}

// ---------------------------------------------------------------------------
// Bit-for-bit repeatability
// ---------------------------------------------------------------------------

fn twisted_spline() -> NurbsCurve {
    // A non-planar cubic with five spans and simple knots (C2): four breaks.
    let points: Vec<Point3> = (0..8)
        .map(|i| {
            let t = i as f64;
            p(3.0 * t.cos(), 3.0 * t.sin(), 1.5 * t)
        })
        .collect();
    NurbsCurve::new(
        KnotVector::new(
            3,
            vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 5.0, 5.0, 5.0],
        )
        .unwrap(),
        points,
        vec![1.0; 8],
    )
    .unwrap()
}

#[test]
fn two_constructions_from_the_same_input_agree_bit_for_bit() {
    let helix = Helix::new(2.0, 1.0, p(5.0, 1.0, -3.0), 2.0);
    let start = v(0.3, -1.0, 0.2);
    let one = PathFrames::new(&helix, rmf(start), tol()).unwrap();
    let two = PathFrames::new(&helix, rmf(start), tol()).unwrap();
    assert_eq!(sample_bits(one.samples()), sample_bits(two.samples()));
    for u in probes(one.samples()) {
        assert_eq!(
            bits(&one.frame_at(u).unwrap()),
            bits(&two.frame_at(u).unwrap()),
            "u = {u}"
        );
    }
}

#[test]
fn a_frame_does_not_depend_on_which_parameters_were_asked_before() {
    let curve = twisted_spline();
    let start = v(0.2, 0.1, 1.0);
    let quiet = PathFrames::new(&curve, rmf(start), tol()).unwrap();
    let busy = PathFrames::new(&curve, rmf(start), tol()).unwrap();

    let all = probes(quiet.samples());
    // `quiet` is asked once each, ascending; `busy` first descending, then in a
    // scrambled order, with repeats.
    let reference: Vec<[u64; 12]> = all
        .iter()
        .map(|&u| bits(&quiet.frame_at(u).unwrap()))
        .collect();
    for &u in all.iter().rev() {
        busy.frame_at(u).unwrap();
    }
    for i in 0..all.len() {
        let j = (i * 7 + 3) % all.len();
        assert_eq!(
            bits(&busy.frame_at(all[j]).unwrap()),
            reference[j],
            "u = {}",
            all[j]
        );
    }
    // And `quiet` itself, asked again after everything else.
    for (u, expected) in all.iter().zip(&reference) {
        assert_eq!(&bits(&quiet.frame_at(*u).unwrap()), expected, "u = {u}");
    }
}

#[test]
fn the_stored_frames_are_the_start_frame_and_the_double_reflection_chain() {
    // The spec gives the chain: the first sample's frame is
    // Frame::new(P, T, start), each later one a double reflection from the
    // previous sample's frame. Rebuilt here from the public functions.
    let curve = twisted_spline();
    let start = v(0.2, 0.1, 1.0);
    let frames = PathFrames::new(&curve, rmf(start), tol()).unwrap();
    let samples = frames.samples().to_vec();
    let mut chain = vec![
        Frame::new(
            curve.evaluate(samples[0]).unwrap(),
            curve.tangent(samples[0], tol()).unwrap(),
            start,
            tol(),
        )
        .unwrap(),
    ];
    for &s in &samples[1..] {
        let prev = *chain.last().unwrap();
        chain.push(
            double_reflection(
                &prev,
                curve.evaluate(s).unwrap(),
                curve.tangent(s, tol()).unwrap(),
                tol(),
            )
            .unwrap(),
        );
    }
    for (i, (s, expected)) in samples.iter().zip(&chain).enumerate() {
        // frame_at at a sample parameter returns the stored frame.
        assert_eq!(
            bits(&frames.frame_at(*s).unwrap()),
            bits(expected),
            "sample {i}"
        );
    }
}

#[test]
fn between_samples_a_frame_is_one_step_from_the_sample_before() {
    let curve = twisted_spline();
    let frames = PathFrames::new(&curve, rmf(v(0.2, 0.1, 1.0)), tol()).unwrap();
    let samples = frames.samples().to_vec();
    for w in samples.windows(2) {
        let stored = frames.frame_at(w[0]).unwrap();
        for f in [0.1, 0.5, 0.97] {
            let u = w[0] + (w[1] - w[0]) * f;
            assert!(w[0] < u && u < w[1]);
            let expected = double_reflection(
                &stored,
                curve.evaluate(u).unwrap(),
                curve.tangent(u, tol()).unwrap(),
                tol(),
            )
            .unwrap();
            assert_eq!(
                bits(&frames.frame_at(u).unwrap()),
                bits(&expected),
                "u = {u}"
            );
        }
    }
}

#[test]
fn the_samples_do_not_depend_on_the_start_vector() {
    let helix = Helix::new(1.0, 1.0, p(0.0, 0.0, 0.0), 2.0);
    let reference = PathFrames::new(&helix, rmf(v(-1.0, 0.0, 0.0)), tol()).unwrap();
    for start in [
        v(0.0, 0.0, 1.0),
        v(1.0, 1.0, 1.0),
        v(0.3, -2.0, 5.0),
        v(-1.0, 0.0, 0.0001),
    ] {
        let other = PathFrames::new(&helix, rmf(start), tol()).unwrap();
        assert_eq!(
            sample_bits(reference.samples()),
            sample_bits(other.samples()),
            "{start:?}"
        );
    }
}

#[test]
fn the_samples_start_and_end_with_the_domain_and_ascend() {
    let curve = twisted_spline();
    let frames = PathFrames::new(&curve, rmf(v(0.2, 0.1, 1.0)), tol()).unwrap();
    let s = frames.samples();
    assert_eq!(s[0], 0.0);
    assert_eq!(*s.last().unwrap(), 5.0);
    assert!(s.windows(2).all(|w| w[0] < w[1]), "strictly ascending");
}

// ---------------------------------------------------------------------------
// Every frame is a frame of the path
// ---------------------------------------------------------------------------

#[track_caller]
fn assert_frames_of_the_path(path: &dyn Curve, frames: &PathFrames) {
    for u in probes(frames.samples()) {
        let f = frames.frame_at(u).unwrap();
        assert_eq!(
            f.origin(),
            path.evaluate(u).unwrap(),
            "u = {u}: origin is evaluate(u)"
        );
        assert!(
            max_diff(f.z_axis(), path.tangent(u, tol()).unwrap()) <= 4e-16,
            "u = {u}: z is the tangent"
        );
        let (x, y, z) = (f.x_axis(), f.y_axis(), f.z_axis());
        for a in [x, y, z] {
            assert!((a.length() - 1.0).abs() < 1e-15, "u = {u}: not unit");
        }
        assert!(x.dot(y).abs() < 1e-15 && y.dot(z).abs() < 1e-15 && z.dot(x).abs() < 1e-15);
        assert!(max_diff(x.cross(y), z) < 1e-15, "u = {u}: not right handed");
    }
}

#[test]
fn every_frame_of_a_helix_is_a_frame_of_the_path() {
    let helix = Helix::new(2.0, 1.0, p(5.0, 1.0, -3.0), 2.0);
    let frames = PathFrames::new(&helix, rmf(v(0.3, -1.0, 0.2)), tol()).unwrap();
    assert_frames_of_the_path(&helix, &frames);
}

#[test]
fn every_frame_of_a_spline_is_a_frame_of_the_path() {
    let curve = twisted_spline();
    let frames = PathFrames::new(&curve, rmf(v(0.2, 0.1, 1.0)), tol()).unwrap();
    assert_frames_of_the_path(&curve, &frames);
    let s = planar_spans(3);
    let planar = PathFrames::new(&s, rmf(v(0.0, 0.0, 1.0)), tol()).unwrap();
    assert_frames_of_the_path(&s, &planar);
}

#[test]
fn a_straight_path_along_any_axis_or_diagonal_has_frames() {
    // Every step's reference frame takes the tangent's smallest axis as its
    // hint. A tangent whose largest component is negative must still pick an
    // axis that is not along it, so the negative axes are tested as well as
    // the positive ones, and the diagonals where every component is equal.
    let cases = [
        (v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        (v(-1.0, 0.0, 0.0), v(0.0, 1.0, 0.0)),
        (v(0.0, 1.0, 0.0), v(0.0, 0.0, 1.0)),
        (v(0.0, -1.0, 0.0), v(0.0, 0.0, 1.0)),
        (v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0)),
        (v(0.0, 0.0, -1.0), v(1.0, 0.0, 0.0)),
        (v(1.0, 1.0, 1.0), v(1.0, -1.0, 0.0)),
        (v(-1.0, -1.0, -1.0), v(1.0, -1.0, 0.0)),
    ];
    for (direction, start) in cases {
        let line = Line::new(
            p(1.0, -2.0, 3.0),
            direction,
            ParameterRange::new(0.0, 2.0).unwrap(),
            tol(),
        )
        .unwrap();
        let frames = PathFrames::new(&line, rmf(start), tol());
        assert!(
            frames.is_ok(),
            "direction {direction:?}: {:?}",
            frames.err()
        );
        let frames = frames.unwrap();
        let unit = direction.normalized().unwrap();
        for u in probes(frames.samples()) {
            let f = frames.frame_at(u).unwrap();
            assert!(
                max_diff(f.z_axis(), unit) <= 4e-16,
                "direction {direction:?}, u = {u}: z is the direction"
            );
            assert!(
                f.x_axis().dot(unit).abs() < 1e-15,
                "direction {direction:?}, u = {u}: x is across the direction"
            );
        }
        assert_frames_of_the_path(&line, &frames);
    }
}

// ---------------------------------------------------------------------------
// Symmetry under reversal
// ---------------------------------------------------------------------------

#[test]
fn reversing_the_path_and_starting_from_the_end_frame_returns_the_start() {
    for curve in [twisted_spline(), planar_spans(2)] {
        let end = curve.domain().end();
        let start = v(0.2, 0.1, 1.0);
        let forward = PathFrames::new(&curve, rmf(start), tol()).unwrap();
        let at_start = forward.frame_at(curve.domain().start()).unwrap();
        let at_end = forward.frame_at(end).unwrap();

        let reversed = curve.reversed().unwrap();
        let back = PathFrames::new(&reversed, rmf(at_end.x_axis()), tol()).unwrap();
        let home = back.frame_at(reversed.domain().end()).unwrap();
        // The reversed path ends where the forward one started, going the
        // other way: same x, opposite z.
        assert!(
            max_diff(home.x_axis(), at_start.x_axis()) < 1e-9,
            "{:?} vs {:?}",
            home.x_axis(),
            at_start.x_axis()
        );
        assert!(max_diff(home.z_axis(), v(0.0, 0.0, 0.0) - at_start.z_axis()) < 1e-9);
    }
}

// ---------------------------------------------------------------------------
// The step counts
// ---------------------------------------------------------------------------

#[test]
fn a_line_has_four_steps() {
    let line = Line::new(
        p(1.0, 2.0, 3.0),
        v(1.0, -1.0, 2.0),
        ParameterRange::new(0.0, 10.0).unwrap(),
        tol(),
    )
    .unwrap();
    let frames = PathFrames::new(&line, rmf(v(0.0, 0.0, 1.0)), tol()).unwrap();
    assert_eq!(steps(&frames), 4);
    assert_eq!(frames.samples(), &[0.0, 2.5, 5.0, 7.5, 10.0]);
    // The x axis does not move along a line.
    let first = frames.frame_at(0.0).unwrap().x_axis();
    for u in [1.0, 5.0, 10.0] {
        assert!(max_diff(frames.frame_at(u).unwrap().x_axis(), first) < 1e-15);
    }
}

#[test]
fn a_circle_has_four_steps() {
    let circle = Circle::new(tilted(), 2.0, ParameterRange::FULL_TURN, tol()).unwrap();
    let frames = PathFrames::new(&circle, rmf(v(0.0, 0.0, 1.0)), tol()).unwrap();
    assert_eq!(steps(&frames), 4);
    let lo = 0.0;
    let hi = ParameterRange::FULL_TURN.end();
    let expected: Vec<f64> = [0.0, 1.0, 2.0, 3.0, 4.0]
        .iter()
        .map(|&k| {
            if k == 4.0 {
                hi
            } else {
                lo + (hi - lo) * (k / 4.0)
            }
        })
        .collect();
    assert_eq!(sample_bits(frames.samples()), sample_bits(&expected));
}

#[test]
fn a_planar_spline_of_k_smooth_spans_has_4k_steps_with_every_break_among_them() {
    for spans in 1..=3usize {
        let curve = planar_spans(spans);
        let frames = PathFrames::new(&curve, rmf(v(0.0, 0.0, 1.0)), tol()).unwrap();
        assert_eq!(
            steps(&frames),
            INITIAL_STEPS_PER_PIECE * spans,
            "{spans} spans"
        );
        for brk in curve.breaks() {
            assert!(
                frames
                    .samples()
                    .iter()
                    .any(|s| s.to_bits() == brk.to_bits()),
                "break {brk} is not a sample"
            );
        }
        // Each piece [k, k + 1] is cut at lo + (hi - lo) * (j / 4).
        let mut expected = vec![0.0];
        for k in 0..spans {
            let (lo, hi) = (k as f64, (k + 1) as f64);
            expected.extend((1..=3).map(|j| lo + (hi - lo) * (j as f64 / 4.0)));
            expected.push(hi);
        }
        assert_eq!(
            sample_bits(frames.samples()),
            sample_bits(&expected),
            "{spans} spans"
        );
    }
}

#[test]
fn a_spline_with_simple_interior_knots_keeps_every_break() {
    let curve = twisted_spline();
    assert_eq!(curve.breaks(), vec![1.0, 2.0, 3.0, 4.0]);
    let frames = PathFrames::new(&curve, rmf(v(0.2, 0.1, 1.0)), tol()).unwrap();
    for brk in curve.breaks() {
        assert!(
            frames
                .samples()
                .iter()
                .any(|s| s.to_bits() == brk.to_bits()),
            "{brk}"
        );
    }
    assert!(steps(&frames) >= 5 * INITIAL_STEPS_PER_PIECE);
}

#[test]
fn scaling_the_helix_does_not_change_the_number_of_samples() {
    // The estimate is the angle between two frames: it does not depend on the
    // size of the path, so the rule is scale-free.
    for (a, c) in [(1.0, 1.0), (1.0, 0.2), (1.0, 5.0)] {
        let count = |scale: f64| {
            let helix = Helix::new(a * scale, c * scale, p(0.0, 0.0, 0.0), 2.0);
            let frames = PathFrames::new(&helix, rmf(v(-1.0, 0.0, 0.0)), tol()).unwrap();
            steps(&frames)
        };
        let unit = count(1.0);
        assert_eq!(count(1e-3), unit, "a = {a}, c = {c}, scale 1e-3");
        assert_eq!(count(1e3), unit, "a = {a}, c = {c}, scale 1e3");
    }
}

// ---------------------------------------------------------------------------
// The other rules through PathFrames
// ---------------------------------------------------------------------------

#[test]
fn fixed_direction_through_path_frames_is_the_free_function() {
    let helix = Helix::new(2.0, 1.0, p(5.0, 1.0, -3.0), 2.0);
    let d = v(0.3, -0.5, 2.0);
    let frames = PathFrames::new(&helix, FrameRule::FixedDirection(d), tol()).unwrap();
    assert!(frames.samples().is_empty());
    for u in [0.0, 0.3, 2.0, 5.5, helix.end()] {
        assert_eq!(
            bits(&frames.frame_at(u).unwrap()),
            bits(&fixed_direction_frame(&helix, u, d, tol()).unwrap()),
            "u = {u}"
        );
    }
}

#[test]
fn frenet_through_path_frames_is_the_free_function() {
    let helix = Helix::new(2.0, 1.0, p(5.0, 1.0, -3.0), 2.0);
    let frames = PathFrames::new(&helix, FrameRule::Frenet, tol()).unwrap();
    assert!(frames.samples().is_empty());
    for u in [0.0, 0.3, 2.0, 5.5, helix.end()] {
        assert_eq!(
            bits(&frames.frame_at(u).unwrap()),
            bits(&frenet_frame(&helix, u, tol()).unwrap()),
            "u = {u}"
        );
    }
}

#[test]
fn a_line_is_fine_for_rotation_minimising_and_fixed_direction_but_not_frenet() {
    let line = Line::new(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        ParameterRange::new(0.0, 10.0).unwrap(),
        tol(),
    )
    .unwrap();

    let by_rmf = PathFrames::new(&line, rmf(v(0.0, 1.0, 0.0)), tol()).unwrap();
    let by_fixed =
        PathFrames::new(&line, FrameRule::FixedDirection(v(0.0, 0.0, 1.0)), tol()).unwrap();
    let by_frenet = PathFrames::new(&line, FrameRule::Frenet, tol()).unwrap();
    assert!(by_frenet.samples().is_empty());

    assert!(max_diff(by_rmf.frame_at(4.0).unwrap().x_axis(), v(0.0, 1.0, 0.0)) < 1e-15);
    assert_eq!(by_fixed.frame_at(4.0).unwrap().x_axis(), v(0.0, 0.0, 1.0));
    for u in [0.0, 4.0, 10.0] {
        assert_eq!(
            by_frenet.frame_at(u),
            Err(FrameError::NoCurvature { parameter: u })
        );
    }
}
