//! Frames where the step that carries them is only rounding: a parameter an ulp
//! or so past a sample, breaks an ulp apart, a path that comes back to a point
//! it has left, a bend smaller than the tolerance.
//!
//! Oracle: the rotation-minimising equation `x' = -(x . T') T`, integrated here
//! by the fourth-order Runge-Kutta rule from the path's derivatives, and the
//! definitions of the two pointwise rules.

use construct::{FrameRule, PathFrames, SweepLimits, double_reflection, sweep};
use fit::FitTolerance;
use geometry::{
    BoundingBox, Circle, Curve, CurveDerivatives, Frame, GeometryError, Line, ParameterRange,
    Point3, Vector3,
};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use std::any::Any;
use std::f64::consts::TAU;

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

/// Where the paths are put: at the origin and 100 mm, 10 m and 1 km from it.
const DISTANCES: [f64; 4] = [0.0, 100.0, 1.0e4, 1.0e6];

fn place(distance: f64) -> Point3 {
    p(0.48 * distance, -0.6 * distance, 0.64 * distance)
}

/// The `k`th derivative of a curve's offset at `u`.
type Local = fn(f64, usize) -> Vector3;

/// A curve of the test, given by its offset from `origin`.
struct Custom<L = Local> {
    origin: Point3,
    domain: ParameterRange,
    local: L,
}

impl<L: Fn(f64, usize) -> Vector3 + 'static> Curve for Custom<L> {
    fn moved(
        &self,
        _: &geometry::RigidTransform,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("not moved in this test")
    }

    fn domain(&self) -> ParameterRange {
        self.domain
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.domain.check(u)?;
        Ok(self.origin + (self.local)(u, 0))
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        CurveDerivatives::from_fn(self.evaluate(u)?, order, |k| (self.local)(u, k))
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        let o = self.origin;
        BoundingBox::from_corners(
            p(o.x - 1e5, o.y - 1e5, o.z - 1e5),
            p(o.x + 1e5, o.y + 1e5, o.z + 1e5),
        )
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn restricted(
        &self,
        _: ParameterRange,
        _: Tolerance,
    ) -> Result<std::sync::Arc<dyn Curve + Send + Sync>, GeometryError> {
        unimplemented!("not restricted in this test")
    }
}

/// Radius 10, rise 3 per radian.
fn helix_local(u: f64, k: usize) -> Vector3 {
    let (s, c) = u.sin_cos();
    let rise = match k {
        0 => 3.0 * u,
        1 => 3.0,
        _ => 0.0,
    };
    let (x, y) = match k % 4 {
        0 => (c, s),
        1 => (-s, c),
        2 => (-c, -s),
        _ => (s, -c),
    };
    v(10.0 * x, 10.0 * y, rise)
}

fn helix(distance: f64) -> Custom {
    Custom {
        origin: place(distance),
        domain: ParameterRange::new(0.0, 0.7 * TAU).unwrap(),
        local: helix_local,
    }
}

fn arc(distance: f64) -> Circle {
    let frame = Frame::new(place(distance), v(1.0, 2.0, 2.0), v(2.0, 1.0, -2.0), tol()).unwrap();
    Circle::new(frame, 10.0, ParameterRange::new(0.3, 4.0).unwrap(), tol()).unwrap()
}

fn line(distance: f64) -> Line {
    Line::new(
        place(distance),
        v(2.0, 3.0, 6.0),
        ParameterRange::new(0.0, 12.0).unwrap(),
        tol(),
    )
    .unwrap()
}

fn spline_with_knots(distance: f64, interior: [f64; 4]) -> NurbsCurve {
    let o = place(distance);
    let points = (0..8)
        .map(|i| {
            let t = f64::from(i);
            p(
                o.x + 3.0 * t.cos(),
                o.y + 3.0 * t.sin(),
                o.z + 1.5 * t + 0.1 * t * t,
            )
        })
        .collect();
    let mut knots = vec![0.0; 4];
    knots.extend(interior);
    knots.extend([5.0; 4]);
    NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, vec![1.0; 8]).unwrap()
}

/// The unit tangent and its derivative by the parameter.
fn tangent_and_rate(path: &dyn Curve, u: f64) -> (Vector3, Vector3) {
    let d = path.derivatives(u, 2).unwrap();
    let first = d.get(1).unwrap();
    let speed = first.length();
    let t = first * (1.0 / speed);
    let second = d.get(2).unwrap();
    (t, (second - t * second.dot(t)) * (1.0 / speed))
}

/// The rotation-minimising `x` at each of `parameters`, ascending, from `start`.
fn integrated(path: &dyn Curve, start: Vector3, parameters: &[f64]) -> Vec<Vector3> {
    let largest = path.domain().length() / 4000.0;
    integrated_by(path, start, parameters, |_| largest)
}

/// [`integrated`] with the longest step allowed from each parameter.
fn integrated_by(
    path: &dyn Curve,
    start: Vector3,
    parameters: &[f64],
    largest: impl Fn(f64) -> f64,
) -> Vec<Vector3> {
    let domain = path.domain();
    let rate = |u: f64, x: Vector3| {
        let (t, dt) = tangent_and_rate(path, u);
        t * -x.dot(dt)
    };
    let square = |u: f64, x: Vector3| {
        let t = tangent_and_rate(path, u).0;
        (x - t * x.dot(t)).normalized().unwrap()
    };
    let breaks = path.breaks();
    let mut u = domain.start();
    let mut x = square(u, start);
    let mut out = Vec::new();
    for &target in parameters {
        while u < target {
            let mut next = (u + largest(u)).min(target);
            if let Some(&b) = breaks.iter().find(|&&b| u < b && b < next) {
                next = b;
            }
            let h = next - u;
            // Inside the step, so that a break is met from its own side.
            let low = u + h * 1e-9;
            let high = next - h * 1e-9;
            let k1 = rate(low, x);
            let k2 = rate(u + 0.5 * h, x + k1 * (0.5 * h));
            let k3 = rate(u + 0.5 * h, x + k2 * (0.5 * h));
            let k4 = rate(high, x + k3 * h);
            x = x + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (h / 6.0);
            u = next;
            x = square(u, x);
        }
        out.push(x);
    }
    out
}

/// `s`, and either side of it: 1 to 8 ulps, and 1e-12 to 1e-5 of `length`.
fn around(s: f64, length: f64) -> Vec<f64> {
    let (mut up, mut down) = (s, s);
    let mut out = vec![s];
    for _ in 0..8 {
        up = up.next_up();
        down = down.next_down();
        out.extend([up, down]);
    }
    for k in 5..=12 {
        let step = length * 10f64.powi(-k);
        out.extend([s + step, s - step]);
    }
    out
}

/// Keeps the parameters of `domain`, ascending, each once.
fn in_order(mut parameters: Vec<f64>, domain: ParameterRange) -> Vec<f64> {
    parameters.retain(|&u| domain.start() <= u && u <= domain.end());
    parameters.sort_by(f64::total_cmp);
    parameters.dedup();
    parameters
}

/// The samples, three points of every step, and [`around`] each sample.
fn around_samples(path: &dyn Curve) -> Vec<f64> {
    let domain = path.domain();
    let start = v(0.3, -1.0, 0.2);
    let frames = PathFrames::new(path, FrameRule::RotationMinimising { start }, tol()).unwrap();
    let mut out = Vec::new();
    for step in frames.samples().windows(2) {
        out.extend([0.2, 0.5, 0.9].map(|f| step[0] + (step[1] - step[0]) * f));
    }
    for &s in frames.samples() {
        out.extend(around(s, domain.length()));
    }
    in_order(out, domain)
}

#[track_caller]
fn assert_frame(frame: &Frame, path: &dyn Curve, u: f64, x: Vector3, bound: f64, what: &str) {
    let t = path.tangent(u, tol()).unwrap();
    assert!(angle(frame.z_axis(), t) < 1e-14, "{what}: z at {u}");
    assert!(
        frame.x_axis().dot(frame.z_axis()).abs() < 1e-14,
        "{what}: {u}"
    );
    assert!((frame.x_axis().length() - 1.0).abs() < 1e-14, "{what}: {u}");
    let y = frame.z_axis().cross(frame.x_axis());
    assert!((frame.y_axis() - y).length() < 1e-14, "{what}: y at {u}");
    let off = angle(frame.x_axis(), x);
    assert!(off < bound, "{what}: x is off by {off:e} rad at u = {u:?}");
}

/// Every rule that the path has, at every parameter around the samples.
fn check_every_rule(path: &dyn Curve, what: &str, frenet: bool, bound: f64) {
    let start = v(0.3, -1.0, 0.2);
    let asked = around_samples(path);
    let rmf = PathFrames::new(path, FrameRule::RotationMinimising { start }, tol()).unwrap();
    for (&u, x) in asked.iter().zip(integrated(path, start, &asked)) {
        let frame = rmf.frame_at(u).unwrap();
        assert_frame(&frame, path, u, x, bound, what);
    }
    let fixed = PathFrames::new(path, FrameRule::FixedDirection(start), tol()).unwrap();
    let principal = PathFrames::new(path, FrameRule::Frenet, tol()).unwrap();
    for &u in &asked {
        let (t, rate) = tangent_and_rate(path, u);
        let x = (start - t * start.dot(t)).normalized().unwrap();
        assert_frame(&fixed.frame_at(u).unwrap(), path, u, x, 1e-12, what);
        if frenet {
            let x = rate.normalized().unwrap();
            assert_frame(&principal.frame_at(u).unwrap(), path, u, x, 1e-7, what);
        }
    }
}

#[test]
fn a_helix_has_its_frame_on_either_side_of_every_sample() {
    for distance in DISTANCES {
        check_every_rule(
            &helix(distance),
            &format!("helix at {distance}"),
            true,
            1e-8,
        );
    }
}

#[test]
fn an_arc_has_its_frame_on_either_side_of_every_sample() {
    for distance in DISTANCES {
        check_every_rule(&arc(distance), &format!("arc at {distance}"), true, 1e-8);
    }
}

#[test]
fn a_line_has_its_frame_on_either_side_of_every_sample() {
    for distance in DISTANCES {
        check_every_rule(&line(distance), &format!("line at {distance}"), false, 1e-8);
    }
}

#[test]
fn a_spline_has_its_frame_on_either_side_of_every_sample() {
    for distance in DISTANCES {
        let spline = spline_with_knots(distance, [1.0, 2.0, 3.0, 4.0]);
        check_every_rule(&spline, &format!("spline at {distance}"), true, 1e-7);
    }
}

/// Two knots a few ulps apart leave a piece whose steps are only rounding, so
/// the samples after it are carried across such steps.
#[test]
fn samples_carried_across_breaks_ulps_apart_stay_right() {
    for distance in DISTANCES {
        for gap in [1u64, 4, 16, 1000] {
            let near = f64::from_bits(2.0f64.to_bits() + gap);
            let spline = spline_with_knots(distance, [1.0, 2.0, near, 4.0]);
            let what = format!("knots {gap} ulps apart at {distance}");
            check_every_rule(&spline, &what, false, 1e-7);
        }
    }
}

/// Four loops of a closed curve that is not plane, one loop to each initial
/// step: each step ends where it began, with the tangent it began with.
fn loops_local(u: f64, k: usize) -> Vector3 {
    // amplitude * sin(rate * u + phase), derived k times.
    let wave = |amplitude: f64, rate: f64, phase: f64| {
        let turned = std::f64::consts::FRAC_PI_2 * k as f64;
        amplitude * rate.powi(k as i32) * (rate * u + phase + turned).sin()
    };
    let quarter = std::f64::consts::FRAC_PI_2;
    v(
        wave(10.0, 1.0, quarter) + wave(3.0, 2.0, 0.4),
        wave(10.0, 1.0, 0.0),
        wave(3.0, 2.0, 0.0) + wave(2.0, 3.0, 1.0),
    )
}

#[test]
fn a_step_that_ends_where_it_began_is_still_resolved() {
    for distance in DISTANCES {
        let loops = Custom {
            origin: place(distance),
            domain: ParameterRange::new(0.0, 4.0 * TAU).unwrap(),
            local: loops_local,
        };
        check_every_rule(&loops, &format!("loops at {distance}"), false, 1e-7);
    }
}

/// Four steps are enough only while every probe stays within the linear
/// tolerance of the start of its step.
#[test]
fn ends_that_meet_are_accepted_only_if_the_probes_stay_there() {
    let loops = Custom {
        origin: place(0.0),
        domain: ParameterRange::new(0.0, 4.0 * TAU).unwrap(),
        local: loops_local,
    };
    let mut farthest: f64 = 0.0;
    for k in 0..4 {
        let a = f64::from(k) * TAU;
        let start = loops.evaluate(a).unwrap();
        for fraction in [0.5, 0.381_966_011_250_105_1] {
            let probe = loops.evaluate(a + TAU * fraction).unwrap();
            farthest = farthest.max((probe - start).length());
        }
    }
    let steps = |linear: f64| {
        let tolerance = Tolerance::new(linear, 1e-11).unwrap();
        let rule = FrameRule::RotationMinimising {
            start: v(0.3, -1.0, 0.2),
        };
        let frames = PathFrames::new(&loops, rule, tolerance).unwrap();
        frames.samples().len() - 1
    };
    assert_eq!(steps(farthest.next_up()), 4);
    assert_eq!(steps(farthest), 4);
    assert!(steps(farthest.next_down()) > 4);
}

/// `x` after the two reflections of a step, `mirror` being the first one's.
fn reflected(x: Vector3, before: Vector3, after: Vector3, mirror: Vector3) -> Vector3 {
    let reflect = |a: Vector3, m: Vector3| a - m * (2.0 * a.dot(m) / m.dot(m));
    let x = reflect(x, mirror);
    reflect(x, after - reflect(before, mirror))
}

/// A short chord that lies along the sum of the tangents, as far as they differ,
/// is used; one farther off is replaced by the sum.
#[test]
fn a_short_chord_is_used_only_while_it_lies_along_the_tangents() {
    let from = along_x();
    let turn = 0.1f64;
    let after = v(turn.cos(), turn.sin(), 0.0);
    let sum = from.z_axis() + after;
    let along = sum.normalized().unwrap();
    let limit = (after - from.z_axis()).length();
    for (share, used) in [(0.999_999, true), (1.000_001, false)] {
        let chord = (along + v(0.0, 0.0, limit * share)) * 1e-6;
        let to = double_reflection(&from, from.origin() + chord, after, tol()).unwrap();
        let by_chord = reflected(from.x_axis(), from.z_axis(), after, chord);
        let by_sum = reflected(from.x_axis(), from.z_axis(), after, sum);
        assert!(angle(by_chord, by_sum) > 1e-3);
        let expected = if used { by_chord } else { by_sum };
        assert!(angle(to.x_axis(), expected) < 1e-12, "share {share}");
    }
}

/// A frame at the origin with `x` along y and `z` along x.
fn along_x() -> Frame {
    Frame::new(p(0.0, 0.0, 0.0), v(1.0, 0.0, 0.0), v(0.0, 1.0, 0.0), tol()).unwrap()
}

/// A chord square to an unchanged tangent: the double reflection flips `x`,
/// and a chord that is only rounding must not.
#[test]
fn a_chord_is_rounding_at_or_below_the_linear_tolerance() {
    let linear = tol().linear();
    let from = along_x();
    for (length, x) in [
        (0.0, 1.0),
        (linear.next_down(), 1.0),
        (linear, 1.0),
        (linear.next_up(), -1.0),
    ] {
        let to = double_reflection(&from, p(0.0, length, 0.0), from.z_axis(), tol()).unwrap();
        assert_eq!(to.x_axis(), v(0.0, x, 0.0), "chord {length:e}");
    }
}

/// Where the chord is only rounding the frame takes the smallest rotation from
/// the old tangent to the new one, at every angle between them short of a
/// reversal.
#[test]
fn a_rounding_chord_turns_the_frame_with_the_tangent() {
    let from = along_x();
    let point = from.origin() + v(0.0, 0.0, 1e-12);
    for turn in [0.3, 1.5, std::f64::consts::FRAC_PI_2, 1.6, 2.5, 3.1] {
        let (s, c) = f64::sin_cos(turn);
        let to = double_reflection(&from, point, v(c, s, 0.0), tol()).unwrap();
        assert!((to.x_axis() - v(-s, c, 0.0)).length() < 1e-12, "{turn}");
    }
}

/// A chord of exactly zero says nothing about the path: below a right angle
/// between the tangents the step takes the smallest rotation, and from a right
/// angle on only the second reflection, as it always has.
#[test]
fn a_zero_chord_turns_with_the_tangent_only_below_a_right_angle() {
    let from = along_x();
    for (along, x) in [(1e-9, v(-1.0, 0.0, 0.0)), (0.0, v(1.0, 0.0, 0.0))] {
        let to = double_reflection(&from, from.origin(), v(along, 1.0, 0.0), tol()).unwrap();
        assert!((to.x_axis() - x).length() < 1e-8, "along {along:e}");
    }
}

/// The sum of two tangents that are all but reversed is only rounding: up to a
/// length of the angular tolerance (`<=`) the frame keeps its `x`.
#[test]
fn a_reversal_is_up_to_the_angular_tolerance() {
    let from = along_x();
    let point = from.origin() + v(0.0, 0.0, 1e-12);
    let angular = tol().angular();
    for (short, turned) in [
        (0.0, false),
        (angular.next_down(), false),
        (angular, false),
        (angular.next_up(), true),
        (1e-9, true),
    ] {
        let to = double_reflection(&from, point, v(-1.0, short, 0.0), tol()).unwrap();
        let x = if turned {
            v(-short, -1.0, 0.0)
        } else {
            from.x_axis()
        };
        assert!((to.x_axis() - x).length() < 1e-8, "short by {short:e}");
    }
}

/// `x = u^2 - 1`, `y = k (u^3 - u)` with `k` in tenths, in a tilted plane: the
/// path is at the same point at `u = -1` and `u = 1`, where its tangents are
/// `2 atan(1 / k)` apart.
fn crossing_local<const TENTHS: u32>(u: f64, k: usize) -> Vector3 {
    let height = f64::from(TENTHS) / 10.0;
    let (x, y) = match k {
        0 => (u * u - 1.0, u * u * u - u),
        1 => (2.0 * u, 3.0 * u * u - 1.0),
        2 => (2.0, 6.0 * u),
        3 => (0.0, 6.0),
        _ => (0.0, 0.0),
    };
    in_plane(x, height * y, 0.0)
}

/// `x = 1 - u^2`, `y = u (1 - u^2)^2`: back at the same point with the tangent
/// reversed.
fn reversal_local(u: f64, k: usize) -> Vector3 {
    let (x, y) = match k {
        0 => (1.0 - u * u, u.powi(5) - 2.0 * u.powi(3) + u),
        1 => (-2.0 * u, 5.0 * u.powi(4) - 6.0 * u * u + 1.0),
        2 => (-2.0, 20.0 * u.powi(3) - 12.0 * u),
        3 => (0.0, 60.0 * u * u - 12.0),
        4 => (0.0, 120.0 * u),
        5 => (0.0, 120.0),
        _ => (0.0, 0.0),
    };
    in_plane(x, y, 0.0)
}

/// As [`crossing_local`] with `k = 1.2`, lifted out of its plane between the two
/// visits of the crossing.
fn skew_local(u: f64, k: usize) -> Vector3 {
    let lift = match k {
        0 => (u * u - 1.0).powi(2),
        1 => 4.0 * u * u * u - 4.0 * u,
        2 => 12.0 * u * u - 4.0,
        3 => 24.0 * u,
        4 => 24.0,
        _ => 0.0,
    };
    crossing_local::<12>(u, k) + in_plane(0.0, 0.0, 0.4 * lift)
}

fn in_plane(x: f64, y: f64, z: f64) -> Vector3 {
    let third = 1.0 / 3.0;
    let normal = v(1.0, 2.0, 2.0) * third;
    let along = v(2.0, 1.0, -2.0) * third;
    along * x + normal.cross(along) * y + normal * z
}

#[test]
fn a_path_that_comes_back_to_a_sample_keeps_its_frame() {
    let paths: [(&str, Local); 8] = [
        ("crossing at 147", crossing_local::<3>),
        ("crossing at 127", crossing_local::<5>),
        ("crossing at 90", crossing_local::<10>),
        ("crossing at 80", crossing_local::<12>),
        ("crossing at 53", crossing_local::<20>),
        ("crossing at 96", crossing_local::<9>),
        ("reversal", reversal_local),
        ("skew crossing", skew_local),
    ];
    let start = in_plane(0.2, 0.9, 0.3);
    let rule = FrameRule::RotationMinimising { start };
    for (name, local) in paths {
        for distance in DISTANCES {
            let path = Custom {
                origin: place(distance),
                domain: ParameterRange::new(-1.0, 7.4).unwrap(),
                local,
            };
            let mut asked = around_samples(&path);
            asked.extend(around(1.0, path.domain.length()));
            let asked = in_order(asked, path.domain);
            let frames = PathFrames::new(&path, rule, tol()).unwrap();
            let what = format!("{name} at {distance}");
            for (&u, x) in asked.iter().zip(integrated(&path, start, &asked)) {
                assert_frame(&frames.frame_at(u).unwrap(), &path, u, x, 1e-6, &what);
            }
        }
    }
}

/// A path that goes away and comes back between a sample and the parameter asked
/// has a probe at the start point: the other probe must see it leave.
fn returns_local<const AT_MIDDLE: bool>(u: f64, k: usize) -> Vector3 {
    let back = if AT_MIDDLE {
        0.5
    } else {
        0.381_966_011_250_105_1
    };
    let pi = std::f64::consts::PI;
    // h = sin(pi u) sin(pi (u - back)) = (cos(pi back) - cos(2 pi u - pi back)) / 2
    let wave = |rate: f64, phase: f64| {
        let turned = std::f64::consts::FRAC_PI_2 * k as f64;
        rate.powi(k as i32) * (rate * u + phase + turned).cos()
    };
    let constant = |c: f64| if k == 0 { c } else { 0.0 };
    let h = 0.5 * (constant((pi * back).cos()) - wave(2.0 * pi, -pi * back));
    // h cos(2 pi u) and h sin(2 pi u), as sums of waves.
    let across = 0.5 * (pi * back).cos() * wave(2.0 * pi, 0.0)
        - 0.25 * (wave(4.0 * pi, -pi * back) + constant((pi * back).cos()));
    let quarter = -std::f64::consts::FRAC_PI_2;
    let up = 0.5 * (pi * back).cos() * wave(2.0 * pi, quarter)
        - 0.25 * (wave(4.0 * pi, -pi * back + quarter) + constant((pi * back).sin()));
    // Doubling `up` keeps the loop off a sphere, where the method is exact.
    v(h, across, 2.0 * up) * 10.0
}

#[test]
fn either_probe_alone_shows_that_a_path_has_left() {
    let paths: [(&str, Local); 2] = [
        ("back at the middle", returns_local::<true>),
        ("back at the second probe", returns_local::<false>),
    ];
    for (name, local) in paths {
        for distance in DISTANCES {
            let path = Custom {
                origin: place(distance),
                domain: ParameterRange::new(0.0, 4.0).unwrap(),
                local,
            };
            check_every_rule(&path, &format!("{name} at {distance}"), false, 1e-7);
        }
    }
}

/// `x = w (w - 1/2) (w - z)^2`, `y = w^2 (w - 1/2)^2 (w - z)`: at the same
/// point at `0`, `z` and `1/2`, with the tangent at `1/2` the reverse of the one
/// at `0`.
fn thrice_local<const AT_MIDDLE: bool>(u: f64, k: usize) -> Vector3 {
    let z = if AT_MIDDLE {
        0.25
    } else {
        0.5 * 0.381_966_011_250_105_1
    };
    // The `k`th derivative of the product of `u - root` over `roots`.
    let product = |roots: &[f64]| {
        let mut terms = vec![1.0];
        for root in roots {
            terms.push(0.0);
            for i in (0..terms.len()).rev() {
                let lower = if i > 0 { terms[i - 1] } else { 0.0 };
                terms[i] = lower - root * terms[i];
            }
        }
        for _ in 0..k {
            terms = (1..terms.len()).map(|i| i as f64 * terms[i]).collect();
        }
        terms.iter().rev().fold(0.0, |sum, c| sum * u + c)
    };
    v(
        product(&[0.0, 0.5, z, z]),
        product(&[0.0, 0.0, 0.5, 0.5, z]),
        0.0,
    ) * 100.0
}

#[test]
fn either_probe_alone_carries_a_frame_round_an_excursion() {
    let paths: [(&str, Local); 2] = [
        ("back at the middle", thrice_local::<true>),
        ("back at the second probe", thrice_local::<false>),
    ];
    let start = v(0.3, -1.0, 0.2);
    for (name, local) in paths {
        for distance in DISTANCES {
            let path = Custom {
                origin: place(distance),
                domain: ParameterRange::new(0.0, 4.4).unwrap(),
                local,
            };
            let rule = FrameRule::RotationMinimising { start };
            let frames = PathFrames::new(&path, rule, tol()).unwrap();
            assert!(frames.samples()[1] > 0.5, "{name}");
            let first = frames.frame_at(0.0).unwrap().x_axis();
            let heading = |u: f64| {
                let t = path.tangent(u, tol()).unwrap();
                t.y.atan2(t.x)
            };
            for u in around(0.5, path.domain.length()) {
                let (s, c) = (heading(u) - heading(0.0)).sin_cos();
                let x = v(
                    c * first.x - s * first.y,
                    s * first.x + c * first.y,
                    first.z,
                );
                let what = format!("{name} at {distance}");
                assert_frame(&frames.frame_at(u).unwrap(), &path, u, x, 1e-9, &what);
            }
        }
    }
}

/// A bend of radius 4.5e-7, under the linear tolerance, where the tangent turns
/// by more than a right angle within a step no longer than the tolerance.
fn bend_local(u: f64, k: usize) -> Vector3 {
    match k {
        0 => v(10.0 * u * u, 3e-3 * u, 10.0 * u * u * u),
        1 => v(20.0 * u, 3e-3, 30.0 * u * u),
        2 => v(20.0, 0.0, 60.0 * u),
        3 => v(0.0, 0.0, 60.0),
        _ => v(0.0, 0.0, 0.0),
    }
}

#[test]
fn a_bend_smaller_than_the_tolerance_keeps_the_frames_after_it() {
    let start = v(0.3, -1.0, 0.2);
    for distance in DISTANCES {
        let path = Custom {
            origin: place(distance),
            domain: ParameterRange::new(-1.0, 1.1).unwrap(),
            local: bend_local,
        };
        let rule = FrameRule::RotationMinimising { start };
        let frames = PathFrames::new(&path, rule, tol()).unwrap();
        let asked = vec![-1.0, -0.5, -0.01, 0.01, 0.5, 1.0];
        let expected = integrated_by(&path, start, &asked, |u| (u.abs() + 1.5e-4) / 400.0);
        for (&u, x) in asked.iter().zip(expected) {
            let what = format!("bend at {distance}");
            assert_frame(&frames.frame_at(u).unwrap(), &path, u, x, 1e-2, &what);
        }
    }
}

/// Plane paths that cross their own start, which were refused as stalled.
#[test]
fn a_path_that_crosses_itself_sweeps() {
    let limits = SweepLimits::new(FitTolerance::new(1e-3).unwrap());
    let rule = FrameRule::RotationMinimising {
        start: v(0.2, 0.9, 0.3),
    };
    let paths: [(u32, Local); 3] = [
        (96, flat_local::<9>),
        (118, flat_local::<6>),
        (147, flat_local::<3>),
    ];
    let mut refused = Vec::new();
    for (degrees, local) in paths {
        for distance in [0.0, 100.0] {
            let path = Custom {
                origin: place(distance),
                domain: ParameterRange::new(-1.0, 15.0).unwrap(),
                local,
            };
            let frames = PathFrames::new(&path, rule, tol()).unwrap();
            let start = frames.frame_at(-1.0).unwrap();
            let circle = Circle::new(start, 0.01, ParameterRange::FULL_TURN, tol()).unwrap();
            if let Err(error) = sweep(&[profile_of(&circle)], &path, rule, limits, tol()) {
                refused.push((degrees, distance, error));
            }
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
}

/// [`crossing_local`] in the xy plane.
fn flat_local<const TENTHS: u32>(u: f64, k: usize) -> Vector3 {
    let tilted = crossing_local::<TENTHS>(u, k);
    let axis = |x, y| tilted.dot(in_plane(x, y, 0.0));
    v(axis(1.0, 0.0), axis(0.0, 1.0), 0.0)
}

/// Helices of under a turn far from the origin, which were refused as stalled.
#[test]
fn a_helix_sweeps_as_well_far_from_the_origin_as_at_it() {
    let limits = SweepLimits::new(FitTolerance::new(1e-4).unwrap());
    let rule = FrameRule::RotationMinimising {
        start: v(0.3, -1.0, 0.2),
    };
    let mut refused = Vec::new();
    for distance in DISTANCES {
        for k in 0..40 {
            let mut path = helix(distance);
            let turns = 0.3 + 0.0171 * f64::from(k);
            path.domain = ParameterRange::new(0.0, turns * TAU).unwrap();
            let frames = PathFrames::new(&path, rule, tol()).unwrap();
            let start = frames.frame_at(0.0).unwrap();
            let circle = Circle::new(start, 1.0, ParameterRange::FULL_TURN, tol()).unwrap();
            let profile = [profile_of(&circle)];
            if let Err(error) = sweep(&profile, &path, rule, limits, tol()) {
                refused.push((distance, k, error));
            }
        }
    }
    assert!(refused.is_empty(), "{refused:?}");
}

/// An open cubic through the plane of the circle, on four of its points.
fn profile_of(circle: &Circle) -> NurbsCurve {
    let points = [0.0, 0.25, 0.5, 0.75]
        .map(|f| circle.evaluate(f * TAU).unwrap())
        .to_vec();
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        points,
        vec![1.0; 4],
    )
    .unwrap()
}

/// The `k`th derivative at `u` of the polynomial with these coefficients, the
/// constant first.
fn polynomial(coefficients: &[f64], u: f64, k: usize) -> f64 {
    (k..coefficients.len()).rev().fold(0.0, |sum, i| {
        let falling: f64 = (i - k + 1..=i).map(|n| n as f64).product();
        sum * u + falling * coefficients[i]
    })
}

/// `x = (1 - u^2)^2`, `y = u (1 - u^2) (1/2 - u^2)`: back at `u = 1` at the
/// point and tangent of `u = -1`, and halfway the tangent is the same again and
/// square to the chord.
fn square_local<const TILTED: bool>(u: f64, k: usize) -> Vector3 {
    let x = polynomial(&[1.0, 0.0, -2.0, 0.0, 1.0], u, k);
    let y = polynomial(&[0.0, 0.5, 0.0, -1.5, 0.0, 1.0], u, k);
    if TILTED {
        in_plane(x, y, 0.0)
    } else {
        v(x, y, 0.0)
    }
}

/// Ten along `cos u` and five along `sin 2 u`: a figure of eight.
fn eight_local(u: f64, k: usize) -> Vector3 {
    let quarter = std::f64::consts::FRAC_PI_2;
    let x = 10.0 * (u + quarter * k as f64).cos();
    let y = 5.0 * 2f64.powi(k as i32) * (2.0 * u + quarter * (k as f64 - 1.0)).cos();
    in_plane(x, y, 0.0)
}

/// A path's name, shape and domain, a parameter to ask around, and the start.
type Returning = (&'static str, Local, (f64, f64), f64, Vector3);

/// A step whose chord is square to the sum of its tangents says nothing about
/// how the frame turns, however long it is: the step to a probe halfway round,
/// or from a sample to a point half a period on.
#[test]
fn a_chord_square_to_the_tangents_does_not_turn_the_frame() {
    let paths: [Returning; 3] = [
        (
            "tilted return",
            square_local::<true>,
            (-1.0, 7.4),
            1.0,
            in_plane(0.2, 0.9, 0.3),
        ),
        (
            "flat return",
            square_local::<false>,
            (-1.0, 7.4),
            1.0,
            v(0.2, 0.9, 0.3),
        ),
        (
            "figure of eight",
            eight_local,
            (0.0, 3.0 * TAU),
            0.0,
            in_plane(0.2, 0.9, 0.3),
        ),
    ];
    for (name, local, (low, high), back, start) in paths {
        for distance in DISTANCES {
            let path = Custom {
                origin: place(distance),
                domain: ParameterRange::new(low, high).unwrap(),
                local,
            };
            let rule = FrameRule::RotationMinimising { start };
            let frames = PathFrames::new(&path, rule, tol()).unwrap();
            let mut asked = around_samples(&path);
            asked.extend(around(back, path.domain.length()));
            for &s in frames.samples() {
                asked.extend(around(s + std::f64::consts::PI, path.domain.length()));
            }
            let asked = in_order(asked, path.domain);
            let what = format!("{name} at {distance}");
            for (&u, x) in asked.iter().zip(integrated(&path, start, &asked)) {
                assert_frame(&frames.frame_at(u).unwrap(), &path, u, x, 1e-6, &what);
            }
        }
    }
}

/// Where the second mirror, the new tangent less the reflected old one, is no
/// longer than 0.1 (`<=`), its direction is not trusted and the frame turns with
/// the tangent. The middle tangent has a second mirror of exactly that length.
#[test]
fn a_second_mirror_is_too_short_at_or_below_a_tenth() {
    let from = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap();
    let tilted = |length: f64| {
        let c = 1.0 - length * length / 2.0;
        v(0.0, (1.0 - c * c).sqrt(), c)
    };
    for (after, x) in [
        (tilted(0.1 * (1.0 - 1e-9)), 1.0),
        (v(0.0, 0.099_874_921_777_190_9, 0.995), 1.0),
        (tilted(0.1 * (1.0 + 1e-9)), -1.0),
    ] {
        let to = double_reflection(&from, p(1.0, 0.0, 0.0), after, tol()).unwrap();
        assert!((to.x_axis() - v(x, 0.0, 0.0)).length() < 1e-12, "{after:?}");
    }
}

/// The parameter asked of [`marked`], and the two probes between the sample at
/// 0 and it.
const ASKED: f64 = 0.8;
const PROBES: [f64; 2] = [0.5 * ASKED, ASKED * 0.381_966_011_250_105_1];

/// A line along x, except that at [`ASKED`] and at the two probes the point and
/// tangent are these. No sample or probe of the sampling is at any of them.
fn marked(marks: [(Vector3, Vector3); 3]) -> Custom<impl Fn(f64, usize) -> Vector3> {
    let local = move |u: f64, k: usize| {
        let at = [ASKED, PROBES[0], PROBES[1]].iter().position(|&m| m == u);
        match (at, k) {
            (Some(i), 0) => marks[i].0,
            (Some(i), 1) => marks[i].1,
            (None, 0) => v(u, 0.0, 0.0),
            (None, 1) => v(1.0, 0.0, 0.0),
            _ => v(0.0, 0.0, 0.0),
        }
    };
    Custom {
        origin: p(0.0, 0.0, 0.0),
        domain: ParameterRange::new(0.0, 4.0).unwrap(),
        local,
    }
}

/// The step through a probe is taken where the point asked is within the linear
/// tolerance of the sample (`<=`) and a probe is farther than that (`<`), and it
/// goes through the farthest probe.
#[test]
fn the_step_round_an_excursion_is_through_the_farthest_probe_past_the_tolerance() {
    let linear = tol().linear();
    let target = v(1.0, 0.5, 0.5);
    let tangents = [v(1.0, 1.0, 0.0), v(1.0, 0.0, 1.0)];
    let start = v(0.0, 1.0, 0.0);
    // The distances from the sample of the point asked and of the two probes,
    // and the probe the step goes through.
    let cases = [
        (linear, [1.0, 0.0], Some(0)),
        (linear.next_up(), [1.0, 0.0], None),
        (0.0, [linear, 0.0], None),
        (0.0, [linear.next_up(), 0.0], Some(0)),
        (0.0, [0.0, linear], None),
        (0.0, [0.0, linear.next_up()], Some(1)),
        (0.0, [1.0, 2.0 * linear], Some(0)),
        (0.0, [2.0 * linear, 1.0], Some(1)),
    ];
    for (asked, away, through) in cases {
        let offsets = [v(0.0, away[0], 0.0), v(0.0, 0.0, away[1])];
        let point = v(asked, 0.0, 0.0);
        let path = marked([
            (point, target),
            (offsets[0], tangents[0]),
            (offsets[1], tangents[1]),
        ]);
        let rule = FrameRule::RotationMinimising { start };
        let frames = PathFrames::new(&path, rule, tol()).unwrap();
        assert_eq!(frames.samples()[1], 1.0);
        let first = frames.frame_at(0.0).unwrap();
        let carried = |from: &Frame, to: Vector3, tangent: Vector3| {
            double_reflection(from, p(to.x, to.y, to.z), tangent, tol()).unwrap()
        };
        let ways = [
            carried(&first, point, target),
            carried(&carried(&first, offsets[0], tangents[0]), point, target),
            carried(&carried(&first, offsets[1], tangents[1]), point, target),
        ];
        let expected = ways[through.map_or(0, |i| i + 1)].x_axis();
        let got = frames.frame_at(ASKED).unwrap().x_axis();
        let what = format!("{asked:e} {away:?}");
        assert!(angle(got, expected) < 1e-12, "{what}");
        assert!(
            ways.iter().any(|f| angle(f.x_axis(), expected) > 1e-3),
            "{what}: no other way differs"
        );
    }
}
