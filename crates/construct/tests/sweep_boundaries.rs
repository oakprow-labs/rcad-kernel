//! Boundaries of `sweep`: the thresholds of `sweep`, each tested at,
//! just under and just over, with the comparison named.
//!
//! - error against tolerance: `max_sampled_error <= tolerance` passes (`<=`);
//! - budget: exactly `max_added_sections` additions are allowed, one more
//!   needed is `Budget`;
//! - initial layout: `INITIAL_STEPS_PER_PIECE` equal steps per smooth piece,
//!   breaks exact;
//! - stalls: the progress stall, and the split that would put a section
//!   closer than the linear tolerance to a neighbour (`<` is a stall, `>=` is
//!   allowed);
//! - the order of the errors, each with two faults present.
//!

use fit::FitTolerance;
use geometry::{Circle, Curve, Frame, Line, ParameterRange, Point3, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_construct::{
    ConstructError, FrameError, FrameRule, INITIAL_STEPS_PER_PIECE, Sweep, SweepLimits, SweepStop,
    sweep,
};
use std::sync::mpsc;
use std::time::Duration;

// ---- helpers ---------------------------------------------------------------

fn tol() -> Tolerance {
    Tolerance::default()
}

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn v(x: f64, y: f64, z: f64) -> Vector3 {
    Vector3::new(x, y, z)
}

fn next_up(x: f64) -> f64 {
    f64::from_bits(x.to_bits() + 1)
}

fn next_down(x: f64) -> f64 {
    f64::from_bits(x.to_bits() - 1)
}

/// The sections of a path of one smooth piece.
const ONE_PIECE: usize = INITIAL_STEPS_PER_PIECE + 1;

/// A degree 1 segment on `[0, 1]`.
fn segment(a: [f64; 3], b: [f64; 3]) -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        vec![p(a[0], a[1], a[2]), p(b[0], b[1], b[2])],
        vec![1.0, 1.0],
    )
    .unwrap()
}

/// A circle about the origin in the xy plane, from angle `start` to `end`.
fn arc(radius: f64, start: f64, end: f64, tolerance: Tolerance) -> Circle {
    let frame = Frame::new(p(0.0, 0.0, 0.0), v(0.0, 0.0, 1.0), v(1.0, 0.0, 0.0), tol()).unwrap();
    Circle::new(
        frame,
        radius,
        ParameterRange::new(start, end).unwrap(),
        tolerance,
    )
    .unwrap()
}

/// A segment in place at the start of `arc(radius, start, ..)`, from the path
/// toward the centre by `reach`.
fn radial_profile(radius: f64, reach: f64, start: f64) -> Vec<NurbsCurve> {
    let (s, c) = start.sin_cos();
    vec![segment(
        [radius * c, radius * s, 0.0],
        [(radius - reach) * c, (radius - reach) * s, 0.0],
    )]
}

/// Rotation minimising frames whose `x` starts toward the centre of
/// `arc(.., start, ..)`.
fn inward(start: f64) -> FrameRule {
    let (s, c) = start.sin_cos();
    FrameRule::RotationMinimising {
        start: v(-c, -s, 0.0),
    }
}

fn limits(distance: f64, added: usize) -> SweepLimits {
    SweepLimits::new(FitTolerance::new(distance).unwrap()).with_max_added_sections(added)
}

/// The arc used for the tolerance tests: radius 1 over `[0, 1.5]`, a profile
/// reaching 0.5 toward the centre.
fn run_arc(distance: f64, added: usize) -> Result<Sweep, ConstructError> {
    let path = arc(1.0, 0.0, 1.5, tol());
    sweep(
        &radial_profile(1.0, 0.5, 0.0),
        &path,
        inward(0.0),
        limits(distance, added),
        tol(),
    )
}

/// The result of the closure, or a failure if it takes longer than `seconds`.
/// The closure builds its own data, since a path is not `Send`.
fn within<T: Send + 'static>(seconds: u64, work: impl FnOnce() -> T + Send + 'static) -> T {
    let (sender, receiver) = mpsc::channel();
    std::thread::spawn(move || {
        let _ = sender.send(work());
    });
    receiver
        .recv_timeout(Duration::from_secs(seconds))
        .expect("the sweep did not finish in time")
}

/// The 'not met' error's fields, or a failure with what came back.
fn not_met(result: Result<Sweep, ConstructError>) -> (SweepStop, f64, f64, usize) {
    match result {
        Err(ConstructError::SweepToleranceNotMet {
            reason,
            achieved,
            tolerance,
            sections,
        }) => (reason, achieved, tolerance, sections),
        other => panic!("expected SweepToleranceNotMet, got {other:?}"),
    }
}

// ---- error against tolerance: `<=` passes ----------------------------------

/// The error of the initial layout of the test arc. It is above zero: a cubic
/// through five sections does not meet a circle.
fn initial_error() -> f64 {
    let sweep = run_arc(1.0e9, 0).unwrap();
    assert_eq!(sweep.section_parameters.len(), ONE_PIECE);
    sweep.max_sampled_error
}

#[test]
fn the_initial_layout_of_a_curved_path_has_an_error() {
    let e0 = initial_error();
    assert!(e0 > 0.0 && e0.is_finite(), "e0 = {e0:e}");
}

#[test]
fn a_tolerance_exactly_the_error_is_met_with_the_initial_sections() {
    let e0 = initial_error();
    // `<=`: equal passes, with no section added even though the budget allows.
    for budget in [0, usize::MAX] {
        let sweep = run_arc(e0, budget).unwrap();
        assert_eq!(sweep.section_parameters.len(), ONE_PIECE, "budget {budget}");
        assert_eq!(sweep.max_sampled_error, e0, "budget {budget}");
    }
}

#[test]
fn a_tolerance_one_ulp_under_the_error_is_not_met_at_budget_0() {
    let e0 = initial_error();
    let under = next_down(e0);
    let (reason, achieved, tolerance, sections) = not_met(run_arc(under, 0));
    assert_eq!(reason, SweepStop::Budget);
    assert_eq!(achieved, e0);
    assert_eq!(tolerance, under);
    assert_eq!(sections, ONE_PIECE);
}

#[test]
fn a_tolerance_one_ulp_over_the_error_is_met() {
    let e0 = initial_error();
    let sweep = run_arc(next_up(e0), 0).unwrap();
    assert_eq!(sweep.section_parameters.len(), ONE_PIECE);
    assert_eq!(sweep.max_sampled_error, e0);
    assert!(sweep.max_sampled_error <= next_up(e0));
}

#[test]
fn the_error_is_never_above_the_tolerance_of_a_success() {
    for distance in [1.0e-3, 1.0e-5, 1.0e-7] {
        let sweep = run_arc(distance, usize::MAX).unwrap();
        assert!(
            sweep.max_sampled_error <= distance,
            "{} > {distance:e}",
            sweep.max_sampled_error
        );
    }
}

// ---- budget: exactly `max_added_sections` additions ------------------------

const SMALL: f64 = 1.0e-8;

/// The number of sections added by an unlimited run to `SMALL`.
fn additions_needed() -> usize {
    let free = run_arc(SMALL, usize::MAX).unwrap();
    free.section_parameters.len() - ONE_PIECE
}

#[test]
fn a_small_tolerance_with_a_large_budget_needs_several_additions() {
    let m = additions_needed();
    assert!(m > 1, "m = {m}");
}

#[test]
fn a_budget_of_exactly_the_additions_needed_succeeds() {
    let m = additions_needed();
    let free = run_arc(SMALL, usize::MAX).unwrap();
    let exact = run_arc(SMALL, m).unwrap();
    assert_eq!(exact.section_parameters.len(), ONE_PIECE + m);
    assert!(exact.max_sampled_error <= SMALL);
    // The same sections and the same surface as the unlimited run.
    assert_eq!(exact, free);
}

#[test]
fn a_budget_one_short_is_budget_with_the_sections_so_far() {
    let m = additions_needed();
    let (reason, achieved, tolerance, sections) = not_met(run_arc(SMALL, m - 1));
    assert_eq!(reason, SweepStop::Budget);
    assert_eq!(tolerance, SMALL);
    assert_eq!(sections, ONE_PIECE + m - 1);
    assert!(achieved > SMALL, "achieved {achieved:e}");
}

#[test]
fn a_budget_of_zero_succeeds_when_the_layout_already_meets_the_tolerance() {
    let sweep = run_arc(1.0e9, 0).unwrap();
    assert_eq!(sweep.section_parameters.len(), ONE_PIECE);
}

#[test]
fn a_budget_of_zero_that_is_not_enough_is_budget_with_no_addition() {
    let e0 = initial_error();
    let (reason, _, _, sections) = not_met(run_arc(e0 / 2.0, 0));
    assert_eq!(reason, SweepStop::Budget);
    assert_eq!(sections, ONE_PIECE);
}

#[test]
fn a_larger_budget_never_moves_a_section_already_placed() {
    let m = additions_needed();
    let small = run_arc(SMALL, m).unwrap();
    // A looser tolerance stops earlier on the same sequence of splits.
    let loose = run_arc(1.0e-5, usize::MAX).unwrap();
    assert!(loose.section_parameters.len() < small.section_parameters.len());
    for t in &loose.section_parameters {
        assert!(
            small.section_parameters.contains(t),
            "section {t} of the shorter run is not in the longer one"
        );
    }
}

// ---- initial layout --------------------------------------------------------

#[test]
fn a_path_of_one_piece_starts_with_five_equal_sections() {
    let (a, b) = (0.3, 1.7);
    let path = arc(1.0, a, b, tol());
    let sweep = sweep_with(&path, &radial_profile(1.0, 0.5, a), inward(a), 1.0e9, 0).unwrap();
    let t = &sweep.section_parameters;
    assert_eq!(t.len(), 5);
    assert_eq!(t[0], a);
    assert_eq!(t[4], b);
    for (i, &ti) in t.iter().enumerate().take(4).skip(1) {
        // The spec's form, so that it agrees to the last bit.
        assert_eq!(ti, a + (b - a) * (i as f64 / 4.0), "section {i}");
    }
    // The `v` of each section follows `t`: first 0, last 1.
    let v_of = &sweep.loft.pieces()[0].parameters;
    assert_eq!(v_of.len(), 5);
    assert_eq!(v_of[0], 0.0);
    assert_eq!(v_of[4], 1.0);
    for k in 1..4 {
        assert_eq!(v_of[k], (t[k] - t[0]) / (t[4] - t[0]), "v of section {k}");
    }
}

fn sweep_with(
    path: &dyn Curve,
    profile: &[NurbsCurve],
    rule: FrameRule,
    distance: f64,
    added: usize,
) -> Result<Sweep, ConstructError> {
    sweep(profile, path, rule, limits(distance, added), tol())
}

/// A straight path of two degree 1 pieces along x, with a break at 1.5 where
/// the parameter speed changes. All of its values are exact in binary.
fn two_piece_line() -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.5, 0.5, 1.5, 2.5, 2.5]).unwrap(),
        vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(3.0, 0.0, 0.0)],
        vec![1.0, 1.0, 1.0],
    )
    .unwrap()
}

#[test]
fn a_spline_path_with_one_interior_break_starts_with_nine_sections() {
    let path = two_piece_line();
    assert_eq!(path.breaks(), vec![1.5]);
    let profile = vec![segment([0.0, 0.0, 0.0], [0.0, 1.0, 0.0])];
    let rule = FrameRule::RotationMinimising {
        start: v(0.0, 1.0, 0.0),
    };
    let sweep = sweep_with(&path, &profile, rule, 1.0e9, 0).unwrap();
    // Each piece in four equal steps; every value is exact in binary.
    let expected = [0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.25, 2.5];
    assert_eq!(sweep.section_parameters, expected);
    assert_eq!(
        sweep.section_parameters.len(),
        2 * INITIAL_STEPS_PER_PIECE + 1
    );
}

// ---- stalls ----------------------------------------------------------------

#[test]
fn a_tolerance_below_rounding_stalls_in_seconds_without_a_budget() {
    // A straight path has no error but rounding, which no section removes: the
    // error does not halve, so the loop stops after as many additions as there
    // were sections.
    let (reason, achieved, tolerance, sections) = within(120, || {
        let line = Line::new(
            p(0.0, 0.0, 0.0),
            v(2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0),
            ParameterRange::new(0.0, 6.0).unwrap(),
            tol(),
        )
        .unwrap();
        let profile = vec![segment([0.0, 0.1, 0.0], [1.0, 2.1, -1.0])];
        let rule = FrameRule::RotationMinimising {
            start: v(1.0, 0.0, 0.0),
        };
        not_met(sweep(
            &profile,
            &line,
            rule,
            limits(1.0e-300, usize::MAX),
            tol(),
        ))
    });
    assert_eq!(reason, SweepStop::Stalled);
    assert_eq!(tolerance, 1.0e-300);
    assert_eq!(sections, 2 * ONE_PIECE);
    assert!(achieved < 1.0e-9, "achieved {achieved:e}");
    assert!(achieved > 1.0e-300);
}

/// Radius 1 over `[0, 1]` with a linear tolerance of `linear`, a profile
/// reaching 0.5 inward, and a tolerance no sweep meets, so that only a stall
/// or the budget of one addition stops it.
fn first_split(linear: f64) -> Result<Sweep, ConstructError> {
    let tolerance = Tolerance::new(linear, 1.0e-11).unwrap();
    let path = arc(1.0, 0.0, 1.0, tolerance);
    sweep(
        &radial_profile(1.0, 0.5, 0.0),
        &path,
        inward(0.0),
        limits(1.0e-300, 1),
        tolerance,
    )
}

/// The distance between the sections made by the first split of any span of 0.25
/// of this arc: the outer control point of the profile, at radius 1, moves by
/// the chord of 0.125 rad, and it is the largest distance of any control point.
/// Python: `2*math.sin(0.125/2)`.
const FIRST_SPLIT_CHORD: f64 = 0.124_918_635_684_760_4;

#[test]
fn a_split_that_leaves_a_section_just_under_the_linear_tolerance_stalls() {
    // The first split leaves sections FIRST_SPLIT_CHORD apart; a linear
    // tolerance just over it refuses the split (`<`), with no addition.
    let (reason, _, _, sections) = not_met(first_split(FIRST_SPLIT_CHORD * (1.0 + 1.0e-9)));
    assert_eq!(reason, SweepStop::Stalled);
    assert_eq!(sections, ONE_PIECE);
}

#[test]
fn a_split_that_leaves_a_section_just_over_the_linear_tolerance_is_allowed() {
    // With the linear tolerance just under the chord (`>=` allows) the split
    // goes ahead, and the budget of one addition is then spent. Exactly equal
    // cannot be built from outside: the chord is measured between placed
    // control points, which differ from the closed form in the last bits, so
    // just under and just over are what is covered.
    let (reason, _, _, sections) = not_met(first_split(FIRST_SPLIT_CHORD * (1.0 - 1.0e-9)));
    assert_eq!(reason, SweepStop::Budget);
    assert_eq!(sections, ONE_PIECE + 1);
}

// ---- error order, each pair with both faults present -----------------------

/// A profile of two segments that do not meet.
fn not_joined() -> Vec<NurbsCurve> {
    vec![
        segment([0.5, 0.0, 0.0], [0.5, 0.01, 0.0]),
        segment([0.5, 0.02, 0.0], [0.5, 0.03, 0.0]),
    ]
}

/// An open polyline along x then y: a crease of 90 degrees at parameter 1.
fn creased_path() -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
        vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 0.0), p(1.0, 1.0, 0.0)],
        vec![1.0, 1.0, 1.0],
    )
    .unwrap()
}

const SOME_LIMITS: fn() -> SweepLimits = || limits(1.0e9, 0);

#[test]
fn an_empty_profile_is_refused_before_a_crease_in_the_path() {
    let path = creased_path();
    let rule = FrameRule::RotationMinimising {
        start: v(0.0, 0.0, 1.0),
    };
    let result = sweep(&[], &path, rule, SOME_LIMITS(), tol());
    assert_eq!(result.unwrap_err(), ConstructError::NoSegments);
}

#[test]
fn a_crease_is_refused_before_a_profile_that_is_not_joined() {
    let path = creased_path();
    let rule = FrameRule::RotationMinimising {
        start: v(0.0, 0.0, 1.0),
    };
    let result = sweep(&not_joined(), &path, rule, SOME_LIMITS(), tol());
    match result {
        Err(ConstructError::Frame(FrameError::Crease { parameter, .. })) => {
            assert_eq!(parameter, 1.0)
        }
        other => panic!("expected Frame(Crease), got {other:?}"),
    }
}

#[test]
fn the_profile_that_is_not_joined_is_refused_on_a_smooth_path() {
    // The control for the pair above: the second fault alone.
    let path = arc(1.0, 0.0, 1.0, tol());
    let result = sweep(&not_joined(), &path, inward(0.0), SOME_LIMITS(), tol());
    assert!(
        matches!(result, Err(ConstructError::SectionNotJoined { .. })),
        "{result:?}"
    );
}

#[test]
fn a_start_direction_along_the_tangent_is_refused_before_a_profile_not_joined() {
    // The arc starts at (1, 0, 0) going along +y.
    let path = arc(1.0, 0.0, 1.0, tol());
    let rule = FrameRule::RotationMinimising {
        start: v(0.0, 1.0, 0.0),
    };
    let result = sweep(&not_joined(), &path, rule, SOME_LIMITS(), tol());
    match result {
        Err(ConstructError::Frame(FrameError::DirectionAlongTangent { parameter })) => {
            assert_eq!(parameter, 0.0)
        }
        other => panic!("expected Frame(DirectionAlongTangent), got {other:?}"),
    }
}

/// A planar cubic Bezier on `[0, 1]`: `x = t`, and `y` with Bernstein
/// coefficients `0, 0, 5, -1`. Its second derivative in `y` is
/// `6 (5 (1 - t) - 11 t)`, zero at exactly `t = 5/16 = 0.3125`: an inflection
/// that lies between the sections 0.25 and 0.5 and is the first of the
/// samples there (0.25 + 0.25 * 0.25). At the sections 0, 0.25, 0.5, 0.75 and
/// 1 the second derivative is 30, 6, -18, -42 and -66 (Python fractions:
/// `6*(5*(1-t) - 11*t)`).
fn inflection_between_sections() -> NurbsCurve {
    let third = 1.0 / 3.0;
    NurbsCurve::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            p(0.0, 0.0, 0.0),
            p(third, 0.0, 0.0),
            p(2.0 * third, 5.0, 0.0),
            p(1.0, -1.0, 0.0),
        ],
        vec![1.0; 4],
    )
    .unwrap()
}

fn offset_profile() -> Vec<NurbsCurve> {
    vec![segment([0.0, 0.0, 0.0], [0.0, 0.005, 0.005])]
}

#[test]
fn frenet_at_an_inflection_that_only_a_sample_hits_is_refused_at_that_sample() {
    let path = inflection_between_sections();
    let result = sweep(
        &offset_profile(),
        &path,
        FrameRule::Frenet,
        SOME_LIMITS(),
        tol(),
    );
    match result {
        Err(ConstructError::Frame(FrameError::NoCurvature { parameter })) => {
            assert_eq!(parameter, 0.3125)
        }
        other => panic!("expected Frame(NoCurvature) at 0.3125, got {other:?}"),
    }
}

#[test]
fn a_loft_error_comes_before_the_frame_error_of_a_sample() {
    // The sections are all fine, so the loft runs, and its error is first:
    // the samples are only reached after a loft.
    let path = inflection_between_sections();
    let result = sweep(
        &not_joined(),
        &path,
        FrameRule::Frenet,
        SOME_LIMITS(),
        tol(),
    );
    assert!(
        matches!(result, Err(ConstructError::SectionNotJoined { .. })),
        "{result:?}"
    );
}

/// `x = (t - 5/16)^2`, `y = t` as a quadratic Bezier on `[0, 1]` (Bernstein
/// coefficients of `x`: `25/256`, `-55/256`, `121/256`, from `x(0) = c^2`,
/// `x'(0) = -2c`, `x(1) = (1 - c)^2`; of `y`: `0, 0.5, 1`). Its tangent is
/// along y exactly at `t = 5/16`, and at 0, 0.25, 0.5, 0.75 and 1 it is at
/// 0.559, 0.124, 0.359, 0.719 and 0.942 radians from y (Python:
/// `math.atan(abs(2*(t - 5/16)))`).
fn tangent_along_y_at_a_sample() -> NurbsCurve {
    NurbsCurve::new(
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        vec![
            p(25.0 / 256.0, 0.0, 0.0),
            p(-55.0 / 256.0, 0.5, 0.0),
            p(121.0 / 256.0, 1.0, 0.0),
        ],
        vec![1.0; 3],
    )
    .unwrap()
}

#[test]
fn a_fixed_direction_along_the_tangent_at_an_interior_sample_is_refused_there() {
    let path = tangent_along_y_at_a_sample();
    let rule = FrameRule::FixedDirection(v(0.0, 1.0, 0.0));
    let result = sweep(&offset_profile(), &path, rule, SOME_LIMITS(), tol());
    match result {
        Err(ConstructError::Frame(FrameError::DirectionAlongTangent { parameter })) => {
            assert_eq!(parameter, 0.3125)
        }
        other => panic!("expected Frame(DirectionAlongTangent) at 0.3125, got {other:?}"),
    }
}

#[test]
fn a_loft_error_comes_before_the_fixed_direction_error_of_a_sample() {
    let path = tangent_along_y_at_a_sample();
    let rule = FrameRule::FixedDirection(v(0.0, 1.0, 0.0));
    let result = sweep(&not_joined(), &path, rule, SOME_LIMITS(), tol());
    assert!(
        matches!(result, Err(ConstructError::SectionNotJoined { .. })),
        "{result:?}"
    );
}

#[test]
fn a_path_too_short_for_the_initial_layout_is_sections_too_close() {
    // 2e-5 long: five sections 5e-6 apart, under the linear tolerance of 1e-5
    // (`<`), so the loft refuses the first pair.
    let line = Line::new(
        p(0.0, 0.0, 0.0),
        v(1.0, 0.0, 0.0),
        ParameterRange::new(0.0, 2.0e-5).unwrap(),
        tol(),
    )
    .unwrap();
    let rule = FrameRule::RotationMinimising {
        start: v(0.0, 1.0, 0.0),
    };
    let result = sweep(&offset_profile(), &line, rule, SOME_LIMITS(), tol());
    match result {
        Err(ConstructError::SectionsTooClose { first, distance }) => {
            assert_eq!(first, 0);
            assert!(
                (distance - 5.0e-6).abs() <= 1.0e-12,
                "distance {distance:e}"
            );
        }
        other => panic!("expected SectionsTooClose, got {other:?}"),
    }
}
