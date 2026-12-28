//! Every threshold, exactly at it, one step under and one step over, with the
//! `<` or `<=` it uses. The slack of a direction is `linear` over the
//! largest distance of the face from the axis (`linear / r` for a torus's
//! `v`), and the values are chosen so that it is exact in `f64`.

use super::fixtures::*;
use rcad_geometry::{FaceExtent, LoopPcurve, Point2};
use std::f64::consts::{PI, TAU};

const LINEAR: f64 = 1.0 / 1048576.0;

/// A loop of an arc along, ending at `0`, then a line starting at `gap`: a
/// ruling (constant along) or, if `arc`, another arc. The second runs
/// across from `lo` to `hi`.
fn pair(case: Case, gap: f64, lo: f64, hi: f64, arc: bool) -> Vec<Vec<LoopPcurve>> {
    let first = case.line((-1.0, 0.0), (1.0, 0.0), 1.0, true);
    let second = if arc {
        case.line((gap, hi), (1.0, 0.0), 1.0, true)
    } else {
        case.line((gap, lo), (0.0, 1.0), hi - lo, true)
    };
    vec![vec![first, second]]
}

fn second_origin(case: Case, loops: &[Vec<LoopPcurve>]) -> f64 {
    case.origin(&loops[0][1])
}

#[test]
fn two_ends_closer_than_the_slack_are_joined_and_at_the_slack_they_are_not() {
    for case in CASES {
        let slack = case.exact_slack(LINEAR);
        for arc in [false, true] {
            for (gap, joined) in [
                (slack * 0.5, true),
                (below(slack), true),
                (slack, false),
                (above(slack), false),
                (slack * 2.0, false),
            ] {
                let what = format!("{case:?}, arc {arc}, gap {gap:e} (slack {slack:e})");
                let mut loops = pair(case, gap, -0.25, 0.0, arc);
                case.place(&mut loops, &mut [], tol(LINEAR)).unwrap();
                let got = second_origin(case, &loops);
                if joined && !arc {
                    assert_eq!(got, 0.0, "{what}: joined");
                } else if joined {
                    assert!(got.abs() <= GRID, "{what}: joined to a grid step: {got:e}");
                } else {
                    assert_eq!(got, gap, "{what}: left");
                }
            }
        }
    }
}

/// The slack is over the largest radius on the face, which for a cone is at an
/// end of the p-curves, and for a sphere or a torus can be inside one.
#[test]
fn the_slack_uses_the_largest_radius_on_the_face() {
    let cone_rmax = CONE_RADIUS + 1.0 * CONE_HALF_ANGLE.tan();
    let rows = [
        (
            Case {
                shape: Shape::Cone,
                dir: Dir::U,
            },
            0.0,
            1.0,
            cone_rmax,
        ),
        (
            Case {
                shape: Shape::Cone,
                dir: Dir::U,
            },
            -1.0,
            0.0,
            CONE_RADIUS,
        ),
        (
            Case {
                shape: Shape::Sphere,
                dir: Dir::U,
            },
            -0.5,
            0.5,
            SPHERE_RADIUS,
        ),
        (
            Case {
                shape: Shape::Sphere,
                dir: Dir::U,
            },
            0.2,
            1.0,
            SPHERE_RADIUS * 0.2f64.cos(),
        ),
        (
            Case {
                shape: Shape::Sphere,
                dir: Dir::U,
            },
            -1.0,
            -0.2,
            SPHERE_RADIUS * 0.2f64.cos(),
        ),
        (
            Case {
                shape: Shape::Torus,
                dir: Dir::U,
            },
            -0.5,
            0.5,
            MAJOR + MINOR,
        ),
        (
            Case {
                shape: Shape::Torus,
                dir: Dir::U,
            },
            0.2,
            1.0,
            MAJOR + MINOR * 0.2f64.cos(),
        ),
        (
            Case {
                shape: Shape::Torus,
                dir: Dir::U,
            },
            5.5,
            7.0,
            MAJOR + MINOR,
        ),
        (
            Case {
                shape: Shape::Torus,
                dir: Dir::U,
            },
            2.0,
            4.0,
            MAJOR + MINOR * 2.0f64.cos(),
        ),
    ];
    for (case, lo, hi, rmax) in rows {
        let slack = LINEAR / rmax;
        for (gap, joined) in [(slack * (1.0 - 1e-6), true), (slack * (1.0 + 1e-6), false)] {
            let what = format!("{case:?} over {lo}..{hi}: gap {gap:e}, slack {slack:e}");
            let mut loops = vec![vec![
                case.line((0.0, lo), (0.0, 1.0), hi - lo, true),
                case.line((gap, lo), (0.0, 1.0), hi - lo, true),
            ]];
            case.place(&mut loops, &mut [], tol(LINEAR)).unwrap();
            let got = second_origin(case, &loops);
            assert_eq!(got, if joined { 0.0 } else { gap }, "{what}");
        }
    }
}

/// A ruling that runs down a cone, from `v = hi` to `lo`, has its widest end
/// at its start, and one that runs up has it at its end: the slack is over the
/// larger of the two, wherever the p-curve begins.
#[test]
fn the_slack_counts_both_ends_of_a_p_curve() {
    let case = Case {
        shape: Shape::Cone,
        dir: Dir::U,
    };
    let rmax = CONE_RADIUS + CONE_HALF_ANGLE.tan();
    let slack = LINEAR / rmax;
    for (start, rate) in [(1.0, -1.0), (0.0, 1.0)] {
        for (gap, joined) in [(slack * (1.0 - 1e-6), true), (slack * (1.0 + 1e-6), false)] {
            let what = format!("start {start}, rate {rate}: gap {gap:e}, slack {slack:e}");
            let mut loops = vec![vec![
                case.line((0.0, start), (0.0, rate), 1.0, true),
                case.line((gap, start), (0.0, rate), 1.0, true),
            ]];
            case.place(&mut loops, &mut [], tol(LINEAR)).unwrap();
            assert_eq!(
                second_origin(case, &loops),
                if joined { 0.0 } else { gap },
                "{what}"
            );
        }
    }
}

/// A face along `0` to `span`: the rulings at `0` and `span`, over the radius-
/// exact range `-0.25..0`.
fn face(case: Case, span: f64) -> Vec<Vec<LoopPcurve>> {
    vec![case.patch(0.0, span, -0.25, 0.0)]
}

#[test]
fn a_face_within_the_slack_of_a_turn_is_a_turn_and_at_the_slack_it_is_as_found() {
    for case in CASES {
        let slack = case.exact_slack(LINEAR);
        for (span, turn) in [
            (TAU, true),
            (TAU - slack * 0.5, true),
            (TAU - slack * (1.0 - 1e-6), true),
            (TAU - slack, false),
            (TAU - slack * (1.0 + 1e-6), false),
            (TAU + slack * 0.5, false),
            (TAU + slack, false),
        ] {
            let what = format!("{case:?}: span {span} (slack {slack:e})");
            let given = face(case, span);
            let mut loops = given.clone();
            let r = case.place(&mut loops, &mut [], tol(LINEAR)).unwrap();
            let along = case.along(r);
            if turn {
                assert_eq!(along, (0.0, TAU), "{what}");
            } else {
                assert_eq!(along, (0.0, span), "{what}");
            }
            assert_eq!(loops, given, "{what}: nothing needed to move");
        }
    }
}

/// A face of exactly a turn, and a window whose far ruling ends `gap` past it
/// (the window starts a turn from the outer loop's, so it is first moved down
/// and then up).
#[test]
fn a_ruling_past_a_turn_by_less_than_the_slack_is_moved_back_and_by_the_slack_it_is_not() {
    for case in CASES {
        let slack = case.exact_slack(LINEAR);
        for (gap, fits) in [(slack * 0.5, true), (slack, false), (slack * 2.0, false)] {
            let what = format!("{case:?}: gap {gap:e} (slack {slack:e})");
            let outer = case.patch(0.0, TAU, -0.25, 0.0);
            let window = case.window(TAU - 0.25 + gap, TAU + gap, -0.25, -0.1);
            let given = vec![outer, window];
            let mut loops = given.clone();
            let r = case.place(&mut loops, &mut [], tol(LINEAR)).unwrap();
            let far = case.origin(&loops[1][2]);
            if fits {
                assert_eq!(case.along(r), (0.0, TAU), "{what}");
                assert_eq!(far, TAU, "{what}: the ruling is set to the end of the turn");
                assert_eq!(
                    case.origin(&loops[1][1]),
                    TAU - 0.25,
                    "{what}: its arc moves with it"
                );
            } else {
                assert_eq!(case.along(r), (0.0, TAU + gap), "{what}");
                assert_eq!(far, TAU + gap, "{what}: nothing moves back");
                assert_eq!(case.origin(&loops[1][1]), TAU - 0.25 + gap, "{what}");
            }
        }
    }
}

#[test]
fn the_first_p_curve_of_a_loop_is_put_in_minus_pi_exclusive_to_pi_inclusive() {
    let just_above_minus_pi = f64::from_bits((-PI).to_bits() - 1);
    let just_above_pi = above(PI);
    for case in CASES {
        for (start, want) in [
            (PI, PI),
            (-PI, PI),
            (just_above_minus_pi, just_above_minus_pi),
            (just_above_pi, just_above_minus_pi),
            (PI + TAU, PI),
            (-PI - TAU, PI),
        ] {
            let mut loops = vec![vec![case.line((start, 0.0), (1.0, 0.0), 0.5, true)]];
            case.place(&mut loops, &mut [], tol(LINEAR)).unwrap();
            let got = case.origin(&loops[0][0]);
            assert!((got - want).abs() < 1e-14, "{case:?}: start {start}: {got}");
        }
    }
}

#[test]
fn a_hole_is_moved_up_to_the_outer_loop_and_not_when_it_starts_at_it() {
    for case in CASES {
        let outer = case.patch(-1.0, 0.5, -0.5, 0.5);
        for (start, want) in [
            (-1.0, -1.0),
            (-1.0 - 1e-9, -1.0 - 1e-9 + TAU),
            (-1.0 + 1e-9, -1.0 + 1e-9),
            (-1.0 + 1e-9 - TAU, -1.0 + 1e-9),
            (-1.0 - 1e-9 + TAU, -1.0 - 1e-9 + TAU),
        ] {
            let window = case.window(start, start + 0.25, -0.2, 0.2);
            let mut loops = vec![outer.clone(), window];
            case.place(&mut loops, &mut [], tol(LINEAR)).unwrap();
            let low = case.lowest(&loops[1]);
            assert!(
                (low - want).abs() < 1e-12,
                "{case:?}: start {start}: {low}, want {want}"
            );
        }
    }
}

#[test]
fn a_lone_point_goes_to_one_turn_from_the_lowest_and_stays_if_it_is_there() {
    for case in CASES {
        let outer = vec![case.patch(-1.0, 0.5, -0.5, 0.5)];
        for (point, want) in [
            (-1.0, -1.0),
            (-1.0 - 1e-9, -1.0 - 1e-9 + TAU),
            (-1.0 + TAU - 1e-9, -1.0 + TAU - 1e-9),
            (-1.0 + TAU, -1.0),
            (-1.0 + 5.0 * TAU, -1.0),
            (-1.0 - 5.0 * TAU, -1.0),
        ] {
            let (u, v) = match case.dir {
                Dir::U => (point, 0.1),
                Dir::V => (0.1, point),
            };
            let mut loops = outer.clone();
            let mut points = vec![Point2::new(u, v)];
            let r = case.place(&mut loops, &mut points, tol(LINEAR)).unwrap();
            let got = case.coord(points[0]);
            assert!(
                (got - want).abs() < 1e-9,
                "{case:?}: {point}: {got}, want {want}"
            );
            let along = case.along(r);
            assert!(
                along.0 <= got && got <= along.1,
                "{case:?}: {point}: {got} outside {along:?}"
            );
        }
    }
}

/// A face of a full turn as an importer has it from a loop that starts at the
/// seam: the ruling at `low`, off the angle grid, then the arcs and the far
/// ruling at `grid` (on it) and a turn above it; the arcs
/// from `grid`, on it, and back. Then a lone point at `point` along (`0.25`
/// across).
fn turn_with_point(
    case: Case,
    low: f64,
    grid: f64,
    point: f64,
) -> (Vec<Vec<LoopPcurve>>, Vec<Point2>, FaceExtent) {
    let (u, v) = match case.dir {
        Dir::U => (point, 0.25),
        Dir::V => (0.25, point),
    };
    let mut loops = vec![vec![
        case.line((low, 0.0), (0.0, 1.0), 0.5, false),
        case.line((grid + TAU, 0.0), (-1.0, 0.0), TAU, false),
        case.line((grid + TAU, 0.0), (0.0, 1.0), 0.5, true),
        case.line((grid, 0.5), (1.0, 0.0), TAU, false),
    ]];
    let mut points = vec![Point2::new(u, v)];
    let r = case.place(&mut loops, &mut points, tol(LINEAR)).unwrap();
    (loops, points, r)
}

#[test]
fn a_lone_point_between_the_grid_turn_and_the_faces_turn_is_moved_back_by_one_turn() {
    const GRID: f64 = 1.0 / (1u64 << 47) as f64;
    let low = -0.3;
    let start = (low / GRID).floor() * GRID;
    let (end, turn_end) = (start + TAU, low + TAU);
    assert!(start < low && end < turn_end, "the sliver is not empty");
    let grid = start + GRID;
    for case in CASES {
        let (_, points, r) = turn_with_point(case, low, grid, end);
        assert_eq!(case.along(r), (start, end), "{case:?}: at the end");
        assert_eq!(case.coord(points[0]), end, "{case:?}: at the end");
        for point in [
            end.next_up(),
            end + (turn_end - end) / 2.0,
            turn_end.next_down(),
        ] {
            assert!(end < point && point < turn_end);
            let (_, points, r) = turn_with_point(case, low, grid, point);
            assert_eq!(case.along(r), (start, end), "{case:?}: {point}");
            assert_eq!(case.coord(points[0]), point - TAU, "{case:?}: {point}");
        }
        // Past the end of the face's own turn, the point step has always
        // brought it back, to just above the face's start.
        let point = turn_end + 1e-9;
        let (_, points, r) = turn_with_point(case, low, grid, point);
        assert_eq!(case.along(r), (start, end), "{case:?}: past");
        assert_eq!(case.coord(points[0]), point - TAU, "{case:?}: past");
    }
}
