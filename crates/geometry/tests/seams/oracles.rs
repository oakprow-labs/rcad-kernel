//! The plan's oracles, on every periodic direction: a patch across the seam
//! and the same patch turned off it, the holes whole turns off, and a face of
//! a full turn.

use super::fixtures::*;
use rcad_geometry::Curve2;
use std::f64::consts::{PI, TAU};

const ERROR: f64 = 1e-10;

#[test]
fn a_patch_across_the_seam_matches_the_same_patch_turned_off_it() {
    let (a0, a1, c0, c1) = (2.8, 3.6, -0.3, 0.4);
    for case in CASES {
        for frame in [world(), tilted()] {
            let base = case.wrapped(&[case.patch(a0, a1, c0, c1)]);
            assert!(
                case.worst_joint(&base) > 1.0,
                "{case:?}: the seam ruling is a turn low"
            );
            let mut a = base.clone();
            let ua = case.place(&mut a, &mut [], tol(1e-6)).unwrap();
            let ra = case.along(ua);
            assert!(
                (ra.0 - a0).abs() < 1e-12 && (ra.1 - a1).abs() < 1e-12,
                "{case:?}: {ra:?}"
            );
            assert_same_model(case.shape, &base, &a, &frame, ERROR, "across the seam");
            assert_continuous_and_inside(case, &a, ra, "across the seam");
            // The frame turned by `phi` draws the same model points from
            // angles `phi` lower, however many whole turns off they are given.
            for phi in [3.2, 2.9, 0.3, -2.0, 7.0, -7.0, 3.0] {
                for k in [-1.0, 0.0, 2.0] {
                    let what = format!("{case:?} turned by {phi}, {k} turns");
                    let shifted = case.patch(a0 - phi + k * TAU, a1 - phi + k * TAU, c0, c1);
                    let before = case.wrapped(&[shifted]);
                    let mut b = before.clone();
                    let ub = case.place(&mut b, &mut [], tol(1e-6)).unwrap();
                    let rb = case.along(ub);
                    assert!(
                        ((rb.1 - rb.0) - (ra.1 - ra.0)).abs() < 1e-12,
                        "{what}: width"
                    );
                    assert!(
                        wrap((ra.0 - rb.0) - phi).abs() < 1e-12,
                        "{what}: low ends {ra:?} {rb:?}"
                    );
                    let (xa, xb) = (case.across(ua), case.across(ub));
                    assert!(
                        (xa.0 - xb.0).abs() < 1e-12 && (xa.1 - xb.1).abs() < 1e-12,
                        "{what}"
                    );
                    assert_continuous_and_inside(case, &b, rb, &what);
                    assert_same_model(case.shape, &before, &b, &frame, ERROR, &what);
                    if case.dir == Dir::U {
                        let turned_frame = turned(&frame, phi);
                        let (base_at, turned_at) = (&a[0], &b[0]);
                        for (p, q) in base_at.iter().zip(turned_at) {
                            let ts = samples(p.pcurve.domain()).into_iter();
                            for (t, s) in ts.zip(samples(q.pcurve.domain())) {
                                let (x, y) =
                                    (p.pcurve.evaluate(t).unwrap(), q.pcurve.evaluate(s).unwrap());
                                let miss = distance(
                                    point(case.shape, &frame, x.u, x.v),
                                    point(case.shape, &turned_frame, y.u, y.v),
                                );
                                assert!(miss <= ERROR, "{what}: t = {t}: {miss:e}");
                            }
                        }
                    }
                }
            }
        }
    }
}

#[test]
fn a_hole_given_whole_turns_comes_back_within_a_turn_of_the_outer_loop() {
    for case in CASES {
        for from in [4.0, -2.0, 0.5, 3.0, -3.0, 3.1] {
            for mixed in [false, true] {
                for k in -3..=3 {
                    let what = format!("{case:?}: window at {from}, {k} turns, mixed {mixed}");
                    let outer = case.patch(1.0, 1.0 + TAU, -0.5, 0.5);
                    let window = case.window(from, from + 0.25, -0.2, 0.2);
                    let before = vec![outer.clone(), window.clone()];
                    let mut turned_window = Vec::new();
                    for (i, p) in window.iter().enumerate() {
                        let n = if mixed { (k + i as i32) % 4 - 1 } else { k };
                        turned_window.push(case.turn_origin(p, f64::from(n)));
                    }
                    let mut loops = vec![outer, turned_window];
                    let given = loops.clone();
                    let r = case.place(&mut loops, &mut [], tol(1e-6)).unwrap();
                    let (l, low) = (case.lowest(&loops[0]), case.lowest(&loops[1]));
                    assert!(
                        l <= low && low < l + TAU,
                        "{what}: {low} not in [{l}, {l} + TAU)"
                    );
                    let want = from + TAU * ((l - from) / TAU).ceil();
                    assert!(
                        (low - want).abs() < 1e-12,
                        "{what}: lowest {low}, want {want}"
                    );
                    assert_eq!(
                        case.along(r),
                        (1.0, 1.0 + TAU),
                        "{what}: the outer loop is a turn"
                    );
                    assert_same_model(case.shape, &given, &loops, &world(), ERROR, &what);
                    assert_same_model(case.shape, &before, &loops, &world(), ERROR, &what);
                    assert_continuous_and_inside(case, &loops, case.along(r), &what);
                }
            }
        }
    }
}

#[test]
fn a_face_of_a_full_turn_gets_exactly_a_turn_from_the_grid() {
    for case in CASES {
        for theta in frame_turns() {
            let what = format!("{case:?} from {theta}");
            let before = case.wrapped(&[case.patch(theta, theta + TAU, -0.3, 0.4)]);
            if theta + TAU > PI {
                assert!(
                    case.worst_joint(&before) > 1.0,
                    "{what}: both seam rulings at one value"
                );
            }
            let mut loops = before.clone();
            let r = case.place(&mut loops, &mut [], tol(1e-6)).unwrap();
            let along = case.along(r);
            assert_eq!(
                (along.0 / GRID).fract(),
                0.0,
                "{what}: start {} off the grid",
                along.0
            );
            assert_eq!(along.1, along.0 + TAU, "{what}: exactly one turn");
            assert!(
                wrap(along.0 - theta).abs() < 1e-12,
                "{what}: start {}",
                along.0
            );
            let across = case.across(r);
            assert!(
                (across.0 + 0.3).abs() < 1e-12 && (across.1 - 0.4).abs() < 1e-12,
                "{what}"
            );
            assert_same_model(case.shape, &before, &loops, &world(), ERROR, &what);
            assert_continuous_and_inside(case, &loops, along, &what);
            let (up, down) = (case.origin(&loops[0][1]), case.origin(&loops[0][3]));
            assert!(
                (up - down - TAU).abs() < 1e-12,
                "{what}: the seam p-curves are a turn apart"
            );
        }
    }
}

#[test]
fn placing_twice_changes_nothing() {
    for case in CASES {
        let mut window = case.window(4.0, 4.25, -0.2, 0.2);
        window[0] = case.turn_origin(&window[0], 3.0);
        let mut loops = vec![case.patch(1.0, 1.0 + TAU, -0.5, 0.5), window];
        let mut points = vec![rcad_geometry::Point2::new(30.0, -30.0)];
        let first = case.place(&mut loops, &mut points, tol(1e-6)).unwrap();
        let (kept, kept_points) = (loops.clone(), points.clone());
        let second = case.place(&mut loops, &mut points, tol(1e-6)).unwrap();
        assert_eq!(first, second, "{case:?}");
        assert_eq!((kept, kept_points), (loops, points), "{case:?}");
    }
}
