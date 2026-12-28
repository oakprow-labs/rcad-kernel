//! Frames of paths that leave a point and come back to it, or pass it again with
//! a chord square to the tangents.

use crate::path_frames_support::{
    Custom, DISTANCES, Local, Waves, around, around_samples, assert_frame, check_every_rule,
    crossing_local, in_order, in_plane, integrated, on_plane, place, polynomial, sum_of, tol, v,
};
use geometry::{Curve, ParameterRange, Vector3};
use numeric::Tolerance;
use rcad_construct::{FrameRule, PathFrames};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::hint::black_box;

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
        // Hidden from the optimiser, which may round a sine it works out itself
        // differently from the one the frames are built with.
        let a = black_box(f64::from(k) * TAU);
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
    let paths: [Returning; 4] = [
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
        // Steps of just over two turns: half a turn on, the chords from both
        // samples are square to the tangents.
        (
            "figure of eight in long steps",
            eight_local,
            (0.0, 8.004 * TAU),
            0.5 * TAU,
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
                asked.extend(around(s + PI, path.domain.length()));
            }
            let asked = in_order(asked, path.domain);
            let what = format!("{name} at {distance}");
            for (&u, x) in asked.iter().zip(integrated(&path, start, &asked)) {
                assert_frame(&frames.frame_at(u).unwrap(), &path, u, x, 1e-6, &what);
            }
        }
    }
}

/// `x = 10 w^2` and `y = 10 bend (w^3 + w^4)` with `w = u - at`, in a tilted
/// plane: a path that stops at `at` and turns back, on the same line where
/// `bend` is zero.
fn cusp(at: f64, bend: f64) -> impl Fn(f64, usize) -> Vector3 {
    move |u, k| {
        let x = polynomial(&[0.0, 0.0, 10.0], u - at, k);
        let y = polynomial(&[0.0, 0.0, 0.0, 10.0, 10.0], u - at, k);
        in_plane(x, bend * y, 0.0)
    }
}

/// Where a plane path turns back, the frame turns half round in the plane; where
/// it goes back along the same line there is no plane to turn in, and `x` stays.
#[test]
fn a_path_that_turns_back_keeps_its_frame() {
    let start = in_plane(0.2, 0.9, 0.3);
    let normal = in_plane(0.0, 0.0, 1.0);
    for distance in DISTANCES {
        for at in [0.5, 0.618_033_988_7] {
            for bend in [0.0, 0.5] {
                let path = Custom {
                    origin: place(distance),
                    domain: ParameterRange::new(0.0, 1.0).unwrap(),
                    local: cusp(at, bend),
                };
                let rule = FrameRule::RotationMinimising { start };
                let frames = PathFrames::new(&path, rule, tol()).unwrap();
                let x = frames.frame_at(0.0).unwrap().x_axis();
                let mut asked = around_samples(&path);
                asked.extend(around(at, 1.0));
                for u in in_order(asked, path.domain) {
                    let turned = on_plane(&path, normal, start, u);
                    let expected = if bend == 0.0 { x } else { turned };
                    let what = format!("bend {bend} at {distance}");
                    assert_frame(
                        &frames.frame_at(u).unwrap(),
                        &path,
                        u,
                        expected,
                        1e-6,
                        &what,
                    );
                }
            }
        }
    }
}

/// The waves of `x` and `y`, the domain, and a parameter to ask around.
type Figure = (Waves, Waves, (f64, f64), f64);

/// Closed plane curves that are, at the parameter given, square to the chords
/// from both samples, or back at one, and all but so seen from the probes: the
/// longest second mirror there is 0.004 to 0.09.
#[test]
fn a_frame_comes_through_the_point_with_the_longest_mirror_however_short() {
    let figures: [Figure; 4] = [
        (
            &[(8.0, 1.0, 0.0), (8.0, 5.0, FRAC_PI_2)],
            &[(-7.0, 4.0, 0.0), (1.0, 2.0, 0.0)],
            (0.0, 6.0 * PI),
            PI,
        ),
        (
            &[(-7.0, 3.0, 0.0), (7.0, 1.0, FRAC_PI_2)],
            &[(13.0, 4.0, 0.0)],
            (-PI, 5.0 * PI),
            0.0,
        ),
        (
            &[(-6.0, 2.0, 0.0), (7.0, 3.0, 0.0)],
            &[(-10.0, 4.0, FRAC_PI_2)],
            (-PI, 5.0 * PI),
            3.0 * PI,
        ),
        (
            &[
                (2.580_276_276_692_960_6, 3.0, 0.0),
                (1.061_900_369_310_473_4, 5.0, 0.0),
            ],
            &[
                (6.091_875_688_440_891, 3.0, 0.0),
                (-3.370_434_725_913_615, 2.0, 0.0),
            ],
            (-PI, 5.0 * PI),
            14.073_429_952_608_578,
        ),
    ];
    let start = v(0.2, 0.9, 0.3);
    let rule = FrameRule::RotationMinimising { start };
    for (figure, (x, y, (low, high), again)) in figures.into_iter().enumerate() {
        for tilted in [false, true] {
            let place_in = if tilted { in_plane } else { v };
            for distance in DISTANCES {
                let path = Custom {
                    origin: place(distance),
                    domain: ParameterRange::new(low, high).unwrap(),
                    local: move |u, k| place_in(sum_of(x, u, k), sum_of(y, u, k), 0.0),
                };
                let frames = PathFrames::new(&path, rule, tol()).unwrap();
                let even = (0..=960).map(|i| low + (high - low) * f64::from(i) / 960.0);
                let asked = even.chain(around(again, high - low)).collect();
                for u in in_order(asked, path.domain) {
                    let x = on_plane(&path, place_in(0.0, 0.0, 1.0), start, u);
                    let what = format!("figure {figure}, {tilted}, at {distance}");
                    assert_frame(&frames.frame_at(u).unwrap(), &path, u, x, 1e-6, &what);
                }
            }
        }
    }
}
