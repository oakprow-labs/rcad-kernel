//! The map between the parameter of a circle's spline and the circle's angle.
//!
//! The reference values are from 60-digit decimal arithmetic: the angle of the
//! rational curve's own point, and the inverse of that by bisection.

use crate::arcs;

use arcs::{EPS, angle_size, arc, samples, standard_arcs, tilted};
use geometry::{Circle, Curve, GeometryError, ParameterRange, Point3};
use numeric::Tolerance;
use rcad_nurbs::{AngleMap, NurbsError};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

const ORIGIN: Point3 = Point3::new(0.0, 0.0, 0.0);

fn map(start: f64, end: f64) -> AngleMap {
    AngleMap::from_circle(&arc(tilted(ORIGIN), 1.0, start, end))
}

fn arc_count(start: f64, end: f64) -> usize {
    map(start, end).joins().len() - 1
}

#[track_caller]
fn assert_close(actual: f64, expected: f64, error: f64) {
    assert!(
        (actual - expected).abs() <= error,
        "{actual:?} vs {expected:?}, off by {:e}, allowed {error:e}",
        (actual - expected).abs()
    );
}

#[test]
fn an_arc_is_at_most_a_quarter_turn() {
    let three_quarters = 3.0 * FRAC_PI_2;
    for (end, count) in [
        (FRAC_PI_2.next_down(), 1),
        (FRAC_PI_2, 1),
        (FRAC_PI_2.next_up(), 2),
        (PI.next_down(), 2),
        (PI, 2),
        (PI.next_up(), 3),
        (three_quarters.next_down(), 3),
        (three_quarters, 3),
        (three_quarters.next_up(), 4),
        (TAU.next_down(), 4),
        (TAU, 4),
    ] {
        assert_eq!(arc_count(0.0, end), count, "end {end:?}");
    }
    let domain = ParameterRange::new(0.0, TAU.next_up()).unwrap();
    assert_eq!(
        Circle::new(tilted(ORIGIN), 1.0, domain, Tolerance::default()),
        Err(GeometryError::ExceedsFullTurn { domain })
    );
}

#[test]
fn the_quarter_turn_is_exact_away_from_zero() {
    assert_eq!(arc_count(-FRAC_PI_4, FRAC_PI_4), 1);
    // Longer than a quarter turn, though its length rounds to one.
    let longer = ParameterRange::new(-FRAC_PI_4, FRAC_PI_4.next_up()).unwrap();
    assert_eq!(longer.length(), FRAC_PI_2);
    assert_eq!(arc_count(longer.start(), longer.end()), 2);

    assert_eq!(arc_count(1.0, 1.0 + FRAC_PI_2), 1);
    assert_eq!(arc_count(1.0, (1.0 + FRAC_PI_2).next_up()), 2);

    for start in [0.1, -0.3, 0.7, 100.3, 8185.0] {
        for n in 1..=3 {
            let end = start + n as f64 * FRAC_PI_2;
            assert_eq!(arc_count(start, end), n, "from {start}, {n} quarter turns");
        }
    }

    let max = ParameterRange::MAX_ANGLE;
    assert_eq!(arc_count(-max, -max + TAU), 4);
    assert_eq!(arc_count(max - TAU, max), 4);
}

#[test]
fn joins_are_evenly_spaced_from_end_to_end() {
    assert_eq!(
        map(0.0, TAU).joins(),
        [0.0, FRAC_PI_2, PI, 3.0 * FRAC_PI_2, TAU]
    );
    for circle in standard_arcs() {
        let (map, domain) = (AngleMap::from_circle(&circle), circle.domain());
        let joins = map.joins();
        assert_eq!(map.domain(), domain);
        assert_eq!(joins[0].to_bits(), domain.start().to_bits());
        assert_eq!(joins[joins.len() - 1].to_bits(), domain.end().to_bits());
        let step = domain.length() / (joins.len() - 1) as f64;
        for pair in joins.windows(2) {
            assert!(pair[0] < pair[1], "{joins:?}");
            assert_close(pair[1] - pair[0], step, 2.0 * EPS * angle_size(domain));
        }
    }
}

#[test]
fn the_map_depends_on_the_domain_only() {
    let small = AngleMap::from_circle(&arc(tilted(ORIGIN), 1e-3, 1.0, 3.0));
    let moved = AngleMap::from_circle(&arc(tilted(Point3::new(9.0, 8.0, 7.0)), 1e6, 1.0, 3.0));
    assert_eq!(small, moved);
    assert_ne!(small, map(1.0, 3.0_f64.next_up()));
}

#[test]
fn joins_map_to_themselves_exactly() {
    for circle in standard_arcs() {
        let map = AngleMap::from_circle(&circle);
        for &join in map.joins() {
            assert_eq!(map.angle_at(join), Ok(join));
            assert_eq!(map.parameter_at(join), Ok(join));
        }
    }
}

#[test]
fn reference_values() {
    for (start, end, x, angle, parameter) in [
        (0.0, FRAC_PI_2, 0.1, 0.091678007118495, 0.10890730061952257),
        (
            0.0,
            FRAC_PI_2,
            0.3403,
            0.32426384468597597,
            0.356311189381911,
        ),
        (0.0, FRAC_PI_2, 1.5, 1.5062270189060625, 1.4932657771697198),
        (0.0, TAU, 2.0, 1.9848136903429072, 2.0148846576400423),
        (0.0, TAU, 6.0, 6.015623675667302, 5.984181121003861),
        (1.0, 1.5, 1.1, 1.0994985610822066, 1.1005016504371925),
        (0.0, 2.0, 0.7, 0.7035676284293584, 0.6964712092821531),
        (-3.0, 1.0, -1.8, -1.7928787736855072, -1.8073742871356018),
        (8185.0, 8190.0, 8185.5, 8185.495944921081, 8185.503938076403),
    ] {
        let map = map(start, end);
        let error = 4.0 * EPS * f64::max(1.0, f64::abs(x));
        assert_close(map.angle_at(x).unwrap(), angle, error);
        assert_close(map.parameter_at(x).unwrap(), parameter, error);
    }
}

#[test]
fn a_small_offset_from_a_join_keeps_its_digits() {
    // The slope at a join is sin(h) / h, on both sides of it. The next term of
    // the series is smaller by a factor of 1e-200.
    let slope = FRAC_PI_4.sin() / FRAC_PI_4;
    let (angle, parameter) = (slope * 1e-200, 1e-200 / slope);
    let after = map(0.0, FRAC_PI_2);
    let before = map(-FRAC_PI_2, 0.0);
    for (map, sign) in [(after, 1.0), (before, -1.0)] {
        let x = sign * 1e-200;
        let found = map.angle_at(x).unwrap();
        assert_close(found, sign * angle, 4.0 * EPS * angle);
        let found = map.parameter_at(x).unwrap();
        assert_close(found, sign * parameter, 4.0 * EPS * parameter);
    }
}

#[test]
fn an_arc_is_symmetric_about_its_middle() {
    let map = map(0.0, FRAC_PI_2);
    assert_close(map.angle_at(FRAC_PI_4).unwrap(), FRAC_PI_4, EPS);
    assert_close(map.parameter_at(FRAC_PI_4).unwrap(), FRAC_PI_4, EPS);
    for i in 0..=64 {
        let x = f64::from(i) / 64.0 * FRAC_PI_2;
        let (low, high) = (map.angle_at(x), map.angle_at(FRAC_PI_2 - x));
        assert_close(low.unwrap() + high.unwrap(), FRAC_PI_2, 4.0 * EPS);
        let (low, high) = (map.parameter_at(x), map.parameter_at(FRAC_PI_2 - x));
        assert_close(low.unwrap() + high.unwrap(), FRAC_PI_2, 4.0 * EPS);
    }
}

#[test]
fn each_direction_undoes_the_other() {
    for circle in standard_arcs() {
        let (map, domain) = (AngleMap::from_circle(&circle), circle.domain());
        let error = 4.0 * EPS * angle_size(domain);
        let beside_joins = map
            .joins()
            .iter()
            .flat_map(|j| [j.next_down(), j.next_up()])
            .filter(|&x| domain.check(x).is_ok());
        for x in samples(domain).chain(beside_joins) {
            let angle = map.angle_at(x).unwrap();
            let parameter = map.parameter_at(x).unwrap();
            assert_eq!(domain.check(angle), Ok(()));
            assert_eq!(domain.check(parameter), Ok(()));
            assert_close(map.parameter_at(angle).unwrap(), x, error);
            assert_close(map.angle_at(parameter).unwrap(), x, error);
        }
    }
}

#[test]
fn both_directions_increase() {
    for circle in standard_arcs() {
        let map = AngleMap::from_circle(&circle);
        let xs: Vec<f64> = samples(circle.domain()).collect();
        for pair in xs.windows(2) {
            assert!(map.angle_at(pair[0]).unwrap() < map.angle_at(pair[1]).unwrap());
            assert!(map.parameter_at(pair[0]).unwrap() < map.parameter_at(pair[1]).unwrap());
        }
    }
}

#[test]
fn the_parameter_is_not_the_angle() {
    let map = map(0.0, FRAC_PI_2);
    let largest = (0..=1000)
        .map(|i| f64::from(i) / 1000.0 * FRAC_PI_2)
        .map(|t| (map.angle_at(t).unwrap() - t).abs())
        .fold(0.0, f64::max);
    assert!((0.01603..0.01604).contains(&largest), "{largest}");
}

#[test]
fn outside_the_domain_is_an_error() {
    let on = map(1.0, 2.0);
    let domain = ParameterRange::new(1.0, 2.0).unwrap();
    for end in [1.0, 2.0] {
        assert_eq!(on.angle_at(end), Ok(end));
        assert_eq!(on.parameter_at(end), Ok(end));
    }
    for x in [
        1.0_f64.next_down(),
        2.0_f64.next_up(),
        f64::NAN,
        f64::INFINITY,
        f64::NEG_INFINITY,
    ] {
        for result in [on.angle_at(x), on.parameter_at(x)] {
            let Err(NurbsError::ParameterOutOfDomain {
                parameter,
                domain: d,
            }) = result
            else {
                panic!("{x}: {result:?}");
            };
            assert_eq!(parameter.to_bits(), x.to_bits());
            assert_eq!(d, domain);
        }
    }
    // A whole turn is not taken off.
    assert!(map(0.0, 2.0).parameter_at(2.0 + TAU).is_err());
    assert!(map(0.0, 2.0).angle_at(2.0 + TAU).is_err());
}

#[test]
fn the_smallest_arc_gives_numbers() {
    // Two of the smallest f64s long: half an offset rounds to zero.
    let domain = ParameterRange::new(0.0, 1e-323).unwrap();
    let tolerance = Tolerance::new(1e-20, 1e-11).unwrap();
    let circle = Circle::new(tilted(ORIGIN), 1.7e308, domain, tolerance).unwrap();
    let map = AngleMap::from_circle(&circle);
    assert_eq!(map.parameter_at(5e-324), Ok(5e-324));
    assert_eq!(domain.check(map.angle_at(5e-324).unwrap()), Ok(()));
}
