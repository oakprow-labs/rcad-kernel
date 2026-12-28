//! `Curve::restricted` and `Curve2::restricted`: the same curve over a smaller range, at
//! the same parameters. The oracle is the original curve at equal parameters,
//! bit for bit, since no analytic curve inserts a knot.

use numeric::Tolerance;
use rcad_geometry::{
    Circle, Circle2, Curve, Curve2, Ellipse, Ellipse2, Frame, GeometryError, Line, Line2,
    ParameterRange, Point2, Point3, Vector2, Vector3, Winding,
};
use std::f64::consts::{PI, TAU};

fn range(start: f64, end: f64) -> ParameterRange {
    ParameterRange::new(start, end).unwrap()
}

fn tol() -> Tolerance {
    Tolerance::default()
}

fn frame() -> Frame {
    Frame::new(
        Point3::new(10.0, -20.0, 30.0),
        Vector3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, 0.0, 0.0),
        tol(),
    )
    .unwrap()
}

fn line() -> Line {
    Line::new(
        Point3::new(1.0, 2.0, 3.0),
        Vector3::new(1.0, -2.0, 0.5),
        range(-3.0, 7.0),
        tol(),
    )
    .unwrap()
}

fn circle(domain: ParameterRange, radius: f64) -> Circle {
    Circle::new(frame(), radius, domain, tol()).unwrap()
}

fn ellipse(domain: ParameterRange, x: f64, y: f64) -> Ellipse {
    Ellipse::new(frame(), x, y, domain, tol()).unwrap()
}

fn line2() -> Line2 {
    Line2::new(
        Point2::new(1.0, 2.0),
        Vector2::new(0.5, -3.0),
        range(-3.0, 7.0),
    )
    .unwrap()
}

fn circle2(domain: ParameterRange) -> Circle2 {
    Circle2::new(
        Point2::new(1.0, 2.0),
        Vector2::new(3.0, 1.0),
        Winding::CounterClockwise,
        domain,
    )
    .unwrap()
}

fn ellipse2(domain: ParameterRange) -> Ellipse2 {
    Ellipse2::new(
        Point2::new(1.0, 2.0),
        Vector2::new(3.0, 0.0),
        Vector2::new(0.0, 1.5),
        domain,
        tol(),
    )
    .unwrap()
}

/// Thirty-three parameters from `start` to `end`, both ends exact.
fn samples(r: ParameterRange) -> Vec<f64> {
    let mut u: Vec<f64> = (0..33)
        .map(|i| r.start() + r.length() * i as f64 / 32.0)
        .collect();
    u[0] = r.start();
    u[32] = r.end();
    u
}

fn assert_same_curve(whole: &dyn Curve, r: ParameterRange) {
    let part = whole.restricted(r, tol()).unwrap();
    assert_eq!(part.domain(), r);
    for u in samples(r) {
        assert_eq!(part.evaluate(u), whole.evaluate(u), "at {u}");
        assert_eq!(part.derivatives(u, 2), whole.derivatives(u, 2), "at {u}");
    }
}

fn assert_same_curve2(whole: &dyn Curve2, r: ParameterRange) {
    let part = whole.restricted(r).unwrap();
    assert_eq!(part.domain(), r);
    for t in samples(r) {
        assert_eq!(part.evaluate(t), whole.evaluate(t), "at {t}");
        assert_eq!(part.derivatives(t, 2), whole.derivatives(t, 2), "at {t}");
    }
}

fn one_ulp_below(x: f64) -> f64 {
    x.next_down()
}

fn one_ulp_above(x: f64) -> f64 {
    x.next_up()
}

#[test]
fn a_range_inside_gives_the_same_points() {
    assert_same_curve(&line(), range(-1.5, 4.25));
    assert_same_curve(&circle(range(-1.0, 5.0), 2.5), range(0.25, 3.0));
    assert_same_curve(&ellipse(range(-1.0, 5.0), 3.0, 1.5), range(0.25, 3.0));
    assert_same_curve2(&line2(), range(-1.5, 4.25));
    assert_same_curve2(&circle2(range(-1.0, 5.0)), range(0.25, 3.0));
    assert_same_curve2(&ellipse2(range(-1.0, 5.0)), range(0.25, 3.0));
}

#[test]
fn a_range_equal_to_the_domain_is_the_whole_curve() {
    let (l, c, e) = (
        line(),
        circle(range(-1.0, 5.0), 2.5),
        ellipse(range(0.0, TAU), 3.0, 1.5),
    );
    assert_same_curve(&l, l.domain());
    assert_same_curve(&c, c.domain());
    assert_same_curve(&e, e.domain());
    let (l2, c2, e2) = (
        line2(),
        circle2(range(-1.0, 5.0)),
        ellipse2(range(0.0, TAU)),
    );
    assert_same_curve2(&l2, l2.domain());
    assert_same_curve2(&c2, c2.domain());
    assert_same_curve2(&e2, e2.domain());
}

#[test]
fn a_range_sharing_one_end_with_the_domain_is_accepted() {
    let c = circle(range(-1.0, 5.0), 2.5);
    assert_same_curve(&c, range(-1.0, 0.0));
    assert_same_curve(&c, range(0.0, 5.0));
    let l2 = line2();
    assert_same_curve2(&l2, range(-3.0, 0.0));
    assert_same_curve2(&l2, range(0.0, 7.0));
}

#[test]
fn an_end_one_ulp_outside_the_domain_is_an_error_naming_that_end() {
    let curves: Vec<Box<dyn Curve>> = vec![
        Box::new(line()),
        Box::new(circle(range(-1.0, 5.0), 2.5)),
        Box::new(ellipse(range(-1.0, 5.0), 3.0, 1.5)),
    ];
    for c in &curves {
        let d = c.domain();
        let below = one_ulp_below(d.start());
        assert_eq!(
            c.restricted(range(below, d.start() + 1.0), tol()).err(),
            Some(GeometryError::ParameterOutOfDomain {
                parameter: below,
                domain: d
            })
        );
        let above = one_ulp_above(d.end());
        assert_eq!(
            c.restricted(range(d.end() - 1.0, above), tol()).err(),
            Some(GeometryError::ParameterOutOfDomain {
                parameter: above,
                domain: d
            })
        );
    }
}

#[test]
fn an_end_one_ulp_outside_a_pcurve_domain_is_an_error_naming_that_end() {
    let curves: Vec<Box<dyn Curve2>> = vec![
        Box::new(line2()),
        Box::new(circle2(range(-1.0, 5.0))),
        Box::new(ellipse2(range(-1.0, 5.0))),
    ];
    for c in &curves {
        let d = c.domain();
        let below = one_ulp_below(d.start());
        assert_eq!(
            c.restricted(range(below, d.start() + 1.0)).err(),
            Some(GeometryError::ParameterOutOfDomain {
                parameter: below,
                domain: d
            })
        );
        let above = one_ulp_above(d.end());
        assert_eq!(
            c.restricted(range(d.end() - 1.0, above)).err(),
            Some(GeometryError::ParameterOutOfDomain {
                parameter: above,
                domain: d
            })
        );
    }
}

#[test]
fn a_range_far_outside_the_domain_is_an_error() {
    let c = circle(range(0.0, 1.0), 2.5);
    assert!(matches!(
        c.restricted(range(2.0, 3.0), tol()),
        Err(GeometryError::ParameterOutOfDomain { parameter, .. }) if parameter == 2.0
    ));
}

// A `ParameterRange` is never reversed or empty, so `restricted` cannot be handed
// one: the error comes earlier, when the range is built.
#[test]
fn a_reversed_or_empty_range_cannot_be_built() {
    for (start, end) in [(2.0, 1.0), (1.0, 1.0)] {
        assert_eq!(
            ParameterRange::new(start, end),
            Err(GeometryError::InvalidParameterRange { start, end })
        );
    }
}

// Line and unit circle: the arc length is the parameter length, exactly.
#[test]
fn a_length_of_exactly_the_tolerance_is_accepted_and_just_under_is_not() {
    let t = tol().linear();
    let l = Line::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        range(0.0, 10.0),
        tol(),
    )
    .unwrap();
    let c = circle(range(0.0, TAU), 1.0);
    let e = ellipse(range(0.0, TAU), 1.0, 1.0);
    let curves: [&dyn Curve; 3] = [&l, &c, &e];
    for curve in curves {
        let at = curve.restricted(range(0.0, t), tol()).unwrap();
        assert_eq!(at.domain(), range(0.0, t));
        let over = one_ulp_above(t);
        assert_eq!(
            curve.restricted(range(0.0, over), tol()).unwrap().domain(),
            range(0.0, over)
        );
        let under = one_ulp_below(t);
        assert!(matches!(
            curve.restricted(range(0.0, under), tol()),
            Err(GeometryError::ExtentBelowTolerance { .. })
        ));
    }
    let under = one_ulp_below(t);
    for curve in [&l as &dyn Curve, &c] {
        assert_eq!(
            curve.restricted(range(0.0, under), tol()).err(),
            Some(GeometryError::ExtentBelowTolerance { extent: under })
        );
    }
    assert_extent_just_under(e.restricted(range(0.0, under), tol()), under);
}

/// An ellipse with equal radii is measured by an inscribed polygon, which is
/// never longer than the radius times the angle and only a few ulps shorter.
fn assert_extent_just_under(
    result: Result<std::sync::Arc<dyn Curve + Send + Sync>, GeometryError>,
    arc: f64,
) {
    match result.err() {
        Some(GeometryError::ExtentBelowTolerance { extent }) => {
            assert!(extent <= arc, "{extent} over {arc}");
            assert!(extent > arc * (1.0 - 1e-14), "{extent} far under {arc}");
        }
        other => panic!("expected ExtentBelowTolerance, got {other:?}"),
    }
}

#[test]
fn a_length_of_exactly_the_tolerance_in_the_middle_of_the_domain() {
    let t = tol().linear();
    let l = Line::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(1.0, 0.0, 0.0),
        range(0.0, 10.0),
        tol(),
    )
    .unwrap();
    let c = circle(range(0.0, TAU), 1.0);
    let curves: [&dyn Curve; 2] = [&l, &c];
    for curve in curves {
        assert!(curve.restricted(range(2.0, 2.0 + t), tol()).is_ok());
        assert!(
            curve
                .restricted(range(2.0, one_ulp_above(2.0 + t)), tol())
                .is_ok()
        );
        assert!(matches!(
            curve.restricted(range(2.0, one_ulp_below(2.0 + t)), tol()),
            Err(GeometryError::ExtentBelowTolerance { .. })
        ));
    }
}

// The seam of a full turn is where the parameter wraps, 0 and 2π.
#[test]
fn parts_of_a_full_circle_meet_at_the_seam_and_close() {
    let c = circle(range(0.0, TAU), 2.5);
    let first = c.restricted(range(0.0, PI), tol()).unwrap();
    let second = c.restricted(range(PI, TAU), tol()).unwrap();
    assert_eq!(first.evaluate(PI), second.evaluate(PI));
    assert_eq!(first.evaluate(0.0), c.evaluate(0.0));
    assert_eq!(second.evaluate(TAU), c.evaluate(TAU));
    let gap = first.evaluate(0.0).unwrap() - second.evaluate(TAU).unwrap();
    assert!(tol().is_zero(gap.length()));
    assert_same_curve(&c, range(TAU - 1.0, TAU));
    assert_same_curve(&c, range(0.0, 1.0));
    assert_same_curve(&c, c.domain());
}

#[test]
fn a_circle_whose_domain_straddles_the_seam_keeps_its_parameters() {
    let c = circle(range(-PI, PI), 2.5);
    assert_same_curve(&c, range(-1.0, 1.0));
    assert_same_curve(&c, range(-PI, 0.0));
    assert_same_curve(&c, range(0.0, PI));
    let part = c.restricted(range(-1.0, 1.0), tol()).unwrap();
    assert_eq!(part.evaluate(-1.0), c.evaluate(-1.0));
    assert_eq!(part.evaluate(0.0), c.evaluate(0.0));
    assert!(part.evaluate(1.0 + 1e-9).is_err());
    assert!(part.evaluate(-1.0 - 1e-9).is_err());
}

#[test]
fn a_part_is_evaluated_only_inside_its_own_range() {
    let l = line();
    let part = l.restricted(range(0.0, 2.0), tol()).unwrap();
    assert!(part.evaluate(0.0).is_ok() && part.evaluate(2.0).is_ok());
    assert_eq!(
        part.evaluate(one_ulp_above(2.0)),
        Err(GeometryError::ParameterOutOfDomain {
            parameter: one_ulp_above(2.0),
            domain: range(0.0, 2.0)
        })
    );
    assert!(part.evaluate(one_ulp_below(0.0)).is_err());
}

#[test]
fn a_part_of_a_part_is_a_part_of_the_original() {
    let c = ellipse(range(-1.0, 5.0), 3.0, 1.5);
    let twice = c
        .restricted(range(0.0, 4.0), tol())
        .unwrap()
        .restricted(range(1.0, 2.0), tol())
        .unwrap();
    assert_eq!(twice.domain(), range(1.0, 2.0));
    for u in samples(range(1.0, 2.0)) {
        assert_eq!(twice.evaluate(u), c.evaluate(u));
    }
}

#[test]
fn a_pcurve_part_of_a_full_circle_closes_across_the_seam() {
    let c = circle2(range(0.0, TAU));
    let first = c.restricted(range(0.0, PI)).unwrap();
    let second = c.restricted(range(PI, TAU)).unwrap();
    assert_eq!(first.evaluate(PI), second.evaluate(PI));
    assert_eq!(first.evaluate(0.0), c.evaluate(0.0));
    assert_eq!(second.evaluate(TAU), c.evaluate(TAU));
    assert_same_curve2(&c, range(TAU - 1.0, TAU));
}

#[test]
fn a_part_keeps_the_curve_type_and_its_data() {
    let r = range(0.25, 3.0);
    let l = line();
    let part = l.restricted(r, tol()).unwrap();
    let got = part.as_any().downcast_ref::<Line>().unwrap();
    assert_eq!((got.origin(), got.direction()), (l.origin(), l.direction()));
    let c = circle(range(-1.0, 5.0), 2.5);
    let part = c.restricted(r, tol()).unwrap();
    let got = part.as_any().downcast_ref::<Circle>().unwrap();
    assert_eq!((got.frame(), got.radius()), (c.frame(), c.radius()));
    let e = ellipse(range(-1.0, 5.0), 3.0, 1.5);
    let part = e.restricted(r, tol()).unwrap();
    let got = part.as_any().downcast_ref::<Ellipse>().unwrap();
    assert_eq!(
        (got.frame(), got.x_radius(), got.y_radius()),
        (e.frame(), e.x_radius(), e.y_radius())
    );

    let l2 = line2();
    let part = l2.restricted(r).unwrap();
    let got = part.as_any().downcast_ref::<Line2>().unwrap();
    assert_eq!((got.origin(), got.velocity()), (l2.origin(), l2.velocity()));
    let c2 = circle2(range(-1.0, 5.0));
    let part = c2.restricted(r).unwrap();
    let got = part.as_any().downcast_ref::<Circle2>().unwrap();
    assert_eq!(
        (got.centre(), got.start(), got.winding()),
        (c2.centre(), c2.start(), c2.winding())
    );
    let e2 = ellipse2(range(-1.0, 5.0));
    let part = e2.restricted(r).unwrap();
    let got = part.as_any().downcast_ref::<Ellipse2>().unwrap();
    assert_eq!(
        (got.centre(), got.start(), got.quarter()),
        (e2.centre(), e2.start(), e2.quarter())
    );
}

#[test]
fn with_both_ends_outside_the_start_is_reported() {
    let c = circle(range(-1.0, 5.0), 2.5);
    let (below, above) = (one_ulp_below(-1.0), one_ulp_above(5.0));
    assert_eq!(
        c.restricted(range(below, above), tol()).err(),
        Some(GeometryError::ParameterOutOfDomain {
            parameter: below,
            domain: c.domain()
        })
    );
    let c2 = circle2(range(-1.0, 5.0));
    assert_eq!(
        c2.restricted(range(below, above)).err(),
        Some(GeometryError::ParameterOutOfDomain {
            parameter: below,
            domain: c2.domain()
        })
    );
}

// The length of an arc is its radius times its angle: with radius 2, half the
// tolerance in angle is exactly the tolerance in length.
#[test]
fn an_arc_length_scales_with_the_radius() {
    let t = tol().linear();
    let c = circle(range(0.0, TAU), 2.0);
    let e = ellipse(range(0.0, TAU), 2.0, 2.0);
    let under = range(0.0, one_ulp_below(t / 2.0));
    assert!(c.restricted(range(0.0, t / 2.0), tol()).is_ok());
    assert_eq!(
        c.restricted(under, tol()).err(),
        Some(GeometryError::ExtentBelowTolerance {
            extent: 2.0 * under.end()
        })
    );
    assert!(e.restricted(range(0.0, t / 2.0), tol()).is_ok());
    assert_extent_just_under(e.restricted(under, tol()), 2.0 * under.end());
}

// The constructors refuse a radius under the tolerance, and so does a part
// taken under a coarser tolerance than the curve was built with, even when
// the arc itself is long enough. A radius of exactly the tolerance passes.
#[test]
fn a_radius_under_a_coarser_tolerance_is_refused() {
    let coarse = Tolerance::new(1.0, tol().angular()).unwrap();
    let long = range(0.0, 3.0);
    let small = GeometryError::ExtentBelowTolerance { extent: 0.5 };
    let c = circle(range(0.0, TAU), 0.5);
    assert_eq!(c.restricted(long, coarse).err(), Some(small));
    let (wide, tall) = (
        ellipse(range(0.0, TAU), 2.0, 0.5),
        ellipse(range(0.0, TAU), 0.5, 2.0),
    );
    assert_eq!(wide.restricted(long, coarse).err(), Some(small));
    assert_eq!(tall.restricted(long, coarse).err(), Some(small));
    let exact = circle(range(0.0, TAU), 1.0);
    assert!(exact.restricted(long, coarse).is_ok());
    let below = circle(range(0.0, TAU), one_ulp_below(1.0));
    assert_eq!(
        below.restricted(long, coarse).err(),
        Some(GeometryError::ExtentBelowTolerance {
            extent: one_ulp_below(1.0)
        })
    );
}

// An ellipse's arc is measured by the radius it is nearest to, not the larger
// one: along the short axis's ends it moves at the smaller radius.
#[test]
fn an_elliptic_arc_is_measured_at_its_own_speed() {
    let t = tol().linear();
    let e = ellipse(range(0.0, TAU), 4.0, 1.0);
    // At u = 0 the speed is the y radius, 1.
    assert!(e.restricted(range(0.0, t / 2.0), tol()).is_err());
    assert!(e.restricted(range(0.0, 2.0 * t), tol()).is_ok());
}

// A p-curve's parameter is not a length in mm, so a part of it has no floor.
#[test]
fn a_pcurve_part_has_no_length_floor() {
    let r = range(1.0, one_ulp_above(1.0));
    let (l2, c2, e2) = (
        line2(),
        circle2(range(-1.0, 5.0)),
        ellipse2(range(-1.0, 5.0)),
    );
    let curves: [&dyn Curve2; 3] = [&l2, &c2, &e2];
    for curve in curves {
        assert_eq!(curve.restricted(r).unwrap().domain(), r);
    }
}
