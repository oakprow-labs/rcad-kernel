use super::{
    assert_turn_limit, custom_tolerance_cases, invalid_radii, range, tilted_frame, world_frame,
};
use numeric::Tolerance;
use rcad_geometry::{
    BoundingBox, Circle, Curve, Ellipse, Frame, GeometryError, ParameterRange, Point3, Vector3,
};
use shape_checks::{ROUNDING, assert_near, assert_points_near, check_curve};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, SQRT_2, TAU};

const FULL: ParameterRange = ParameterRange::FULL_TURN;
const EPS: f64 = f64::EPSILON;

fn t() -> Tolerance {
    Tolerance::default()
}

fn ellipse(frame: Frame, a: f64, b: f64, domain: ParameterRange) -> Ellipse {
    Ellipse::new(frame, a, b, domain, t()).unwrap()
}

fn norm(p: Point3) -> f64 {
    Vector3::new(p.x, p.y, p.z).length()
}

fn assert_box(e: &Ellipse, min: Point3, max: Point3) {
    let b = e.bounding_box().unwrap();
    assert_points_near(b.min(), min, "min");
    assert_points_near(b.max(), max, "max");
}

// The contract every curve meets: derivatives against finite differences,
// the box against samples, the domain and the order limit.
#[test]
fn meets_the_curve_contract() {
    let radii: [(f64, f64); 7] = [
        (3.0, 2.0),
        (2.0, 3.0),
        (2.0, 2.0),
        (1e3, 1e-2),
        (1e-2, 1e3),
        (1e-3, 2e-3),
        (1e4, 3e4),
    ];
    for frame in [tilted_frame(), world_frame()] {
        for (a, b) in radii {
            // 32 samples miss an extreme by r * (2 pi / 32)^2 / 8 = 0.0048 r.
            let looseness = 0.01 * a.max(b);
            for domain in [FULL, range(-4.0, -1.0), range(8190.0, 8192.0)] {
                // Order 5 goes once round the four derivatives.
                check_curve(&ellipse(frame, a, b, domain), 5, looseness);
            }
        }
    }
}

// u is the angle on the unit circle that the ellipse stretches, so at a
// quarter turn the point is on an axis, and at an eighth it is not at 45
// degrees from the centre.
#[test]
fn parameter_is_the_ellipses_own_angle() {
    let e = ellipse(world_frame(), 3.0, 2.0, FULL);
    assert_eq!(e.evaluate(0.0), Ok(Point3::new(3.0, 0.0, 0.0)));
    for (u, x, y) in [(FRAC_PI_2, 0.0, 2.0), (PI, -3.0, 0.0)] {
        assert_points_near(e.evaluate(u).unwrap(), Point3::new(x, y, 0.0), "quarter");
    }
    let eighth = e.evaluate(FRAC_PI_4).unwrap();
    let expected = Point3::new(3.0 / SQRT_2, 2.0 / SQRT_2, 0.0);
    assert_points_near(eighth, expected, "eighth");
    // The direction from the centre has y / x = 2 / 3, not 1.
    assert!((eighth.y / eighth.x - 2.0 / 3.0).abs() < ROUNDING);
    let d = e.derivatives(0.0, 2).unwrap();
    assert_eq!(d.get(1), Some(Vector3::new(0.0, 2.0, 0.0)));
    assert_eq!(d.get(2), Some(Vector3::new(-3.0, 0.0, 0.0)));
}

#[test]
fn the_accessors_return_what_was_given() {
    let f = tilted_frame();
    let e = ellipse(f, 2.5, 4.0, range(0.5, 2.0));
    assert_eq!(*e.frame(), f);
    assert_eq!((e.x_radius(), e.y_radius()), (2.5, 4.0));
    assert_eq!(e.domain(), range(0.5, 2.0));
}

// Every point satisfies (x/a)^2 + (y/b)^2 = 1 and z = 0 in the frame.
#[test]
fn points_satisfy_the_implicit_equation() {
    let radii: [(f64, f64); 5] = [(3.0, 2.0), (2.0, 3.0), (2.0, 2.0), (1e3, 1.0), (1.0, 1e3)];
    for frame in [tilted_frame(), world_frame()] {
        for (a, b) in radii {
            let e = ellipse(frame, a, b, FULL);
            let (max, min) = (a.max(b), a.min(b));
            // Subtracting the origin carries EPS * (|O| + max), and dividing
            // by the smaller radius magnifies it.
            let scale = norm(frame.origin()) + max;
            for i in 0..=256 {
                let u = TAU * f64::from(i) / 256.0;
                let d = e.evaluate(u).unwrap() - frame.origin();
                let (x, y, z) = (
                    d.dot(frame.x_axis()),
                    d.dot(frame.y_axis()),
                    d.dot(frame.z_axis()),
                );
                let residual = (x / a).powi(2) + (y / b).powi(2) - 1.0;
                assert!(
                    residual.abs() <= 16.0 * EPS * scale / min,
                    "{a} {b} {u}: {residual:e}"
                );
                assert!(z.abs() <= 16.0 * EPS * scale, "{a} {b} {u}: z {z:e}");
            }
        }
    }
}

// The plane z = x cuts the cylinder x^2 + y^2 = r^2 in an ellipse whose
// radii are r * sqrt(2) along the slope and r across it.
#[test]
fn a_plane_cutting_a_cylinder_at_45_degrees() {
    let r = 2.0;
    let frame = Frame::new(
        Point3::new(0.0, 0.0, 0.0),
        Vector3::new(-1.0, 0.0, 1.0),
        Vector3::new(1.0, 0.0, 1.0),
        t(),
    )
    .unwrap();
    let e = ellipse(frame, r * SQRT_2, r, FULL);
    assert_eq!(e.x_radius() / e.y_radius(), SQRT_2);
    for i in 0..=64 {
        let p = e.evaluate(TAU * f64::from(i) / 64.0).unwrap();
        assert!((p.x * p.x + p.y * p.y - r * r).abs() <= 1e-12, "{p:?}");
        assert!((p.z - p.x).abs() <= 1e-12, "{p:?}");
    }
}

// The perimeter. 4 * 2 sqrt(2) * E(m = 1/2), with E the complete elliptic
// integral of the second kind, is 15.280791156110848. That value was worked
// out outside the kernel, from the arithmetic-geometric mean.
#[test]
fn perimeter_is_bracketed_and_integrates_exactly() {
    const PERIMETER: f64 = 15.280791156110848;
    let f = tilted_frame();
    let e = ellipse(f, 2.0 * SQRT_2, 2.0, FULL);
    let at = |u: f64| e.evaluate(u).unwrap();

    // Convex, nested curves: the polygon through points of the ellipse is
    // inside it, and the one with corners pushed out to the tangents is
    // outside it.
    let n = 1024_u32;
    let step = TAU / f64::from(n);
    let origin = f.origin();
    let inscribed: f64 = (0..n)
        .map(|i| (at(step * f64::from(i + 1)) - at(step * f64::from(i))).length())
        .sum();
    let out = 1.0 / (PI / f64::from(n)).cos();
    let corner = |i: u32| origin + (at(step * (f64::from(i) + 0.5)) - origin) * out;
    let circumscribed: f64 = (0..n)
        .map(|i| (corner((i + 1) % n) - corner(i)).length())
        .sum();
    assert!(inscribed < PERIMETER, "{inscribed}");
    assert!(circumscribed > PERIMETER, "{circumscribed}");
    // About 4.7e-6 apart in all, far above rounding and far under 1e-5.
    assert!(inscribed > PERIMETER * (1.0 - 1e-5), "{inscribed}");
    assert!(circumscribed < PERIMETER * (1.0 + 1e-5), "{circumscribed}");

    // The trapezoid rule on a smooth periodic function converges
    // geometrically, so 64 terms leave only rounding.
    let terms = 64_u32;
    let sum: f64 = (0..terms)
        .map(|i| {
            let d = e.derivatives(TAU * f64::from(i) / f64::from(terms), 1);
            d.unwrap().get(1).unwrap().length()
        })
        .sum();
    let trapezoid = TAU / f64::from(terms) * sum;
    assert!((trapezoid - PERIMETER).abs() <= 1e-12, "{trapezoid}");
}

// A full ellipse reaches sqrt((a X_i)^2 + (b Y_i)^2) from its centre along
// model axis i.
#[test]
fn box_of_a_full_ellipse_is_exact() {
    let f = tilted_frame();
    let (x, y) = (f.x_axis(), f.y_axis());
    for (a, b) in [(3.0, 2.0), (2.0, 3.0), (1e3, 1.0)] {
        for start in [0.0, 1.0, -5.0, 8180.0] {
            let e = ellipse(f, a, b, range(start, start + TAU));
            let reach = |x: f64, y: f64| ((a * x).powi(2) + (b * y).powi(2)).sqrt();
            let half = Vector3::new(reach(x.x, y.x), reach(x.y, y.y), reach(x.z, y.z));
            let bound = 1e-12 * a.max(b).max(1.0);
            let b = e.bounding_box().unwrap();
            for (actual, expected) in [(b.min(), f.origin() - half), (b.max(), f.origin() + half)] {
                assert!((actual - expected).length() <= bound, "{a} {start}");
            }
        }
    }
}

// Whole turns away, the same arc has the same box, and it holds only the
// extremes the arc reaches.
#[test]
fn box_of_an_arc_includes_only_the_extremes_it_reaches() {
    let (a, b) = (3.0, 2.0);
    let s = 1.0 / SQRT_2;
    let p = |x, y| Point3::new(x, y, 0.0);
    for turn in [-2.0 * TAU, 0.0, TAU] {
        let arc = |lo: f64, hi: f64| ellipse(world_frame(), a, b, range(turn + lo, turn + hi));
        let q = FRAC_PI_4;
        // Each is the arc from one odd multiple of a quarter of a quarter turn
        // to the next, round one extreme.
        assert_box(&arc(q, 3.0 * q), p(-a * s, b * s), p(a * s, b)); // +y
        assert_box(&arc(3.0 * q, 5.0 * q), p(-a, -b * s), p(-a * s, b * s)); // -x
        assert_box(&arc(5.0 * q, 7.0 * q), p(-a * s, -b), p(a * s, -b * s)); // -y
        assert_box(&arc(7.0 * q, 9.0 * q), p(a * s, -b * s), p(a, b * s)); // +x
        assert_box(&arc(0.0, FRAC_PI_2), p(0.0, 0.0), p(a, b)); // ends on two
        let (lo, hi) = (0.25_f64, 0.5_f64);
        assert_box(
            &arc(lo, hi),
            p(a * hi.cos(), b * lo.sin()),
            p(a * lo.cos(), b * hi.sin()),
        ); // none
    }
}

// Against dense samples: the box is never inside them by more than
// rounding, and never outside by more than a sample step can account for.
#[test]
fn box_of_tilted_arcs_matches_dense_samples() {
    const N: u32 = 4096;
    // The farthest a sampled extremum is from the true one along an axis is
    // r * step^2 / 8, with r at most 3 and the step at most 5 / 4096.
    const MISS: f64 = 2e-6;
    let inside = 40.0 * ROUNDING;
    for (a, b) in [(3.0, 2.0), (2.0, 3.0)] {
        for i in 0..12 {
            let start = f64::from(i) - 6.0;
            for span in [0.1, 1.5, 3.0, 5.0] {
                let e = ellipse(tilted_frame(), a, b, range(start, start + span));
                let at = |k: u32| e.evaluate(start + span * f64::from(k) / f64::from(N));
                let point_box = |p| BoundingBox::from_corners(p, p).unwrap();
                let sampled = (0..N)
                    .map(|k| point_box(at(k).unwrap()))
                    .reduce(BoundingBox::union)
                    .unwrap()
                    .union(point_box(e.evaluate(e.domain().end()).unwrap()));
                let found = e.bounding_box().unwrap();
                let axes = |p: Point3| [p.x, p.y, p.z];
                for k in 0..3 {
                    let (lo, hi) = (axes(found.min())[k], axes(found.max())[k]);
                    let (slo, shi) = (axes(sampled.min())[k], axes(sampled.max())[k]);
                    let what = format!("{a} {b} {start} {span} axis {k}");
                    assert!(lo <= slo + inside && lo >= slo - MISS, "min {what}");
                    assert!(hi >= shi - inside && hi <= shi + MISS, "max {what}");
                }
            }
        }
    }
}

#[test]
fn covers_at_most_one_turn() {
    assert_turn_limit(|domain| Ellipse::new(world_frame(), 2.0, 1.0, domain, t()).map(|_| ()));
}

// A radius counts as zero below the tolerance, and exactly at it does not.
#[test]
fn rejects_radii_below_the_tolerance_and_accepts_it_exactly() {
    let tol = t().linear();
    let with = |a, b| Ellipse::new(world_frame(), a, b, FULL, t());
    for other in [1.0, tol] {
        for bad in [tol.next_down(), 0.0] {
            let error = Err(GeometryError::ExtentBelowTolerance { extent: bad });
            assert_eq!(with(bad, other), error, "x {bad} {other}");
            assert_eq!(with(other, bad), error, "y {bad} {other}");
        }
        for fine in [tol, tol.next_up()] {
            assert!(with(fine, other).is_ok(), "x {fine} {other}");
            assert!(with(other, fine).is_ok(), "y {fine} {other}");
        }
    }
    // With both too small and different, the error holds the x radius.
    for (a, b) in [
        (tol / 2.0, tol / 4.0),
        (tol / 4.0, tol / 2.0),
        (0.0, tol / 2.0),
    ] {
        assert_eq!(
            with(a, b),
            Err(GeometryError::ExtentBelowTolerance { extent: a })
        );
    }
}

// The caller's tolerance decides, not the default.
#[test]
fn uses_the_callers_linear_tolerance() {
    for (extent, tol, ok) in custom_tolerance_cases() {
        let new = |a, b, domain| Ellipse::new(world_frame(), a, b, domain, tol).is_ok();
        assert_eq!(new(extent, 1.0, FULL), ok, "x {extent}");
        assert_eq!(new(1.0, extent, FULL), ok, "y {extent}");
        assert_eq!(new(1.0, 1.0, range(0.0, extent)), ok, "arc {extent}");
    }
}

#[test]
fn rejects_negative_and_non_finite_radii() {
    let same_bits = |result: Result<Ellipse, GeometryError>, radius: f64| match result {
        Err(GeometryError::InvalidRadius { radius: r }) if r.to_bits() == radius.to_bits() => {}
        other => panic!("{radius} gave {other:?}"),
    };
    let with = |a, b| Ellipse::new(world_frame(), a, b, FULL, t());
    for bad in invalid_radii() {
        same_bits(with(bad, 1.0), bad);
        same_bits(with(1.0, bad), bad);
    }
    // Both bad and different: the x radius's.
    same_bits(with(-1.0, f64::NAN), -1.0);
    same_bits(with(f64::NAN, -1.0), f64::NAN);
    same_bits(with(f64::INFINITY, -2.0), f64::INFINITY);
}

// Radius, then the domain's limits, then extent.
#[test]
fn checks_run_in_order() {
    let over = range(0.0, TAU.next_up());
    let past = range(0.0, ParameterRange::MAX_ANGLE.next_up());
    let new = |a, b, domain| Ellipse::new(world_frame(), a, b, domain, t());
    assert_eq!(
        new(-1.0, 1.0, over),
        Err(GeometryError::InvalidRadius { radius: -1.0 })
    );
    assert_eq!(
        new(1.0, -1.0, past),
        Err(GeometryError::InvalidRadius { radius: -1.0 })
    );
    let tiny = t().linear() / 2.0;
    assert_eq!(
        new(tiny, 1.0, over),
        Err(GeometryError::ExceedsFullTurn { domain: over })
    );
    assert_eq!(
        new(1.0, tiny, past),
        Err(GeometryError::AngleOutOfRange { domain: past })
    );
    assert_eq!(
        new(tiny, 1.0, FULL),
        Err(GeometryError::ExtentBelowTolerance { extent: tiny })
    );
}

// With equal radii the arc rule is a circle's, to the last bit.
#[test]
fn equal_radii_follow_the_circles_arc_rule() {
    let tol = t().linear();
    // At 14.3 and 84.9 a sum of chords rounds up to the tolerance for arcs
    // that `Circle` finds just under it.
    for r in [tol, 1.5 * tol, 2.0, 7.7, 14.3, 84.9, 1e4, 1e6] {
        for start in [0.0, 1.0, -5.3, FRAC_PI_2] {
            let edge = start + tol / r;
            let (mut below, mut above) = (edge, edge);
            let mut ends = vec![edge];
            for _ in 0..20 {
                below = below.next_down();
                above = above.next_up();
                ends.extend([below, above]);
            }
            for end in ends.into_iter().filter(|&end| end > start) {
                let domain = range(start, end);
                let e = Ellipse::new(world_frame(), r, r, domain, t());
                let c = Circle::new(world_frame(), r, domain, t());
                assert_eq!(e.is_ok(), c.is_ok(), "r {r} [{start}, {end}]");
            }
        }
    }
    // At r = 2 the arc is exactly long enough at tol / 2, and not under it.
    let new = |end| Ellipse::new(world_frame(), 2.0, 2.0, range(0.0, end), t());
    assert!(new(tol / 2.0).is_ok());
    assert!(new((tol / 2.0).next_down()).is_err());
}

// Where the radii differ the arc's length is what counts, with the speed
// of the ellipse at its start.
#[test]
fn arc_length_is_judged_at_the_speed_where_the_arc_starts() {
    let tol = t().linear();
    let new = |a, b, start: f64, length: f64| {
        let domain = range(start, start + length);
        Ellipse::new(world_frame(), a, b, domain, t())
    };
    // The speed changes by a fraction under 1e-6 over such an arc: at the
    // sharp end by (100 * 1e-5)^2 / 6 = 1.7e-7 on average.
    for (a, b, fast, slow) in [(100.0, 1.0, FRAC_PI_2, 0.0), (1.0, 100.0, 0.0, FRAC_PI_2)] {
        for (start, speed) in [(fast, 100.0), (slow, 1.0)] {
            let exact = tol / speed;
            let short = new(a, b, start, exact * (1.0 - 1e-6));
            assert!(
                matches!(short, Err(GeometryError::ExtentBelowTolerance { .. })),
                "{a} {b} {start}: {short:?}"
            );
            assert!(
                new(a, b, start, exact * (1.0 + 1e-6)).is_ok(),
                "{a} {b} {start}"
            );
        }
    }
}

// A hairpin round the sharp end of a long thin ellipse. Over [-h, h] the
// arc is 1e6 * h^2 long, but the smaller radius times the angle, and the
// distance between its ends, are both far under the tolerance, so a rule
// using either is wrong.
#[test]
fn a_hairpin_is_measured_along_the_arc() {
    let tol = t().linear();
    let h0 = (tol / 1e6).sqrt();
    let new = |h: f64| Ellipse::new(world_frame(), 1e6, tol, range(-h, h), t());
    let short = new(h0 * (1.0 - 1e-3));
    assert!(
        matches!(short, Err(GeometryError::ExtentBelowTolerance { .. })),
        "{short:?}"
    );
    assert!(new(h0 * (1.0 + 1e-3)).is_ok());
}

// The rule against the arc's length by a much finer sum, for arcs that start
// before, at and after a sharp end, and for lengths in angle up to a radian.
// An arc just under the tolerance is refused, and the error gives its length;
// one over it by more than the 0.1% that the constructor allows is accepted.
#[test]
fn arc_length_is_right_wherever_the_arc_starts() {
    let tol = t().linear();
    const STEPS: u32 = 1024;
    let length = |a: f64, b: f64, start: f64, angle: f64| {
        let step = angle / f64::from(STEPS);
        let speed = |i: u32| {
            let (sin, cos) = (start + (f64::from(i) + 0.5) * step).sin_cos();
            (a * sin).hypot(b * cos)
        };
        (0..STEPS).map(speed).sum::<f64>() * step
    };
    let thin = [
        (tol, 1.2 * tol),
        (tol, 100.0 * tol),
        (1e-2, 1e2),
        (1.0, 1e3),
        (tol, 1e6),
    ];
    for (short, long) in thin {
        // Roughly how far round a sharp end the tolerance reaches.
        let reach = (tol / long).sqrt();
        for (a, b, sharp) in [(long, short, 0.0), (short, long, FRAC_PI_2)] {
            for before in [0.0, 0.03, 0.3, 0.7, 1.1, -0.5] {
                let start = sharp - before * reach;
                // The angle at which the arc is `target` long. No arc of a
                // radian is under the tolerance, as neither radius is.
                let angle_for = |target: f64| {
                    let (mut lo, mut hi) = (0.0, 1.1);
                    for _ in 0..50 {
                        let middle = 0.5 * (lo + hi);
                        if length(a, b, start, middle) < target {
                            lo = middle;
                        } else {
                            hi = middle;
                        }
                    }
                    hi
                };
                let new = |angle: f64| {
                    let domain = range(start, start + angle);
                    Ellipse::new(world_frame(), a, b, domain, t())
                };
                let what = format!("{a} {b} {before}");
                match new(angle_for(tol * (1.0 - 1e-5))) {
                    Err(GeometryError::ExtentBelowTolerance { extent }) => {
                        assert!(extent < tol && extent > 0.998 * tol, "{what}: {extent}");
                    }
                    other => panic!("{what}: {other:?}"),
                }
                assert!(new(angle_for(tol * (1.0 + 1.1e-3))).is_ok(), "{what}");
            }
        }
    }
}

// The arc is over the tolerance by 1.0990e-3, just more than the 0.1% that
// the constructor may take off, so it is accepted. A polygon of 24 chords
// measures it as short of the tolerance and refuses it.
#[test]
fn a_hairpin_over_the_tolerance_by_a_little_more_than_the_allowance_is_accepted() {
    let domain = range(-6.422275614314725e-7, 2.8961245133573083e-7);
    let arc = Ellipse::new(
        world_frame(),
        4.0339256876574524e7,
        2.9766216464586947e-2,
        domain,
        t(),
    );
    assert!(arc.is_ok(), "{arc:?}");
}

// Close radii and an arc of well under a radian, a hair under the
// tolerance. The polygon must be of chords, which are shorter than the arc
// they span; a sum of speeds times the step is not, and overshoots here by
// 8.8e-6 of the length.
#[test]
fn an_arc_a_hair_under_the_tolerance_is_refused_whatever_its_shape() {
    let tol = t().linear();
    const STEPS: u32 = 4096;
    let (a, b, start) = (tol, 1.5 * tol, -std::f64::consts::FRAC_PI_8);
    let length = |angle: f64| {
        let step = angle / f64::from(STEPS);
        (0..STEPS)
            .map(|i| {
                let (sin, cos) = (start + (f64::from(i) + 0.5) * step).sin_cos();
                (a * sin).hypot(b * cos)
            })
            .sum::<f64>()
            * step
    };
    let target = tol * (1.0 - 1e-6);
    let (mut lo, mut hi) = (0.0, 1.0);
    for _ in 0..60 {
        let middle = 0.5 * (lo + hi);
        if length(middle) < target {
            lo = middle;
        } else {
            hi = middle;
        }
    }
    let arc = Ellipse::new(world_frame(), a, b, range(start, start + hi), t());
    assert!(
        matches!(arc, Err(GeometryError::ExtentBelowTolerance { .. })),
        "{arc:?}"
    );
}

// The two ends of a full ellipse coincide up to rounding.
#[test]
fn full_ellipse_closes_at_the_largest_supported_size() {
    let e = ellipse(tilted_frame(), 5e5, 1e5, FULL);
    let gap = e.evaluate(0.0).unwrap() - e.evaluate(TAU).unwrap();
    assert!(t().is_zero(gap.length() * 100.0), "outside the guard band");
    let (first, last) = (
        e.derivatives(0.0, 2).unwrap(),
        e.derivatives(TAU, 2).unwrap(),
    );
    for k in 1..=2 {
        assert_near(
            first.get(k).unwrap(),
            last.get(k).unwrap(),
            1e-6,
            "derivative",
        );
    }
}
