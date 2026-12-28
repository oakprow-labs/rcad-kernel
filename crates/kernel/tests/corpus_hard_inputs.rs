//! The corpus of hard inputs for lofts and revolutions (P4-33), in the form of
//! task 14b: each case states its right answer, worked out from how the input
//! was built and not from the loft, and records what the kernel gives today.
//! Where the two differ, the case says so and names the entry in
//! docs/enhancements.md. A changed recorded answer is a finding to look at, not
//! a test to loosen.

use crate::extrude::profile;
use crate::loft::{Section, build, circle, mapped, p, row, spline, square};
use construct::{ConstructError, LineUpOptions, LoftSection, ProfileCurve, loft};
use fit::{ApproximationLimits, EndCondition, FitTolerance, approximate_curve};
use geometry::{Line, ParameterRange, Point3, Surface, Vector3};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_kernel::{LayeredBody, LoftBodyOptions, LoftError, revolve_solid};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use topology::{BodyKind, GeometricError, IdSource, MeasureError, MeasureOptions};

#[track_caller]
fn within(a: f64, b: f64, bound: f64, what: &str) {
    assert!((a - b).abs() <= bound, "{what}: {a} {b}");
}

fn solid(sections: &[Section]) -> Result<LayeredBody, LoftError> {
    lofted(sections, &LoftBodyOptions::default())
}

fn lofted(sections: &[Section], options: &LoftBodyOptions) -> Result<LayeredBody, LoftError> {
    build(
        &row(sections),
        options,
        BodyKind::Solid,
        Tolerance::default(),
    )
}

fn volume(built: &LayeredBody) -> f64 {
    let options = MeasureOptions::default();
    built.body().volume(&options).unwrap().value()
}

fn curve(degree: usize, knots: &[f64], points: &[Point3], weights: &[f64]) -> NurbsCurve {
    let knots = KnotVector::new(degree, knots.to_vec()).unwrap();
    NurbsCurve::new(knots, points.to_vec(), weights.to_vec()).unwrap()
}

/// The area inside a closed section in a plane `z = const`, from points on it.
fn area(section: &NurbsCurve) -> f64 {
    let domain = section.domain();
    let step = (domain.end() - domain.start()) / 20000.0;
    let at = |i: u32| {
        let u = domain.start() + step * f64::from(i);
        section.point_at(u.min(domain.end())).unwrap()
    };
    let parts = (0..20000).map(|i| (at(i), at(i + 1)));
    0.5 * parts.map(|(a, b)| a.x * b.y - b.x * a.y).sum::<f64>()
}

// ---- 1: nearly equal knots ----

/// Cubic, closed, with interior knots 0.25, `second` and `third`.
fn blob(second: f64, third: f64) -> NurbsCurve {
    let knots = [0.0, 0.0, 0.0, 0.0, 0.25, second, third, 1.0, 1.0, 1.0, 1.0];
    let points = [
        [1.0, 0.0],
        [1.0, 1.0],
        [-1.0, 1.0],
        [-1.2, 0.0],
        [-1.0, -1.0],
        [1.0, -1.0],
        [1.0, 0.0],
    ];
    curve(3, &knots, &points.map(|[x, y]| p(x, y, 0.0)), &[1.0; 7])
}

/// Right: a prism of the blob, 1 high, however near the knots are. Knots of the
/// two sections closer than `2^-44` of the domain become one, strictly.
#[test]
fn nearly_equal_knots_merge_under_the_threshold_and_make_the_same_prism() {
    let threshold = 2.0_f64.powi(-44);
    let step = 2.0_f64.powi(-53);
    let right = area(&blob(0.5, 0.5));
    for (apart, knots) in [
        (0.0, 11),
        (threshold - step, 11),
        (threshold, 12),
        (threshold + step, 12),
        (1e-9, 12),
    ] {
        let below = vec![blob(0.5, 0.5 + apart)];
        let above = mapped(&vec![blob(0.5, 0.5)], |q| p(q.x, q.y, 1.0));
        let sections = [below, above];
        let surfaces = loft(&sections, Default::default(), Tolerance::default()).unwrap();
        let merged = &surfaces.pieces()[0].sections[0][0].curve;
        assert_eq!(merged.knots().as_slice().len(), knots, "{apart:e}");
        let built = solid(&sections).unwrap();
        within(volume(&built), right, 1e-6, &format!("{apart:e}"));
    }
}

// ---- 2: nearly coincident sections ----

/// Three circles, the first two 0.001 apart in `z` and 0.01 in radius. The loft
/// is quadratic across, so the radius and `z` are the parabolas through the three
/// values at the sections' `v`. That is centripetal: from the square roots of the
/// distances between control points (the corners of a spline circle are at
/// `sqrt 2` radii).
///
/// `z` dips about 0.0028 below the first section before it rises, which no
/// section does (docs/enhancements.md). The radius is over 1 all the way, so the
/// side goes through the plane of the first cap outside the cap: a lip around it,
/// and a solid that does not cross itself, which is built. With the middle circle
/// narrower than the ends it would go through the cap, and is refused
/// (`loft_cap`). A ruled loft does not dip.
#[test]
fn nearly_coincident_sections_fold_the_loft_through_its_cap() {
    let sections = [circle(1.0, 0.0), circle(1.01, 0.001), circle(1.0, 2.0)];
    let near = (2.0_f64.sqrt() * 0.01).hypot(0.001).sqrt();
    let far = (2.0_f64.sqrt() * 0.01).hypot(1.999).sqrt();
    let v1 = near / (near + far);
    let through = |v: f64, [a, b, c]: [f64; 3]| {
        a * (v - v1) * (v - 1.0) / v1
            + b * v * (v - 1.0) / (v1 * (v1 - 1.0))
            + c * v * (v - v1) / (1.0 - v1)
    };
    let radius = |v| through(v, [1.0, 1.01, 1.0]);
    let height = |v| through(v, [0.0, 0.001, 2.0]);
    let built = loft(&sections, Default::default(), Tolerance::default()).unwrap();
    let piece = &built.pieces()[0];
    within(piece.parameters[1], v1, 1e-12, "v1");
    let mut lowest = 0.0_f64;
    for i in 0..=1000 {
        let v = f64::from(i) / 1000.0;
        let at = piece.surfaces[0].evaluate(0.0, v).unwrap();
        within(at.x, radius(v), 1e-12, "radius");
        within(at.z, height(v), 1e-12, "z");
        lowest = lowest.min(at.z);
    }
    within(lowest, -0.0028, 1e-4, "lowest");

    // Circles of radius r(v) at z(v): the volume is the integral of pi r^2 z'.
    // Simpson's rule, with the slope of the parabola, which it gives exactly.
    let slope = |v: f64| (height(v + 0.5) - height(v - 0.5)) / 1.0;
    let slab = |v: f64| PI * radius(v).powi(2) * slope(v);
    let step = 1.0 / 2000.0;
    let right: f64 = (0..1000)
        .map(|i| {
            let v = 2.0 * step * f64::from(i);
            step / 3.0 * (slab(v) + 4.0 * slab(v + step) + slab(v + 2.0 * step))
        })
        .sum();
    within(volume(&solid(&sections).unwrap()), right, 1e-8, "smooth");

    let ruled = lofted(&sections, &LoftBodyOptions::ruled()).unwrap();
    let frustum = |h: f64| PI * h / 3.0 * (1.0 + 1.01 + 1.01 * 1.01);
    let both = frustum(0.001) + frustum(1.999);
    within(volume(&ruled), both, 1e-9, "ruled");
}

// ---- 3: sections a tolerance apart ----

/// Right: sections under the linear tolerance apart are one, and at it or over it
/// they are two, so the box of that height is a solid. Such a box is well inside
/// the 100-tolerance guard band, which the loft does not ask for.
#[test]
fn sections_a_tolerance_apart_make_a_box_that_thin() {
    let tolerance = Tolerance::default().linear();
    let under = [square(2.0, 0.0), square(2.0, tolerance.next_down())];
    assert!(matches!(
        solid(&under),
        Err(LoftError::Construct(ConstructError::SectionsTooClose {
            first: 0,
            ..
        }))
    ));
    for height in [tolerance, tolerance.next_up(), 2.0 * tolerance] {
        let built = solid(&[square(2.0, 0.0), square(2.0, height)]).unwrap();
        assert_eq!(built.body().faces().len(), 6);
        within(volume(&built), 4.0 * height, 1e-15, "box");
    }
}

// ---- 4: a circle to an ellipse at another speed ----

fn ellipse() -> Section {
    mapped(&circle(1.0, 1.0), |q| p(2.0 * q.x, q.y, q.z))
}

/// The same ellipse with its quarters over 0.5, 1, 2 and the rest of the turn.
fn at_another_speed(section: &Section) -> Section {
    let joins = [0.0, 0.5, 1.5, 3.5, TAU];
    let old = &section[0];
    let knots = old.knots().as_slice().iter();
    let knots: Vec<f64> = knots
        .map(|knot| joins[(knot / FRAC_PI_2).round() as usize])
        .collect();
    vec![curve(2, &knots, old.control_points(), old.weights())]
}

/// Right: two points of the ellipse are equally near the circle's start,
/// `(4/3, +-0.745)`, so there is no start to choose and the caller must.
#[test]
fn a_circle_to_an_ellipse_has_no_start_to_line_up() {
    let found = solid(&[circle(1.0, 0.0), ellipse()]).err();
    let Some(LoftError::Construct(ConstructError::AmbiguousStart {
        section: 1,
        first,
        second,
        ..
    })) = found
    else {
        panic!("{found:?}")
    };
    for (t, y) in [(first, 1.0), (second, -1.0)] {
        let q = ellipse()[0].point_at(t).unwrap();
        within(q.x, 4.0 / 3.0, 1e-6, "x");
        within(q.y, y * (5.0_f64 / 9.0).sqrt(), 1e-6, "y");
    }
}

/// Right, as given: at the circle's own speed the section at `v` is the ellipse
/// with half axes `1 + v` and 1, so the volume is `1.5 pi`. At another speed the
/// same two curves are joined point to point differently, and the ruled side has
/// a crease where the speeds jump, so the refusal is right (docs/enhancements.md,
/// "A smooth joint that sections pass at different speeds is refused as a
/// crease").
#[test]
fn the_speed_of_a_section_changes_what_is_joined_to_what() {
    let as_given =
        LoftBodyOptions::default().with_line_up(LineUpOptions::default().with_as_given(true));
    let same = lofted(&[circle(1.0, 0.0), ellipse()], &as_given).unwrap();
    within(volume(&same), 1.5 * PI, 1e-9, "same speed");

    let other = at_another_speed(&ellipse());
    for i in 0..=64 {
        let q = other[0].point_at(TAU * f64::from(i) / 64.0).unwrap();
        within((q.x / 2.0).hypot(q.y), 1.0, 1e-12, "the same ellipse");
    }
    // The first quarter of one ends at 0.5 and of the other at a quarter turn.
    let quarter = other[0].point_at(0.5).unwrap();
    within((quarter - p(0.0, 1.0, 1.0)).length(), 0.0, 1e-12, "quarter");
    let found = lofted(&[circle(1.0, 0.0), other], &as_given);
    let Err(LoftError::Crease { crease, .. }) = &found else {
        panic!("{:?}", found.err());
    };
    within(crease.parameter, 0.5, 1e-12, "the first join");
    within(crease.angle, 0.2771, 1e-3, "angle");
}

// ---- 4b: a circle and splines without weights ----

/// A circle of radius `radius` as a spline without weights.
fn fitted_circle(radius: f64, z: f64) -> Section {
    let data = (0..=64).map(|i| {
        let s = f64::from(i) / 64.0;
        let (sin, cos) = if i == 64 { 0.0 } else { TAU * s }.sin_cos();
        (s, p(radius * cos, radius * sin, z))
    });
    let (parameters, points): (Vec<f64>, Vec<Point3>) = data.unzip();
    let tangent = [Vector3::new(0.0, TAU * radius, 0.0)];
    let seam = EndCondition::Fixed {
        position: points[0],
        derivatives: &tangent,
    };
    let limits = ApproximationLimits {
        tolerance: FitTolerance::new(1e-4).unwrap(),
        max_interior_knots: 60,
    };
    let fit = approximate_curve(3, &parameters, &points, seam, seam, limits).unwrap();
    vec![fit.curve]
}

/// Right: a smooth solid, since every section is a smooth round curve. Today a
/// spline circle among splines without weights leaves a crease of about 0.1 rad
/// at its quarters once there are three sections (docs/enhancements.md). This
/// answer is wrong.
#[test]
fn a_circle_among_splines_without_weights_is_refused_as_a_crease() {
    let sections = [
        circle(2.0, 0.0),
        fitted_circle(1.0, 2.0),
        fitted_circle(1.0, 4.0),
    ];
    let found = solid(&sections);
    let Err(LoftError::Crease { crease, .. }) = &found else {
        panic!("{:?}", found.err());
    };
    within(crease.parameter, FRAC_PI_2, 1e-12, "a quarter");
    within(crease.angle, 0.1023, 1e-3, "angle");
    // Alike sections, or only two, are lofted.
    let alike = [2.0, 1.0, 1.0].iter().zip([0.0, 2.0, 4.0]);
    let alike: Vec<Section> = alike.map(|(&r, z)| fitted_circle(r, z)).collect();
    solid(&alike).unwrap();
    solid(&sections[..2]).unwrap();
}

// ---- 5: a profile on the axis ----

/// A rectangle from `x = near` to 3, 2 high, turned about the y axis.
fn turned(near: f64, angle: f64) -> LayeredBody {
    let tolerance = Tolerance::default();
    let corners = [[near, 0.0], [3.0, 0.0], [3.0, 2.0], [near, 2.0]];
    let corners = corners.map(|[x, y]| p(x, y, 0.0));
    let ends = corners.iter().zip(corners.iter().cycle().skip(1));
    let lines = ends.map(|(&a, &b)| {
        let range = ParameterRange::new(0.0, (b - a).length()).unwrap();
        let line = Line::new(a, (b - a).normalized().unwrap(), range, tolerance).unwrap();
        ProfileCurve::Line(line)
    });
    let axis = Vector3::new(0.0, 1.0, 0.0);
    let section = profile(lines.collect());
    revolve_solid(
        &section,
        p(0.0, 0.0, 0.0),
        axis,
        angle,
        tolerance,
        IdSource::new(),
    )
    .unwrap()
}

/// Right: an edge under the linear tolerance from the axis is on it, and the
/// solid is a rod of volume `9 a` over a turn of `a`; at the tolerance or farther
/// it is a tube, of `(9 - near^2) a`.
#[test]
fn a_profile_on_the_axis_or_a_tolerance_from_it() {
    let tolerance = Tolerance::default().linear();
    for angle in [TAU, FRAC_PI_2] {
        let rod_faces = turned(0.0, angle).body().faces().len();
        for near in [0.5 * tolerance, tolerance.next_down()] {
            let built = turned(near, angle);
            assert_eq!(built.body().faces().len(), rod_faces);
            within(volume(&built), 9.0 * angle, 1e-11, "rod");
        }
        for near in [tolerance, tolerance.next_up(), 101.0 * tolerance, 0.1] {
            let built = turned(near, angle);
            let right = (9.0 - near * near) * angle;
            within(volume(&built), right, 1e-11, &format!("tube {near:e}"));
        }
    }
}

// ---- 6: weights far apart ----

/// A conic of middle weight `weight` over its chord, 1 high: the chord and the
/// middle control point make a triangle of area 2.
fn conic_prism(weight: f64) -> Result<LayeredBody, LoftError> {
    let points = [p(1.0, 0.0, 0.0), p(0.0, 2.0, 0.0), p(-1.0, 0.0, 0.0)];
    let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let conic = curve(2, &knots, &points, &[1.0, weight, 1.0]);
    let section = vec![conic, spline(1, vec![points[2], points[0]])];
    let top = mapped(&section, |q| p(q.x, q.y, 1.0));
    solid(&[section, top])
}

/// Right: with weight 1 the area is two thirds of the triangle. With `1e-6` the
/// conic stays about `2e-6` from its chord, under the tolerance, so there is
/// nothing inside. A middle weight `w = cosh(a)` over 1 fills
/// `w (w sinh(a) - a) / sinh(a)^3` of the triangle. So `1e4` and `1e6` are good
/// solids, as `1e3` is: those refusals are wrong (docs/enhancements.md, "A good
/// solid can be undecided if a spline has weights far apart").
#[test]
fn a_conic_with_a_weight_far_from_its_ends() {
    within(
        volume(&conic_prism(1.0).unwrap()),
        4.0 / 3.0,
        1e-12,
        "parabola",
    );
    assert!(matches!(
        conic_prism(1e-6),
        Err(LoftError::Construct(ConstructError::NoOrientation { .. }))
    ));
    let (w, a) = (1e3_f64, 1e3_f64.acosh());
    let filled = w * (w * a.sinh() - a) / a.sinh().powi(3);
    within(volume(&conic_prism(w).unwrap()), 2.0 * filled, 1e-6, "1e3");
    for weight in [1e4, 1e6] {
        let heavy = conic_prism(weight);
        assert!(
            matches!(
                heavy,
                Err(LoftError::Invalid {
                    error: GeometricError::ShellUndecided { .. },
                    ..
                })
            ),
            "{weight:e}: {:?}",
            heavy.err()
        );
    }
}

/// Right: the weights at the middle control point are `1000`, `1`, `1000` at three
/// even sections, so the parabola through them stays positive (1 at its lowest),
/// but its middle control value is `2 * 1 - 1000 = -998`, which is refused. A
/// ruled loft has the sections' own weights and is built. The other way up,
/// `1`, `1000`, `1`, all control weights are positive.
#[test]
fn weights_far_apart_across_sections_can_need_a_negative_control_weight() {
    let sections = |weights: [f64; 3]| -> Vec<Section> {
        let knots = [0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let each = weights.iter().zip([0.0, 1.0, 2.0]);
        each.map(|(&w, z)| {
            let points = [p(0.0, 0.0, z), p(1.0, 1.0, z), p(2.0, 0.0, z)];
            vec![curve(2, &knots, &points, &[1.0, w, 1.0])]
        })
        .collect()
    };
    let fit = |weights, options| loft(&sections(weights), options, Tolerance::default());
    let refused = fit([1000.0, 1.0, 1000.0], Default::default());
    let Err(ConstructError::NonPositiveWeight { weight, .. }) = refused else {
        panic!("{refused:?}");
    };
    within(weight, -998.0, 1e-9, "control weight");
    fit([1.0, 1000.0, 1.0], Default::default()).unwrap();
    fit([1000.0, 1.0, 1000.0], LoftBodyOptions::ruled().fit).unwrap();
}

// ---- 7: models far from the origin ----

fn far(sections: &[Section], by: f64) -> Vec<Section> {
    let moved = |s| mapped(s, |q| p(q.x + by, q.y + by, q.z + by));
    sections.iter().map(moved).collect()
}

/// Right: the radius is `2 - 4 v + 4 v^2` and the height `6 v`, so the volume is
/// `56 pi / 5` wherever the model stands. 1e6 mm is the design's largest extent.
#[test]
fn a_loft_far_from_the_origin_keeps_its_volume() {
    let waist = [circle(2.0, 0.0), circle(1.0, 3.0), circle(2.0, 6.0)];
    for (by, slack) in [(0.0, 1e-9), (1e3, 1e-7), (1e6, 1e-6)] {
        let built = solid(&far(&waist, by)).unwrap();
        within(volume(&built), 56.0 * PI / 5.0, slack, &format!("{by:e}"));
    }
}

/// The same for a loft that ends at a point: a cone of radius 2 and height 3.
#[test]
fn a_loft_to_a_point_far_from_the_origin_keeps_its_volume() {
    for (by, slack) in [(0.0, 1e-9), (1e6, 1e-6)] {
        let mut sections = row(&far(&[circle(2.0, 0.0)], by));
        sections.push(LoftSection::point(p(by, by, by + 3.0)));
        let options = LoftBodyOptions::default();
        let built = build(&sections, &options, BodyKind::Solid, Tolerance::default());
        within(volume(&built.unwrap()), 4.0 * PI, slack, &format!("{by:e}"));
    }
}

/// Beyond the design's extent, at 1e9 mm, the solid is still built, and its
/// volume cannot be measured to the default error (docs/enhancements.md,
/// "Volume far from the origin loses accuracy"). Fewer points than the default
/// keep this quick; more do not help, as the bound grows with them.
#[test]
fn past_the_largest_extent_the_volume_is_not_reached() {
    let waist = [circle(2.0, 0.0), circle(1.0, 3.0), circle(2.0, 6.0)];
    let built = solid(&far(&waist, 1e9)).unwrap();
    let options = MeasureOptions::default().with_max_points(64);
    let found = built.body().volume(&options);
    let Err(MeasureError::ErrorNotReached(best)) = found else {
        panic!("{found:?}");
    };
    within(best.value(), 56.0 * PI / 5.0, 1e-2, "best");
}
