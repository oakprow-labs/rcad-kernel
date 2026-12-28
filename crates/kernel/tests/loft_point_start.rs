//! A loft that starts at a point, and one with a point at each end (P4-29, part 2):
//! the same vertex, no cap and markers as at the end, mirrored.

use crate::extrude::{assert_close, assert_volume, counts, edge_id, edges_round, face};
use crate::loft::{
    KINDS, Section, backwards, check_saved, circle, half_disc, mapped, p, polygon, row, spline,
    square,
};
use crate::loft_point::{
    At, apex, area, assert_area, built, check_apex, check_no_cap, check_runs_to, check_valid,
    ending_at, free_edges, markers,
};
use construct::{ConstructError, LoftOptions, LoftSection};
use fit::Parameterization;
use geometry::{Point3, RigidTransform};
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve};
use rcad_kernel::{LayeredBody, LayeredRole, LoftBodyOptions, LoftError};
use std::collections::BTreeSet;
use std::f64::consts::PI;
use test_bodies::measure;
use test_bodies::placements::Placements;
use topology::{BodyKind, MeasureOptions};

/// A point, then the sections.
fn starting_at(start: LoftSection, sections: &[Section]) -> Vec<LoftSection> {
    let mut all = vec![start];
    all.extend(row(sections));
    all
}

/// A point, the sections, and a point.
fn between(start: LoftSection, sections: &[Section], end: LoftSection) -> Vec<LoftSection> {
    let mut all = starting_at(start, sections);
    all.push(end);
    all
}

/// The edges round each side of the layer at a point: the two uprights that it lies
/// between, `i` and `i + 1` for side `i`, and the edge `i` of `ring`, the ring at its
/// other end, if that has edges. Side `i` is the one over segment `i`, which the sides
/// taken a place too early or too late would not be, with three segments or more.
fn check_side_edges(built: &LayeredBody, n: usize, layers: usize, at: At, ring: Option<usize>) {
    let layer = match at {
        At::Start => 0,
        At::End => layers - 1,
    };
    for i in 0..n {
        let upright = |k: usize| edge_id(built, LayeredRole::Upright { layer }, k % n);
        let mut round = BTreeSet::from([upright(i), upright(i + 1)]);
        if let Some(ring) = ring {
            round.insert(edge_id(built, LayeredRole::RingEdge { ring }, i));
        }
        let side = face(built, LayeredRole::Side { layer }, Some(i));
        let found = edges_round(built.body(), side);
        assert_eq!(found, round, "side {i} of layer {layer}, {n} segments");
    }
}

/// What every body that starts at a point has: valid, with a marker on each of the
/// `n` sides of the first layer, no cap at the start, and each side over its own
/// segment.
fn check_start(built: &LayeredBody, top: Point3, n: usize, layers: usize, what: &str) {
    check_valid(built, n);
    assert_eq!(markers(built.body()).len(), n, "{what}");
    check_apex(built, top, n, At::Start, layers, what);
    check_runs_to(built, top, n, At::Start, layers);
    check_no_cap(built, LayeredRole::StartCap);
    check_side_edges(built, n, layers, At::Start, Some(1));
}

/// What a body with a point at each end has: a marker on each of the sides of the first
/// layer at one, and on each of the last layer at the other, and each side over its own
/// segment. A single layer has no ring, so its sides are bounded by the uprights alone.
fn check_ends(built: &LayeredBody, ends: [Point3; 2], n: usize, layers: usize, what: &str) {
    check_valid(built, n);
    assert_eq!(markers(built.body()).len(), 2 * n, "{what}");
    check_apex(built, ends[0], n, At::Start, layers, what);
    check_apex(built, ends[1], n, At::End, layers, what);
    check_runs_to(built, ends[0], n, At::Start, layers);
    check_runs_to(built, ends[1], n, At::End, layers);
    check_no_cap(built, LayeredRole::StartCap);
    check_no_cap(built, LayeredRole::EndCap);
    let has_rings = layers > 1;
    check_side_edges(built, n, layers, At::Start, has_rings.then_some(1));
    check_side_edges(built, n, layers, At::End, has_rings.then_some(layers - 1));
}

/// The volume by `topology`, within the error that it comes with, for a body that has a
/// round side that is not straight from the point. When the reference vertex of the
/// independent measure is on the axis of a circle, as a point at the start is, it takes
/// the integrand of such a side, equal at the knots, for a linear one, and gives the
/// circle's polygon of chords in its place. A plain cone is right by it, as its field is
/// zero at the point, and a cone on a cylinder or two cones are not: see
/// docs/enhancements.md.
fn assert_volume_by_topology(built: &LayeredBody, expected: f64, what: &str) {
    let volume = built.body().volume(&MeasureOptions::default()).unwrap();
    let slack = 1e-9 * expected;
    assert!(
        (volume.value() - expected).abs() <= volume.error() + slack,
        "{what}: {volume:?} {expected}"
    );
}

/// The section with the parameter domain of segment `i` moved and scaled to
/// `domains[i]`, and the same curves otherwise.
fn with_domains(section: &Section, domains: &[(f64, f64)]) -> Section {
    let moved = |(curve, &(from, to)): (&NurbsCurve, &(f64, f64))| {
        let old = curve.domain();
        let scale = (to - from) / (old.end() - old.start());
        let knots = curve.knots().as_slice().iter();
        let knots = knots.map(|&k| from + (k - old.start()) * scale).collect();
        let knots = KnotVector::new(curve.knots().degree(), knots).unwrap();
        let points = curve.control_points().to_vec();
        NurbsCurve::new(knots, points, curve.weights().to_vec()).unwrap()
    };
    section.iter().zip(domains).map(moved).collect()
}

#[test]
fn a_point_and_a_square_make_a_pyramid() {
    let top = p(0.0, 0.0, 3.0);
    let sections = starting_at(LoftSection::point(top), &[square(2.0, 0.0)]);
    let options = LoftBodyOptions::default();
    let slant = 10.0_f64.sqrt();

    let solid = built(&sections, &options, BodyKind::Solid).unwrap();
    assert_eq!(counts(solid.body()), [5, 8, 5, 5, 1]);
    assert_eq!(free_edges(solid.body()), 0);
    check_start(&solid, top, 4, 1, "pyramid");
    assert_volume(&solid, 4.0, "pyramid");
    let whole = measure::area(solid.body()).unwrap();
    assert_close(whole, 4.0 + 4.0 * slant, "area");
    check_saved(&solid, 4);

    // Without the base, which is the only cap there is.
    let sheet = built(&sections, &options, BodyKind::Sheet).unwrap();
    assert_eq!(counts(sheet.body()), [5, 8, 4, 4, 1]);
    assert_eq!(free_edges(sheet.body()), 4);
    check_start(&sheet, top, 4, 1, "pyramid sheet");
    assert_close(
        measure::area(sheet.body()).unwrap(),
        4.0 * slant,
        "sheet area",
    );
    check_saved(&sheet, 4);
}

#[test]
fn a_point_and_a_circle_make_a_cone() {
    let top = p(0.0, 0.0, 3.0);
    let sections = starting_at(LoftSection::point(top), &[circle(2.0, 0.0)]);
    let options = LoftBodyOptions::default();

    let solid = built(&sections, &options, BodyKind::Solid).unwrap();
    assert_eq!(counts(solid.body()), [2, 2, 2, 2, 1]);
    check_start(&solid, top, 1, 1, "cone");
    assert_volume(&solid, 4.0 * PI, "cone");
    assert_area(&solid, 4.0 * PI + 2.0 * PI * 13.0_f64.sqrt(), "cone");
    check_saved(&solid, 1);

    let sheet = built(&sections, &options, BodyKind::Sheet).unwrap();
    assert_eq!(counts(sheet.body()), [2, 2, 1, 1, 1]);
    assert_eq!(free_edges(sheet.body()), 1);
    check_start(&sheet, top, 1, 1, "cone sheet");
    check_saved(&sheet, 1);
}

/// The same body as the cone that ends at its point, whichever end is given first.
#[test]
fn a_point_first_makes_the_body_of_a_point_last() {
    let top = p(0.0, 0.0, 3.0);
    let options = LoftBodyOptions::default();
    for base in [square(2.0, 0.0), circle(2.0, 0.0), half_disc(2.0, 0.0)] {
        let first = starting_at(LoftSection::point(top), std::slice::from_ref(&base));
        let mut last = row(std::slice::from_ref(&base));
        last.push(LoftSection::point(top));
        for kind in KINDS {
            let from = built(&first, &options, kind).unwrap();
            let to = built(&last, &options, kind).unwrap();
            assert_eq!(counts(from.body()), counts(to.body()), "{}", base.len());
            let areas = [&from, &to].map(|body| area(body.body()));
            assert!((areas[0] - areas[1]).abs() < 1e-9 * areas[0], "{areas:?}");
        }
    }
}

/// The point may be on either side of the base, and the base may go either way
/// round: the normals point out and the volume is positive.
#[test]
fn the_point_may_be_on_either_side_and_the_base_either_way_round() {
    let options = LoftBodyOptions::default();
    for z in [3.0, -3.0] {
        for base in [
            square(2.0, 0.0),
            backwards(&square(2.0, 0.0)),
            circle(2.0, 0.0),
        ] {
            let top = p(0.0, 0.0, z);
            let sections = starting_at(LoftSection::point(top), std::slice::from_ref(&base));
            let solid = built(&sections, &options, BodyKind::Solid).unwrap();
            let expected = if base.len() == 1 { 4.0 * PI } else { 4.0 };
            assert_volume(&solid, expected, "either side");
            check_start(&solid, top, base.len(), 1, "either side");
            let sheet = built(&sections, &options, BodyKind::Sheet).unwrap();
            check_start(&sheet, top, base.len(), 1, "either side");
            let both = [&solid, &sheet].map(|body| area(body.body()));
            assert!(both[0] > both[1], "either side");
        }
    }
}

/// Bases of one to four segments: a vertex for each and one for the point, an edge
/// for each of them and an upright from the point, a side for each and the base.
#[test]
fn a_base_of_a_few_segments_makes_a_pointed_solid() {
    let top = p(0.0, 0.0, 3.0);
    let corners = [p(0.0, 0.0, 0.0), p(2.0, 0.0, 0.0), p(0.0, 2.0, 0.0)];
    let bases = [
        (circle(2.0, 0.0), 4.0 * PI),
        (half_disc(2.0, 0.0), 2.0 * PI),
        (polygon(&corners), 2.0),
        (square(2.0, 0.0), 4.0),
    ];
    for (base, volume) in bases {
        let n = base.len();
        let sections = starting_at(LoftSection::point(top), &[base]);
        for (kind, cap) in [(BodyKind::Solid, 1), (BodyKind::Sheet, 0)] {
            let body = built(&sections, &LoftBodyOptions::default(), kind).unwrap();
            let faces = n + cap;
            assert_eq!(counts(body.body()), [n + 1, 2 * n, faces, faces, 1]);
            check_start(&body, top, n, 1, "few segments");
            if kind == BodyKind::Solid {
                assert_volume(&body, volume, "few segments");
            }
        }
    }
}

/// A point that is not over the middle of the base leans, and its volume is the
/// same.
#[test]
fn a_leaning_pyramid_has_the_volume_of_its_base_and_height() {
    let top = p(3.0, -2.0, 3.0);
    let sections = starting_at(LoftSection::point(top), &[square(2.0, 0.0)]);
    let options = LoftBodyOptions::default();
    let solid = built(&sections, &options, BodyKind::Solid).unwrap();
    check_start(&solid, top, 4, 1, "leaning");
    assert_volume(&solid, 4.0, "leaning");
}

/// Smooth from the point across a middle section, with the sections spaced evenly:
/// the sides of the cross-section are 6 v - 4 v^2, over 3 of height.
#[test]
fn a_smooth_loft_starts_at_its_point() {
    let top = p(0.0, 0.0, 3.0);
    let evenly = LoftOptions::default().with_parameterization(Parameterization::UNIFORM);
    let options = LoftBodyOptions::default().with_fit(evenly);
    for (base, volume, shape) in [
        (square(2.0, 0.0), 9.6, [5, 8, 5, 5, 1]),
        (circle(2.0, 0.0), 9.6 * PI, [2, 2, 2, 2, 1]),
    ] {
        let middle = mapped(&base, |q| p(q.x, q.y, 1.5));
        let sections = starting_at(LoftSection::point(top), &[middle, base.clone()]);
        let solid = built(&sections, &options, BodyKind::Solid).unwrap();
        assert_eq!(counts(solid.body()), shape);
        check_start(&solid, top, base.len(), 1, "smooth");
        assert_volume_by_topology(&solid, volume, "smooth");
        check_saved(&solid, base.len());
    }
}

/// A sharp section makes a layer of its own, so the sides double: a pyramid on a
/// prism.
#[test]
fn with_one_sharp_section_the_sides_double() {
    let top = p(0.0, 0.0, 3.0);
    let options = LoftBodyOptions::default();
    for (base, whole, volume, shape) in [
        (square(2.0, 0.0), [5, 8, 5, 5, 1], 8.0, [9, 16, 9, 9, 1]),
        (circle(2.0, 0.0), [2, 2, 2, 2, 1], 8.0 * PI, [3, 4, 3, 3, 1]),
    ] {
        let middle = mapped(&base, |q| p(q.x, q.y, 1.5));
        let mut sections = starting_at(LoftSection::point(top), &[middle, base.clone()]);
        let smooth = built(&sections, &options, BodyKind::Solid).unwrap();
        assert_eq!(counts(smooth.body()), whole);
        sections[1] = sections[1].clone().sharp();
        let sharp = built(&sections, &options, BodyKind::Solid).unwrap();
        assert_eq!(counts(sharp.body()), shape);
        check_start(&sharp, top, base.len(), 2, "sharp");
        assert_volume_by_topology(&sharp, volume, "sharp");
        let sides = |body: &LayeredBody| body.body().faces().len() - 1;
        assert_eq!(sides(&sharp), 2 * sides(&smooth));
        check_saved(&sharp, base.len());
    }
}

/// A ruled loft has a layer for each pair, and the first one starts at the point.
#[test]
fn a_ruled_loft_starts_at_its_point() {
    let top = p(0.0, 0.0, 6.0);
    let sections = starting_at(
        LoftSection::point(top),
        &[square(4.0, 3.0), square(4.0, 0.0)],
    );
    let solid = built(&sections, &LoftBodyOptions::ruled(), BodyKind::Solid).unwrap();
    assert_eq!(counts(solid.body()), [9, 16, 9, 9, 1]);
    check_start(&solid, top, 4, 2, "ruled");
    // A pyramid of 16 mm³, and a prism of 48.
    assert_volume(&solid, 64.0, "ruled");
    let sheet = built(&sections, &LoftBodyOptions::ruled(), BodyKind::Sheet).unwrap();
    assert_eq!(counts(sheet.body()), [9, 16, 8, 8, 1]);
    check_start(&sheet, top, 4, 2, "ruled sheet");
}

/// The cap at the end is the only one, so only it has to be flat. A sheet has none to
/// make.
#[test]
fn only_the_cap_at_the_end_is_made() {
    let limit = 0.1 * Tolerance::default().linear();
    let warped = |off: f64| {
        let corners = [
            [-1.0, -1.0, 1.0],
            [1.0, -1.0, -1.0],
            [1.0, 1.0, 1.0],
            [-1.0, 1.0, -1.0],
        ];
        polygon(&corners.map(|[x, y, z]| p(x, y, z * off)))
    };
    let options = LoftBodyOptions::default();
    let top = p(0.0, 0.0, 3.0);
    for (off, flat) in [
        (limit.next_down(), true),
        (limit, false),
        (limit.next_up(), false),
    ] {
        let sections = starting_at(LoftSection::point(top), &[warped(off)]);
        let sheet = built(&sections, &options, BodyKind::Sheet).unwrap();
        check_start(&sheet, top, 4, 1, "sheet");
        match built(&sections, &options, BodyKind::Solid) {
            Ok(solid) => {
                assert!(flat, "{off}");
                check_start(&solid, top, 4, 1, "solid");
            }
            Err(LoftError::Cap { section, .. }) => assert!(!flat && section == 1, "{off}"),
            Err(error) => panic!("{error}"),
        }
    }
}

/// A point in the plane of the base closes no volume.
#[test]
fn a_point_in_the_plane_of_the_base_has_no_inside() {
    let options = LoftBodyOptions::default();
    let flat = starting_at(apex(0.0, 0.0, 0.0), &[square(2.0, 0.0)]);
    for kind in KINDS {
        let error = built(&flat, &options, kind).unwrap_err();
        assert!(matches!(error, LoftError::NoInside { .. }), "{error}");
    }
}

/// A corner of the base that the point is `<` the linear tolerance from does not move
/// across the layer.
#[test]
fn a_point_close_to_a_corner_of_the_base_is_refused() {
    let options = LoftBodyOptions::default();
    let linear = Tolerance::default().linear();
    for (gap, refused) in [
        (linear.next_down(), true),
        (linear, false),
        (linear.next_up(), false),
    ] {
        let sections = starting_at(apex(-1.0, -1.0, gap), &[square(2.0, 0.0)]);
        for kind in KINDS {
            let error = built(&sections, &options, kind).unwrap_err();
            let meets = matches!(error, LoftError::CornersMeet { corner: 0, .. });
            assert_eq!(meets, refused, "{gap}: {error}");
        }
    }
}

/// A point is no part of the lining up, so the errors of that count the curve
/// sections only: the third section given is section 1 in them.
#[test]
fn errors_from_lining_up_count_the_curve_sections_after_a_first_point() {
    let options = LoftBodyOptions::default();
    let top = || apex(0.0, 0.0, 3.0);
    let sections = starting_at(top(), &[square(2.0, 0.0), circle(2.0, -3.0)]);
    for kind in KINDS {
        let expected = ConstructError::SegmentCount {
            section: 1,
            expected: 4,
            found: 1,
        };
        let error = built(&sections, &options, kind).unwrap_err();
        assert_eq!(error, LoftError::Construct(expected), "{kind:?}");
    }
}

/// What making the segments compatible refuses names the curve sections too: a bad
/// section is index `k` there, and section `k + 1` of the row given.
#[test]
fn errors_from_making_compatible_count_the_curve_sections_after_a_first_point() {
    let options = LoftBodyOptions::default();
    let top = || apex(0.0, 0.0, 3.0);
    let unequal = |section: &Section| -> Section {
        let first = &section[0];
        let weights = vec![1.0, 2.0];
        let first = NurbsCurve::new(
            first.knots().clone(),
            first.control_points().to_vec(),
            weights,
        );
        let mut section = section.clone();
        section[0] = first.unwrap();
        section
    };
    let (flat, low) = (square(2.0, 0.0), square(2.0, -3.0));
    for (k, curves) in [
        (0, [unequal(&flat), low.clone()]),
        (1, [flat, unequal(&low)]),
    ] {
        let sections = starting_at(top(), &curves);
        for kind in KINDS {
            let error = built(&sections, &options, kind).unwrap_err();
            let LoftError::Construct(ConstructError::UnequalEndWeights { index, .. }) = error
            else {
                panic!("{kind:?}: {error}")
            };
            assert_eq!(index, k, "{kind:?}");
        }
    }
}

/// A first point does not hide that the sections are open.
#[test]
fn open_sections_after_a_first_point_are_refused() {
    let options = LoftBodyOptions::default();
    let open = square(2.0, 0.0)[..3].to_vec();
    let lifted = mapped(&open, |q| p(q.x, q.y, 1.0));
    let top = apex(0.0, 0.0, 3.0);
    for sections in [
        starting_at(top.clone(), std::slice::from_ref(&open)),
        starting_at(top.clone(), &[open.clone(), lifted.clone()]),
        between(
            top.clone(),
            std::slice::from_ref(&open),
            apex(0.0, 0.0, -3.0),
        ),
    ] {
        for kind in KINDS {
            let error = built(&sections, &options, kind).unwrap_err();
            assert_eq!(error, LoftError::OpenSections, "{kind:?}");
        }
    }
}

/// A triangle that stops `gap` short of where it starts.
fn gapped(gap: f64, z: f64) -> Section {
    let corners = [
        p(gap, 0.0, z),
        p(4.0, 0.0, z),
        p(4.0, 4.0, z),
        p(0.0, 0.0, z),
    ];
    let pairs = corners.windows(2);
    pairs.map(|pair| spline(1, pair.to_vec())).collect()
}

/// A gap `<` the linear tolerance counts as closed, and one of the tolerance or more
/// is open, as it is for sections that no point precedes.
#[test]
fn a_gap_at_the_linear_tolerance_is_found_after_a_first_point() {
    let options = LoftBodyOptions::default();
    let linear = Tolerance::default().linear();
    let (top, bottom) = (apex(2.0, 1.0, 3.0), apex(2.0, 1.0, -3.0));
    for (gap, closed) in [
        (linear.next_down(), true),
        (linear, false),
        (linear.next_up(), false),
    ] {
        let one = starting_at(top.clone(), &[gapped(gap, 0.0)]);
        let both = between(top.clone(), &[gapped(gap, 0.0)], bottom.clone());
        for (sections, kind) in [(one, BodyKind::Solid), (both, BodyKind::Sheet)] {
            let result = built(&sections, &options, kind);
            match result {
                Err(LoftError::OpenSections) => assert!(!closed, "{gap}"),
                other => assert!(closed, "{gap}: {other:?}"),
            }
        }
    }
}

#[test]
fn a_point_first_cannot_be_sharp_and_two_points_are_no_loft() {
    let options = LoftBodyOptions::default();
    let top = || apex(0.0, 0.0, 6.0);
    let sharp = starting_at(top().sharp(), &[square(2.0, 0.0)]);
    let error = built(&sharp, &options, BodyKind::Solid).unwrap_err();
    assert!(matches!(error, LoftError::SharpSection { section: 0, .. }));
    let both = [top(), apex(0.0, 0.0, 9.0)];
    let error = built(&both, &options, BodyKind::Solid).unwrap_err();
    assert!(matches!(error, LoftError::Construct(_)), "{error}");
}

/// The points of a loft that has one at each end, and a section between: a square,
/// and a circle, on a pyramid at each side.
fn double(base: &Section, ends: [Point3; 2]) -> Vec<LoftSection> {
    between(
        LoftSection::point(ends[0]),
        std::slice::from_ref(base),
        LoftSection::point(ends[1]),
    )
}

/// A ruled loft has a layer for each side of the section between, a pyramid on each.
/// Without a sharp section, a smooth loft has one layer from point to point, with no
/// ring: its sides are lunes between the two vertices.
#[test]
fn a_section_between_two_points() {
    let ends = [p(0.0, 0.0, 3.0), p(0.0, 0.0, -3.0)];
    for (base, volume, ruled, smooth) in [
        (square(2.0, 0.0), 8.0, [6, 12, 8, 8, 1], [2, 4, 4, 4, 1]),
        (circle(2.0, 0.0), 8.0 * PI, [3, 3, 2, 2, 1], [2, 1, 1, 1, 1]),
    ] {
        let sections = double(&base, ends);
        let n = base.len();
        for kind in KINDS {
            let body = built(&sections, &LoftBodyOptions::ruled(), kind).unwrap();
            assert_eq!(counts(body.body()), ruled, "{n}");
            assert_eq!(free_edges(body.body()), 0, "{n}");
            check_ends(&body, ends, n, 2, "ruled");
            if kind == BodyKind::Solid {
                assert_volume_by_topology(&body, volume, "ruled");
                check_saved(&body, n);
            }
        }
        let mut marked = sections.clone();
        marked[1] = marked[1].clone().sharp();
        let sharp = built(&marked, &LoftBodyOptions::default(), BodyKind::Solid).unwrap();
        assert_eq!(counts(sharp.body()), ruled, "{n}");
        check_ends(&sharp, ends, n, 2, "sharp");

        let one = built(&sections, &LoftBodyOptions::default(), BodyKind::Solid).unwrap();
        assert_eq!(counts(one.body()), smooth, "{n}");
        check_ends(&one, ends, n, 1, "one layer");
        check_saved(&one, n);
        // The section is 8 v (1 - v) wide, as a side or as a radius, over 6 mm of
        // height, so its area is 64 v^2 (1 - v)^2, or pi times that, and the integral
        // of v^2 (1 - v)^2 is 1/30.
        let enclosed = 6.0 * 64.0 / 30.0;
        if n == 1 {
            assert_volume_by_topology(&one, enclosed * PI, "one layer");
        } else {
            assert_volume(&one, enclosed, "one layer");
        }
    }
}

/// The two points may swap, and the base may go either way round: the normals
/// point out.
#[test]
fn the_points_may_be_in_either_order_and_the_section_either_way_round() {
    let options = LoftBodyOptions::ruled();
    for ends in [
        [p(0.0, 0.0, 3.0), p(0.0, 0.0, -3.0)],
        [p(0.0, 0.0, -3.0), p(0.0, 0.0, 3.0)],
        [p(1.0, 1.0, 3.0), p(-2.0, 0.0, -5.0)],
    ] {
        for base in [square(2.0, 0.0), backwards(&square(2.0, 0.0))] {
            let sections = double(&base, ends);
            let solid = built(&sections, &options, BodyKind::Solid).unwrap();
            check_ends(&solid, ends, 4, 2, "swapped");
            let height = (ends[0].z - ends[1].z).abs();
            assert_volume(&solid, 4.0 * height / 3.0, "swapped");
        }
    }
}

/// Two sections between two points: a pyramid, a prism and a pyramid if ruled, and the
/// quadratic whose sections are 9 v (1 - v) wide, evenly spaced, if smooth.
#[test]
fn two_sections_between_two_points() {
    let ends = [p(0.0, 0.0, 0.0), p(0.0, 0.0, 9.0)];
    let between = [square(2.0, 3.0), square(2.0, 6.0)];
    let sections = self::between(
        LoftSection::point(ends[0]),
        &between,
        LoftSection::point(ends[1]),
    );
    for kind in KINDS {
        let ruled = built(&sections, &LoftBodyOptions::ruled(), kind).unwrap();
        assert_eq!(counts(ruled.body()), [10, 20, 12, 12, 1], "{kind:?}");
        check_ends(&ruled, ends, 4, 3, "ruled");
        if kind == BodyKind::Solid {
            // Two pyramids of 4 mm³ and a prism of 12.
            assert_volume(&ruled, 20.0, "ruled");
            check_saved(&ruled, 4);
        }
    }
    let evenly = LoftOptions::default().with_parameterization(Parameterization::UNIFORM);
    let options = LoftBodyOptions::default().with_fit(evenly);
    for kind in KINDS {
        let smooth = built(&sections, &options, kind).unwrap();
        assert_eq!(counts(smooth.body()), [2, 4, 4, 4, 1], "{kind:?}");
        check_ends(&smooth, ends, 4, 1, "smooth");
        if kind == BodyKind::Solid {
            assert_volume(&smooth, 24.3, "smooth");
        }
    }
    let mut marked = sections.clone();
    marked[2] = marked[2].clone().sharp();
    let sharp = built(&marked, &options, BodyKind::Solid).unwrap();
    assert_eq!(counts(sharp.body()), [6, 12, 8, 8, 1]);
    check_ends(&sharp, ends, 4, 2, "one sharp");
}

/// Segments whose domains start in different places, so that the p-curve of an upright
/// is not the same on the side before it as on the side after it: with every domain
/// starting at 0 a side taking the p-curve of a neighbour's upright would not show. The
/// point is first, last, and at both ends, with one and two sections between.
#[test]
fn segments_whose_domains_start_in_different_places() {
    let domains = [(0.0, 1.0), (5.0, 7.0), (-3.0, -1.0), (2.0, 2.5)];
    let other = [(1.0, 2.0), (0.0, 4.0), (10.0, 11.0), (-1.0, -0.5)];
    let base = with_domains(&square(2.0, 0.0), &domains);
    let lifted = with_domains(&square(2.0, 3.0), &other);
    let (top, bottom) = (p(0.0, 0.0, 6.0), p(0.0, 0.0, -3.0));
    let one = std::slice::from_ref(&base);
    let first = starting_at(LoftSection::point(top), one);
    let last = ending_at(one, LoftSection::point(bottom));
    let both = double(&base, [top, bottom]);
    let two = between(
        LoftSection::point(top),
        &[lifted, base.clone()],
        LoftSection::point(bottom),
    );
    let (options, ruled) = (LoftBodyOptions::default(), LoftBodyOptions::ruled());
    for kind in KINDS {
        let solid = kind == BodyKind::Solid;
        // A pyramid of 8 mm³.
        let body = built(&first, &options, kind).unwrap();
        check_start(&body, top, 4, 1, "first");
        if solid {
            assert_volume(&body, 8.0, "first");
            check_saved(&body, 4);
        }

        // A pyramid of 4 mm³.
        let body = built(&last, &options, kind).unwrap();
        check_valid(&body, 4);
        check_apex(&body, bottom, 4, At::End, 1, "last");
        check_runs_to(&body, bottom, 4, At::End, 1);
        check_side_edges(&body, 4, 1, At::End, Some(0));
        if solid {
            assert_volume(&body, 4.0, "last");
            check_saved(&body, 4);
        }

        let body = built(&both, &ruled, kind).unwrap();
        check_ends(&body, [top, bottom], 4, 2, "both");
        if solid {
            assert_volume(&body, 12.0, "both");
            check_saved(&body, 4);
        }

        // Two pyramids of 4 mm³ and a prism of 12.
        let body = built(&two, &ruled, kind).unwrap();
        check_ends(&body, [top, bottom], 4, 3, "two");
        if solid {
            assert_volume(&body, 20.0, "two");
            check_saved(&body, 4);
        }
    }
}

/// A loft from a point to a point whose ends are `<` the linear tolerance from each
/// other is `EndsCoincide`. At the tolerance and over it, that check lets it by: these
/// points are in the plane of the base, so what refuses it is that it has no inside.
#[test]
fn points_at_the_linear_tolerance_from_each_other() {
    let options = LoftBodyOptions::default();
    let linear = Tolerance::default().linear();
    for (gap, refused) in [
        (linear.next_down(), true),
        (linear, false),
        (linear.next_up(), false),
    ] {
        let ends = [p(0.0, 0.0, 0.0), p(0.0, 0.0, gap)];
        let sections = double(&circle(2.0, 0.0), ends);
        for kind in KINDS {
            let error = built(&sections, &options, kind).unwrap_err();
            match error {
                LoftError::EndsCoincide { .. } => assert!(refused, "{gap}"),
                LoftError::NoInside { .. } => assert!(!refused, "{gap}"),
                other => panic!("{gap}: {other}"),
            }
        }
    }
}

fn placed(mut places: Placements, slack: f64, what: &str) {
    let options = LoftBodyOptions::default();
    for _ in 0..3 {
        let to = RigidTransform::new(places.general());
        let at = |q: Point3| to.apply_point(q).unwrap();
        for (base, volume) in [(square(2.0, 0.0), 4.0), (circle(2.0, 0.0), 4.0 * PI)] {
            let (top, bottom) = (at(p(0.0, 0.0, 3.0)), at(p(0.0, 0.0, -3.0)));
            let base = mapped(&base, at);
            let one = starting_at(LoftSection::point(top), std::slice::from_ref(&base));
            let two = double(&base, [top, bottom]);
            for kind in KINDS {
                let body = built(&one, &options, kind).unwrap();
                check_start(&body, top, base.len(), 1, what);
                if kind == BodyKind::Solid {
                    let measured = body.body().volume(&Default::default()).unwrap();
                    assert!(
                        (measured.value() - volume).abs() <= measured.error() + slack,
                        "{what}: {measured:?} {volume}"
                    );
                }
                let body = built(&two, &LoftBodyOptions::ruled(), kind).unwrap();
                check_ends(&body, [top, bottom], base.len(), 2, what);
                if kind == BodyKind::Solid {
                    let measured = body.body().volume(&Default::default()).unwrap();
                    assert!(
                        (measured.value() - 2.0 * volume).abs() <= measured.error() + slack,
                        "{what}: {measured:?} {volume}"
                    );
                }
            }
        }
    }
}

/// Up to 90 mm from the origin.
#[test]
fn points_first_turned_any_way() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    placed(Placements::new(31, 10.0, fine).unwrap(), 1e-10, "turned");
}

/// Up to 1 km from the origin, where a coordinate is good to about 1e-10 mm.
#[test]
fn points_first_far_from_the_origin() {
    let places = Placements::new(32, 100.0, Tolerance::default()).unwrap();
    placed(places, 1e-3, "far");
}
