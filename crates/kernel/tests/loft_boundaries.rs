//! What a loft refuses, and each limit at, just under and just over.

use crate::loft::{
    KINDS, Section, backwards, build, check, circle, half_disc, mapped, p, polygon, row, spline,
    square, turned,
};
use construct::{
    ConstructError, LineUpOptions, LoftOptions, LoftSection, LoopIndex, MatchPoint, MatchPoints,
    line_up_sections, split_sections_at,
};
use geometry::Point3;
use numeric::Tolerance;
use nurbs::{KnotVector, NurbsCurve, SurfaceCrease};
use rcad_kernel::{LayeredBody, LayeredError, LoftBodyOptions, LoftError, loft_sheet, loft_solid};
use std::f64::consts::PI;
use topology::{
    Body, BodyKind, GeometricError, IdSource, MeasureError, MeasureOptions, StableId, TopologyError,
};

fn limit() -> f64 {
    Tolerance::default().linear()
}

fn as_given() -> LoftBodyOptions {
    let line_up = LineUpOptions::default().with_as_given(true);
    LoftBodyOptions::default().with_line_up(line_up)
}

/// Built as a solid and as a sheet, which refuse the same input unless a cap is
/// at fault.
fn both(sections: &[LoftSection], options: LoftBodyOptions) -> Result<LayeredBody, LoftError> {
    let [solid, sheet] = KINDS.map(|kind| build(sections, &options, kind, Tolerance::default()));
    match (&solid, &sheet) {
        (Ok(_), Ok(_)) => {}
        (Err(solid), Err(sheet)) => assert_eq!(solid, sheet),
        _ => panic!("{solid:?} {sheet:?}"),
    }
    solid
}

fn refused(sections: &[LoftSection]) -> LoftError {
    let smooth = both(sections, LoftBodyOptions::default()).unwrap_err();
    let ruled = both(sections, LoftBodyOptions::ruled()).unwrap_err();
    assert_eq!(smooth, ruled);
    smooth
}

/// A square whose corners are `off` above and below its plane in turn, which is
/// z = 0 however large `off` is.
fn warped(off: f64) -> Section {
    let corners = [
        [-1.0, -1.0, 1.0],
        [1.0, -1.0, -1.0],
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, -1.0],
    ];
    polygon(&corners.map(|[x, y, z]| p(x, y, z * off)))
}

/// An end section `>=` a tenth of the linear tolerance out of its plane has no
/// flat cap. A sheet has none to make.
#[test]
fn an_end_section_at_the_planarity_limit() {
    let limit = 0.1 * limit();
    for section in [0, 1] {
        for (off, flat) in [
            (limit.next_down(), true),
            (limit, false),
            (limit.next_up(), false),
            (0.5, false),
        ] {
            let mut sections = [warped(off), square(2.0, 3.0)];
            sections.rotate_left(section);
            let build = |kind| {
                let options = LoftBodyOptions::default();
                build(&row(&sections), &options, kind, Tolerance::default())
            };
            check(
                &build(BodyKind::Sheet).unwrap(),
                &sections,
                BodyKind::Sheet,
                "sheet",
            );
            match build(BodyKind::Solid) {
                Ok(solid) => {
                    assert!(flat, "{section} {off}");
                    check(&solid, &sections, BodyKind::Solid, "solid");
                }
                Err(LoftError::Cap {
                    section: at, error, ..
                }) => {
                    assert!(!flat && at == section, "{section} {off} {at}");
                    let not_planar = ConstructError::NotPlanar {
                        which: LoopIndex::Outer,
                        index: 0,
                        distance: off,
                    };
                    assert_eq!(error, not_planar);
                }
                Err(error) => panic!("{error}"),
            }
        }
    }
}

/// The caps count the sections and not the layers.
#[test]
fn an_end_section_is_named_by_its_place_in_the_row() {
    let bent = mapped(&warped(0.5), |q| p(q.x, q.y, q.z + 5.0));
    let mut sections = [square(2.0, 0.0), square(2.0, 2.0), bent];
    for at in [2, 0] {
        for options in [LoftBodyOptions::default(), LoftBodyOptions::ruled()] {
            let solid = BodyKind::Solid;
            let built = build(&row(&sections), &options, solid, Tolerance::default());
            let error = built.unwrap_err();
            assert!(
                matches!(error, LoftError::Cap { section, .. } if section == at),
                "{error}"
            );
        }
        sections.reverse();
    }
}

/// Only the ends have caps.
#[test]
fn an_inner_section_need_not_be_flat() {
    let sections = [square(2.0, -2.0), warped(0.5), square(2.0, 2.0)];
    let ends = [sections[0].clone(), sections[2].clone()];
    let smooth = both(&row(&sections), LoftBodyOptions::default()).unwrap();
    check(&smooth, &ends, BodyKind::Solid, "smooth");
    let ruled = both(&row(&sections), LoftBodyOptions::ruled()).unwrap();
    check(&ruled, &sections, BodyKind::Solid, "ruled");
}

#[test]
fn too_few_sections_are_refused() {
    for count in 0..2 {
        let sections = vec![LoftSection::curves(square(2.0, 0.0)); count];
        let expected = LoftError::Construct(ConstructError::TooFewSections { count });
        assert_eq!(refused(&sections), expected);
    }
}

#[test]
fn sections_with_different_numbers_of_segments_are_refused() {
    let sections = [square(2.0, 0.0), square(1.0, 2.0), circle(1.0, 3.0)];
    let expected = ConstructError::SegmentCount {
        section: 2,
        expected: 4,
        found: 1,
    };
    assert_eq!(refused(&row(&sections)), LoftError::Construct(expected));
}

/// A sharp section is refused at an end, and a point between the ends. The first one
/// is named, before anything else that is wrong.
#[test]
fn sharp_sections_and_points_are_refused() {
    let given = row(&[square(2.0, 0.0), square(1.0, 2.0), circle(1.0, 3.0)]);
    for at in 0..3 {
        let mut sections = given.clone();
        sections[at] = sections[at].clone().sharp();
        if at != 1 {
            let error = refused(&sections);
            assert!(matches!(error, LoftError::SharpSection { section, .. } if section == at));
        }

        sections[at] = LoftSection::point(p(0.0, 0.0, 5.0));
        if at == 1 {
            let error = refused(&sections);
            assert!(matches!(error, LoftError::PointSection { section, .. } if section == at));
        }
        if at > 0 {
            sections[0] = sections[0].clone().sharp();
            let error = refused(&sections);
            assert!(matches!(error, LoftError::SharpSection { section: 0, .. }));
        }
    }
}

/// Open by `gap` at its last corner.
fn nearly_closed(gap: f64, z: f64) -> Section {
    let corners = [
        p(gap, 0.0, z),
        p(2.0, 0.0, z),
        p(2.0, 2.0, z),
        p(0.0, 0.0, z),
    ];
    let pairs = corners.windows(2);
    pairs.map(|pair| spline(1, pair.to_vec())).collect()
}

/// The same as one curve.
fn nearly_closed_curve(gap: f64, z: f64) -> Section {
    let corners = [
        p(gap, 0.0, z),
        p(4.0, 0.0, z),
        p(0.0, 4.0, z),
        p(0.0, 0.0, z),
    ];
    vec![spline(3, corners.to_vec())]
}

/// A section with a gap, at a height.
type Gapped = fn(f64, f64) -> Section;

/// A gap `<` the linear tolerance counts as closed. Between two segments it is
/// closed. One curve keeps its gap, which the faces have to bridge, and there the
/// rounding needs a little room.
#[test]
fn sections_with_a_gap_at_the_linear_tolerance() {
    let limit = limit();
    let room = limit * (1.0 - 1e-9);
    let sections: [(Gapped, f64); 2] = [
        (nearly_closed, limit.next_down()),
        (nearly_closed_curve, room),
    ];
    for (section, under) in sections {
        let sections = |gap| row(&[section(gap, 0.0), section(gap, 1.0)]);
        both(&sections(under), LoftBodyOptions::default()).unwrap();
        for gap in [limit, limit.next_up(), 1.0] {
            assert_eq!(refused(&sections(gap)), LoftError::OpenSections);
        }
    }
    let mixed = row(&[nearly_closed(0.0, 0.0), nearly_closed(1.0, 1.0)]);
    let expected = ConstructError::MixedSectionClosure { open: 1, closed: 0 };
    assert_eq!(refused(&mixed), LoftError::Construct(expected));
}

/// So close to the tolerance the rounding of a cap can put the gap of one
/// curve over it. The check of the finished body finds that.
#[test]
fn a_gap_that_rounding_puts_over_the_tolerance_is_invalid() {
    let gap = limit().next_down();
    let sections = row(&[nearly_closed_curve(gap, 0.0), nearly_closed_curve(gap, 1.0)]);
    let build = |kind| {
        build(
            &sections,
            &LoftBodyOptions::default(),
            kind,
            Tolerance::default(),
        )
    };
    let error = build(BodyKind::Solid).unwrap_err();
    assert!(
        matches!(
            error,
            LoftError::Invalid {
                error: GeometricError::Misfit(_),
                ..
            }
        ),
        "{error}"
    );
    build(BodyKind::Sheet).unwrap();
}

/// A segment that stays `<` the linear tolerance from its start would make a
/// side with next to no area.
#[test]
fn a_segment_as_small_as_the_linear_tolerance() {
    let limit = limit();
    let section = |size: f64, z: f64| {
        let corners = [[0.0, 0.0], [2.0, 0.0], [2.0, 2.0], [-1.0, 2.0], [0.0, size]];
        polygon(&corners.map(|[x, y]| p(x, y, z)))
    };
    let sections = |size: f64, at: usize| {
        let mut sections = [0.0, 1.0, 2.0].map(|z| section(1.0, z));
        sections[at] = section(size, at as f64);
        sections
    };
    for at in 0..3 {
        for size in [0.0, limit.next_down()] {
            let error = refused(&row(&sections(size, at)));
            let LoftError::ShortSegment {
                section,
                segment,
                extent,
                ..
            } = error
            else {
                panic!("{error}")
            };
            assert_eq!((section, segment, extent), (at, 4, size));
        }
        for size in [limit, limit.next_up()] {
            let sections = sections(size, at);
            let ruled = both(&row(&sections), LoftBodyOptions::ruled()).unwrap();
            check(&ruled, &sections, BodyKind::Solid, "short segment");
        }
    }
}

/// The control points count and not the ends: a segment may come back to where it
/// started.
#[test]
fn a_segment_that_comes_back_is_not_short() {
    let loops = |size: f64, z: f64| {
        let mut section = square(2.0, z);
        let corner = p(-1.0, -1.0, z);
        let (left, below) = (p(-1.0 - size, -1.0, z), p(-1.0, -1.0 - size, z));
        section.push(spline(3, vec![corner, left, below, corner]));
        section
    };
    let sections = |size| row(&[loops(size, 0.0), loops(size, 1.0)]);
    let short = |size| {
        matches!(
            refused(&sections(size)),
            LoftError::ShortSegment { segment: 4, .. }
        )
    };
    assert!(short(0.0) && short(limit() * 0.999));
    let error = both(&sections(limit() * 1.001), LoftBodyOptions::default()).err();
    assert!(
        !matches!(error, Some(LoftError::ShortSegment { .. })),
        "{error:?}"
    );
}

/// Six squares round the y axis, and a last one `gap` short of the first.
fn nearly_a_ring(gap: f64) -> Vec<LoftSection> {
    let around = |step: f64| {
        let (sin, cos) = (step * PI / 3.0).sin_cos();
        let out = move |q: Point3| p((q.x + 4.0) * cos, q.y, (q.x + 4.0) * sin);
        mapped(&square(2.0, 0.0), out)
    };
    let mut sections: Vec<_> = (0..6).map(|step| around(f64::from(step))).collect();
    sections.push(mapped(&square(2.0, 0.0), |q| p(q.x + 4.0, q.y, -gap)));
    row(&sections)
}

/// Ends `<` the linear tolerance apart are a closed ring, which is not built.
#[test]
fn ends_that_meet_at_the_linear_tolerance() {
    let limit = limit();
    for gap in [0.0, limit.next_down()] {
        let error = refused(&nearly_a_ring(gap));
        assert!(
            matches!(error, LoftError::EndsCoincide { distance, .. } if distance == gap),
            "{gap} {error}"
        );
    }
    for gap in [limit, limit.next_up()] {
        let ruled = LoftBodyOptions::ruled();
        for options in [LoftBodyOptions::default(), ruled] {
            both(&nearly_a_ring(gap), options).unwrap();
        }
    }
}

/// A lid on a square, hinged `lift` above one corner of it.
fn hinged(lift: f64) -> [Section; 2] {
    let foot = mapped(&square(2.0, 0.0), |q| p(q.x + 1.0, q.y + 1.0, 0.0));
    let lid = mapped(&foot, |q| p(q.x, q.y, lift + q.x + q.y));
    [foot, lid]
}

/// An upright `<` the linear tolerance long is refused.
#[test]
fn corners_that_meet_at_the_linear_tolerance() {
    let limit = limit();
    for lift in [0.0, limit.next_down()] {
        for turn in 0..4 {
            let sections = hinged(lift).map(|mut section| {
                section.rotate_left(turn);
                section
            });
            let error = refused(&row(&sections));
            let LoftError::CornersMeet {
                layer,
                corner,
                distance,
                ..
            } = error
            else {
                panic!("{lift} {error}")
            };
            assert_eq!((layer, corner, distance), (0, (4 - turn) % 4, lift));
        }
        // In the second layer.
        let [foot, lid] = hinged(lift);
        let below = mapped(&foot, |q| p(q.x, q.y, -2.0));
        let error = both(&row(&[below, foot, lid]), LoftBodyOptions::ruled()).unwrap_err();
        assert!(matches!(
            error,
            LoftError::CornersMeet {
                layer: 1,
                corner: 0,
                ..
            }
        ));
    }
    for lift in [limit, limit.next_up()] {
        let sections = hinged(lift);
        let solid = both(&row(&sections), LoftBodyOptions::default()).unwrap();
        check(&solid, &sections, BodyKind::Solid, "hinged");
    }
}

/// The volume between a square of 2 and one of 4 that is `height` above it is
/// 28 / 3 of the height, and the sides have an area of 12 while it is small.
#[test]
fn a_loft_with_almost_nothing_inside() {
    let height = 12.0 * limit() * 3.0 / 28.0;
    let sections = |height: f64| row(&[square(2.0, 0.0), square(4.0, height)]);
    for height in [0.0, height * (1.0 - 1e-6)] {
        for sign in [1.0, -1.0] {
            let error = refused(&sections(sign * height));
            let LoftError::NoInside { volume, area, .. } = error else {
                panic!("{height} {error}")
            };
            assert!((volume - 28.0 / 3.0 * height).abs() < 1e-12, "{volume}");
            assert!((area - 12.0).abs() < 1e-6, "{area}");
        }
    }
    for sign in [1.0, -1.0] {
        let height = sign * height * (1.0 + 1e-6);
        let solid = both(&sections(height), LoftBodyOptions::default()).unwrap();
        let volume = solid.body().volume(&MeasureOptions::default()).unwrap();
        assert!(volume.value() > 0.0);
    }
}

/// Taken as given, a section that goes the other way round makes a loft whose
/// halves are turned opposite ways and cancel.
#[test]
fn a_loft_whose_halves_cancel_has_no_inside() {
    let sections = row(&[square(2.0, 0.0), backwards(&square(2.0, 3.0))]);
    let error = both(&sections, as_given()).unwrap_err();
    assert!(matches!(error, LoftError::NoInside { .. }), "{error}");
    both(&sections, LoftBodyOptions::default()).unwrap();
}

/// A known limit: a loft that crosses itself is built, with a volume that is not
/// that of a solid. Turned by half a turn, all columns meet half way.
#[test]
fn a_loft_that_crosses_itself_is_not_found() {
    let sections = [square(2.0, 0.0), turned(&square(2.0, 3.0), PI)];
    let solid = both(&row(&sections), as_given()).unwrap();
    check(&solid, &sections, BodyKind::Solid, "crossed");
    let volume = solid.body().volume(&MeasureOptions::default()).unwrap();
    assert!((volume.value() - 4.0).abs() <= volume.error() + 1e-14);
}

/// The first segment turns by `angle` half way along.
fn bent(angle: f64, z: f64) -> Section {
    let (sin, cos) = angle.sin_cos();
    let [a, b, c] = [p(0.0, 0.0, z), p(4.0, 0.0, z), p(4.0 + cos, sin, z)];
    vec![
        spline(1, vec![a, b, c]),
        spline(1, vec![c, p(0.0, 5.0, z)]),
        spline(1, vec![p(0.0, 5.0, z), a]),
    ]
}

/// A turn `>=` the angular tolerance inside a side is a crease, which no face may
/// have.
#[test]
fn a_crease_in_a_side_at_the_angular_tolerance() {
    for bend in [0.5, 0.01] {
        let sections = row(&[bent(bend, 0.0), bent(bend, 2.0)]);
        let with = |angular: f64| {
            let tolerance = Tolerance::new(limit(), angular).unwrap();
            KINDS.map(|kind| build(&sections, &LoftBodyOptions::default(), kind, tolerance).err())
        };
        let angle_of = |error: &Option<LoftError>| match error {
            Some(LoftError::Crease {
                layer: 0,
                segment: 0,
                crease,
                ..
            }) => crease.angle,
            other => panic!("{other:?}"),
        };
        let angle = angle_of(&with(1e-11)[0]);
        assert!((angle - bend).abs() < 1e-12, "{angle}");
        for angular in [angle.next_down(), angle] {
            assert!(with(angular).iter().all(|error| angle_of(error) == angle));
        }
        assert_eq!(with(angle.next_up()), [None, None]);
    }
}

/// Every side of every layer is looked at.
#[test]
fn a_crease_is_found_in_any_side() {
    let sections = [(0.0, 0.0), (0.0, 2.0), (0.5, 4.0)].map(|(angle, z)| {
        let mut section = bent(angle, z);
        section.rotate_left(2);
        section
    });
    for (options, at) in [
        (LoftBodyOptions::default(), 0),
        (LoftBodyOptions::ruled(), 1),
    ] {
        let error = both(&row(&sections), options).unwrap_err();
        let LoftError::Crease { layer, segment, .. } = error else {
            panic!("{error}")
        };
        assert_eq!((layer, segment), (at, 1));
    }
}

/// Like `bent`, with a joint at `joint` before the bend, and `off` from the origin along
/// each axis. The parameter of the first segment is its length.
fn bent_after(joint: f64, angle: f64, off: f64) -> [Section; 2] {
    [0.0, 2.0].map(|z| {
        let [end, top] = [p(4.0 + angle.cos(), angle.sin(), z), p(0.0, 5.0, z)];
        let [a, b, c] = [0.0, joint, 4.0].map(|x| p(x, 0.0, z));
        let knots = KnotVector::new(1, vec![0.0, 0.0, joint, 4.0, 5.0, 5.0]).unwrap();
        let section = vec![
            NurbsCurve::new(knots, vec![a, b, c, end], vec![1.0; 4]).unwrap(),
            spline(1, vec![end, top]),
            spline(1, vec![top, a]),
        ];
        mapped(&section, |q| p(q.x + off, q.y + off, q.z + off))
    })
}

/// 1 km from the origin, rounding turns a leg of 1e-4 mm by about 1e-6 rad. That is let
/// through where the leg is, and not at a crease elsewhere in the same side.
#[test]
fn a_short_leg_does_not_hide_a_crease_elsewhere() {
    let sections = |angle| bent_after(1e-4, angle, 1e6 / 3.0);
    let straight = sections(0.0);
    let built = both(&row(&straight), LoftBodyOptions::default()).unwrap();
    check(&built, &straight, BodyKind::Solid, "straight");
    for angle in [1e-6, 5e-5] {
        let crease = crease_of(&refused(&row(&sections(angle))));
        assert_eq!(crease.parameter, 4.0);
        assert!((crease.angle - angle).abs() < 1e-8, "{crease:?}");
    }
}

/// Beside a leg of 2^-20 mm that is 2^20 mm from the origin, 64 roundings are an angle of
/// 2^-6. A leg `<` a hundredth of the linear tolerance does not count. A cap cannot have
/// one so short.
#[test]
fn a_crease_beside_a_leg_of_a_hundredth_of_the_linear_tolerance() {
    let (far, leg) = (2f64.powi(20), 2f64.powi(-20));
    let tolerance = Tolerance::new(100.0 * leg, 1e-11).unwrap();
    assert_eq!(0.01 * tolerance.linear(), leg);
    let ulp = 2f64.powi(-32);
    for (leg, angle, smooth) in [
        (leg - ulp, 0.015, false),
        (leg, 0.015, true),
        (leg, 0.017, false),
        (leg + ulp, 0.015, true),
    ] {
        let sections = row(&bent_after(4.0 - leg, angle, far));
        let options = LoftBodyOptions::default();
        match build(&sections, &options, BodyKind::Sheet, tolerance) {
            Ok(_) => assert!(smooth, "{leg} {angle}"),
            Err(error) => assert!(!smooth && crease_of(&error).angle > 0.01, "{error}"),
        }
    }
}

/// As `bent_after`, with the short leg after the crease, which is at 4.
fn bent_before(leg: f64, angle: f64, off: f64) -> [Section; 2] {
    [0.0, 2.0].map(|z| {
        let (sin, cos) = angle.sin_cos();
        let [a, c, top] = [p(0.0, 0.0, z), p(4.0, 0.0, z), p(0.0, 5.0, z)];
        let (d, end) = (p(4.0 + leg * cos, leg * sin, z), p(4.0 + cos, sin, z));
        let knots = KnotVector::new(1, vec![0.0, 0.0, 4.0, 4.0 + leg, 5.0, 5.0]).unwrap();
        let section = vec![
            NurbsCurve::new(knots, vec![a, c, d, end], vec![1.0; 4]).unwrap(),
            spline(1, vec![end, top]),
            spline(1, vec![top, a]),
        ];
        mapped(&section, |q| p(q.x + off, q.y + off, q.z + off))
    })
}

/// The same limit beside a short leg that comes after the crease.
#[test]
fn a_short_leg_after_a_crease_counts_as_one_before_it() {
    let (far, leg) = (2f64.powi(20), 2f64.powi(-20));
    let tolerance = Tolerance::new(100.0 * leg, 1e-11).unwrap();
    for (angle, smooth) in [(0.015, true), (0.017, false)] {
        let sections = row(&bent_before(leg, angle, far));
        let options = LoftBodyOptions::default();
        match build(&sections, &options, BodyKind::Sheet, tolerance) {
            Ok(_) => assert!(smooth, "{angle}"),
            Err(error) => assert!(!smooth && crease_of(&error).angle > 0.01, "{error}"),
        }
    }
}

/// The start of the second circle is moved to a point that is less than the linear
/// tolerance from where two arcs meet. The span between the two is shorter than that,
/// and its ends are still smooth.
#[test]
fn ruled_circles_that_start_just_off_a_quarter() {
    for (radius, slack) in [(1.0, 1e-4), (100.0, 1e-2)] {
        for part in [0.124, 0.126, 0.13, 0.2, 0.5, 0.99, 1.01] {
            for off in [part, -part].map(|part| part * limit() / radius) {
                let second = turned(&circle(radius, 3.0), PI / 2.0 + off);
                let sections = row(&[circle(radius, 0.0), second]);
                let ruled = both(&sections, LoftBodyOptions::ruled());
                let ruled = ruled.unwrap_or_else(|error| panic!("{radius} {part} {error}"));
                let volume = ruled.body().volume(&MeasureOptions::default()).unwrap();
                let expected = 3.0 * PI * radius * radius;
                assert!((volume.value() - expected).abs() < slack, "{volume:?}");
            }
        }
    }
}

/// Two arcs that meet smoothly at (2, 0), at `angle` to the x axis. The first
/// gets there at `speed` and the second leaves at 1.
fn joined(angle: f64, speed: f64, z: f64) -> Section {
    let (x, y) = (angle.cos(), angle.sin());
    let [a, c, e] = [p(0.0, 0.0, z), p(2.0, 0.0, z), p(4.0, 1.0, z)];
    let (b, d) = (p(2.0 - speed * x, -speed * y, z), p(2.0 + x, y, z));
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 2.0]).unwrap();
    let curve = NurbsCurve::new(knots, vec![a, b, c, d, e], vec![1.0; 5]).unwrap();
    let top = p(0.0, 4.0, z);
    vec![curve, spline(1, vec![e, top]), spline(1, vec![top, a])]
}

/// Smooth sections can still give a crease between them, where the tangents on
/// the two sides of a joint are mixed in different shares.
#[test]
fn a_crease_between_smooth_sections_is_refused() {
    let sections = |speed| [joined(0.0, 1.0, 0.0), joined(0.2, speed, 2.0)];
    let even = sections(1.0);
    let built = both(&row(&even), LoftBodyOptions::default()).unwrap();
    check(&built, &even, BodyKind::Solid, "even speeds");
    let error = refused(&row(&sections(0.5)));
    let LoftError::Crease {
        layer: 0,
        segment: 0,
        crease,
        ..
    } = error
    else {
        panic!("{error}")
    };
    assert_eq!(crease.parameter, 1.0);
    assert!((0.01..0.1).contains(&crease.angle), "{crease:?}");
}

/// Where the first segment is cut, and each of the others starts.
fn cut_first_at(section: &Section, parameter: f64) -> MatchPoints {
    let starts = section.iter().enumerate();
    let starts = starts.map(|(k, curve)| MatchPoint::new(k, curve.domain().start()));
    let mut points: Vec<_> = starts.collect();
    points.insert(1, MatchPoint::new(0, parameter));
    MatchPoints::new(points)
}

fn crease_of(error: &LoftError) -> SurfaceCrease {
    match error {
        LoftError::Crease { crease, .. } => *crease,
        other => panic!("{other}"),
    }
}

/// Without weights, cutting the sections at a crease makes it an edge.
#[test]
fn sections_cut_at_a_crease_are_lofted() {
    let sections = [joined(0.0, 1.0, 0.0), joined(0.2, 0.5, 2.0)];
    let at = crease_of(&refused(&row(&sections))).parameter;
    let points = [0, 1].map(|k| cut_first_at(&sections[k], at));
    let cut = split_sections_at(&sections, &points, Tolerance::default()).unwrap();
    let built = both(&row(&cut), LoftBodyOptions::default()).unwrap();
    check(&built, &cut, BodyKind::Solid, "cut");
}

/// Three circles, the middle one started `turn` further round.
fn waist(turn: f64) -> [Section; 3] {
    let middle = turned(&circle(1.0, 3.0), turn);
    [circle(2.0, 0.0), middle, circle(2.0, 6.0)]
}

/// Lining up starts the middle circle inside one of its arcs. Its weights then rise
/// and fall at other places than those of its neighbours, and a smooth surface
/// between them has a crease at each such place.
#[test]
fn a_smooth_loft_of_circles_that_start_apart_has_a_crease() {
    for turn in [0.01, 0.4, PI / 4.0, 3.0] {
        let sections = waist(turn);
        let error = both(&row(&sections), LoftBodyOptions::default()).unwrap_err();
        assert!((0.05..0.15).contains(&crease_of(&error).angle), "{error}");

        let ruled = both(&row(&sections), LoftBodyOptions::ruled()).unwrap();
        check(&ruled, &waist(0.0), BodyKind::Solid, "ruled");
        let ends = [sections[0].clone(), sections[2].clone()];
        let given = both(&row(&sections), as_given()).unwrap();
        check(&given, &ends, BodyKind::Solid, "as given");
        let together = waist(0.0).map(|section| turned(&section, turn));
        let ends = [together[0].clone(), together[2].clone()];
        let together = both(&row(&together), LoftBodyOptions::default()).unwrap();
        check(&together, &ends, BodyKind::Solid, "together");
    }
}

/// The curves of a loft have the same weight at both ends. Cut at a crease, a circle has
/// other weights there than at its start. At its own quarters it has not.
#[test]
fn circles_that_start_apart_are_cut_at_their_quarters() {
    let tolerance = Tolerance::default();
    let lined_up = line_up_sections(&waist(0.4), LineUpOptions::default(), tolerance);
    let lined_up = lined_up.unwrap().sections;
    let at = crease_of(&both(&row(&lined_up), as_given()).unwrap_err()).parameter;
    let points = [0, 1, 2].map(|k| cut_first_at(&lined_up[k], at));
    let cut = split_sections_at(&lined_up, &points, tolerance).unwrap();
    let error = refused(&row(&cut));
    assert!(
        matches!(
            error,
            LoftError::Construct(ConstructError::UnequalEndWeights { .. })
        ),
        "{error}"
    );

    let quarters = |section: &Section| {
        let length = section[0].domain().end();
        MatchPoints::new(
            [0.0, 0.25, 0.5, 0.75]
                .map(|q| MatchPoint::new(0, q * length))
                .to_vec(),
        )
    };
    let sections = waist(0.4);
    let points = [0, 1, 2].map(|k| quarters(&sections[k]));
    let cut = split_sections_at(&sections, &points, tolerance).unwrap();
    let built = both(&row(&cut), LoftBodyOptions::default()).unwrap();
    let ends = [cut[0].clone(), cut[2].clone()];
    check(&built, &ends, BodyKind::Solid, "quarters");
}

/// Far from the origin, rounding alone turns the tangents where a circle closes by more
/// than the angular tolerance, which must not keep its start where it was.
#[test]
fn a_circle_turned_far_from_the_origin_is_lined_up() {
    for (radius, off) in [(1.0, 1e5), (10.0, 1e6), (0.1, 1e4)] {
        for tilt in [0.0, 0.7] {
            for turn in [0.7, 2.0, 3.5, 5.3] {
                let (sin, cos) = f64::sin_cos(tilt);
                let second = turned(&circle(radius, 3.0 * radius), turn);
                let sections = [circle(radius, 0.0), second].map(|section| {
                    mapped(&section, |q| {
                        let (y, z) = (q.y * cos - q.z * sin, q.y * sin + q.z * cos);
                        p(q.x + off, y + off, z + off)
                    })
                });
                let ruled = LoftBodyOptions::ruled();
                let built = build(
                    &row(&sections),
                    &ruled,
                    BodyKind::Solid,
                    Tolerance::default(),
                );
                let built = built.unwrap();
                let expected = 3.0 * PI * radius * radius * radius;
                // So far out, the error asked by default may not be reached.
                let options = MeasureOptions::default().with_error(1e-4 * expected);
                let volume = match built.body().volume(&options) {
                    Ok(volume) | Err(MeasureError::ErrorNotReached(volume)) => volume,
                    Err(error) => panic!("{error}"),
                };
                assert!(
                    (volume.value() - expected).abs() < 1e-3 * expected + volume.error(),
                    "{radius} {off} {tilt} {turn} {volume:?}"
                );
            }
        }
    }
}

/// As above, with the circles moved far along one axis only, so that no other coordinate says
/// how far the rounding reaches.
#[test]
fn a_circle_turned_far_along_one_axis_is_lined_up() {
    let (radius, off) = (1.0, 1e6);
    for axis in 0..3 {
        for turn in [0.7, 3.5] {
            let second = turned(&circle(radius, 3.0 * radius), turn);
            let sections = [circle(radius, 0.0), second].map(|section| {
                mapped(&section, |q| {
                    let mut at = [q.x, q.y, q.z];
                    at[axis] += off;
                    p(at[0], at[1], at[2])
                })
            });
            let built = build(
                &row(&sections),
                &LoftBodyOptions::ruled(),
                BodyKind::Solid,
                Tolerance::default(),
            );
            let expected = 3.0 * PI * radius * radius * radius;
            let options = MeasureOptions::default().with_error(1e-4 * expected);
            let volume = match built.unwrap().body().volume(&options) {
                Ok(volume) | Err(MeasureError::ErrorNotReached(volume)) => volume,
                Err(error) => panic!("{error}"),
            };
            assert!(
                (volume.value() - expected).abs() < 1e-3 * expected + volume.error(),
                "{axis} {turn} {volume:?}"
            );
        }
    }
}

/// Circles of 1 along a sixth of a ring of 5, each starting `seam` round from the
/// outermost point.
fn elbow(seam: f64) -> Vec<Section> {
    let along = |step: u32| {
        let (sin, cos) = (f64::from(step) * PI / 12.0).sin_cos();
        let place = move |q: Point3| p((5.0 + q.x) * cos, q.y, (5.0 + q.x) * sin);
        mapped(&turned(&circle(1.0, 0.0), seam), place)
    };
    (0..5).map(along).collect()
}

/// In planes that are tilted to each other, the nearest point to the last start is
/// not the one as far round, so lining up moves starts that match already.
#[test]
fn a_bent_tube_of_circles_is_lofted_as_given() {
    for seam in [0.4, PI / 4.0] {
        let sections = elbow(seam);
        let error = both(&row(&sections), LoftBodyOptions::default()).unwrap_err();
        crease_of(&error);
        let built = both(&row(&sections), as_given()).unwrap();
        let ends = [sections[0].clone(), sections[4].clone()];
        check(&built, &ends, BodyKind::Solid, "elbow");
        // The area of the circle times the way of its centre, by Pappus's theorem.
        let volume = built.body().volume(&MeasureOptions::default()).unwrap();
        let ring = PI * 5.0 * PI / 3.0;
        assert!(
            (volume.value() / ring - 1.0).abs() < 1e-3,
            "{volume:?} {ring}"
        );
    }
}

/// A tube cut off steeper than 45 degrees, and started at the tip of the cut. With the
/// centres moved together, two points of the cut, one on each side of the tip, are the
/// nearest to the start of the other end.
#[test]
fn a_mitred_tube_is_lofted_as_given() {
    let start = circle(1.0, 0.0);
    let slant = mapped(&start, |q| p(q.x, q.y, 4.0 + 2.0 * q.x));
    let sections = [start, slant];
    let error = refused(&row(&sections));
    assert!(
        matches!(
            error,
            LoftError::Construct(ConstructError::AmbiguousStart { .. })
        ),
        "{error}"
    );
    let built = both(&row(&sections), as_given()).unwrap();
    check(&built, &sections, BodyKind::Solid, "mitre");
    let volume = built.body().volume(&MeasureOptions::default()).unwrap();
    assert!((volume.value() - 4.0 * PI).abs() <= volume.error() + 1e-14);
}

#[test]
fn what_lining_up_and_fitting_refuse_comes_back() {
    let upright = mapped(&square(2.0, 0.0), |q| p(4.0, q.y, 4.0 - q.x));
    let sections = [square(2.0, 0.0), upright];
    let at_right_angles = refused(&row(&sections));
    assert!(matches!(
        at_right_angles,
        LoftError::Construct(ConstructError::OrientationsAtRightAngles { .. })
    ));
    // As they are given, they make a bend.
    let solid = both(&row(&sections), as_given()).unwrap();
    check(&solid, &sections, BodyKind::Solid, "bend");

    let same = row(&[half_disc(1.0, 0.0), half_disc(1.0, 0.0)]);
    let too_close = refused(&same);
    assert!(matches!(
        too_close,
        LoftError::Construct(ConstructError::SectionsTooClose { .. })
    ));
    let pair = row(&[square(2.0, 0.0), square(2.0, 1.0)]);
    let options = LoftBodyOptions::default().with_fit(LoftOptions::default().with_degree(2));
    let degree = both(&pair, options).unwrap_err();
    assert!(matches!(
        degree,
        LoftError::Construct(ConstructError::InvalidDegree { .. })
    ));
}

/// A source with `left` IDs to give out: loading a record skips past its last.
fn source_with(left: u64) -> IdSource {
    let mut record = Body::new(IdSource::new()).record().unwrap();
    record.last_id = StableId::new(u64::MAX - left);
    let source = IdSource::new();
    Body::from_record(&record, source.clone(), Tolerance::default()).unwrap();
    source
}

#[test]
fn a_source_that_runs_out_of_ids() {
    let sections = row(&[square(2.0, 0.0), square(2.0, 1.0)]);
    let out = LoftError::Layered(LayeredError::Topology(TopologyError::IdsExhausted));
    for loft in [loft_solid, loft_sheet] {
        let options = LoftBodyOptions::default();
        let loft = |ids| loft(&sections, options.clone(), Tolerance::default(), ids);
        let fresh = IdSource::new();
        loft(fresh.clone()).unwrap();
        let needed = fresh.last().unwrap().get();
        assert!(loft(source_with(needed)).is_ok());
        for left in [0, needed - 1] {
            assert_eq!(loft(source_with(left)).unwrap_err(), out, "{left}");
        }
    }
}

#[test]
fn errors_say_what_is_wrong() {
    let low = square(2.0, 0.0);
    let pair = |other: Section| row(&[low.clone(), other]);
    let sharp = [
        LoftSection::curves(low.clone()).sharp(),
        LoftSection::point(p(0.0, 0.0, 1.0)),
    ];
    let high = mapped(&low, |q| p(q.x, q.y, 2.0));
    let point = [
        LoftSection::curves(low.clone()),
        LoftSection::point(p(0.0, 0.0, 1.0)),
        LoftSection::curves(high),
    ];
    let open = low[..3].to_vec();
    let lifted = mapped(&open, |q| p(q.x, q.y, 1.0));
    for (sections, says) in [
        (sharp.to_vec(), "section 0 is sharp"),
        (point.to_vec(), "section 1 is a point"),
        (row(&[open, lifted]), "open"),
        (nearly_a_ring(0.0), "first and last"),
        (row(&hinged(0.0)), "corner 0"),
        (pair(square(4.0, 0.0)), "inside"),
        (row(&[bent(0.5, 0.0), bent(0.5, 2.0)]), "crease"),
    ] {
        let error = refused(&sections).to_string();
        assert!(error.contains(says), "{error}");
    }
    let options = LoftBodyOptions::default();
    let cap = build(
        &pair(mapped(&warped(0.5), |q| p(q.x, q.y, q.z + 3.0))),
        &options,
        BodyKind::Solid,
        Tolerance::default(),
    );
    assert!(
        cap.unwrap_err()
            .to_string()
            .starts_with("cap at section 1: ")
    );
}
