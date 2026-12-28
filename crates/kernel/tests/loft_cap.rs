//! A side that passes through one of the flat caps makes a solid that crosses
//! itself, which `loft_solid` refuses. A side that passes through the plane of
//! a cap outside its outline, or only touches it, is good.
//!
//! Three coaxial circles loft to a side whose radius and height are the
//! parabolas through the three values, so where it crosses a cap follows from
//! those by hand.

use crate::loft::{Section, build, circle, mapped, p, polygon, row, spline, square, turned};
use construct::{LoftOptions, loft};
use fit::Parameterization;
use numeric::Tolerance;
use rcad_kernel::{LayeredBody, LoftBodyOptions, LoftError};
use test_bodies::placements::Rng;
use topology::BodyKind;

fn made(sections: &[Section], kind: BodyKind) -> Result<LayeredBody, LoftError> {
    let options = LoftBodyOptions::default();
    build(&row(sections), &options, kind, Tolerance::default())
}

fn solid(sections: &[Section]) -> Result<LayeredBody, LoftError> {
    made(sections, BodyKind::Solid)
}

fn made_ruled(sections: &[Section]) -> Result<LayeredBody, LoftError> {
    let options = LoftBodyOptions::ruled();
    build(
        &row(sections),
        &options,
        BodyKind::Solid,
        Tolerance::default(),
    )
}

#[track_caller]
fn assert_crosses(sections: &[Section], at: usize) {
    let found = solid(sections).err();
    assert!(
        matches!(
            found,
            Some(LoftError::CrossesCap {
                section,
                layer: 0,
                segment: 0,
                ..
            }) if section == at
        ),
        "section {at}: {found:?}"
    );
}

/// The middle circle is `narrower` than the ends, `apart` from the first.
fn waisted(narrower: f64, apart: f64) -> [Section; 3] {
    [
        circle(1.0, 0.0),
        circle(1.0 - narrower, apart),
        circle(1.0, 2.0),
    ]
}

/// The same upside down: the near-coincident pair is at the end.
fn upside_down(sections: &[Section; 3]) -> [Section; 3] {
    let [a, b, c] = sections;
    [c, b, a].map(|section| mapped(section, |q| p(q.x, q.y, 2.0 - q.z)))
}

/// How far the side of [`waisted`] goes below the first section: `z = a v + b
/// v^2` with the centripetal `v` of the middle one.
fn dip(narrower: f64, apart: f64) -> f64 {
    let across = 2.0_f64.sqrt() * narrower;
    let near = across.hypot(apart).sqrt();
    let far = across.hypot(2.0 - apart).sqrt();
    let v1 = near / (near + far);
    let b = (2.0 - apart / v1) / (1.0 - v1);
    let a = 2.0 - b;
    if a < 0.0 { a * a / (4.0 * b) } else { 0.0 }
}

/// The distance apart at which the side dips `depth` below the first section.
fn apart_that_dips(narrower: f64, depth: f64) -> f64 {
    let (mut low, mut high) = (0.001, f64::max(0.05, 5.0 * narrower.abs()));
    for _ in 0..100 {
        let middle = 0.5 * (low + high);
        if dip(narrower, middle) > depth {
            low = middle;
        } else {
            high = middle;
        }
    }
    low
}

#[test]
fn a_side_through_the_first_cap_is_refused() {
    assert_crosses(&waisted(0.01, 0.001), 0);
}

#[test]
fn a_side_through_the_last_cap_is_refused() {
    assert_crosses(&upside_down(&waisted(0.01, 0.001)), 2);
}

#[test]
fn a_side_through_a_tilted_cap_is_refused() {
    let (sin, cos) = 0.7_f64.sin_cos();
    let tilt = |section: &Section| {
        mapped(section, |q| {
            p(
                q.x + 3.0,
                q.y * cos - q.z * sin - 5.0,
                q.y * sin + q.z * cos,
            )
        })
    };
    let sections = waisted(0.01, 0.001);
    assert_crosses(&sections.each_ref().map(tilt), 0);
    assert_crosses(&upside_down(&sections).each_ref().map(tilt), 2);
}

#[test]
fn a_side_through_the_cap_of_a_loft_to_a_point_is_refused() {
    let [first, second, _] = waisted(0.01, 0.001);
    let apex = |z| construct::LoftSection::point(p(0.0, 0.0, z));
    let to_point = [row(&[first.clone(), second]), vec![apex(2.0)]].concat();
    let low = |q: geometry::Point3| p(q.x, q.y, 2.0 - q.z);
    let [a, b, _] = waisted(0.01, 0.001);
    let from_point = [vec![apex(0.0)], row(&[mapped(&b, low), mapped(&a, low)])].concat();
    for (sections, at) in [(to_point, 0), (from_point, 2)] {
        let options = LoftBodyOptions::default();
        let found = build(&sections, &options, BodyKind::Solid, Tolerance::default()).err();
        assert!(
            matches!(found, Some(LoftError::CrossesCap { section, .. }) if section == at),
            "section {at}: {found:?}"
        );
    }
}

#[test]
fn a_side_of_flat_sections_through_a_cap_is_refused() {
    let sections = [square(2.0, 0.0), square(1.98, 0.001), square(2.0, 2.0)];
    assert_crosses(&sections, 0);
    assert_crosses(&upside_down(&sections), 2);
}

/// The left side of the second layer comes up through the first cap, and the
/// error names that layer and segment. With the long section it is the only side
/// that does, and it is found across an edge between two patches. With the short
/// one two more sides do, but the left one is seen first, within one patch.
#[test]
fn the_error_names_the_layer_and_segment_that_cross() {
    for half in [0.5, 1.5] {
        let beside = |z| {
            let corners = [[-0.5, -half], [1.5, -half], [1.5, half], [-0.5, half]];
            polygon(&corners.map(|[x, y]| p(x, y, z)))
        };
        let sections = [square(2.0, 0.0), beside(-1.0), beside(1.0)];
        let found = made_ruled(&sections).err();
        assert!(
            matches!(
                found,
                Some(LoftError::CrossesCap {
                    section: 0,
                    layer: 1,
                    segment: 3,
                    ..
                })
            ),
            "{half}: {found:?}"
        );
    }
}

/// Two corners of the second section are on the plane of the first cap, with a
/// segment under it on one side of them and over it on the other, so the side
/// crosses only where segments join.
#[test]
fn a_crossing_along_the_joint_of_two_segments_is_found() {
    let tilted = mapped(&square(1.0, 0.0), |q| p(q.x, q.y, 0.5 * (q.x + q.y)));
    let sections = [square(2.0, 0.0), tilted];
    assert_cap_refused(&sections, &LoftBodyOptions::ruled(), 0, "joint");
}

/// A sheet has no cap to cross.
#[test]
fn a_sheet_with_the_same_sides_is_built() {
    made(&waisted(0.01, 0.001), BodyKind::Sheet).unwrap();
}

/// Crossing is going more than the linear tolerance to both sides. With no dip
/// at all the side is tangent to the plane of the cap at its edge.
#[test]
fn a_dip_of_less_than_the_tolerance_is_a_touch() {
    let tolerance = Tolerance::default().linear();
    for (times, refused) in [
        (0.0, false),
        (0.5, false),
        (0.9, false),
        (1.1, true),
        (2.0, true),
    ] {
        let apart = apart_that_dips(0.01, times * tolerance);
        for (sections, at) in [
            (waisted(0.01, apart), 0),
            (upside_down(&waisted(0.01, apart)), 2),
        ] {
            if refused {
                assert_crosses(&sections, at);
            } else {
                let built = solid(&sections);
                assert!(built.is_ok(), "{times} {at}: {:?}", built.err());
            }
        }
    }
}

/// The side goes through the plane of the cap, outside its outline: wider than
/// the cap while it is below it.
#[test]
fn a_lip_that_hangs_past_the_outline_is_built() {
    for narrower in [-0.01, -0.001] {
        for apart in [0.001, apart_that_dips(narrower, 1e-4)] {
            let sections = waisted(narrower, apart);
            solid(&sections).unwrap();
            solid(&upside_down(&sections)).unwrap();
        }
    }
}

#[test]
fn a_side_that_bulges_sideways_is_built() {
    solid(&[circle(1.0, 0.0), circle(2.0, 1.0), circle(1.0, 2.0)]).unwrap();
    solid(&[square(2.0, 0.0), square(6.0, 0.001), square(2.0, 2.0)]).unwrap();
}

/// One wall of the loft lies in the plane of the first cap, beside it.
#[test]
fn a_flat_piece_of_side_in_the_plane_of_a_cap_is_built() {
    let tilted = mapped(&square(1.0, 0.0), |q| p(q.x + 3.0, q.y, 0.5 * (0.5 - q.x)));
    solid(&[square(1.0, 0.0), tilted]).unwrap();
}

/// The side comes back through the plane so near a cut of its patches that the
/// leaves on both sides of the cut reach past the outline.
#[test]
fn a_crossing_beside_a_cut_of_the_side_is_found() {
    let moved =
        |radius, x: f64, y: f64, z| mapped(&circle(radius, z), |q| p(q.x + x, q.y + y, q.z));
    let sections = [
        circle(1.0, 0.0),
        moved(
            1.0165928354074905,
            -0.01330047702611064,
            -0.011709129626543425,
            0.021968848063863275,
        ),
        moved(
            1.0081456436305387,
            -0.01198817314605018,
            0.015297506967234212,
            2.0,
        ),
    ];
    assert_crosses(&sections, 0);
}

/// Refused at the cap on the section `at`, whichever side it is.
#[track_caller]
fn assert_cap_refused(sections: &[Section], options: &LoftBodyOptions, at: usize, name: &str) {
    let row = row(sections);
    let found = build(&row, options, BodyKind::Solid, Tolerance::default()).err();
    assert!(
        matches!(found, Some(LoftError::CrossesCap { section, .. }) if section == at),
        "{name}, section {at}: {found:?}"
    );
}

/// The sections, and the same upside down, about `z = 0`.
#[track_caller]
fn assert_refused_at_either_end(sections: &[Section], options: &LoftBodyOptions, name: &str) {
    assert_cap_refused(sections, options, 0, name);
    let mirrored: Vec<Section> = sections
        .iter()
        .rev()
        .map(|section| mapped(section, |q| p(q.x, q.y, -q.z)))
        .collect();
    assert_cap_refused(&mirrored, options, sections.len() - 1, name);
}

/// Under the first cap, back to its plane, and over it: the side goes through
/// the plane where the section `on_plane` is.
fn through_at(on_plane: Section) -> [Section; 5] {
    [
        square(2.0, 0.0),
        square(1.0, -1.0),
        on_plane,
        square(1.0, 1.0),
        square(1.0, 2.0),
    ]
}

fn lifted(section: &Section, z: f64) -> Section {
    mapped(section, |q| p(q.x, q.y, q.z + z))
}

fn moved_along(section: &Section, x: f64) -> Section {
    mapped(section, |q| p(q.x + x, q.y, q.z))
}

/// The plane is crossed on a knot of the side, so no patch holds points under
/// and over it, and the edge between them reaches from outline to outline.
#[test]
fn a_crossing_on_a_knot_of_the_side_is_found() {
    let uniform = LoftOptions::default().with_parameterization(Parameterization::UNIFORM);
    let uniform = LoftBodyOptions::default().with_fit(uniform);
    let smooth = LoftBodyOptions::default();
    let long = mapped(&square(1.0, 0.0), |q| p(6.0 * q.x, q.y, q.z));
    let turn = |side, angle| turned(&square(side, 0.0), angle);
    for (name, middle) in [
        ("1.9 by 0.3", turn(1.9, 0.3)),
        ("1.6 by 45 degrees", turn(1.6, std::f64::consts::FRAC_PI_4)),
        ("1.9 by 45 degrees", turn(1.9, std::f64::consts::FRAC_PI_4)),
        ("2.4 by 45 degrees", turn(2.4, std::f64::consts::FRAC_PI_4)),
        ("shifted", moved_along(&square(2.0, 0.0), 0.5)),
        ("long", long),
        ("just over the plane", lifted(&turn(1.9, 0.3), 1e-6)),
        ("a tolerance over", lifted(&turn(1.9, 0.3), 1e-5)),
    ] {
        let sections = through_at(middle);
        assert_refused_at_either_end(&sections, &smooth, name);
        assert_refused_at_either_end(&sections, &uniform, name);
    }
}

/// The section in the plane of the cap is where two layers join.
#[test]
fn a_crossing_along_the_joint_of_two_layers_is_found() {
    let ruled = LoftBodyOptions::ruled();
    for z in [0.0, 1e-5] {
        let sections = [
            square(2.0, 0.0),
            square(1.0, -1.0),
            square(1.0, z),
            square(1.0, 1.0),
        ];
        assert_refused_at_either_end(&sections, &ruled, "joint");
    }
}

/// A whole layer lies in the plane, a flat ring inside the cap, between the
/// layers under and over it.
#[test]
fn a_crossing_by_way_of_a_stretch_on_the_plane_is_found() {
    let sections = [
        square(2.0, 0.0),
        square(1.0, -1.0),
        square(1.2, 0.0),
        square(0.8, 0.0),
        square(0.8, 1.0),
    ];
    assert_refused_at_either_end(&sections, &LoftBodyOptions::ruled(), "ring");
}

/// The side goes through the plane `depth` inside the outline: a section on the
/// plane, narrower than the cap by twice that. More than the linear tolerance
/// inside is a crossing; on the outline, or within the tolerance of it, the side
/// only touches the edge of the cap.
#[test]
fn a_crossing_is_found_from_the_tolerance_inside_the_outline() {
    let tolerance = Tolerance::default().linear();
    let ruled = LoftBodyOptions::ruled();
    for (times, refused) in [
        (0.0, false),
        (0.5, false),
        (0.9, false),
        (1.1, true),
        (3.0, true),
    ] {
        let side = 2.0 - 2.0 * times * tolerance;
        let sections = [
            square(2.0, 0.0),
            square(1.0, -1.0),
            square(side, 0.0),
            square(1.0, 1.0),
        ];
        if refused {
            assert_refused_at_either_end(&sections, &ruled, "beside the outline");
        } else {
            let found = build(
                &row(&sections),
                &ruled,
                BodyKind::Solid,
                Tolerance::default(),
            );
            assert!(found.is_ok(), "{times}: {:?}", found.err());
        }
    }
}

/// A side that comes to the plane of the cap inside the outline from one side
/// of it and goes back touches the cap, and does not cross it.
#[test]
fn a_side_that_comes_to_a_cap_and_goes_back_is_built() {
    let tolerance = Tolerance::default().linear();
    let ruled = LoftBodyOptions::ruled();
    for (under, refused) in [(0.0, false), (0.9, false), (1.1, true), (3.0, true)] {
        let ring = polygon(
            &[[-0.8, -0.8], [0.8, -0.8], [0.8, 0.8], [-0.8, 0.8]]
                .map(|[x, y]| p(x, y, -under * tolerance)),
        );
        let sections = [square(2.0, 0.0), square(1.0, 1.0), ring, square(1.0, 2.0)];
        if refused {
            assert_cap_refused(&sections, &ruled, 0, "through");
        } else {
            let found = build(
                &row(&sections),
                &ruled,
                BodyKind::Solid,
                Tolerance::default(),
            );
            assert!(found.is_ok(), "{under}: {:?}", found.err());
        }
    }
}

/// Circles with shifted centres, each the parabola through its three values, so
/// the side crosses the plane of an end at one `v`, where it is a circle of
/// radius `r` with its centre `d` from that cap's: it enters the cap if
/// `|d - r|` is less than the cap's radius.
#[test]
fn random_near_coincident_circles_are_refused_only_if_they_cross_a_cap() {
    let tolerance = Tolerance::default();
    let mut rng = Rng::new(437);
    let (mut refused, mut accepted) = (0, 0);
    for case in 0..400 {
        let apart = 3e-4 * 100.0_f64.powf(rng.unit());
        let mut ring = |radius: f64, spread: f64| {
            let mut off = || spread * (2.0 * rng.unit() - 1.0);
            ([off(), off()], radius + off())
        };
        let rings = [ring(1.0, 0.0), ring(1.0, 0.02), ring(1.0, 0.02)];
        let z = [0.0, apart, 2.0];
        let mut sections: Vec<Section> = (0..3)
            .map(|k| {
                let ([x, y], r) = rings[k];
                mapped(&circle(r, z[k]), |q| p(q.x + x, q.y + y, q.z))
            })
            .collect();
        let flat = loft(&sections, LoftOptions::default(), tolerance).unwrap();
        let v1 = flat.pieces()[0].parameters[1];
        let parabola = |[a, b, c]: [f64; 3]| {
            let square = ((c - a) - (b - a) / v1) / (1.0 - v1);
            [a, c - a - square, square]
        };
        let at = |[c, b, a]: [f64; 3], v: f64| c + v * (b + v * a);
        let [_, slope, bend] = parabola(z);
        let dip = if slope < 0.0 {
            slope * slope / (4.0 * bend)
        } else {
            0.0
        };
        let v = -slope / bend;
        let [x, y, r] = [
            parabola(rings.map(|(centre, _)| centre[0])),
            parabola(rings.map(|(centre, _)| centre[1])),
            parabola(rings.map(|(_, radius)| radius)),
        ]
        .map(|terms| at(terms, v));
        let inside = rings[0].1 - (x.hypot(y) - r).abs();
        let near = dip > 0.5 * tolerance.linear() && dip < 3.0 * tolerance.linear();
        if near || (dip > 0.0 && (inside - tolerance.linear()).abs() < tolerance.linear()) {
            continue;
        }
        let crosses = dip > tolerance.linear() && inside > tolerance.linear();
        let mirrored = case % 2 == 1;
        if mirrored {
            sections.reverse();
            sections = sections
                .iter()
                .map(|section| mapped(section, |q| p(q.x, q.y, 2.0 - q.z)))
                .collect();
        }
        let found = solid(&sections);
        match found {
            Err(LoftError::CrossesCap { section, .. }) => {
                assert!(crosses, "case {case}: good, dip {dip}, inside {inside}");
                assert_eq!(section, if mirrored { 2 } else { 0 }, "case {case}");
                refused += 1;
            }
            Ok(_) => {
                assert!(!crosses, "case {case}: crosses, dip {dip}, inside {inside}");
                accepted += 1;
            }
            Err(error) => panic!("case {case}: {error}"),
        }
    }
    assert!(refused > 50 && accepted > 50, "{refused} {accepted}");
}

/// The linear tolerance does not grow with the part: a dip is judged by it at
/// any size, at either end.
#[test]
fn the_tolerance_decides_a_dip_on_a_large_part() {
    let tolerance = Tolerance::default().linear();
    for radius in [10.0, 100.0, 500.0, 1000.0] {
        for narrower in [0.001, 0.01, 0.1] {
            for times in [0.1, 0.5, 0.9, 1.1, 2.0] {
                let apart = apart_that_dips(narrower, times * tolerance / radius);
                let sections = [
                    circle(radius, 0.0),
                    circle(radius * (1.0 - narrower), radius * apart),
                    circle(radius, 2.0 * radius),
                ];
                let mirrored = sections
                    .iter()
                    .rev()
                    .map(|s| mapped(s, |q| p(q.x, q.y, 2.0 * radius - q.z)))
                    .collect::<Vec<_>>();
                for (sections, at) in [(&sections[..], 0), (&mirrored[..], 2)] {
                    let name = format!("radius {radius}, {narrower}, {times}");
                    if times > 1.0 {
                        assert_cap_refused(sections, &LoftBodyOptions::default(), at, &name);
                    } else {
                        assert_built(sections, &LoftBodyOptions::default(), &name);
                    }
                }
            }
        }
    }
}

#[track_caller]
fn assert_built(sections: &[Section], options: &LoftBodyOptions, name: &str) {
    let row = row(sections);
    let found = build(&row, options, BodyKind::Solid, Tolerance::default());
    assert!(found.is_ok(), "{name}: {:?}", found.err());
}

/// The sections, and the same upside down, about `z = 0`.
#[track_caller]
fn assert_built_at_either_end(sections: &[Section], options: &LoftBodyOptions, name: &str) {
    assert_built(sections, options, name);
    let mirrored: Vec<Section> = sections
        .iter()
        .rev()
        .map(|section| mapped(section, |q| p(q.x, q.y, -q.z)))
        .collect();
    assert_built(&mirrored, options, name);
}

/// A ruled side of four layers that goes under the first cap, and comes back up
/// through its plane where its own outline is `at` times the cap's.
fn passing(shape: fn(f64, f64) -> Section, size: f64, at: f64) -> [Section; 4] {
    [
        shape(size, 0.0),
        shape(at * size + 0.5 * size, -0.25 * size),
        shape(at * size - 0.5 * size, 0.25 * size),
        shape(size, 0.5 * size),
    ]
}

#[test]
fn a_side_that_passes_the_plane_clear_of_the_outline_is_built() {
    let ruled = LoftBodyOptions::ruled();
    for shape in [square as fn(f64, f64) -> Section, circle] {
        for size in [2.0, 20.0, 200.0, 1000.0] {
            // A circle of radius 1000 at three tolerances takes seconds.
            for gap in [3e-5, 3e-4, 0.03] {
                if size == 1000.0 && gap < 3e-4 {
                    continue;
                }
                let sections = passing(shape, size, 1.0 + gap / size);
                let name = format!("size {size}, gap {gap}");
                assert_built_at_either_end(&sections, &ruled, &name);
            }
        }
    }
}

/// Where no section is in the plane of the cap, a side through the rim is
/// touching too, from the tolerance inside the outline to as far outside. These
/// sides run in by as much as they go up, so three tolerances inside they are
/// more than one under the plane and more than one inside at once.
#[test]
fn a_side_that_passes_the_plane_at_the_rim_is_built() {
    let tolerance = Tolerance::default().linear();
    let ruled = LoftBodyOptions::ruled();
    // A square is measured across, and a circle from its centre.
    // Telling `0.9` tolerances from one along a circle takes about
    // `sqrt(radius / tolerance)` pieces, which is slow in a debug build.
    for (shape, halves, sizes) in [
        (
            square as fn(f64, f64) -> Section,
            2.0,
            &[2.0, 200.0, 1000.0][..],
        ),
        (circle, 1.0, &[2.0, 20.0]),
    ] {
        for &size in sizes {
            for times in [-3.0, -0.9, -0.5, 0.0, 0.5, 0.9, 1.1] {
                let sections = passing(shape, size, 1.0 + halves * times * tolerance / size);
                let name = format!("size {size}, {times}");
                if times < -1.0 {
                    assert_refused_at_either_end(&sections, &ruled, &name);
                } else {
                    assert_built_at_either_end(&sections, &ruled, &name);
                }
            }
        }
    }
}

/// One wall of each layer, on the rim of the cap from under it to over it.
#[test]
fn a_wall_along_the_rim_is_built() {
    let ruled = LoftBodyOptions::ruled();
    let wall = |side: f64, z| {
        polygon(
            &[
                [-0.5 * side, -1.0],
                [1.0, -1.0],
                [1.0, 1.0],
                [-0.5 * side, 1.0],
            ]
            .map(|[x, y]| p(x, y, z)),
        )
    };
    let sections = [
        square(2.0, 0.0),
        wall(3.0, -0.5),
        wall(1.0, 0.5),
        wall(1.0, 1.0),
    ];
    assert_built_at_either_end(&sections, &ruled, "wall");
}

/// The section on the plane clips the corners of the cap: along its edges only a
/// short stretch is inside, with both ends far outside.
#[test]
fn a_short_crossing_at_a_corner_of_the_cap_is_judged_by_the_tolerance() {
    let tolerance = Tolerance::default().linear();
    let ruled = LoftBodyOptions::ruled();
    for (times, refused) in [
        (0.9, false),
        (1.1, true),
        (3.0, true),
        (100.0, true),
        (3000.0, true),
    ] {
        // The edge x + y = 2 - 2 d is d inside both edges of the corner.
        let half_diagonal = 2.0 - 2.0 * times * tolerance;
        let across = turned(
            &square(half_diagonal * 2.0_f64.sqrt(), 0.0),
            std::f64::consts::FRAC_PI_4,
        );
        let sections = through_at(across);
        let name = format!("{times}");
        if refused {
            assert_refused_at_either_end(&sections, &ruled, &name);
        } else {
            assert_built_at_either_end(&sections, &ruled, &name);
        }
    }
}

/// The section in the plane of the cap bows in from just outside its corners, so
/// that each of its edges stays close to the cap's outline, with both ends
/// outside and its middle inside.
#[test]
fn a_crossing_of_a_section_that_stays_beside_the_outline_is_found() {
    let tolerance = Tolerance::default().linear();
    let (out, inside) = (1.0 + 0.5 * tolerance, 1.0 - 10.0 * tolerance);
    let corners = [[out, -out], [out, out], [-out, out], [-out, -out]];
    let middles = [[inside, 0.0], [0.0, inside], [-inside, 0.0], [0.0, -inside]];
    let bowed: Section = (0..4)
        .map(|k| {
            let [a, m, b] = [corners[k], middles[k], corners[(k + 1) % 4]];
            spline(2, [a, m, b].map(|[x, y]| p(x, y, 0.0)).to_vec())
        })
        .collect();
    assert_refused_at_either_end(&through_at(bowed), &LoftBodyOptions::ruled(), "bowed");
}

/// The section in the plane of a large round cap is just over a tolerance
/// outside it: neither along its outline nor clear of it by a tolerance.
#[test]
fn a_side_that_passes_just_over_a_tolerance_outside_a_circle_is_built() {
    let tolerance = Tolerance::default().linear();
    let sections = [
        circle(200.0, 0.0),
        circle(100.0, -100.0),
        circle(200.0 + 1.001 * tolerance, 0.0),
        circle(100.0, 100.0),
        circle(100.0, 200.0),
    ];
    assert_built_at_either_end(&sections, &LoftBodyOptions::ruled(), "circle");
}
