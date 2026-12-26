//! A side that passes through one of the flat caps makes a solid that crosses
//! itself, which `loft_solid` refuses. A side that passes through the plane of
//! a cap outside its outline, or only touches it, is good.
//!
//! Three coaxial circles loft to a side whose radius and height are the
//! parabolas through the three values, so where it crosses a cap follows from
//! those by hand.

use crate::loft::{Section, build, circle, mapped, p, row, square};
use construct::{LoftOptions, loft};
use kernel::{LayeredBody, LoftBodyOptions, LoftError};
use numeric::Tolerance;
use test_bodies::placements::Rng;
use topology::BodyKind;

fn made(sections: &[Section], kind: BodyKind) -> Result<LayeredBody, LoftError> {
    let options = LoftBodyOptions::default();
    build(&row(sections), &options, kind, Tolerance::default())
}

fn solid(sections: &[Section]) -> Result<LayeredBody, LoftError> {
    made(sections, BodyKind::Solid)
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
    let (mut low, mut high) = (0.001, 0.05);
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
        if near || (dip > 0.0 && inside.abs() < 1e-4) {
            continue;
        }
        let crosses = dip > tolerance.linear() && inside > 0.0;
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
