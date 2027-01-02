//! Drums, round holes and ellipse cuts on a flat face, through `run`, with the
//! volumes, areas and counts worked out by hand.

use super::end_to_end::round_trip_at;
use super::touching_edges::go;
use super::turned_drums::leaned;
use super::*;
use crate::boolean::run::RunError;
use crate::test_lean::Off;
use crate::{BooleanFault, BooleanResult, Entry, Inventory, Kind};
use construct::{Profile, ProfileCurve};
use geometry::Line;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, SQRT_2};

/// Where the bodies are, and how many millimetres one unit of them is.
#[derive(Clone, Copy)]
struct At<'a> {
    to: &'a Frame,
    unit: f64,
}

impl At<'_> {
    fn scaled(self, v: [f64; 3]) -> [f64; 3] {
        v.map(|c| c * self.unit)
    }

    fn block(self, low: [f64; 3], high: [f64; 3]) -> Body {
        boxed(self.to, self.scaled(low), self.scaled(high)).body
    }

    fn drum(self, base: [f64; 3], radius: f64, height: f64, seam: f64) -> Body {
        let size = [radius * self.unit, height * self.unit];
        drum(self.to, self.scaled(base), size, seam).body
    }

    fn cube(self) -> Body {
        self.block([0.0; 3], [8.0; 3])
    }
}

fn made(operation: Operation, pair: [&Body; 2]) -> Body {
    match go(operation, pair, 0) {
        Ok(result) => result.body().duplicate(),
        Err(error) => panic!("{operation:?}: {error:?}"),
    }
}

/// Volume, area, vertices, edges and faces, and shells; `None` for no body.
pub(super) type Told = Option<(f64, f64, Option<[usize; 3]>, usize)>;

/// The union, the intersection, the first less the second and the second less
/// the first are what `told` says, however the two were built, each with a
/// history that accounts for both and a body that loads again.
#[track_caller]
pub(super) fn assert_told([a, b]: [&Body; 2], told: [Told; 4], unit: f64, what: &str) {
    let calls = [
        (Operation::Union, [a, b]),
        (Operation::Intersection, [a, b]),
        (Operation::Subtraction, [a, b]),
        (Operation::Subtraction, [b, a]),
        (Operation::Union, [b, a]),
        (Operation::Intersection, [b, a]),
    ];
    for (call, (operation, pair)) in calls.into_iter().enumerate() {
        let want = told[if call < 4 { call } else { call - 4 }];
        for built in [0, 1] {
            let what = format!("{what}: call {call} built {built}");
            let result = go(operation, pair, built).unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_body_is(&result, want, unit, &what);
            let before = on_one_source(pair, built);
            let before = before.each_ref().map(Inventory::of);
            let checked = result
                .report()
                .check(&before, &Inventory::of(result.body()), 0);
            assert_eq!(checked, Ok(()), "{what}");
        }
    }
}

#[track_caller]
fn assert_body_is(result: &BooleanResult, want: Told, unit: f64, what: &str) {
    let body = result.body();
    let [v, e, f, _, shells, _] = counts(body);
    let Some((volume, area, n, lumps)) = want else {
        assert_eq!(shells, 0, "{what}");
        return;
    };
    assert_eq!(shells, lumps, "{what}");
    if let Some(n) = n {
        assert_eq!([v, e, f], n, "{what}");
    }
    let found = measures(body, 600.0 * unit.powi(3));
    let want = [volume * unit.powi(3), area * unit.powi(2)];
    for (found, want) in found.into_iter().zip(want) {
        assert!(
            (found - want).abs() < 1e-6 * want.max(1.0),
            "{what}: {found} not {want}"
        );
    }
    round_trip_at(body, false, tolerance());
}

/// The world, one turned placement, and the units of the sweeps.
fn places(mut check: impl FnMut(At)) {
    let turned = near(1.0);
    for (to, unit) in [
        (&turned[0], 1.0),
        (&turned[1], 1.0),
        (&turned[0], 0.125),
        (&turned[2], 1000.0),
    ] {
        check(At { to, unit });
    }
}

pub(super) fn body(volume: f64, area: f64, counts: [usize; 3]) -> Told {
    Some((volume, area, Some(counts), 1))
}

const CUBE: [usize; 3] = [8, 12, 6];
const DRUM: [usize; 3] = [2, 3, 3];
const DISC: f64 = 4.0 * PI;

#[test]
fn a_drum_that_stands_inside_the_top_is_joined() {
    places(|at| {
        let drum = at.drum([4.0, 4.0, 8.0], 2.0, 3.0, 0.3);
        let alone = body(3.0 * DISC, 5.0 * DISC, DRUM);
        let told = [
            body(512.0 + 3.0 * DISC, 384.0 + 3.0 * DISC, [10, 15, 8]),
            None,
            body(512.0, 384.0, CUBE),
            alone,
        ];
        assert_told([&at.cube(), &drum], told, at.unit, "boss");
    });
}

// The seam off the face, inside it, where the rim crosses an edge of the box,
// and somewhere else.
#[test]
fn a_drum_that_stands_over_a_side_of_the_top_is_joined_at_any_seam() {
    places(|at| {
        for seam in [0.0, PI, FRAC_PI_2, 1.0] {
            // Half of the base is over the top, with the edge of the box in the other.
            let drum = at.drum([8.0, 4.0, 8.0], 2.0, 3.0, seam);
            let union = measures_of_union(512.0 + 3.0 * DISC, 384.0 + 4.0 * DISC);
            let result = go(Operation::Union, [&at.cube(), &drum], 0).unwrap();
            assert_body_is(&result, union, at.unit, &format!("seam {seam}"));
            let less = go(Operation::Subtraction, [&at.cube(), &drum], 0).unwrap();
            let target = measures_of_union(512.0, 384.0);
            assert_body_is(&less, target, at.unit, &format!("seam {seam}"));
        }
    });
}

fn measures_of_union(volume: f64, area: f64) -> Told {
    Some((volume, area, None, 1))
}

#[test]
fn a_drum_over_a_side_and_over_a_corner_has_the_counts_worked_out_by_hand() {
    places(|at| {
        for (base, area, seam) in [
            ([8.0, 4.0, 8.0], 384.0 + 4.0 * DISC, 0.0),
            ([8.0, 4.0, 8.0], 384.0 + 4.0 * DISC, PI),
            ([8.0, 8.0, 8.0], 384.0 + 4.5 * DISC, 0.0),
        ] {
            let drum = at.drum(base, 2.0, 3.0, seam);
            let result = go(Operation::Union, [&at.cube(), &drum], 0).unwrap();
            let want = body(512.0 + 3.0 * DISC, area, [12, 19, 9]);
            assert_body_is(&result, want, at.unit, &format!("{base:?} {seam}"));
        }
    });
}

#[test]
fn a_hole_through_and_a_blind_pocket_are_answered() {
    places(|at| {
        let through = at.drum([4.0, 4.0, 0.0], 2.0, 8.0, 0.3);
        let told = [
            body(512.0, 384.0, [10, 14, 8]),
            body(8.0 * DISC, 10.0 * DISC, DRUM),
            body(512.0 - 8.0 * DISC, 384.0 + 6.0 * DISC, [10, 15, 7]),
            None,
        ];
        assert_told([&at.cube(), &through], told, at.unit, "through");

        let blind = at.drum([4.0, 4.0, 5.0], 2.0, 3.0, 0.3);
        let told = [
            body(512.0, 384.0, [9, 13, 7]),
            body(3.0 * DISC, 5.0 * DISC, DRUM),
            body(512.0 - 3.0 * DISC, 384.0 + 3.0 * DISC, [10, 15, 8]),
            None,
        ];
        assert_told([&at.cube(), &blind], told, at.unit, "blind");
    });
}

#[test]
fn drums_about_one_axis_are_joined_and_ringed() {
    places(|at| {
        let wide = at.drum([0.0; 3], 3.0, 3.0, 0.3);
        let narrow = at.drum([0.0; 3], 2.0, 3.0, 0.3);
        let ring = body(15.0 * PI, 40.0 * PI, [4, 6, 4]);
        let told = [
            body(27.0 * PI, 36.0 * PI, [4, 5, 5]),
            body(3.0 * DISC, 5.0 * DISC, DRUM),
            ring,
            None,
        ];
        assert_told([&wide, &narrow], told, at.unit, "one base");

        let above = at.drum([0.0, 0.0, 3.0], 2.0, 3.0, 0.3);
        let told = [
            body(39.0 * PI, 48.0 * PI, [4, 6, 5]),
            None,
            body(27.0 * PI, 36.0 * PI, DRUM),
            body(3.0 * DISC, 5.0 * DISC, DRUM),
        ];
        assert_told([&wide, &above], told, at.unit, "one on the other");
    });
}

#[test]
fn drums_side_by_side_share_their_two_planes() {
    let half = (2.0_f64 / 3.0).acos();
    let lens = 18.0 * half - 2.0 * 20.0_f64.sqrt();
    let outer = 9.0 * (2.0 * PI - 2.0 * half) * 2.0;
    let inner = 9.0 * 2.0 * half * 2.0;
    places(|at| {
        let low = at.drum([0.0; 3], 3.0, 3.0, 0.3);
        let high = at.drum([4.0, 0.0, 0.0], 3.0, 3.0, 2.0);
        let part = 9.0 * PI - lens;
        let less = Some((3.0 * part, 2.0 * part + (outer + inner) / 2.0, None, 1));
        let told = [
            Some((
                3.0 * (18.0 * PI - lens),
                2.0 * (18.0 * PI - lens) + outer,
                None,
                1,
            )),
            Some((3.0 * lens, 2.0 * lens + inner, None, 1)),
            less,
            less,
        ];
        assert_told([&low, &high], told, at.unit, "side by side");
    });
}

/// The cube with a pocket of radius 2 and depth 3 in the middle of its top.
fn pocketed(at: At) -> Body {
    let tool = at.drum([4.0, 4.0, 5.0], 2.0, 3.0, 0.3);
    made(Operation::Subtraction, [&at.cube(), &tool])
}

#[test]
fn drums_over_the_mouth_of_a_blind_hole() {
    places(|at| {
        let pocketed = pocketed(at);
        let volume = 512.0 - 3.0 * DISC;
        // A lid wider than the mouth shuts a cavity in.
        let lid = at.drum([4.0, 4.0, 8.0], 3.0, 1.0, 0.3);
        for pair in [[&pocketed, &lid], [&lid, &pocketed]] {
            let found = go(Operation::Union, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{found:?}");
            };
            assert!(
                matches!(error.fault(), BooleanFault::VoidResult {}),
                "{error:?}"
            );
        }
        let inside = at.drum([4.0, 4.0, 8.0], 1.0, 1.0, 0.3);
        let found = go(Operation::Union, [&pocketed, &inside], 0).unwrap();
        let want = Some((volume + PI, 384.0 + 3.0 * DISC + 4.0 * PI, None, 2));
        assert_body_is(&found, want, at.unit, "inside the mouth");
        let across = at.drum([5.5, 4.0, 8.0], 1.5, 1.0, 0.3);
        let found = go(Operation::Union, [&pocketed, &across], 0).unwrap();
        assert_eq!(counts(found.body())[4], 1);
        let [found, _] = measures(found.body(), 600.0 * at.unit.powi(3));
        let want = (volume + 2.25 * PI) * at.unit.powi(3);
        assert!((found - want).abs() < 1e-6 * want, "{found} not {want}");
    });
}

#[test]
fn a_box_flush_in_the_bore_of_a_ring_stays_apart() {
    places(|at| {
        let wide = at.drum([4.0, 4.0, 0.0], 3.0, 3.0, 0.3);
        let bore = at.drum([4.0, 4.0, 0.0], 2.0, 3.0, 0.3);
        let ring = made(Operation::Subtraction, [&wide, &bore]);
        let inside = at.block([3.0, 3.0, 0.0], [5.0, 5.0, 3.0]);
        let found = go(Operation::Union, [&ring, &inside], 0).unwrap();
        let want = Some((15.0 * PI + 12.0, 40.0 * PI + 32.0, Some([12, 18, 10]), 2));
        assert_body_is(&found, want, at.unit, "in the bore");
    });
}

/// A drum of radius 2 cut at 45 degrees through `(0, 0, 4)`, and slabs of side
/// 12 whose faces are on the cut.
#[test]
fn slabs_on_and_under_an_ellipse_cut_are_answered() {
    let (normal, along) = (
        [0.0, FRAC_1_SQRT_2, FRAC_1_SQRT_2],
        [0.0, FRAC_1_SQRT_2, -FRAC_1_SQRT_2],
    );
    places(|at| {
        // The p-curve of the cut on the wall is fitted: the volume is out by no
        // more than the tolerance times the area of the cut, in millimetres.
        let slack = 1e-6 * at.unit.powi(3) + T * 2.0 * SQRT_2 * DISC * at.unit.powi(2);
        let slab = |size: [f64; 3], lift: f64| {
            let corner = [0, 1, 2].map(|k| {
                let middle = [0.0, 0.0, 4.0][k];
                let across = [1.0, 0.0, 0.0][k];
                middle - across * size[0] / 2.0 - along[k] * size[1] / 2.0 + normal[k] * lift
            });
            let place = frame(at.to, at.scaled(corner), normal, [1.0, 0.0, 0.0]);
            block(at.scaled(size), &place, tolerance()).unwrap().body
        };
        let drum = at.drum([0.0; 3], 2.0, 8.0, 0.0);
        let cut = made(
            Operation::Subtraction,
            [&drum, &slab([20.0, 20.0, 10.0], 0.0)],
        );
        let on = slab([12.0, 12.0, 2.0], 0.0);
        let found = go(Operation::Union, [&cut, &on], 0).unwrap();
        let [volume, _] = measures(found.body(), 600.0 * at.unit.powi(3));
        let want = (4.0 * DISC + 288.0) * at.unit.powi(3);
        assert!((volume - want).abs() < slack, "{volume} not {want}");

        let under = slab([12.0, 12.0, 1.0], -1.0);
        for (pair, want, genus) in [
            ([&cut, &under], SQRT_2 * DISC, 0),
            ([&under, &cut], SQRT_2 * DISC, 0),
        ] {
            let found = go(Operation::Intersection, pair, 0).unwrap();
            let [volume, _] = measures(found.body(), 600.0 * at.unit.powi(3));
            let want = want * at.unit.powi(3);
            assert!((volume - want).abs() < slack, "{volume} not {want}");
            assert_eq!(counts(found.body())[5], genus);
        }
        let less = go(Operation::Subtraction, [&under, &cut], 0).unwrap();
        let [volume, _] = measures(less.body(), 600.0 * at.unit.powi(3));
        let want = (144.0 - SQRT_2 * DISC) * at.unit.powi(3);
        assert!((volume - want).abs() < slack, "{volume} not {want}");
        assert_eq!(counts(less.body())[5], 1);
    });
}

#[test]
fn a_drum_is_joined_only_below_the_tolerance_from_the_top() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    for (gap, shells) in [
        (0.5 * T, 1),
        (63.0 / 64.0 * T, 1),
        (T, 2),
        (65.0 / 64.0 * T, 2),
        (-0.5 * T, 1),
    ] {
        let drum = drum(&world(), [4.0, 4.0, 8.0 + gap], [2.0, 3.0], 0.3).body;
        for pair in [[&cube, &drum], [&drum, &cube]] {
            let found = go(Operation::Union, pair, 0).unwrap_or_else(|e| panic!("{gap}: {e:?}"));
            assert_eq!(counts(found.body())[4], shells, "{gap}");
            let [volume, _] = measures(found.body(), 600.0);
            assert!(
                (volume - 512.0 - 3.0 * DISC).abs() < 4.0 * DISC * T,
                "{gap}"
            );
        }
    }
}

// Both ends of the hole are off their faces, each the other way.
#[test]
fn a_hole_with_two_gaps_under_the_tolerance_goes_through() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    for [low, high] in [[0.5, 0.5], [-0.5, -0.5], [63.0 / 64.0, -63.0 / 64.0]] {
        let base = [4.0, 4.0, low * T];
        let tool = drum(&world(), base, [2.0, 8.0 + (high - low) * T], 0.3).body;
        let found = go(Operation::Subtraction, [&cube, &tool], 0);
        let found = found.unwrap_or_else(|e| panic!("{low} {high}: {e:?}"));
        assert_eq!(counts(found.body())[5], 1, "{low} {high}");
        let [volume, _] = measures(found.body(), 600.0);
        assert!(
            (volume - 512.0 + 8.0 * DISC).abs() < 2.0 * DISC * T,
            "{low} {high}"
        );
    }
}

#[test]
fn a_drum_on_a_drum_on_the_top_is_joined() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    let low = drum(&world(), [4.0, 4.0, 8.0], [2.0, 3.0], 0.3).body;
    let high = drum(&world(), [4.0, 4.0, 11.0], [1.0, 2.0], 2.0).body;
    let first = made(Operation::Union, [&cube, &low]);
    let found = go(Operation::Union, [&first, &high], 0).unwrap();
    let want = body(512.0 + 14.0 * PI, 384.0 + 16.0 * PI, [12, 18, 10]);
    assert_body_is(&found, want, 1.0, "chain");
    let before = on_one_source([&first, &high], 0);
    let before = before.each_ref().map(Inventory::of);
    let checked = found
        .report()
        .check(&before, &Inventory::of(found.body()), 0);
    assert_eq!(checked, Ok(()));
}

// The overlap of a flush pocket is a face of both, and the rim is the drum's
// edge, a piece of it where the cube is first.
#[test]
fn the_history_of_a_flush_pocket_names_both_faces_and_the_rim() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    let blind = drum(&world(), [4.0, 4.0, 5.0], [2.0, 3.0], 0.3).body;
    for (pair, pieces) in [([&cube, &blind], 1), ([&blind, &cube], 0)] {
        let result = go(Operation::Union, pair, 0).unwrap();
        let mut told = [0; 2];
        for entity in Inventory::of(result.body()).iter() {
            match (entity.kind, result.report().entry(entity)) {
                (Kind::Face, Some(Entry::Merged(of))) => {
                    assert_eq!(of.len(), 2);
                    told[0] += 1;
                }
                (Kind::Edge, Some(Entry::Piece(_))) => told[1] += 1,
                _ => {}
            }
        }
        assert_eq!(told, [1, pieces]);
    }
}

// The rim runs through the two corners of the top that turn inward, so it is two
// contacts of one edge between the same two vertices. Cut out, the drum would
// leave no thickness at those corners.
#[test]
fn a_flush_drum_whose_rim_is_two_contacts_between_two_vertices_is_joined() {
    let cube = boxed(&world(), [0.0; 3], [8.0; 3]).body;
    let corners = [
        [0.0, 0.0],
        [8.0, 0.0],
        [6.0, 4.0],
        [8.0, 8.0],
        [0.0, 8.0],
        [2.0, 4.0],
    ];
    let at = |i: usize| p([corners[i % 6][0], corners[i % 6][1], 0.0]);
    let sides = (0..6).map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap());
    let curves = sides.map(ProfileCurve::Line).collect();
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let up = Vector3::new(0.0, 0.0, 8.0);
    let waisted = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    let waisted = on_one_source([waisted.body(), &cube], 0)[0].duplicate();
    let blind = drum(&world(), [4.0, 4.0, 5.0], [2.0, 3.0], 0.0).body;
    for (operation, pair, want) in [
        (Operation::Union, [&waisted, &blind], 384.0),
        (Operation::Union, [&blind, &waisted], 384.0),
        (Operation::Intersection, [&waisted, &blind], 3.0 * DISC),
    ] {
        let found = go(operation, pair, 0).unwrap_or_else(|e| panic!("{operation:?}: {e:?}"));
        let [volume, _] = measures(found.body(), 600.0);
        assert!(
            (volume - want).abs() < 1e-6,
            "{operation:?}: {volume} not {want}"
        );
    }
    let less = go(Operation::Subtraction, [&waisted, &blind], 0);
    let Err(RunError::Refused(error)) = less else {
        panic!("{less:?}");
    };
    let touches = matches!(error.fault(), BooleanFault::NonManifoldResult { .. });
    assert!(touches, "{error:?}");
}

// A tool that stands on the target only touches it along its rim, which the
// search for a point of the top keeps off as the circle that it is.
#[test]
fn a_touched_rim_is_kept_off_along_the_curve() {
    let plate = boxed(&world(), [0.0; 3], [8.0, 8.0, 1.0]).body;
    let tool = drum(&world(), [5.0, 4.0, 1.0], [1.0, 3.0], 0.0).body;
    let bodies = on_one_source([&plate, &tool], 0);
    let case = Case::build_for(Operation::Subtraction, bodies, None).unwrap();
    let [stretch] = &case.splits[0].stretches[..] else {
        panic!("{}", case.splits[0].stretches.len());
    };
    let curve = stretch.curve.as_ref().unwrap();
    let domain = curve.domain();
    let far = curve
        .evaluate(0.5 * (domain.start() + domain.end()))
        .unwrap();
    assert!((far - p([4.0, 4.0, 1.0])).length() < 1e-9, "{far:?}");
    let found = go(Operation::Subtraction, [&plate, &tool], 0).unwrap();
    assert_body_is(&found, body(64.0, 160.0, CUBE), 1.0, "under the tool");
}

#[test]
fn a_tube_sunk_round_an_equal_blind_hole_is_joined() {
    let place = At {
        to: &world(),
        unit: 1.0,
    };
    let pocketed = pocketed(place);
    let outer = place.drum([4.0, 4.0, 7.0], 3.0, 2.0, 0.3);
    let core = place.drum([4.0, 4.0, 6.0], 2.0, 4.0, 0.3);
    let tube = made(Operation::Subtraction, [&outer, &core]);
    // The tube's lower half is in the cube.
    let (cube, cube_area) = (512.0 - 12.0 * PI, 384.0 + 12.0 * PI);
    let told = [
        body(cube + 5.0 * PI, cube_area + 10.0 * PI, [14, 22, 12]),
        body(5.0 * PI, 20.0 * PI, [4, 6, 4]),
        body(cube - 5.0 * PI, cube_area + 2.0 * PI, [12, 18, 10]),
        body(5.0 * PI, 20.0 * PI, [4, 6, 4]),
    ];
    assert_told([&pocketed, &tube], told, 1.0, "tube");
}

#[test]
fn a_drum_on_the_mouth_of_an_equal_blind_hole_is_still_refused() {
    let place = At {
        to: &world(),
        unit: 1.0,
    };
    let pocketed = pocketed(place);
    // A tube round the hole that reaches into the cube has its bore on the wall
    // of the hole, with both solids outside it. A plug that reaches into the
    // hole is answered: see `a_plug_sunk_in_a_blind_hole_shuts_a_cavity_in`.
    let tube = {
        let outer = place.drum([4.0, 4.0, 6.0], 3.0, 3.0, 0.3);
        let core = place.drum([4.0, 4.0, 5.0], 2.0, 5.0, 0.3);
        let whole = made(Operation::Subtraction, [&outer, &core]);
        // The foot is cut at a lean inside the hole.
        leaned(&whole, [4.0, 4.0, 7.0], Off::Below)
    };
    for operation in OPERATIONS {
        for pair in [[&pocketed, &tube], [&tube, &pocketed]] {
            let found = go(operation, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{operation:?}: {found:?}");
            };
            let on = matches!(error.fault(), BooleanFault::EdgeOnFace { .. });
            assert!(on, "{operation:?}: {error:?}");
        }
    }
}

// The plug shuts the foot of the pocket in.
#[test]
fn a_plug_sunk_in_a_blind_hole_shuts_a_cavity_in() {
    let place = At {
        to: &world(),
        unit: 1.0,
    };
    let pocketed = pocketed(place);
    let plug = place.drum([4.0, 4.0, 7.0], 2.0, 2.0, 0.3);
    let holed = [512.0 - 3.0 * DISC, 384.0 + 3.0 * DISC];
    let whole = [2.0 * DISC, 4.0 * DISC];
    for (pair, alone) in [([&pocketed, &plug], holed), ([&plug, &pocketed], whole)] {
        let found = go(Operation::Union, pair, 0);
        let Err(RunError::Refused(error)) = found else {
            panic!("{found:?}");
        };
        let shut = matches!(error.fault(), BooleanFault::VoidResult {});
        assert!(shut, "{error:?}");
        let shared = made(Operation::Intersection, pair);
        assert!(shared.shells().is_empty());
        let found = measures(&made(Operation::Subtraction, pair), 600.0);
        for (found, want) in found.into_iter().zip(alone) {
            assert!((found - want).abs() < 1e-6 * want, "{found} not {want}");
        }
    }
}

// The two share the rim only, so a union of them would touch itself there.
#[test]
fn a_drum_on_the_mouth_of_an_equal_blind_hole_only_touches_it() {
    let place = At {
        to: &world(),
        unit: 1.0,
    };
    let pocketed = pocketed(place);
    let plug = place.drum([4.0, 4.0, 8.0], 2.0, 1.0, 0.3);
    let holed = [512.0 - 3.0 * DISC, 384.0 + 3.0 * DISC];
    let short = [DISC, 3.0 * DISC];
    for (pair, alone) in [([&pocketed, &plug], holed), ([&plug, &pocketed], short)] {
        let found = go(Operation::Union, pair, 0);
        let Err(RunError::Refused(error)) = found else {
            panic!("{found:?}");
        };
        let touches = matches!(error.fault(), BooleanFault::NonManifoldResult { .. });
        assert!(touches, "{error:?}");
        let shared = made(Operation::Intersection, pair);
        assert!(shared.shells().is_empty());
        let found = measures(&made(Operation::Subtraction, pair), 600.0);
        for (found, want) in found.into_iter().zip(alone) {
            assert!((found - want).abs() < 1e-6 * want, "{found} not {want}");
        }
    }
}
