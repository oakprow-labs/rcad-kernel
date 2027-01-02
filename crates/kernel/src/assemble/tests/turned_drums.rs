//! Walls of one cylinder with both solids on one side, as drums that overlap,
//! through `run`, with the volumes, areas and counts worked out by hand.

use super::drums_on_planes::{Told, assert_told, body};
use super::history::{history, tally};
use super::stacked_drums::leaning;
use super::touching_edges::go;
use super::*;
use crate::boolean::run::RunError;
use crate::test_lean::{Off, cut_at_a_lean};
use crate::{BooleanFault, Entry};
use construct::{Profile, ProfileCurve};
use geometry::{Circle, Curve, Line, ParameterRange};
use std::f64::consts::{FRAC_PI_2, PI};

/// The seam of the first drum.
const SEAM: f64 = 0.3;

/// The seam of the second in line with that of the first, and turned from it.
const SEAMS: [(f64, bool); 2] = [(SEAM, true), (SEAM + 1.0, false)];

/// `body` with its part beyond a leaning plane cut off. The plane goes through
/// the height `height` on the axis of `body`, which is along z through `x` and
/// `y`, and rises by a quarter along x.
pub(super) fn leaned(body: &Body, [x, y, height]: [f64; 3], off: Off) -> Body {
    let at = frame(&world(), [x, y, height], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    cut_at_a_lean(body, &at, 0.25, off, 16.0, tolerance())
}

/// A drum of radius 2 on the z axis from `low`, its top cut at a lean through
/// the height `top`.
pub(super) fn slanted(low: f64, top: f64, seam: f64) -> Body {
    let whole = drum(&world(), [0.0, 0.0, low], [2.0, top - low + 2.0], seam).body;
    leaned(&whole, [0.0, 0.0, top], Off::Above)
}

/// A drum of radius 2 on the z axis of `to`, from `low` to `high`.
fn upright(to: &Frame, [low, high]: [f64; 2], seam: f64) -> Body {
    drum(to, [0.0, 0.0, low], [2.0, high - low], seam).body
}

/// A drum of `height` and radius 2: its volume, area and counts.
fn whole(height: f64, counts: [usize; 3]) -> Told {
    body(4.0 * PI * height, 4.0 * PI * height + 8.0 * PI, counts)
}

/// The part of a turn of `turn` radians from `from` of a drum of radius 2 from
/// 0 to 3.
fn sector(from: f64, turn: f64) -> Body {
    let place = frame(&world(), [0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let span = ParameterRange::new(from, from + turn).unwrap();
    let arc = Circle::new(place, 2.0, span, tolerance()).unwrap();
    let [start, end] = [span.start(), span.end()].map(|t| arc.evaluate(t).unwrap());
    let line = |a, b| ProfileCurve::Line(Line::between(a, b, tolerance()).unwrap());
    let curves = vec![
        ProfileCurve::Circle(arc),
        line(end, place.origin()),
        line(place.origin(), start),
    ];
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let up = place.z_axis() * 3.0;
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    made.body().duplicate()
}

/// One call, against the volume, area and counts of `want`.
#[track_caller]
fn assert_call(operation: Operation, pair: [&Body; 2], want: Told, what: &str) {
    let result = go(operation, pair, 0).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let made = result.body();
    let Some((volume, area, n, lumps)) = want else {
        assert!(made.shells().is_empty(), "{what}");
        return;
    };
    assert_eq!(made.shells().len(), lumps, "{what}");
    assert_eq!(Some(counts(made)[..3].try_into().unwrap()), n, "{what}");
    for (found, want) in measures(made, 600.0).into_iter().zip([volume, area]) {
        assert!((found - want).abs() < 1e-6 * want, "{what}: {found} {want}");
    }
}

#[test]
fn drums_that_overlap_are_joined() {
    let places = near(1.0);
    for (to, (seam, in_line)) in [&places[0], &places[1]]
        .into_iter()
        .flat_map(|to| SEAMS.map(|seam| (to, seam)))
    {
        let low = upright(to, [0.0, 3.0], SEAM);
        let high = upright(to, [1.0, 5.0], seam);
        let pick = |line, turned| if in_line { line } else { turned };
        let less = pick([2, 3, 3], [3, 4, 3]);
        let told = [
            whole(5.0, pick([4, 7, 5], [6, 9, 5])),
            whole(2.0, pick([2, 3, 3], [4, 5, 3])),
            whole(1.0, less),
            whole(2.0, less),
        ];
        assert_told([&low, &high], told, 1.0, &format!("in line {in_line}"));
    }
}

#[test]
fn a_short_drum_inside_a_long_one_splits_it_in_two() {
    let long = upright(&world(), [0.0, 5.0], SEAM);
    let short = upright(&world(), [1.0, 3.0], SEAM + 1.0);
    // Two drums of heights 1 and 2.
    let rest = Some((12.0 * PI, 28.0 * PI, Some([6, 8, 6]), 2));
    let told = [whole(5.0, [6, 9, 5]), whole(2.0, [4, 5, 3]), rest, None];
    assert_told([&long, &short], told, 1.0, "inside");
}

#[test]
fn drums_flush_at_an_end_are_joined() {
    for (seam, in_line) in SEAMS {
        let short = upright(&world(), [0.0, 3.0], SEAM);
        let long = upright(&world(), [0.0, 5.0], seam);
        let pick = |line, turned| if in_line { line } else { turned };
        let told = [
            whole(5.0, pick([3, 5, 4], [5, 7, 4])),
            whole(3.0, pick([2, 3, 3], [4, 5, 3])),
            None,
            whole(2.0, pick([2, 3, 3], [3, 4, 3])),
        ];
        assert_told([&short, &long], told, 1.0, &format!("in line {in_line}"));
    }
}

#[test]
fn a_drum_with_its_copy_is_one_drum() {
    for (seam, in_line) in SEAMS {
        let one = upright(&world(), [0.0, 3.0], SEAM);
        let copy = upright(&world(), [0.0, 3.0], seam);
        let counts = if in_line { [2, 3, 3] } else { [4, 5, 3] };
        let both = whole(3.0, counts);
        let told = [both, both, None, None];
        assert_told([&one, &copy], told, 1.0, &format!("in line {in_line}"));
    }
}

#[test]
fn half_drums_a_quarter_turn_apart_share_a_quarter() {
    let [one, two] = [sector(0.0, PI), sector(FRAC_PI_2, PI)];
    let part =
        |quarters: f64, counts| body(3.0 * PI * quarters, 5.0 * PI * quarters + 12.0, counts);
    let told = [
        part(3.0, [10, 19, 11]),
        part(1.0, [6, 9, 5]),
        part(1.0, [6, 9, 5]),
        part(1.0, [6, 9, 5]),
    ];
    assert_told([&one, &two], told, 1.0, "halves");
}

// Which operand the counts follow is the one whose walls are kept: they depend
// on the order where the seam of the drum is not on a side of the wedge.
#[test]
fn a_quarter_wedge_in_a_drum_is_taken_for_every_seam() {
    let wedge = sector(0.0, FRAC_PI_2);
    let quarter = |counts| body(3.0 * PI, 5.0 * PI + 12.0, counts);
    let rest = |counts| body(9.0 * PI, 15.0 * PI + 12.0, counts);
    // The seam outside the wedge, inside it and on its side: the union, the
    // intersection and the drum less the wedge, then the union and the
    // intersection with the wedge first.
    for (seam, drum_first, wedge_first) in [
        (
            4.0,
            [[8, 13, 7], [6, 9, 5], [8, 12, 6]],
            [[8, 13, 7], [6, 9, 5]],
        ),
        (
            1.0,
            [[8, 13, 7], [8, 12, 6], [6, 9, 5]],
            [[8, 12, 6], [8, 11, 5]],
        ),
        (
            FRAC_PI_2,
            [[6, 10, 6], [6, 9, 5], [6, 9, 5]],
            [[6, 10, 6], [6, 9, 5]],
        ),
    ] {
        let drum = upright(&world(), [0.0, 3.0], seam);
        let what = format!("seam {seam}");
        let [union, shared, less] = drum_first;
        let pair = [&drum, &wedge];
        assert_call(Operation::Union, pair, whole(3.0, union), &what);
        assert_call(Operation::Intersection, pair, quarter(shared), &what);
        assert_call(Operation::Subtraction, pair, rest(less), &what);
        let [union, shared] = wedge_first;
        let pair = [&wedge, &drum];
        assert_call(Operation::Union, pair, whole(3.0, union), &what);
        assert_call(Operation::Intersection, pair, quarter(shared), &what);
        assert_call(Operation::Subtraction, pair, None, &what);
    }
}

#[test]
fn a_wedge_cut_from_a_drum_is_put_back() {
    let drum = upright(&world(), [0.0, 3.0], 4.0);
    let wedge = sector(0.0, FRAC_PI_2);
    let cut = go(Operation::Subtraction, [&drum, &wedge], 0).unwrap();
    let joined = go(Operation::Union, [cut.body(), &wedge], 0).unwrap();
    assert_measured(joined.body(), [12.0 * PI, 20.0 * PI]);
}

#[track_caller]
fn assert_measured(body: &Body, want: [f64; 2]) {
    for (found, want) in measures(body, 600.0).into_iter().zip(want) {
        assert!((found - want).abs() < 1e-6 * want, "{found} {want}");
    }
}

/// A drum of radius `radius` over the heights [low, high], with a bore of 2.
fn ring(radius: f64, [low, high]: [f64; 2], seam: f64) -> Body {
    let outer = drum(&world(), [0.0, 0.0, low], [radius, high - low], seam).body;
    let tool = upright(&world(), [low - 1.0, high + 1.0], seam);
    let made = go(Operation::Subtraction, [&outer, &tool], 0).unwrap();
    made.body().duplicate()
}

#[test]
fn rings_of_one_bore_that_overlap_are_joined() {
    let narrow = ring(3.0, [0.0, 2.0], SEAM);
    let wide = ring(4.0, [1.0, 3.0], SEAM + 1.0);
    for pair in [[&narrow, &wide], [&wide, &narrow]] {
        let want = body(29.0 * PI, 58.0 * PI, [10, 15, 8]);
        assert_call(Operation::Union, pair, want, "rings");
    }
}

#[test]
fn a_drum_over_the_joint_of_two_is_joined_to_them() {
    let low = upright(&world(), [0.0, 3.0], SEAM);
    let high = upright(&world(), [3.0, 5.0], SEAM + 2.0);
    let stack = go(Operation::Union, [&low, &high], 0).unwrap();
    let over = upright(&world(), [1.0, 4.0], SEAM + 1.0);
    let pair = [stack.body(), &over];
    assert_call(Operation::Union, pair, whole(5.0, [9, 13, 6]), "joint");
}

// The wall that both have is merged, what each has past it is a piece of it and
// the two caps at the ends are kept.
#[test]
fn the_history_of_turned_drums_that_overlap_merges_the_shared_wall() {
    let low = upright(&world(), [0.0, 3.0], SEAM);
    let high = upright(&world(), [1.0, 5.0], SEAM + 1.0);
    for pair in [[&low, &high], [&high, &low]] {
        let case = Case::build(on_one_source(pair, 0), None).unwrap();
        let [_, _, faces] = tally(&history(&case, Operation::Union).1);
        // Kept, pieces, merged, made and removed.
        assert_eq!(faces, [2, 2, 1, 0, 2]);
    }
}

/// The one straight edge of a drum.
fn seam_of(body: &Body) -> EntityRef {
    let mut lines = body.edges().iter().filter(|(_, edge)| {
        let curve = edge.curve().as_any();
        curve.is::<Line>()
    });
    let (handle, _) = lines.next().unwrap();
    assert!(lines.next().is_none());
    EntityRef::edge(body.edges().id(handle).unwrap())
}

// The second drum's seam is not drawn on the part of the first's wall. What it
// has outside that wall is a piece of it, and it is removed only if it has
// nothing there.
#[test]
fn the_seam_of_the_second_drum_is_a_piece_outside_the_shared_wall() {
    let low = upright(&world(), [0.0, 3.0], SEAM);
    let high = upright(&world(), [1.0, 5.0], SEAM + 1.0);
    let short = upright(&world(), [1.0, 2.0], SEAM + 1.0);
    for (pair, outside) in [
        ([&low, &high], Some([3.0, 5.0])),
        ([&high, &low], Some([0.0, 1.0])),
        ([&low, &short], None),
    ] {
        let case = Case::build(on_one_source(pair, 0), None).unwrap();
        let seam = seam_of(&case.bodies[1]);
        let (made, report) = history(&case, Operation::Union);
        let pieces: Vec<_> = report
            .entries()
            .filter(|(_, entry)| **entry == Entry::Piece(seam))
            .map(|(entity, _)| heights(&made.body, entity))
            .collect();
        assert_eq!(pieces, Vec::from_iter(outside), "{outside:?}");
        let removed = report.removed().any(|entity| entity == seam);
        assert_eq!(removed, outside.is_none(), "{outside:?}");
    }
}

/// The heights of the ends of an edge, the lower first.
fn heights(body: &Body, entity: EntityRef) -> [f64; 2] {
    let edge = body.edges().handle(entity.id).unwrap();
    let edge = body.edges().get(edge).unwrap();
    let curve = edge.curve();
    let range = curve.domain();
    let mut found = [range.start(), range.end()].map(|t| curve.evaluate(t).unwrap().z);
    found.sort_by(f64::total_cmp);
    found
}

#[test]
fn the_history_of_a_drum_with_its_copy_is_all_merged() {
    let one = upright(&world(), [0.0, 3.0], SEAM);
    let case = Case::build(on_one_source([&one, &one], 0), None).unwrap();
    for [kept, pieces, _, made, removed] in tally(&history(&case, Operation::Union).1) {
        assert_eq!([kept, pieces, made, removed], [0; 4]);
    }
}

#[test]
fn a_copy_tilted_by_less_than_the_tolerance_is_joined() {
    let one = upright(&world(), [0.0, 3.0], 0.0);
    for seam in [0.0, 1.0] {
        let copy = leaning([2.0, 3.0], seam, [0.5 * T / 3.0, 0.7]);
        for pair in [[&one, &copy], [&copy, &one]] {
            let union = go(Operation::Union, pair, 0);
            let union = union.unwrap_or_else(|e| panic!("{seam}: {e:?}"));
            let found = measures(union.body(), 600.0)[0];
            assert!((found - 12.0 * PI).abs() < 20.0 * PI * T, "{seam}: {found}");
        }
    }
}

// Walls are one strictly under the tolerance apart. At it, and just over, a
// body that is given keeps both radii.
#[test]
fn walls_under_the_tolerance_apart_overlap_and_at_it_keep_both_radii() {
    let low = upright(&world(), [0.0, 3.0], SEAM);
    for (off, one) in [(63.0 / 64.0, true), (1.0, false), (65.0 / 64.0, false)] {
        let radius = 2.0 + off * T;
        let high = drum(&world(), [0.0, 0.0, 1.0], [radius, 4.0], SEAM + 1.0).body;
        // Of one cylinder, or the wider drum with what the other has below it.
        let want = if one {
            20.0 * PI
        } else {
            4.0 * PI * (radius * radius + 1.0)
        };
        match go(Operation::Union, [&low, &high], 0) {
            Ok(made) => {
                let volume = measures(made.body(), 600.0)[0];
                assert!((volume - want).abs() < 30.0 * PI * T, "{off}: {volume}");
            }
            Err(error) => assert!(!one, "{off}: {error:?}"),
        }
    }
}

#[test]
fn drums_with_a_slanted_end_in_the_shared_wall_are_still_refused() {
    let low = upright(&world(), [0.0, 3.0], SEAM);
    let high = slanted(1.0, 2.0, SEAM + 1.0);
    for operation in OPERATIONS {
        for pair in [[&low, &high], [&high, &low]] {
            let found = go(operation, pair, 0);
            let Err(RunError::Refused(error)) = found else {
                panic!("{operation:?}: {found:?}");
            };
            let on = matches!(error.fault(), BooleanFault::EdgeOnFace { .. });
            assert!(on, "{operation:?}: {error:?}");
        }
    }
}
