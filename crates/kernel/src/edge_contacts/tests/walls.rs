//! When two walls are on one cylinder, and how high a wall goes.

use super::*;
use crate::edge_contacts::walls::{heights_of, span, walls_apart, walls_are_one};
use geometry::{BoundingBox, CurveDerivatives, Ellipse, GeometryError};
use nurbs::{KnotVector, NurbsCurve};
use std::any::Any;
use std::sync::Arc;
use topology::{EdgeGeometry, HalfEdge};

fn wall_at(base: [f64; 3], up: Vector3, radius: f64) -> Cylinder {
    let [x, y, z] = base;
    let place = frame(p(x, y, z), up, v(0.0, 1.0, 0.0));
    let height = ParameterRange::new(0.0, 8.0).unwrap();
    Cylinder::new(
        place,
        radius,
        ParameterRange::FULL_TURN,
        height,
        tolerance(),
    )
    .unwrap()
}

/// A drum of radius `radius` that stands on `base` along `up`.
fn standing(base: [f64; 3], up: Vector3, radius: f64, height: f64) -> Body {
    let [x, y, z] = base;
    let place = frame(p(x, y, z), up, v(0.0, 1.0, 0.0));
    cylinder(radius, height, &place, tolerance()).unwrap().body
}

const UP: Vector3 = Vector3::new(0.0, 0.0, 1.0);

/// The direction that goes `slope` along x for each 1 up.
fn leaning(slope: f64) -> Vector3 {
    v(slope, 0.0, 1.0).normalized().unwrap()
}

/// In both orders, whether the walls of the two are one.
#[track_caller]
fn assert_one(a: &Body, b: &Body, one: bool, note: &str) {
    let (a, b) = pair(a, b);
    let faces = [(&a, wall_of(&a)), (&b, wall_of(&b))];
    for faces in [faces, [faces[1], faces[0]]] {
        let surfaces = faces.map(|(body, face)| body.faces().get(face).unwrap().surface());
        let walls = surfaces.map(|surface| surface.as_any().downcast_ref::<Cylinder>().unwrap());
        let found = walls_are_one(faces, walls, tolerance()).unwrap();
        assert_eq!(found, one, "{note}");
    }
}

#[test]
fn walls_are_apart_by_their_radii_and_their_axes() {
    let one = wall_at([0.0; 3], UP, 2.0);
    for (other, apart) in [
        (wall_at([0.0; 3], UP, 2.0 + T), T),
        (wall_at([0.0; 3], UP, 2.0 - T), T),
        (wall_at([T, 0.0, 0.0], UP, 2.0), T),
        (wall_at([0.0, T, 5.0], UP * -1.0, 2.0), T),
        (wall_at([0.5 * T, 0.0, 0.0], UP, 2.0 + 0.5 * T), T),
        (wall_at([0.0, 0.0, 5.0], UP, 2.0), 0.0),
    ] {
        assert_eq!(walls_apart(&one, &other, [0.0, 4.0]), apart);
        assert_eq!(walls_apart(&other, &one, [0.0, 4.0]), apart);
    }
}

// The second leans by a sine of 0.6 and crosses the first's axis at 2.
#[test]
fn walls_that_lean_are_apart_by_the_farther_end() {
    let one = wall_at([0.0; 3], UP, 2.0);
    let other = wall_at([0.0, 0.0, 2.0], leaning(0.75), 2.0);
    for (heights, apart) in [
        ([0.0, 3.0], 1.2),
        ([1.0, 4.0], 1.2),
        ([0.0, 2.0], 1.2),
        ([2.0, 4.0], 1.2),
    ] {
        let found = walls_apart(&one, &other, heights);
        assert!((found - apart).abs() < 1e-12, "{heights:?}: {found}");
        // Along the other's axis they cross at 0.
        let found = walls_apart(&other, &one, heights.map(|height| height - 2.0));
        assert!((found - apart).abs() < 1e-12, "{heights:?}: {found}");
    }
}

#[test]
fn walls_are_one_only_strictly_under_the_tolerance() {
    let one = standing([0.0; 3], UP, 2.0, 4.0);
    let other = |off: f64, radius: f64| standing([off, 0.0, 1.0], UP, radius, 4.0);
    let wide = 2.0 + T;
    let half = 0.5 * T;
    for (off, radius, held) in [
        (0.0, wide.next_down(), true),
        (0.0, wide, false),
        (0.0, wide.next_up(), false),
        (T.next_down(), 2.0, true),
        (T, 2.0, false),
        (T.next_up(), 2.0, false),
        (half, 2.0 + half, false),
        // One step of a half is lost when the two are added.
        (half.next_down().next_down(), 2.0 + half, true),
        (half, (2.0 + half).next_down(), true),
    ] {
        assert_one(&one, &other(off, radius), held, &format!("{off} {radius}"));
    }
}

// The second drum leans about its own foot at 1, so that at the top of the
// first, 2 above, it is two thirds as far off as at its own.
#[test]
fn walls_are_compared_only_where_both_are() {
    let low = standing([0.0; 3], UP, 2.0, 3.0);
    for (off, held) in [(1.4 * T, true), (1.6 * T, false)] {
        let high = standing([0.0, 0.0, 1.0], leaning(off / 3.0), 2.0, 3.0);
        assert_one(&low, &high, held, &format!("{off}"));
    }
}

// The second drum is on the first's axis at its own top, 3 up, and farthest off
// at its foot, 1 up.
#[test]
fn walls_are_compared_also_at_the_lower_end_of_what_they_share() {
    let low = standing([0.0; 3], UP, 2.0, 3.0);
    for (off, held) in [(0.999 * T, true), (1.001 * T, false)] {
        let high = standing([off, 0.0, 1.0], leaning(-0.5 * off), 2.0, 2.0);
        assert_one(&low, &high, held, &format!("{off}"));
    }
}

// Half way between two of 32 places round the rim, the nearest of them sees
// less than the tolerance of this offset.
#[test]
fn walls_are_measured_also_between_places_on_their_rims() {
    let low = standing([0.0; 3], UP, 2.0, 3.0);
    let (sin, cos) = (std::f64::consts::PI / 32.0).sin_cos();
    for (off, held) in [(0.998 * T, true), (1.002 * T, false)] {
        let high = standing([off * cos, off * sin, 1.0], UP, 2.0, 4.0);
        assert_one(&low, &high, held, &format!("{off}"));
    }
}

#[test]
fn walls_that_share_no_height_are_not_one() {
    let low = standing([0.0; 3], UP, 2.0, 2.0);
    for (foot, held) in [
        (1.0, true),
        (2.0 - 0.5 * T, true),
        (2.0_f64.next_down(), true),
        (2.0, false),
        (3.0, false),
    ] {
        let high = standing([0.0, 0.0, foot], UP, 2.0, 2.0);
        assert_one(&low, &high, held, &format!("{foot}"));
    }
}

#[test]
fn walls_that_leave_a_contact_opposite_ways_are_not_one() {
    let low = standing([0.0; 3], UP, 2.0, 3.0);
    let (a, b) = pair(&low, &standing([0.0, 0.0, 1.0], UP, 2.0, 3.0));
    let faces = [(&a, wall_of(&a)), (&b, wall_of(&b))];
    let ways = [UP, UP * -1.0];
    assert!(!overlapping(faces, ways, p(0.0, 2.0, 1.0), tolerance()).unwrap());
}

/// A drum of radius 2 from 0, cut off where y + z is 4: its wall reaches from 2
/// to 6 high along the cut.
fn cut_at_a_lean() -> Body {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let (normal, along) = (v(0.0, half, half), v(0.0, half, -half));
    let corner = p(-10.0, 0.0, 4.0) - along * 10.0;
    let tool = block([20.0; 3], &frame(corner, normal, EAST), tolerance()).unwrap();
    let place = frame(p(0.0, 0.0, 0.0), UP, EAST);
    let drum = cylinder(2.0, 8.0, &place, tolerance()).unwrap().body;
    let (drum, tool) = pair(&drum, &tool.body);
    let options = crate::BooleanOptions::default().with_tolerance(tolerance());
    crate::boolean(drum, tool, Operation::Subtraction, options)
        .unwrap()
        .into_body()
}

const EAST: Vector3 = Vector3::new(1.0, 0.0, 0.0);

#[track_caller]
fn assert_heights(found: Option<[f64; 2]>, want: [f64; 2]) {
    let [low, high] = found.unwrap();
    assert!(
        (low - want[0]).abs() < 1e-9 && (high - want[1]).abs() < 1e-9,
        "{low} to {high}, not {want:?}"
    );
}

// The seam of the drum is at y = 0, where the cut is 4 high.
#[test]
fn a_wall_cut_at_a_lean_reaches_as_high_as_its_ellipse() {
    let cut = cut_at_a_lean();
    let up = frame(p(0.0, 0.0, 0.0), UP, EAST);
    assert_heights(span(&cut, wall_of(&cut), &up).unwrap(), [0.0, 6.0]);
    let down = frame(p(0.0, 0.0, 1.0), UP * -1.0, EAST);
    assert_heights(span(&cut, wall_of(&cut), &down).unwrap(), [-5.0, 1.0]);
    // The other leans about its foot at 1: 5 above it is the top of the cut.
    for (off, held) in [(0.95 * T, true), (1.05 * T, false)] {
        let other = standing([0.0, 0.0, 1.0], leaning(off / 5.0), 2.0, 9.0);
        assert_one(&cut, &other, held, &format!("{off}"));
    }
}

// On a frame whose y is the axis, the height of a circle is a sine.
#[test]
fn the_heights_of_an_arc_take_in_its_turns_only_where_it_has_them() {
    use std::f64::consts::{FRAC_PI_6, PI, TAU};
    let axis = frame(p(0.0, 0.0, 0.0), UP, EAST);
    let place = frame(p(0.0, 0.0, 1.0), v(0.0, -1.0, 0.0), EAST);
    for (from, to, want) in [
        (0.0, TAU, [-1.0, 3.0]),
        (0.0, PI, [1.0, 3.0]),
        (PI, TAU, [-1.0, 1.0]),
        (-FRAC_PI_6, FRAC_PI_6, [0.0, 2.0]),
        (FRAC_PI_6, 5.0 * FRAC_PI_6, [2.0, 3.0]),
        // Past a whole turn on, and before the start of one.
        (FRAC_PI_6 + TAU, 5.0 * FRAC_PI_6 + TAU, [2.0, 3.0]),
        (7.0 * FRAC_PI_6 - TAU, 11.0 * FRAC_PI_6 - TAU, [-1.0, 0.0]),
    ] {
        let turn = ParameterRange::new(from, to).unwrap();
        let arc = Circle::new(place, 2.0, turn, tolerance()).unwrap();
        assert_heights(heights_of(&arc, &axis).unwrap(), want);
        // Its height is that of the circle, and its other radius counts not.
        let oval = Ellipse::new(place, 5.0, 2.0, turn, tolerance()).unwrap();
        assert_heights(heights_of(&oval, &axis).unwrap(), want);
    }
}

#[test]
fn the_heights_of_a_line_are_those_of_its_ends() {
    let axis = frame(p(0.0, 0.0, 1.0), UP, EAST);
    let line = Line::between(p(2.0, 0.0, 5.0), p(3.0, 0.0, 2.0), tolerance()).unwrap();
    assert_heights(heights_of(&line, &axis).unwrap(), [1.0, 4.0]);
}

// The curve itself rises to 2 only.
#[test]
fn the_heights_of_a_spline_are_those_of_its_control_points() {
    let axis = frame(p(0.0, 0.0, 0.0), UP, EAST);
    let knots = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let points = vec![p(0.0, 0.0, 0.0), p(1.0, 0.0, 4.0), p(2.0, 0.0, 0.0)];
    let bow = NurbsCurve::new(knots, points, vec![1.0; 3]).unwrap();
    assert_heights(heights_of(&bow, &axis).unwrap(), [0.0, 4.0]);
}

/// A curve of the kernel's as a type of the caller's own.
struct Own(Arc<dyn Curve + Send + Sync>);

impl Curve for Own {
    fn domain(&self) -> ParameterRange {
        self.0.domain()
    }

    fn evaluate(&self, u: f64) -> Result<Point3, GeometryError> {
        self.0.evaluate(u)
    }

    fn derivatives(&self, u: f64, order: usize) -> Result<CurveDerivatives, GeometryError> {
        self.0.derivatives(u, order)
    }

    fn bounding_box(&self) -> Result<BoundingBox, GeometryError> {
        self.0.bounding_box()
    }

    fn restricted(
        &self,
        range: ParameterRange,
        tolerance: Tolerance,
    ) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        self.0.restricted(range, tolerance)
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn moved(&self, by: &RigidTransform) -> Result<Arc<dyn Curve + Send + Sync>, GeometryError> {
        self.0.moved(by)
    }
}

// An error here would refuse two walls that are far apart.
#[test]
fn the_heights_of_a_curve_of_the_callers_own_are_not_known() {
    let axis = frame(p(0.0, 0.0, 0.0), UP, EAST);
    let line = Line::between(p(2.0, 0.0, 5.0), p(3.0, 0.0, 2.0), tolerance()).unwrap();
    assert_eq!(heights_of(&Own(Arc::new(line)), &axis).unwrap(), None);
}

/// `body` with the rim at its foot cut in two half way round, the first half on
/// an [`Own`] curve.
fn with_an_own_edge(body: &Body) -> Body {
    let mut body = body.duplicate();
    let (edge, rim) = body
        .edges()
        .iter()
        .find(|(_, edge)| {
            let start = edge.curve().evaluate(edge.curve().domain().start());
            edge.curve().as_any().is::<Circle>() && start.unwrap().z == 1.0
        })
        .unwrap();
    let domain = rim.curve().domain();
    let middle = 0.5 * (domain.start() + domain.end());
    let at = rim.curve().evaluate(middle).unwrap();
    let [first, second] = [(domain.start(), middle), (middle, domain.end())];
    let along = body.halfedges().get(rim.halfedge()).unwrap();
    let against = body.halfedges().get(along.twin()).unwrap();
    let geometry = |(from, to)| {
        let range = ParameterRange::new(from, to).unwrap();
        let pcurve = |side: &HalfEdge| side.pcurve().unwrap().restricted(range).unwrap();
        EdgeGeometry {
            curve: rim.curve().restricted(range, tolerance()).unwrap(),
            along: pcurve(along),
            against: pcurve(against),
        }
    };
    let [mut first, second] = [geometry(first), geometry(second)];
    first.curve = Arc::new(Own(first.curve));
    body.split_edge_make_vertex(edge, at, first, second)
        .unwrap();
    body.validate(tolerance()).unwrap();
    body
}

// Its other edges alone would put it from 1 to 5 high, as if all were known.
#[test]
fn a_wall_with_an_edge_on_a_callers_own_curve_has_no_span_and_is_one_with_none() {
    let axis = frame(p(0.0, 0.0, 0.0), UP, EAST);
    let low = standing([0.0; 3], UP, 2.0, 3.0);
    let high = standing([0.0, 0.0, 1.0], UP, 2.0, 4.0);
    assert_one(&low, &high, true, "whole");
    let own = with_an_own_edge(&high);
    assert_eq!(span(&own, wall_of(&own), &axis).unwrap(), None);
    assert_one(&low, &own, false, "own");
}

/// A drum of radius 2 from `foot`, 3 long along `up`, its seam `seam` radians
/// round from x.
fn seamed(foot: f64, up: Vector3, seam: f64) -> Body {
    let (sin, cos) = seam.sin_cos();
    let toward = v(cos, sin, 0.0);
    let toward = (toward - up * toward.dot(up)).normalized().unwrap();
    let place = frame(p(0.0, 0.0, foot), up, toward);
    cylinder(2.0, 3.0, &place, tolerance()).unwrap().body
}

/// The part of a drum of radius 2 from `foot` between the angles of each of
/// `arcs`, pushed 3 along `up`, closed by a line if the arcs are no whole turn.
fn of_arcs(foot: f64, up: Vector3, arcs: &[[f64; 2]]) -> Body {
    let x = (EAST - up * EAST.dot(up)).normalized().unwrap();
    let place = frame(p(0.0, 0.0, foot), up, x);
    let mut ends = Vec::new();
    let mut curves = Vec::new();
    for &[from, to] in arcs {
        let range = ParameterRange::new(from, to).unwrap();
        let arc = Circle::new(place, 2.0, range, tolerance()).unwrap();
        ends.extend([from, to].map(|t| arc.evaluate(t).unwrap()));
        curves.push(ProfileCurve::Circle(arc));
    }
    if arcs[arcs.len() - 1][1] - arcs[0][0] < std::f64::consts::TAU {
        let back = Line::between(ends[ends.len() - 1], ends[0], tolerance()).unwrap();
        curves.push(ProfileCurve::Line(back));
    }
    let profile = Profile::new(curves, Vec::new(), tolerance().angular(), tolerance()).unwrap();
    let made = crate::extrude_solid(&profile, up * 3.0, tolerance(), IdSource::new()).unwrap();
    pair(made.body(), made.body()).0
}

/// The contacts of two bodies with walls on one another, which no boolean takes
/// yet, judged as [`touching_contacts`] judges them, in both orders.
fn judged_both(a: &Body, b: &Body) -> [Result<Vec<EdgeContact>, NewVertexError>; 2] {
    let (a, b) = pair(a, b);
    [[&a, &b], [&b, &a]].map(|bodies| {
        let [a, b] = bodies;
        let found = labelled_contacts(a, b, tolerance(), |_, _| Ok(()))?;
        Ok(touching_among(bodies, found, tolerance())?.1)
    })
}

/// For each straight contact, whether it is inside a face, and whether the
/// bodies cross there.
#[track_caller]
fn straight(a: &Body, b: &Body) -> [Vec<(bool, bool)>; 2] {
    judged_both(a, b).map(|contacts| {
        let contacts = contacts.unwrap();
        // Rims are arcs all along.
        assert!(contacts.iter().all(|c| c.range.is_none() || c.crosses));
        let mut found: Vec<_> = contacts
            .iter()
            .filter(|c| c.range.is_none())
            .map(|c| {
                let inside = c.of.iter().any(|place| matches!(place, Place::In(_)));
                (inside, c.crosses)
            })
            .collect();
        found.sort_unstable();
        found
    })
}

#[test]
fn a_seam_inside_the_others_wall_parts_nothing() {
    let low = seamed(0.0, UP, 0.0);
    let touched = vec![(true, false); 2];
    assert_eq!(
        straight(&low, &seamed(1.0, UP, 1.0)),
        [touched.clone(), touched]
    );
}

#[test]
fn a_seam_on_a_seam_stays_an_arc() {
    let low = seamed(0.0, UP, 0.0);
    let arc = vec![(false, true)];
    assert_eq!(straight(&low, &seamed(1.0, UP, 0.0)), [arc.clone(), arc]);
}

// Half way between two of 32 places round the rim, the comparison that lists the
// pair sees less than the tolerance of both offsets, and all labels are On.
#[test]
fn a_seam_in_a_listed_wall_that_is_not_one_goes_on_crossing() {
    let low = seamed(0.0, UP, 0.0);
    let (sin, cos) = (std::f64::consts::PI / 32.0).sin_cos();
    let (seam_sin, seam_cos) = 1.0_f64.sin_cos();
    for (off, crosses) in [(0.998 * T, false), (1.002 * T, true)] {
        let foot = p(off * cos, off * sin, 1.0);
        let place = frame(foot, UP, v(seam_cos, seam_sin, 0.0));
        let high = cylinder(2.0, 3.0, &place, tolerance()).unwrap().body;
        let want = vec![(true, crosses); 2];
        assert_eq!(straight(&low, &high), [want.clone(), want], "{off}");
    }
}

// All its labels are on the other too, but the two faces beside it are two.
#[test]
fn an_edge_between_two_faces_of_one_wall_is_an_arc_in_the_others_wall() {
    use std::f64::consts::{PI, TAU};
    let halves = of_arcs(0.0, UP, &[[0.0, PI], [PI, TAU]]);
    let whole = seamed(1.0, UP, 1.0);
    // The other's seam is inside one half, and parts nothing there.
    let want = vec![(true, false), (true, true), (true, true)];
    assert_eq!(straight(&halves, &whole), [want.clone(), want]);
}

// Each drum leans by half a tolerance over its height, far past the angular
// one.
#[test]
fn a_seam_that_leans_on_a_wall_within_the_tolerance_goes_on() {
    let low = seamed(0.0, UP, 0.0);
    let slope = 0.5 * T / 3.0;
    for (up, seam, want) in [
        (leaning(slope), 0.0, vec![(false, true)]),
        (leaning(slope), 1.0, vec![(true, false); 2]),
        (
            v(0.0, slope, 1.0).normalized().unwrap(),
            0.0,
            vec![(false, true)],
        ),
    ] {
        let high = seamed(1.0, up, seam);
        assert_eq!(straight(&low, &high), [want.clone(), want], "{up:?} {seam}");
    }
}

// A side of the half drum is between its wall and a flat face, and is no seam.
#[test]
fn the_side_of_a_leaning_part_of_a_drum_is_still_on_a_face() {
    let low = seamed(0.0, UP, 0.0);
    let half = [[1.0, 1.0 + std::f64::consts::PI]];
    for found in judged_both(&low, &of_arcs(1.0, UP, &half)) {
        assert!(found.is_ok(), "{found:?}");
    }
    let leans = of_arcs(1.0, leaning(0.5 * T / 3.0), &half);
    for found in judged_both(&low, &leans) {
        assert!(
            matches!(
                found,
                Err(NewVertexError::Fault(BooleanFault::EdgeOnFace { .. }))
            ),
            "{found:?}"
        );
    }
}
