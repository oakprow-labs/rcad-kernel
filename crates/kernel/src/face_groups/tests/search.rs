//! The search for a point well inside one face, on plates whose top is drawn by
//! hand.

use super::*;
use crate::face_groups::inside::Outline;
use crate::split_faces::{SplitFaces, TouchedStretch};
use geometry::{Circle, Cylinder, ParameterRange, Plane, Surface};
use std::sync::Arc;
use topology::Edge;

/// The (u, v) of a point on a plane or a cylinder, from its frame.
pub(super) fn place_of(surface: &(dyn Surface + Send + Sync), at: Point3) -> (f64, f64) {
    let any = surface.as_any();
    if let Some(plane) = any.downcast_ref::<Plane>() {
        let frame = plane.frame();
        let from = at - frame.origin();
        return (from.dot(frame.x_axis()), from.dot(frame.y_axis()));
    }
    let frame = any.downcast_ref::<Cylinder>().unwrap().frame();
    let from = at - frame.origin();
    let angle = from.dot(frame.y_axis()).atan2(from.dot(frame.x_axis()));
    let start = surface.u_domain().start();
    let u = start + (angle - start).rem_euclid(TAU);
    (u, from.dot(frame.z_axis()))
}

fn face_through(body: &Body, at: Point3) -> Handle<Face> {
    let mut faces = body.faces().iter().map(|(face, _)| face);
    faces.find(|&face| is_on(body, face, at)).unwrap()
}

fn find(body: &Body, face: Handle<Face>, from: Option<Point3>) -> Option<Point3> {
    let outline = Outline::of(body, face, tolerance()).unwrap();
    outline.find(from).unwrap()
}

/// The top of a box of `width` by 8 from the origin.
fn strip(width: f64) -> (Body, Handle<Face>) {
    let body = boxed(&world(), [0.0; 3], [width, 8.0, 8.0]).body;
    let top = face_through(&body, p([0.5 * width, 4.0, 8.0]));
    (body, top)
}

#[test]
fn a_point_is_well_inside_from_sixteen_tolerances_on() {
    let edge = 32.0 * T;
    for (width, held) in [
        (edge, true),
        (edge.next_up(), true),
        (edge.next_down(), false),
        (0.5 * edge, false),
        (2.0 * edge, true),
    ] {
        let (body, top) = strip(width);
        let found = find(&body, top, None);
        let middle = p([0.5 * width, 4.0, 8.0]);
        assert_eq!(found, held.then_some(middle), "{width}");
        if let Some(first) = found {
            let second = find(&body, top, found).unwrap();
            assert_eq!((second.x, second.z), (0.5 * width, 8.0));
            assert!((second.y - first.y).abs() >= 16.0 * T);
        }
    }
}

#[test]
fn a_loose_edge_or_vertex_is_kept_away_from_in_proportion() {
    let (mut body, top) = strip(96.0 * T);
    let edges: Vec<Handle<Edge>> = body.edges().iter().map(|(edge, _)| edge).collect();
    for (stored, held) in [
        (3.0 * T, true),
        ((3.0 * T).next_up(), false),
        ((3.0 * T).next_down(), true),
        // Less than the tolerance of the session counts as that.
        (0.5 * T, true),
    ] {
        for &edge in &edges {
            body.set_edge_tolerance(edge, Some(stored)).unwrap();
        }
        assert_eq!(find(&body, top, None).is_some(), held, "{stored}");
    }
    // The middle of a square of 40 tolerances is 28 from its corners.
    let mut body = boxed(&world(), [0.0; 3], [40.0 * T, 40.0 * T, 8.0]).body;
    let top = face_through(&body, p([20.0 * T, 20.0 * T, 8.0]));
    assert!(find(&body, top, None).is_some());
    let corners: Vec<_> = body.vertices().iter().map(|(corner, _)| corner).collect();
    for corner in corners {
        body.set_vertex_tolerance(corner, Some(2.0 * T)).unwrap();
    }
    assert_eq!(find(&body, top, None), None);
}

// The point across from the seam is a diameter away from it.
#[test]
fn a_wall_is_measured_in_space() {
    for (radius, height, held) in [
        (4.0, 32.0 * T, true),
        (4.0, (32.0 * T).next_down(), false),
        (7.99 * T, 8.0, false),
        (8.01 * T, 8.0, true),
        (0.01, 8.0, true),
        (900.0, 8.0, true),
    ] {
        let body = drum(&world(), [0.0; 3], [radius, height], 1.0).body;
        let mut faces = body.faces().iter();
        let wall = faces.find(|(_, face)| face.surface().as_any().is::<Cylinder>());
        let wall = wall.unwrap().0;
        let found = find(&body, wall, None);
        assert_eq!(found.is_some(), held, "{radius} {height}");
        if let Some(found) = found {
            assert!(is_on(&body, wall, found));
            assert!(to_boundary(&body, wall, found) >= 16.0 * T * (1.0 - 1e-9));
        }
    }
}

// A strip of 32 tolerances is well inside on its middle line only.
#[test]
fn a_place_that_is_touched_is_kept_away_from_like_a_vertex() {
    let least = 16.0 * T;
    for (width, stored, far, held) in [
        (1.0, None, least, true),
        (1.0, None, least.next_up(), true),
        (1.0, None, least.next_down(), false),
        (1.0, None, 0.0, false),
        // A loose vertex is kept away from in proportion.
        (1.0, Some(2.0 * T), 2.0 * least, true),
        (1.0, Some(2.0 * T), (2.0 * least).next_down(), false),
        (1.0, Some(0.5 * T), least, true),
    ] {
        let (body, top) = strip(32.0 * T * width);
        let middle = p([least * width, 4.0, 8.0]);
        let touch = p([middle.x - far, middle.y, middle.z]);
        let mut outline = Outline::of(&body, top, tolerance()).unwrap();
        outline.keep_off(touch, stored).unwrap();
        let found = outline.find(None).unwrap().unwrap();
        assert_eq!(found == middle, held, "{far} {stored:?}");
        let reach = stored.map_or(T, |stored| stored.max(T));
        assert!((found - touch).length() >= 16.0 * reach, "{found:?}");
        assert_eq!(found.z, 8.0);
    }
}

// The curve runs beside a strip that is well inside on its middle line only.
#[test]
fn a_touched_curve_is_kept_off_in_proportion_to_the_tolerance_stored() {
    let least = 16.0 * T;
    for (stored, far, held) in [
        (None, 1.01 * least, true),
        (None, 0.99 * least, false),
        (Some(2.0 * T), 2.02 * least, true),
        (Some(2.0 * T), 1.98 * least, false),
    ] {
        let (body, top) = strip(32.0 * T);
        let face = body.faces().id(top).unwrap();
        let x = least - far;
        let line = Line::between(p([x, 0.0, 8.0]), p([x, 8.0, 8.0]), tolerance()).unwrap();
        let stretch = TouchedStretch {
            face,
            ends: [p([x, 0.0, 8.0]), p([x, 8.0, 8.0])],
            curve: Some(Arc::new(line)),
            tolerance: stored,
        };
        let split = SplitFaces {
            body: body.duplicate(),
            vertices: Vec::new(),
            arcs: Vec::new(),
            faces: [face].into(),
            touches: Vec::new(),
            stretches: vec![stretch],
            labels: Vec::new(),
            overlaps: Default::default(),
        };
        let pieces = Pieces::of(&split).unwrap();
        let top = face_through(&split.body, p([least, 4.0, 8.0]));
        let found = pieces.two_inside(&[top], (&[], &split.stretches), tolerance());
        assert_eq!(found.is_ok(), held, "{far} {stored:?}");
    }
}

fn polygon(corners: &[[f64; 2]]) -> Vec<ProfileCurve> {
    let at = |i: usize| {
        let [x, y] = corners[i % corners.len()];
        p([x, y, 0.0])
    };
    (0..corners.len())
        .map(|i| Line::between(at(i), at(i + 1), tolerance()).unwrap())
        .map(ProfileCurve::Line)
        .collect()
}

fn round([x, y]: [f64; 2], radius: f64) -> Vec<ProfileCurve> {
    let place = frame(&world(), [x, y, 0.0], UP, RIGHT);
    let turn = ParameterRange::FULL_TURN;
    let circle = Circle::new(place, radius, turn, tolerance()).unwrap();
    vec![ProfileCurve::Circle(circle)]
}

/// The top of a plate with this outline and these holes, 1 mm thick, that has
/// `[x, y]` in it.
fn top(
    outline: Vec<ProfileCurve>,
    holes: Vec<Vec<ProfileCurve>>,
    [x, y]: [f64; 2],
) -> (Body, Handle<Face>) {
    let profile = Profile::new(outline, holes, tolerance().angular(), tolerance()).unwrap();
    let up = Vector3::new(0.0, 0.0, 1.0);
    let made = crate::extrude_solid(&profile, up, tolerance(), IdSource::new()).unwrap();
    let body = made.body().duplicate();
    let face = face_through(&body, p([x, y, 1.0]));
    (body, face)
}

/// The greatest distance from the boundary, and from `other`, that a point of
/// a fine grid over the face has.
fn best(body: &Body, face: Handle<Face>, other: Option<Point3>) -> f64 {
    let far = |at: &Point3| {
        let from = other.map_or(f64::INFINITY, |other| (*at - other).length());
        from.min(to_boundary(body, face, *at))
    };
    let all = samples(body, face, 24);
    all.iter().map(far).fold(0.0, f64::max)
}

#[test]
fn both_points_of_a_face_are_at_least_half_as_far_in_as_any() {
    let square = || polygon(&[[0.0, 0.0], [8.0, 0.0], [8.0, 8.0], [0.0, 8.0]]);
    let bent = [
        [0.0, 0.0],
        [8.0, 0.0],
        [8.0, 1.0],
        [1.0, 1.0],
        [1.0, 8.0],
        [0.0, 8.0],
    ];
    let wedge = [[0.0, 0.0], [8.0, 0.0], [0.0, 8.0]];
    let kite = [[0.0, 0.0], [1.0, 0.25], [8.0, 8.0], [0.25, 1.0]];
    let grid = |i: u32| 1.5 + 2.5 * f64::from(i);
    let nine = (0..9).map(|i| round([grid(i % 3), grid(i / 3)], 1.0));
    for (body, face) in [
        top(square(), vec![], [1.0, 1.0]),
        top(polygon(&bent), vec![], [0.5, 0.5]),
        top(polygon(&wedge), vec![], [1.0, 1.0]),
        top(polygon(&kite), vec![], [1.0, 1.0]),
        top(square(), vec![round([4.0, 4.0], 3.75)], [0.25, 0.25]),
        top(square(), nine.collect(), [0.25, 0.25]),
        top(
            round([0.0, 0.0], 5.0),
            vec![round([0.5, 0.0], 4.0)],
            [-4.0, 0.0],
        ),
    ] {
        let first = find(&body, face, None).unwrap();
        assert!(is_on(&body, face, first));
        let deep = to_boundary(&body, face, first);
        assert!(deep >= 0.499 * best(&body, face, None), "{deep}");
        let second = find(&body, face, Some(first)).unwrap();
        assert!(is_on(&body, face, second));
        let deep = to_boundary(&body, face, second).min((second - first).length());
        assert!(deep >= 0.499 * best(&body, face, Some(first)), "{deep}");
    }
}

/// A strip `width` wide and `length` long, up at a slope of 3 to 4.
fn slanted(length: f64, width: f64) -> (Body, Handle<Face>) {
    let along = [0.8 * length, 0.6 * length];
    let across = [-0.6 * width, 0.8 * width];
    let far = [along[0] + across[0], along[1] + across[1]];
    let middle = far.map(|x| 0.5 * x);
    let corners = [[0.0, 0.0], along, far, across];
    top(polygon(&corners), vec![], middle)
}

#[test]
fn a_thin_strip_across_the_grid_is_found_from_a_little_over_the_least_width() {
    for (width, held) in [
        (30.0, false),
        (31.9, false),
        (34.0, true),
        (40.0, true),
        (100.0, true),
    ] {
        let (body, face) = slanted(20.0, width * T);
        let found = find(&body, face, None);
        assert_eq!(found.is_some(), held, "{width}");
        if let Some(found) = found {
            assert!(is_on(&body, face, found));
            assert!(to_boundary(&body, face, found) >= 16.0 * T);
            assert!(find(&body, face, Some(found)).is_some());
        }
    }
}

/// The corners of the outline of these squares, anticlockwise. `None` if it is not
/// one loop, or touches itself.
fn outline_of(cells: &[[bool; 6]; 6]) -> Option<Vec<[f64; 2]>> {
    let holds = |x: i32, y: i32| {
        let inside = (0..6).contains(&x) && (0..6).contains(&y);
        inside && cells[x as usize][y as usize]
    };
    // The sides, each with its square on the left, by where they start.
    let mut sides = std::collections::BTreeMap::new();
    for x in 0..6 {
        for y in 0..6 {
            for (beside, from, to) in [
                ([x, y - 1], [x, y], [x + 1, y]),
                ([x + 1, y], [x + 1, y], [x + 1, y + 1]),
                ([x, y + 1], [x + 1, y + 1], [x, y + 1]),
                ([x - 1, y], [x, y + 1], [x, y]),
            ] {
                let is_side = holds(x, y) && !holds(beside[0], beside[1]);
                // Two squares that share a corner only.
                if is_side && sides.insert(from, to).is_some() {
                    return None;
                }
            }
        }
    }
    let (&first, _) = sides.first_key_value()?;
    let (mut found, mut at) = (Vec::new(), first);
    while let Some(next) = sides.remove(&at) {
        found.push(at);
        at = next;
    }
    let straight = |a: [i32; 2], b: [i32; 2], c: [i32; 2]| {
        (b[0] - a[0]) * (c[1] - b[1]) == (b[1] - a[1]) * (c[0] - b[0])
    };
    let n = found.len();
    let corners =
        (0..n).filter(|&i| !straight(found[(i + n - 1) % n], found[i], found[(i + 1) % n]));
    // Of uneven widths, so that few middles are on a line.
    let place = |k: i32| [0.0, 0.3, 1.7, 2.1, 4.4, 5.0, 8.0][k as usize];
    let corners = corners.map(|i| found[i].map(place)).collect();
    sides.is_empty().then_some(corners)
}

#[test]
fn points_in_random_outlines_are_at_least_half_as_far_in_as_any() {
    let mut rng = Rng::new(5);
    let mut tried = 0;
    while tried < 60 {
        let mut cells = [[false; 6]; 6];
        for cell in cells.iter_mut().flatten() {
            *cell = rng.below(10) < 7;
        }
        let Some(corners) = outline_of(&cells) else {
            continue;
        };
        tried += 1;
        let on = corners[0].map(|x| x + 0.1);
        let (body, face) = top(polygon(&corners), vec![], on);
        let first = find(&body, face, None).unwrap();
        assert!(is_on(&body, face, first));
        let deep = to_boundary(&body, face, first);
        assert!(deep >= 0.499 * best(&body, face, None), "{deep}");
    }
}

#[test]
fn a_vertex_alone_inside_a_face_is_kept_away_from() {
    let (mut body, top) = strip(8.0);
    let middle = find(&body, top, None).unwrap();
    assert_eq!(middle, p([4.0, 4.0, 8.0]));
    let first = loops(&body, top)[0][0];
    let face = body.faces().get(top).unwrap().surface();
    let start = body.halfedges().get(first).unwrap().origin();
    let start = body.vertices().get(start).unwrap().position();
    let line = Line::between(start, middle, tolerance()).unwrap();
    let path = geometry::closed_form_pcurve(&line, face, tolerance()).unwrap();
    let shapes = topology::EdgeGeometry {
        curve: Arc::new(line),
        along: path.clone(),
        against: path,
    };
    let at = topology::Corner::Before(first);
    let made = body.make_edge_vertex(at, middle, shapes).unwrap();
    body.kill_edge_make_hole(made).unwrap();
    assert_eq!(body.faces().get(top).unwrap().inner_loops().len(), 1);
    let found = find(&body, top, None).unwrap();
    assert!((found - middle).length() >= 1.0, "{found:?}");
}

#[test]
fn points_among_random_holes_are_at_least_half_as_far_in_as_any() {
    let mut rng = Rng::new(11);
    for _ in 0..40 {
        let width = 4.0 + 12.0 * rng.unit();
        let mut holes: Vec<([f64; 2], f64)> = Vec::new();
        for _ in 0..60 {
            let radius = 0.2 + 1.6 * rng.unit();
            let mut within = |size: f64| radius + 0.1 + (size - 2.0 * radius - 0.2) * rng.unit();
            let at = [within(width), within(8.0)];
            let apart = |&([x, y], other): &([f64; 2], f64)| {
                (x - at[0]).hypot(y - at[1]) > radius + other + 0.1
            };
            if holes.iter().all(apart) {
                holes.push((at, radius));
            }
        }
        let outline = polygon(&[[0.0, 0.0], [width, 0.0], [width, 8.0], [0.0, 8.0]]);
        let holes = holes.into_iter().map(|(at, radius)| round(at, radius));
        let (body, face) = top(outline, holes.collect(), [0.05, 0.05]);
        let first = find(&body, face, None).unwrap();
        assert!(is_on(&body, face, first));
        let deep = to_boundary(&body, face, first);
        assert!(deep >= 0.499 * best(&body, face, None), "{deep}");
    }
}

/// A strip 0.2 high that goes up to `[1300, 1500]` and down to `[4000, 0]`, all
/// times `scale`.
fn up_and_down(scale: f64) -> (Body, Handle<Face>) {
    let ways = [[0.0, 0.0], [1300.0, 1500.0], [4000.0, 0.0]].map(|at| at.map(|x| x * scale));
    let raised = |[x, y]: [f64; 2]| [x, y + 0.2];
    let back = [ways[2], ways[1], ways[0]].map(raised);
    let corners = [ways, back].concat();
    let middle = [650.0 * scale, 750.0 * scale + 0.1];
    top(polygon(&corners), vec![], middle)
}

// The search looks at a limited number of places. This strip is over 100
// tolerances wide.
#[test]
fn a_very_long_strip_across_the_grid_is_given_up() {
    let (body, face) = up_and_down(0.1);
    let found = find(&body, face, None).unwrap();
    assert!(is_on(&body, face, found));
    let (body, face) = up_and_down(1.0);
    assert_eq!(find(&body, face, None), None);
}

// The strip is well inside on its middle line only, which the stretch is on as
// far as y = 2: the line beyond its end is not kept off.
#[test]
fn a_stretch_that_is_touched_is_kept_off_only_between_its_ends() {
    let (body, top) = strip(32.0 * T);
    let middle = 16.0 * T;
    let ends = [p([middle, 0.0, 8.0]), p([middle, 2.0, 8.0])];
    for ends in [ends, [ends[1], ends[0]]] {
        let mut outline = Outline::of(&body, top, tolerance()).unwrap();
        outline.keep_off_stretch(ends, None).unwrap();
        let found = outline.find(None).unwrap().unwrap();
        assert_eq!(found.x, middle);
        assert!(found.y >= 2.0 + 16.0 * T, "{found:?}");
    }
}
