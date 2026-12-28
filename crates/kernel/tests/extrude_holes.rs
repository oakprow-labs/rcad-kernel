//! Extruded profiles with holes (P4-23): a tunnel for each hole, its volume and
//! area against closed forms, and which entity comes from which edge of a hole.

use crate::extrude::{
    arc, assert_volume, at, check_sheet, check_solid, counts, cylinders, edge_id, edges_in_turn,
    edges_round, face, line, parabola, placed, polygon, sheet, solid, up, vectors,
};
use crate::round_trip::round_trip;
use construct::{Profile, ProfileCurve, ProfileEdge};
use geometry::{Cylinder, Plane, RigidTransform, Vector3};
use numeric::Tolerance;
use nurbs::{NurbsCurve, NurbsSurface};
use rcad_kernel::{LayeredBody, LayeredRole};
use std::collections::BTreeSet;
use std::f64::consts::{FRAC_PI_4, PI, TAU};
use test_bodies::placements::Placements;
use topology::{Body, LoopBoundary, Measure, MeasureOptions, StableId};

/// A loop, with its area and length worked by hand.
#[derive(Clone)]
pub struct Bound {
    pub curves: Vec<ProfileCurve>,
    area: f64,
    /// `None` if it has no closed form.
    length: Option<f64>,
}

/// An outline with holes in it.
pub struct Plate {
    name: &'static str,
    outer: Bound,
    holes: Vec<Bound>,
}

impl Plate {
    fn area(&self) -> f64 {
        let holes = self.holes.iter().map(|hole| hole.area);
        self.outer.area - holes.sum::<f64>()
    }

    /// Of every loop together.
    fn length(&self) -> Option<f64> {
        let loops = std::iter::once(&self.outer).chain(&self.holes);
        loops.map(|bound| bound.length).sum()
    }

    fn profile(&self) -> Profile {
        let outer = self.outer.curves.clone();
        let holes = self.holes.iter().map(|hole| hole.curves.clone());
        with_holes(outer, holes.collect())
    }

    /// Turned and moved.
    fn placed(&self, to: &RigidTransform) -> Profile {
        let moved = |bound: &Bound| bound.curves.iter().map(|curve| placed(curve, to)).collect();
        with_holes(moved(&self.outer), self.holes.iter().map(moved).collect())
    }
}

pub fn with_holes(outer: Vec<ProfileCurve>, holes: Vec<Vec<ProfileCurve>>) -> Profile {
    let tolerance = Tolerance::default();
    Profile::new(outer, holes, tolerance.angular(), tolerance).unwrap()
}

/// 12 by 8, from (-6, -4).
pub fn plate() -> Bound {
    Bound {
        curves: polygon(&[at(-6.0, -4.0), at(6.0, -4.0), at(6.0, 4.0), at(-6.0, 4.0)]),
        area: 96.0,
        length: Some(40.0),
    }
}

fn round_plate() -> Bound {
    Bound {
        curves: vec![ProfileCurve::Circle(arc(at(0.0, 0.0), 6.0, 0.0, TAU))],
        area: 36.0 * PI,
        length: Some(12.0 * PI),
    }
}

/// One closed curve, so its wall has a seam.
pub fn round(x: f64, y: f64, radius: f64) -> Bound {
    Bound {
        curves: vec![ProfileCurve::Circle(arc(at(x, y), radius, 0.0, TAU))],
        area: PI * radius * radius,
        length: Some(TAU * radius),
    }
}

/// The same circle as one closed spline.
fn round_spline(x: f64, y: f64, radius: f64) -> Bound {
    let circle = arc(at(x, y), radius, 0.0, TAU);
    let curves = vec![ProfileCurve::Spline(
        NurbsCurve::from_circle(&circle).unwrap(),
    )];
    Bound {
        curves,
        ..round(x, y, radius)
    }
}

/// Radii 1.5 and 1, as one closed spline.
fn ellipse(x: f64, y: f64) -> Bound {
    let circle = NurbsCurve::from_circle(&arc(at(0.0, 0.0), 1.0, 0.0, TAU)).unwrap();
    let points = circle.control_points().iter();
    let points = points.map(|p| at(x + 1.5 * p.x, y + p.y)).collect();
    let curve = NurbsCurve::new(circle.knots().clone(), points, circle.weights().to_vec());
    Bound {
        curves: vec![ProfileCurve::Spline(curve.unwrap())],
        area: 1.5 * PI,
        length: None,
    }
}

/// Two quarters of circles of radius 2, on a chord along x.
fn lens(x: f64, y: f64) -> Bound {
    let half = 2.0 * FRAC_PI_4.sin();
    let below = arc(at(x, y + half), 2.0, 5.0 * FRAC_PI_4, 7.0 * FRAC_PI_4);
    let above = arc(at(x, y - half), 2.0, FRAC_PI_4, 3.0 * FRAC_PI_4);
    Bound {
        curves: vec![ProfileCurve::Circle(below), ProfileCurve::Circle(above)],
        area: 2.0 * PI - 4.0,
        length: Some(2.0 * PI),
    }
}

/// A line 2 mm long under a parabola 1.5 mm high.
pub fn arch(x: f64, y: f64) -> Bound {
    let root = 40.0_f64.sqrt();
    Bound {
        curves: vec![
            line(at(x, y), at(x + 2.0, y)),
            parabola([at(x + 2.0, y), at(x + 1.0, y + 3.0), at(x, y)]),
        ],
        area: 2.0,
        length: Some(2.0 + root / 2.0 + ((6.0 + root) / 2.0).ln() / 3.0),
    }
}

/// Sides of 1.5, 2 and 2.5, given clockwise.
pub fn triangle(x: f64, y: f64) -> Bound {
    Bound {
        curves: polygon(&[at(x, y), at(x, y + 1.5), at(x + 2.0, y)]),
        area: 1.5,
        length: Some(6.0),
    }
}

fn plates() -> Vec<Plate> {
    let plate = |name, outer, holes: &[Bound]| Plate {
        name,
        outer,
        holes: holes.to_vec(),
    };
    let square = self::plate;
    vec![
        plate("round", square(), &[round(1.0, 0.5, 2.0)]),
        plate(
            "two round",
            square(),
            &[round(-3.0, 0.0, 1.0), round(2.0, 1.0, 2.0)],
        ),
        plate("tube", round_plate(), &[round(0.0, 0.0, 3.0)]),
        plate("two arcs", square(), &[lens(0.0, 0.0)]),
        plate("line and parabola", square(), &[arch(-1.0, -1.0)]),
        plate("triangle", square(), &[triangle(1.0, 1.0)]),
        plate("circle spline", square(), &[round_spline(-2.0, 0.0, 1.5)]),
        plate("ellipse", round_plate(), &[ellipse(0.5, -1.0)]),
        plate(
            "triangle and round",
            square(),
            &[triangle(-4.0, 0.0), round(2.0, 0.0, 1.0)],
        ),
        plate(
            "round, ellipse and arch",
            round_plate(),
            &[round(-3.0, 0.0, 1.0), ellipse(0.0, 3.0), arch(1.0, -2.0)],
        ),
    ]
}

/// From the counts alone, by the Euler-Poincaré formula
/// `V - E + F - (L - F) = 2 (S - G)`.
pub fn genus(body: &Body) -> usize {
    let [v, e, f, l, s] = counts(body);
    let twice = (2 * s + e + l) - (v + 2 * f);
    assert_eq!(twice % 2, 0);
    twice / 2
}

pub fn assert_measured(measured: Measure, exact: f64, what: &str) {
    let (value, error) = (measured.value(), measured.error());
    let off = (value - exact).abs();
    assert!(
        off <= error + 1e-14 * exact,
        "{what}: {value} is {off:e} from {exact}, over {error:e}"
    );
    assert!(error <= 1e-6, "{what}: {error:e}");
}

/// The edges of each loop of `role`'s cap: the outer one first.
fn cap_loops(built: &LayeredBody, role: LayeredRole) -> Vec<BTreeSet<StableId>> {
    let body = built.body();
    let cap = body.faces().get(face(built, role, None)).unwrap();
    let bounds = std::iter::once(cap.outer_loop()).chain(cap.inner_loops().iter().copied());
    let edges = |bound| {
        let LoopBoundary::HalfEdges(first) = body.loops().get(bound).unwrap().boundary() else {
            panic!("a loop without edges");
        };
        let (mut at, mut edges) = (first, BTreeSet::new());
        loop {
            let halfedge = body.halfedges().get(at).unwrap();
            edges.insert(body.edges().id(halfedge.edge()).unwrap());
            at = halfedge.next();
            if at == first {
                return edges;
            }
        }
    };
    bounds.map(edges).collect()
}

/// Which edges of the report each loop of the profile has.
fn loop_ranges(profile: &Profile) -> Vec<std::ops::Range<usize>> {
    let loops = std::iter::once(profile.outer()).chain(profile.holes());
    let mut first = 0;
    loops
        .map(|bound| {
            let range = first..first + bound.edges().len();
            first = range.end;
            range
        })
        .collect()
}

/// Every hole is a tunnel, and has a loop of its own in each cap.
fn check_tunnels(profile: &Profile, built: &LayeredBody, what: &str) {
    assert_eq!(genus(built.body()), profile.holes().len(), "{what}");
    for (ring, role) in [LayeredRole::StartCap, LayeredRole::EndCap]
        .into_iter()
        .enumerate()
    {
        let edge = |i| edge_id(built, LayeredRole::RingEdge { ring }, i);
        let expected = loop_ranges(profile).into_iter();
        let expected: Vec<BTreeSet<_>> = expected.map(|range| range.map(edge).collect()).collect();
        assert_eq!(cap_loops(built, role), expected, "{what} {role:?}");
    }
}

/// `check_solid` has the counts, the report, the places, the normals, `validate`
/// and `validate_geometry`.
#[test]
fn every_plate_goes_every_way_as_a_solid() {
    for plate in plates() {
        let profile = plate.profile();
        for vector in vectors() {
            let what = format!("{} {vector:?}", plate.name);
            let built = check_solid(&profile, vector, &what);
            check_tunnels(&profile, &built, &what);
            let volume = plate.area() * vector.z.abs();
            assert_volume(&built, volume, &what);
            let measured = built.body().volume(&MeasureOptions::default()).unwrap();
            assert_measured(measured, volume, &what);
        }
    }
}

/// Each loop of the profile gives an open shell, in the order of the profile.
#[test]
fn every_plate_goes_every_way_as_a_sheet() {
    for plate in plates() {
        let profile = plate.profile();
        for vector in vectors() {
            let what = format!("{} {vector:?}", plate.name);
            let built = check_sheet(&profile, vector, &what);
            let body = built.body();
            let shells = body.shells().iter().map(|(_, shell)| {
                let faces = shell.faces().iter();
                faces.copied().collect::<Vec<_>>()
            });
            let side = |i| face(&built, LayeredRole::Side { layer: 0 }, Some(i));
            let ranges = loop_ranges(&profile).into_iter();
            for (faces, range) in shells.zip(ranges) {
                assert_eq!(faces.len(), range.len(), "{what}");
                assert!(range.map(side).all(|f| faces.contains(&f)), "{what}");
            }
        }
    }
}

/// Pushed along the normal, a solid's area is that of its caps and walls, and a
/// sheet's that of the walls.
#[test]
fn areas_of_straight_plates() {
    let mut measured = 0;
    for plate in plates() {
        let Some(length) = plate.length() else {
            continue;
        };
        let profile = plate.profile();
        for vector in [up(5.0), up(-0.25)] {
            let (walls, what) = (length * vector.z.abs(), plate.name);
            let options = MeasureOptions::default();
            let solid = check_solid(&profile, vector, what);
            let area = solid.body().area(&options).unwrap();
            assert_measured(area, 2.0 * plate.area() + walls, what);
            let sheet = check_sheet(&profile, vector, what);
            assert_measured(sheet.body().area(&options).unwrap(), walls, what);
            measured += 1;
        }
    }
    assert_eq!(measured, 16);
}

/// At an angle each flat wall is a parallelogram.
#[test]
fn the_area_of_a_leaning_plate_with_flat_walls() {
    let plate = Plate {
        name: "leaning",
        outer: plate(),
        holes: vec![triangle(-4.0, 0.0), triangle(1.0, -2.0)],
    };
    let profile = plate.profile();
    let across = [
        Vector3::new(12.0, 0.0, 0.0),
        Vector3::new(0.0, 8.0, 0.0),
        Vector3::new(0.0, 1.5, 0.0),
        Vector3::new(2.0, -1.5, 0.0),
        Vector3::new(2.0, 0.0, 0.0),
    ];
    for vector in vectors() {
        // Two walls of each: opposite ones of the plate, or one of each hole.
        let walls = across.map(|across| 2.0 * across.cross(vector).length());
        let area = 2.0 * plate.area() + walls.iter().sum::<f64>();
        let built = check_solid(&profile, vector, plate.name);
        let measured = built.body().area(&MeasureOptions::default()).unwrap();
        assert_measured(measured, area, &format!("{vector:?}"));
    }
}

/// A plate with a row of `k` holes, for `k` from none to eight.
#[test]
fn the_genus_is_the_number_of_holes() {
    for k in 0..=8 {
        let hole = |i: u32| {
            let x = 3.0 * f64::from(i);
            if i % 3 == 2 {
                triangle(x - 1.0, -0.5)
            } else {
                round(x, 0.0, 1.0)
            }
        };
        let corners = [at(-2.0, -2.0), at(28.0, -2.0), at(28.0, 2.0), at(-2.0, 2.0)];
        let plate = Plate {
            name: "row",
            outer: Bound {
                curves: polygon(&corners),
                area: 120.0,
                length: Some(68.0),
            },
            holes: (0..k).map(hole).collect(),
        };
        let profile = plate.profile();
        for vector in [up(2.0), up(-2.0)] {
            let what = format!("{k} holes {vector:?}");
            let built = check_solid(&profile, vector, &what);
            assert_eq!(genus(built.body()), k as usize);
            check_tunnels(&profile, &built, &what);
            assert_volume(&built, 2.0 * plate.area(), &what);
            check_sheet(&profile, vector, &what);
        }
    }
}

/// The normal of a cylinder points away from its axis, which on a hole's wall is
/// into the solid. The wall of a round outline faces out.
#[test]
fn the_wall_of_a_round_hole_is_a_cylinder_that_faces_its_axis() {
    let holes = vec![
        round(-3.0, 0.0, 1.0).curves,
        triangle(-1.0, -4.0).curves,
        round(3.0, 1.0, 2.0).curves,
    ];
    let profile = with_holes(round_plate().curves, holes);
    for vector in [up(5.0), up(-5.0)] {
        for built in [
            check_solid(&profile, vector, "round holes"),
            check_sheet(&profile, vector, "round holes"),
        ] {
            assert_eq!(cylinders(built.body()).len(), 3);
            for (i, centre, radius) in [
                (0, at(0.0, 0.0), 6.0),
                (1, at(-3.0, 0.0), 1.0),
                (5, at(3.0, 1.0), 2.0),
            ] {
                let side = face(&built, LayeredRole::Side { layer: 0 }, Some(i));
                let side = built.body().faces().get(side).unwrap();
                let cylinder = side.surface().as_any().downcast_ref::<Cylinder>().unwrap();
                assert_eq!(side.same_sense(), i == 0, "{i} {vector:?}");
                assert_eq!(cylinder.radius(), radius);
                assert_eq!(cylinder.frame().origin(), centre);
                assert_eq!(cylinder.frame().z_axis().cross(up(1.0)), Vector3::ZERO);
            }
        }
    }
}

/// One closed edge at each end and a seam, on a cylinder or, at an angle, on a
/// spline.
#[test]
fn a_hole_of_one_closed_curve_has_a_seam() {
    let profile = with_holes(plate().curves, vec![round(1.0, 0.5, 2.0).curves]);
    for (vector, on_cylinder) in [(up(5.0), true), (up(-5.0), true), (vectors()[2], false)] {
        let built = check_solid(&profile, vector, "seam");
        let body = built.body();
        let wall = face(&built, LayeredRole::Side { layer: 0 }, Some(4));
        assert_eq!(edges_round(body, wall).len(), 3);
        let seam = edge_id(&built, LayeredRole::Upright { layer: 0 }, 4);
        let halfedges = body.halfedges().iter();
        let on_wall = halfedges.filter(|(_, h)| {
            let bound = h.parent_loop().unwrap();
            body.loops().get(bound).unwrap().face() == wall && body.edges().id(h.edge()) == Ok(seam)
        });
        assert_eq!(on_wall.count(), 2);
        let surface = body.faces().get(wall).unwrap().surface().as_any();
        assert_eq!(surface.is::<Cylinder>(), on_cylinder);
        assert_eq!(surface.is::<NurbsSurface>(), !on_cylinder);
    }
}

/// The profile turns each hole clockwise, whichever way it was given. The report
/// goes by the profile's edges, and the caller's order of the holes is kept.
#[test]
fn holes_given_either_way_round() {
    let corners = [at(1.0, 1.0), at(3.0, 1.0), at(1.0, 2.5)];
    let mut back = corners;
    back.reverse();
    for (first, second) in [(corners, back), (back, corners)] {
        let second = second.map(|p| p + Vector3::new(-5.0, -2.0, 0.0));
        let profile = with_holes(plate().curves, vec![polygon(&first), polygon(&second)]);
        let [one, two] = profile.holes() else {
            panic!("two holes");
        };
        assert_ne!(one.reversed(), two.reversed());
        for vector in vectors() {
            let built = check_solid(&profile, vector, "either way");
            assert_volume(&built, 93.0 * vector.z.abs(), "either way");
            check_sheet(&profile, vector, "either way");
        }
    }
}

/// The tunnel is made after everything that the outline alone gives, so it changes
/// no ID and no entry of that.
#[test]
fn the_entries_of_the_outer_loop_do_not_depend_on_the_holes() {
    let without = with_holes(plate().curves, Vec::new());
    let with = with_holes(plate().curves, vec![round(1.0, 0.5, 2.0).curves]);
    for vector in vectors() {
        let [without, with] =
            [&without, &with].map(|profile| check_solid(profile, vector, "outer"));
        for (entity, entry) in without.report().entries() {
            assert_eq!(with.report().entry(entity), Some(entry), "{entity:?}");
        }
    }
}

/// Straight down, and up at an angle. The independent measure that the round trip
/// uses is slow on the walls of a leaning spline.
#[test]
fn every_plate_is_saved_and_loaded() {
    for plate in plates() {
        let profile = plate.profile();
        for vector in [vectors()[1], vectors()[2]] {
            let loaded = round_trip(solid(&profile, vector).body(), Tolerance::default());
            assert_eq!(genus(&loaded), profile.holes().len(), "{}", plate.name);
            let loaded = round_trip(sheet(&profile, vector).body(), Tolerance::default());
            assert_eq!(loaded.shells().len(), 1 + profile.holes().len());
        }
    }
}

/// Up to 90 mm from the origin, turned any way, and up to 1 km, where a
/// coordinate is good to about 1e-10 mm.
#[test]
fn plates_turned_any_way_and_far_away() {
    let fine = Tolerance::new(1e-9, 1e-11).unwrap();
    let mut turned_over = [0, 0];
    for (seed, reach, tolerance, near) in [
        (31, 10.0, fine, true),
        (32, 100.0, Tolerance::default(), false),
    ] {
        let mut places = Placements::new(seed, reach, tolerance).unwrap();
        for plate in plates() {
            let to = RigidTransform::new(places.general());
            let profile = plate.placed(&to);
            let normal = to.apply_vector(up(1.0)).unwrap();
            turned_over[usize::from(normal.dot(profile.frame().z_axis()) < 0.0)] += 1;
            for vector in &vectors()[..4] {
                let along = to.apply_vector(*vector).unwrap();
                let what = format!("{} {vector:?} at {to:?}", plate.name);
                let built = check_solid(&profile, along, &what);
                check_tunnels(&profile, &built, &what);
                if near {
                    assert_volume(&built, plate.area() * vector.z.abs(), &what);
                }
                check_sheet(&profile, along, &what);
            }
        }
    }
    assert!(turned_over.iter().all(|&count| count > 0));
}

/// The kinds of the walls follow the types of the curves, as for the outer loop.
#[test]
fn each_wall_has_the_surface_of_its_curve() {
    let holes = [lens(-3.0, 0.0), arch(0.0, 0.0), round_spline(4.0, 0.0, 1.0)];
    let holes = holes.map(|hole| hole.curves).to_vec();
    let profile = with_holes(plate().curves, holes);
    let built = check_solid(&profile, up(5.0), "walls");
    for (i, (edge, _)) in edges_in_turn(&profile).into_iter().enumerate() {
        let side = face(&built, LayeredRole::Side { layer: 0 }, Some(i));
        let surface = built.body().faces().get(side).unwrap().surface().as_any();
        match edge {
            ProfileEdge::Line { .. } => assert!(surface.is::<Plane>()),
            ProfileEdge::Circle { .. } => assert!(surface.is::<Cylinder>()),
            ProfileEdge::Spline { .. } => assert!(surface.is::<NurbsSurface>()),
        }
    }
}
