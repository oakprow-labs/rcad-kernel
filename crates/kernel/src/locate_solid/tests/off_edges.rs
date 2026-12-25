//! Solids whose p-curves are off their edges by less than the tolerance, which
//! `check_operands` accepts. The faces are those that the edges bound.

use super::bodies::world;
use super::*;
use geometry::{Circle, Line, Line2};
use topology::EdgeGeometry;

const RADIUS: f64 = 12.7;
const HEIGHT: f64 = 8.0;

/// A cylinder whose bottom cap has a p-curve `off` inside its edge.
fn shrunk_cylinder(off: f64, stored: Option<f64>) -> Body {
    let tol = tolerance();
    let turn = ParameterRange::FULL_TURN;
    let range = |a: f64, b: f64| ParameterRange::new(a, b).unwrap();
    let flat = |z: f64| {
        let frame = shifted(&world(), [0.0, 0.0, z]);
        let side = range(-2.0 * RADIUS, 2.0 * RADIUS);
        Arc::new(Plane::new(frame, side, side, tol).unwrap())
    };
    let straight = |from: Point2, velocity: Vector2, domain: ParameterRange| {
        Arc::new(Line2::new(from, velocity, domain).unwrap())
    };
    let origin = Point2::new(0.0, 0.0);
    let round = |radius: f64| {
        let along = Vector2::new(radius, 0.0);
        let way = Winding::CounterClockwise;
        Arc::new(Circle2::new(origin, along, way, turn).unwrap())
    };
    let rim = |z: f64, side_at: f64, cap: f64, on_side_first: bool| {
        let curve = Circle::new(shifted(&world(), [0.0, 0.0, z]), RADIUS, turn, tol).unwrap();
        let side = straight(Point2::new(0.0, side_at), Vector2::new(1.0, 0.0), turn);
        let cap = round(cap);
        let (along, against): (Arc<dyn geometry::Curve2 + Send + Sync>, _) = if on_side_first {
            (side, cap as Arc<dyn geometry::Curve2 + Send + Sync>)
        } else {
            (cap, side as Arc<dyn geometry::Curve2 + Send + Sync>)
        };
        EdgeGeometry {
            curve: Arc::new(curve),
            along,
            against,
        }
    };
    let (low, high) = (p(RADIUS, 0.0, 0.0), p(RADIUS, 0.0, HEIGHT));
    let seam = Line::between(low, high, tol).unwrap();
    let up = |u: f64| straight(Point2::new(u, 0.0), Vector2::new(0.0, 1.0), seam.domain());
    let upright = EdgeGeometry {
        curve: Arc::new(seam),
        along: up(TAU),
        against: up(0.0),
    };
    let side =
        geometry::Cylinder::new(world(), RADIUS, turn, range(0.0, HEIGHT + 1.0), tol).unwrap();
    let geometry = crate::LayeredGeometry::solid(
        crate::LayeredRing::new(vec![low], vec![rim(0.0, 0.0, RADIUS - off, true)]),
        crate::LayeredSurface::new(flat(0.0), false),
        crate::LayeredSides::new(
            vec![upright],
            vec![crate::LayeredSurface::new(Arc::new(side), true)],
        ),
        crate::LayeredRing::new(vec![high], vec![rim(HEIGHT, HEIGHT, RADIUS, false)]),
        crate::LayeredSurface::new(flat(HEIGHT), true),
    );
    let made = crate::build_layered(geometry, IdSource::new()).unwrap();
    let mut body = made.into_parts().0;
    if stored.is_some() {
        let foot = |edge: &Edge| edge.curve().bounding_box().unwrap().max().z < 1.0;
        let edge = body.edges().iter().find(|(_, e)| foot(e)).unwrap().0;
        body.set_edge_tolerance(edge, stored).unwrap();
    }
    body.validate_geometry(tol).unwrap();
    body
}

/// Points of the bottom cap between 1.02 and 1.4 times the reach of its edge
/// inside it, near where the first ray from 4 mm up the other way crosses.
fn beside_the_rim(reach: f64) -> impl Iterator<Item = Point3> {
    let [x, y, _] = DIRECTIONS[0];
    let toward = y.atan2(x) + TAU / 4.0 - 0.3;
    (0..5).flat_map(move |i| {
        (-4..=4).map(move |k| {
            let from_axis = RADIUS - (1.02 + 0.095 * f64::from(i)) * reach;
            let angle = toward + 0.001 * f64::from(k);
            p(from_axis * angle.cos(), from_axis * angle.sin(), 0.0)
        })
    })
}

const OFFSETS: [(f64, Option<f64>); 5] = [
    (0.6 * T, None),
    (0.95 * T, None),
    (0.999_999 * T, None),
    (7.95 * T, Some(8.0 * T)),
    (0.0, Some(8.0 * T)),
];

#[test]
fn a_ray_crosses_a_face_up_to_its_edge_wherever_the_p_curve_is() {
    let [x, y, z] = DIRECTIONS[0];
    let along = Vector3::new(x, y, z).normalized().unwrap();
    for (off, stored) in OFFSETS {
        let body = shrunk_cylinder(off, stored);
        for on in beside_the_rim(stored.unwrap_or(T)) {
            let start = on - along * 4.0;
            let found = place(&body, start);
            assert_eq!(found, PointInSolid::Inside, "{off:e}: {start:?}");
        }
    }
}

#[test]
fn a_point_of_a_face_is_on_it_wherever_the_p_curve_is() {
    for (off, stored) in OFFSETS {
        let body = shrunk_cylinder(off, stored);
        for on in beside_the_rim(stored.unwrap_or(T)) {
            let found = place(&body, on);
            assert!(
                matches!(found, PointInSolid::OnFace(_)),
                "{off:e}: {on:?} {found:?}"
            );
        }
    }
}

/// A square block, `8 x 8 x 8`, whose two edges at the origin stop 0.7
/// tolerances short of it, and whose bottom p-curves are moved inwards by as
/// much again: the step between them cuts the corner off.
fn cut_corner() -> Body {
    let tol = tolerance();
    let gap = 0.7 * T;
    let corners = [(0.0, 0.0), (8.0, 0.0), (8.0, 8.0), (0.0, 8.0)];
    let level = |z: f64| corners.map(|(x, y)| p(x, y, z));
    let plane = |origin: Point3, normal: Vector3, x: Vector3| {
        let frame = Frame::new(origin, normal, x, tol).unwrap();
        let side = ParameterRange::new(-20.0, 20.0).unwrap();
        Plane::new(frame, side, side, tol).unwrap()
    };
    let up = Vector3::new(0.0, 0.0, 1.0);
    let right = Vector3::new(1.0, 0.0, 0.0);
    let base = plane(p(0.0, 0.0, 0.0), up, right);
    let top = plane(p(0.0, 0.0, 8.0), up, right);
    let sides: Vec<Plane> = (0..4)
        .map(|i| {
            let (from, to) = (level(0.0)[i], level(0.0)[(i + 1) % 4]);
            let along = (to - from).normalized().unwrap();
            plane(from, along.cross(up), along)
        })
        .collect();
    let on = |plane: &Plane, from: Point3, to: Point3, shift: Vector2| {
        let at = |q: Point3| {
            let frame = plane.frame();
            let d = q - frame.origin();
            Point2::new(d.dot(frame.x_axis()), d.dot(frame.y_axis()))
        };
        let length = (to - from).length();
        let (a, b) = (at(from), at(to));
        let velocity = Vector2::new((b.u - a.u) / length, (b.v - a.v) / length);
        let start = Point2::new(a.u + shift.u, a.v + shift.v);
        let domain = ParameterRange::new(0.0, length).unwrap();
        Arc::new(Line2::new(start, velocity, domain).unwrap())
    };
    let still = Vector2::new(0.0, 0.0);
    let ring = |z: f64, cap: &Plane, foot: bool| -> Vec<EdgeGeometry> {
        (0..4)
            .map(|i| {
                let points = level(z);
                let (mut from, mut to) = (points[i], points[(i + 1) % 4]);
                let mut shift = still;
                if foot && i == 0 {
                    from = from + right * gap;
                }
                if foot && i == 3 {
                    to = to + Vector3::new(0.0, gap, 0.0);
                }
                if foot && (i == 0 || i == 3) {
                    shift = Vector2::new(gap, gap);
                }
                let side = on(&sides[i], from, to, still);
                let cap = on(cap, from, to, shift);
                let curve = Arc::new(Line::between(from, to, tol).unwrap());
                let (along, against) = if foot { (side, cap) } else { (cap, side) };
                EdgeGeometry {
                    curve,
                    along,
                    against,
                }
            })
            .collect()
    };
    let uprights = (0..4)
        .map(|i| {
            let (from, to) = (level(0.0)[i], level(8.0)[i]);
            EdgeGeometry {
                curve: Arc::new(Line::between(from, to, tol).unwrap()),
                along: on(&sides[(i + 3) % 4], from, to, still),
                against: on(&sides[i], from, to, still),
            }
        })
        .collect();
    let surfaces = sides
        .iter()
        .map(|side| crate::LayeredSurface::new(Arc::new(*side), true))
        .collect();
    let geometry = crate::LayeredGeometry::solid(
        crate::LayeredRing::new(level(0.0).to_vec(), ring(0.0, &base, true)),
        crate::LayeredSurface::new(Arc::new(base), false),
        crate::LayeredSides::new(uprights, surfaces),
        crate::LayeredRing::new(level(8.0).to_vec(), ring(8.0, &top, false)),
        crate::LayeredSurface::new(Arc::new(top), true),
    );
    let made = crate::build_layered(geometry, IdSource::new()).unwrap();
    let body = made.into_parts().0;
    body.validate_geometry(tol).unwrap();
    body
}

#[test]
fn a_corner_that_the_step_between_two_p_curves_cuts_off_is_in_doubt() {
    let body = cut_corner();
    let solid = Solid::new(&body, tolerance()).unwrap().unwrap();
    let above = p(1.02 * T, 1.02 * T, 0.9 * T);
    let down = Vector3::new(0.02, 0.03, -1.0);
    assert_ne!(
        solid.cast(above, down).unwrap(),
        Some(PointInSolid::Outside)
    );
    let found = locate_in_solid(&body, above, tolerance());
    assert_ne!(found, Ok(PointInSolid::Outside));
    let on = locate_in_solid(&body, p(1.02 * T, 1.02 * T, 0.0), tolerance());
    assert!(
        matches!(
            on,
            Ok(PointInSolid::OnFace(_)) | Err(PointInSolidError::BudgetExceeded)
        ),
        "{on:?}"
    );
}
