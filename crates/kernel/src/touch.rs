//! Faces that touch along a line (docs/plan.md P5-41). Planes and cylinders are
//! judged on their carriers, over the heights of their patches, and only the
//! tolerance of the call counts.

mod contacts;
mod seams;

pub(crate) use contacts::{Touched, contacts, inside};
use geometry::{Cylinder, Plane, Point3, Surface, Vector3};
use numeric::Tolerance;
pub(crate) use seams::{near, over, stood_faces};
use topology::{Body, Face, Handle};

/// The tolerance of a call, and whether straight seams and edges in the band of
/// a touch stand for its line. A tolerance alone says that they do.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rules {
    pub(crate) tolerance: Tolerance,
    pub(crate) lines: bool,
}

impl From<Tolerance> for Rules {
    fn from(tolerance: Tolerance) -> Self {
        Self {
            tolerance,
            lines: true,
        }
    }
}

/// Two faces that touch along a line.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub(crate) struct Touch {
    /// The line, at both ends of the heights that the two share.
    pub(crate) line: [Point3; 2],
    /// Whether each face is outside the solid of the other beside the line.
    pub(crate) outside: [bool; 2],
    /// How far to each side of the line, round the thinner cylinder, the two
    /// stay within the tolerance.
    pub(crate) band: f64,
}

/// Of the tolerance, what a lean may move a gap by between the ways of
/// measuring it, before a touch is not answered.
const LEAN_PARTS: f64 = 64.0;

/// Whether a wall leans so far from a plane, or from another wall, that the
/// radius times the square of the sine of the lean is not under (`<`) a
/// [`LEAN_PARTS`]th of the tolerance. [`touch`] takes the gap of a plane and a
/// wall to the radius, where a leaning rim reaches a little less far, and that
/// of two walls in the cross-section of the wider. Both are off by less than
/// this product.
fn leans_too_far(faces: [Side; 2], tolerance: Tolerance) -> bool {
    let [one, other] = faces.map(|(surface, _)| surface.as_any());
    let walls = [one, other].map(|any| any.downcast_ref::<Cylinder>());
    let radius = walls.iter().flatten().map(|wall| wall.radius());
    let radius = radius.fold(0.0, f64::max);
    let sine = match (
        walls,
        one.downcast_ref::<Plane>(),
        other.downcast_ref::<Plane>(),
    ) {
        ([Some(one), Some(other)], ..) => {
            one.frame().z_axis().cross(other.frame().z_axis()).length()
        }
        ([Some(wall), None], _, Some(plane)) | ([None, Some(wall)], Some(plane), _) => {
            wall.frame().z_axis().dot(plane.frame().z_axis())
        }
        _ => return false,
    };
    radius * sine * sine >= tolerance.linear() / LEAN_PARTS
}

/// A surface, and whether its normal points out of the solid.
pub(crate) type Side<'a> = (&'a dyn Surface, bool);

fn side(body: &Body, face: Handle<Face>) -> Option<Side<'_>> {
    let face = body.faces().get(face).ok()?;
    Some((face.surface(), face.same_sense()))
}

/// The line of two carriers that touch, and the band beside it.
struct Line {
    ends: [Point3; 2],
    band: f64,
}

/// Where the two touch, or `None` if they do not, or if either is neither a
/// plane nor a cylinder. They do if their gap, along one direction, is under
/// the tolerance (`<`) at both ends of the heights that they share.
pub(crate) fn touch(faces: [Side; 2], tolerance: Tolerance) -> Option<Touch> {
    let [one, other] = faces.map(|(surface, _)| surface.as_any());
    let line = match (one.downcast_ref::<Cylinder>(), other.downcast_ref()) {
        (Some(one), Some(other)) => of_walls(one, other, tolerance)?,
        (Some(wall), None) => of_a_wall(other.downcast_ref()?, wall, tolerance)?,
        (None, Some(wall)) => of_a_wall(one.downcast_ref()?, wall, tolerance)?,
        (None, None) => return None,
    };
    let [start, end] = line.ends;
    Some(Touch {
        line: line.ends,
        outside: outside(faces, start + (end - start) * 0.5)?,
        band: line.band,
    })
}

/// The touch with `face` of the first of `faces`, those beside an edge, that
/// touches it.
pub(crate) fn beside(
    body: &Body,
    faces: impl IntoIterator<Item = Handle<Face>>,
    other: &Body,
    face: Handle<Face>,
    tolerance: Tolerance,
) -> Option<Touch> {
    let (surface, same_sense) = side(other, face)?;
    faces.into_iter().find_map(|near| {
        let (near, sense) = side(body, near)?;
        touch([(near, sense), (surface, same_sense)], tolerance)
    })
}

/// A plane and a cylinder that lies along it, by the rule of
/// [`intersect_surfaces`](intersect::intersect_surfaces).
fn of_a_wall(plane: &Plane, wall: &Cylinder, tolerance: Tolerance) -> Option<Line> {
    let (normal, axis) = (plane.frame().z_axis(), wall.frame().z_axis());
    let lean = normal.dot(axis);
    let slope = (normal - axis * lean).length();
    let heights = wall.v_domain();
    let along = slope > lean.abs() && tolerance.is_zero(lean * heights.length());
    if !along {
        return None;
    }
    let from = (wall.frame().origin() - plane.frame().origin()).dot(normal);
    let ends = [heights.start(), heights.end()];
    let middle = from + lean * (ends[0] + heights.length() / 2.0);
    let side = 1.0_f64.copysign(middle);
    let radius = wall.radius();
    let gaps = ends.map(|v| side * (from + lean * v) - radius);
    if !gaps.iter().all(|&gap| tolerance.is_zero(gap)) {
        return None;
    }
    let towards = normal * -side;
    let line =
        [0, 1].map(|i| wall.frame().origin() + axis * ends[i] + towards * (radius + gaps[i] / 2.0));
    let gap = gaps[0].min(gaps[1]);
    let half = (tolerance.linear() - gap) / (2.0 * radius);
    Some(Line {
        ends: line,
        band: arc(radius, half),
    })
}

/// The arc of this radius to the angle whose half has this squared sine.
fn arc(radius: f64, squared_sine: f64) -> f64 {
    radius * 2.0 * squared_sine.min(1.0).sqrt().asin()
}

/// What tells one wall from another, the radius first.
fn key(wall: &Cylinder) -> [f64; 9] {
    let (frame, heights) = (wall.frame(), wall.v_domain());
    let (at, axis) = (frame.origin(), frame.z_axis());
    let radius = wall.radius();
    let (start, end) = (heights.start(), heights.end());
    [radius, at.x, at.y, at.z, axis.x, axis.y, axis.z, start, end]
}

/// Two cylinders with parallel axes, by the rule of
/// [`intersect_surfaces`](intersect::intersect_surfaces), outside each other
/// or one in the other.
fn of_walls(one: &Cylinder, other: &Cylinder, tolerance: Tolerance) -> Option<Line> {
    // The wider first, so that both orders give one answer.
    let swapped = key(one)
        .iter()
        .zip(key(other))
        .map(|(a, b)| a.total_cmp(&b))
        .find(|order| order.is_ne())
        .is_some_and(|order| order.is_lt());
    let (wide, thin) = if swapped { (other, one) } else { (one, other) };
    let (axis, leaning) = (wide.frame().z_axis(), thin.frame().z_axis());
    let (r, s) = (wide.radius(), thin.radius());
    let (heights, others) = (wide.v_domain(), thin.v_domain());
    let sine = axis.cross(leaning).length();
    let lean = axis.dot(leaning);
    let shorter = heights.length().min(others.length());
    if !(sine < lean.abs() && tolerance.is_zero(sine * (shorter + sine * 2.0 * r))) {
        return None;
    }
    let between = thin.frame().origin() - wide.frame().origin();
    let base = between.dot(axis);
    let reach = [others.start(), others.end()].map(|v| base + v * lean);
    let low = heights.start().max(reach[0].min(reach[1]));
    let high = heights.end().min(reach[0].max(reach[1]));
    // Heights that only meet, or miss by under the tolerance, are shared.
    if low - high >= tolerance.linear() {
        return None;
    }
    // From the first axis to the second, in the first's cross-section at `v`.
    let across = |v: f64| {
        let offset = between + leaning * ((v - base) / lean) - axis * v;
        offset - axis * offset.dot(axis)
    };
    let ends = [low, high];
    let middle = across((low + high) / 2.0);
    let towards = middle.normalized().ok()?;
    let apart = middle.length();
    let nested = apart - (r + s) < (r - s) - apart;
    let gaps = ends.map(|v| {
        let along = across(v).dot(towards);
        if nested {
            (r - s) - along
        } else {
            along - (r + s)
        }
    });
    if !gaps.iter().all(|&gap| tolerance.is_zero(gap)) {
        return None;
    }
    // One in the other must not cut deeper to another side.
    let deeper = |v: f64| across(v).length() - (r - s) >= tolerance.linear();
    if nested && (r - s < tolerance.linear() || ends.into_iter().any(deeper)) {
        return None;
    }
    let line = ends.map(|v| {
        let along = across(v).dot(towards);
        let far = if nested { along + s } else { along - s };
        wide.frame().origin() + axis * v + towards * ((r + far) / 2.0)
    });
    let gap = gaps[0].min(gaps[1]);
    let under = tolerance.linear() - gap;
    let half = if nested {
        let apart = r - s - gap;
        under * (2.0 * r - gap - tolerance.linear()) / (4.0 * apart * s)
    } else {
        let apart = r + s + gap;
        under * (2.0 * r + gap + tolerance.linear()) / (4.0 * apart * s)
    };
    Some(Line {
        ends: line,
        band: arc(s, half),
    })
}

/// The unit normal of a face out of its solid, and the curvature across a line
/// of it at `at`, towards the side that it bends to.
fn bend((surface, same_sense): Side, at: Point3) -> Option<(Vector3, Vector3)> {
    let sense = if same_sense { 1.0 } else { -1.0 };
    let any = surface.as_any();
    if let Some(plane) = any.downcast_ref::<Plane>() {
        return Some((plane.frame().z_axis() * sense, Vector3::ZERO));
    }
    let wall = any.downcast_ref::<Cylinder>()?;
    let (frame, offset) = (wall.frame(), at - wall.frame().origin());
    let axis = frame.z_axis();
    let out = (offset - axis * offset.dot(axis)).normalized().ok()?;
    Some((out * sense, out * (-1.0 / wall.radius())))
}

/// Whether each face is outside the other solid: it bends further out of it
/// than the face of that solid does.
fn outside(faces: [Side; 2], at: Point3) -> Option<[bool; 2]> {
    let [(n, k), (m, l)] = [bend(faces[0], at)?, bend(faces[1], at)?];
    Some([k.dot(m) > l.dot(m), l.dot(n) > k.dot(n)])
}

#[cfg(test)]
mod tests;
