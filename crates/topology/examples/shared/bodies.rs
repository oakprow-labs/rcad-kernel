//! Small bodies built with the Euler operators. The box and the cylinder are
//! from the `test-bodies` crate; the sheet is a two-sided square with its back
//! face removed, and the two-sided square is kept for what still reads it.
//!
//! Shared by the `make_bodies` example, which writes them as JSON, and by
//! `tests/examples.rs`, which checks that they still give the checked-in
//! fixtures.

use geometry::{Frame, Line, Line2, ParameterRange, Plane, Point2, Point3, Vector2, Vector3};
use numeric::Tolerance;
use rcad_topology::{Body, BodyKind, Corner, EdgeGeometry, Face, Handle, IdSource};
use std::error::Error;
use std::sync::Arc;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

/// Builds a body.
pub type Build = fn() -> Result<Body>;

/// Each body, under the name of its file.
pub const ALL: [(&str, Build); 3] = [
    ("square_sheet", square_sheet),
    ("box", unit_box),
    ("cylinder", cylinder),
];

/// The bodies kept as fixtures that no longer belong to the corpus: files
/// written before the sheet had one side must still load.
#[allow(dead_code)]
pub const TWO_SIDED: [(&str, Build); 1] = [("two_sided_square", two_sided_square)];

fn tolerance() -> Tolerance {
    Tolerance::default()
}

/// The plane through `origin` facing `normal`, with `u` along `x`, running
/// `reach` each way.
fn plane(origin: Point3, normal: Vector3, x: Vector3, reach: f64) -> Result<Arc<Plane>> {
    let frame = Frame::new(origin, normal, x, tolerance())?;
    let range = ParameterRange::new(-reach, reach)?;
    Ok(Arc::new(Plane::new(frame, range, range, tolerance())?))
}

/// The p-curve on a plane, of the line from `start` to `end`: the line from
/// `a` to `b`, where those are the ends in the plane's `(u, v)`, with the
/// line's parameter.
fn line_pcurve(start: Point3, end: Point3, a: Point2, b: Point2) -> Result<Arc<Line2>> {
    let length = (end - start).length();
    let velocity = Vector2::new((b.u - a.u) / length, (b.v - a.v) / length);
    Ok(Arc::new(Line2::new(
        a,
        velocity,
        ParameterRange::new(0.0, length)?,
    )?))
}

/// A unit square in the plane `z = 0`: one face, facing up, with four free
/// edges. It is a sheet. The same as in docs/usage.md.
pub fn square_sheet() -> Result<Body> {
    let (mut body, back) = two_sided()?;
    body.remove_face(back)?;
    body.set_kind(BodyKind::Sheet);
    Ok(body)
}

/// A unit square in the plane `z = 0`: one face on each side, sharing four
/// edges. This is what the sheet was before it had one side, and what the
/// Euler operators pass through on the way to it.
#[allow(dead_code)]
pub fn two_sided_square() -> Result<Body> {
    Ok(two_sided()?.0)
}

/// The two-sided square, and its back face.
fn two_sided() -> Result<(Body, Handle<Face>)> {
    let x = Vector3::new(1.0, 0.0, 0.0);
    let z = Vector3::new(0.0, 0.0, 1.0);
    let plane = plane(Point3::new(0.0, 0.0, 0.0), z, x, 10.0)?;
    // The plane's (u, v) is (x, y), so each side's p-curve is the line itself.
    let edge = |a: Point3, b: Point3| -> Result<EdgeGeometry> {
        let pcurve = line_pcurve(a, b, Point2::new(a.x, a.y), Point2::new(b.x, b.y))?;
        Ok(EdgeGeometry {
            curve: Arc::new(Line::between(a, b, tolerance())?),
            along: pcurve.clone(),
            against: pcurve,
        })
    };
    let c = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];

    let mut body = Body::new(IdSource::new());
    let face = body.make_vertex_face_shell(c[0], plane)?;
    // Three sides by MEV, each from the vertex the last one made.
    let first = body.make_edge_vertex(Corner::LoneVertex(face), c[1], edge(c[0], c[1])?)?;
    let mut last = first;
    for i in 1..3 {
        let twin = body.halfedges().get(last)?.twin();
        last = body.make_edge_vertex(Corner::Before(twin), c[i + 1], edge(c[i], c[i + 1])?)?;
    }
    // The fourth by MEF, which closes the square and makes the second face.
    let twin = body.halfedges().get(last)?.twin();
    let front = body.make_edge_face(
        Corner::Before(twin),
        Corner::Before(first),
        edge(c[3], c[0])?,
        None,
    )?;
    // The new face winds anticlockwise about +z, as its plane's normal says.
    // The old one is the back, and winds the other way, so it faces down.
    let back = body.halfedges().get(front)?.twin();
    let back = body.halfedges().get(back)?.parent_loop();
    let back = back.ok_or("the back of the sheet has no face")?;
    let back = body.loops().get(back)?.face();
    body.set_face_sense(back, false)?;
    Ok((body, back))
}

/// The unit box from the origin to (1, 1, 1).
pub fn unit_box() -> Result<Body> {
    Ok(test_bodies::block([1.0; 3], &test_bodies::world(), tolerance())?.body)
}

/// A cylinder of radius 1 and height 2 standing on the origin: a side, two
/// caps, two rims and a seam.
pub fn cylinder() -> Result<Body> {
    Ok(test_bodies::cylinder(1.0, 2.0, &test_bodies::world(), tolerance())?.body)
}
