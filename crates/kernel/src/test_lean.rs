//! A body cut at a lean, for tests: the rim of the cut is an ellipse on a wall,
//! which is still refused where it lies inside a shared wall.

use crate::{BooleanOptions, Operation, boolean};
use geometry::Frame;
use numeric::Tolerance;
use test_bodies::block;
use topology::{Body, IdSource};

/// Which side of the leaning plane is cut off, along the z axis of the frame.
#[derive(Clone, Copy)]
pub(crate) enum Off {
    Above,
    Below,
}

/// `body` less what is beyond the plane through the origin of `at` that rises
/// by `rise` along its x axis. `reach` is more than the body's width and height.
pub(crate) fn cut_at_a_lean(
    body: &Body,
    at: &Frame,
    rise: f64,
    off: Off,
    reach: f64,
    tolerance: Tolerance,
) -> Body {
    let way = match off {
        Off::Above => 1.0,
        Off::Below => -1.0,
    };
    let [x, z] = [at.x_axis(), at.z_axis()];
    let (normal, along) = ((z - x * rise) * way, x + z * rise);
    let place = Frame::new(at.origin(), normal, along, tolerance).unwrap();
    let corner = at.origin() - place.x_axis() * reach - place.y_axis() * reach;
    let corner = Frame::new(corner, normal, along, tolerance).unwrap();
    let tool = block([2.0 * reach, 2.0 * reach, reach], &corner, tolerance);
    let ids = IdSource::new();
    let [body, tool] = [body, &tool.unwrap().body].map(|operand| {
        let mut copy = Body::new(ids.clone());
        copy.copy_from_with_new_ids(operand).unwrap();
        copy
    });
    let options = BooleanOptions::default().with_tolerance(tolerance);
    let made = boolean(body, tool, Operation::Subtraction, options);
    made.unwrap().into_body()
}
