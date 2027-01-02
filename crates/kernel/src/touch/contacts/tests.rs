use super::*;
use geometry::{Frame, Vector3};
use test_bodies::block;

// A line on the top of a cube, 1/64 off the corner that is nearest to it, and
// so exactly that far from it.
#[test]
fn a_corner_is_in_the_band_up_to_and_at_its_width() {
    let tolerance = Tolerance::new(1.0 / 1024.0, 1e-11).unwrap();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let [up, right] = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]].map(|[x, y, z]| Vector3::new(x, y, z));
    let place = Frame::new(origin, up, right, tolerance).unwrap();
    let cube = block([8.0; 3], &place, tolerance).unwrap().body;
    let top = |face: &Handle<Face>| {
        let boundary = boundary_of(&cube, *face).unwrap();
        boundary.halfedges.into_iter().all(|halfedge| {
            let corner = cube.halfedges().get(halfedge).unwrap().origin();
            cube.vertices().get(corner).unwrap().position().z == 8.0
        })
    };
    let face = cube.faces().iter().map(|(face, _)| face).find(top).unwrap();
    let off: f64 = 1.0 / 64.0;
    for (band, within) in [(off.next_down(), false), (off, true), (off.next_up(), true)] {
        let touch = Touch {
            line: [-8.0, 8.0].map(|y| Point3::new(-off, y, 8.0)),
            outside: [true; 2],
            band,
        };
        let found = corner_in_band(&cube, face, &touch).unwrap();
        assert_eq!(found, within, "{band}");
    }
}
