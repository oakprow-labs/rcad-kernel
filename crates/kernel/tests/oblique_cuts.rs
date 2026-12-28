//! A cylinder cut in two by one leaning face of a block, with the lean turned all
//! the way round from the seam.

use crate::boolean::{drum, frame, of_model, tolerance};
use geometry::Vector3;
use rcad_kernel::{BooleanOptions, Operation, boolean};
use std::f64::consts::{FRAC_PI_4, PI};
use test_bodies::block;
use topology::{Body, IdSource, MeasureOptions};

const OPERATIONS: [Operation; 3] = [
    Operation::Intersection,
    Operation::Union,
    Operation::Subtraction,
];

/// A cylinder of height `3 r` on `foot`, and the plane through its middle.
#[derive(Clone, Copy)]
struct Cut {
    radius: f64,
    foot: [f64; 3],
    /// The direction of the seam round the axis, in radians.
    seam: f64,
    /// Which way the normal leans, from the seam, and how far.
    towards: f64,
    lean: f64,
    /// The turn of the block in the plane.
    spin: f64,
    /// Whether the block is on the side that the normal points to.
    above: bool,
}

impl Cut {
    fn bodies(&self) -> [Body; 2] {
        let ids = IdSource::new();
        let r = self.radius;
        let side = [self.seam.cos(), self.seam.sin(), 0.0];
        let up = [0.0, 0.0, 1.0];
        let cylinder = drum(&ids, r, 3.0 * r, self.foot, up, side);

        let (sin, cos) = (self.seam + self.towards).sin_cos();
        let (lean, upright) = self.lean.sin_cos();
        let normal = Vector3::new(lean * cos, lean * sin, upright);
        let level = Vector3::new(-sin, cos, 0.0);
        let x = level.cross(normal) * self.spin.cos() + level * self.spin.sin();
        let z = normal * if self.above { 1.0 } else { -1.0 };
        let corner = (x + z.cross(x)) * (-5.0 * r);
        let [a, b, c] = self.foot;
        let origin = [a + corner.x, b + corner.y, c + 1.5 * r + corner.z];
        let place = frame(origin, [z.x, z.y, z.z], [x.x, x.y, x.z], tolerance());
        let block = block([10.0 * r; 3], &place, tolerance()).unwrap().body;
        [cylinder, of_model(&ids, &block)]
    }

    /// The plane goes through the middle, so it halves the cylinder.
    fn check(&self, operation: Operation) {
        let [cylinder, block] = self.bodies();
        let r = self.radius;
        let half = 1.5 * PI * r.powi(3);
        let (want, faces) = match operation {
            Operation::Union => (1000.0 * r.powi(3) + half, 8),
            _ => (half, 3),
        };
        let at = format!(
            "{operation:?}, radius {r}, foot {:?}, seam {}, towards {}, lean {}, spin {}, above {}",
            self.foot,
            self.seam.to_degrees(),
            self.towards.to_degrees(),
            self.lean,
            self.spin,
            self.above
        );
        let made = match boolean(cylinder, block, operation, BooleanOptions::default()) {
            Ok(made) => made,
            Err(error) => panic!("{at}: {error:?}"),
        };
        let body = made.body();
        assert_eq!(body.shells().len(), 1, "{at}");
        assert_eq!(body.faces().len(), faces, "{at}");
        // The new edges are within the tolerance of the cut, which is this large.
        let most = PI * r * r / self.lean.cos() * tolerance().linear();
        let options = MeasureOptions::default().with_error(0.01 * most);
        let found = body.volume(&options).unwrap().value();
        let off = (found - want).abs();
        assert!(off < most, "{at}: {found}, not {want}");
    }
}

/// The seam meets the ellipse at 225 degrees from where the ellipse starts, which is a
/// knot of the p-curve fitted on the wall.
#[test]
fn a_cut_leaning_135_degrees_from_the_seam_halves_the_cylinder() {
    let mut operations = OPERATIONS.into_iter().cycle();
    for radius in [1.0, 10.0, 50.0] {
        for foot in [[0.0; 3], [3.0, 7.0, 2.0]] {
            for lean in [0.3, FRAC_PI_4] {
                for (towards, above) in [(315.0_f64, true), (135.0, false)] {
                    let cut = Cut {
                        radius,
                        foot,
                        seam: 0.0,
                        towards: towards.to_radians(),
                        lean,
                        spin: 0.0,
                        above,
                    };
                    cut.check(operations.next().unwrap());
                }
            }
        }
    }
}

/// The fit halves its spans, so its knots are at these parts of a turn. Between them is a
/// lean that is at no knot, and one that is a few roundings from one.
#[test]
fn a_cut_leaning_any_way_from_the_seam_halves_the_cylinder() {
    let mut operations = OPERATIONS.into_iter().cycle();
    for step in 0..32_u8 {
        for (turn, above) in [(0.0, true), (0.0, false), (4.0, true), (4e-14, false)] {
            let cut = Cut {
                radius: 1.0,
                foot: [0.0; 3],
                seam: 0.7 * f64::from(step % 3),
                towards: (11.25 * f64::from(step) + turn).to_radians(),
                lean: 0.3,
                spin: 0.4 * f64::from(step % 4),
                above,
            };
            cut.check(operations.next().unwrap());
        }
    }
}
