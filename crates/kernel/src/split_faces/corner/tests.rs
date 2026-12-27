use super::*;

/// A curve's direction, in space.
fn bent(touching: [f64; 2]) -> Direction {
    Direction {
        straight: None,
        touching,
    }
}

/// A straight one, whose size in space says nothing.
fn straight(velocity: [f64; 2]) -> Direction {
    Direction {
        straight: Some(velocity),
        touching: velocity,
    }
}

fn angular(angle: f64) -> Tolerance {
    Tolerance::new(1e-5, angle).unwrap()
}

#[test]
fn curves_are_one_direction_only_under_the_angular_tolerance() {
    for off in [1e-9, 1.0 / 1024.0, 0.3] {
        let angle = f64::atan2(off, 1.0);
        for (side, want) in [(off, Turn::Left), (-off, Turn::Right)] {
            let turn = |angle| bent([1.0, 0.0]).turn(bent([1.0, side]), angular(angle));
            assert_eq!(turn(angle.next_up()), Ok(Turn::Same));
            assert_eq!(turn(angle), Ok(want));
            assert_eq!(turn(angle.next_down()), Ok(want));
        }
        // One curve is enough.
        let mixed = straight([1.0, 0.0]).turn(bent([1.0, off]), angular(angle.next_up()));
        assert_eq!(mixed, Ok(Turn::Same));
    }
}

#[test]
fn straight_lines_are_one_direction_only_exactly() {
    let wide = angular(0.1);
    let turn = |a, b| straight(a).turn(straight(b), wide).unwrap();
    let [x, y] = [3.0, 0.1];
    assert_eq!(turn([x, y], [2.0 * x, 2.0 * y]), Turn::Same);
    assert_eq!(turn([x, y], [-x, -y]), Turn::Opposite);
    assert_eq!(turn([0.0, y], [0.0, 1.0]), Turn::Same);
    assert_eq!(turn([0.0, y], [0.0, -1.0]), Turn::Opposite);
    assert_eq!(turn([x, y], [x, y.next_up()]), Turn::Left);
    assert_eq!(turn([x, y], [x, y.next_down()]), Turn::Right);
    assert_eq!(turn([x, y], [-x, -y.next_down()]), Turn::Left);
}

/// Every pair of the sixteen compass points bounds the points between them,
/// anticlockwise from the first.
#[test]
fn a_direction_is_between_two_others_anticlockwise() {
    let compass = [
        [4.0, 0.0],
        [4.0, 2.0],
        [4.0, 4.0],
        [2.0, 4.0],
        [0.0, 4.0],
        [-2.0, 4.0],
        [-4.0, 4.0],
        [-4.0, 2.0],
        [-4.0, 0.0],
        [-4.0, -2.0],
        [-4.0, -4.0],
        [-2.0, -4.0],
        [0.0, -4.0],
        [2.0, -4.0],
        [4.0, -4.0],
        [4.0, -2.0],
    ];
    let n = compass.len();
    let near = angular(1e-11);
    for make in [bent, straight] {
        for right in 0..n {
            for left in 0..n {
                for way in 0..n {
                    let [a, b, c] = [right, way, left].map(|i| make(compass[i]));
                    let want = (way != right && way != left && right != left)
                        .then_some((way + n - right) % n < (left + n - right) % n);
                    assert_eq!(is_between(a, b, c, false, near), Ok(want));
                    let round = (way != right && way != left).then_some(true);
                    assert_eq!(is_between(a, b, c, true, near), Ok(round));
                }
            }
        }
    }
}
