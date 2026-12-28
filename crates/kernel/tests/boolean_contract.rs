//! The public side of the boolean contract: the operation names and the options.

use numeric::Tolerance;
use rcad_kernel::{BooleanOptions, Operation};

#[test]
fn the_default_tolerance_is_the_kernels() {
    let tolerance = BooleanOptions::default().tolerance();
    assert_eq!(tolerance, Tolerance::default());
    assert_eq!(tolerance.linear(), 1e-5);
    assert_eq!(tolerance.angular(), 1e-11);
}

#[test]
fn a_tolerance_set_is_the_tolerance_read() {
    let wide = Tolerance::new(1e-3, 1e-9).unwrap();
    let options = BooleanOptions::default().with_tolerance(wide);
    assert_eq!(options.tolerance(), wide);
    assert_eq!(BooleanOptions::default().tolerance(), Tolerance::default());
}

#[test]
fn options_compare_by_their_tolerance() {
    let wide = Tolerance::new(1e-3, 1e-9).unwrap();
    assert_eq!(BooleanOptions::default(), BooleanOptions::default());
    assert_ne!(
        BooleanOptions::default(),
        BooleanOptions::default().with_tolerance(wide)
    );
}

#[test]
fn the_three_operations_are_distinct_and_copy() {
    let all = [
        Operation::Union,
        Operation::Intersection,
        Operation::Subtraction,
    ];
    for (i, a) in all.iter().enumerate() {
        let copy = *a;
        assert_eq!(copy, *a);
        for b in &all[i + 1..] {
            assert_ne!(a, b);
        }
    }
}
