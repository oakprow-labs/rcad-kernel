//! The public shape of `CollapsedSides`: built with `new` or `Default`, read
//! through its fields.

use rcad_construct::CollapsedSides;

#[test]
fn new_sets_each_side() {
    let sides = CollapsedSides::new(true, false);
    assert!(sides.v_start);
    assert!(!sides.v_end);
    let sides = CollapsedSides::new(false, true);
    assert!(!sides.v_start);
    assert!(sides.v_end);
}

#[test]
fn the_default_has_no_collapsed_side() {
    assert_eq!(CollapsedSides::default(), CollapsedSides::new(false, false));
}
