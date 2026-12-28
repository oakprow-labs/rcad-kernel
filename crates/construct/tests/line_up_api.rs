//! The public shape of `line_up_sections`' option and result types: built without struct
//! literals, read through fields, matched with a wildcard arm.

use numeric::Tolerance;
use rcad_construct::{LineUpOptions, LinedUp, SectionChange, StartMove, line_up_sections};

#[test]
fn the_options_default_to_lining_up() {
    assert!(!LineUpOptions::default().as_given);
}

#[test]
fn a_setter_turns_as_given_on_and_off() {
    let on = LineUpOptions::default().with_as_given(true);
    assert!(on.as_given);
    assert!(!on.with_as_given(false).as_given);
}

#[test]
fn an_empty_list_comes_back_empty() {
    let lined: LinedUp =
        line_up_sections(&[], LineUpOptions::default(), Tolerance::default()).unwrap();
    assert!(lined.sections.is_empty());
    assert!(lined.changes.is_empty());
}

#[test]
fn a_change_is_made_with_new_and_read_through_its_fields() {
    let change = SectionChange::new(true, StartMove::Segment(2));
    assert!(change.turned);
    assert_eq!(change.start, StartMove::Segment(2));
}

#[test]
fn a_start_move_is_matched_with_a_wildcard_arm() {
    let describe = |m: StartMove| match m {
        StartMove::Unchanged => "unchanged",
        StartMove::Segment(_) => "segment",
        StartMove::Parameter(_) => "parameter",
        _ => "other",
    };
    assert_eq!(describe(StartMove::Segment(1)), "segment");
}
