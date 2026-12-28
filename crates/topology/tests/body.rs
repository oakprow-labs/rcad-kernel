//! Behavioural tests for an empty `Body`. Bodies built with the Euler
//! operators are tested in `euler.rs`, `box.rs` and `cylinder.rs`.

use rcad_topology::{Body, IdSource};

#[test]
fn new_body_has_no_entities() {
    let body = Body::new(IdSource::new());
    assert!(body.vertices().is_empty());
    assert!(body.halfedges().is_empty());
    assert!(body.edges().is_empty());
    assert!(body.loops().is_empty());
    assert!(body.faces().is_empty());
    assert!(body.shells().is_empty());
}

#[test]
fn body_can_move_between_and_be_shared_by_threads() {
    fn check<T: Send + Sync>() {}
    check::<Body>();
}
