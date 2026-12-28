//! The kernel starts no thread of its own. A caller can run separate operations
//! on several threads, and gets the bodies it would get one after the other.

use crate::extrude::{arch, disc, profile, rectangle, solid, up};
use construct::Profile;
use rcad_kernel::{
    BooleanError, BooleanOptions, BooleanResult, ExtrudeError, LayeredBody, LayeredGeometry,
    LoftBodyOptions, LoftError, RevolveError,
};
use std::thread;
use topology::{Body, BodyRecord, IdSource};

/// Compiles only for a type that threads can hand over and share.
fn crosses_threads<T: Send + Sync>() {}

#[test]
fn bodies_and_the_input_and_results_of_operations_cross_threads() {
    crosses_threads::<Body>();
    crosses_threads::<BodyRecord>();
    crosses_threads::<IdSource>();
    crosses_threads::<Profile>();
    crosses_threads::<LayeredGeometry>();
    crosses_threads::<LayeredBody>();
    crosses_threads::<BooleanOptions>();
    crosses_threads::<BooleanResult>();
    crosses_threads::<BooleanError>();
    crosses_threads::<ExtrudeError>();
    crosses_threads::<LoftBodyOptions>();
    crosses_threads::<LoftError>();
    crosses_threads::<RevolveError>();
}

/// Each operation has its own source of IDs. With a shared one, the numbers
/// would depend on which thread asks first.
#[test]
fn extrusions_side_by_side_are_those_made_one_after_the_other() {
    let profiles = [rectangle(), disc(), arch()].map(|outline| profile(outline.curves));
    let build = |profile: &Profile| solid(profile, up(5.0));
    let record = |built: LayeredBody| built.body().record().unwrap();
    let alone = profiles.each_ref().map(|profile| record(build(profile)));
    let together = thread::scope(|scope| {
        let threads = profiles.each_ref().map(|profile| {
            let build = &build;
            scope.spawn(move || build(profile))
        });
        threads.map(|thread| record(thread.join().unwrap()))
    });
    assert_eq!(together, alone);
}
