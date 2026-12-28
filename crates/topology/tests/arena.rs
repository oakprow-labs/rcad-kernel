//! Behavioural tests for `Arena` and `Handle`.
//!
//! Generation exhaustion and index overflow take billions of operations to
//! reach from here, so they are tested inside the arena module.

use rcad_topology::{Arena, Handle, TopologyError};
use std::collections::HashSet;

#[test]
fn handles_reach_the_values_they_were_returned_for() {
    let mut arena = Arena::new();
    let a = arena.insert("a").unwrap();
    let b = arena.insert("b").unwrap();
    assert_ne!(a, b);
    assert_eq!(arena.get(a), Ok(&"a"));
    assert_eq!(arena.get(b), Ok(&"b"));
    *arena.get_mut(a).unwrap() = "changed";
    assert_eq!(arena.get(a), Ok(&"changed"));
    assert_eq!(arena.get(b), Ok(&"b"));
}

#[test]
fn removed_handle_is_stale_for_every_access() {
    let mut arena = Arena::new();
    let a = arena.insert("a").unwrap();
    let b = arena.insert("b").unwrap();
    assert_eq!(arena.remove(a), Ok("a"));
    assert_eq!(arena.get(a), Err(TopologyError::StaleHandle));
    assert_eq!(arena.get_mut(a), Err(TopologyError::StaleHandle));
    assert_eq!(arena.remove(a), Err(TopologyError::StaleHandle));
    assert_eq!(arena.get(b), Ok(&"b"));
}

// The case generations exist for: the slot is occupied again, so only the
// generation tells the old handle from the new one.
#[test]
fn stale_handle_does_not_reach_the_slots_next_occupant() {
    let mut arena = Arena::new();
    let mut stale = Vec::new();
    for i in 0..4 {
        let handle = arena.insert(i).unwrap();
        for &old in &stale {
            assert_ne!(old, handle);
            assert_eq!(arena.get(old), Err(TopologyError::StaleHandle));
            assert_eq!(arena.get_mut(old), Err(TopologyError::StaleHandle));
            assert_eq!(arena.remove(old), Err(TopologyError::StaleHandle));
        }
        assert_eq!(arena.remove(handle), Ok(i));
        stale.push(handle);
    }
}

// A double free would put the slot on the free list twice and hand it to two
// later values.
#[test]
fn failed_removal_does_not_free_the_slot_again() {
    let mut arena = Arena::new();
    let a = arena.insert("a").unwrap();
    arena.remove(a).unwrap();
    arena.remove(a).unwrap_err();
    let b = arena.insert("b").unwrap();
    let c = arena.insert("c").unwrap();
    assert_eq!(arena.get(b), Ok(&"b"));
    assert_eq!(arena.get(c), Ok(&"c"));
}

#[test]
fn handle_beyond_the_arenas_slots_is_an_error() {
    let mut larger = Arena::new();
    larger.insert(0).unwrap();
    let second = larger.insert(1).unwrap();
    let mut smaller = Arena::new();
    smaller.insert(2).unwrap();
    assert_eq!(smaller.get(second), Err(TopologyError::StaleHandle));
    assert_eq!(smaller.remove(second), Err(TopologyError::StaleHandle));
}

#[test]
fn next_handle_is_the_one_insert_returns() {
    let mut arena = Arena::new();
    let check = |arena: &mut Arena<i32>| -> Handle<i32> {
        let expected = arena.next_handle().unwrap();
        assert_eq!(arena.get(expected), Err(TopologyError::StaleHandle));
        assert_eq!(arena.insert(7), Ok(expected));
        expected
    };
    let first = check(&mut arena);
    check(&mut arena);
    arena.remove(first).unwrap();
    check(&mut arena); // reused slot
    check(&mut arena); // new slot again
}

#[test]
fn len_and_iter_cover_only_live_values() {
    let mut arena = Arena::new();
    assert!(arena.is_empty());
    let a = arena.insert("a").unwrap();
    let b = arena.insert("b").unwrap();
    let c = arena.insert("c").unwrap();
    arena.remove(b).unwrap();
    arena.remove(b).unwrap_err();
    assert_eq!(arena.len(), 2);
    assert_eq!(arena.iter().collect::<Vec<_>>(), [(a, &"a"), (c, &"c")]);

    let d = arena.insert("d").unwrap();
    let handles: HashSet<_> = arena.iter().map(|(handle, _)| handle).collect();
    assert_eq!(handles, HashSet::from([a, c, d]));
    for handle in [a, c, d] {
        arena.remove(handle).unwrap();
    }
    assert!(arena.is_empty());
    assert_eq!(arena.iter().next(), None);
}

// Every link in the structure is a handle, many of them optional.
#[test]
fn optional_handle_is_eight_bytes() {
    assert_eq!(size_of::<Option<Handle<String>>>(), 8);
}
