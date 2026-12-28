//! Behavioural tests for `StableId`, `IdSource` and the mapping `Entities`
//! keeps between IDs and handles.

use rcad_topology::{Entities, IdSource, StableId, TopologyError};
use std::collections::HashSet;

#[test]
fn ids_and_handles_map_to_each_other() {
    let mut entities = Entities::new(IdSource::new());
    let a = entities.insert("a").unwrap();
    let b = entities.insert("b").unwrap();
    let (id_a, id_b) = (entities.id(a).unwrap(), entities.id(b).unwrap());
    assert_ne!(id_a, id_b);
    assert_eq!(entities.handle(id_a), Ok(a));
    assert_eq!(entities.handle(id_b), Ok(b));
}

// The slot is reused, so the handles differ only in generation. The IDs must
// have nothing in common.
#[test]
fn id_of_a_removed_entity_is_never_reused() {
    let mut entities = Entities::new(IdSource::new());
    let kept = entities.insert(-1).unwrap();
    let kept_id = entities.id(kept).unwrap();
    let mut gone: Vec<StableId> = Vec::new();
    for i in 0..4 {
        let handle = entities.insert(i).unwrap();
        let id = entities.id(handle).unwrap();
        assert!(!gone.contains(&id));
        for &old in &gone {
            assert_eq!(entities.handle(old), Err(TopologyError::UnknownId));
        }
        assert_eq!(entities.remove(handle), Ok(i));
        assert_eq!(entities.id(handle), Err(TopologyError::StaleHandle));
        assert_eq!(entities.handle(id), Err(TopologyError::UnknownId));
        gone.push(id);
    }
    assert_eq!(entities.id(kept), Ok(kept_id));
    assert_eq!(entities.handle(kept_id), Ok(kept));
}

#[test]
fn stale_handle_does_not_reach_the_id_of_the_slots_next_occupant() {
    let mut entities = Entities::new(IdSource::new());
    let old = entities.insert("old").unwrap();
    entities.remove(old).unwrap();
    let new = entities.insert("new").unwrap();
    let id = entities.id(new).unwrap();
    assert_eq!(entities.id(old), Err(TopologyError::StaleHandle));
    assert_eq!(entities.remove(old), Err(TopologyError::StaleHandle));
    assert_eq!(entities.handle(id), Ok(new));
}

// Replacing everything about an entity is still an edit to that entity.
#[test]
fn editing_an_entity_keeps_its_id() {
    let mut entities = Entities::new(IdSource::new());
    let handle = entities.insert("before").unwrap();
    let id = entities.id(handle).unwrap();
    *entities.get_mut(handle).unwrap() = "after";
    assert_eq!(entities.id(handle), Ok(id));
    assert_eq!(entities.get(entities.handle(id).unwrap()), Ok(&"after"));
}

// So that an ID of one kind of entity, or from another body of the same
// model, is unknown here instead of naming something unrelated.
#[test]
fn stores_sharing_a_source_never_share_an_id() {
    let ids = IdSource::new();
    let mut numbers = Entities::new(ids.clone());
    let mut words = Entities::new(ids);
    let mut seen = HashSet::new();
    for i in 0..4 {
        let number = numbers.insert(i).unwrap();
        let number = numbers.id(number).unwrap();
        let word = words.insert("word").unwrap();
        let word = words.id(word).unwrap();
        assert!(seen.insert(number) && seen.insert(word));
        assert_eq!(words.handle(number), Err(TopologyError::UnknownId));
        assert_eq!(numbers.handle(word), Err(TopologyError::UnknownId));
    }
}

// Same operations, same IDs: test output and debug dumps can be compared.
#[test]
fn separate_sources_are_independent_and_repeatable() {
    let build = || {
        let mut entities = Entities::new(IdSource::new());
        let handles = [(); 3].map(|()| entities.insert(()).unwrap());
        handles.map(|handle| entities.id(handle).unwrap())
    };
    assert_eq!(build(), build());
}

#[test]
fn a_source_can_be_shared_between_threads() {
    const EACH: usize = 1000;
    let ids = IdSource::new();
    let fill = |ids: IdSource| {
        let mut entities = Entities::new(ids);
        (0..EACH)
            .map(|i| {
                let handle = entities.insert(i).unwrap();
                entities.id(handle).unwrap()
            })
            .collect::<Vec<_>>()
    };
    let all: HashSet<_> = std::thread::scope(|scope| {
        let threads = [(); 4].map(|()| {
            let ids = ids.clone();
            scope.spawn(move || fill(ids))
        });
        threads
            .into_iter()
            .flat_map(|thread| thread.join().unwrap())
            .collect()
    });
    assert_eq!(all.len(), 4 * EACH);
}

#[test]
fn len_iter_and_next_handle_follow_insertions_and_removals() {
    let mut entities = Entities::new(IdSource::new());
    assert!(entities.is_empty());
    let expected = entities.next_handle().unwrap();
    let a = entities.insert("a").unwrap();
    assert_eq!(a, expected);
    let b = entities.insert("b").unwrap();
    assert_eq!(entities.len(), 2);
    entities.remove(a).unwrap();
    assert_eq!(entities.len(), 1);
    assert!(!entities.is_empty());
    assert_eq!(entities.iter().collect::<Vec<_>>(), [(b, &"b")]);
}

// Writers put IDs into entity names, so the number must be readable.
#[test]
fn an_id_gives_its_number_and_numbers_count_up_from_one() {
    let mut entities = Entities::new(IdSource::new());
    let a = entities.insert("a").unwrap();
    let b = entities.insert("b").unwrap();
    let (id_a, id_b) = (entities.id(a).unwrap(), entities.id(b).unwrap());
    assert_eq!((id_a.get(), id_b.get()), (1, 2));
    assert!(id_a < id_b);
}

// Readers take IDs back out of entity names.
#[test]
fn an_id_is_made_from_its_number_and_zero_is_none() {
    assert_eq!(StableId::new(0), None);
    for n in [1, 2, 7, u64::MAX] {
        assert_eq!(StableId::new(n).map(StableId::get), Some(n));
    }
    let mut entities = Entities::new(IdSource::new());
    let a = entities.insert("a").unwrap();
    assert_eq!(StableId::new(1), Some(entities.id(a).unwrap()));
}

// A reader gives fresh IDs to a file without names, and asks whether a
// source has already given out the IDs a file names.
#[test]
fn a_source_says_what_it_last_gave_out_and_gives_the_next() {
    let source = IdSource::new();
    assert_eq!(source.last(), None);
    let first = source.next_id().unwrap();
    assert_eq!(first.get(), 1);
    assert_eq!(source.last(), Some(first));

    // Clones share the sequence, and entities draw from it too.
    let mut entities = Entities::new(source.clone());
    let a = entities.insert("a").unwrap();
    assert_eq!(entities.id(a).unwrap().get(), 2);
    assert_eq!(source.last().map(StableId::get), Some(2));
    assert_eq!(source.next_id().map(StableId::get), Ok(3));
}
