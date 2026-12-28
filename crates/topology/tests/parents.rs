//! Parent records, P5-6a, through the public API only. Written before the code.
//!
//! An entity may name the entities it came from, by stable ID, even ones that
//! no longer exist. The names are saved with the body and absent in old files.
//! `validate` reads them only to refuse an entity that names itself.

use numeric::Tolerance;
use rcad_topology::{
    Body, BodyRecord, Entity, Fault, IdSource, LoadError, ParentsRecord, StableId, TopologyError,
    ValidationError,
};
use test_bodies::{block, world};

fn tol() -> Tolerance {
    Tolerance::default()
}

fn id(n: u64) -> StableId {
    StableId::new(n).unwrap()
}

fn sample() -> Body {
    block([2.0, 3.0, 5.0], &world(), tol()).unwrap().body
}

fn load(record: &BodyRecord) -> Result<Body, LoadError> {
    Body::from_record(record, IdSource::new(), tol())
}

fn first_vertex(body: &Body) -> Entity {
    Entity::Vertex(body.vertices().iter().next().unwrap().0)
}

fn first_face(body: &Body) -> Entity {
    Entity::Face(body.faces().iter().next().unwrap().0)
}

fn id_of(body: &Body, entity: Entity) -> StableId {
    match entity {
        Entity::Vertex(h) => body.vertices().id(h),
        Entity::Face(h) => body.faces().id(h),
        _ => unreachable!("the tests name only vertices and faces"),
    }
    .unwrap()
}

/// An ID that no entity of `body` has, and that is not `body`'s last.
fn dead_id(body: &Body) -> StableId {
    id(body.record().unwrap().last_id.unwrap().get() + 1000)
}

#[test]
fn an_entity_has_no_parents_until_it_is_given_some() {
    let body = sample();
    assert_eq!(body.parents(first_vertex(&body)), Ok(&[][..]));
    assert!(body.record().unwrap().parents.is_empty());
}

#[test]
fn one_parent_is_read_back_saved_and_loaded() {
    let mut body = sample();
    let entity = first_face(&body);
    let other = id_of(&body, first_vertex(&body));
    body.set_parents(entity, &[other]).unwrap();
    assert_eq!(body.parents(entity), Ok(&[other][..]));

    let saved = body.record().unwrap();
    assert_eq!(
        saved.parents,
        vec![ParentsRecord {
            id: id_of(&body, entity),
            parents: vec![other]
        }]
    );
    let loaded = load(&saved).unwrap();
    let handle = loaded.faces().handle(id_of(&body, entity)).unwrap();
    assert_eq!(loaded.parents(Entity::Face(handle)), Ok(&[other][..]));
    assert_eq!(loaded.record().unwrap(), saved);
}

#[test]
fn two_parents_keep_their_order_and_may_name_entities_that_are_gone() {
    let mut body = sample();
    let entity = first_vertex(&body);
    let gone = dead_id(&body);
    let alive = id_of(&body, first_face(&body));
    body.set_parents(entity, &[gone, alive]).unwrap();
    body.validate(tol()).unwrap();

    let saved = body.record().unwrap();
    let loaded = load(&saved).unwrap();
    assert_eq!(loaded.record().unwrap(), saved);
    let handle = loaded.vertices().handle(id_of(&body, entity)).unwrap();
    assert_eq!(
        loaded.parents(Entity::Vertex(handle)),
        Ok(&[gone, alive][..])
    );
}

#[test]
fn setting_parents_again_replaces_them_and_an_empty_list_clears_them() {
    let mut body = sample();
    let entity = first_vertex(&body);
    body.set_parents(entity, &[id(900), id(901)]).unwrap();
    body.set_parents(entity, &[id(902)]).unwrap();
    assert_eq!(body.parents(entity), Ok(&[id(902)][..]));
    body.set_parents(entity, &[]).unwrap();
    assert_eq!(body.parents(entity), Ok(&[][..]));
    assert!(body.record().unwrap().parents.is_empty());
}

#[test]
fn a_removed_entity_takes_its_parents_with_it() {
    let mut body = sample();
    let (handle, _) = body.faces().iter().next().unwrap();
    let face = Entity::Face(handle);
    let kept = first_vertex(&body);
    body.set_parents(face, &[id(900)]).unwrap();
    body.set_parents(kept, &[id(901)]).unwrap();
    let face_id = id_of(&body, face);

    body.remove_face(handle).unwrap();

    let saved = body.record().unwrap();
    assert_eq!(
        saved.parents,
        vec![ParentsRecord {
            id: id_of(&body, kept),
            parents: vec![id(901)]
        }]
    );
    assert!(saved.parents.iter().all(|p| p.id != face_id));
    assert_eq!(body.parents(face), Err(TopologyError::StaleHandle));
}

#[test]
fn parents_of_a_stale_handle_are_refused() {
    let mut body = sample();
    let (handle, _) = body.faces().iter().next().unwrap();
    body.remove_face(handle).unwrap();
    assert_eq!(
        body.set_parents(Entity::Face(handle), &[id(900)]),
        Err(TopologyError::StaleHandle)
    );
}

#[test]
fn a_renewed_entity_keeps_its_parents_under_its_new_id() {
    let mut body = sample();
    let entity = first_face(&body);
    body.set_parents(entity, &[id(900)]).unwrap();
    let new = body.renew_id(entity).unwrap();
    assert_eq!(body.parents(entity), Ok(&[id(900)][..]));
    let saved = body.record().unwrap();
    assert_eq!(
        saved.parents,
        vec![ParentsRecord {
            id: new,
            parents: vec![id(900)]
        }]
    );
}

#[test]
fn a_duplicate_and_a_copy_with_the_same_ids_carry_the_parents() {
    let mut body = sample();
    let entity = first_vertex(&body);
    body.set_parents(entity, &[id(900)]).unwrap();

    let duplicate = body.duplicate();
    assert_eq!(duplicate.parents(entity), Ok(&[id(900)][..]));

    let mut target = Body::new(IdSource::new());
    target.copy_from(&body).unwrap();
    let handle = target.vertices().handle(id_of(&body, entity)).unwrap();
    assert_eq!(target.parents(Entity::Vertex(handle)), Ok(&[id(900)][..]));
}

#[test]
fn a_copy_with_new_ids_renames_the_parents_it_copied_and_drops_the_others() {
    let mut body = sample();
    let entity = first_vertex(&body);
    let sibling = id_of(&body, first_face(&body));
    let gone = dead_id(&body);
    body.set_parents(entity, &[sibling, gone]).unwrap();

    let mut target = Body::new(IdSource::new());
    let map = target.copy_from_with_new_ids(&body).unwrap();
    let handle = target
        .vertices()
        .handle(map.get(id_of(&body, entity)).unwrap())
        .unwrap();
    assert_eq!(
        target.parents(Entity::Vertex(handle)),
        Ok(&[map.get(sibling).unwrap()][..])
    );
}

#[test]
fn a_dead_parent_that_equals_the_copys_new_id_does_not_make_the_copy_name_itself() {
    let mut body = sample();
    let entity = first_vertex(&body);
    let own = id_of(&body, entity).get();
    let count = body.record().unwrap().last_id.unwrap().get();
    let mut target = Body::new(IdSource::new());
    target.copy_from_with_new_ids(&body).unwrap();
    let new_id = id(count + own);
    body.set_parents(entity, &[new_id]).unwrap();

    let map = target.copy_from_with_new_ids(&body).unwrap();
    assert_eq!(map.get(id_of(&body, entity)), Some(new_id));
    assert_eq!(refused(&target), None);
}

// What validate refuses, at the boundary: the entity's own ID is refused,
// the one just above and just below are not.

fn refused(body: &Body) -> Option<ValidationError> {
    body.validate(tol()).err()
}

#[test]
fn an_entity_that_names_itself_is_refused() {
    let mut body = sample();
    let entity = first_vertex(&body);
    let own = id_of(&body, entity);
    body.set_parents(entity, &[own]).unwrap();
    assert_eq!(
        refused(&body),
        Some(ValidationError {
            fault: Fault::SelfParent,
            entity,
        })
    );
    assert_eq!(
        body.validate_structure(tol()).err(),
        Some(ValidationError {
            fault: Fault::SelfParent,
            entity,
        })
    );
}

#[test]
fn naming_itself_among_other_parents_is_refused() {
    let mut body = sample();
    let entity = first_face(&body);
    let own = id_of(&body, entity);
    body.set_parents(entity, &[id(900), own, id(901)]).unwrap();
    assert_eq!(refused(&body).map(|e| e.fault), Some(Fault::SelfParent));
}

#[test]
fn the_ids_either_side_of_its_own_are_not_refused() {
    let mut body = sample();
    let entity = first_face(&body);
    let own = id_of(&body, entity).get();
    assert!(own > 1);
    body.set_parents(entity, &[id(own - 1), id(own + 1)])
        .unwrap();
    assert_eq!(refused(&body), None);
}

#[test]
fn a_record_whose_entity_names_itself_is_refused_on_loading() {
    let mut record = sample().record().unwrap();
    let own = record.vertices[0].id;
    record.parents = vec![ParentsRecord {
        id: own,
        parents: vec![own],
    }];
    assert!(matches!(
        load(&record),
        Err(LoadError::Invalid(e)) if e.fault == Fault::SelfParent
    ));
}

#[test]
fn a_record_that_gives_parents_to_no_entity_is_refused() {
    let mut record = sample().record().unwrap();
    let missing = dead_id(&sample());
    record.parents = vec![ParentsRecord {
        id: missing,
        parents: vec![id(900)],
    }];
    assert_eq!(load(&record).err(), Some(LoadError::UnknownId(missing)));
}

#[test]
fn a_record_that_lists_one_entity_twice_is_refused() {
    let mut record = sample().record().unwrap();
    let own = record.vertices[0].id;
    record.parents = vec![
        ParentsRecord {
            id: own,
            parents: vec![id(900)],
        },
        ParentsRecord {
            id: own,
            parents: vec![id(901)],
        },
    ];
    assert_eq!(load(&record).err(), Some(LoadError::DuplicateId(own)));
}
