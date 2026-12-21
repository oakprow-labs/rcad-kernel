use crate::{Arena, Handle, IdSource, StableId, TopologyError};
use std::collections::HashMap;

/// The entities of one type in a body: an [`Arena`] that also gives each
/// entity a [`StableId`], and maps between the two.
///
/// IDs are kept here and not in the entities, so that editing or replacing an
/// entity through [`get_mut`](Self::get_mut) cannot change its ID.
#[derive(Debug)]
pub struct Entities<T> {
    arena: Arena<T>,
    source: IdSource,
    /// By handle index. An entry is only current while its slot is occupied.
    ids: Vec<StableId>,
    /// Live entities only.
    handles: HashMap<StableId, Handle<T>>,
    /// The IDs each live entity came from, by its own ID. An entity with none
    /// has no entry, and removing an entity removes its entry.
    parents: HashMap<StableId, Vec<StableId>>,
}

impl<T> Entities<T> {
    /// An empty store that takes its IDs from `source`.
    pub fn new(source: IdSource) -> Self {
        Self {
            arena: Arena::new(),
            source,
            ids: Vec::new(),
            handles: HashMap::new(),
            parents: HashMap::new(),
        }
    }

    /// The number of live entities.
    pub fn len(&self) -> usize {
        self.arena.len()
    }

    pub fn is_empty(&self) -> bool {
        self.arena.is_empty()
    }

    /// The permanent ID of the entity `handle` refers to.
    ///
    /// Fails with [`TopologyError::StaleHandle`] if the entity is gone.
    pub fn id(&self, handle: Handle<T>) -> Result<StableId, TopologyError> {
        self.arena.get(handle)?;
        self.ids
            .get(handle.index as usize)
            .copied()
            .ok_or(TopologyError::StaleHandle)
    }

    /// The current handle of the entity with this ID.
    ///
    /// Fails with [`TopologyError::UnknownId`] if it has been removed, or was
    /// never in this store.
    pub fn handle(&self, id: StableId) -> Result<Handle<T>, TopologyError> {
        self.handles
            .get(&id)
            .copied()
            .ok_or(TopologyError::UnknownId)
    }

    /// See [`Arena::get`].
    pub fn get(&self, handle: Handle<T>) -> Result<&T, TopologyError> {
        self.arena.get(handle)
    }

    /// See [`Arena::get_mut`].
    pub fn get_mut(&mut self, handle: Handle<T>) -> Result<&mut T, TopologyError> {
        self.arena.get_mut(handle)
    }

    /// See [`Arena::next_handle`].
    pub fn next_handle(&self) -> Result<Handle<T>, TopologyError> {
        self.arena.next_handle()
    }

    /// Adds an entity under a new ID.
    ///
    /// Fails, changing nothing, if there is no slot or no ID left.
    pub fn insert(&mut self, value: T) -> Result<Handle<T>, TopologyError> {
        // Checked first so that a full arena does not use up an ID.
        self.arena.next_handle()?;
        let id = self.source.next_id()?;
        self.insert_with_id(value, id)
    }

    /// Adds an entity under an ID that was given out before, as when loading
    /// a saved body. The caller must make sure no live entity has it, and that
    /// the source will not give it out again.
    pub(crate) fn insert_with_id(
        &mut self,
        value: T,
        id: StableId,
    ) -> Result<Handle<T>, TopologyError> {
        let handle = self.arena.insert(value)?;
        match self.ids.get_mut(handle.index as usize) {
            Some(slot) => *slot = id,
            // A new slot always comes directly after the existing ones.
            None => self.ids.push(id),
        }
        self.handles.insert(id, handle);
        Ok(handle)
    }

    /// Takes the entity out. Its handles become stale and its ID unknown, and
    /// neither will ever refer to another entity.
    ///
    /// Fails with [`TopologyError::StaleHandle`] if it is already gone.
    pub fn remove(&mut self, handle: Handle<T>) -> Result<T, TopologyError> {
        let id = self.id(handle)?;
        let value = self.arena.remove(handle)?;
        self.handles.remove(&id);
        self.parents.remove(&id);
        Ok(value)
    }

    /// See [`Arena::upcoming_handles`].
    pub(crate) fn upcoming_handles(&self, count: usize) -> Result<Vec<Handle<T>>, TopologyError> {
        self.arena.upcoming_handles(count)
    }

    /// Gives a live entity a new ID. The old one is retired. Fails, changing
    /// nothing, if the handle is stale or the source has no ID left.
    pub(crate) fn renew_id(&mut self, handle: Handle<T>) -> Result<StableId, TopologyError> {
        let old = self.id(handle)?;
        let new = self.source.next_id()?;
        self.ids[handle.index as usize] = new;
        self.handles.remove(&old);
        self.handles.insert(new, handle);
        if let Some(parents) = self.parents.remove(&old) {
            self.parents.insert(new, parents);
        }
        Ok(new)
    }

    /// A store with the same entities, handles and IDs, on the same source.
    pub(crate) fn duplicate(&self) -> Self
    where
        T: Clone,
    {
        Self {
            arena: self.arena.duplicate(),
            source: self.source.clone(),
            ids: self.ids.clone(),
            handles: self.handles.clone(),
            parents: self.parents.clone(),
        }
    }

    /// The IDs the entity came from, in the order they were set; empty if it
    /// has none. They may name entities that are gone, and are read by
    /// nothing but [`Body::validate`](crate::Body::validate), which refuses an
    /// entity that names itself.
    ///
    /// Fails with [`TopologyError::StaleHandle`] if the entity is gone.
    pub fn parents(&self, handle: Handle<T>) -> Result<&[StableId], TopologyError> {
        let id = self.id(handle)?;
        Ok(self.parents.get(&id).map_or(&[], Vec::as_slice))
    }

    /// Replaces the entity's parents; an empty list clears them. Nothing is
    /// checked, so the list may name the entity itself.
    pub(crate) fn set_parents(
        &mut self,
        handle: Handle<T>,
        parents: &[StableId],
    ) -> Result<(), TopologyError> {
        let id = self.id(handle)?;
        if parents.is_empty() {
            self.parents.remove(&id);
        } else {
            self.parents.insert(id, parents.to_vec());
        }
        Ok(())
    }

    /// Every entity that has parents, with its ID and them, in order of ID.
    pub(crate) fn parent_lists(&self) -> Vec<(StableId, &[StableId])> {
        let mut lists: Vec<_> = self
            .parents
            .iter()
            .map(|(&id, parents)| (id, parents.as_slice()))
            .collect();
        lists.sort_unstable_by_key(|&(id, _)| id);
        lists
    }

    /// The first live entity, in storage order, whose parents include itself.
    pub(crate) fn self_parented(&self) -> Option<Handle<T>> {
        self.iter().map(|(handle, _)| handle).find(|&handle| {
            self.id(handle)
                .is_ok_and(|id| self.parents.get(&id).is_some_and(|p| p.contains(&id)))
        })
    }

    /// Where new IDs come from.
    pub(crate) fn source(&self) -> &IdSource {
        &self.source
    }

    /// See [`Arena::iter`].
    pub fn iter(&self) -> impl Iterator<Item = (Handle<T>, &T)> {
        self.arena.iter()
    }
}
