use std::fmt;
use std::hash::{Hash, Hasher};
use std::marker::PhantomData;
use std::num::NonZeroU32;

/// A reference to a `T` in an [`Arena`](crate::Arena).
///
/// For traversal only: a handle may stop working after any operation that
/// rebuilds topology. To remember an entity for longer, keep its
/// [`StableId`](crate::StableId).
///
/// A handle does not record which arena it came from. Used on a different
/// arena of the same type, it may reach an unrelated entity.
///
/// Handles to different entity types do not mix:
///
/// ```
/// use rcad_topology::{Body, Handle, Vertex};
/// fn lookup(body: &Body, handle: Handle<Vertex>) {
///     let _ = body.vertices().get(handle);
/// }
/// ```
///
/// ```compile_fail,E0308
/// use rcad_topology::{Body, Face, Handle};
/// fn lookup(body: &Body, handle: Handle<Face>) {
///     let _ = body.vertices().get(handle);
/// }
/// ```
pub struct Handle<T> {
    pub(crate) index: u32,
    /// Non-zero so that `Option<Handle<T>>` is no larger than a handle.
    pub(crate) generation: NonZeroU32,
    /// `fn() -> T` because a handle owns no `T`: it is `Send` and `Sync`
    /// whatever `T` is.
    entity: PhantomData<fn() -> T>,
}

impl<T> Handle<T> {
    pub(crate) fn new(index: u32, generation: NonZeroU32) -> Self {
        Self {
            index,
            generation,
            entity: PhantomData,
        }
    }
}

// Written out because deriving these would require the same of `T`.

impl<T> Clone for Handle<T> {
    fn clone(&self) -> Self {
        *self
    }
}

impl<T> Copy for Handle<T> {}

impl<T> PartialEq for Handle<T> {
    fn eq(&self, other: &Self) -> bool {
        (self.index, self.generation) == (other.index, other.generation)
    }
}

impl<T> Eq for Handle<T> {}

impl<T> Hash for Handle<T> {
    fn hash<H: Hasher>(&self, state: &mut H) {
        (self.index, self.generation).hash(state);
    }
}

impl<T> fmt::Debug for Handle<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "Handle({}, generation {})", self.index, self.generation)
    }
}
