use std::collections::{BTreeMap, BTreeSet};
use topology::StableId;

/// The kind of an entity a report speaks about. The order is the order in
/// which [`Report::check`] visits them.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Kind {
    Vertex,
    Edge,
    Face,
}

/// One face, edge or vertex, by its permanent ID.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EntityRef {
    pub kind: Kind,
    pub id: StableId,
}

impl EntityRef {
    pub fn vertex(id: StableId) -> Self {
        Self {
            kind: Kind::Vertex,
            id,
        }
    }

    pub fn edge(id: StableId) -> Self {
        Self {
            kind: Kind::Edge,
            id,
        }
    }

    pub fn face(id: StableId) -> Self {
        Self {
            kind: Kind::Face,
            id,
        }
    }
}

/// What a report says about one entity of the result.
///
/// `Kept` and `Moved` keep the operand's ID, and every other entity has a new
/// one. Sources are always entities of the operands, never of a step between.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Entry<R> {
    /// The operand's entity, with the same ID.
    Kept,
    /// The operand's entity, with the same ID and new geometry.
    Moved,
    /// Part of this operand entity, of the same kind. The only piece left is
    /// still a piece.
    Piece(EntityRef),
    /// What two or more operand entities of the same kind became. Where only
    /// parts of them became one, such as the overlap of two faces, it still
    /// names them all.
    Merged(BTreeSet<EntityRef>),
    /// New.
    Made {
        /// The operation's own name for the part it made. Anything that tells
        /// two parts with the same sources apart belongs in it, such as the
        /// layer of a side face.
        role: R,
        /// The operand entities it was made from, of any kind: an
        /// intersection edge names two faces. This gives them no fate.
        from: BTreeSet<EntityRef>,
        /// The entries of the operation's request it was made from, by index,
        /// such as a curve of the profile. The order has no meaning. A cap,
        /// which its role says all about, needs neither this nor `from`.
        request: BTreeSet<usize>,
    },
}

/// What became of an entity of an operand. Worked out from the entries, by
/// [`Report::fates`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Fate {
    /// The result has it, as `Kept`.
    Kept,
    /// The result has it, as `Moved`.
    Moved,
    /// It was divided: a `Piece` entry names it, or more than one `Merged`
    /// entry does.
    InPieces,
    /// One `Merged` entry names it, and no `Piece`.
    Merged,
    /// [`Report::mark_removed`] was called for it.
    Removed,
}

/// The full account of one operation: an entry for each entity of the result,
/// and the operand entities that are gone.
///
/// `R` is the operation's own enum of roles. The report never looks inside it.
/// [`check`](Self::check) proves a report complete.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Report<R> {
    entries: BTreeMap<EntityRef, Entry<R>>,
    removed: BTreeSet<EntityRef>,
}

impl<R> Default for Report<R> {
    fn default() -> Self {
        Self {
            entries: BTreeMap::new(),
            removed: BTreeSet::new(),
        }
    }
}

impl<R> Report<R> {
    /// An empty report.
    pub fn new() -> Self {
        Self::default()
    }

    /// Sets the entry of a **result** entity, and returns the entry it
    /// replaced.
    pub fn set(&mut self, entity: EntityRef, entry: Entry<R>) -> Option<Entry<R>> {
        self.entries.insert(entity, entry)
    }

    /// Forgets the entry of every entity that `keep` says no to.
    pub(crate) fn retain(&mut self, mut keep: impl FnMut(EntityRef) -> bool) {
        self.entries.retain(|&entity, _| keep(entity));
    }

    /// Says that an **operand** entity is gone from the result. This is the
    /// only way to give an entity the fate [`Fate::Removed`], so that
    /// forgetting one is an error. Returns `false` if it was already marked.
    pub fn mark_removed(&mut self, operand: EntityRef) -> bool {
        self.removed.insert(operand)
    }

    /// The entry of a result entity.
    pub fn entry(&self, entity: EntityRef) -> Option<&Entry<R>> {
        self.entries.get(&entity)
    }

    /// Every entry, ordered by kind and then ID.
    pub fn entries(&self) -> impl Iterator<Item = (EntityRef, &Entry<R>)> {
        self.entries.iter().map(|(&entity, entry)| (entity, entry))
    }

    /// Every removed operand entity, ordered by kind and then ID.
    pub fn removed(&self) -> impl Iterator<Item = EntityRef> + '_ {
        self.removed.iter().copied()
    }

    /// The fates of every operand entity that the report gives one. An entity
    /// with two has a contradiction, which [`check`](Self::check) refuses.
    pub fn fates(&self) -> BTreeMap<EntityRef, BTreeSet<Fate>> {
        let mut fates: BTreeMap<EntityRef, BTreeSet<Fate>> = BTreeMap::new();
        // How many pieces and how many merges name each operand entity.
        let mut named: BTreeMap<EntityRef, (usize, usize)> = BTreeMap::new();
        for (&entity, entry) in &self.entries {
            match entry {
                Entry::Kept => {
                    fates.entry(entity).or_default().insert(Fate::Kept);
                }
                Entry::Moved => {
                    fates.entry(entity).or_default().insert(Fate::Moved);
                }
                Entry::Piece(source) => named.entry(*source).or_default().0 += 1,
                Entry::Merged(sources) => {
                    for source in sources {
                        named.entry(*source).or_default().1 += 1;
                    }
                }
                Entry::Made { .. } => {}
            }
        }
        for (entity, (pieces, merges)) in named {
            let fate = if pieces == 0 && merges == 1 {
                Fate::Merged
            } else {
                Fate::InPieces
            };
            fates.entry(entity).or_default().insert(fate);
        }
        for &entity in &self.removed {
            fates.entry(entity).or_default().insert(Fate::Removed);
        }
        fates
    }

    /// The same report with every role converted. Nothing else changes.
    pub fn map_roles<S>(self, mut f: impl FnMut(R) -> S) -> Report<S> {
        let Report { entries, removed } = self;
        let entries = entries
            .into_iter()
            .map(|(entity, entry)| {
                let entry = match entry {
                    Entry::Kept => Entry::Kept,
                    Entry::Moved => Entry::Moved,
                    Entry::Piece(source) => Entry::Piece(source),
                    Entry::Merged(sources) => Entry::Merged(sources),
                    Entry::Made {
                        role,
                        from,
                        request,
                    } => Entry::Made {
                        role: f(role),
                        from,
                        request,
                    },
                };
                (entity, entry)
            })
            .collect();
        Report { entries, removed }
    }
}
