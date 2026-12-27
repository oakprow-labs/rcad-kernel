## PR #12 — 2026-12-11

Every body of a model shares one `IdSource`, a required argument of
`Body::new`. Rejected: a counter per body, where combining two bodies forces
renumbering, which the design forbids; a global counter, which the design also
forbids; and random IDs, which need a source of randomness and make test
output differ between runs. Expensive to reverse once IDs are persisted.

One untyped `StableId` serves every kind of entity. Rejected: an ID type per
kind, as handles have. The feature tree and STEP export hold IDs of mixed
kinds, and since no two entities share an ID, a lookup in the wrong kind fails
instead of reaching another entity.

IDs are stored beside entities, in `Entities`. Rejected: a field in each
entity, which replacing the entity could change.

Edit (2026-12-11): "expensive to reverse" applies to the rejected counter per
body. Moving from it to a shared source would be expensive once IDs are
persisted; narrowing the shared source later would be cheap. Models created
separately can still have equal IDs, so importing one into another needs its
own answer.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/12; docs/design.md:186-190 (stable IDs never renumbered, for persistence); docs/design.md:588-589 (no global mutable state); docs/design.md:1010-1013 (fixed seeds make failures repeat, the basis for rejecting random IDs in tests); crates/topology/src/body.rs:52 (`Body::new` takes the shared `IdSource`); crates/topology/src/stable_id.rs:17 (one `StableId` type) and 42-48 (`IdSource`, clones share one sequence); crates/topology/src/store.rs:10-16 (`Entities` holds the IDs beside the arena, not in the entity). The rejected per-kind ID type has no source (the rejected option is the author's own, no source). Rejected per-body counter and global counter: design.md sources above.
