# 448. Parent records keep any list, and only the caller writes them

Status: proposed, 2026-12-27.

## Context

PR #326 added parent records (P5-6a). It did not say what happens with a parent named twice or with very many parents, what each operator does to the lists, or how the file versions.

## Decision

- A list is kept as given: in order, with repeats, of any length. Only an entity naming itself is refused.
- No operator of `Body` writes a list. An entity that stays keeps its list, one that is removed loses it, one that is made has none. `renew_id` and the copies carry lists as PR #326 records. The boolean's split steps in `kernel` write the split entity's ID on its pieces.
- History is one step: a piece names what was split, not that entity's parents.
- The JSON has no version number. `parents` has a default and is left out when empty. An empty list in a file is accepted and not written back.

## Rejected

- A typed error for a repeated parent. It would add a load error and a check in `validate`, which the plan limits to self-naming. The author's own.
- A limit on the number of parents. No source gives a number. The author's own.
- Operators copying lists onto their pieces or merged entities. An Euler operator or a sew does not know whether it makes history or only builds, and P5-29 sets the rule for merged entities. The author's own.
- A format version, already rejected for `BodyRecord::kind` in docs/adr/0224-body-kind-stated-never-inferred.md.

## Consequences

- An older build ignores the key and drops the history without saying so.
- A parent ID from outside the body's ID source can later name an unrelated entity (docs/enhancements.md).

Revisit: if a file with a repeated or very long list causes harm; a check in `Body::from_record` (crates/topology/src/record.rs) and a `LoadError` variant. Files that load today would then be refused.
Revisit: if a feature tree needs more than one step of history; keep the lists of removed entities, a new list in `BodyRecord`, which is a format change.

## Sources

docs/plan.md (P5-6a, P5-29); docs/design.md, "Identity through an operation"; docs/adr/0326-parents-saved-as-id-lists.md; docs/adr/0224-body-kind-stated-never-inferred.md; crates/topology/src/store.rs; crates/topology/src/record.rs; crates/kernel/src/split_edges.rs; crates/kernel/src/split_faces.rs.
