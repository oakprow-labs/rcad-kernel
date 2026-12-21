# Phase 6 — feature tree (draft)

> **Draft. Not approved.** docs/plan.md and docs/design.md change only when the
> owner approves the text (section 13 has the exact wording). Every task is
> provisional: plan.md says to decompose a phase only once the one before it is
> done. Phase 4's first-version tasks are in plan.md (PR #107), and so is P6-1 from
> this file, where plan.md holds. The features phase is still a draft.

Written on 2026-12-12. Claims about today's code were checked against `main` at
`86ab0bf`.

**Labels.** `P6-*` are this file's. `P6-L*` are later tasks and `P6-Q*` are its
questions. `P4-*` is [phase-4.md](phase-4.md), `P5-*` [phase-5.md](phase-5.md),
`F*` [phase-features.md](phase-features.md), and `B*`, `T*`, `G*`, `S*`, `X*`
[tracks.md](tracks.md). `Q*` are [design-changes.md](design-changes.md)'s
questions. `C10` is the owner's answer on IDs: whole entities keep them, pieces
get new ones and record their parent.

Contents:
1. [Goal and scope](#1-goal-and-scope)
2. [What exists today](#2-what-exists-today)
3. [The tree](#3-the-tree)
4. [Persistent naming](#4-persistent-naming)
5. [Three edits, worked through](#5-three-edits-worked-through)
6. [Replay, failure and undo](#6-replay-failure-and-undo)
7. [What operations must report](#7-what-operations-must-report)
8. [Saved form](#8-saved-form)
9. [Tasks](#9-tasks)
10. [Compared with other systems](#10-compared-with-other-systems)
11. [Risks, and what to recheck](#11-risks-and-what-to-recheck)
12. [Questions for the owner](#12-questions-for-the-owner)
13. [Wording for design.md and plan.md](#13-wording-for-designmd-and-planmd)
14. [Contradictions, and needs from other drafts](#14-contradictions-and-needs-from-other-drafts)

## 1. Goal and scope

**Goal.** Keep the steps that built a model, change a number in one of them, and
get the new model, with later steps still acting on the faces and edges that the
user meant. Where the tree can't tell which those are, it says so and stops
there. **A wrong binding is worse than an error**, because nobody notices it.

**First version**

| Part | Covers |
|---|---|
| Parameters | Named lengths, angles, plain numbers and counts; simple arithmetic between them |
| Features | Extrude, revolve, boolean, chamfer, fillet, offset, draft, shell, move, copy |
| Replay | Full, and partial: only what an edit can have affected |
| Naming | References to faces and edges that survive trimming, splitting, merging and inserted features, or fail by name |
| Failure | One feature fails, what depends on it waits, the rest goes on |
| Undo and redo | Of every edit to the tree |
| Saved form | The steps, not the bodies |
| Change report | Which faces and edges changed between two evaluations, for phase 7 and the GPU layer |

**Later** (`P6-L*`): loft and sweep as features, patterns, more ways to tell
entities apart, references to vertices.

**Left out on purpose**

| Left out | Why |
|---|---|
| Sketcher and 2D constraint solving | A non-goal in design.md. A profile here is a list of curves with labels, and its numbers may be parameters. Something above the kernel may solve constraints and set them: P6-Q1 |
| Choosing a face by position when names fail ("the nearest one") | It is a guess, and it is right often enough to be trusted |
| Selecting by rule ("all convex edges") | phase-features.md leaves this to the caller. Such a rule also changes its meaning silently |
| Finding features in an imported body | Direct modelling, a non-goal |
| Assemblies, several documents that refer to each other | A non-goal |
| An editor's interface, icons, display names | Above the kernel |

## 2. What exists today

- **`StableId`**: given out by an `IdSource` in order, unique over all kinds of
  entity, never given out twice. All bodies of a model share one source (PR #12).
- **It survives operations, not replays.** Run the same extrusion twice, and the
  second body's entities have new numbers, because each `insert` takes the next
  one. design.md says that stable IDs "survive rebuilds and are what the feature
  tree ... reference". **Nothing makes that true yet.** Section 4 does.
- **`Body` can't be cloned.** P5-6 plans a copy that keeps every ID. Curves and
  surfaces are behind `Arc`, so a copy can share them.
- **`BodyRecord`** is plain data, and two can be compared with `==`. Its JSON is a
  debug format with no promise across versions.
- **Every Euler operator gives new entities new IDs.** `make_edge_face` leaves the
  old ID on one of two pieces, so C10 is for the operations above it.
- No `kernel` crate, no operations, no transform.

## 3. The tree

**A document** holds one `IdSource`, one modelling tolerance, the parameters, and
a list of features in the user's order.

**A feature** is an operation with its inputs. An input is:
- a value: a number, or an expression over parameters;
- a body: the output of an **earlier** feature;
- a reference to faces or edges of one of those bodies (section 4);
- a profile: labelled curves on a plane, whose numbers may be expressions.

**Decision: a list whose inputs point backwards.** The graph is read off the
inputs, so it can't have a cycle, and two branches (a block and the tool that cuts
it) are independent. Rejected: a free graph with a cycle check, which has no order
to show the user and no answer to "the body before this feature".

**Decision: a body is consumed once.** Q7 says that a boolean consumes its
operands. If two features could use one output, the model would hold two live
bodies with the same IDs. To use a body twice there is a `Copy` feature, and its
copies have names of their own. Rejected: copying silently, since a reference
could then mean either.

**Decision: labels, not positions.** Features, profile curves, entries in an edge
list and parameters each have a label that is given once and never reused in the
document. Inserting a curve into a profile must not turn "side 3" into "side 4".
Rejected: indices.

**Expressions** are a small typed tree: constant, parameter, `+ - * /`, negation.
Lengths and angles don't mix. A parameter may use only those before it. Parsing
text and other units are the host's job. A result that isn't finite, or a count
that isn't whole, is an error that names the parameter.

**Decision: its own crate, `history`,** over `kernel`. design.md puts
the tree in `kernel`. But callers who only want operations don't need it.
See P6-Q2.

## 4. Persistent naming

### Two different things

| | Is | Used for |
|---|---|---|
| **Origin** | What made the entity, in terms of the document: "extrude 1, side of curve `b`" | Finding an entity again after a replay |
| **`StableId`** | A number | Holding an entity between replays, meshes, picking |

References are stored as origins, never as numbers. The numbers are then kept
steady across replays as a service to callers.

### Origins

Each live face, edge and vertex carries a **set of origins**. After every feature,
the tree works them out from the operation's report (section 7):

| The report says | Origins of the result |
|---|---|
| Kept, or moved | The same |
| Piece of `A`, whether it is the only one or not | `A`'s |
| Merged from `A` and `B` | The union |
| Made | One new origin: the feature, the role, and what it was made from |

A *role* is the operation's own word for the part it made: start cap, side of a
curve, blend of edge entry 2. What it was made from is given **by label in the
document** (a profile curve, an entry in the edge list) where there is one. An
edge where two faces meet is named by the origins of those two faces. Names
therefore don't nest without end: "the fillet on entry 2" stays that, whatever
entry 2 is bound to today.

Two things follow:
- **Trimming is free.** C10 gives the neighbours of a fillet new IDs, which
  phase-features.md counts as a cost (F-QB): a name must be followed through
  parents. Here the origins have already been carried along, step by step, so
  there is no chain to follow and no gap in it (P5-QB).
- **An inserted feature is free** when it only trims. A reference to the top face
  finds whatever has the top face's origin *in the body that the feature gets*.

### Telling pieces apart

One origin can have several live entities: a slot cuts a face in two. They are
*siblings*, and are told apart by **marks**:
- **face:** the origins of the faces across its edges;
- **open edge:** "starts at face X" and "ends at face Y". X and Y are the origins
  of the other faces at its ends. The direction is the one in which the first of
  its two faces uses it, and the faces are ordered by origin, not by number.

Both ideas, neighbours and the direction of use, are in Capoyleas, Chen and
Hoffmann's paper ([technical report][cch], read 2026-12-12). Marks are topology
only. Rejected: positions, areas and lengths. They change with every parameter,
and that is exactly when they are needed.

### A reference

It stores the origins of what was picked and, if there were siblings **at that
moment**, the marks of all of them and which one was picked. It can also mean the
whole group ("every edge between the slot and the top").

**Finding it again,** in the body that the feature receives:

1. Candidates are the live entities of that kind which have one of the origins.
   None: **`Lost`**, with the feature after which it was last there.
2. Look at the marks stored with the reference. Those that only the picked one had
   are *for*. Those that only a sibling had are *against*. For an open edge, its
   own marks reversed are always against.
3. If it had no siblings, or is the whole group, every candidate without a mark
   against belongs: these are pieces of what was picked.
4. If it had siblings, a candidate with at least one mark for and none against
   belongs. At least one against and none for: it is another one. **Both, or
   neither: undecided.**
5. Any undecided: **`Ambiguous`**, listing the candidates. None belong: `Lost`.
   One: bound. Several: bound to all, reported as **`Split`**.

There is no score and no "best match". Rejected: measures of similarity, as
Marcheix proposes ([A Persistent Naming of Shells][marcheix], read 2026-12-12).
They bind more often, and can't tell you when they are wrong.

**What was picked is compared with when it was picked,** not with the last
evaluation. So the result depends on the document alone, and not on the route that
the user took to it. Rejected: matching each evaluation with the one before. It
follows small steps better, but the same file could then give different bodies.

### How many a feature can take

| Input | For | Several pieces | The pick was merged |
|---|---|---|---|
| **Set** | Edges to blend, faces to offset, draft or open | Takes all of them | Takes the merged entity, once |
| **Carrier** | A profile's plane, a neutral plane, "up to this face" | Fine: all pieces lie on one surface | Fine |
| **Single** | The path of a sweep | `Ambiguous` | Takes it |

Anything but a plain "bound" is in the evaluation's report, so that a host can show
it. **Splitting a set isn't an error**, because both pieces are what the user
pointed at. Capoyleas and others also apply a blend to every edge with the same
name. Our condition is narrower: every piece must descend from the picked one.

### When picking itself is refused

The rules are applied at once to the body where the pick was made. If they don't give
back exactly what was picked, they never will. This happens when siblings have the same
marks, or when one has no mark of its own. `Indistinct` is returned **when the user picks**, with the group,
and the caller can use the whole group instead. The usual case is a hole through a
round bar: both rims are "where the hole meets the bar", and both are closed, so
they have no ends. P6-L1 lifts it, by order along the tool.

### Steady numbers

The document keeps a table from *key* to `StableId`. An entity's key is the feature
that last changed it, its role, its origins and, if it has siblings, its marks.

- After each feature the tree looks up every new face, edge and vertex. A known key
  gives the entity its old number back. A new key keeps the number that the
  operation gave it, and is added to the table. Siblings with equal marks get no
  key, and new numbers each time.
- The table only grows, and isn't undone. Undo, then redo, gives the same numbers.
- Loops, halfedges and shells aren't in the table. Nothing refers to them across a
  replay.
- **Is this "renumbering"?** It happens inside an evaluation, before anyone sees the
  body. From outside, a number means one key for ever, which is what PR #12 asks.
- Numbers are stricter than references. A piece whose neighbours change gets a new
  number, though a reference may still find it. A lost number costs a new mesh for
  one face. A wrong binding costs a wrong part.

**Decision:** this table. Rejected: new numbers on every replay. That needs no table,
but every mesh, selection and label is then thrown away on every edit, and
design.md's sentence is false. Rejected: deriving the number from a hash of the key,
since two keys could then have one number.

[cch]: https://docs.lib.purdue.edu/cstech/1114
[marcheix]: https://www.lias-lab.fr/publications/7550/2006-CAD-CAM-Marcheix.pdf

## 5. Three edits, worked through

The block is 100 (x) by 60 (y) by 20 (z) mm. Its profile curves are labelled
`front` (y = 0), `right`, `back` (y = 60) and `left`. Faces are named by them;
`top` is the end cap.

### Edit 1. A slot grows until it cuts through: it follows

1. `E`: extrude the block.
2. `S`: subtract a slot 10 wide down the middle of the top, starting at the front.
   Its length `len` is 40. Its tool has sides `w1`, `w2` and an end `w3`.
3. `C`: extrude a boss from a profile placed on `top`, off to one side (carrier).
4. `F`: fillet the edge `top`/`back`, 2 mm (set, entry 1).

**Change `len` to 80.** The slot now leaves through the back.

| Reference | `len` = 40 | `len` = 80 | Answer |
|---|---|---|---|
| Boss on `top` | One face with a notch: new ID, origin `top` | Two faces, both origin `top` | Bound. Same plane |
| Fillet entry 1 | One edge, untouched by `S` | Two edges, both pieces of it | **`Split` into 2. Both are filleted** |
| A later draft of "the blend of entry 1" | One face | Two faces, each with that origin | `Split` into 2 |

- If the draft had been a **single** input, it would be `Ambiguous` and name both.
- **Back to 40:** every key is in the table, so every face and edge has its old ID.
- **`len` = 60 exactly:** the slot's end lies in the back face. This is a coincident
  face (P5-38), and the result is the same as for 80.
- **`len` = 60.0005:** this is 50 tolerances past the back, inside the guard band. The
  boolean fails with `GuardBandViolation`. `S` is failed, `C` and `F` are blocked, and
  no name is looked up at all.

### Edit 2. The edge that jumps: it gives up, correctly

This is figure 1 of the Capoyleas, Chen and Hoffmann report. They show a commercial
system of the time moving a fillet to another edge.

1. `E`: the same block.
2. `S`: subtract a round slot of radius 8, from front to back, its axis in the plane
   of the top at x = `c`, with `c` = 50. The cylinder meets the top in two edges, at
   x = 42 and x = 58. **Both are called "where `S`'s wall meets `top`".**
3. `F`: fillet the edge at x = 42.

Seen from outside, with each face on the left of its direction of travel, the two
halves of the top use their edges in opposite directions:

| Edge | Marks |
|---|---|
| x = 42 (picked) | starts at `front`, ends at `back` |
| x = 58 | starts at `back`, ends at `front` |

- **`c` = 30:** both edges are there, with the same marks. The fillet stays on the left
  edge, at x = 22.
- **`c` = 5:** the edges would be at −3 and 13, and the first is off the block. One edge
  is left with the right name. **It is the wrong one.** Its marks are both against, so
  the answer is `Lost`, with "last there after `S`, and one other edge has this name".
  `F` is failed. The fillet doesn't jump to x = 13.
- The same holds for an edge picked at `c` = 5, which had no sibling then, when `c`
  goes back to 50. The reversed marks rule out the left edge, and it binds to the right
  one.

### Edit 3. A slot that turns: it gives up, though a person might not

1. `E`: the block. `S`: a straight slot 10 wide through the middle, front to back, then
   turned by `a` about the block's centre, `a` = 0. Its walls are `w1` on the left and
   `w2` on the right. The top is in two pieces.
2. `D`: offset the **left** piece of the top down by 1 mm.

Marks when picked. Left: `left`, `front`, `back`, `w1`. Right: `right`, `front`, `back`,
`w2`. So `left` and `w1` are for, `right` and `w2` against.

| `a` | The two pieces touch | Answer |
|---|---|---|
| 30° | `left`, `front`, `back`, `w1`; and the mirror of it | Bound |
| 60° | `left`, `front`, `w1`; and `right`, `back`, `w2` | Bound |
| Over about 64° | The second piece reaches `left` as well: one mark for, two against | **`Ambiguous`**, with both candidates |
| 90° | `left`, `right`, `front`, `w1`; and `left`, `right`, `back`, `w2` | `Ambiguous` |

A person following the motion would say that the left piece is now the front one, and
`w1` alone would say so too. But it is only one mark of three, and a user who meant "the
side by the left wall" would want neither. The error gives the candidates, and the host
asks. The new pick is stored with today's marks. (64° was worked out here:
the far wall's line passes the corner when `30 sin a − 50 cos a = 5`.)

### The rest, in short

| Edit | Answer |
|---|---|
| The profile curve under a filleted edge is deleted | `Lost`, naming the curve's label |
| A curve is inserted into the profile | All other labels, and so all other names, stay |
| A slot is inserted before `F` in the list, and splits its edge | As edit 1: `F` reads names in the body it now gets |
| Two flush boxes' tops are merged (P5-53), and a later feature used one top | Bound to the merged face, and reported. The other box's part changes too |
| One rim of a hole through a round bar is picked | `Indistinct`, when picking. Both rims together are accepted |

**What can still go wrong silently.** Rule 3 takes all pieces of an unsplit pick, and the
user may have wanted one. Marks can also be right for the wrong reason, if a large edit
swaps two parts together with all their neighbours. And if the host gives a deleted
curve's label to a new curve, nothing here can notice. There is no general solution:
Marcheix says the same of the field.

## 6. Replay, failure and undo

**An evaluation** runs the document and returns, for each feature, its state, its output
body, how each reference was bound, and the change report. The document isn't changed by
it, apart from the table of numbers.

**Each feature's output is kept.** An operation gets a copy of its input with the same
IDs (P5-6) and consumes that. Copies share curves and surfaces, so the cost is the
topology. Rejected: keeping the last body only, and replaying from the start for every
edit. Rejected: running operations backwards, which needs an inverse for each. If memory
becomes a problem, dropping some outputs is P6-L8.

**What runs again.** A kept result is reused if the feature's definition, its values and
its input bodies are all the ones that it was made from. They are compared directly, so
there is no dirty flag to forget, and no hash. Everything else runs.

**A failed feature**

| State | Meaning |
|---|---|
| `Done` | There is a body |
| `Failed` | The operation's error, a lost or ambiguous reference, or a bad value. It names the feature and the input |
| `Blocked` | An input comes from a feature that is failed or blocked. It names the first one |
| `Suppressed` | Switched off by the caller. Its body input passes through |

Independent branches go on. **Decision:** a failed feature doesn't pass its input through.
Rejected: going on without it, since later features would then be bound to a body that
nobody designed, and a part with a missing fillet looks finished. The user can suppress
it, which is the same thing said out loud. See P6-Q3.

An edit that leaves a valid document is accepted even if evaluation then fails. Otherwise
a model couldn't be repaired in two steps. The host can keep showing the last good
evaluation.

**Undo.** A document's definition is small and is never changed in place: an edit makes a
new one that shares the unchanged parts. Undo puts the old one back, and evaluation finds
most results still kept. Rejected: recording an inverse for each edit. Rejected: undo at
the level of bodies, as OpenCascade's framework does for its attributes
([guide][ocaf], read 2026-12-12). Bodies here are only results.

**The same document gives the same body,** bit for bit, on the same kernel version. phase
5 runs its loops in order of stable ID, so numbers can influence rounding. The table is
therefore part of the document and is saved with it. Two documents with equal features and
different tables may differ within tolerance, and so may a reloaded one whose siblings had
no key. Names don't depend on any of this.

**The change report** compares two evaluations of one output, by ID: added, removed,
changed, same. A face is *same* only if its surface, sense, loops, p-curves, edges and
their tolerances are equal bit for bit. An edge likewise, with its curve and ends. A shape
without a record counts as changed. So if a face is the same, so are its edges. Its old mesh
can be kept only if its edges' mesh points are also the same: a new corner elsewhere on a
cylinder can add a point to an arc that this face shares (P7-26 checks both). Each removed ID comes with the IDs that now have one of
its origins: none (lost), one (replaced), or several (split). Several old IDs with the
same new one were merged. This lets a host carry a selection over,
as a hint to show. References go by section 4's rules.

[ocaf]: https://occt3d.com/dev/doc/overview/html/occt_user_guides__ocaf.html

## 7. What operations must report

One type in `kernel`, the **account**, for every operation that makes or changes a body.
**It must exist before P4-21, which returns the first one.** Adding it afterwards means
reopening every operation.

For each face, edge and vertex of the **result**, exactly one entry:

| Entry | Carries |
|---|---|
| Kept | the operand's entity, with the same ID |
| Moved | the same, with new geometry (F-QA) |
| Piece | the entity that it is part of. The only piece is still a piece |
| Merged | every entity that went into it |
| Made | a role, and what it was made from: entities, and entries of the request **by index**. The tree turns an index into a label |

And each entity of each operand has exactly one fate: kept, moved, in pieces, merged, or
removed.

| Operation | What is needed | In the drafts |
|---|---|---|
| P4-21 extrude, loft, sweep | Both caps; for each curve and layer, the side face; the edges at each end; the edge and vertices at each profile point; seams | Caps, side faces and edges. **Missing: vertices, and which point an edge comes from** |
| P4-23 holes | The hole's curves, as for the outer loop | Missing |
| P4-24 to 27 revolve | As above, plus poles and caps. A side that vanishes on the axis has no entry | Missing |
| A curve split at a crease | Several faces from one curve: the same role and index, so they are siblings | Not said |
| P5-29 booleans | Pieces and their parents; merges; an intersection edge with its **two operand faces**, not the pieces beside it (Q8); vertices too. An entity that is split *and* merged lists both as origins | Yes, apart from the last two |
| P5-38, 39 coincident faces | The kept copy is merged from both | Q8 |
| F9 to F18 blends | Section 6 there. Edges added by a chain (F4) name the entry that pulled them in | The chain's link: missing |
| F20 to F24, offset and draft | Moved; faces added because they are tangent name the entry | The same |
| F25 to F29, shell | Each inside entity names its outside one; a blend removed on the way is removed | Yes |
| G2, P5-6, F-P1 | Moved; for copies, which original and which copy | Yes |

P5-29 and F1 describe the same list in different words ("kept, split, merged, generated,
deleted" against "kept, moved, trimmed, made, removed"). This table should replace both.
An operation made of several steps returns one account for the whole, joined from the
steps'.

The parent records in the body (P5-6a) are a different thing and aren't used here. They
stay useful to callers without a tree.

## 8. Saved form

**The steps are saved, not the bodies:** tolerance, parameters, features with their
inputs and references, labels already given out, the table of numbers, and the version of
the format. Loading evaluates.

- **Decision: plain data with `serde`,** as `BodyRecord` is, with a version number **and a
  promise: every later version reads it.** This is the first format that makes one. It
  stores no curves or surfaces in debug form. Only profile curves appear, as the document's
  own small types.
- Rejected: the debug JSON, which design.md keeps free of such promises.
- **Kernel versions.** A newer kernel may compute a slightly different body. Names survive
  that, and numbers almost always do. The file also keeps each feature's counts of faces,
  edges and vertices, and loading reports any that differ.
- Undo history and kept bodies aren't saved. A cache of bodies for faster loading is P6-L9.

## 9. Tasks

Format and size are plan.md's: one reviewable change each, and tests first. Each **decision**
goes into decisions.md with its rejected alternative. Dependencies name the last task needed.

### Stage 0: contracts (can start long before phase 6)

- [ ] **P6-1. The account.** _Decision; goes between S0 and P4-21._
  Section 7's type, and a checker that takes operands, a result and an account: every
  entity has one entry, every ID exists, every fate is used once. Joining two accounts.
  Decision: one type for all operations, with roles as each operation's own enum. Rejected:
  a type for each, which the tree would have to know one by one.
  **Oracle:** accounts written by hand for a box cut in two, and each broken in one way.
  _Depends on: S0 (the `kernel` crate)._
- [ ] **P6-2. Give entities known numbers.** _Changes `topology`'s public API._ Replace the
  IDs of many entities at once, with numbers that this source has given out and that no
  entity of the body has afterwards. Body unchanged on failure.
  **Oracle:** the record before and after differs only where asked; swap two IDs. Tests: a
  number above the source's last (refused; exactly the last is accepted), a duplicate, a
  stale handle. Parent records keep pointing at the right entities.
  _Depends on: P5-6a._
- [ ] **P6-3. Parameters and expressions.** The `history` crate, with no body in it. Labels,
  four kinds of value, the arithmetic of section 3. _Decision:_ a typed tree. Rejected: text
  with a parser, which brings a grammar and units.
  **Oracle:** random trees against the test's own evaluation; kinds by a table. Boundaries:
  divide by zero; the largest finite result and the step past it; a count of 2.0 accepted and
  the next `f64` refused. _Depends on: P6-Q2._
- [ ] **P6-4. The list of features.** _Decision._ Inputs point backwards; a body is consumed
  once; insert, remove, move, suppress. An edit that would break these rules is refused, and
  nothing changes. Decision: section 3's list. The features here are stubs.
  **Oracle:** seeded random edits against a plain model in the test. Tests: an input from
  itself, from the feature just before and just after. _Depends on: P6-3._
- [ ] **P6-5. Undo and redo.** _Decision._ Section 6's shared definitions.
  **Oracle:** after any random edits, `n` undos give definition `n` back, and `n` redos the
  last; an edit after an undo drops the redos. The table and the labels given out never go
  back. _Depends on: P6-4._

### Stage 1: replay

- [ ] **P6-6. Evaluate everything.** Profiles to curves, then extrude and boolean as the first
  two features. No references yet, and no reuse.
  **Oracle:** the same calls made directly on `kernel`: records equal apart from IDs. Box
  volumes by arithmetic. _Depends on: P6-1, P6-4, P4-22, P5-40._
- [ ] **P6-7. Failure.** _Decision._ The four states, and an error that names the feature and
  the input. Decision: blocked, not passed through (P6-Q3).
  **Oracle:** two branches with a fault in one; then suppress it. Every state follows from the
  graph, by hand. _Depends on: P6-6._
- [ ] **P6-8. Run only what changed.** _Decision._ Keep outputs and compare inputs directly.
  **Oracle:** after each of many random edits, partial and full replay give equal records, and
  the features that ran are exactly those reachable from the edit in a graph that the test
  builds. Tests: set a parameter to the value it has: nothing runs. _Depends on: P6-7, P5-6._

### Stage 2: names

- [ ] **P6-9. The corpus of edits.** Written before the code it tests, as task 14b was. Models on
  whole-number coordinates with edits, and for each reference the answer that a person gives:
  bound to these, or which error. Section 5 is the start.
  **Oracle:** axis-aligned boxes as unit cells. A face of the result is a connected patch of unit
  squares, and the plane it lies on says which box side it came from. So the test knows every
  origin, and every set of siblings, without the kernel. _Depends on: P5-9's cells._
- [ ] **P6-10. Origins.** The table in section 4, for faces, edges and vertices.
  **Oracle:** P6-9's cells, for all 2197 box pairs and the three operations; the same when the
  operands are built in another order. _Depends on: P6-6, P6-9._
- [ ] **P6-11. Marks.** For faces and open edges, with vertices where more than three faces meet.
  **Oracle:** by hand for edits 2 and 3; unchanged when every ID is replaced (P6-2). Tests: a
  seam is not a neighbour; a closed edge has none. _Depends on: P6-10._
- [ ] **P6-12. References.** _Decision._ Picking, by ID, in the body before a given feature; the
  rules of section 4; `Lost`, `Ambiguous`, `Indistinct`. Decision: marks of the moment of
  picking, and no scores.
  **Oracle:** P6-9's answers. A picked entity is found again when nothing has changed, for every
  face and edge of every model in the corpus, or was refused when picked. Boundaries: one mark for
  and none against; one of each; none. _Depends on: P6-11._
- [ ] **P6-13. Set, carrier and single; the first features that use them.** Chamfer, then fillet.
  The report of every binding that isn't plain.
  **Oracle:** edits 1 to 3 in full, with volumes by arithmetic; the same when reached by another
  order of edits. Boundary: edit 1 with `len` at 60, at 60 and 100 tolerances (refused), and the
  next `f64`. _Depends on: P6-12, P6-8, F11, F14._
- [ ] **P6-14. Steady numbers.** _Decision._ The table, and its rule for siblings.
  **Oracle:** change a parameter and change it back: every face, edge and vertex with a key has its
  old ID, and no ID ever has two keys, over random edits. _Depends on: P6-2, P6-11._
- [ ] **P6-15. The change report.** For phase 7 and the GPU layer.
  **Oracle:** two bodies, one changed in a known place; moving a vertex changes exactly the faces
  round it; edit 1's split, and back as a merge of IDs into one. Boundary: a coordinate changed by one ulp is a change. _Depends on: P6-14._

### Stage 3: the rest of the first version

- [ ] **P6-16. More features.** One PR for each row: revolve; move and copy; offset and draft;
  shell. Each adds its roles and at least two edits to the corpus: one that follows and one that
  gives up. _Depends on: P6-13, and P4-27, G2, F24, F29 in turn._
- [ ] **P6-18. Saved form.** _Decision._ Section 8. **Oracle:** save, load, evaluate: equal records
  with equal IDs, apart from siblings without a key. A fixture for each version stays in the
  repository and always loads. Tests: a newer version refused by name; a reference to a label that
  isn't there; an input that points forward. _Depends on: P6-5, P6-14._
- [ ] **P6-19. Acceptance.** A part with ten or more features, about 30 parameter changes in seeded
  order, each compared with a fresh evaluation. Every
  binding judged by hand once and then recorded. Then a breaker pass, whose one aim is **a silent
  wrong binding**. _Depends on: P6-15 to P6-18._

Stages 0 and 1 can run beside the features phase. Stage 2 needs booleans. P6-13 is the first task
that needs a blend.

### Later

| Task | What | Closes |
|---|---|---|
| **P6-L1** | Order along the tool's direction, as a further mark: which rim is the entry. For extrusions and part turns; a full turn has only a cyclic order. The same report describes it | Most of `Indistinct` |
| **P6-L2** | References to vertices: the faces round it, in order | Not offered |
| **P6-L3** | Loft and sweep as features, after P4-28 to 30 | Not offered |
| **P6-L4** | Patterns and mirror: names with the copy's number; "in every copy" (F-P1, TR-3) | Not offered |
| **P6-L5** | Neighbours of neighbours as marks. It must be shown not to bind wrongly on the corpus | Part of `Ambiguous` |
| **P6-L7** | Stop early: if a feature ran again and gave an equal body, what follows is reused | Speed |
| **P6-L8, L9** | Drop some kept bodies; save bodies as a cache | Memory, loading |
| **P6-L10** | Independent branches in parallel | Speed |
| **P6-L11** | Measured values as parameters; functions such as `sin` in expressions | Wishes |

## 10. Compared with other systems

Read on 2026-12-12: documentation and forum posts only, no code.

| | Others | Here |
|---|---|---|
| Report of changes | OpenCascade: operations record new, generated, modified and deleted shapes, and naming depends on it ([guide][ocaf]) | The same idea, checked to be complete (P6-1) |
| Finding a selection again | OpenCascade: a stored name that is solved again, and solving can fail (the same guide) | Rules of section 4, with the reason for a failure |
| A trimmed face | Onshape: keeps its identity when it is only cut into, and loses it when split, unless tracked ([staff answer][onshape]) | Found in both cases. The number changes in both (C10) |
| A selection that gives several | Onshape: an operation that expects one uses the first ([library][fs]) | `Ambiguous` |
| Names breaking on edits | FreeCAD: one of two things that held back 1.0. Addressed there, by its own account not finished ([announcement][fc]) | Designed in before the first operation exists |
| Order of evaluation | OpenCascade: a graph from declared arguments and results, with a log of what was touched ([guide][ocaf]) | The same, by comparing inputs |
| truck, fornjot, CGAL | No feature tree found (source to confirm) | |

[onshape]: https://forum.onshape.com/discussion/16911/how-does-the-identity-tracking-rebustness-system-work
[fs]: https://cad.onshape.com/FsDoc/library.html
[fc]: https://www.freecad.org/news/freecad-version-1-0-released/

**Papers.** Opened: Capoyleas, Chen and Hoffmann, *Generic Naming in Generative,
Constraint-Based Design* (Purdue CSD-TR-94-011, revised 1995), and Marcheix, *A Persistent
Naming of Shells* (the PDF's file date is 2006; journal details to confirm). Known only through
them: Kripac's history graph of faces, Chen and Hoffmann on editing, and Raghothama and Shapiro
on when a variant belongs to the same family. Each has to be opened before it is cited in
decisions.md.

## 11. Risks, and what to recheck

1. **A silent wrong binding** is the worst outcome. Every rule leans towards an error, and P6-19's
   breaker pass looks for nothing else.
2. **Too many errors** is the second worst: users would call it fragile. The corpus should count how
   often each answer comes. If `Ambiguous` is common on ordinary parts, do P6-L1 and P6-L5 first.
3. **Operations written without the account.** This is why P6-1 comes before P4-21. It is the one
   part of this phase that can't wait.
4. **Accounts that are complete but wrong,** such as a piece that names the wrong parent. The checker
   can't see that. P6-10's cells can, but only for boxes. Cylinders and blends rest on tests by hand.
5. **Labels are the host's promise.** If a sketcher above gives out new labels every time it solves,
   every name is lost.
6. **Memory:** one body for each feature. Not measured.
7. **Patents.** Naming methods have been patented. One for lofts by Autodesk is shown as
   [expired](https://patents.google.com/patent/US6445388), which Google marks as an assumption.
   No search has been made. The rules here come from the 1994 report and from our own reasoning. The
   owner decides whether that is enough.

**Recheck when the features phase is done:** the words of the real accounts; whether F-QA and F-QB were
answered as recommended; whether P5-6's copy is cheap enough; stage 3's order.

## 12. Questions for the owner

- **P6-Q1. Where do sketches belong?** design.md rules out a sketcher and constraint solving.
  **Recommended:** keep that. The tree gets *profiles*: labelled lines and arcs whose numbers may be
  parameters. "40 wide, centred" is then an expression, and "tangent to both" isn't. A solver can live
  above and set the parameters, as long as it keeps the labels. Alternatives: a solver crate of our own
  beside `history`, later, which changes a non-goal and is a phase in itself; or profiles entirely outside,
  which loses the names of sides, and those carry most references.
- **P6-Q2. A crate of its own?** **Recommended: yes, `history`,** over `kernel`. Alternative:
  in `kernel`, as design.md has it.
- **P6-Q3. After a failed feature: stop or skip?** **Recommended:** what depends on it is blocked, and the
  user may suppress it. Alternative: go on without it by default. More of the model stays visible, and
  later features may be bound to something never designed.
- **P6-Q4. An edge that was split: fillet both pieces?** **Recommended: yes,** and report it. The
  alternative, an error on every split, is safer and would stop edit 1, which users do all the time.
- **P6-Q5. Keep numbers steady across replays?** **Recommended: yes,** with the table. It needs a way to set
  an entity's ID (P6-2), which design.md's "never renumbered" seems to forbid. Section 13 words it. Without
  it, every replay gives new numbers, and phase 7 can reuse meshes only before the first changed feature.
- **P6-Q6. A saved format with a promise?** **Recommended: yes,** for the tree only (section 8). Alternative: no promise until a first release, then this.
- **P6-Q7. May P6-1 go into phase 4's plan now?** **Answered by the owner (2026-12-12): yes.** Recommended: before P4-21. It is small, and adding
  it later is not. Stages 0 and 1 otherwise wait.
- **P6-Q8. A patent search?** **Recommended:** before a release that includes naming, by someone qualified.
  I can't judge it.

## 13. Wording for design.md and plan.md

For approval; nothing has been applied. `text` blocks are today's words, `markdown` blocks the proposed ones.

### 13.1 design.md, Storage and identity

```text
  persistent ID assigned at creation, never reused and never renumbered.
  These survive rebuilds and are what the feature tree
  references. Arena handles are for traversal; stable IDs are for
  persistence.
```

```markdown
  persistent ID assigned at creation, never reused and never renumbered.
  Meshes and selections refer to them. Arena handles are for
  traversal; stable IDs are for persistence. An operation run again makes new
  entities with new IDs, so surviving a *replay* takes the feature tree: it
  recognises what it made before, by name, and gives it back its ID before
  anyone sees the result.
```

This stands beside design-changes.md 2.4 and doesn't change it.

### 13.2 design.md, Feature tree

Replace the section's two paragraphs ("Not implemented in phase 1 ... not a detail.") with:

```markdown
A document is a list of parametric operations. Each takes values, bodies made by
earlier ones, profiles, and references to faces and edges of those bodies. The graph is
read off the inputs, so it has no cycles. A body is consumed once. Evaluating the
document regenerates the bodies; only what an edit can affect is run again.

**Persistent naming.** When the model is rebuilt, each reference must find the face or
edge that the user meant. No scheme is fully robust. Ours prefers an error to a guess.

- A reference stores what made the entity (feature, role, labels in the document), not
  an ID. Every operation reports where each entity of its result came from, and the tree
  carries these origins along through trims, splits and merges.
- Pieces with one origin are told apart by the faces around them and the direction in
  which an edge is used. Positions and sizes are never used. Rejected: scoring the best
  match.
- All pieces of what was picked are taken where a set makes sense. Otherwise, and whenever
  the evidence conflicts, it is an error that lists the candidates.
- The result depends on the document alone, not on the order in which it was edited.

**Failure** of one feature blocks what depends on it, and nothing else. It is never skipped
silently.

**Profiles** are labelled curves whose numbers may be parameters. There is no constraint
solver (Non-goals); one may sit above the kernel.
```

### 13.3 design.md, Serialization

Insert after "Keeping that explicit prevents the JSON from accreting compatibility obligations it was
never meant to carry.":

```markdown
**A document of the feature tree has its own format,** with a version, and later versions
always read it. It holds the steps, not the bodies, so it doesn't depend on the debug
format.
```

### 13.4 design.md, Crate layout and Open questions

- If design-changes.md 2.14 is approved, drop "and later the feature tree" from `kernel`. Otherwise drop
  "feature tree" from the crate's line today. Add at the end of the list:

  ```markdown
  - (phase 6) `history` — parameters, the feature tree, replay and persistent naming;
    over `kernel`
  ```

- Remove from Open questions: "Persistent naming scheme for the feature tree (see Feature tree)".

### 13.5 plan.md

```text
- **Phase 6 — feature tree.** Parametric DAG, replay, persistent naming.
```

```markdown
- **Phase 6 — feature tree.** Parameters, replay, persistent naming, undo, and a saved
  form. Depends on booleans and on the features phase for its blends. The account that every
  operation returns is defined before phase 4's first body. Draft tasks are in
  [drafts/phase-6.md](drafts/phase-6.md), to be rechecked when the features phase is done.
```

P6-1 goes before P4-21, after S0 (P6-Q7, answered yes).

## 14. Contradictions, and needs from other drafts

**Contradictions and gaps**
- **design.md says that stable IDs survive rebuilds.** In the code they don't survive a replay, and PR #12
  doesn't try (section 2; 13.1).
- **design.md says that the tree "can likely start in parallel"** with booleans. phase-features.md puts it after
  the features phase. Both hold in part: stages 0 and 1 can overlap, and the rest can't.
- **phase-5.md's "every loop over entities goes by stable ID"** makes results depend on the numbers, and so on
  how the user got there. Section 6 handles it by saving the table.
- **P5-29 and F1 describe the same report in different words,** and P4-21 reports less than either (section 7).
  All three now point to P6-1 (P6-Q7, answered yes).
- **The existing drafts don't say who defines the report.** P6-1 does, before all three.

**Needs from the phase 4, 5 and features drafts:** the gaps in section 7's table; P5-6's copy to share
geometry; P5-29 to give an intersection edge its operand faces, by ID.

**Needs from phase-7.md**
- A mesh for each face, kept by the face's `StableId`, and shared points for each edge, kept by the edge's. The
  change report says which shapes are the same; P7-26 also compares the edges' points before it keeps a mesh.
- The caller keeps the ID of the body's feature output beside the mesh: two outputs in one tree share many IDs.
- Not to treat an equal ID as "unchanged". The geometry behind it may have moved. Only *same* in the report means
  that.

**Answers to wgpu.md**
1. *Which IDs were kept, split, merged or lost?* The change report says so (section 6, P6-15). An ID in both
   evaluations was kept, and is marked same or changed. A removed ID comes with the IDs that took its place: none is
   lost, several is split, and two old IDs with one new ID are a merge. It is a hint for display, not a binding.
2. *Does a rebuilt but unchanged face keep its `StableId`?* **Yes,** if P6-Q5 is answered as recommended (section 4,
   P6-14), and the report marks it same, so W-10 can skip it. The exceptions are pieces of one face: a piece whose
   neighbours changed gets a new ID, and so do pieces with equal marks whenever their feature runs again. Those are
   uploaded again. If P6-Q5 is refused, only bodies that weren't run again keep their IDs.

**Needs from wgpu.md**
- Picking to return a `StableId` of a face or an edge, and which output it was in. `history` turns that into a
  reference, or into `Indistinct`.
- A selection kept as a reference and not as an ID, if it is to survive an edit that changes the number.
