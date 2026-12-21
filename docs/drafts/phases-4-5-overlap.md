> Note (2026-12-12): phase 1 and phase 2 are done, phase 3 has tasks 21 to 26, 23a and 30 done. The phase 4 tasks and the shared tracks are in plan.md since PR #105 and PR #107; where they differ from this file, plan.md holds. Task 20 chose a per-face `same_sense` flag (`Face::same_sense`, `Body::set_face_sense`). See docs/STATUS.md.
>
> **Draft, not approved.** Revised after the phase 4 and 5 drafts were reconciled with [tracks.md](tracks.md). Labels are the drafts' provisional ones, not plan numbers.

# Phases 4 and 5: where the two drafts overlapped

The [phase 4](phase-4.md) and [phase 5](phase-5.md) briefs were written in
parallel by two planners who could not see each other's work. Where both could
claim a task, [tracks.md](tracks.md) section 1 ("Tasks that two drafts could
claim") now says who owns it, and both files follow it. That table is a
recommendation: TR-8 in tracks.md asks the owner to approve it.

## Settled, and where

- **Who creates `kernel`.** S0 (tracks.md), so phases 4 and 5 can start in either
  order and neither waits for the other.
- **Reversal.** P4-2 reverses curves and p-curves, nothing else. Subtraction
  inverts a body with S1 (tracks.md): every face's sense is flipped and every
  loop reversed, in one step. P5-29 depends on S1. One face is not reversed on
  its own. Phase 4 has no surface reversal task.
- **Sphere, cone, torus.** The geometry track has them: G5, G6, G7. P4-27 uses G5 to G7 and P5-56 to P5-59 use them.
- **Exact conics to NURBS.** P4-1 converts `Line` and `Circle`, and `Ellipse`
  once G3 adds it. P5-60 uses P4-1 for its tests.
- **Per-entity tolerance.** T1 to T3 (tracks.md) come before any body. P4-21
  depends on T1 and T2, so phase 4's bodies are built with it. P5-12 depends on
  T1, and P5-19 on T1 and T2.
- **Body transform.** G2 (tracks.md). P5-10 uses it, and so do tests.
- **Face sense.** Task 20 is done: a per-face `same_sense` flag. The old claim
  here, that reversing a face is only a flag flip, was wrong. Flipping the flag
  alone makes `validate()` report `WrongLoopWinding`, because the loops still
  run the old way. And a single face cannot be reversed alone, since its
  halfedges would then run the same way as its neighbours' (S1).
- **Other tasks that both could claim**, with their owner:

  | Task | Owner |
  |---|---|
  | Operator that removes a face and leaves free halfedges | B3 |
  | Genus operator (KFMRH) | P4-20. P5-7 never makes it |
  | Split an edge | P5-5 |
  | Sew two free edges | P5-7 if P5-1 chooses sewing; otherwise R2 writes it |
  | Fitting a p-curve at its edge's parameter | S7 |
  | Closed-form p-curves | G4. P5-12 uses them |
  | Winding of every loop | S8. P5-8 is dropped |
  | A solid is the right way out | S9. P5-30 uses it |
  | Which shell is a cavity | V1 stores it. P5-47 keeps only containment |
  | Finding creases | P4-5. R5 uses it |
  | Volume and area, for callers | M1. P5-9 stays in test support, as an oracle must not use the code it judges |

## Still open

- **P5-30 and S9 before V1.** Settled: S9 also returns each shell's signed volume,
  and P5-30 asks for it first, so a negative shell in a boolean's result is a
  cavity (`VoidResult`) and not a fault.
- **Where P5-47 lives.** Settled: in `kernel`, as a function of its own that
  `validate()` does not call.
- **When P5-54 happens.** Settled: after phase 5's first version, and the features
  phase waits for it.
- **Questions that both phases lean on**, in design-changes.md: Q4 (P4-26a), Q5,
  Q7, Q8, Q9 and Q10. The tasks assume the recommendations.
- **Citations.** Both planners listed papers from memory without opening them.
  Both files still say "(source to confirm)" for each. Each must be checked
  against its text before it goes in decisions.md.
