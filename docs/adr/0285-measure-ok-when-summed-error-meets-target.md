## PR #285 — 2026-12-15

Chosen: a shell or body returns `Ok` when the summed face errors are `<=` the whole target (the final test in `total()`); the `ErrorNotReached` payload is then always above the target, and `<=` matches the per-face rule. Rejected: sharing the target by what each face reaches, which needs a second measuring pass (enhancements option 2); also rejected: leaving the documented behaviour, under which a body could miss a target its summed error meets (the author's own reasoning).
Revisit: if callers want slack from easy faces given to hard ones, add a second pass in `sum()`; internal, no API break.

Sources: issue https://github.com/oakprow-labs/rcad-kernel/issues/280; `total()` in crates/topology/src/measure.rs; the per-face rule in docs/usage.md; the option list it replaces in docs/enhancements.md ("A shell or body can miss its target with an error that meets it", removed here because this PR takes it up).
