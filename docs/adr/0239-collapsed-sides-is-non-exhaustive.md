## PR #239 — 2026-12-14
`CollapsedSides` is `#[non_exhaustive]`, built with `CollapsedSides::new(v_start, v_end)` and `Default`, per the owner. Rejected: leaving the public fields open to struct literals, because a type that may grow (more collapse information) would break every caller. A breaking change to API already on dev, flagged in the PR.
Revisit: if collapsed sides stay two numbers for good; the type could go back to plain fields in construct/src/revolution.rs, at the cost of breaking callers that already use `new`.

Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/239; crates/construct/src/revolution.rs:34-36 (`Default` and `#[non_exhaustive]` on `CollapsedSides`) and :46 (`CollapsedSides::new`); crates/construct/tests/collapsed_sides.rs (tests of `new` and `default`); docs/test-changes.md:744 (owner decision, breaking change). The rejected public fields open to struct literals are the author's own, no source.
