# README guide

How README.md is laid out and written, so changes keep it consistent. Change
this guide in the same PR as any change to that layout.

## Purpose

The README is the front page. A reader should learn three things in under a
minute: what rcad is, what works today, and how to try it. Detail belongs in
docs/: [usage.md](usage.md) for the API, [STATUS.md](STATUS.md) for progress,
[plan.md](plan.md) and [design.md](design.md) for where it is going. Link to
them rather than copy them.

## Sections, in order

1. **Header.** Centred block with:
   - the name;
   - a one-line description;
   - badges: CI, licence, Rust edition, status, OpenSSF Best Practices;
   - a row of doc links.
2. **Warning callout** (`> [!WARNING]`) saying the project is experimental.
   Remove it only when the owner says rcad is ready for use.
3. **Pitch.** One paragraph on what rcad is, then a short bold-led list of
   principles. Each principle must be true of the code today.
4. **At a glance.** A feature table with these markers:
   - ✅ done;
   - 🚧 in progress: at least one task merged or under way;
   - 🔜 planned with tasks, none started;
   - 💤 later, not yet decomposed.

   Third column: the phase or track it belongs to.
5. **Status.** What works today, what is experimental and what is not
   there yet, in a few lines, then the current focus. A table of areas, each
   marked by its score in PROGRESS.md: Works from 85%, Mostly works from
   60%, Partial below that, Missing at 0, with a short note.
   Above the table, centred: the score badge (`docs/progress/score.svg`),
   then the treemap, one tile per feature, light and dark
   (`docs/progress/map-light.svg` and `map-dark.svg` in a `<picture>`),
   both linking to [PROGRESS.md](PROGRESS.md), and a short key to the
   colours. Below the table, a link to PROGRESS.md for the evidence, the
   score and the known gaps.
6. **A first body.** One small Rust example, run as a doctest (see below).
7. **Try the examples.** Commands for the runnable examples, each in its own
   `bash` block, followed by their real output in a `text` block.
8. **How it fits together.** A Mermaid diagram of the crates and their
   dependencies, the crate table, and the planned crates.
9. **Roadmap.** A Mermaid diagram of phases and tracks, with arrows for real
   dependencies only, plus one or two lines on what can run in parallel.
10. **Building and testing.** The exact commands CI runs, each in its own
   `bash` block.
11. **Contributing and licence.**

## Rules

- **Code that runs.** Every Rust block in the README is a doctest, hooked in
  by `#[doc = include_str!("../../../README.md")]` in
  `crates/topology/src/lib.rs`. Untagged and `rust` blocks are compiled and
  run. Mark anything that is not Rust (`bash`, `text`, `mermaid`). After
  changing the example, break one assertion and check that the doctest fails.
- **Output is real.** Paste output from an actual run. If it is shortened,
  say so in the text before it.
- **Keep the example short.** At most about 40 lines. Longer walkthroughs
  go in usage.md, which also runs as doctests.
- **Update with the work.** When a task changes what works, the same PR
  updates the feature table and, if needed, the diagrams. When a phase
  starts, its row and its roadmap node get 🚧. When it completes, both get
  ✅.
- **Progress comes from PROGRESS.md.** A feature's state is written only in
  the table in [PROGRESS.md](PROGRESS.md), and each rests on a cited test.
  `crates/topology/tests/progress_map.rs` works the treemaps, the badge,
  the score and each area's word in the status table out from that table,
  and fails if any differs. Run it with `RCAD_UPDATE_PROGRESS=1` to rewrite
  the pictures. When a PR changes what a feature does or how it is tested,
  it updates the row, the pictures, and the area's line in the Status table
  if that changes too.
- **No numbers that go stale.** Test counts, task tallies and the
  progress score live in STATUS.md and PROGRESS.md, not here. For live
  progress, link to STATUS.md on `gpullela/dev`, where work lands first.
- **Links are absolute.** The published packages carry this README, and a
  package page cannot follow a relative link. Link to files as
  `https://github.com/oakprow-labs/rcad-kernel/blob/main/...` (`tree/main`
  for folders), and load pictures from
  `https://raw.githubusercontent.com/oakprow-labs/rcad-kernel/main/...`.
  `crates/topology/tests/package_contents.rs` checks this, and that the files
  exist. The pictures therefore show `main` on every branch.
- **Renders on GitHub.** Use only GitHub-flavoured Markdown: tables,
  callouts, Mermaid, and plain HTML for centring and `<picture>`. No images
  that need hosting outside the repository: the progress pictures are SVG
  files in `docs/progress/`, written by the test above.
- **Prose style.** Plain and short. Present tense for what exists, future
  for what is planned, and never describe planned work as done.
