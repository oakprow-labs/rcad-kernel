# rcad

## Working from the plan

- docs/plan.md is the task queue. Pick the next unchecked task whose
  dependencies are all checked.
- At most three open PRs into `main` at a time. After opening the third, stop.
  PRs into the development branch have no count limit.
- If no task has all its dependencies met, stop.
- When you stop, say why — which condition halted you and what you're
  waiting on.
- Check the task's box in docs/plan.md as part of the same PR.
- A task marked BLOCKED stays blocked until I unblock it. Never retry a
  rejected approach on your own.
- When multiple PRs have pending feedback, address them oldest first unless
  I say otherwise.
- Every task is sized for a 20-30 minute review. If a task grows past that while you work on it, split it and open two PRs rather
  than one large one. A task that can't be reviewed properly is worse than a
  task not done.
- After opening or updating a PR, check CI before reporting the task done.
- Request `gpullela` as reviewer on every PR. The account that opened it is the
  assignee.
- Every commit you write ends with my co-author line, exactly once:
  `Co-authored-by: Gourav Pullela <41987728+gpullela@users.noreply.github.com>`.
- No AI attribution anywhere, releases included: no co-author line that names an
  AI, no "Generated with" footer, no session link.
- If your branch conflicts with its base, merge the base into it and resolve the
  conflicts. Say so in the PR.
- From phase 2 on, open a PR into `main` only when every task of the current
  phase is done. For a large phase I may decide that 30-50% of it is enough:
  that call is mine, so ask, and wait until I say so. Until then, work lands on
  the development branch through its own PRs.
- A PR that completes a phase or track also updates the README's markers
  (feature table and roadmap diagram), as docs/readme-guide.md says.
- Before opening that PR into `main`, freeze the development branch: merge
  nothing more into it until I have merged the `main` PR. Then stress-test
  the frozen commit (breaker agents on the phase's new code, the full suite
  in release on CI, mutation checks) and open the PR from it. The freeze is a
  rule you keep, not a branch protection.
  - Split the stress test into parallel shards: one agent per area or input
    range (for example range boundaries, values at the threshold, random
    sweeps, agreement between callers), each running its cases in a release
    build, within what the machine allows. One agent working through a million
    cases in turn is the slowest part of the freeze.
  - Other work continues on side branches cut from the frozen commit. Their
    PRs into the development branch may open but stay unmerged.
  - The one exception is a fix for something the stress test or my review
    finds. It lands through its own PR, and the stress test reruns on the
    new commit.
  - The PR into `main` needs a `nightly-good-*` tag on its exact head commit.
    Only the scheduled nightly makes one, so everything for the release,
    docs/STATUS.md and CHANGELOG.md included, is merged before that run starts,
    and nothing after it. If it fails, fix the cause and wait for the next one.
  - I approve and merge the PR into `main`, and a release tag needs my yes.
  - Once I merge into `main`, the freeze ends: merge `main` back into the
    development branch by PR, then take the waiting PRs oldest first.
    One with conflicts is brought up to date and its CI checked again; for the
    others the merge queue does that.

## Status

- Read docs/STATUS.md before starting work.
- Every PR into main updates docs/STATUS.md in the same PR, and its
  description says what changed there.
- Numbers in STATUS.md, such as the test count, come from running the
  command on the PR's final commit. Never estimate or carry them forward.

## README

- Follow docs/readme-guide.md when changing README.md. It sets the layout,
  and requires that Rust examples run as doctests.

## Decisions log

- When you make a non-obvious design choice, reject an approach, or hit a
  dead end, record it in its own file, docs/adr/<number>-<plain-name>.md.
  The number is the PR number, zero-padded to four digits. The name is a few
  plain lower-case words, joined by hyphens, that say what was decided, for
  example docs/adr/0059-own-filtered-exact-orientation.md. One file per PR.
  Add it in a follow-up commit after opening the PR, so the number exists.
- Format: `# <number>. <title>`, then `Status: accepted, YYYY-MM-DD.` (or
  `proposed`, or `superseded by ADR <number>`), then `## Context`,
  `## Decision`, `## Rejected` and `## Consequences`. Conclusions only —
  don't write out your reasoning. Older files keep the heading and text they
  were written with. Where they name `PR-59.md`, look for the file that
  starts with `0059-`.
- Where a choice could reasonably go the other way later, add a line
  `Revisit: <what would make us change it>; <where and how the change would
  be made>` under `## Consequences`. A decision that is cheap to reverse says
  so; one that is not names what it would cost.
- To add to or correct the file of an earlier PR, leave its text and name as
  they are and append a paragraph: `Edit (YYYY-MM-DD): ...`.
- Several tasks in docs/plan.md carry an explicit decision, not just code —
  seam representation, whether `Edge` is a distinct arena type, where
  p-curves are stored. When a task names a decision, `## Rejected` must
  include the alternative you rejected. A decision with no recorded
  alternative is not a decision, it's a default.

- A known limit or a possible improvement that no task covers goes in
  docs/enhancements.md too, in the same PR: what the limit is, when it would
  matter, the options with the recommended one first, and the PR it came
  from. Remove an entry when a task takes it up.

## Tests that go away

- A branch never loses a check or something the kernel can do. An existing test
  stays beside the new ones if it still passes.
- If a test cannot stay under its name, someone who did not write the change
  checks, by planting faults, that everything it caught is still caught. A
  dropped check, a changed answer or removed behaviour is mine to decide.
- No version number or count in a test's name.

## Protected files

Do not create, modify, or delete any of these without asking first. They
define how work is governed and reviewed, so changing them changes the rules
rather than the code.

- docs/design.md
- docs/plan.md — *except* checking the box of a task you completed, which is
  part of the loop. Adding, removing, reordering, rescoping, or rewording
  tasks requires asking.
- .github/workflows/ — anything under it. If a task appears to need a
  workflow change, stop and say so.
- deny.toml
- clippy.toml, rustfmt.toml, .config/nextest.toml
- `[workspace.lints]` and `[profile.*]` in the root Cargo.toml
- .gitignore
- tests/MANIFEST.lock, once it exists

Never bypass a check: no `[skip ci]`, no disabling a workflow, no weakening
a lint config to make something pass.

## Dependencies

Dependencies must be MIT, Apache-2.0, BSD-2, BSD-3, ISC, Zlib, or
Unicode-3.0. deny.toml enforces this and a copyleft dependency (GPL, LGPL,
AGPL, MPL) will fail CI. Check the licence before adding, not after.

This kernel should stay near-dependency-free. Ten lines of our own code beats
a crate for anything small.

## Publishing

- Never publish a crate, to crates.io or any other registry. That includes
  placeholder releases to reserve a name.
- The crates to be published are named `rcad-<folder>` and set
  `publish = true`: numeric, geometry, records, nurbs, topology, fit,
  construct, intersect and kernel. Test support (shape-checks, test-bodies)
  keeps `publish.workspace = true`, and the root Cargo.toml keeps
  `publish = false`. Ask me which of the two a new crate is.
- `publish = true` only allows a publish. Nothing is published without my yes.
- When to publish, and what a new published crate is called, are mine to
  decide. Don't propose published names or prepare a release unless I ask.
- Names inside the repo are separate. Use the name the docs give. If they give
  none for something like a new crate, suggest one and ask me first.

## Prior art

Other CAD kernels — OpenCascade, truck, fornjot, CGAL and others — are
reference material, not source material.

- Do NOT copy or adapt their code.
- Do NOT paste their comments verbatim. A comment is authored prose and
  carries the same copyright as the code around it.
- DO read their design rationale: docs, commit messages, issue threads, blog
  posts, and the reasoning inside comments. Restate any relevant conclusion
  in your own words in the PR's decisions file, with attribution — e.g.
  "OpenCascade represents seams explicitly; ACIS avoids them. We chose X
  because Y."
- Implement algorithms from the papers cited in docs/design.md, not from
  someone's implementation of them.

Nothing here is enforced by CI. It rests on you following it.

## Flag in the PR body

These are allowed, but call them out explicitly at the top of the PR
description. Do not bury them in the diff.

- **A new dependency.** Name it, why it's needed, and its licence.
- **Any change to an existing test** — weakened assertion, changed expected
  value, removed case. Explain why in docs/test-changes.md. A dropped check or a
  changed answer waits for my yes (see "Tests that go away").
- **`#[ignore]` or `#[should_panic]`** added to a test. A skipped test is a
  failing test with the alarm switched off.
- **`#[allow(...)]` or `#![allow(...)]`** suppressing a lint. Say which lint
  and why the suppression is correct rather than convenient.
- **`unsafe`.** This kernel is consumed over FFI; every `unsafe` block needs
  a safety comment.
- **`unwrap()` / `expect()` / `panic!` in library code.** The design calls
  for `Result`-returning APIs. Panics are for genuine internal invariant
  violations, not error handling.
- **Any deviation from docs/design.md.** If the design turns out to be wrong,
  that's a finding worth having — say so rather than quietly implementing
  something else.

## Stop and ask

Stop and say why, rather than proceeding, when:

- A task seems to require copying code from another CAD kernel
- A task cannot be completed without touching a protected file
- docs/design.md is ambiguous, or appears to contradict itself or the plan
- A task is larger than roughly a 20-30 minute review and cannot be split
  into tasks that are not
- A test fails for a reason you don't understand
- CI fails for a reason that isn't obviously your change

Stopping with a clear explanation is always a better outcome than proceeding
on a guess.

## Tests

- Write tests before the implementation. A PR where the tests were clearly
  written to match code that already existed is worse than no tests.
- Behavioural tests go in the crate's `tests/` directory and exercise the
  public API. Inline `#[cfg(test)]` modules only for internals the public
  API can't reach.
- Every PR that adds or changes behaviour includes tests for it. If a task's
  text doesn't mention tests, that's an omission in the plan, not permission
  to skip them.
- Test the boundary, not the middle. For anything with a threshold, include
  cases exactly at it, just under, and just over — and make the `<` vs `<=`
  choice explicit. Cases an order of magnitude away from the threshold prove
  almost nothing.
- Test the properties the design doc states, not just the happy path:
  transitivity, symmetry, and behaviour across the stated dynamic range.
- When a test fails, fix the code. Changing the test to match the code is a
  finding that needs flagging, not a fix.

## Project

(Build, test, and layout notes go here once there's code.)
