# 428. The owner's co-author line on every commit, and no AI line anywhere

Status: accepted, 2026-12-26.

## Context

`CLAUDE.md` had fallen behind how the project works. It banned co-author trailers, while the project's commits carry the owner's. Its one exception was an AI trailer on release commits. Its release steps did not name the `nightly-good-*` tag that the `main gate` job needs.

## Decision

- Every commit written for the project ends with the owner's co-author line. Merges that GitHub makes do not. No AI line, footer or link is added from now on, releases included.
- The release steps name the nightly's tag, what is merged before the nightly starts, and who merges and tags.
- A branch never loses a check or something the kernel can do. When a test cannot stay under its name, someone who did not write the change checks by planting faults that everything it caught is still caught. A dropped check, a changed answer or removed behaviour is the owner's to decide. A test's name holds no version number or count, so that it need not be renamed.
- A branch is brought up to date with its base when it conflicts, not each time it is behind. The merge queue tests the rest.
- The limit of three open PRs covers `main` only. The owner is the reviewer, not the assignee.
- Stress shards stay within what the machine allows.

## Rejected

- Keeping the AI trailer on release commits. The owner decided against it on 2026-12-26.
- Taking old trailers out of the history. It needs a rewrite of published commits.
- Letting a replaced test go when its author says that nothing is lost. An independent check of seven replaced tests, in this project and a sister one, found one whose replacement missed a fault.

## Consequences

- The release steps, the reviewer rule and the PR limit now match how the project already works; docs/plan.md still names the old limit in two places. Nothing in CI enforces the ban on AI lines or the check of lost tests: they rest on the rules and the review.
- Replacing a test costs one more check.
- Revisit: if the nightly no longer makes the tag that `main` needs; the release steps in `CLAUDE.md` change with it.

## Sources

- `.github/workflows/ci.yml`, job `main gate`, and `.github/workflows/nightly.yml`, job `tag`.
