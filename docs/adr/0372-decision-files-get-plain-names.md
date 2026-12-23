# 372. Decisions files move to docs/adr with plain names

Status: accepted, 2026-12-23.

## Context

Decisions files were named `docs/decisions/PR-<number>.md`, as set in PR #254
and PR #256. The name did not say what was decided, so finding a decision meant
opening files or knowing its pull request. The project owner decided to give
them plain names in `docs/adr/`.

## Decision

- A decisions file is `docs/adr/<number>-<plain-name>.md`. The number is the pull
  request's number, zero-padded to four digits, so files sort in order. This
  replaces the naming from PR #254 and PR #256.
- New files have the headings Status, Context, Decision, Rejected and
  Consequences. Older files keep the heading and text they were written with.
- All 279 numbered files moved and kept their numbers. The two files from before
  the initial commit have no number and keep their names.
- Old text is unchanged except for 23 link targets in 11 files, which had to
  follow the move. Old names in plain text and in link texts stay:
  `PR-59.md` is now the file here that starts with `0059-`.
- Where the design, the plan, the older log, the changelog and the status file
  name the old folder or a file in it as the place to look, they now name the
  new one. Changelog lines that say what older pull requests did stay.
- The "Decisions log" rule in `CLAUDE.md` names the new path and headings.

## Rejected

These alternatives are the author's own; no source gives them.

- Numbering the files 1, 2, 3 without regard to the pull request. Two open
  branches could take the same number, and old mentions of `PR-<number>.md` would
  no longer lead to a file.
- Rewriting the old names in the text of old files. The files are append-only,
  and the number already leads to the new file.
- Leaving a pointer file at each old path. That keeps 281 extra files only for
  old links.
- Giving the two unnumbered files the number 0000. Two files would share it.

## Consequences

- Links to `docs/decisions/` on a branch stop working. Links to a fixed commit
  still work.
- A branch that still adds a file under `docs/decisions/` has to move it when it
  meets this change.
- The file system no longer stops two files from sharing a number, because their
  names can differ.
- Revisit: if a number is ever used twice; add a test that reads `docs/adr/` and
  fails on a repeated number or a name that does not fit the pattern.

Sources: [PR #254](0254-one-entry-file-per-pull-request.md) and
[PR #256](0256-move-old-entries-to-their-own-files.md), the naming this replaces.
