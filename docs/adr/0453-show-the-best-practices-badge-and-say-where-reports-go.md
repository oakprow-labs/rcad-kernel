# 453. Show the Best Practices badge and say where reports go

Status: accepted, 2026-12-27.

## Context

rcad has a project entry on the OpenSSF Best Practices site, number 18856. The README did not show its badge, and neither the README nor CONTRIBUTING.md said how to report a bug or ask for a feature. SECURITY.md said there were no release numbers, although `v0.7.0` is tagged and `main` is at version 0.8.0.

## Decision

- Show the badge after the status badge, and add it to the badge list in docs/readme-guide.md.
- Send bugs and feature requests to GitHub issues, and security problems to the private route in SECURITY.md.
- Point to the "Tests" section of CLAUDE.md for the test rules.
- Support only the latest commit on `main`; earlier versions get no patches.

## Rejected

- Copying the test rules into CONTRIBUTING.md: two copies could drift apart (the author's own).
- Listing the supported release numbers in SECURITY.md: the list would need an update at each release, and no earlier version is patched (the author's own).
- Adding issue templates: they live under `.github/`, outside this change (the author's own).

## Consequences

- The badge image is served by bestpractices.dev, as other header badges are served from outside the repository.
- Cheap to reverse: each change is a few lines of prose.
- Revisit: a release line gets patches of its own, or the crates are published; change "Supported versions" in SECURITY.md.

## Sources

- https://www.bestpractices.dev/projects/18856
- https://github.com/oakprow-labs/rcad-kernel/issues
- https://github.com/oakprow-labs/rcad-kernel/blob/main/SECURITY.md
- https://github.com/oakprow-labs/rcad-kernel/tree/v0.7.0
