## PR #231 — 2026-12-14

CI runs rustdoc with warnings as errors in the `check` job, and the suite in release mode in one Linux job. Rejected: release runs on every platform, which adds several jobs for the same case counts; a separate rustdoc job, which would not be covered by a required check.
Revisit: if a release-only fault shows up on another platform; add `--release` entries in .github/workflows/ci.yml. Cheap.


Edit (2026-12-15): Sources (lines as of 8bdfeb4): https://github.com/oakprow-labs/rcad-kernel/pull/231; .github/workflows/ci.yml:113-116 (`Rustdoc` step in the `check` job, `-D warnings`); .github/workflows/ci.yml:270-284 (`test (release)` job, nextest and doctests with `--release`). The rejected release runs on every platform and separate rustdoc job are the author's own, no source.
