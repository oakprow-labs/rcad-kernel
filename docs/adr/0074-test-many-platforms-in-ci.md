## PR #74 — 2026-12-12
- CI tests on Linux, macOS, Windows and 32-bit Linux, and builds the libraries for wasm32, aarch64 Linux and iOS/iPadOS (aarch64-apple-ios). Rejected: waiting until an FFI crate exists, since platform bugs (64-bit `usize` assumptions, software `mul_add` without FMA, CRLF checkouts) are cheaper to catch while the code is small.
- `.gitattributes` forces LF on checkout. Rejected: normalizing line endings inside the golden-file tests, which would hide a real CRLF in output.
Revisit: if a platform's runner time becomes a burden, drop it to a nightly schedule; if an FFI crate needs a target that hosted runners can't build, add `cross` there.

Edit (2026-12-13): PR #195 changed how these platforms are run: tests use cargo-nextest at opt-level 1, split by crate group on macOS, i686 and Windows, and a prose-docs-only PR skips the test and build jobs. The platform list here is unchanged; the runner-time concern in the Revisit line was met by splitting, not by a nightly schedule. See PR #195 and PR #196.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/74; .github/workflows/ci.yml:208-214 (macOS and Windows test matrix); .github/workflows/ci.yml:237 (`test-i686`); .github/workflows/ci.yml:294 (wasm32, aarch64 Linux and aarch64-apple-ios builds); .gitattributes:1-4 (`* text=auto eol=lf`); crates/nurbs/src/chord_area.rs:66 (`mul_add`, the software-FMA concern); https://github.com/oakprow-labs/rcad-kernel/pull/195; https://github.com/oakprow-labs/rcad-kernel/pull/196. The rejected options are the author's own.
