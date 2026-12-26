# 415. rcad is licensed under AGPL-3.0-only

Status: accepted, 2026-12-26.

## Context

rcad was under the PolyForm Shield License 1.0.0 (PR #361), which is not an open source licence. There is no file format crate. `docs/design.md` calls the `serde` JSON of `records` and `topology` a debug and test format, not a persistence format, and gives the feature tree's document, which is not built, its own versioned format.

## Decision

- Every crate is licensed under the GNU Affero General Public License, version 3 only (`AGPL-3.0-only`). `LICENSE` is the unmodified text. The manifests use `license = "AGPL-3.0-only"`.
- Each crate directory holds a symbolic link to the root `LICENSE`, so that `cargo package` puts the text in the crate's package.
- The rcad file format will be licensed under Apache-2.0 only, when it is made. Nothing changes licence for it now: `crates/records`, and saving and loading in `topology`, are AGPL-3.0-only like the rest.
- Commits and releases already published keep the licence they were published under.
- The dependency allow list in `deny.toml` and `CLA.md` are unchanged.

In effect: anyone may use, change and share rcad, including commercially. A work based on it that is conveyed to others must be licensed as a whole under the AGPL, with its source (sections 5 and 6). A modified version that users interact with over a network must offer them its source (section 13). Each contributor grants a patent licence (section 11). The licence text decides.

## Rejected

- Staying on PolyForm Shield 1.0.0. It bars providing a competing product, so it is not an open source licence (the author's own).
- `AGPL-3.0-or-later`. It lets a recipient choose a later version of the licence, whose text is not yet known (the author's own).
- Apache-2.0 for the crates. It does not require the source of a derived work to be offered (the author's own).
- Moving `crates/records` to Apache-2.0 now. It depends on `geometry`, `nurbs` and `numeric`, which are AGPL-3.0-only, so a program using it would still take in AGPL code (the author's own).
- A copy of the licence text in each crate directory. Eleven copies can drift apart (the author's own).

## Consequences

- A program that links rcad and is given to others cannot be distributed as closed source under this licence.
- `CLA.md` section 2 grants every recipient of the software a licence to each contribution that is wider than the AGPL. No outside contribution exists today.
- On a checkout without symbolic link support, a crate's `LICENSE` is a small text file that holds the path to the root file.
- A file format crate that is to be used under Apache-2.0 alone cannot depend on the AGPL crates.

Revisit: a later licence change would touch `LICENSE`, the `license` line of the root `Cargo.toml`, `NOTICE`, `README.md`, `TRADEMARKS.md` and `docs/design.md`; a file format crate would set its own `license` in its `Cargo.toml` and carry its own `LICENSE`.

## Sources

- [GNU AGPL version 3](https://www.gnu.org/licenses/agpl-3.0.html) ([plain text](https://www.gnu.org/licenses/agpl-3.0.txt))
- [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0)
- [GNU licence list, on compatible licences](https://www.gnu.org/licenses/license-list.html)
- [SPDX AGPL-3.0-only](https://spdx.org/licenses/AGPL-3.0-only.html)
- [Cargo manifest, license fields](https://doc.rust-lang.org/cargo/reference/manifest.html#the-license-and-license-file-fields)
- [PolyForm Shield 1.0.0](https://polyformproject.org/licenses/shield/1.0.0)
