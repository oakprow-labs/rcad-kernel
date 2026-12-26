## PR #361 — 2026-12-22

Licence: rcad moves to the PolyForm Shield License 1.0.0. This replaces the choice recorded for PR 347.

- **Chose: PolyForm Shield 1.0.0, unmodified, in `LICENSE`.** The `Required Notice:` line is in `NOTICE`. The manifests keep `license-file = "LICENSE"`, since the SPDX list has no identifier for Shield. We call rcad source available, not open source. GP's words (2026-12-22): "maybe lets switch rcad and voco to polyform shield" and "so then we change to source available (not OSS)".
- **In effect:** anyone may use, change and share rcad for any purpose, except to provide a product that competes with it or with a product the licensor or its affiliates provide using it. The licence text decides. The Anti-Hypocrite Exclusion goes: Shield has no bar on named providers or on model training, and no reservation of text-and-data-mining rights.
- **Earlier commits and releases keep the licence they were published under.** History is not rewritten.
- **Rejected: staying on Apache 2.0 with the exclusion.** It lets anyone outside the excluded providers build a competing product (the author's own reason).
- **Rejected: PolyForm Small Business 1.0.0.** It limits use by company size rather than by competition (the author's own reason).
- **Rejected: a `Licensor Line of Business:` line.** It would keep the noncompete for a line of business after the licensor stops providing it. GP has named none (the author's own).
- **Not changed:** the dependency allow list in `deny.toml`, and `CLA.md`.

Revisit: if GP wants an open source licence again, a lawyer objects, or outside contributions open (CLA section 2 grants recipients wider rights than Shield); change `LICENSE`, `NOTICE`, the README and `TRADEMARKS.md`. A later change does not reach copies already received.

Sources: [PolyForm Shield 1.0.0](https://polyformproject.org/licenses/shield/1.0.0) ([plain text](https://polyformproject.org/licenses/shield/1.0.0.txt)); [PolyForm Small Business 1.0.0](https://polyformproject.org/licenses/small-business/1.0.0); [SPDX licence list](https://spdx.org/licenses/); [Cargo manifest, license fields](https://doc.rust-lang.org/cargo/reference/manifest.html#the-license-and-license-file-fields); [the earlier licence text](https://github.com/oakprow-labs/rcad-kernel/blob/86e37829d39e221e08af99b5f9d9eb23850772cf/LICENSE); [docs/decisions/PR-347.md](https://github.com/oakprow-labs/rcad-kernel/blob/gpullela/dev/docs/adr/0347-apache-2-0-with-anti-hypocrite-exclusion.md).

Edit (2026-12-26): replaced. rcad moves from the PolyForm Shield License 1.0.0 to the GNU Affero General Public License, version 3 only (`AGPL-3.0-only`), for every crate. The decision file of the PR that makes the change records it. Commits and releases published under Shield keep it.
