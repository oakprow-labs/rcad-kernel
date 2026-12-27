## PR #33 — 2026-12-13

Geometry is saved as a closed enum of records, one per trait, each built back
through its shape's constructor. Rejected: downcasting through `Any`, which
fails silently for unregistered types, and the `typetag` crate, which relies on
linker tricks.

A record holds constructor inputs, so normalized 3D shapes come back equal
within tolerance. Rejected: storing the fields bit for bit, which would need a
second, looser path past the constructors' checks.

`serde` is an optional feature of `geometry`. Rejected: a required dependency,
which every user of the kernel would build.

Edit (2026-12-12): The date is in UTC. Entries from #34 on use the local date,
2026-12-12, so they look older than this one though they came after it.

Edit (2026-12-12): "From #34 on" above should read "the other entries":
#28 and #29 use the local date too.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/33; crates/geometry/Cargo.toml:11 and :17 (serde optional, behind the `serde` feature); docs/design.md:591-595 (the serde JSON representation of geometry records); crates/geometry/src/line.rs:84 and crates/geometry/src/circle.rs:99 (the `as_any` hooks that downcasting would use). The `typetag` and bit-for-bit rejections are the author's own, with no source.
