## PR #3 — 2026-12-11

Parameter domains are always finite, so `Line` and `Plane` are bounded.
Rejected: infinite domains, which put infinities into bounding boxes.

Domain checks are exact and callers clamp. Rejected: applying the linear
tolerance, which is a length and has no fixed meaning in parameter space.

`derivatives` returns every order up to the one requested, capped at 16 in
the shared containers. Rejected: no cap, where a bad order from an FFI caller
panics or exhausts memory; and a cap per shape, which a new shape can forget.

`Surface::normal` follows `S_u × S_v`. Rejected: always outward from solid
material, which depends on the face using the surface.

`Line` and `Plane` parameters are distances in mm, with directions
normalized. Rejected: letting the direction's length scale the parameter.

`Line` and `Plane` reject a length or side below linear tolerance at
construction. Rejected: accepting them and leaving `validate()` to find them.

`GeometryError` is local to `geometry`. Rejected: a shared kernel error
type, revisited as the `Tolerance` entry asked; two crates' errors still have
no variant in common.

Edit (2026-12-15): Sources (lines as of ebcd628): https://github.com/oakprow-labs/rcad-kernel/pull/3; crates/geometry/src/derivatives.rs:8 (`MAX_DERIVATIVE_ORDER`) and :12 (`UnsupportedDerivativeOrder`); crates/geometry/src/curve.rs:29 and crates/geometry/src/surface.rs:33 (order cap doc); crates/geometry/src/surface.rs:44 (`normal`, S_u × S_v) and crates/geometry/src/plane.rs:76; crates/geometry/src/line.rs:29 (normalized direction) and :73 (`ExtentBelowTolerance`); crates/geometry/src/error.rs:7 (`GeometryError`); docs/design.md:496-500 (order cap of 16). The rejected options are the author's own, no source.
