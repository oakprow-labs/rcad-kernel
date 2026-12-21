# A wgpu layer over tessellation (draft)

> **Draft. Not approved.** docs/design.md and docs/plan.md change only when the
> owner approves the text. Task labels (`W-*`) are provisional, not plan
> numbers. design.md lists rendering as a non-goal today, so nothing here can
> start before question W-Q1 is answered.

Written against `main` at `86ab0bf`. What it needs from [phase-7.md](phase-7.md)
(the mesh) and [phase-6.md](phase-6.md) (naming and change reports) is in
section 8, with the tasks that meet it.

"(source to confirm)" marks a claim not checked against a published source. The
facts about wgpu and WebGPU that were checked are in section 10, with links and
dates.

## 1. Where things stand

**What exists.** No mesh and no rendering code. `topology` gives each entity a
`StableId`, a non-zero `u64` unique among bodies that share one `IdSource`. CI
builds the kernel's libraries for wasm32 and iOS and runs tests on Linux, macOS
and Windows (PR #74). The kernel builds with no third-party code unless `serde`
is turned on.

**Goal.** A Rust crate, here called `render`, that takes the meshes `tessellate`
produces, puts them on the GPU with [wgpu](https://docs.rs/wgpu), draws faces and
edges, and says which face or edge is under a pixel. A host application (macOS,
Windows, Linux, iOS, browser) supplies the window and calls it.

**First version.** Whole bodies, opaque faces in one lit colour per entity, B-rep
edges as lines of constant pixel width, picking of faces and edges, highlighting.

**Non-goals.**
- Windows, surfaces, event loops, camera controls, gizmos, text, scene files.
- Photorealism: textures, shadows, physically based materials.
- Changing a body. The crate reads meshes and never sees a `Body`.
- WebGL2. Its limits allow no storage buffers (F6), and it is a second shader
  path to test.
- Tessellating on the GPU (W-Q4).

## 2. Decisions

Each is proposed. D1 and D2 are the owner's, as W-Q1 and W-Q2.

| # | Chosen | Rejected |
|---|---|---|
| D1 | A layer above `tessellate`. No kernel crate depends on it | wgpu behind a feature of `tessellate`. CI uses `--all-features`, so every job would build it |
| D2 | This repository, but a Cargo workspace of its own, in `render/` | A member of the kernel's workspace: seven CI jobs would build wgpu. A separate repository: the mesh type will still be changing, and each change would need two PRs |
| D3 | The caller passes its own `wgpu::Device`, `Queue` and target view. The crate re-exports `wgpu`, so both sides agree on the version | Owning the device and window, which pulls in a windowing crate and makes embedding in another renderer impossible |
| D4 | wgpu features chosen by name: `std`, `wgsl`, `vulkan`, `metal`, `dx12`, `webgpu` | The defaults, which add `gles`, a best-effort backend we would not test |
| D5 | One origin per body, in `f64`. Vertices are `f32` offsets from it | `f32` world coordinates. See section 3 |
| D6 | 32-bit float depth, with near at 1 and far at 0 in perspective views | The usual direction, which spends most of the float's precision next to the camera |
| D7 | Each vertex carries a 32-bit **slot**. A table on the CPU maps slots to entities | The `StableId` itself: shaders have no 64-bit integers without an optional feature (source to confirm). `PRIMITIVE_INDEX`: optional, and its own docs warn it can be slow (F5) |
| D8 | Picking draws slots into an integer image around the cursor and reads it back | Casting a ray on the CPU. It needs a search tree for every mesh, and can't select what the user sees as a 3-pixel line. It stays the **oracle** in tests |
| D9 | Edges are quads, widened in the vertex shader to a width in pixels | Line primitives: no width setting in the API, and no depth bias allowed (F7) |
| D10 | Tests compare images with closed-form answers | Stored reference images as the main check. They differ between drivers, and say "changed", not "wrong" |
| D11 | Errors are typed and found before wgpu is called: sizes and limits are checked against `Device::limits()` | Relying on wgpu's validation, which reports through a handler on the caller's device, not through a `Result` |

**On D7 and identity.** A slot stands for `(BodyKey, kind, StableId)`. `BodyKey`
is the caller's own number for one placed body. It is needed because IDs from
unrelated `IdSource`s may be equal, and because one body may be shown twice.
Slot 0 means nothing. Slots are internal, like arena handles; callers see only
keys and `StableId`s.

**On D8 and time.** Reading back is asynchronous, and in a browser it cannot
block (F8). So a pick is a request and a later answer. A slot may be reused in
between, so the request keeps the slot table it was drawn with, and the answer
says which revision of the body it refers to.

**On D3 and errors.** The host owns the device, so the host installs the
uncaptured-error and device-lost handlers. The crate never replaces them: there
is one of each, shared with the host's own code. After a lost device the host
makes a new one and uploads again from the CPU meshes, which are the source of
truth.

## 3. Precision at large coordinates

`f32` has 24 significant bits. At 1 km from the origin, design.md's largest
model, neighbouring values are 0.06 mm apart. Tessellation is asked for 0.001 to
0.1 mm. World coordinates in `f32` would therefore be visibly wrong, and would
shake as the camera moved.

**The rule.** For a body with origin `o` and half-extent `R` (its largest
coordinate distance from `o`):
- Each vertex is stored as `f32(p - o)`, subtracted in `f64`. The rounding error
  is at most `R * 2^-24` in each coordinate.
- Each frame, `o - eye` is computed in `f64`, rotated into view space, and only
  then rounded. The shader never sees a world coordinate.

Where a body *is* no longer matters, only how big it is:

| `R` | Largest error per coordinate |
|---|---|
| 1 m | 0.00006 mm |
| 10 m | 0.0006 mm |
| 100 m | 0.006 mm |
| 1 km | 0.06 mm |

**When it shows.** A pixel covers about a thousandth of the viewing distance, so
the error reaches one pixel only when the eye is closer than about `R / 17000`:
0.06 mm from a surface of a 1 m part, or 6 cm in a 1 km model. The first version
accepts that and reports the bound, so the caller can compare it with its chord
tolerance.

**Why one origin per body, not per face.** Two faces share the points of their
common edge. With one origin, equal `f64` points become equal `f32` points, so a
watertight mesh stays watertight. With an origin per face they can round
differently and open hairline cracks. W-13 is the later fix for very large
bodies.

**Rejected: two `f32`s per coordinate,** subtracted in the shader. It holds
about 48 bits, but doubles the position data, and relies on the compiler not rearranging the
arithmetic. Whether WGSL forbids that was not confirmed (source to confirm).

## 4. Data on the GPU

**Vertex**, 28 bytes, interleaved: position (3 x `f32`), normal (3 x `f32`), slot
(`u32`). Indices are `u32`. Faces don't share vertices with each other, because
their normals and slots differ; they share positions exactly. Packing normals
into 4 bytes would save 8 of the 28, and waits for a measurement.

**Edge**: one instance per segment of the edge's polyline: two points and a
slot. Four vertices per instance are made in the shader. The polyline is the one
both faces were built on, so lines lie on the mesh's own edges.

**Style table**: a storage buffer with a colour and flags for each slot. Hover
and selection change a few bytes there and never touch a mesh.

**Limits.** wgpu's default limits give buffers up to 256 MiB and storage bindings
up to 128 MiB (F6). That is about 9.5 million vertices, or 22 million triangles,
in one body. Over the limit is `RenderError::BodyTooLarge`, with the size and the
limit. A later stage splits the buffers.

**Updates.** First version: a changed body is uploaded whole, and the old buffers
are dropped once the new ones exist, so a failed update leaves the old picture.
Later (W-10): only changed faces, in a range with spare room. That needs
tessellation to say which faces kept their triangles.

**Silhouettes.** A cylinder's outline is not a B-rep edge, so it isn't in the
mesh. The first version leaves it out: shading shows the shape. Later (W-12), a
pass over the slot and depth images marks pixels where either jumps. Rejected
for now: finding contour edges from normals for every view, which costs CPU work
each frame and gives ragged lines on coarse meshes.

**Seams and smooth edges.** A cylinder's seam is a B-rep edge, but users don't
expect to see it. It is drawn only if the caller asks. That needs a flag from
tessellation (section 8).

## 5. Targets

| Target | Backend | First version | Tested how |
|---|---|---|---|
| macOS | Metal | yes | CI runner's GPU; wgpu's own CI runs GPU tests on hosted macOS runners (F9) |
| Linux | Vulkan | yes | Software Vulkan (Mesa's lavapipe) |
| Windows | DX12 | yes | WARP, the software adapter in Windows |
| Browser | WebGPU, wasm32 | builds | Later, W-11: a browser test in CI |
| iOS, iPadOS | Metal | builds | By hand. wgpu itself only checks that iOS compiles (F9) |
| 32-bit Linux | none | no | The kernel's i686 job covers the mesh code |

**Browsers.** WebGPU is on by default in Safari on iOS 26 and macOS 26. Chrome on
Linux supports some GPUs only, and Firefox on Linux is limited to Nightly (F10).
Without WebGPU, the host gets no adapter and must say so; there is no fallback.

**A missing adapter fails a test, never skips it.** A GPU test that skips itself
looks like a pass. Because `render/` is its own workspace, a machine without a
GPU can still run every kernel test.

## 6. Licence, dependencies and cost

**Licence.** wgpu 31.0.1 is MIT or Apache-2.0. Its own cargo-deny list at that
tag allows Apache-2.0, BSD-2-Clause, BSD-3-Clause, ISC, MIT, Unicode-3.0 and
Zlib, with no licence exceptions (F2). Every one is on ours, so **deny.toml
should need no change**. This is wgpu's statement about its own lock file, not a
check of ours: W-1 runs `cargo deny` before anything is built on it.

**Size of the tree.** This would be by far the kernel project's largest
dependency. `wgpu` brings `wgpu-core`, `wgpu-hal`, `wgpu-types` and `naga` (the
shader compiler), and platform bindings: `ash` for Vulkan, the `objc2` family for
Metal, `windows` for DX12, `web-sys` and `wasm-bindgen` for browsers (F3).
wgpu's list of duplicate versions it tolerates shows that our
`multiple-versions = "warn"` would print warnings.

**Compile time.** Not measured: this draft was written without building, and no
published figure was found. W-1 measures it. In the kernel's workspace, seven CI
jobs would pay it: `check`, two in `test`, `test-i686`, and three in `build`. In
its own workspace, only its own jobs do.

**Upkeep.** wgpu makes a breaking release about every three months (F1), and
wgpu types are in our public API (D3), so each one breaks our callers too.
Proposal: pin one major version, and upgrade when a host needs it or twice a
year, whichever is first. `.gitignore` excludes `Cargo.lock`, so an unpinned
minor update can reach CI unannounced; W-Q3 asks about that.

**Nothing else is needed.** No windowing, maths or image crate. Matrices are a
few lines. Bytes are written with `to_le_bytes`, so there is no `unsafe`. Tests
need something to wait on a future; on native, polling the device does it.

## 7. Tasks

In plan.md's format. Each is meant to be a 20-30 minute review.

### First version

- [ ] **W-1. Empty crate, and what it costs.** _Decision._
  `render/` with its own `Cargo.toml` and workspace, depending on wgpu with D4's
  features. No drawing. Record in decisions.md: the number of crates, clean and
  incremental build times on one named machine, and the result of `cargo deny`
  with the repository's `deny.toml`.
  - **Decision:** where the crate lives (D2), with the rejected places.
  - **Tests:** builds for macOS, Linux, Windows, wasm32 and iOS. `cargo tree` of
    the kernel's workspace is unchanged.
  - **Stop and ask** if a licence is outside the list.
  - New dependency: flagged at the top of the PR.

  _Depends on: W-Q1, W-Q2, W-Q3._

- [ ] **W-2. Pack a mesh, with no GPU.** _Decisions._
  Pure functions from a tessellated body to vertex bytes, index bytes, edge
  segments, origin, error bound (section 3) and slot table.
  - **Decision:** one origin per body (D5). **Decision:** slots (D7).
  - **Oracle:** decode the bytes in the test and add the origin back in `f64`.
    Every point is within the stated bound; equal input points give equal bytes.
  - **Boundaries:** a body exactly at the buffer limit is accepted (`<=`), and
    one vertex more is `BodyTooLarge`, tested with a small made-up limit. The
    largest slot. An empty mesh. A box at the origin and one 1 km away give the
    same bytes when both positions are exact in `f64`.

  _Depends on: W-1, P7-9a (the mesh and what a viewer needs)._

- [ ] **W-3. The view.** _Decision._
  Eye, direction, up, and orthographic or perspective projection, in `f64`, to
  the `f32` matrices the shader takes for one body.
  - **Decision:** depth direction (D6).
  - A zero direction, an up vector parallel to it, or a near distance that isn't
    above 0 (`>`) is a typed error.
  - **Oracle:** project points with `f64` formulas written out in the test.
    Moving eye and body together by 1 km changes no matrix, when the sums are
    exact.

  _Depends on: W-1._

- [ ] **W-4. Headless test device.**
  Test support only: get a named software or hardware adapter, draw to a
  texture, and read it back. Rows in the copy are padded to 256 bytes (F8).
  No adapter is a failure, not a skip.
  - **Tests:** clear to a colour and read it. Image widths whose rows are
    exactly 256 bytes, one pixel less and one more.
  - CI needs a new job, so it needs the owner's approval first (W-Q3).

  _Depends on: W-1._

- [ ] **W-5. Upload a body and draw its slots.** _Decision._
  `Scene::insert`, `replace` and `remove` by `BodyKey`, and one pipeline that
  draws faces into an `R32Uint` image. Slots come before shading because the
  result has a right answer. The format can't be multisampled (F4), so this
  pass is drawn with one sample.
  - **Decision:** errors found before wgpu is called (D11).
  - **Oracle:** for a box and a cylinder, the test intersects a ray through each
    pixel's centre with the planes and the cylinder in closed form, and names the
    nearest face. The images must agree except where the 3x3 neighbourhood's
    rays disagree with each other. The test also limits how many pixels are
    excused. The chord tolerance is under a tenth of a pixel.
  - **No cracks:** no background pixel inside a closed body's outline, from many
    fixed directions, at the origin and 1 km away.
  - **Boundaries:** `replace` with an unknown key, `insert` with a used one.

  _Depends on: W-2, W-3, W-4._

- [ ] **W-6. Lit faces and the style table.**
  The colour pass: one light fixed to the camera, 4x multisampling, and a colour
  per slot.
  - The inside of an open body is drawn in a second colour, so a flipped face is
    visible. Nothing is culled.
  - **Oracle:** a plane's colour is the lighting formula worked out in the test,
    within 1 in 255 plus the target's rounding. Changing one slot's style changes
    that face's pixels only, as the slot image names them.

  _Depends on: W-5._

- [ ] **W-7. Edges.** _Decision._
  Constant-width lines in both passes, pulled slightly towards the eye so that
  they aren't lost in the faces. Seams are off by default.
  - **Decision:** quads, not line primitives (D9).
  - **Oracle:** the projected edge of a box, in closed form. A pixel centre
    nearer than half the width less half a pixel is on the line; one beyond half
    the width plus half a pixel is not.
  - **Hidden edges stay hidden:** no back edge shows through a box, including a
    plate whose thickness is near the pull distance.
  - **Boundaries:** an edge along the view direction, one crossing the near
    plane, and a segment of zero length.

  _Depends on: W-5._

- [ ] **W-8. Picking.** _Decision._
  Given a pixel and a radius, the edge or face there, as `(BodyKey, kind,
  StableId)` with the body's revision. Only the area around the pixel is drawn.
  - An edge within the radius (`<=`, between pixel centres) wins over a face. The
    nearest edge wins; at equal distance, the lowest slot.
  - **Decision:** slot image against CPU rays (D8).
  - **Oracle:** W-5's closed-form rays for faces, and W-7's projected edges.
  - **Boundaries:** an edge at the radius, just inside and just outside; a pixel
    at the image's corner; background; a body replaced or removed between the
    request and the answer; two bodies with equal `StableId`s.

  _Depends on: W-7._

- [ ] **W-9. An example, and the guide.**
  `examples/render_to_image`: a body in, an image out, with no window. It
  writes PPM, which needs no crate. A section on hosting the crate: device,
  handlers, resizing, lost devices.

  _Depends on: W-6, W-7, P7-12 (the early stage)._

### Later

Not sized. Each is a paragraph now, and is broken down when it is reached.

- **W-10. Update by face.** Upload only the faces whose triangles changed.
  Oracle: the image and the decoded buffers equal a full upload's. _Needs: P7-26
  (re-tessellate only what changed). P6-15's change report makes it faster._
- **W-11. Browser tests.** Run W-5's and W-8's tests in a headless browser with
  WebGPU. Needs a CI change and a tool choice.
- **W-12. Silhouettes** from the slot and depth images (section 4).
- **W-13. Very large bodies.** Split one into chunks, each with its own origin,
  with shared edge points rounded the same way in both. Also lifts the buffer
  limit.
- **W-14. Vertices as pick targets,** and the point on the surface under the
  cursor. The image gives an approximate point; the exact one is tracks.md's
  closest-point query (N2).
- **W-15. Section planes, transparency, hidden-line views.** Only if a host asks.
- **W-16. iOS and iPadOS by hand,** on a device, with a checklist. Needs a host
  app, which is outside this repository.

**Order.** W-1; then W-2, W-3 and W-4 side by side; then W-5; then W-6 and W-7;
then W-8 and W-9. The early tessellation stage (planes and cylinders, TR-7) is
enough for the whole first version. Splines change the meshes, not this crate.

## 8. Needs from other drafts

**From phase-7.md.** The mesh must give the following. Section 8 there answers each
one: P7-6 and P7-9a for the first version, P7-21 to P7-23 for poles, P7-26 for
unchanged faces. Three come in another form: each face has its own point and
triangle lists; an edge has `same_face` and an angle, and this crate picks the limit
for smooth; and the host supplies the revision. This crate doesn't use `(u, v)`.
1. Positions and unit normals in `f64`. Normals belong to a face's own vertices
   and point out of the solid, with `same_sense` applied. At a pole the normal is
   still finite and unit length.
2. Triangles counter-clockwise seen from outside.
3. The triangle and vertex range of each face, with the face's `StableId`.
4. One polyline for each edge, with the edge's `StableId`. Its points are **the
   same `f64` values**, bit for bit, as the vertices both faces use. Watertight
   drawing depends on this.
5. For each edge, whether it is a seam (the same face on both sides), smooth or
   sharp.
6. Vertex points with their `StableId`s. Only W-14 needs them.
7. A revision for each body, and later the list of faces whose triangles are
   unchanged since a named revision.
8. A bounding box of the mesh, or cheap access to its points to compute one.
9. The chord tolerance used, so that the error bound can be compared with it.
10. No wgpu types, no `f32`, and no shared layout with the GPU.

**From phase-6.md.** P6-15's change report answers the first, and P6-14 the second
(yes, if P6-Q5 is answered as recommended).
1. After a rebuild, which IDs were kept, split, merged or lost, so that the host
   can carry a selection over. This crate doesn't follow names itself.
2. Whether a rebuilt but unchanged face keeps its `StableId`. If not, W-10
   uploads everything on each replay.

**From tracks.md and phase-5.md.** Nothing for the first version.

## 9. Risks

- **Drivers differ.** Two correct GPUs disagree on boundary pixels. D10's
  excused band handles that; if it must grow, that is a finding, not a tweak.
- **Software adapters aren't GPUs.** CI can pass on lavapipe and WARP and fail on
  a phone. Only W-16 covers that.
- **wgpu's pace.** About four breaking releases a year, with types in our API.
- **Scope creep.** A renderer attracts requests that a kernel doesn't. The
  non-goals in section 1 belong in design.md for that reason.
- **Review time** taken from phases 4 and 5. Nothing in those phases waits for
  this crate.
- **Panics.** The kernel promises none over FFI. wgpu has calls that panic on
  fatal errors, and an unhandled device error may be one (source to confirm).
  D11 avoids our causing one; it can't promise for the driver.

## 10. Facts checked

All read on 2026-12-12.

| # | Fact | Source |
|---|---|---|
| F1 | Newest version 31.0.1, published 2026-12-05. MIT OR Apache-2.0. Needs Rust 1.87. Breaking releases about every three months | [crates.io](https://crates.io/crates/wgpu), [README](https://docs.rs/crate/wgpu/latest) |
| F2 | Allowed licences in wgpu's cargo-deny file at the 31.0.1 tag, with no licence exceptions | [.deny.toml](https://github.com/gfx-rs/wgpu/blob/v31.0.1/.deny.toml) |
| F3 | Direct dependencies, platform table, and default features (`dx12`, `gles`, `metal`, `std`, `vulkan`, `webgpu`, `wgsl`, `web`). Vulkan, Metal, DX12 and WebGPU are first class; OpenGL and WebGL2 are best effort | [README](https://docs.rs/crate/wgpu/latest), [features](https://docs.rs/crate/wgpu/latest/features), [wgpu-hal](https://docs.rs/crate/wgpu-hal/latest), [naga](https://docs.rs/crate/naga/latest) |
| F4 | `R32Uint` can be drawn to, with no multisampling. `Depth32Float` can be multisampled 4x | [format.rs](https://github.com/gfx-rs/wgpu/blob/v31.0.1/wgpu-types/src/texture/format.rs), `guaranteed_format_features` |
| F5 | `PRIMITIVE_INDEX` is optional, on some hardware only, and may hurt performance. `SHADER_F64` is native and Vulkan only | [Features](https://docs.rs/wgpu/latest/wgpu/struct.Features.html) |
| F6 | Default limits: buffer 256 MiB, storage binding 128 MiB. The WebGL2 preset has no storage buffers and no compute | [Limits](https://docs.rs/wgpu/latest/wgpu/struct.Limits.html) |
| F7 | Depth bias must be 0 for line and point topologies. The pipeline description has no line width | [MDN](https://developer.mozilla.org/en-US/docs/Web/API/GPUDevice/createRenderPipeline) |
| F8 | Waiting for the device is refused on WebGPU (`PollError::CantWait`). Rows in texture-to-buffer copies are multiples of 256 bytes. Uncaptured errors go to a handler; one device-lost callback per device | [Device](https://docs.rs/wgpu/latest/wgpu/struct.Device.html), [constant](https://docs.rs/wgpu/latest/wgpu/constant.COPY_BYTES_PER_ROW_ALIGNMENT.html) |
| F9 | wgpu's CI runs GPU tests on hosted Linux (with Mesa's `libvulkan_lvp`), Windows (with WARP and Mesa) and macOS runners, and tests on wasm32. iOS is only checked for compiling | [ci.yml](https://github.com/gfx-rs/wgpu/blob/trunk/.github/workflows/ci.yml), [install-mesa](https://github.com/gfx-rs/wgpu/blob/trunk/.github/actions/install-mesa/action.yml) |
| F10 | Browser support | [WebGPU implementation status](https://github.com/gpuweb/gpuweb/wiki/Implementation-Status) |
| F11 | `force_fallback_adapter` asks for a software adapter only. WARP runs without a GPU and, from Windows 10 version 1709, supports Direct3D 12 | [wgpu](https://docs.rs/wgpu/latest/wgpu/type.RequestAdapterOptions.html), [Microsoft](https://learn.microsoft.com/en-us/windows/win32/direct3darticles/directx-warp) |
| F12 | The `noop` backend does nothing except create and map buffers. It can test uploads, not pictures | [NoopBackendOptions](https://docs.rs/wgpu/latest/wgpu/struct.NoopBackendOptions.html) |
| F13 | `cbindgen` 0.29.4 and `uniffi` 0.33.0 are MPL-2.0. `wasm-bindgen` 0.2.130 is MIT OR Apache-2.0 | [cbindgen](https://crates.io/crates/cbindgen), [uniffi](https://crates.io/crates/uniffi), [wasm-bindgen](https://crates.io/crates/wasm-bindgen) |

Not confirmed: that Ubuntu's `mesa-vulkan-drivers` package contains lavapipe
(wgpu's CI downloads its own Mesa build instead); the three points marked
"(source to confirm)" above.

**Prior art.** `truck`, which design.md already names, has a wgpu renderer:
[truck-rendimpl](https://crates.io/crates/truck-rendimpl), Apache-2.0, last
released 2024-09-20. Its code was not read, and nothing here comes from it.

## 11. Proposed text

### design.md, Non-goals

```text
- Any UI, app shell, or rendering beyond producing tessellation output
```

```markdown
- Any UI or app shell: windows, input, camera controls, scene files
- Rendering in the kernel. Its crates stop at triangle meshes. Drawing those
  meshes is a separate, optional crate that no kernel crate depends on (see
  Rendering boundary)
```

### design.md, Rendering boundary

design-changes.md 5.6 holds the merged text of the whole section. This file's parts
of it, with their reasons, are below. The first paragraph:

```text
The kernel exposes tessellation output (triangle meshes) only. No `wgpu`
types or GPU-specific data appear in `numeric`, `geometry`, or `topology`.
Deferred to phase 3+.
```

```markdown
The kernel exposes tessellation output (triangle meshes) only. No `wgpu`
types or GPU-specific data appear in any kernel crate, `tessellate` included.

**The render layer.** `render` draws those meshes with `wgpu`. It is optional,
sits above `tessellate`, and has its own Cargo workspace in this repository, so
building or testing the kernel never builds `wgpu`. It reads meshes, never
bodies. The host application owns the window, the device and the camera's
controls. Entities are reported by stable ID. Vertices are `f32` offsets from an
`f64` origin for each body, so a body's distance from the world origin costs no
precision. Rejected: `wgpu` as a feature of `tessellate`, and a member of the
kernel's workspace, because both make every kernel build pay for it.
```

The second paragraph, if W-Q4 is answered as recommended:

```text
When picked up: WebGPU (and `wgpu`) has no hardware tessellation-shader
stage, so "GPU tessellation" means compute shaders, not a fixed-function
pipeline stage. Target is curvature-adaptive compute-shader patch
evaluation — denser sampling where a patch curves more. A fixed-density
compute grid, or CPU-side adaptive subdivision, are acceptable simpler
stand-ins for a first version.
```

```markdown
Tessellation runs on the CPU, in `f64`, and is adaptive: denser where a surface
curves more. The same mesh is drawn, picked from and written to files. Rejected
for now: evaluating patches in compute shaders, the only form of GPU tessellation
WebGPU allows. It works in `f32`, can't share edge points exactly with a mesh
made on the CPU, and can't feed file export. It may return as a display-only
refinement if CPU tessellation proves too slow.
```

### design.md, Crate layout

After the `tessellate` entry:

```markdown
- (later, in its own workspace) `render` — draws tessellated bodies with `wgpu`,
  and picks faces and edges; over `tessellate`. Not part of the kernel
```

### plan.md, later phases

phase-7.md section 12 has the phase 7 line. After it:

```markdown
- **Render layer — optional.** Meshes on the GPU with `wgpu`, edges, picking by
  stable ID. Separate workspace. Needs the first stage of tessellation only.
```

W-1 to W-9 go into plan.md when the first tessellation stage is done, under
plan.md's own rule against sizing tasks before the code they need exists.

### Workflows and root Cargo.toml

`.github/workflows/` is protected, so this is a request, not a change. One new
job, on Linux, Windows and macOS, running format, clippy, tests and `cargo deny`
inside `render/`, plus builds for wasm32 and iOS. The root `Cargo.toml` gets
`exclude = ["render"]`.

## 12. Questions for the owner

- **W-Q1. May this exist?** design.md rules out rendering beyond tessellation
  output. **Recommended: yes,** as an optional layer outside the kernel, with
  section 11's text. The kernel's own promise doesn't change: no GPU types, and
  no new dependency. The alternative is to leave it to each application, which
  would then have to redo the precision, picking and watertight-edge work that
  depends on our mesh.
- **W-Q2. Where does it live?** **Recommended:** this repository, in a workspace
  of its own. Move it to its own repository once the mesh type is stable or it
  has contributors of its own. A separate repository now is the cleaner boundary,
  at the price of paired PRs.
- **W-Q3. May CI get a job for it, and may its `Cargo.lock` be committed?** Both
  touch protected files (`.github/workflows/`, `.gitignore`). **Recommended: yes
  to both.** Without the job, the image tests run only on this machine. Without
  the lock file, a new wgpu release can break CI with no change of ours. The
  kernel's own lock file can stay ignored.
- **W-Q4. Drop GPU tessellation as the target?** design.md names compute-shader
  evaluation as where rendering should go. **Recommended: yes, drop it** as the
  target and keep it as a possible later refinement, for the reasons in section
  11.
- **W-Q5. What did "binding" mean?** This file reads it as the Rust layer over
  wgpu. A **C or JavaScript interface to the kernel** is different work, and
  nothing in plan.md covers it, though design.md says the kernel "is consumed
  over FFI". It would add:
  - **C:** a crate with opaque handles, error codes with a message, rules on who
    frees what, and a guard so that no panic crosses the boundary. It needs
    `unsafe`, which the kernel has avoided. Swift can call it.
  - **JavaScript:** a `wasm-bindgen` wrapper that returns meshes as typed arrays.
    A web page could then draw them with any library, without our wgpu layer.
  - **Tools:** the usual generators for C headers and Swift, `cbindgen` and
    `uniffi`, are MPL-2.0 (F13), which CLAUDE.md doesn't allow. The header would
    be written by hand, or the owner would make an exception for a build tool.

  **Recommended:** keep them separate. If the first host is a Rust application,
  do this layer first. If it is a Swift or web application, do the FFI first,
  since neither can use a Rust API. Which is it?
- **W-Q6. Which host and platform comes first?** It decides what is tested by
  hand and whether W-11 or W-16 moves up. **Recommended:** macOS, since that is
  the development machine.
- **W-Q7. When?** **Recommended:** after the early tessellation stage, one task
  at a time, behind phases 4 and 5. Until then the STL file from that stage is
  enough to look at results.

## 13. Contradictions found

1. **design.md against itself.** Non-goals exclude rendering, but Phasing has
   "tessellation/rendering" in phase 4+, and Rendering boundary says what to
   build "when picked up". plan.md's phase 7 says "then rendering".
   design-changes.md 2.1 and 5.3 repeat it without changing the non-goal.
   W-Q1 settles all of them.
2. **The boundary's list is short.** It names `numeric`, `geometry` and
   `topology` only, so wgpu in `nurbs`, `kernel` or `tessellate` would not break
   its letter. Section 11 says "any kernel crate".
3. **Mesh only, yet GPU tessellation.** Evaluating patches on the GPU needs
   surfaces there, not triangle meshes, so the section's target contradicts its
   first sentence (W-Q4).
4. **Phase numbers.** design.md defers rendering to "phase 3+", plan.md to phase
   7, and phase-features.md considers moving tessellation to 8. This file avoids
   numbers where it can.
5. **FFI.** design.md describes a kernel consumed over FFI. No FFI crate exists
   and no phase plans one (W-Q5).
