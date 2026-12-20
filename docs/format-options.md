# Open CAD exchange format: design options

Status: planning only. Nothing here is built, prototyped or promised. This document lays out the options for a
new, open, fast and reliable CAD exchange file format, recommends one direction, and lists what the owner (GP)
must decide. No format name is proposed here.

## 1. Clean-room rule, goals and non-goals

### 1.1 Clean-room rule

GP, 2026-12-20: "from scratch, clean room, don't wanna touch step".

This design is made without reference to any existing CAD exchange standard of the ISO 10303 family.
Concretely, while preparing this document:

- no standard text, schema or schema-language file of that family was opened, read, searched or quoted;
- no archived code in this repository that dealt with such a format was opened, searched or checked out;
- no library or tool that implements such a format was used as a reference, and no documentation about such a
  format was consulted;
- no entity names, entity hierarchy or file layout from such a format were used as a template.

The design comes from three places only: this repository's own crates (`records`, `topology`, `geometry`,
`nurbs`, `numeric`), openly licensed general-purpose serialisation and 3D formats, and the published NURBS and
B-rep literature. Every source is logged in section 10 with URL and terms. If a source turns out to describe a
format of that family, it is dropped and the drop is noted there. Anyone implementing from this document
should keep the same rule, so the format can be shown to be an independent creation.

### 1.2 Goals

| Goal | What it means in practice |
|---|---|
| Reliable | A reader never panics or reads out of bounds on hostile input; every file either loads to a valid body or fails with a typed error naming the cause. |
| Fast | Opening a large model is limited by disk or memory bandwidth, not parsing. Large arrays are read in place or in parallel without per-element decoding. |
| Unencumbered | No patent or copyright restriction on reading, writing or implementing the format, by anyone, for any purpose, with no fee and no registration. |
| Round-trip fidelity | Write then read gives back the same body: geometry bit for bit where the in-memory type keeps its inputs (splines, p-curves), within the documented tolerance elsewhere, exactly the same stable IDs. |
| Streaming | A producer can write, and a consumer can start using, a file without holding all of it in memory. |
| Small diffs, versionable | Saving an unchanged part twice yields identical bytes; changing one face changes a small, local region of the file, so version control and content-addressed stores behave well. |
| Deterministic | Same model in, same bytes out, on every platform, so a file can be hashed and compared. |
| Extensible without breakage | New entity kinds and attributes can be added, and old readers know what they are skipping. |

### 1.3 Non-goals

- Replacing rcad's in-memory model. The format is a way to save and move bodies, not an editing database.
- Carrying parametric history, constraints or feature trees in the first version. The extension mechanism
  (section 5) leaves room; the core stays B-rep plus metadata.
- Carrying drawings, PMI, simulation meshes or manufacturing data in the core.
- Being a rendering format. Meshes are an optional cache (section 2.4), never the authoritative geometry.
- Human-friendly hand editing. A text view for debugging is wanted; hand authoring is not a goal.
- Compatibility with any existing CAD file format. Converters, if any, are separate projects and are outside
  this document.

## 2. What the format must represent, and how rcad maps to it

The sources of truth are the existing record types. Today `topology::BodyRecord`
(`crates/topology/src/record.rs`) is "a whole body as plain data", entities refer to each other by `StableId`,
and geometry is saved as the types of the `records` crate. The existing doc comment says the serde JSON form
"is for debugging and tests only: it carries no promise that a later version of this crate can read it". A
real format is exactly the thing that promise is missing.

### 2.1 Mapping table

| Concept | rcad source | Format content | Notes |
|---|---|---|---|
| Body | `BodyRecord`, `BodyKind` (`Solid`, `Sheet`; `#[non_exhaustive]`) | One body block: kind, last-ID watermark, entity tables | Kind must be an open numeric code so new kinds do not break old readers. |
| Vertex | `VertexRecord`: id, position `Point3`, outgoing halfedge, optional tolerance | Columns: id, x, y, z, outgoing, tolerance (with presence bits) | Millimetres. |
| Halfedge | `HalfEdgeRecord`: id, origin, twin, next, prev, edge, optional parent loop, optional `Curve2Record` | Columns of IDs plus a p-curve reference | Loop and p-curve are present together or not at all (the loader enforces this with `LoopWithoutPcurve` / `PcurveWithoutLoop`). The format must not be able to express the illegal half. |
| Edge | `EdgeRecord`: id, one halfedge, `CurveRecord`, optional tolerance | Columns of IDs plus a curve reference | Trimming of the 3D curve is the curve's domain. |
| Loop | `LoopRecord`: id, face, `BoundaryRecord` (`Vertex(id)` or `HalfEdges(id)`) | Columns: id, face, boundary kind, boundary id | A loop that is a single vertex (a pole of a sphere, say) is a first-class case. |
| Face | `FaceRecord`: id, shell, outer loop, inner loops, `SurfaceRecord`, `same_sense` | Columns plus a ragged list of inner loops, a surface reference and a sense bit | Surface domain gives the untrimmed parameter rectangle; trimming comes from the loops and their p-curves. |
| Shell | `ShellRecord`: id, faces | Id plus ragged face list | |
| Parentage | `ParentsRecord`: entity id and the ids it came from | Ragged table, may name IDs not in the file | Optional table; empty is the default. |
| Curves (3D) | `CurveRecord`: `Line`, `Circle`, `Ellipse`, `NurbsCurve` | Tagged records | New kinds appear as new tags; unknown tags are skipped only if the file says they are optional (section 5). |
| Surfaces | `SurfaceRecord`: `Plane`, `Cylinder`, `Cone`, `Torus`, `NurbsSurface` | Tagged records | Same rule. |
| P-curves (2D) | `Curve2Record`: `Line2`, `Circle2`, `Ellipse2`, `NurbsCurve2` | Tagged records | |
| Frames and ranges | `FrameRecord` (origin, z axis, x-axis hint), `RangeRecord` | Inline | The frame is stored as given to `Frame::new`, not as the normalised result, because the constructor normalises and the writer must not depend on that. |
| Knots | `KnotVectorRecord`: degree plus flat knot list | Typed `f64` array plus degree | Stored flat with repeats, as the record does; a multiplicity form is a possible compact option, see 2.3. |
| NURBS data | control points and weights, never pre-multiplied (`nurbs::NurbsSurface` docs); `v` runs fastest | Two `f64` arrays, same order | "Never pre-multiplied" is a fidelity rule and must be in the spec, otherwise positions stop round-tripping bit for bit. |
| Stable IDs | `StableId` (non-zero `u64`; `get`, `new`), `IdSource` | `u64` column; the body block records the watermark `last_id` | See 2.2. |
| Tolerances | `numeric::Tolerance` (linear, angular), per-vertex and per-edge optional linear tolerance | Model-level default tolerance plus the optional per-entity columns | The model default must travel in the file; today it is session state, so a file needs it written down. |
| Units | Model space is millimetres (docs/design.md) | A unit declaration in the header, default millimetre, as a scale to millimetres | Declaring it, rather than assuming it, protects against silent scale errors. |

### 2.2 Stable IDs

`StableId` is a non-zero `u64`, unique across all entity kinds in a model, never reused even after removal,
and ordered by issue time. The format keeps all of that:

- IDs are written as `u64`; zero is invalid in a file (matching `StableId::new` returning `None`).
- Uniqueness across kinds is a validation rule (the loader already reports `DuplicateId`).
- The watermark (`BodyRecord::last_id`) is stored so that loading continues after it and a removed ID is never
  reissued. With several bodies sharing one `IdSource`, the model-level block stores one watermark for all of
  them.
- Every link is an ID, never a file offset or an array position, so a reader can load a subset and a writer
  can reorder storage without changing meaning. Positions (for fast lookup) live in an index, section 7.1.

### 2.3 Assemblies, instances, attributes, colours, provenance

rcad has no assembly or attribute layer yet in the four crates read. The format should still reserve the shape
of these, because adding them later to a finished format is where compatibility problems come from.

| Concept | Proposed shape | Why |
|---|---|---|
| Part definition | A named body (or group of bodies) with a content hash | Lets an instance refer to a definition once. |
| Instance | Definition reference plus a rigid transform (rotation and translation, optional uniform scale); transform stored as a 3x4 `f64` | `geometry::RigidTransform` is the existing rigid-motion type, but it is rotation plus translation only (never a mirror or a scaling), so scale and a mirror flag would be new fields; a reflection flips face sense. |
| Assembly tree | Ordered list of instance nodes, each with a parent index | A flat table with parent indices streams and diffs better than nested blocks. |
| Attributes | Key (registry id or reverse-DNS string) to typed value, attached to any `StableId` | Keyed by stable ID, so attributes survive edits to unrelated entities. |
| Colour and appearance | A small attribute set on faces, edges, bodies or instances: sRGB `u8` x4 plus optional named material | Keep the core to a flat colour; richer materials go in an extension. |
| Provenance | Producing program, version, time, source-file hash, and the `ParentsRecord` table | Provenance must not enter the geometry hash, see 6.2. |

### 2.4 Optional tessellation cache

Meshes are stored per face (or per body) as an optional chunk: vertex positions, normals, triangle indices,
the chord tolerance used, and the hash of the exact geometry they were made from. A reader that finds the hash
does not match the current geometry must discard the cache. Rationale: a viewer opens fast with the cache; a
kernel never trusts it. The cache is entirely separable and can be dropped with no loss.

## 3. Encoding options

### 3.1 The four families

1. **Binary container with a schema** (FlatBuffers or Cap'n Proto style, or an own tag-length-value layout).
   Fixed-width fields at known offsets, tables of offsets, optional zero-copy reading.
2. **Columnar** (Apache Arrow or Parquet style). Each field of each entity kind is a contiguous typed array;
   ragged data uses an offsets array plus a values array; optional fields use a validity bitmap.
3. **Text** (JSON or an own line-oriented syntax). Readable, diffable by line, slow and large for
   floating-point arrays, and floating-point text must be specified carefully to round-trip.
4. **Hybrid**: a small text or tagged header and manifest, plus binary blobs addressed from it. glTF's `.glb`
   (JSON chunk plus binary chunk) and 3MF (a zip of XML parts and binary resources) are existing examples of
   the idea.

### 3.2 Comparison

Scores are relative: strong, fair, weak. They describe the family done well, not any one implementation.

| Criterion | Schema'd binary (FlatBuffers / Cap'n Proto style) | Own TLV | Columnar (Arrow style) | Text (JSON / own) | Hybrid (header + binary blobs) |
|---|---|---|---|---|---|
| Read speed | strong | fair | strong, best for bulk arrays | weak | strong for blobs, small cost for header |
| Zero-copy / mmap | strong (in place) | fair, needs aligned layout | strong (buffers are relocatable, 64-byte alignment recommended by Arrow) | none | strong for blobs |
| Streaming write | fair (offsets point forward; builders write back to front) | strong (append) | strong with a stream form; footer for random access | strong | fair |
| Random access | strong | needs an index | strong with footer | weak | strong with manifest |
| Diff-ability by line tools | none | none | none | strong | header only |
| Diff-ability by structure (small change, small byte change) | fair | fair | fair per column, poor if a column is rewritten whole | strong | depends on chunking |
| Size | small | small | small, compresses well per column | large (2x to 5x for float arrays, own estimate) | small |
| Tooling to inspect | schema compiler needed | own tool only | existing viewers for the container idea | any text editor | text header readable, blobs need a tool |
| Schema evolution | built-in rules (add fields at end) | own rules | add columns, ignore unknown | trivial | trivial for header, own rules for blobs |
| Implementation cost for a third-party reader | medium: needs a schema runtime | low | medium: needs the buffer rules, not a library | low | low to medium |
| Risk from a hostile file | medium: offset graph needs verification | low | low: bounds are length-based | medium: parser depth, number parsing | low to medium |
| Dependency on someone else's project | yes (the schema language and its generator) | none | the layout rules only if we write our own | none | none |

### 3.3 Numbers and layout

- Integers are little-endian and fixed width in columns (`u32` indices, `u64` stable IDs). `f64` is stored as
  exact IEEE 754 bit patterns, `-0.0` kept; NaN and infinity are invalid in geometry fields and rejected at
  validation level 3. Text views print the shortest decimal that round-trips.
- Column buffers start on 8-byte boundaries, and on 64 where bulk arrays are expected (the Arrow format
  document recommends 64, matching the widest common SIMD registers). Padding is zero, which is part of
  determinism (6.2).
- Strings are UTF-8, length-prefixed, compared bytewise. Attribute values are a closed set of typed values
  (boolean, integer, float, string, bytes, short arrays), so a reader can carry attributes it does not
  understand.

## 4. Container structure (a sketch, not a specification)

The recommended encoding is a hybrid, built on columns. The sketch below only fixes the idea, to make the
options comparable.

```
file    = magic, version fields, header, chunk*, directory, footer
header  = manifest (small, tagged)
chunk   = chunk header (kind, flags, length, hash) + payload
payload = columns for one entity kind, or one blob
footer  = directory offset, whole-file hash, magic
```

- **Magic**: a fixed non-text byte sequence with a newline and a control byte, so text-mode transfer corrupts
  it detectably.
- **Manifest**: format version, producer, unit scale, model tolerance, chunk kinds present, extension list
  (section 5).
- **Chunks** are independent, each with its own length and hash, so one can be skipped, verified or loaded
  alone. Entity chunks are columnar: one chunk per entity kind per body.
- **Directory** (chunk kind, offset, length, hash) is at the end of the file form; the stream form lists
  chunks in dependency order (vertices before halfedges).

Two forms of the same container, one file extension each, same chunks: a **file form** with a directory and
footer for random access and mmap, and a **stream form** without a footer dependency for pipes and network.

## 5. Versioning, extensibility and integrity of meaning

### 5.1 Versioning

| Rule | Detail |
|---|---|
| Explicit version | Two numbers in the header, `major.minor`, written by every file. |
| Minor bump | Adds optional chunks, columns, tags or attributes. A reader of the same major version must read the file, skipping what it does not know, as long as the rules below hold. |
| Major bump | Changes meaning of existing data. A reader that sees a higher major version stops with a typed `UnsupportedVersion` error carrying both versions. |
| Reader and writer minimums | The header carries both `written_by_version` and `minimum_reader_version`, so a writer using only old features can mark the file readable by old readers. |
| No versioning by file extension or name | Everything is in the header. |

### 5.2 Unknown fields and feature flags

Forward compatibility needs a rule an old reader can apply without understanding the new thing:

- Every chunk and every extension carries a **criticality bit**. A reader that does not understand a
  non-critical chunk skips it and keeps its hash for re-export. A reader that does not understand a critical
  one fails with an error naming the extension id.
- The manifest lists `extensions_used` (the file contains data from these) and `extensions_required` (a reader
  must understand these to interpret the geometry correctly). This two-list idea is how glTF tells a viewer
  which extensions are optional; we restate it in our own terms.
- Unknown **tags** inside a tagged record (a new curve kind) are only allowed when the enclosing chunk is
  marked skippable, because a face that points at an unreadable surface cannot be loaded. The spec states that
  a body with an unreadable required record is unreadable as a whole, not partially wrong.
- Columns may be added to an entity chunk; a reader ignores columns it does not know. A column that changes
  the meaning of existing ones must be in a required extension.
- Reserved bits and zero-valued reserved fields must be written as zero and ignored on read, then checked by
  the strictest validation level.

### 5.3 Extension registry

- Extension ids are 32-bit numbers from a registry with ranges: a core range for the spec, a registered range
  for public extensions, and an experimental range for private use that must never appear in a published file.
- The registry is a plain public text file in the specification repository, changed by pull request, under the
  same open licence as the spec. Entries say the id, name, status, who owns it and a link to its text.
  Registration is free and has no approval criteria beyond non-collision and a published description.
- Alternative: reverse-DNS names instead of numbers (no central registry, but longer and prone to typos). The
  recommendation is numbers for the binary form with a name beside each in the manifest.

## 6. Integrity and validation

### 6.1 Checksums

- Per-chunk hash, plus a whole-file hash in the footer. Use a cryptographic hash for the identity of content
  (a permissively licensed, widely implemented one, such as SHA-256 or BLAKE3, to be chosen after checking
  terms), and an optional fast non-cryptographic check per chunk for bit-rot detection while streaming.
- The hash algorithm is named in the header by id, so it can be changed in a later minor version.
- A hash proves that bytes are intact, not that they are safe. Validation is separate.

### 6.2 Canonical form

Determinism is a requirement, not a nicety, because content-addressed storage and diff-based review depend on
it. The spec has a **canonical writer** rule set:

1. Entities in each table are sorted by `StableId` (the current records already say "each list is in order of
   ID").
2. Columns and chunks appear in a fixed order.
3. Padding is zero; reserved fields are zero.
4. No optional compression choice that changes bytes without being recorded: the codec and level are fixed by
   the profile, or the file records which it used and the canonical hash is computed over the decoded bytes.
5. Floating-point values are written as their exact bits; `-0.0` is not normalised.
6. Map-like data (attributes) sorted by key, bytewise.
7. Provenance is excluded from the geometry hash and may vary.
8. Writers must not depend on thread count, hash-map iteration order or allocation addresses.

The conformance suite tests that two independent writers produce the same bytes for the same model, and that
write, read, write is a fixed point.

### 6.3 Validation levels

| Level | Checks | Cost | Use |
|---|---|---|---|
| 0, framing | Magic, version, lengths inside the file, directory consistent, no overlapping chunks, alignment | Constant | Always, even for untrusted preview |
| 1, hashes | Chunk and file hashes | One pass | Default for files from outside |
| 2, structure | Every ID unique and non-zero, every link names an entity of the right kind, optional field pairs present together, counts match | One pass over tables | Default for loading into a kernel |
| 3, values | No NaN or infinity, tolerances positive and finite, knot vectors non-decreasing and sized for degree and control points, weights positive, ranges ordered | One pass over geometry | Default for loading into a kernel |
| 4, semantics | The kernel's own `validate` (loop closure, Euler characteristic, face orientation, solid closure) | Kernel cost | On demand, and after import |

Levels 2 and 3 are what `Body::from_record` already does, by building every record through its constructor
("nothing is checked when a record is made or read; everything is checked when it is built", `records` crate
docs). The format reader should do level 0 and 1 itself, produce records, and leave 2 to 4 to the existing
build path, so the rules stay in one place.

### 6.4 Hostile input

- Every length is checked against the remaining bytes before allocation. A declared count times element size
  is computed with overflow checks.
- Allocation limits are an explicit reader option (maximum entity count, maximum decompressed size, maximum
  nesting), with safe defaults.
- Compression bombs: decompressed size is declared per chunk and checked before decompressing; ratio limits
  are an option.
- No recursion without a depth limit (assemblies, ragged lists).
- Reading is total: it returns an error value for every failure, with a stable error code and the chunk and
  byte position.

### 6.5 Fuzzing and conformance

- A **conformance suite** of small files: valid ones that every reader must load to the stated body, invalid
  ones that every reader must refuse with the stated error class, and boundary ones (largest count, smallest
  degree, empty body, loop of a single vertex, one vertex of tolerance exactly at the limit).
- A **corpus for fuzzing**: the valid files plus mutations, run against the reader continuously, with a rule
  that any crash or hang is a release blocker.
- **Differential tests**: two independent implementations (the Rust reference and a second one, ideally from
  someone else) must agree on every file.
- **Round-trip property tests**: for generated bodies, write then read equals the original; write then read
  then write gives identical bytes.
- The suite itself is licensed like the spec (section 9) so that others can ship it.

## 7. Speed design

### 7.1 Chunking and indexes

- Chunks are the unit of parallelism. A body's entity kinds are separate chunks, and a large column can be
  split into row ranges (each range its own chunk with its own hash), so several threads decode and verify in
  parallel.
- The directory (file form) allows jumping to any chunk. A second, optional index maps `StableId` ranges to
  chunk and row, so a loader can fetch one face and its dependencies without scanning.
- Because every link is an ID (2.2), a partial load needs only the index and the chunks that the wanted
  entities live in.

### 7.2 Lazy load

Geometry chunks (control-point arrays) are separate from topology chunks, so a viewer or bounding-box query reads topology
and the optional tessellation cache and never touches NURBS arrays. A summary chunk (bounding box and counts per face)
supports "open at once, load detail on demand". Instances name a definition by hash, which is loaded once.

### 7.3 In-place reading

- With aligned column buffers on a little-endian host, a reader maps the file and presents columns as slices
  with no copy. Big-endian hosts copy and swap.
- Reading `f64` columns in place means the reader does no per-element parse, which is the single biggest win
  over text.
- A reader that mmaps must handle the file changing under it; the spec advises reading with hash verification
  into owned memory when the source is untrusted or mutable.

### 7.4 Compression

Compression is optional per chunk and always recorded in the chunk header. Only permissively licensed codecs
are allowed in the spec, so that an implementer is never pulled into a copyleft licence:

| Codec | Role | Terms (see section 10) |
|---|---|---|
| none | Default for in-place reading | n/a |
| LZ4 block | Fast, light compression | library is BSD 2-clause |
| Zstandard | Better ratio, fast decode | offered under BSD (dual-licensed BSD or GPL-2.0 per its README: take the BSD option) |
| DEFLATE (zlib) | Widest availability | zlib licence |

Compressed chunks cannot be mapped in place, so a writer chooses per chunk: compress cold data (attributes,
meshes), leave hot columns raw. A byte-shuffle or delta transform before the codec often helps float arrays;
it is an option to test, not a commitment. The patent position of each codec must be checked when chosen
(9.6). The list stays small and grows by minor version.

## 8. How it would sit in rcad

### 8.1 Crate boundary

```
numeric <- geometry <- records <- topology <- kernel
                         ^            ^
                         |            |
                      (formats crate: reads/writes BodyRecord and the records)
```

- A **new crate** (name to be proposed to GP; `formats` or the format's own name are candidates) depends on
  `records` and `topology`'s record types, and on nothing else, apart from at most a codec crate chosen under
  the dependency rules. It sits beside `kernel`, not inside it, so the kernel stays near-dependency-free as
  `CLAUDE.md` requires.
- It converts between the file and `BodyRecord` (and the `records` types). It does not construct shapes
  itself; it hands records to `Body::from_record`, so level 2 and 3 checks remain in one place, with one error
  family.
- The `serde` feature on records stays as the debugging JSON. The new format does not use serde for the binary
  path, because the binary layout is specified byte by byte and must not depend on a derive macro's output.
- A separate **spec-and-conformance repository** (or directory) holds the specification, registry and test
  files, so another project can adopt it without taking the kernel.

### 8.2 Records crate

- No change to existing `records` or `topology` public types is required. Everything in the table of 2.1 is
  already there as plain data.
- New data (assembly, attributes, colour, tessellation cache, model tolerance and unit) lives in new record
  types in the new crate, so adding them does not touch existing public API.
- Record enums that may grow are already `#[non_exhaustive]` (`RecordError`, `BodyKind`, `LoadError`);
  `CurveRecord`, `SurfaceRecord` and `Curve2Record` are not marked. Adding a curve or surface kind to them,
  which the format's extension rule anticipates, would be a breaking change unless they are made
  `#[non_exhaustive]` first. That is a decision for GP (question 6) and would be its own PR; this document
  does not make it.

### 8.3 Errors

A new `FormatError`, `#[non_exhaustive]`, in the style of `RecordError` and `LoadError`, with a small stable
set of classes and carried detail:

Classes: `Io` (OS error kind, not a message), `BadMagic`, `UnsupportedVersion` (found and supported),
`UnsupportedExtension` (id), `Truncated`, `HashMismatch` (chunk, algorithm id), `Malformed` (chunk, byte
position, short code), `LimitExceeded` (which limit) and `Invalid` (wraps `LoadError` from the build path).

Each class has a stable numeric code for FFI. Messages are for people and are not part of the contract. No
panics in library code: all failures are values.

### 8.4 FFI

The kernel is "consumed over FFI" (docs/design.md). The reader and writer need a C-compatible surface: open
from a byte buffer or a path, get a chunk directory, load a body, return an error code, free. Because mmap
lifetime and ownership are easy to get wrong over FFI, the first FFI version should take and return owned
buffers; zero-copy views are a later addition. Any `unsafe` needs a safety comment, per the repo's flag rules.

## 9. Licensing route for "anyone can use it"

Not legal advice. Section 9.6 lists what needs a lawyer.

### 9.1 Specification licence options

| Option | Copyright | Patents | Attribution | Fit for "no restriction" | Notes |
|---|---|---|---|---|---|
| CC0 1.0 | Waived to the extent allowed, with a fallback licence if a waiver is invalid in a jurisdiction | Expressly not licensed (clause 4(a): "No trademark or patent rights held by Affirmer are waived, abandoned, surrendered, licensed or otherwise affected") | None needed | Best for copyright. Silent on patents, which is the weak point. | Usable by anyone, including inside other specifications, with no credit. Meets the repo's licence minimum. |
| CC BY 4.0 | Free use with credit | Does not license patents (section 2(b)(2): "Patent and trademark rights are not licensed under this Public License"); the licence separately waives collecting royalties for use of the licensed rights (from memory, confirm with the legal code) | Required | Very open; credit rule is small. Khronos's glTF text uses CC BY 4.0 according to its source header. | Meets the repo's licence minimum (attribution allowed, no share-alike). |
| Apache-2.0 for the spec | Free use with notices | Contributor patent grant for the contribution (section 3 of the licence), ended for a user who sues over the work | Notices kept | Gives an express patent grant, which neither CC option gives. The licence is written for software, so applying it to a document is unusual but done. | The grant covers claims the contribution infringes "alone or in combination with the Work"; a spec's patents are typically on implementing it, which is the point. Whether that wording reaches a spec's implementers needs a lawyer. |
| MIT / BSD for the spec | Free use with notice | Silent (no express grant; an implied licence is arguable and jurisdiction-dependent) | Notice kept | Open, simple, and the 3MF core spec repository uses BSD 2-clause | Weaker than Apache-2.0 on patents. |
| Custom or a standards body's terms | Varies | Varies | Varies | Avoid for "anyone can use it": custom terms are hard for others to trust or combine | Only if a foundation takes the format over. |

### 9.2 Reference code licence

- **Apache-2.0** is the recommendation for the reference implementation and test tooling. It is already the
  licence of this workspace (`license = "Apache-2.0"` in the root `Cargo.toml`), so no change is needed. It
  carries an express patent licence from every contributor, terminated against anyone who sues alleging the
  work infringes a patent. That termination clause is a defensive tool: it discourages patent attacks on users
  of the code.
- **MIT or BSD** are simpler and shorter, with no express patent grant. They are fine for small helper code;
  for the main implementation, the patent grant is worth the extra text.
- The conformance suite's test files are data. Licence them like the spec (CC0 or CC BY) so they can be
  bundled anywhere, and say so in the repo.

### 9.3 What CC0 does and does not do about patents

- The CC0 text says that no patent rights of the person applying it are waived, abandoned, surrendered,
  licensed or affected. So marking a spec CC0 releases the copyright in the document and does not by itself
  promise anything about the dedicator's patents.
- Practical consequence: if GP or a contributor holds a patent that an implementation of the format would
  infringe, CC0 on the spec does not stop them suing an implementer. The honest position of a CC0 spec is
  "copyright free; patents unaddressed".
- Whether the CC0 fallback licence (clause 3, a broad royalty-free licence if the waiver fails) touches
  patents is a question for a lawyer; the plain reading of clause 4 is that patents stay outside both.
- Therefore, for a spec meant to be free of patent risk from us, CC0 alone is insufficient. It must be paired
  with one of: an Apache-2.0 patent grant from contributors, or an explicit non-assert pledge (9.4), or a
  statement in the spec itself.
- If nobody involved holds or intends to file relevant patents, the risk from our side is small, and a pledge
  simply makes that visible and binding.
- The risk from **third parties** is separate and cannot be removed by any licence we choose: a licence only
  governs what the licensor owns. A stranger's patent on, say, a compression technique or a geometry method is
  unaffected by what we publish. We can reduce the chance (use techniques that are old and well published,
  avoid novel methods in the spec, prefer codecs with a long public history) and we can record the prior art,
  but we cannot give a guarantee. Nobody can.

### 9.4 Defensive patent options

- **Non-assert pledge**: a public, irrevocable promise by the owner and contributors not to assert their
  patents against implementations of the spec, often ending for a party that sues over it. Cheap and readable,
  works with CC0; wording needs a lawyer and it binds only those who give it.
- **Apache-2.0 contributor grants**: automatic through the licence, with its suit-termination clause; covers
  each contribution only (see 9.1).
- **Defensive (prior-art) publication**: publish each technique in dated, searchable form so later patents on
  it are harder to obtain. Also helps against third parties, which a licence cannot; it does not stop a patent
  on a variant, and the record must be findable by examiners.
- **Foundation with a royalty-free IP policy** (Khronos is one example): strong, at the cost of control.
- **Trademark**: stops forks passing as the format and allows a compatibility mark for
  implementations that pass the suite; it restricts naming, not implementing, and says nothing about patents.
The usual combination for a small open project is: Apache-2.0 on code, an open spec licence, a non-assert
pledge, a dated defensive publication of each technique, and a trademark on the name with a free, open use
policy.

### 9.5 Contributor terms: DCO or CLA

- **DCO**: a short certification, `Signed-off-by` on each commit, that the contributor may submit under the
  project licence. Low friction, no relicensing power for anyone, patent grant comes through Apache-2.0. The
  DCO text itself may be copied only verbatim.
- **CLA** (the repo's `CLA.md`, adapted from the Apache Software Foundation agreement): explicit copyright and
  patent grants to the owner and a power to relicense, with a signature step before a first merge; some
  adopters distrust that power.

For the format and its spec, which are meant to be trusted by third parties, a DCO plus Apache-2.0 (or the
chosen spec licence) is the lower-friction and more credible route: contributors keep their rights and the
project cannot be quietly re-licensed. The repo's present CLA exists for rcad, and the format repository can
choose differently; the difference needs an explicit decision (question 4). Whatever is chosen, contributors
to the spec text must grant the same licence the spec carries, and the contribution terms must say so.

### 9.6 What needs a lawyer

This list is deliberately explicit. None of it is answered by this document.

1. Whether CC0 on a specification, plus a non-assert pledge, achieves the intended "no patent restriction" in
   the jurisdictions that matter, and the wording of the pledge, including any defensive-suspension clause.
2. Whether Apache-2.0 patent language works as intended when applied to a specification document rather than
   software, and whether to dual-licence the spec.
3. Whether a CC0 fallback licence touches patents at all.
4. Whether the existing CLA in this repo, signed by contributors to rcad, covers a new format repository, or a
   separate agreement or DCO is needed, and what happens to contributions already received.
5. Any patent clearance search for the techniques in the format (hash choices, codecs, byte-shuffle
   transforms, any geometry encoding), and whether a search is worth its cost at all for a format built from
   public, old techniques.
6. Patent status of each permitted compression codec at the time of choice.
7. Trademark: availability and registration of the name in the intended jurisdictions, and a use policy that
   allows free implementation and a compatibility mark.
8. Whether an employer, university or other party has a claim on anything GP or a contributor writes, which
   could undercut the grants above.
9. How to handle a contribution from someone who later says they did not have the right to give it.
10. Anything involving a foundation or standards body, if one is ever approached.
11. Export-control and similar rules that may apply to publishing the format or the code (unlikely, but not
    for us to judge).

## 10. Sources and terms

This list covers sources actually consulted for this document. "Fetched" means the page was retrieved on
2026-12-20 and the stated point was read from it. "Not fetched" means the point comes from general knowledge
and must be confirmed before anyone relies on it.

| Source | URL | Used for | Terms | Status |
|---|---|---|---|---|
| CC0 1.0 legal code | https://creativecommons.org/publicdomain/zero/1.0/legalcode | Clause 3 (fallback licence) and clause 4(a) (patents not licensed) | Creative Commons legal text; reading and quoting short parts only | Fetched |
| Apache License 2.0 | https://www.apache.org/licenses/LICENSE-2.0.txt | Section 3 patent grant and its end on litigation | Apache-2.0 | Fetched |
| Developer Certificate of Origin | https://developercertificate.org/ | What a DCO sign-off certifies | Verbatim copying permitted, changing not allowed (copyright Linux Foundation and contributors) | Fetched |
| glTF 2.0 specification (source in the Khronos GitHub repository) | https://raw.githubusercontent.com/KhronosGroup/glTF/main/specification/2.0/Specification.adoc | JSON-plus-binary hybrid idea; used/required extension lists; spec licence | Header says CC-BY-4.0; the foreword excludes patent, trademark and other IP rights from its licence | Fetched (first part only) |
| Apache Arrow columnar format | https://arrow.apache.org/docs/format/Columnar.html | Columns, offsets and validity bitmaps, 64-byte alignment advice, stream vs file with footer | Documentation of an Apache-2.0 project; no explicit licence statement on the page | Fetched |
| FlatBuffers | https://github.com/google/flatbuffers/blob/master/LICENSE | Licence of the project | Apache-2.0 | Fetched (licence only) |
| Cap'n Proto | https://github.com/capnproto/capnproto/blob/master/LICENSE | Licence of the project | MIT | Fetched (licence only) |
| Zstandard | https://github.com/facebook/zstd/blob/dev/LICENSE | Codec licence | The LICENSE file shown is BSD; README (fetched 2026-12-20): "dual-licensed under BSD OR GPLv2"; we take BSD | Fetched |
| LZ4 | https://github.com/lz4/lz4/blob/dev/lib/LICENSE | Codec licence | BSD 2-clause for the library in `lib/` (the command-line tools in `programs/` are GPL-2.0-or-later: never use them in a build or a conformance tool) | Fetched (lib licence and the programs/COPYING header, 2026-12-20) |
| CC BY 4.0 legal code | https://creativecommons.org/licenses/by/4.0/legalcode | Section 2(b)(2): patent and trademark rights are not licensed | Creative Commons legal text; short quote only | Fetched (that sentence; royalty-waiver wording not read) |
| zlib licence | https://zlib.net/zlib_license.html | DEFLATE/zlib terms | zlib licence: free use including commercial, no misrepresenting origin, altered versions marked | Fetched |
| Zstandard README | https://raw.githubusercontent.com/facebook/zstd/dev/README.md | Dual-licence statement | as above | Fetched |
| OpenUSD licence | https://github.com/PixarAnimationStudios/OpenUSD/blob/release/LICENSE.txt | Example of an open scene-description project's licence | Tomorrow Open Source Technology License 1.0, based on Apache 2.0, with a different trademark section | Fetched (licence only; format design not studied) |
| 3MF core specification repository | https://github.com/3MFConsortium/spec_core/blob/master/LICENSE | Example of a consortium spec under BSD | BSD 2-clause | Fetched (licence only; format design not studied) |
| This repository's crates | `/data/rcad/repos/rcad-kernel` (`records`, `topology`, `geometry`, `nurbs`, `numeric`, `docs/design.md`, `CLA.md`) | Section 2 and 8 mappings | Apache-2.0 (workspace licence) | Read |
| Khronos IP policy; GLB layout | khronos.org/legal/Khronos_IP_Policy; glTF binary section | Not used | n/a | Policy fetch returned an empty page; GLB section not in the part read. No claim depends on either. |
| FlatBuffers/Cap'n Proto design docs, Protocol Buffers, CBOR (RFC 8949), MessagePack, HDF5, Parquet; NURBS and B-rep literature | various | Background for section 3 | Mixed open licences | Not fetched: described from general knowledge, nothing copied. Fetch and log before any claim is relied on in a spec. |

No source consulted described a format of the ISO 10303 family. None was dropped for that reason.

## 11. Recommended direction

### 11.1 Recommendation

1. **Encoding: hybrid container with columnar entity chunks** (sections 3 and 4). A small, tagged,
   human-inspectable manifest and directory, with per-entity-kind column chunks, 8 or 64-byte aligned,
   optional per-chunk compression, per-chunk hashes, a canonical-writer rule. A deterministic text rendering
   of the same content for debugging and review.
   - Why: our bytes are in homogeneous arrays, which columns serve best; an own simple layout avoids making
     every implementer depend on a third-party schema language; chunking gives streaming, parallelism and
     small diffs.
2. **Links by `StableId` only**, never by offset or position, so partial loads, reordering and instancing
   work, and so the format agrees with `BodyRecord`.
3. **Validation by the existing build path.** The format reader checks framing and hashes and produces
   records; `Body::from_record` stays the one place for structural and value rules.
4. **Licensing:** spec under **CC0 1.0 together with a written non-assert pledge** (or Apache-2.0 on the spec
   if the lawyer prefers the grant to be in the licence), reference code and tools under **Apache-2.0**
   (already the workspace licence), test files under CC0, **DCO** for contributions to the format repository,
   **defensive publication** of each technique, and a **trademark** on the name with an open use policy.
5. **Separate crate and separate spec repository.** No change to any current public API.

### 11.2 Rejected, and why

| Option | Why not |
|---|---|
| FlatBuffers or Cap'n Proto as the format itself | Strong in-place reading, but every implementer takes a dependency on that schema language and generator, and offset graphs need extra hostile-input care. May still be a fair choice for the manifest if the project accepts that dependency (question 2). |
| Own TLV only | Cheapest to write and stream; no random access or in-place columns without adding what the hybrid already has. |
| Text (JSON or own) as the primary encoding | Slow and large for float arrays; text float round-trip needs care. Kept as a view, not as the base. |
| CC BY 4.0 as the spec licence | A fine and widely used choice; rejected only because GP's goal is "no restriction", and credit is a restriction, if a small one. Reasonable fallback. |
| CLA for the format repository | Gives the owner a power to relicense that works against the "anyone can rely on it" message. Reasonable if GP wants control. |

### 11.3 Roadmap (planning steps, nothing built)

1. Decide the open questions below (a decisions entry each).
2. Lawyer review of 9.6 items 1 to 4: spec licence, pledge wording, contributor terms.
3. Fetch and log the sources marked "not fetched"; every claim in section 3 gets a logged source or goes.
4. Byte-level specification outline: chunk kinds and field lists, no code, checked against section 2.
5. Conformance plan: valid, invalid and boundary files with expected results, one per rule in sections 5 and
   6.
6. Prototype scope proposal (for example vertices, edges and a plane-and-cylinder body); needs GP's go-ahead.
7. Defensive publication plan, then name and trademark search.

Steps 1 to 5 are documents. Building could begin at step 6, and only with GP's go-ahead.

## 12. Open questions for GP

Each has a default that applies if there is no answer. The default is provisional and can be reversed before
anything is published.

1. **Scope of the first version.** B-rep and geometry only (default), or also assemblies, attributes and
   colour from day one?
   Default: B-rep and geometry, with reserved places for the rest (section 2.3).
2. **Own container or an existing schema language for the manifest?**
   Default: own simple tagged manifest and columnar chunks, no third-party schema runtime (section 11.1).
3. **Spec licence.** CC0 1.0 plus a non-assert pledge, CC BY 4.0, or Apache-2.0 on the spec too?
   Default: CC0 1.0 plus a pledge, subject to lawyer advice (section 9.1).
4. **Contributor terms for the format repository.** DCO, or the repo's CLA?
   Default: DCO for the format repository; the CLA stays for rcad.
5. **Where does it live?** A new repository under the same organisation, or a directory in rcad-kernel?
   Default: a separate repository, so other projects can adopt it without the kernel (section 8.1).
6. **`#[non_exhaustive]` on `CurveRecord`, `SurfaceRecord` and `Curve2Record`.** They are not marked today.
   Marking them is a breaking change now and avoids a worse one later. Do it before any format is published?
   Default: yes, as its own PR, before any prototype (section 8.2).
7. **Hash algorithm family.** A cryptographic hash for content identity and a fast one for streaming checks:
   which pair?
   Default: decide at step 4 of the roadmap, from permissively licensed, widely implemented options.
8. **Compression codecs in the spec.** None, LZ4, Zstandard, DEFLATE?
   Default: none and one fast codec (LZ4 block) in version 1; others as registered extensions.
9. **Name.** A working name is needed for the spec, the extension, the trademark search and the crate.
   Default: keep the placeholder until GP picks one; no name is proposed here.
10. **Patent search budget.** Is a lawyer-run search for the techniques in the format wanted, or is defensive
    publication enough for version 1?
   Default: defensive publication only, no paid search, and no paid service without GP's approval.
11. **Lawyer.** Who, and when? Nothing in section 9.6 can be closed without one.
   Default: no publication of the format, the spec or the pledge until section 9.6 items 1 to 4 have advice.
12. **Foundation route.** Approach a foundation with a royalty-free IP policy now or later?
   Default: later, when there are implementers beyond us.
