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
- The suite itself is licensed like the spec, Apache-2.0 (section 9) so that others can ship it.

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
(9.7). The list stays small and grows by minor version.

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

Not legal advice. Every statement about law in this section is to be confirmed by counsel; section 9.7 lists
what needs a lawyer.

### 9.0 Owner direction (GP, 2026-12-20): the chosen route

1. **No patents.** The project asserts none and says so, in the spec, the repository and the NOTICE file. This
   is a statement of the project's own position; it binds only the project (and, through the contributor
   terms, what contributors grant), and wording is for counsel (9.4, 9.7).
2. **Apache License 2.0 for both the spec text and the reference code.** GP / Oakprow keeps the copyright. A
   `NOTICE` file names the owner, so that anyone who redistributes the work or a derivative must carry the
   notice, and use traces back to GP / Oakprow. Apache-2.0 meets the repo's licence minimum: free commercial
   use, attribution allowed, no royalty, no share-alike.
3. **The name is protected by trademark, not by copyright or licence** (section 9.6): anyone may implement the
   format; only implementations that pass the conformance suite may claim compatibility.

What Apache-2.0 does and does not do about patents (to be confirmed by counsel):

- It contains an express patent licence from each contributor, covering patent claims that the contributor's
  own contribution infringes, alone or in combination with the work (section 3 of the licence).
- It contains a patent-litigation termination clause: a user who sues alleging that the work infringes a patent
  loses the patent licences granted to them (section 3).
- It does not stop third parties' patents. A licence governs only what the licensor owns; a stranger's patent
  on a compression technique or a geometry method is unaffected (9.3).
- It grants no trademark rights (section 6 of the licence), which is why the name policy in 9.6 is separate.
- The `NOTICE` mechanism (section 4(d)) requires that a readable copy of the attribution notices in the NOTICE
  file is kept in distributed derivative works, in the notice file, in the documentation, or in a display the
  derivative produces. It gives an attribution trail for copies and derivatives. It does not by itself prove
  who used the format; whether it gives the traceability GP wants is a counsel question (9.7).
- It is written for software. Applying it to a specification document is done in practice, but whether its
  patent language works as intended for a spec, and what counts as a "contribution" to a document, is for
  counsel.

### 9.1 Specification licence options

| Option | Copyright | Patents | Attribution | Fit | Notes |
|---|---|---|---|---|---|
| **Apache-2.0 (chosen)** | Free use with notices; owner keeps copyright | Contributor patent grant for the contribution (section 3), ended for a user who sues over the work | Notices kept; `NOTICE` file carries owner credit | Gives an express patent grant and an attribution trail, which neither CC option gives. Same licence as the code, so one set of terms. | Written for software; use on a document is unusual but done. Whether the grant reaches a spec's implementers needs a lawyer. |
| CC0 1.0 (noted alternative) | Waived to the extent allowed, with a fallback licence if a waiver is invalid in a jurisdiction | Expressly not licensed (clause 4(a): "No trademark or patent rights held by Affirmer are waived, abandoned, surrendered, licensed or otherwise affected") | None needed, so no attribution trail | Best for copyright-free reuse, including inside other specifications. Silent on patents. | Trade-offs: no credit to GP / Oakprow survives copying; no patent grant or termination clause; would need a separate pledge. Meets the repo's licence minimum. |
| CC BY 4.0 | Free use with credit | Does not license patents (section 2(b)(2): "Patent and trademark rights are not licensed under this Public License") | Required | Very open. Khronos's glTF text uses CC BY 4.0 according to its source header. | Meets the repo's licence minimum (attribution allowed, no share-alike). No patent grant. |
| MIT / BSD for the spec | Free use with notice | Silent (an implied licence is arguable and jurisdiction-dependent) | Notice kept | Open and simple; the 3MF core spec repository uses BSD 2-clause | Weaker than Apache-2.0 on patents. |
| Custom or a standards body's terms | Varies | Varies | Varies | Avoid: custom terms are hard for others to trust or combine | Only if a foundation takes the format over. |

### 9.2 Reference code licence

- **Apache-2.0**, already the licence of this workspace (`license = "Apache-2.0"` in the root `Cargo.toml`), so
  no change is needed. It carries an express patent licence from every contributor, terminated against anyone
  who sues alleging the work infringes a patent: a defensive tool that discourages patent attacks on users of
  the code.
- The format repository gets a `LICENSE` (Apache-2.0 text, unmodified) and a `NOTICE` naming GP / Oakprow as the
  copyright holder, covering the spec text, the code and the test files.
- **MIT or BSD** would be simpler, with no express patent grant. Not chosen for the main implementation.
- The conformance suite's test files are data. They carry the same Apache-2.0 and NOTICE so that one licence
  covers the repository; the mark rules (9.6) are what stop a failing implementation from claiming
  compatibility.

### 9.3 What Apache-2.0 and CC0 each do about patents

- Under Apache-2.0 (chosen) every contributor, including GP / Oakprow for what they contribute, grants a patent
  licence for their contribution, and loses patent licences granted to them if they sue over the work. With no
  patents asserted (9.0), the practical position is "copyright licensed, patents not asserted, contributors'
  grants in the licence".
- The CC0 text says that no patent rights of the person applying it are waived, abandoned, surrendered,
  licensed or affected. So a CC0 spec would release the copyright in the document and not by itself promise
  anything about the dedicator's patents; it would need a separate pledge. Whether the CC0 fallback licence
  (clause 3) touches patents is for counsel; the plain reading of clause 4 is that patents stay outside both.
- The risk from **third parties** is separate and cannot be removed by any licence we choose: a licence only
  governs what the licensor owns. We can reduce the chance (use techniques that are old and well published,
  avoid novel methods in the spec, prefer codecs with a long public history) and record the prior art, but we
  cannot give a guarantee. Nobody can.

### 9.4 No-patent statement and defensive options

- **No-patent statement (chosen)**: the project asserts no patents on the format and says so in the spec, the
  repository README and NOTICE. A public statement is not the same as a legally binding pledge; whether to add
  an irrevocable non-assert pledge, with or without a defensive-suspension clause, is for counsel (9.7).
- **Apache-2.0 contributor grants**: automatic through the licence, with its suit-termination clause; covers
  each contribution only.
- **Defensive (prior-art) publication**: publish each technique in dated, searchable form so later patents on
  it are harder to obtain. Also helps against third parties, which a licence cannot; it does not stop a patent
  on a variant, and the record must be findable by examiners.
- **Foundation with a royalty-free IP policy** (Khronos is one example): strong, at the cost of control.
- **Trademark**: stops forks passing as the format and allows a compatibility mark for implementations that pass
  the suite; it restricts naming, not implementing, and says nothing about patents (9.6).

### 9.5 Contributor terms: DCO or CLA

- **DCO**: a short certification, `Signed-off-by` on each commit, that the contributor may submit under the
  project licence. Low friction. With Apache-2.0 the contributor's patent grant comes through the licence's
  section 3 (inbound equals outbound), though whether a bare DCO suffices for the patent grant and for GP's
  copyright-ownership wish is a counsel question. The DCO text itself may be copied only verbatim.
- **CLA** (the repo's `CLA.md`, adapted from the Apache Software Foundation agreement): explicit copyright and
  patent grants to the owner and a power to relicense, with a signature step before a first merge; some
  adopters distrust that power.

GP's direction that GP / Oakprow keeps the copyright over the spec and code points towards a CLA or a
copyright-assignment-style term for the format repository (so the owner can keep the copyright and the NOTICE
accurate), while a DCO leaves copyright with each contributor under a licence. This tension is open question 4
and a counsel item (9.7). Provisional default: the repo's CLA for the format repository too, until counsel and
GP decide. Whatever is chosen, contributions to the spec text must carry the licence the spec carries, and the
contribution terms must say so.

### 9.6 Name and trademark policy

Principle (to be confirmed by counsel): a name cannot be copyrighted; copyright covers the spec text and the
code, trademark protects the name. The name of the format (not yet chosen; none is proposed here) would be
protected by trademark, and Apache-2.0 expressly grants no trademark rights.

Policy sketch:

1. **Anyone may implement the format** under the spec's licence, with no permission, fee or registration.
2. **Nominative use is allowed.** Anyone may say that their software "reads" or "writes" the format, using the
   name factually, without implying endorsement or that it is the official implementation.
3. **Only implementations that pass the official conformance suite may claim compatibility or use the
   compatibility mark.** Claims such as "X-compatible", "X-certified" or the mark's logo need a pass; failing or
   untested implementations may still say they "read" or "write" the format in a factual way (point 2) but not
   claim compatibility.
4. **Modified or forked formats must not use the name** (or a confusingly similar one) as their own format name.
5. **The mark is granted free of charge** under a short, published licence, on a pass of the then-current
   suite, with no royalty and no exclusivity. It can be withdrawn if the implementation stops passing or
   misuses the mark; withdrawal rules are published.

Conformance suite sketch (planning only, no build): valid, invalid and boundary files with expected results,
one per rule in sections 5 and 6 (this is the section 6.5 and roadmap step 5 suite); a runner, reference code
under Apache-2.0, that reads a candidate's output or reports and produces a signed result file naming the
suite version, the implementation and its version; versioned, so a pass applies to a named suite version.
Reader and writer conformance are separate passes (a reader that accepts every valid file and rejects every
invalid one; a writer whose output validates and, where canonical form is required, matches it).

Who grants the mark: GP / Oakprow, as owner of the mark, at first (provisional), with a published way to
request it and a published list of passing implementations. If a foundation later takes the format over, the
mark and the grant role would move to it by a deliberate step.

Registration steps to put to counsel (none is taken here):

1. Choose the name (open question 9) and run a clearance search for conflicting marks in the target
   jurisdictions and the relevant goods and services classes (software, file formats, specifications).
2. Decide the target jurisdictions (for example where GP / Oakprow and the main users are) and the filing route,
   including whether national filings or an international route suit.
3. File the word mark first; decide whether a logo mark for the compatibility mark is worth a second filing.
4. Draft the trademark and compatibility-mark policy (points 1 to 5 above) and a short licence for the mark.
5. Set up monitoring and a process for misuse, and record who holds the registration (GP personally or Oakprow).
6. Keep the use policy consistent with the licence: Apache-2.0 grants no trademark rights, and the policy must
   not read as a restriction on implementing the format.

### 9.7 What needs a lawyer

This list is deliberately explicit. None of it is answered by this document.

1. **Trademark clearance and registration** of the name in the target jurisdictions, the classes to file in, who
   holds the registration, and a use policy that allows free implementation, nominative use and a compatibility
   mark (9.6).
2. **Whether Apache-2.0 plus a NOTICE file gives the traceability GP wants**: that use of the spec or code
   traces back to GP / Oakprow, what a derivative or a mere implementation must preserve, and what cannot be
   enforced (an implementation written from the spec that copies none of the text may not carry any notice).
3. **Whether Apache-2.0 patent language works as intended when applied to a specification document** rather
   than software, and what a "contribution" and a "work" are for a spec.
4. **Contributor terms**: DCO or the existing CLA (or an assignment) for the format repository, so that GP /
   Oakprow keeps the copyright and the patent grants are in place; whether the existing CLA signed by
   contributors to rcad covers a new repository; and what happens to contributions already received.
5. **Patent-pledge wording**: whether to add an irrevocable non-assert pledge beyond the "no patents asserted"
   statement, its wording, any defensive-suspension clause, and who it binds (the owner, and contributors).
6. **Third-party patent risk**: whether any patent clearance search for the techniques in the format (hash
   choices, codecs, byte-shuffle transforms, any geometry encoding) is worth its cost for a format built from
   public, old techniques, and the patent status of each permitted compression codec at the time of choice.
7. Whether an employer, university or other party has a claim on anything GP or a contributor writes, which
   could undercut the grants above.
8. How to handle a contribution from someone who later says they did not have the right to give it.
9. Anything involving a foundation or standards body, if one is ever approached.
10. **Export-control and similar rules**, if any, that may apply to publishing the format or the code (unlikely
    for a file format, but not for us to judge).
11. If CC0 were ever chosen instead (the noted alternative), the fallback-licence and pledge questions in 9.3.

## 10. Sources and terms

This list covers sources actually consulted for this document. "Fetched" means the page was retrieved on
2026-12-20 and the stated point was read from it. "Not fetched" means the point comes from general knowledge
and must be confirmed before anyone relies on it.

| Source | URL | Used for | Terms | Status |
|---|---|---|---|---|
| CC0 1.0 legal code | https://creativecommons.org/publicdomain/zero/1.0/legalcode | Clause 3 (fallback licence) and clause 4(a) (patents not licensed) | Creative Commons legal text; reading and quoting short parts only | Fetched |
| Apache License 2.0 | https://www.apache.org/licenses/LICENSE-2.0.txt | Section 3 patent grant and its end on litigation; section 4(d) NOTICE; section 6 (no trademark grant) | Apache-2.0 | Fetched |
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
The 2026-12-20 licensing direction added no new source: it restates GP's instructions and the Apache-2.0 text above. Trademark and conformance-mark statements are general principles, not taken from any fetched source, and are to be confirmed by counsel.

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
4. **Licensing (owner direction, GP, 2026-12-20):** no patents asserted, and the project says so; spec text
   and reference code both under **Apache-2.0**, GP / Oakprow keeping the copyright, with a **NOTICE** file for
   traceability (section 9.0); test files under the same licence; **defensive publication** of each technique;
   a **trademark** on the name with an open use policy and a free compatibility mark for implementations that
   pass the conformance suite (section 9.6); contributor terms per question 4 (provisional: the repo's CLA).
   CC0 1.0 stays a noted alternative (9.1), with the trade-off that it gives no attribution trail and no patent
   grant.
5. **Separate crate and separate spec repository.** No change to any current public API.

### 11.2 Rejected, and why

| Option | Why not |
|---|---|
| FlatBuffers or Cap'n Proto as the format itself | Strong in-place reading, but every implementer takes a dependency on that schema language and generator, and offset graphs need extra hostile-input care. May still be a fair choice for the manifest if the project accepts that dependency (question 2). |
| Own TLV only | Cheapest to write and stream; no random access or in-place columns without adding what the hybrid already has. |
| Text (JSON or own) as the primary encoding | Slow and large for float arrays; text float round-trip needs care. Kept as a view, not as the base. |
| CC0 1.0 for the spec | Best for copyright-free reuse, but gives no attribution trail to GP / Oakprow and no patent grant. Not chosen after GP's direction of 2026-12-20; kept as a noted alternative. |
| CC BY 4.0 as the spec licence | A fine and widely used choice with credit; gives no patent grant. Not chosen; Apache-2.0 gives credit and a patent grant under one licence. |
| DCO only for the format repository | Leaves copyright with each contributor, which sits badly with GP / Oakprow keeping the copyright; open for counsel (question 4). |

### 11.3 Roadmap (planning steps, nothing built)

1. Decide the open questions below (a decisions entry each).
2. Lawyer review of 9.7 items 1 to 5: trademark, Apache-2.0 plus NOTICE traceability, spec licence wording,
   contributor terms, pledge wording.
3. Fetch and log the sources marked "not fetched"; every claim in section 3 gets a logged source or goes.
4. Byte-level specification outline: chunk kinds and field lists, no code, checked against section 2.
5. Conformance plan: valid, invalid and boundary files with expected results, one per rule in sections 5 and
   6.
6. Prototype scope proposal (for example vertices, edges and a plane-and-cylinder body); needs GP's go-ahead.
7. Defensive publication plan, then name choice, trademark clearance and registration (9.6), and the
   conformance suite and mark rules in draft.

Steps 1 to 5 are documents. Building could begin at step 6, and only with GP's go-ahead.

## 12. Open questions for GP

Each has a default that applies if there is no answer. The default is provisional and can be reversed before
anything is published.

1. **Scope of the first version.** B-rep and geometry only (default), or also assemblies, attributes and
   colour from day one?
   Default: B-rep and geometry, with reserved places for the rest (section 2.3).
2. **Own container or an existing schema language for the manifest?**
   Default: own simple tagged manifest and columnar chunks, no third-party schema runtime (section 11.1).
3. **Spec licence.** Decided by GP, 2026-12-20: Apache-2.0 on spec and code, GP / Oakprow copyright, NOTICE
   file, no patents asserted. Confirm only that CC0 stays merely an alternative.
   Default: as decided, subject to counsel (sections 9.0 and 9.7).
4. **Contributor terms for the format repository.** The repo's CLA (keeps the copyright with GP / Oakprow, as
   directed), or DCO?
   Default: the repo's CLA, provisional until counsel advises (section 9.5).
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
   Default: keep the placeholder until GP picks one; no name is proposed here. Trademark clearance follows
    the choice (section 9.6).
10. **Patent search budget.** Is a lawyer-run search for the techniques in the format wanted, or is defensive
    publication enough for version 1?
   Default: defensive publication only, no paid search, and no paid service without GP's approval.
11. **Lawyer.** Who, and when? Nothing in section 9.7 can be closed without one.
   Default: no publication of the format, the spec, the NOTICE or the no-patent statement until section 9.7
    items 1 to 5 have advice.
12. **Foundation route.** Approach a foundation with a royalty-free IP policy now or later?
   Default: later, when there are implementers beyond us.
