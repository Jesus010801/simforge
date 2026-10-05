# Phase 3 design — Artifact Registry and content-addressed storage

**Status:** Proposed; design-only, pending adversarial review and ADR acceptance.
**Scope source:** Phase 3 in `09_IMPLEMENTATION_PLAN.md`: “Artifact Registry/content addressing” and “ArtifactRef semantics + SHA256 verification + in-memory/filesystem registry.”
**Implementation authorization:** None. A later explicit implementation authorization is required.

## 1. Purpose

Phase 1 defines an immutable `ArtifactRef` containing a caller-supplied `EntityId`,
a SHA-256 digest, and optional media type and size. It deliberately provides no
byte availability, filesystem access, or registry. Phase 3 designs the missing
artifact storage boundary: register bytes against an immutable reference, retain
and retrieve those bytes by verified content address, and provide volatile-memory
and local-filesystem reference backends.

This phase makes artifact availability and byte integrity testable before later
source federation or KnowledgeBundle compilation. A matching digest establishes
byte equality under SHA-256; it does not establish scientific truth, authorship,
source authenticity, licensing, or scientific equivalence.

## 2. Scope

The proposed artifact registry owns immutable byte content and a registry-local
binding from the existing artifact ID to one `ArtifactRef`. It has two backend
forms: an in-memory reference backend and a local filesystem backend. Both expose
the same observable contract. The filesystem backend is a local content store,
not an object-store service or a general-purpose persistence framework.

The phase specifies registration, reference lookup, verified byte reads, integrity
checks, immutability, retry behavior, backend boundaries, and conformance tests.
It does not compile or validate a complete workflow knowledge context.

## 3. Explicit non-goals

- Source networking, downloads, federation, source caches, adapters, importers,
  release discovery, or source-specific parsing.
- Claims/evidence persistence, scientific provenance graphs, identity resolution,
  equivalence inference, or artifact-to-entity scientific assertions.
- Artifact transformation, decompression, format parsing, MIME sniffing, chemical
  or structural validation, or derived-artifact generation.
- Artifact deletion, replacement, garbage collection, retention policy, or
  multi-location replication.
- PostgreSQL, SQL schemas/migrations, object stores, distributed services, or a
  general repository/unit-of-work framework.
- KnowledgeSnapshot, resolver, policies, compiler, physical KnowledgeBundle,
  BundleReader, runtime/HPC integration, SimulationPlan, or RunDerivationLedger.
- Changes to Phase 1 or Phase 2 production code, tests, exports, or contracts.

## 4. Relationship to Phase 1

Phase 1 remains the only owner of scientific/domain semantics and canonical
serialization. Phase 3 composes with the exact frozen `ArtifactRef`, `EntityId`,
and `sski-json-v1` representation. It does not add provenance or storage fields
to those values. A reference is content-pinned but is not proof that its bytes
exist; Phase 3's registry supplies that separate availability guarantee.

The 15 Phase 1 public objects do not need changes. `ArtifactRef.artifact_id` is
the supplied opaque internal ID, never an external accession and never derived
from content. `sha256` is the digest of exact stored bytes. Optional `size_bytes`,
when present, must equal the actual byte length. Optional `media_type` remains
descriptive metadata; storage does not infer or validate scientific format.

## 5. Relationship to Phase 2

Phase 2 remains a descriptor-only entity registry. It does not own artifact bytes,
and the artifact registry does not add artifact descriptors to, or alter, the
Phase 2 registry. Phase 3 may use the `EntityId` carried by `ArtifactRef`, but it
does not call `EntityRegistry`, modify its revision histories, use its operation
journal, or change its error hierarchy.

The composition is additive: a later compiler can combine already-resolved
Phase 1/2 references with verified artifact bytes. That compiler is not part of
Phase 3.

## 6. Data and semantic model

The proposal separates three concepts:

1. **Artifact ID:** the caller-supplied logical identity from `ArtifactRef`.
2. **Content address:** SHA-256 of the exact byte sequence.
3. **Stored object:** immutable bytes retrievable only after the reference and
   digest are checked.

The registry metadata is a binding `artifact_id -> ArtifactRef`. The byte object
is addressed by digest, so equal byte sequences can be physically deduplicated
even when references use different IDs. An artifact ID is not a path, filename,
source accession, or content hash. A registry does not infer that equal bytes
represent scientifically equivalent artifacts.

**Accepted-for-proposal identity rule:** artifact ID is caller-provided and is
not derived from the digest. The first successful registration binds that ID
permanently to one exact, complete immutable `ArtifactRef`. Exact replay requires
the same ID, SHA-256, `size_bytes`, `media_type`, every other `ArtifactRef`
field, and matching bytes; it succeeds idempotently and returns the existing
binding. Any difference in the reference is a binding conflict. Different IDs
may bind to identical bytes and share one digest-addressed blob. There is no
metadata update/enrichment operation and no artifact revision.

Keep these distinct: **content identity** is the SHA-256 address of exact bytes;
**ArtifactRef equality** compares the complete canonical Phase 1 reference;
**artifact-ID binding identity** is the permanent registry-local association
between the caller ID and that complete reference. Optional metadata is excluded
from byte identity but participates in exact binding equality. A matching digest
is not scientific equivalence.

## 7. Proposed public API

Proposed module ownership and API (not accepted or implemented):

| Module | Public objects |
|---|---|
| `simforge.knowledge.storage.artifact_registry` | `ArtifactRegistry`, `ArtifactRegistryError`, `InvalidArtifactOperationError`, `ArtifactNotFoundError`, `ArtifactBindingConflictError`, `ArtifactIntegrityError`, `ArtifactStorageIOError` |
| `simforge.knowledge.storage.memory_artifact_registry` | `InMemoryArtifactRegistry` |
| `simforge.knowledge.storage.filesystem_artifact_registry` | `FilesystemArtifactRegistry` |

Proposed operations:

```text
register(reference: ArtifactRef, content: bytes) -> ArtifactRef
get_ref(artifact_id: EntityId) -> ArtifactRef
read(artifact_id: EntityId) -> bytes
verify(artifact_id: EntityId) -> ArtifactRef
```

`register` accepts exact `bytes` only, computes SHA-256 over those exact bytes,
and validates the reference digest and optional declared size. It returns the
existing or newly committed binding. `get_ref` looks up the binding by ID.
`read` returns immutable owned bytes only after validating the stored binding,
blob existence, declared size when present, and SHA-256. `verify` performs the
same checks without returning content and returns the bound `ArtifactRef` on
success. Missing identity, binding conflict, invalid input, integrity failure,
and storage I/O failure have distinct structured errors. No public delete,
update, path query, content-hash helper, pagination, or generic query API is
proposed.

Bytes-only input is a Phase 3 decision: mutable buffers, text, paths, open files,
streams, iterators/chunks, and URLs are rejected rather than coerced. Future
streaming APIs must preserve the same digest, byte-size, ID-binding, retry, and
atomic-visibility semantics regardless of chunking. No public API exposes paths.

## 8. Identity rules

Artifact IDs are valid Phase 1 `EntityId` values supplied by the caller. Phase 3
does not generate IDs. External identifiers never participate in artifact lookup
or storage paths. Within one logical registry, `get_ref` is exact by Artifact ID.
Byte storage and integrity lookup use SHA-256. Multiple artifact IDs may bind to
the same digest and share the immutable stored bytes.

The one-ID/one-reference binding is registry-local; independent registries may
reuse an ID. Cross-registry ID coordination belongs to a later Global Knowledge
Plane service contract. A complete canonical `ArtifactRef`, including every
Phase 1 field, participates in binding equality; optional metadata does not
change the byte content address but a metadata difference under an existing ID
is a binding conflict.

## 9. Revision and versioning semantics

Artifact content and registry bindings are immutable. The registry has no
revision counter, mutable head, update, or history API. Any different reference,
including one differing only in metadata, conflicts under the bound ID; a
different immutable artifact requires a different caller-provided ID. Existing
`ArtifactRef` values remain usable as long as the registry retains their binding
and bytes.

Storage format versions, if needed for filesystem metadata, are storage-format
versions, not scientific entity or artifact revisions. They must not alter the
meaning or canonical bytes of Phase 1 `ArtifactRef`.

## 10. Provenance semantics

The registry records byte identity and optional Phase 1 media/size metadata only.
It does not assert who produced the bytes, which source/release supplied them,
which importer parsed them, or whether a claim is true. Phase 1 `ArtifactRef` has
no provenance field and remains unchanged. Later evidence/importer layers must
retain source attribution separately and may refer to the immutable artifact
reference. Hash verification is integrity checking, not authenticity verification.

## 11. Mutation model

The only logical mutation is first binding an artifact ID to its immutable
reference and ensuring the corresponding digest object is present. Existing
bindings and objects are never overwritten. Same-reference registration is a
successful no-op retry. Different-reference registration for an existing ID is
a conflict. There is no administrative withdrawal because deleting a binding
would make previously issued references backend-dependent; retention and
garbage-collection policy are deferred.

## 12. Atomicity and concurrency

Each public write is linearizable for a single logical registry. Concurrent
identical registration of one ID/reference has one logical effect and all
successful callers observe the same reference. Concurrent registration of one
ID to different references has exactly one winner and a structured conflict for
the other. Different IDs with the same digest may both register. Reads concurrent
with publication observe either the prior complete state or the complete new
binding; no reference may become visible before its verified bytes are available.

The in-memory backend prepares detached replacement state and publishes it at
one boundary under a per-instance lock. The filesystem backend uses separate
root-confined namespaces for immutable digest-keyed blobs and artifact-ID
bindings. Blob paths derive deterministically from canonical lowercase SHA-256;
binding paths derive deterministically from a safe encoding or hash of the
artifact ID, never by interpolating an arbitrary ID as a path. Temporary files
are created exclusively inside controlled directories on the same filesystem.
Fanout depth is an implementation detail; deterministic mapping, namespace
separation, and root confinement are contract requirements.

Filesystem `register` has this logical sequence: validate the reference and exact
bytes input; compute and check digest and declared size; stage complete bytes in
a private temporary file; if the digest location exists, compare its bytes and
reuse it only if equal (otherwise raise integrity/collision failure); prepare
the exact canonical reference metadata; acquire cross-process coordination for
the root; re-check the artifact-ID binding and digest location while coordinated;
publish a missing immutable blob without replacing existing content; then
atomically publish the binding. The
atomic binding publication is the logical commit point. Before that point the
registration is invisible through the API. Temporary files and even an
unreferenced published blob may remain after failure and are invisible; retry is
safe. After binding publication the registration is committed; retry follows
normal exact-replay or binding-conflict rules. No rollback of a committed
binding is required.

Publication uses temporary-file plus same-filesystem atomic publication/rename
semantics. Readers see no partial blob or binding and never a binding to a
partially written blob. All handles/processes sharing a supported root coordinate
through a cross-process mechanism (for example, a root-scoped interprocess file
lock); an in-process lock alone is insufficient. Same-ID identical concurrent
registrations converge to one binding; conflicting registrations have at most
one winner; different IDs for equal bytes may both succeed. Reader, verifier,
and writer observations are either pre-commit absence or complete post-commit
state.

The supported filesystem is a local filesystem with the required same-filesystem
atomic publication and locking semantics. Arbitrary network filesystems,
distributed stores, and filesystems lacking those primitives are outside the
contract and must not be represented as supported.

## 13. Idempotency and retry

There is no operation ID in `ArtifactRef` and Phase 3 does not add one. Retry
identity is the complete canonical `ArtifactRef` binding plus exact content
bytes as verified by digest and size. After successful registration, exact
replay returns the existing reference and does not create another binding. Any
different reference for that ID conflicts. A failed registration before binding
publication reserves no ID; retrying the same valid command can succeed. If an
orphan blob remains, retry verifies its bytes and reuses it only when equal.

## 14. Validation and failure model

All registry ingress revalidates caller-supplied Phase 1 references and takes
owned input. Structurally malformed references, non-exact `bytes`, malformed
IDs/digest syntax, invalid size type/range, and invalid metadata are structured
invalid-operation errors with field paths. A well-formed declared digest or size
that disagrees with supplied/stored bytes is an integrity failure, not invalid
input. No coercion or message parsing is required.

Proposed public failures:

- `ArtifactRegistryError`: common structured base, exposing stable `category`,
  `reason`, optional `artifact_id`, and optional `field_path` fields.
- `InvalidArtifactOperationError`: category `INVALID_ARGUMENT`; malformed
  registration/query input, digest syntax, size type/range, or `ArtifactRef`.
- `ArtifactNotFoundError`: category `NOT_FOUND`; no binding exists for the ID,
  with the requested `artifact_id`.
- `ArtifactBindingConflictError`: category `BINDING_CONFLICT`; the ID already
  has a different complete `ArtifactRef` binding, with `artifact_id`,
  `existing_reference`, and `requested_reference`.
- `ArtifactIntegrityError`: category `INTEGRITY_FAILURE`, with stable reasons
  such as `DIGEST_MISMATCH`, `SIZE_MISMATCH`, `CORRUPT_BINDING`, `MISSING_BLOB`,
  `CORRUPT_BLOB`, and `HASH_COLLISION`; include applicable expected/actual
  digest or size fields.
- `ArtifactStorageIOError`: category `STORAGE_IO_FAILURE`; physical I/O or
  coordination failures, with an operation field and underlying cause preserved
  through exception chaining.

These are the minimum stable cross-backend public error categories. Backend
`OSError`/`FileNotFoundError` is not the normal semantic API. Implementations
translate attributable storage/coordination failures while preserving causality;
they must not catch unrelated programming defects as storage failures. Ordinary
Python argument-binding misuse remains `TypeError`.

## 15. Serialization and canonicalization

Raw content is stored byte-for-byte; no text, Unicode, newline, compression, or
scientific normalization is applied before hashing. SHA-256 over the exact
unmodified bytes is the Phase 3 content address; empty, NUL-containing, and
non-UTF-8 byte sequences are valid payloads. No filename or metadata enters the
digest. Phase 1 accepts exactly 64 hexadecimal characters, accepts uppercase
hexadecimal input and canonicalizes it to lowercase, and rejects a `sha256:`
prefix. Phase 3 preserves those rules and does not modify Phase 1.

The operational storage assumption is that equal SHA-256 digests denote the
same content address. When a digest location is occupied and candidate bytes
are locally available, the backend must compare exact bytes: equal bytes reuse
the blob; different bytes raise `ArtifactIntegrityError` with reason
`HASH_COLLISION` and never overwrite the published blob. This is a storage
integrity safeguard, not scientific identity or equivalence inference.

The filesystem binding metadata is exactly the existing
`ArtifactRef.to_canonical_bytes()` (`sski-json-v1`) bytes; these bytes are
persisted as-is and deserialized/revalidated into the frozen Phase 1
`ArtifactRef`. Corrupt or malformed binding data is an integrity failure.
Binding metadata is atomically published in the deterministic, root-confined
binding namespace. Blob and binding namespaces are separate. Optional
filesystem bookkeeping is not scientific provenance; no second scientific
canonicalization or provenance model is introduced.

## 16. Persistence and backend boundary

`InMemoryArtifactRegistry` represents one independent, volatile logical
registry. It has no module-global state or import-time contents. The
`FilesystemArtifactRegistry` is a caller-configured supported local root. This
contract distinguishes operation atomicity, restart persistence, process-crash
consistency, and machine/power-loss durability. Completed committed files that
remain intact can be reconstructed after process restart; pre-commit temporary
files and orphan blobs are not visible as registrations. Phase 3 does not promise
survival across arbitrary power loss, filesystem corruption, controller-cache
loss, or hardware failure, and makes no stronger `fsync`-based power-loss
durability guarantee.

Both implementations satisfy the same public conformance tests. Future
PostgreSQL/object-store or distributed implementations may be added behind the
protocol in later phases; they must preserve ID-binding, digest, retry,
atomicity, and error semantics. No backend-specific capabilities leak through
the protocol.

## 17. Dependency direction

```text
Phase 1 domain (ArtifactRef, EntityId, canonical bytes)
                 ↑
Phase 3 artifact registry protocol/errors
                 ↑
       memory / filesystem backends
```

The domain imports no registry or storage code. Storage imports only the public
Phase 1 domain contracts, its Phase 3 protocol, and approved standard-library
facilities. Phase 3 does not import Phase 2 identity/storage internals, SimForge
application packages, or any future SSKI layer. SimForge remains downstream of
the immutable bundle boundary.

## 18. Deterministic behavior

For the same reference and bytes, all backends return equal `ArtifactRef` values
and equal bytes. SHA-256 is computed from exact bytes; no timestamp, filename,
insertion order, random ID, current working directory, or backend path affects
the digest. Exact repeated writes are idempotent. A missing reference is
distinguished from registered-but-corrupt content. No list API is proposed;
future enumeration must define stable ordering explicitly.

## 19. Security and trust assumptions

The configured filesystem root is trusted configuration and is not writable by
an untrusted actor. Internal blob and binding paths are deterministic and
root-confined; raw IDs are never paths. Implementations reject traversal and
absolute-path injection, create temporary files inside controlled registry
directories, and ensure symlink behavior cannot escape the configured root.
The public API never returns internal writable paths. This registry is not an
authorization service or tenant-isolation boundary. SHA-256 detects changes
relative to a trusted reference but does not prove who supplied the reference.
Media type and source attribution are not trusted without separate policy or
provenance checks.

## 20. Conformance test strategy

One backend-independent behavioral suite runs unchanged against a factory for
each backend and future storage implementations. Shared assertions cover
registration, exact replay, complete-reference binding conflicts, missing
artifacts, verified read/verify, digest and size mismatch, same bytes under
different IDs, different metadata under one ID, corruption detection,
defensive byte ownership, determinism, and absence of revisions/deletion/update.
The factory provisions isolated logical registries; filesystem tests can also
open multiple handles to the same root. Shared assertions use only the public
protocol and returned values. Backend-specific tests may inject I/O failures
without weakening shared semantics.

The in-memory and filesystem backends must pass the same registration, read,
verification, conflict, retry, ownership, and concurrency cases. The filesystem
test setup must verify reopen behavior after successful writes. No tests require
network access, external data, or SimForge execution.

## 21. Adversarial test matrix

- Valid registration and retrieval; absent ID; exact retry; multiple IDs sharing
  one digest; same ID with any differing `ArtifactRef` field conflicts.
- Wrong SHA-256, uppercase/malformed digest handling through Phase 1 validation,
  declared size absent/correct/incorrect, empty content, and large byte payloads.
- `bytes` subclass, `bytearray`, `memoryview`, text, path, stream, and mutable
  caller input ownership; returned bytes cannot mutate stored state.
- Mutated/bypassed `ArtifactRef` fields and nested/caller-owned scalar objects.
- Content changed after registration; truncated, replaced, missing, or corrupted
  blob; malformed reference metadata; verify and read failure classification.
- Occupied digest with equal bytes reuses the blob; occupied digest with unequal
  bytes raises integrity/collision failure and never overwrites it.
- Same-ID/same-reference concurrent writes across processes; same-ID/conflicting
  reference race; different IDs/same digest race; reader and verifier during
  atomic binding publication.
- Failure injection before/during temp write, after complete staging, before
  blob publication, after blob publication but before binding publication, and
  during binding publication; no pre-commit visible binding and safe retry.
- Filesystem restart/reopen, orphan handling, deterministic root confinement,
  symlink/path escape, unwritable root, unsupported atomic/locking semantics,
  corrupt canonical binding metadata, and independent roots.
- Import boundaries, no global mutable state, exact public exports, no SQL,
  network, source federation, importers, compiler, resolver, policy, bundle, or
  runtime dependencies.

## 22. Proposed implementation allowlist

This is a proposal for a later, separately authorized implementation pass.

### New production files

```text
simforge/knowledge/storage/artifact_registry.py
simforge/knowledge/storage/memory_artifact_registry.py
simforge/knowledge/storage/filesystem_artifact_registry.py
```

### New test files

```text
tests/knowledge/artifacts/conftest.py
tests/knowledge/artifacts/registry_contract.py
tests/knowledge/artifacts/test_records.py
tests/knowledge/artifacts/test_memory_registry.py
tests/knowledge/artifacts/test_filesystem_registry.py
tests/knowledge/artifacts/test_concurrency.py
tests/knowledge/artifacts/test_architecture.py
```

### Design documentation in this pass

```text
docs/sski/PHASE_3_DESIGN.md
docs/sski/ADR/ADR-012-artifact-registry-content-addressing.md
```

No Phase 1 or Phase 2 file, parent export, project configuration, unrelated
application code, schema/migration, network client, or runtime code is allowed.
The eventual production allowlist and implementation authority require ADR/design
acceptance and a separate user authorization.

## 23. Explicit deferred functionality

Source and importer integration; licensing decisions; claims/evidence records;
artifact metadata provenance; multiple locations/replication; remote/object
storage; SQL/PostgreSQL; garbage collection/retention; streaming large objects;
content transformation; format validation; immutable bundle compilation;
KnowledgeSnapshot; policies/resolution; BundleReader; runtime access; and
RunDerivationLedger integration remain deferred to their planned phases.

## 24. Migration and compatibility implications

No migration is required for Phase 1 or Phase 2 because they remain unchanged.
Existing `ArtifactRef` values are accepted by composition only when matching
bytes are registered. They do not promise that content is already stored.
Future bundle compilation must fail before the SSKI/SimForge boundary when a
required artifact cannot be retrieved or verified; that compiler behavior is
not implemented or designed as a Phase 3 API here.

Filesystem persistence begins with an empty caller-selected root. No existing
artifact repository or legacy SimForge `ArtifactRef` implementation is migrated
or aliased. If a later persistent backend needs a schema migration, that is a
separate reviewed phase.

## 25. Decision status and implementation gate

This proposal closes the implementation-blocking choices for Phase 3: IDs are
caller-provided and permanently bind to the complete exact `ArtifactRef`; bytes
alone define SHA-256 content addressing; digest collisions with unequal local
bytes fail as integrity errors; registration is bytes-only; filesystem binding
publication is the commit point coordinated across processes on supported local
filesystems; restart reconstruction is qualified by intact committed files and
there is no power-loss durability promise; canonical Phase 1 bytes are the
binding metadata; and the public structured error categories are defined in §14.
`read` always verifies before returning bytes, and `verify` returns the bound
reference on success.

No unresolved architectural decision blocks implementation. ADR-012 remains
Proposed and must be accepted, and a separate explicit user authorization is
still required before implementation. Incidental choices such as fanout depth
and the specific cross-process locking primitive may be selected during
implementation only if they meet the observable contract in §12 and are tested.

## 26. Phase 3 implementation audit and validation ledger (2026-10-02)

Implementation was explicitly authorized by the user on branch
`feat/sski-phase3-artifacts`, starting from clean HEAD
`3d53c6cccced3f33f955f52ec398b030c71c2ec5`. ADR-012 is Accepted;
the proposal-era status wording above describes the original design pass, not
its subsequent acceptance. No architectural decision above was redesigned.

### Files and scope

Created exactly the three production files and seven test files in §22. This
section is the implementation audit/ledger within the allowlisted design file.
ADR-012 is unchanged. No separate audit file or implementation-plan update is
allowlisted by §22, so `09_IMPLEMENTATION_PLAN.md` remains unchanged. This is an
explicit resolution of the request to keep all edits within the exact design
allowlist. Phase 1/2 production, tests, exports, and project configuration remain
unchanged. Nothing was staged or committed.

### Implemented public contract

`ArtifactRegistry` in `storage.artifact_registry` defines exactly:

```python
register(reference: ArtifactRef, content: bytes) -> ArtifactRef
get_ref(artifact_id: EntityId) -> ArtifactRef
read(artifact_id: EntityId) -> bytes
verify(artifact_id: EntityId) -> ArtifactRef
```

`InMemoryArtifactRegistry()` and
`FilesystemArtifactRegistry(root: str | os.PathLike[str])` implement those four
operations. No additional public operation, registry revision, or mutable head
exists. Inputs are revalidated through the frozen public Phase 1 contracts.
Exact `bytes` only is enforced, including rejection of subclasses and buffers.

The error hierarchy is `ArtifactRegistryError` with these direct subclasses:

| Class | Category |
|---|---|
| `InvalidArtifactOperationError` | `INVALID_ARGUMENT` |
| `ArtifactNotFoundError` | `NOT_FOUND` |
| `ArtifactBindingConflictError` | `BINDING_CONFLICT` |
| `ArtifactIntegrityError` | `INTEGRITY_FAILURE` |
| `ArtifactStorageIOError` | `STORAGE_IO_FAILURE` |

The base exposes `category`, `reason`, `artifact_id`, and `field_path`.
Conflicts expose `existing_reference` and `requested_reference`. Integrity
errors expose `expected_digest`, `actual_digest`, `expected_size`, and
`actual_size` when applicable. I/O errors expose `operation` (`initialize`,
`register`, `get_ref`, `read`, or `verify`) and chain the original `OSError`.
Unrelated programming exceptions propagate. Invalid inputs have argument field
paths (`reference`, `artifact_id`, `content`, or `root`). Python call-signature
misuse remains `TypeError`.

### Storage, identity, and integrity

The memory backend owns per-instance binding/blob dictionaries, a per-instance
`RLock`, and immutable bytes. It prepares replacement dictionaries before one
atomic state assignment under the lock. Bindings are canonical bytes; returned
references are reconstructed, so even deliberate bypass mutation of a returned
Pydantic object cannot change stored state.

The POSIX filesystem layout is:

```text
<root>/blobs/<lowercase-content-sha256>
<root>/bindings/<sha256-of-canonical-EntityId-string-UTF8>
<root>/private/lock
<root>/private/<exclusive-random-temporary-name>
```

The binding filename hash is storage bookkeeping, not artifact identity.
`artifact_id` remains caller-provided. Exact canonical
`ArtifactRef.to_canonical_bytes()` bytes are persisted without an alternate
serialization envelope. Loads decode, revalidate, check the requested ID, and
check exact canonical bytes. Equal content under different IDs shares a blob.
Metadata participates only in exact reference/binding equality.

Writers stage complete bytes and binding metadata, then take root-scoped
`fcntl.flock(LOCK_EX)` on a separately opened coordination descriptor. They
recheck the binding and blob under the lock. Same-filesystem `os.link` publishes
complete temporary files atomically without replacement. **Binding publication
is the logical commit point.** Readers need no lock because committed files are
immutable and complete. A process closing/exiting releases its lock. Independent
instances/processes sharing a root use the same coordination file.

Occupied blob bytes are compared exactly: equal bytes are reused; unequal bytes
raise `HASH_COLLISION` without overwrite. Exact complete-reference replay succeeds;
a changed reference under an existing ID raises binding conflict. Existing
bindings with missing/corrupt content are not repaired by replay. `read` and
`verify` check binding, blob existence, digest, and optional size before success.
`verify` returns the bound reference, never a boolean. Integrity reasons exercised
include `DIGEST_MISMATCH`, `SIZE_MISMATCH`, `CORRUPT_BINDING`, `MISSING_BLOB`, and
`HASH_COLLISION`; corrupt blob bytes are diagnosed as digest mismatch.

The supported deployment is a trusted local POSIX root on a filesystem providing
hard links, atomic publication, and `flock`. Root ancestors and namespace
directories are opened with `O_DIRECTORY | O_NOFOLLOW`; all subsequent operations
use pinned directory descriptors. Blob/binding/lock files use `O_NOFOLLOW` and
must be regular files. Temporary creation is exclusive inside `private`.
Malformed traversal, absolute, Unicode, NUL, and surrogate IDs are rejected by
Phase 1 ID validation; raw IDs are never filesystem paths. Symlink root,
namespace, blob, binding, and lock probes fail without touching outside files.
No public method exposes internal writable paths.

Pre-commit failures may leave invisible temporary files or orphan blobs; retry
can reuse only byte-identical blobs. Intact committed state reconstructs after
restart. Tests terminate processes on both sides of commit, not machines or
power supplies. No arbitrary power-loss, hardware/controller durability, NFS,
remote-store, or distributed-filesystem guarantee is made.

### Validation and findings

The reusable conformance class uses only the public API and a backend factory.
Backend-specific corruption and failure injection remain in backend tests.
Phase 3's namespaced collector avoids frozen test-name collisions. It removes
its own helper directory from unqualified import search and preserves the
original Phase 2 `conftest` module for that suite's runtime helper import; no
Phase 2 assertions or helpers are replaced or skipped.

Coverage includes ten injected filesystem failure boundaries: temporary creation,
partial temporary write, after staging, binding preparation, before blob
publication, after blob publication, before binding publication, after binding
publication, lock acquisition, and permission denial. Every case verifies the
appropriate absence/committed state and safe retry. Additional checks cover
read I/O causes, programming-defect propagation, malformed/noncanonical metadata,
wrong IDs/digests, missing blobs, nonregular files, immutable ownership, and
memory preparation failure.

Nine multiprocessing race cases exercise identical bindings, conflicting
bindings, and different IDs sharing bytes (three runs each). Event-controlled
reader visibility is checked immediately before and after binding publication.
Two process-termination tests check restart/retry before and after commit.
Independent handles are also tested. There are no sleep-based race assertions.

Initial implementation knowledge and focused commands/results:

| Gate | Result |
|---|---|
| `pytest tests/knowledge/artifacts -q -p no:cacheprovider` | 222 passed, 4 warnings |
| `pytest tests/knowledge/domain -q -p no:cacheprovider` | 548 passed, 4 warnings |
| `pytest tests/knowledge/identity -q -p no:cacheprovider` | 233 passed, 1 failed, 4 warnings |
| `pytest tests/knowledge/domain tests/knowledge/identity tests/knowledge/artifacts -q -p no:cacheprovider` | 1003 passed, 1 failed, 4 warnings |
| Established focused regression gate (the exact 29 paths recorded in the Phase 2 audit, with `-q -p no:cacheprovider`) | 770 passed, 2 skipped, 5 warnings |

**Initial review finding (subsequently addressed by the maintenance below):**
`tests/knowledge/identity/test_architecture.py::test_static_dependencies_and_no_global_state`
scans every Python file in `simforge/knowledge/storage`, not just frozen Phase 2
files. Its Phase 2 import allowlist excludes `hashlib`, filesystem modules, and
Phase 3 registry imports required by the accepted Phase 3 design. This assertion
failed when the authorized new files were first present. It is an additional failing
gate, not one of the five historical broad failures. During that initial implementation pass, the frozen test was not modified,
bypassed, deselected, or marked expected-failure. The requested 234-pass Phase 2
gate could not then be claimed. The later read-only review identified obsolete
test ownership scope, rather than a production dependency violation.

Initial combined collection exposed helper/module-name collisions; these were
fixed only within Phase 3 test provisioning and the combined suite was rerun.
The implementation audit found no remaining production-contract issue, but the
then-unresolved frozen gate prevented an implementation-ready recommendation.

Deferred: all §23 functionality, Phase 4+, networking, scientific interpretation,
identity resolution, claims/evidence persistence, bundle compilation/runtime,
remote/SQL/object storage, streams, deletion, and garbage collection.

Broad regression command:

```bash
pytest -m "not gmx and not rdkit" -q -p no:cacheprovider
```

Initial broad result: **6 failed, 3705 passed, 16 skipped, 4 deselected, 8 xfailed,
1 xpassed, 68 warnings in 381.88s**. This is not a repository-zero-failures claim.
The exact failures are:

1. `ligand/test_integrate.py::TestPrepareCLI::test_prepare_with_ambiguous_h_ratio_blocks_without_rdkit`
2. `ligand/test_integrate.py::TestHydrogenationCLIOption::test_hydrogenation_none_unknown_status_exits_nonzero`
3. `ligand/test_integrate.py::TestHydrationStatus::test_status_unknown_for_plausible_ratio`
4. `ligand/test_integrate.py::TestHydrationStatus::test_complex_with_h_status_is_unknown`
5. `tests/test_membrane_water_v2_stability.py::test_one_scale_connection_is_reported_as_unresolved_topology`
6. `tests/knowledge/identity/test_architecture.py::test_static_dependencies_and_no_global_state`

The first five exactly match the authorized historical baseline and were not
changed. The sixth was the frozen scan-scope incompatibility described
above. No other broad failures occurred.

Initial implementation review checks: `git diff --check` passed; every untracked file was checked
with `git diff --no-index --check /dev/null <file>` with no whitespace diagnostics.
The exact allowlist check passed. The working tree contains one modified tracked
file (`docs/sski/PHASE_3_DESIGN.md`) and ten new allowlisted implementation/test
files. Phase 1/2 and ADR-012 remain unchanged; no Phase 4+ implementation was
added. The staged diff is empty and HEAD remains
`3d53c6cccced3f33f955f52ec398b030c71c2ec5`. No commit was made.

**Initial review state: PHASE 3 IMPLEMENTATION REQUIRES REVIEW.**


### Authorized architecture-test compatibility maintenance

The subsequent targeted read-only review concluded:
**PHASE 3 BLOCKER IS TEST-SCOPE MAINTENANCE**. The initial sixth broad failure
was not a Phase 3 production dependency violation. The Phase 2 test incorrectly
applied Entity Registry-specific restrictions to every future module in the
shared `storage/` package. ADR-011 does not freeze that directory-wide ownership
assumption; accepted ADR-012 independently authorizes the artifact layer.

The user subsequently authorized maintenance of exactly:

- `tests/knowledge/identity/test_architecture.py`
- `tests/knowledge/artifacts/test_architecture.py`
- this existing implementation/audit section

The Phase 2 static test now uses an explicit deterministic ownership mapping for
`identity/{__init__,errors,records,registry}.py` and
`storage/{__init__,memory_registry}.py`. Its dependency allowlist, forbidden-call
checks, module-state assertions, and domain reverse-dependency checks are
unchanged. No check was removed, skipped, marked xfail, or broadened to permit
artifact dependencies in Phase 2. Domain independence, identity-to-storage
separation, accepted memory-backend dependencies, no global Entity Registry,
no persistence/network/runtime/application dependencies, and safe parent imports
remain the same invariants.

Phase 3 now independently checks:

- Exact ownership accounting for all Python modules within the shared storage
  package (including nested additions) and the Phase 2 identity package.
- Phase 1 and Phase 2 reverse dependencies, resolving relative imports and
  parent-package submodule imports according to Python module semantics.
- Phase 3 forward dependencies restricted to public `ArtifactRef`/`EntityId`,
  its own protocol/errors/helpers, and explicitly classified standard-library
  facilities. Dynamic import/evaluation calls and future-layer dependencies are
  rejected rather than hidden behind a directory exemption.
- No eager module/class registry initialization or mutable registry globals,
  using source declarations and runtime values. Immutable filesystem flag
  constants are permitted. Python's automatically generated ABCMeta cache for
  the Protocol is distinguished from application registry state.
- Exact `__all__`, star-import exports, owned public definitions, public method
  signatures, and the accepted error hierarchy. Imported implementation helpers
  are not promoted to exported APIs.
- Fresh isolated interpreters for all three artifact modules, Phase 1/2 entry
  points, and parent packages. Import/audit guards reject forbidden layers,
  filesystem writes/root creation, persistent locking, process starts, and
  networking. Fresh module globals are checked for singleton state.
- Negative controls for forbidden forward/reverse imports, relative-import
  levels, eager/mutable state, writes, directory creation, locks, networking,
  process imports, and Phase 2 imports from the artifact layer.

The first targeted run found a test-inspector false positive on Python's
`Protocol` ABC cache; correcting that classification preserved both static
registry-state checks and negative controls. No production architecture violation
was discovered. This is test compatibility maintenance, not an architectural
redesign: Phase 1/2 scientific behavior, production code, public API, and
implementation semantics remain unchanged, as does all Phase 3 production code.
ADRs 011/012 and the accepted design sections above are unchanged.

Targeted validation after that inspector correction:

| Gate (`-q -p no:cacheprovider`) | Actual result |
|---|---|
| Phase 2 and Phase 3 architecture files together | 62 passed, 4 warnings |
| Former failing `test_static_dependencies_and_no_global_state` alone | 1 passed, 4 warnings |

Completed knowledge and focused validation:

| Gate (`-q -p no:cacheprovider`) | Actual result |
|---|---|
| `tests/knowledge/identity` | 234 passed, 4 warnings |
| `tests/knowledge/artifacts` | 275 passed, 4 warnings |
| `tests/knowledge/domain` | 548 passed, 4 warnings |
| Combined domain + identity + artifacts | 1057 passed, 4 warnings |
| Same established 29-path focused regression gate | 770 passed, 2 skipped, 5 warnings |

The combined total is exactly 548 + 234 + 275. All fresh-interpreter checks
passed. Compared with the original 222-test artifact suite, 53 additional test
cases now exercise the strengthened architecture boundary. AST comparison
confirmed every original Phase 2 static-test assertion remains identical; only
its owned-file traversal changed. The former sixth failure is eliminated in
targeted, combined knowledge, and broad validation.


Final broad validation used the unchanged command:

```bash
pytest -m "not gmx and not rdkit" -q -p no:cacheprovider
```

Actual result: **5 failed, 3759 passed, 16 skipped, 4 deselected, 8 xfailed,
1 xpassed, 68 warnings in 414.66s**. The former architecture sixth failure is
absent. The only failures are exactly the historical baseline:

1. `ligand/test_integrate.py::TestPrepareCLI::test_prepare_with_ambiguous_h_ratio_blocks_without_rdkit`
2. `ligand/test_integrate.py::TestHydrogenationCLIOption::test_hydrogenation_none_unknown_status_exits_nonzero`
3. `ligand/test_integrate.py::TestHydrationStatus::test_status_unknown_for_plausible_ratio`
4. `ligand/test_integrate.py::TestHydrationStatus::test_complex_with_h_status_is_unknown`
5. `tests/test_membrane_water_v2_stability.py::test_one_scale_connection_is_reported_as_unresolved_topology`

None of those five failures was changed or fixed. This is not a repository-wide
zero-failure claim. No unresolved production architecture finding was discovered
by this maintenance.

Final maintenance scope verification compares SHA-256 hashes of all 828
tracked/untracked files captured at task start. Exactly the three authorized
files differ; all pre-existing Phase 3 production sources and other implementation
files are byte-for-byte unchanged. Phase 1 production/tests and Phase 2 production
are unchanged. Only the explicitly authorized Phase 2 architecture test changed.
Accepted Phase 3 design sections 1–25 and ADRs 011/012 remain unchanged. No Phase
4+ implementation was added.

`git diff --check` and whitespace checks of every untracked file passed. The
staged diff is empty. Branch remains `feat/sski-phase3-artifacts`; HEAD remains
`3d53c6cccced3f33f955f52ec398b030c71c2ec5`. Nothing was staged or committed.
Final status contains modifications to this design document and the Phase 2
architecture test, plus the pre-existing untracked three artifact production
modules and artifact test directory (including the maintained architecture test).

**PHASE 3 TEST-SCOPE MAINTENANCE READY FOR IMPLEMENTATION REVIEW**

### Final adversarial-review minor remediations

The adversarial implementation review found **0 BLOCKER, 0 MAJOR, and 3 MINOR**
findings. All three minor findings were addressed without changing registry
semantics or the accepted architecture:

1. Multiprocess registration now deterministically pauses one independent
   process inside binding publication while it holds the root-scoped `flock`;
   the competing independent process proves nonblocking lock contention before
   it proceeds. The test covers exact replay, conflicting bindings, and shared
   bytes under distinct IDs. Its negative control bypasses the second process's
   lock, observes no contention, and captures the resulting binding-publication
   failure in the first worker.
2. The former `binding_preparation` injection was accurately renamed
   `binding_temp_creation`: it raises on the second staging call, after Python
   has already evaluated canonical serialization. A separate test injects an
   exception from the actual `ArtifactRef.to_canonical_bytes()` call during
   `register()`, verifies all public lookup/read/verify methods report absence,
   and retries successfully. New registration tests also prove corrupt blobs
   (`HASH_COLLISION`) and corrupt bindings (`CORRUPT_BINDING`) are preserved and
   are never silently repaired.
3. Backend modules now import protocol-owned public errors only through private
   aliases. Namespace tests inspect actual module attributes and retain the
   canonical exception identity for backend-raised binding conflict and
   collision errors.

Failure-injection boundaries and their production operations are:

| Test boundary | Production boundary exercised |
|---|---|
| `temp_create` | `os.open(... O_EXCL ...)` fails before a staging file is created |
| `temp_write` | staging writes a prefix, then raises an injected I/O error |
| `after_staging` | first staged blob is complete, then failure occurs before binding staging |
| `binding_temp_creation` | second `_stage` call fails before creating the staged binding; canonical serialization already ran |
| `before_blob` | failure immediately before immutable blob hard-link publication |
| `after_blob` | blob hard-link succeeds, then failure occurs before binding publication |
| `before_binding` | failure immediately before binding hard-link publication / logical commit |
| `after_binding` | binding hard-link succeeds; injected failure is post-commit and the committed state remains visible |
| `coordination` | lock acquisition raises an injected I/O failure |
| `permission` | filesystem open fails with permission denial |
| canonical serialization failure | actual `ArtifactRef.to_canonical_bytes()` call raises before lock acquisition and binding publication |

Negative-control result: the deterministic contention test fails its intended
contention assertion when the second process bypasses `flock`; the parent also
asserts both worker results and process exit codes. Corrupt-state tests assert
the original corrupt bytes remain in place after the attempted registration,
which would fail if registration silently repaired either state.

Final validation after these remediations:

| Gate | Actual result |
|---|---|
| Targeted concurrency, filesystem, and architecture tests | 114 passed |
| `tests/knowledge/artifacts` | 274 passed, 4 warnings |
| `tests/knowledge/identity` | 234 passed, 4 warnings |
| `tests/knowledge/domain` | 548 passed, 4 warnings |
| Combined domain + identity + artifacts | 1056 passed, 4 warnings |
| Established focused regression | 770 passed, 2 skipped, 5 warnings |
| Broad regression | 5 failed, 3758 passed, 16 skipped, 4 deselected, 8 xfailed, 1 xpassed, 68 warnings in 380.52s |

The only broad failures remain the same five historical failures listed above.
There are no additional failures. Phase 1 and Phase 2 production semantics remain
unchanged; no architectural redesign or Phase 4+ implementation was introduced.
