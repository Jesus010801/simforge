"""Phase 3 artifact contract, structured failures, and shared validation."""
from hashlib import sha256 as _sha256
from typing import Protocol as _Protocol
from simforge.knowledge.domain import ArtifactRef as _Ref, EntityId as _Id

__all__ = ['ArtifactRegistry', 'ArtifactRegistryError', 'InvalidArtifactOperationError',
           'ArtifactNotFoundError', 'ArtifactBindingConflictError',
           'ArtifactIntegrityError', 'ArtifactStorageIOError']


class ArtifactRegistryError(Exception):
    category = 'ARTIFACT_REGISTRY_ERROR'

    def __init__(self, reason: str, *, artifact_id: _Id | None = None,
                 field_path: tuple[str | int, ...] | None = None):
        self.reason = reason
        self.artifact_id = artifact_id
        self.field_path = field_path
        super().__init__(f'{self.category}: {reason}')


class InvalidArtifactOperationError(ArtifactRegistryError):
    category = 'INVALID_ARGUMENT'


class ArtifactNotFoundError(ArtifactRegistryError):
    category = 'NOT_FOUND'

    def __init__(self, artifact_id: _Id):
        super().__init__('ARTIFACT_NOT_FOUND', artifact_id=artifact_id)


class ArtifactBindingConflictError(ArtifactRegistryError):
    category = 'BINDING_CONFLICT'

    def __init__(self, existing_reference: _Ref, requested_reference: _Ref):
        self.existing_reference = existing_reference
        self.requested_reference = requested_reference
        super().__init__('REFERENCE_CONFLICT', artifact_id=requested_reference.artifact_id)


class ArtifactIntegrityError(ArtifactRegistryError):
    category = 'INTEGRITY_FAILURE'

    def __init__(self, reason: str, *, artifact_id: _Id | None = None,
                 field_path: tuple[str | int, ...] | None = None,
                 expected_digest: str | None = None, actual_digest: str | None = None,
                 expected_size: int | None = None, actual_size: int | None = None):
        self.expected_digest, self.actual_digest = expected_digest, actual_digest
        self.expected_size, self.actual_size = expected_size, actual_size
        super().__init__(reason, artifact_id=artifact_id, field_path=field_path)


class ArtifactStorageIOError(ArtifactRegistryError):
    category = 'STORAGE_IO_FAILURE'

    def __init__(self, operation: str, *, artifact_id: _Id | None = None):
        self.operation = operation
        super().__init__('STORAGE_IO', artifact_id=artifact_id)


class ArtifactRegistry(_Protocol):
    """Immutable exact ID bindings with verified byte access, without revisions."""

    def register(self, reference: _Ref, content: bytes) -> _Ref: ...
    def get_ref(self, artifact_id: _Id) -> _Ref: ...
    def read(self, artifact_id: _Id) -> bytes: ...
    def verify(self, artifact_id: _Id) -> _Ref: ...


def _validated(value, model, field):
    if type(value) is not model:
        raise InvalidArtifactOperationError('INVALID_TYPE', field_path=(field,))
    try:
        return model.model_validate(value)
    except ValueError as error:
        raise InvalidArtifactOperationError('INVALID_VALUE', field_path=(field,)) from error


def _id(value):
    return _validated(value, _Id, 'artifact_id')


def _check(reference, content):
    digest = _sha256(content).hexdigest()
    if digest != reference.sha256.value:
        raise ArtifactIntegrityError('DIGEST_MISMATCH', artifact_id=reference.artifact_id,
            expected_digest=reference.sha256.value, actual_digest=digest)
    if reference.size_bytes is not None and reference.size_bytes != len(content):
        raise ArtifactIntegrityError('SIZE_MISMATCH', artifact_id=reference.artifact_id,
            expected_size=reference.size_bytes, actual_size=len(content))


def _prepare(reference, content):
    reference = _validated(reference, _Ref, 'reference')
    if type(content) is not bytes:
        raise InvalidArtifactOperationError('BYTES_REQUIRED', artifact_id=reference.artifact_id,
                                            field_path=('content',))
    _check(reference, content)
    return reference, content


def _decode(data, artifact_id):
    try:
        reference = _Ref.from_canonical_bytes(data)
        if reference.artifact_id != artifact_id or reference.to_canonical_bytes() != data:
            raise ValueError('noncanonical or misaddressed binding')
        return reference
    except (ValueError, UnicodeError, RecursionError) as error:
        raise ArtifactIntegrityError('CORRUPT_BINDING', artifact_id=artifact_id) from error


def _collision(reference, stored, content):
    if stored != content:
        raise ArtifactIntegrityError('HASH_COLLISION', artifact_id=reference.artifact_id,
            expected_digest=reference.sha256.value, actual_digest=_sha256(stored).hexdigest())
