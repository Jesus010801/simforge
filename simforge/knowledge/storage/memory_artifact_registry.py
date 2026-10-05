"""Volatile semantic reference backend; one atomic state swap per registration."""
from threading import RLock as _RLock
from simforge.knowledge.domain import ArtifactRef as _Ref, EntityId as _Id
from .artifact_registry import (ArtifactNotFoundError as _ArtifactNotFoundError,
    ArtifactBindingConflictError as _ArtifactBindingConflictError,
    ArtifactIntegrityError as _ArtifactIntegrityError, _prepare, _id, _decode,
    _check, _collision)

__all__ = ['InMemoryArtifactRegistry']


class InMemoryArtifactRegistry:
    def __init__(self):
        self._lock = _RLock()
        self._state = ({}, {})

    def register(self, reference: _Ref, content: bytes) -> _Ref:
        reference, content = _prepare(reference, content)
        key = reference.artifact_id.value
        with self._lock:
            bindings, blobs = self._state
            digest = reference.sha256.value
            if digest in blobs:
                _collision(reference, blobs[digest], content)
            if key in bindings:
                existing = _decode(bindings[key], reference.artifact_id)
                if existing != reference:
                    raise _ArtifactBindingConflictError(existing, reference)
                self._payload(existing)
            prepared = (dict(bindings, **{key: reference.to_canonical_bytes()}),
                        dict(blobs, **{digest: content}))
            self._state = prepared
            return _decode(prepared[0][key], reference.artifact_id)

    def get_ref(self, artifact_id: _Id) -> _Ref:
        artifact_id = _id(artifact_id)
        with self._lock:
            data = self._state[0].get(artifact_id.value)
            if data is None:
                raise _ArtifactNotFoundError(artifact_id)
            return _decode(data, artifact_id)

    def _payload(self, reference):
        content = self._state[1].get(reference.sha256.value)
        if content is None:
            raise _ArtifactIntegrityError('MISSING_BLOB', artifact_id=reference.artifact_id)
        _check(reference, content)
        return content

    def read(self, artifact_id: _Id) -> bytes:
        with self._lock:
            return self._payload(self.get_ref(artifact_id))

    def verify(self, artifact_id: _Id) -> _Ref:
        with self._lock:
            reference = self.get_ref(artifact_id)
            self._payload(reference)
            return reference
