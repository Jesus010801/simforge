import pytest
from sski_artifact_contract import ref, eid
from simforge.knowledge.storage.memory_artifact_registry import InMemoryArtifactRegistry
from simforge.knowledge.storage.artifact_registry import ArtifactIntegrityError, ArtifactNotFoundError


@pytest.mark.parametrize('method', ['read', 'verify'])
@pytest.mark.parametrize('damage,reason', [('blob', 'DIGEST_MISMATCH'),
    ('missing', 'MISSING_BLOB'), ('binding', 'CORRUPT_BINDING'), ('size', 'SIZE_MISMATCH')])
def test_corruption(method, damage, reason):
    registry = InMemoryArtifactRegistry()
    registry.register(ref(), b'payload')
    bindings, blobs = registry._state
    if damage == 'blob':
        blobs[ref().sha256.value] = b'corrupt'
    elif damage == 'missing':
        blobs.clear()
    elif damage == 'binding':
        bindings[eid().value] = b'broken'
    else:
        bindings[eid().value] = ref(size_bytes=9).to_canonical_bytes()
    with pytest.raises(ArtifactIntegrityError) as caught:
        getattr(registry, method)(eid())
    assert caught.value.reason == reason


def test_occupied_digest():
    registry = InMemoryArtifactRegistry()
    registry._state[1][ref().sha256.value] = b'occupied'
    with pytest.raises(ArtifactIntegrityError) as caught:
        registry.register(ref(), b'payload')
    assert caught.value.reason == 'HASH_COLLISION'
    assert registry._state[1][ref().sha256.value] == b'occupied'
    with pytest.raises(ArtifactNotFoundError):
        registry.get_ref(eid())


def test_preparation_failure_is_atomic(monkeypatch):
    from simforge.knowledge.domain import ArtifactRef
    registry = InMemoryArtifactRegistry()
    original = ArtifactRef.to_canonical_bytes
    def fail(self):
        raise RuntimeError('programming failure')
    with monkeypatch.context() as patch:
        patch.setattr(ArtifactRef, 'to_canonical_bytes', fail)
        with pytest.raises(RuntimeError):
            registry.register(ref(), b'payload')
    with pytest.raises(ArtifactNotFoundError):
        registry.get_ref(eid())
    assert ArtifactRef.to_canonical_bytes is original
    assert registry.register(ref(), b'payload') == ref()
