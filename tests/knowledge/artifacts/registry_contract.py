"""Reusable assertions using only the public registry contract."""
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier
import pytest
from simforge.knowledge.domain import ArtifactRef, EntityId
from simforge.knowledge.storage.artifact_registry import (
    ArtifactNotFoundError, ArtifactBindingConflictError, ArtifactIntegrityError,
    InvalidArtifactOperationError)


def eid(n=1):
    return EntityId(value=f'sf:00000000-0000-4000-8000-{n:012x}')


def ref(content=b'payload', n=1, **fields):
    return ArtifactRef(artifact_id=eid(n), sha256=sha256(content).hexdigest(), **fields)


class RegistryBehavior:
    @pytest.mark.parametrize('payload', [b'', b'payload', b'\x00\xff\r\n', b'x' * 1048576])
    @pytest.mark.parametrize('sized', [False, True])
    def test_registration_replay(self, registry, payload, sized):
        reference = ref(payload, **({'size_bytes': len(payload)} if sized else {}))
        assert registry.register(reference, payload) == reference
        assert registry.register(reference, payload) == reference
        assert registry.get_ref(eid()) == reference
        assert registry.read(eid()) == payload
        assert type(registry.read(eid())) is bytes
        assert registry.verify(eid()) == reference

    @pytest.mark.parametrize('method', ['get_ref', 'read', 'verify'])
    def test_missing(self, registry, method):
        with pytest.raises(ArtifactNotFoundError) as caught:
            getattr(registry, method)(eid())
        assert caught.value.artifact_id == eid()
        assert caught.value.category == 'NOT_FOUND'

    @pytest.mark.parametrize('field', ['digest', 'media_type', 'size_bytes'])
    def test_conflict(self, registry, field):
        first = ref()
        registry.register(first, b'payload')
        payload = b'other' if field == 'digest' else b'payload'
        other = ref(payload, **({'media_type': 'text/plain'} if field == 'media_type' else
                              {'size_bytes': 7} if field == 'size_bytes' else {}))
        with pytest.raises(ArtifactBindingConflictError) as caught:
            registry.register(other, payload)
        assert caught.value.existing_reference == first
        assert caught.value.requested_reference == other
        assert registry.read(eid()) == b'payload'

    @pytest.mark.parametrize('reason', ['DIGEST_MISMATCH', 'SIZE_MISMATCH'])
    def test_integrity_and_retry(self, registry, reason):
        bad = ref(b'wrong') if reason == 'DIGEST_MISMATCH' else ref(size_bytes=0)
        with pytest.raises(ArtifactIntegrityError) as caught:
            registry.register(bad, b'payload')
        assert caught.value.reason == reason
        if reason == 'DIGEST_MISMATCH':
            assert caught.value.expected_digest == bad.sha256.value
            assert caught.value.actual_digest == sha256(b'payload').hexdigest()
        else:
            assert (caught.value.expected_size, caught.value.actual_size) == (0, 7)
        with pytest.raises(ArtifactNotFoundError):
            registry.get_ref(eid())
        assert registry.register(ref(), b'payload') == ref()

    @pytest.mark.parametrize('content', [bytearray(b'payload'), memoryview(b'payload'),
        'payload', Path('payload'), BytesIO(b'payload'), iter([b'payload']), None, 1])
    def test_bytes_only(self, registry, content):
        with pytest.raises(InvalidArtifactOperationError) as caught:
            registry.register(ref(), content)
        assert caught.value.field_path == ('content',)

    def test_bytes_subclass(self, registry):
        class MutableBytes(bytes):
            pass
        with pytest.raises(InvalidArtifactOperationError):
            registry.register(ref(), MutableBytes(b'payload'))

    def test_shared_content_and_independent_registries(self, registry_factory):
        one, two = registry_factory(), registry_factory()
        for n in (2, 1):
            assert one.register(ref(n=n), b'payload') == ref(n=n)
        two.register(ref(b'other'), b'other')
        assert one.read(eid()) == one.read(eid(2)) == b'payload'
        assert two.read(eid()) == b'other'

    def test_ownership(self, registry):
        original = ref(media_type='text/plain')
        result = registry.register(original, b'payload')
        object.__setattr__(original.artifact_id, 'value', eid(2).value)
        object.__setattr__(result, 'size_bytes', 800)
        obtained = registry.get_ref(eid())
        object.__setattr__(obtained.sha256, 'value', 'a' * 64)
        verified = registry.verify(eid())
        object.__setattr__(verified, 'media_type', 'changed')
        assert registry.get_ref(eid()) == ref(media_type='text/plain')
        assert registry.read(eid()) == b'payload'

    @pytest.mark.parametrize('method', ['get_ref', 'read', 'verify'])
    @pytest.mark.parametrize('bad', ['../x', '../../outside', '/absolute/path',
        'nested/../../escape', 'é', 'e\u0301', '\x00', '\ud800', None, 12])
    def test_invalid_id(self, registry, method, bad):
        with pytest.raises(InvalidArtifactOperationError):
            getattr(registry, method)(bad)
        forged = eid()
        object.__setattr__(forged, 'value', bad)
        with pytest.raises(InvalidArtifactOperationError):
            getattr(registry, method)(forged)

    @pytest.mark.parametrize('field,bad', [('size_bytes', True), ('size_bytes', -1),
        ('size_bytes', '7'), ('media_type', ''), ('sha256', 'sha256:' + 'a' * 64),
        ('sha256', 'z' * 64), ('artifact_id', '../escape')])
    def test_bypassed_reference(self, registry, field, bad):
        forged = ref()
        object.__setattr__(forged, field, bad)
        with pytest.raises(InvalidArtifactOperationError) as caught:
            registry.register(forged, b'payload')
        assert caught.value.field_path[0] == 'reference'

    def test_uppercase_and_no_extra_api(self, registry):
        reference = ArtifactRef(artifact_id=eid(), sha256=sha256(b'payload').hexdigest().upper())
        assert registry.register(reference, b'payload') == ref()
        for name in ('delete', 'update', 'list', 'search', 'stream', 'open_path', 'fetch',
                     'resolve', 'garbage_collect', 'history', 'revision'):
            assert not hasattr(registry, name)

    @pytest.mark.parametrize('mode', ['identical', 'conflict', 'shared'])
    def test_concurrent_calls(self, registry, mode):
        barrier = Barrier(2)
        def call(n):
            payload = b'other' if mode == 'conflict' and n else b'payload'
            reference = ref(payload, n=n+1 if mode == 'shared' else 1)
            barrier.wait(timeout=10)
            try:
                return registry.register(reference, payload)
            except ArtifactBindingConflictError as error:
                return error
        with ThreadPoolExecutor(2) as pool:
            results = list(pool.map(call, range(2)))
        assert sum(isinstance(x, ArtifactBindingConflictError) for x in results) == (mode == 'conflict')
        assert registry.verify(eid()) == registry.get_ref(eid())
