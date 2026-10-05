from hashlib import sha256
import errno
import os
import pytest
from sski_artifact_contract import ref, eid
from simforge.knowledge.domain import ArtifactRef
from simforge.knowledge.storage.filesystem_artifact_registry import FilesystemArtifactRegistry as FS
from simforge.knowledge.storage.artifact_registry import (
    ArtifactIntegrityError, ArtifactNotFoundError, ArtifactStorageIOError)


def binding(root, n=1):
    return root / 'bindings' / sha256(eid(n).value.encode()).hexdigest()


def blob(root):
    return root / 'blobs' / ref().sha256.value


@pytest.mark.parametrize('method', ['read', 'verify'])
@pytest.mark.parametrize('damage,reason', [('blob', 'DIGEST_MISMATCH'),
    ('missing', 'MISSING_BLOB'), ('binding', 'CORRUPT_BINDING'),
    ('size', 'SIZE_MISMATCH'), ('wrong_id', 'CORRUPT_BINDING'),
    ('noncanonical', 'CORRUPT_BINDING'), ('wrong_digest', 'DIGEST_MISMATCH')])
def test_corruption(tmp_path, method, damage, reason):
    registry = FS(tmp_path)
    registry.register(ref(), b'payload')
    if damage == 'blob':
        blob(tmp_path).write_bytes(b'corrupt')
    elif damage == 'missing':
        blob(tmp_path).unlink()
    elif damage == 'binding':
        binding(tmp_path).write_bytes(b'broken')
    elif damage == 'size':
        binding(tmp_path).write_bytes(ref(size_bytes=9).to_canonical_bytes())
    elif damage == 'wrong_id':
        binding(tmp_path).write_bytes(ref(n=2).to_canonical_bytes())
    elif damage == 'noncanonical':
        binding(tmp_path).write_bytes(binding(tmp_path).read_bytes() + b'\n')
    else:
        other = ref(b'other')
        binding(tmp_path).write_bytes(other.to_canonical_bytes())
        (tmp_path / 'blobs' / other.sha256.value).write_bytes(b'payload')
    with pytest.raises(ArtifactIntegrityError) as caught:
        getattr(registry, method)(eid())
    assert caught.value.reason == reason


def test_occupied_digest_never_overwritten(tmp_path):
    registry = FS(tmp_path)
    blob(tmp_path).write_bytes(b'occupied')
    with pytest.raises(ArtifactIntegrityError) as caught:
        registry.register(ref(), b'payload')
    assert caught.value.reason == 'HASH_COLLISION'
    assert blob(tmp_path).read_bytes() == b'occupied'
    with pytest.raises(ArtifactNotFoundError):
        registry.get_ref(eid())


def test_restart_canonical_binding_deduplication_and_orphans(tmp_path):
    registry = FS(tmp_path)
    registry.register(ref(), b'payload')
    registry.register(ref(n=2), b'payload')
    assert binding(tmp_path).read_bytes() == ref().to_canonical_bytes()
    assert len(list((tmp_path / 'blobs').iterdir())) == 1
    (tmp_path / 'private' / 'orphan').write_bytes(b'partial')
    (tmp_path / 'blobs' / ('a' * 64)).write_bytes(b'orphan')
    reopened = FS(tmp_path)
    assert reopened.read(eid()) == b'payload'
    assert reopened.verify(eid(2)) == ref(n=2)
    with pytest.raises(ArtifactNotFoundError):
        reopened.get_ref(eid(3))


@pytest.mark.parametrize('target', ['root', 'blobs', 'bindings', 'private', 'blob', 'binding', 'lock'])
def test_symlinks_never_escape(tmp_path, target):
    root, outside = tmp_path / 'root', tmp_path / 'outside'
    outside.mkdir()
    sentinel = outside / 'sentinel'
    sentinel.write_bytes(b'untouched')
    registry = FS(root)
    if target == 'root':
        moved = tmp_path / 'old'
        root.rename(moved)
        root.symlink_to(outside, target_is_directory=True)
    elif target in ('blobs', 'bindings', 'private'):
        (root / target).rmdir()
        (root / target).symlink_to(outside, target_is_directory=True)
    else:
        path = blob(root) if target == 'blob' else binding(root) if target == 'binding' else root / 'private' / 'lock'
        path.symlink_to(sentinel)
    with pytest.raises(ArtifactStorageIOError) as caught:
        registry.register(ref(), b'payload')
    assert isinstance(caught.value.__cause__, OSError)
    assert sentinel.read_bytes() == b'untouched'
    assert sorted(p.name for p in outside.iterdir()) == ['sentinel']


@pytest.mark.parametrize('boundary', ['temp_create', 'temp_write', 'after_staging',
    'binding_temp_creation', 'before_blob', 'after_blob', 'before_binding', 'after_binding',
    'coordination', 'permission'])
def test_failure_atomicity(tmp_path, monkeypatch, boundary):
    import simforge.knowledge.storage.filesystem_artifact_registry as module
    registry = FS(tmp_path)
    original_stage, original_publish = FS._stage, FS._publish
    original_open, original_fdopen = os.open, os.fdopen
    calls = 0
    def fail():
        raise OSError(errno.EIO, 'injected I/O')
    def stage(directory, data):
        nonlocal calls
        calls += 1
        if boundary == 'binding_temp_creation' and calls == 2:
            fail()
        name = original_stage(directory, data)
        if boundary == 'after_staging' and calls == 1:
            fail()
        return name
    def publish(dirs, temporary, namespace, name):
        if (boundary == 'before_blob' and namespace == 'blobs') or (boundary == 'before_binding' and namespace == 'bindings'):
            fail()
        original_publish(dirs, temporary, namespace, name)
        if (boundary == 'after_blob' and namespace == 'blobs') or (boundary == 'after_binding' and namespace == 'bindings'):
            fail()
    def opening(path, flags, *args, **kwargs):
        if boundary == 'temp_create' and flags & os.O_EXCL:
            fail()
        if boundary == 'permission':
            raise PermissionError(errno.EACCES, 'injected permission denial')
        return original_open(path, flags, *args, **kwargs)
    class BrokenWriter:
        def __init__(self, handle):
            self.handle = handle
        def __enter__(self):
            return self
        def write(self, data):
            self.handle.write(data[:2])
            fail()
        def __exit__(self, *args):
            self.handle.close()
    def fdopen(fd, mode):
        handle = original_fdopen(fd, mode)
        return BrokenWriter(handle) if boundary == 'temp_write' and mode == 'wb' else handle
    with monkeypatch.context() as patch:
        patch.setattr(FS, '_stage', staticmethod(stage))
        patch.setattr(FS, '_publish', staticmethod(publish))
        patch.setattr(module._os, 'open', opening)
        patch.setattr(module._os, 'fdopen', fdopen)
        if boundary == 'coordination':
            patch.setattr(module._fcntl, 'flock', lambda *args: fail())
        with pytest.raises(ArtifactStorageIOError) as caught:
            registry.register(ref(), b'payload')
        assert caught.value.operation == 'register'
        assert isinstance(caught.value.__cause__, OSError)
    reopened = FS(tmp_path)
    if boundary == 'after_binding':
        assert reopened.verify(eid()) == ref()
    else:
        for method in ('get_ref', 'read', 'verify'):
            with pytest.raises(ArtifactNotFoundError):
                getattr(reopened, method)(eid())
    assert reopened.register(ref(), b'payload') == ref()
    assert reopened.read(eid()) == b'payload'
    assert binding(tmp_path).read_bytes() == ref().to_canonical_bytes()


def test_canonical_serialization_failure_is_precommit_and_retryable(tmp_path, monkeypatch):
    registry = FS(tmp_path)
    original = ArtifactRef.to_canonical_bytes
    calls = 0
    def fail_serialization(self):
        nonlocal calls
        calls += 1
        raise RuntimeError('injected canonical serialization failure')
    with monkeypatch.context() as patch:
        patch.setattr(ArtifactRef, 'to_canonical_bytes', fail_serialization)
        with pytest.raises(RuntimeError, match='canonical serialization'):
            registry.register(ref(), b'payload')
    assert calls == 1
    for method in ('get_ref', 'read', 'verify'):
        with pytest.raises(ArtifactNotFoundError):
            getattr(registry, method)(eid())
    assert not binding(tmp_path).exists()
    assert registry.register(ref(), b'payload') == ref()
    assert registry.read(eid()) == b'payload'
    assert ArtifactRef.to_canonical_bytes is original


def test_register_does_not_repair_corrupt_blob(tmp_path):
    registry = FS(tmp_path)
    registry.register(ref(), b'payload')
    original_binding = binding(tmp_path).read_bytes()
    corrupt = b'corrupt blob'
    blob(tmp_path).write_bytes(corrupt)
    with pytest.raises(ArtifactIntegrityError) as caught:
        registry.register(ref(), b'payload')
    assert caught.value.reason == 'HASH_COLLISION'
    assert blob(tmp_path).read_bytes() == corrupt
    assert binding(tmp_path).read_bytes() == original_binding
    for method in ('read', 'verify'):
        with pytest.raises(ArtifactIntegrityError):
            getattr(registry, method)(eid())
    assert registry.get_ref(eid()) == ref()


def test_register_does_not_repair_corrupt_binding(tmp_path):
    registry = FS(tmp_path)
    registry.register(ref(), b'payload')
    corrupt = b'{"not":"an ArtifactRef"}'
    binding(tmp_path).write_bytes(corrupt)
    with pytest.raises(ArtifactIntegrityError) as caught:
        registry.register(ref(), b'payload')
    assert caught.value.reason == 'CORRUPT_BINDING'
    assert binding(tmp_path).read_bytes() == corrupt
    assert blob(tmp_path).read_bytes() == b'payload'
    for method in ('get_ref', 'read', 'verify'):
        with pytest.raises(ArtifactIntegrityError) as caught:
            getattr(registry, method)(eid())
        assert caught.value.reason == 'CORRUPT_BINDING'


def test_programming_defects_not_wrapped(tmp_path, monkeypatch):
    registry = FS(tmp_path)
    def defect(*args):
        raise RuntimeError('defect')
    monkeypatch.setattr(registry, '_stage', defect)
    with pytest.raises(RuntimeError):
        registry.register(ref(), b'payload')


@pytest.mark.parametrize('method', ['read', 'verify', 'get_ref'])
def test_read_io_cause(tmp_path, monkeypatch, method):
    registry = FS(tmp_path)
    registry.register(ref(), b'payload')
    def fail(*args):
        raise PermissionError(errno.EACCES, 'denied')
    monkeypatch.setattr(registry, '_load', fail)
    with pytest.raises(ArtifactStorageIOError) as caught:
        getattr(registry, method)(eid())
    assert caught.value.operation == method
    assert caught.value.artifact_id == eid()
    assert isinstance(caught.value.__cause__, PermissionError)


@pytest.mark.parametrize('payload', [b'{}', b'\xff', b'[]', b'null',
    b'{"model":"ArtifactRef","model":"ArtifactRef"}',
    b'[' * 2000, ref().to_canonical_bytes().replace(b'sski-json-v1', b'unknown')])
def test_malformed_binding(tmp_path, payload):
    registry = FS(tmp_path)
    registry.register(ref(), b'payload')
    binding(tmp_path).write_bytes(payload)
    for method in ('get_ref', 'read', 'verify'):
        with pytest.raises(ArtifactIntegrityError) as caught:
            getattr(registry, method)(eid())
        assert caught.value.reason == 'CORRUPT_BINDING'


def test_missing_blob_replay_does_not_repair(tmp_path):
    registry = FS(tmp_path)
    registry.register(ref(), b'payload')
    blob(tmp_path).unlink()
    with pytest.raises(ArtifactIntegrityError) as caught:
        registry.register(ref(), b'payload')
    assert caught.value.reason == 'MISSING_BLOB'
    assert not blob(tmp_path).exists()


def test_special_file_rejected_without_blocking(tmp_path):
    registry = FS(tmp_path)
    os.mkfifo(blob(tmp_path))
    with pytest.raises(ArtifactStorageIOError):
        registry.register(ref(), b'payload')
