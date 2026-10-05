"""Local POSIX CAS: flock coordination and atomic, non-replacing publication.

Requires local same-filesystem hard links and flock. No network-filesystem or
power-loss durability guarantee. The configured root must be trusted.
"""
from contextlib import contextmanager as _contextmanager, ExitStack as _ExitStack
from hashlib import sha256 as _sha256
import fcntl as _fcntl
import os as _os
import stat as _stat
from uuid import uuid4 as _uuid4
from simforge.knowledge.domain import ArtifactRef as _Ref, EntityId as _Id
from .artifact_registry import (ArtifactNotFoundError as _ArtifactNotFoundError,
    ArtifactBindingConflictError as _ArtifactBindingConflictError,
    ArtifactIntegrityError as _ArtifactIntegrityError,
    ArtifactStorageIOError as _ArtifactStorageIOError,
    InvalidArtifactOperationError as _InvalidArtifactOperationError,
    _prepare, _id, _decode, _check, _collision)

__all__ = ['FilesystemArtifactRegistry']
_DIR = _os.O_RDONLY | _os.O_DIRECTORY | _os.O_NOFOLLOW | _os.O_CLOEXEC
_FILE = _os.O_NOFOLLOW | _os.O_CLOEXEC | _os.O_NONBLOCK


class FilesystemArtifactRegistry:
    def __init__(self, root: str | _os.PathLike[str]):
        try:
            raw = _os.fspath(root)
        except TypeError as error:
            raise _InvalidArtifactOperationError('INVALID_ROOT', field_path=('root',)) from error
        if not isinstance(raw, str) or not raw or '\x00' in raw:
            raise _InvalidArtifactOperationError('INVALID_ROOT', field_path=('root',))
        self._root = _os.path.abspath(raw)
        with self._io('initialize'), self._directories():
            pass

    @_contextmanager
    def _io(self, operation, artifact_id=None):
        try:
            yield
        except OSError as error:
            raise _ArtifactStorageIOError(operation, artifact_id=artifact_id) from error

    @_contextmanager
    def _directories(self):
        # Open every component without following links, including root ancestors.
        # Operations remain relative to pinned directory descriptors throughout.
        with _ExitStack() as stack:
            def own(fd):
                stack.callback(_os.close, fd)
                return fd
            root = own(_os.open('/', _DIR))
            for part in self._root.split('/'):
                if not part:
                    continue
                try:
                    _os.mkdir(part, mode=0o700, dir_fd=root)
                except FileExistsError:
                    pass
                root = own(_os.open(part, _DIR, dir_fd=root))
            dirs = {}
            for name in ('blobs', 'bindings', 'private'):
                try:
                    _os.mkdir(name, mode=0o700, dir_fd=root)
                except FileExistsError:
                    pass
                dirs[name] = own(_os.open(name, _DIR, dir_fd=root))
            yield dirs

    @_contextmanager
    def _coordinated(self, dirs):
        fd = _os.open('lock', _os.O_CREAT | _os.O_RDWR | _FILE, 0o600,
                      dir_fd=dirs['private'])
        try:
            if not _stat.S_ISREG(_os.fstat(fd).st_mode):
                raise OSError('coordination file is not regular')
            _fcntl.flock(fd, _fcntl.LOCK_EX)
            yield
        finally:
            # Closing releases flock even when an operation raises.
            _os.close(fd)

    @staticmethod
    def _key(artifact_id):
        return _sha256(artifact_id.value.encode('utf-8')).hexdigest()

    @staticmethod
    def _load(directory, name):
        try:
            fd = _os.open(name, _os.O_RDONLY | _FILE, dir_fd=directory)
        except FileNotFoundError:
            return None
        with _os.fdopen(fd, 'rb') as handle:
            if not _stat.S_ISREG(_os.fstat(handle.fileno()).st_mode):
                raise OSError('stored object is not a regular file')
            return handle.read()

    @staticmethod
    def _stage(directory, data):
        name = _uuid4().hex
        fd = _os.open(name, _os.O_WRONLY | _os.O_CREAT | _os.O_EXCL | _FILE,
                      0o600, dir_fd=directory)
        with _os.fdopen(fd, 'wb') as handle:
            handle.write(data)
        return name

    @staticmethod
    def _publish(dirs, temporary, namespace, name):
        # Hard-link publication is atomic and cannot replace an occupied name.
        _os.link(temporary, name, src_dir_fd=dirs['private'],
                 dst_dir_fd=dirs[namespace], follow_symlinks=False)

    def _reference(self, dirs, artifact_id):
        data = self._load(dirs['bindings'], self._key(artifact_id))
        if data is None:
            raise _ArtifactNotFoundError(artifact_id)
        return _decode(data, artifact_id)

    def _payload(self, dirs, reference):
        content = self._load(dirs['blobs'], reference.sha256.value)
        if content is None:
            raise _ArtifactIntegrityError('MISSING_BLOB', artifact_id=reference.artifact_id)
        _check(reference, content)
        return content

    def register(self, reference: _Ref, content: bytes) -> _Ref:
        reference, content = _prepare(reference, content)
        artifact_id = reference.artifact_id
        digest = reference.sha256.value
        with self._io('register', artifact_id), self._directories() as dirs:
            staged = []
            try:
                blob = self._stage(dirs['private'], content)
                staged.append(blob)
                occupied = self._load(dirs['blobs'], digest)
                if occupied is not None:
                    _collision(reference, occupied, content)
                binding = self._stage(dirs['private'], reference.to_canonical_bytes())
                staged.append(binding)
                with self._coordinated(dirs):
                    data = self._load(dirs['bindings'], self._key(artifact_id))
                    if data is not None:
                        existing = _decode(data, artifact_id)
                        if existing != reference:
                            raise _ArtifactBindingConflictError(existing, reference)
                        self._payload(dirs, existing)
                        occupied = self._load(dirs['blobs'], digest)
                        _collision(reference, occupied, content)
                        return existing
                    occupied = self._load(dirs['blobs'], digest)
                    if occupied is None:
                        self._publish(dirs, blob, 'blobs', digest)
                    else:
                        _collision(reference, occupied, content)
                    self._publish(dirs, binding, 'bindings', self._key(artifact_id))
                    # Logical commit point: the complete binding is now visible.
                    return reference
            finally:
                for name in staged:
                    _os.unlink(name, dir_fd=dirs['private'])

    def get_ref(self, artifact_id: _Id) -> _Ref:
        artifact_id = _id(artifact_id)
        with self._io('get_ref', artifact_id), self._directories() as dirs:
            return self._reference(dirs, artifact_id)

    def read(self, artifact_id: _Id) -> bytes:
        artifact_id = _id(artifact_id)
        with self._io('read', artifact_id), self._directories() as dirs:
            return self._payload(dirs, self._reference(dirs, artifact_id))

    def verify(self, artifact_id: _Id) -> _Ref:
        artifact_id = _id(artifact_id)
        with self._io('verify', artifact_id), self._directories() as dirs:
            reference = self._reference(dirs, artifact_id)
            self._payload(dirs, reference)
            return reference
