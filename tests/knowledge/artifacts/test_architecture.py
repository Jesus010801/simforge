"""Phase-owned dependency boundaries, exports, state, and import safety.

The shared storage package contains two independently checked architectural
layers. Classifying a module does not exempt it from its layer's assertions.
"""
import ast
from abc import ABCMeta
import importlib
from importlib.util import resolve_name
import inspect
from pathlib import Path
import subprocess
import sys
import types
import pytest
from sski_artifact_contract import ref
from simforge.knowledge.storage import artifact_registry as contract
from simforge.knowledge.storage.memory_artifact_registry import InMemoryArtifactRegistry
from simforge.knowledge.storage.filesystem_artifact_registry import FilesystemArtifactRegistry

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / 'simforge' / 'knowledge'
PREFIX = 'simforge.knowledge.'
PHASE_2 = (
    'identity.__init__', 'identity.errors', 'identity.records', 'identity.registry',
    'storage.__init__', 'storage.memory_registry',
)
ERRORS = {
    'ArtifactRegistryError', 'InvalidArtifactOperationError', 'ArtifactNotFoundError',
    'ArtifactBindingConflictError', 'ArtifactIntegrityError', 'ArtifactStorageIOError',
}
EXPORTS = {
    'storage.artifact_registry': {'ArtifactRegistry'} | ERRORS,
    'storage.memory_artifact_registry': {'InMemoryArtifactRegistry'},
    'storage.filesystem_artifact_registry': {'FilesystemArtifactRegistry'},
}
STDLIB = {
    'storage.artifact_registry': {'hashlib', 'typing'},
    'storage.memory_artifact_registry': {'threading'},
    'storage.filesystem_artifact_registry': {'contextlib', 'hashlib', 'fcntl', 'os', 'stat', 'uuid'},
}
PROTOCOL = PREFIX + 'storage.artifact_registry'


def _source(suffix):
    return BASE / (suffix.replace('.', '/') + '.py')


def _imports(tree, module):
    """Resolve Python relative levels before applying architectural rules."""
    package = module.rpartition('.')[0]
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for alias in node.names:
                yield alias.name, ()
        elif isinstance(node, ast.ImportFrom):
            target = '.' * node.level + (node.module or '')
            yield resolve_name(target, package), tuple(alias.name for alias in node.names)


def _forward_boundary(tree, suffix):
    helpers = {name for name, value in vars(contract).items() if inspect.isfunction(value)
               and value.__module__ == PROTOCOL and name.startswith('_')}
    for module, names in _imports(tree, PREFIX + suffix):
        assert '*' not in names, 'wildcard dependency hides imported API'
        if module == PREFIX + 'domain':
            assert names and set(names) <= {'ArtifactRef', 'EntityId'}, (suffix, module, names)
        elif module == PROTOCOL:
            assert suffix != 'storage.artifact_registry', 'protocol must not import itself'
            assert names and set(names) <= ERRORS | {'ArtifactRegistry'} | helpers
        else:
            assert module in STDLIB[suffix], (suffix, module, names)
    # Dynamic importing/execution would evade the static layer graph. The
    # accepted implementation has no need for it (import guards also run below).
    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            name = node.func.id if isinstance(node.func, ast.Name) else getattr(node.func, 'attr', '')
            assert name not in {'__import__', 'import_module', 'exec', 'eval'}, name


def _reverse_boundary(tree, module, forbidden):
    for target, names in _imports(tree, module):
        # Include symbol/submodule imports, e.g. from .. import storage.
        candidates = (target, *(target + '.' + name for name in names))
        assert not any(candidate == prefix or candidate.startswith(prefix + '.')
                       for candidate in candidates for prefix in forbidden), (module, target, names)


def test_module_ownership_accounting():
    # Account for this shared package only, not repository-wide filename patterns.
    expected = {name for name in PHASE_2 if name.startswith('storage.')} | set(EXPORTS)
    actual = {'storage.' + str(path.relative_to(BASE / 'storage').with_suffix('')).replace('/', '.')
              for path in (BASE / 'storage').rglob('*.py')}
    assert actual == expected, (actual - expected, expected - actual)
    identity = {'identity.' + str(path.relative_to(BASE / 'identity').with_suffix('')).replace('/', '.')
                for path in (BASE / 'identity').rglob('*.py')}
    assert identity == {name for name in PHASE_2 if name.startswith('identity.')}


def test_domain_has_no_reverse_infrastructure_dependency():
    for path in (BASE / 'domain').rglob('*.py'):
        suffix = str(path.relative_to(BASE).with_suffix('')).replace('/', '.')
        _reverse_boundary(ast.parse(path.read_text()), PREFIX + suffix,
                          (PREFIX + 'storage', PREFIX + 'identity'))


def test_phase2_has_no_artifact_dependency():
    forbidden = tuple(PREFIX + suffix for suffix in EXPORTS)
    for suffix in PHASE_2:
        _reverse_boundary(ast.parse(_source(suffix).read_text()), PREFIX + suffix, forbidden)


@pytest.mark.parametrize('suffix', tuple(EXPORTS))
def test_import_boundary(suffix):
    _forward_boundary(ast.parse(_source(suffix).read_text()), suffix)


@pytest.mark.parametrize('source', [
    'from ..identity.registry import EntityRegistry',
    'from .memory_registry import InMemoryEntityRegistry',
    'from ...storage.artifact_registry import ArtifactRegistry',
    'from .. import compiler',
    'from simforge.knowledge.domain import _DomainModel',
    'from simforge.knowledge.runtime import BundleReader',
    'from simforge.knowledge.federation import SourceAdapter',
    'from simforge.knowledge.importers import KnowledgeImporter',
    'from simforge.knowledge.resolver import Resolver',
    'from simforge.knowledge.policies import PolicyEngine',
    'import requests', 'import socket', 'import sqlite3', 'import psycopg',
    '__import__("simforge.knowledge.compiler")',
])
def test_forward_boundary_negative_controls(source):
    with pytest.raises(AssertionError):
        _forward_boundary(ast.parse(source), 'storage.memory_artifact_registry')


@pytest.mark.parametrize('source', [
    'from .artifact_registry import ArtifactRegistry',
    'from ..storage.artifact_registry import ArtifactIntegrityError',
    'from simforge.knowledge.storage.artifact_registry import ArtifactRegistry',
])
def test_correct_relative_imports_are_accepted(source):
    _forward_boundary(ast.parse(source), 'storage.memory_artifact_registry')


@pytest.mark.parametrize('module,source', [
    (PREFIX + 'domain.artifacts', 'from ..storage import artifact_registry'),
    (PREFIX + 'domain.artifacts', 'from .. import storage'),
    (PREFIX + 'identity.registry', 'from ..storage.artifact_registry import ArtifactRegistry'),
    (PREFIX + 'storage.memory_registry', 'from . import filesystem_artifact_registry'),
])
def test_reverse_boundary_negative_controls(module, source):
    with pytest.raises(AssertionError):
        _reverse_boundary(ast.parse(source), module, (PREFIX + 'storage',))


def _immutable(value):
    return (type(value) in (str, bytes, int, float, bool, type(None))
            or type(value) in (tuple, frozenset) and all(_immutable(item) for item in value))


def _constant_expression(node):
    if isinstance(node, ast.Constant):
        return _immutable(node.value)
    if isinstance(node, ast.Tuple):
        return all(_constant_expression(item) for item in node.elts)
    if isinstance(node, ast.UnaryOp):
        return _constant_expression(node.operand)
    if isinstance(node, ast.BinOp):
        return _constant_expression(node.left) and _constant_expression(node.right)
    # Imported immutable flags (e.g. os.O_NOFOLLOW) are checked by value too.
    return isinstance(node, (ast.Name, ast.Attribute))


def _declarations_only(tree):
    for node in tree.body:
        if isinstance(node, (ast.Import, ast.ImportFrom, ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        if isinstance(node, ast.ClassDef):
            _declarations_only(node)
            continue
        if isinstance(node, ast.Expr) and isinstance(node.value, ast.Constant):
            continue  # docstrings / protocol ellipsis
        if isinstance(node, (ast.Assign, ast.AnnAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            if all(isinstance(target, ast.Name) and target.id == '__all__' for target in targets):
                assert isinstance(node.value, (ast.List, ast.Tuple))
                assert all(isinstance(item, ast.Constant) and type(item.value) is str for item in node.value.elts)
            else:
                assert node.value is None or _constant_expression(node.value), ast.dump(node)
            continue
        raise AssertionError('eager module/class execution: ' + ast.dump(node))


@pytest.mark.parametrize('suffix', tuple(EXPORTS))
def test_no_global_registry_state(suffix):
    _declarations_only(ast.parse(_source(suffix).read_text()))
    module = importlib.import_module(PREFIX + suffix)
    def check_values(namespace, owner=None):
        for name, value in namespace.items():
            # ABCMeta creates this interpreter cache for Protocol classes. It
            # is not application state; source declarations are checked above.
            if name == '_abc_impl' and isinstance(owner, ABCMeta):
                continue
            if name.startswith('__') or isinstance(value, types.ModuleType) or inspect.isroutine(value):
                continue
            if inspect.isclass(value):
                if value.__module__ == module.__name__:
                    check_values(vars(value), value)
                continue
            if isinstance(value, (staticmethod, classmethod, property)):
                continue
            assert _immutable(value), (suffix, name, type(value))
    check_values(vars(module))


@pytest.mark.parametrize('source', [
    '_state = {}', '_state = dict()', '_registry = InMemoryArtifactRegistry()',
    '_registry = FilesystemArtifactRegistry("root")',
    'class Holder:\n    state = {}',
    'if True:\n    _state = {}',
])
def test_global_state_negative_controls(source):
    with pytest.raises(AssertionError):
        _declarations_only(ast.parse(source))


@pytest.mark.parametrize('suffix', tuple(EXPORTS))
def test_exact_exports(suffix):
    module = importlib.import_module(PREFIX + suffix)
    assert len(module.__all__) == len(EXPORTS[suffix])
    assert set(module.__all__) == EXPORTS[suffix]
    assert all(not name.startswith('_') for name in module.__all__)
    # Inspect real module attributes, not only the star-import declaration.
    # Dunder module metadata is intentionally excluded; private aliases are OK.
    assert {name for name in vars(module) if not name.startswith('_')} == EXPORTS[suffix]
    namespace = {}
    exec('from ' + module.__name__ + ' import *', namespace)
    assert set(namespace) - {'__builtins__'} == EXPORTS[suffix]
    owned_public = {name for name, value in vars(module).items()
                    if not name.startswith('_') and getattr(value, '__module__', None) == module.__name__}
    assert owned_public == EXPORTS[suffix]
    assert all(inspect.isclass(getattr(module, name)) for name in module.__all__)


def test_public_contract():
    for cls in (contract.ArtifactRegistry, InMemoryArtifactRegistry, FilesystemArtifactRegistry):
        assert {name for name, method in inspect.getmembers(cls, inspect.isfunction)
                if not name.startswith('_')} == {'register', 'get_ref', 'read', 'verify'}
        assert list(inspect.signature(cls.register).parameters) == ['self', 'reference', 'content']
        for method in ('get_ref', 'read', 'verify'):
            assert list(inspect.signature(getattr(cls, method)).parameters) == ['self', 'artifact_id']


def test_error_hierarchy():
    expected = {'InvalidArtifactOperationError': 'INVALID_ARGUMENT',
        'ArtifactNotFoundError': 'NOT_FOUND', 'ArtifactBindingConflictError': 'BINDING_CONFLICT',
        'ArtifactIntegrityError': 'INTEGRITY_FAILURE', 'ArtifactStorageIOError': 'STORAGE_IO_FAILURE'}
    for name, category in expected.items():
        cls = getattr(contract, name)
        assert cls.__bases__ == (contract.ArtifactRegistryError,)
        assert cls.category == category


def test_backend_errors_keep_canonical_exception_identity():
    for registry_type in (InMemoryArtifactRegistry, FilesystemArtifactRegistry):
        assert contract.ArtifactIntegrityError.__module__ == PROTOCOL
        assert contract.ArtifactBindingConflictError.__module__ == PROTOCOL
        assert 'ArtifactIntegrityError' not in vars(importlib.import_module(
            'simforge.knowledge.storage.' + (
                'memory_artifact_registry' if registry_type is InMemoryArtifactRegistry
                else 'filesystem_artifact_registry')))
        assert 'ArtifactBindingConflictError' not in vars(importlib.import_module(
            'simforge.knowledge.storage.' + (
                'memory_artifact_registry' if registry_type is InMemoryArtifactRegistry
                else 'filesystem_artifact_registry')))
        if registry_type is FilesystemArtifactRegistry:
            import tempfile
            from pathlib import Path
            with tempfile.TemporaryDirectory() as directory:
                registry = registry_type(Path(directory))
                registry.register(ref(), b'payload')
                with pytest.raises(contract.ArtifactBindingConflictError) as caught:
                    registry.register(ref(media_type='text/plain'), b'payload')
                assert type(caught.value) is contract.ArtifactBindingConflictError
                (Path(directory) / 'blobs' / ref().sha256.value).write_bytes(b'corrupt')
                with pytest.raises(contract.ArtifactIntegrityError) as caught:
                    registry.register(ref(), b'payload')
                assert type(caught.value) is contract.ArtifactIntegrityError
        else:
            registry = registry_type()
            registry.register(ref(), b'payload')
            with pytest.raises(contract.ArtifactBindingConflictError) as caught:
                registry.register(ref(media_type='text/plain'), b'payload')
            assert type(caught.value) is contract.ArtifactBindingConflictError


_IMPORT_GUARD = r'''
import sys, os, importlib, fcntl, types, inspect
sys.path.insert(0, sys.argv[1])
entry = sys.argv[2]
artifacts = ('simforge.knowledge.storage.artifact_registry',
             'simforge.knowledge.storage.memory_artifact_registry',
             'simforge.knowledge.storage.filesystem_artifact_registry')
forbidden = ('simforge.knowledge.federation', 'simforge.knowledge.importers',
    'simforge.knowledge.resolver', 'simforge.knowledge.policies',
    'simforge.knowledge.compiler', 'simforge.knowledge.runtime',
    'requests', 'httpx', 'socket', 'subprocess', 'sqlite3', 'sqlalchemy',
    'psycopg', 'psycopg2', 'duckdb', 'core', 'runtime', 'builders', 'executors',
    'workflows', 'ligand', 'openmm', 'gromacs')
if entry in artifacts:
    forbidden += ('simforge.knowledge.identity', 'simforge.knowledge.storage.memory_registry')
else:
    forbidden += artifacts
class Block:
    def find_spec(self, fullname, path=None, target=None):
        if any(fullname == name or fullname.startswith(name + '.') for name in forbidden):
            raise AssertionError('import guard: ' + fullname)
sys.meta_path.insert(0, Block())
def audit(event, args):
    if event.startswith(('socket.', 'subprocess.', 'os.exec', 'os.spawn', 'os.fork', 'fcntl.')) or event in {
        'os.system', 'os.mkdir', 'os.remove', 'os.rmdir', 'os.rename', 'os.link',
        'os.symlink', 'os.truncate', 'os.chmod', 'os.chown', 'sqlite3.connect'}:
        raise AssertionError('import guard: ' + event)
    if event == 'open':
        mode, flags = args[1], args[2]
        writing = os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND
        if (isinstance(mode, str) and any(c in mode for c in 'wax+')) or (isinstance(flags, int) and flags & writing):
            raise AssertionError('import guard: filesystem write')
sys.addaudithook(audit)
importlib.import_module(entry)
assert not any(name == prefix or name.startswith(prefix + '.') for name in sys.modules for prefix in forbidden)
for name in artifacts:
    module = sys.modules.get(name)
    if module is None:
        continue
    for key, value in vars(module).items():
        if key.startswith('__') or isinstance(value, types.ModuleType) or inspect.isclass(value) or inspect.isroutine(value):
            continue
        assert type(value) in (str, bytes, int, float, bool, type(None), tuple, frozenset), ('singleton state', name, key)
if len(sys.argv) > 3:
    exec(sys.argv[3])
print('safe import')
'''


@pytest.mark.parametrize('entry', tuple(PREFIX + suffix for suffix in EXPORTS) + (
    PREFIX + 'domain', PREFIX + 'identity', PREFIX + 'storage.memory_registry',
    'simforge.knowledge', PREFIX + 'storage',
))
def test_fresh_interpreter_import_safety(tmp_path, entry):
    result = subprocess.run([sys.executable, '-I', '-B', '-c', _IMPORT_GUARD, str(ROOT), entry],
                            cwd=tmp_path, capture_output=True, text=True, timeout=20)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == 'safe import'
    assert not tuple(tmp_path.iterdir())


@pytest.mark.parametrize('operation', [
    'open("unexpected", "wb")', 'os.mkdir("unexpected")',
    'fcntl.flock(0, fcntl.LOCK_EX)',
    'importlib.import_module("socket")',
    'importlib.import_module("subprocess")',
    'importlib.import_module("simforge.knowledge.identity")',
])
def test_import_guard_negative_controls(tmp_path, operation):
    result = subprocess.run([sys.executable, '-I', '-B', '-c', _IMPORT_GUARD, str(ROOT),
                             PROTOCOL, operation], cwd=tmp_path, capture_output=True,
                            text=True, timeout=20)
    assert result.returncode != 0
    assert 'import guard:' in result.stderr
    assert not tuple(tmp_path.iterdir())
