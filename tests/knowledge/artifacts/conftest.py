"""Isolated backend factories and namespaced collection for frozen test names."""
import importlib.util
import sys
from pathlib import Path
import pytest
from simforge.knowledge.storage.memory_artifact_registry import InMemoryArtifactRegistry
from simforge.knowledge.storage.filesystem_artifact_registry import FilesystemArtifactRegistry

# This directory must not shadow Phase 2's unqualified registry_contract import.
_here = str(Path(__file__).parent.resolve())
sys.path[:] = [entry for entry in sys.path if str(Path(entry).resolve()) != _here]

_spec = importlib.util.spec_from_file_location('sski_artifact_contract', Path(__file__).with_name('registry_contract.py'))
_contract = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _contract
_spec.loader.exec_module(_contract)


@pytest.fixture(params=['memory', 'filesystem'])
def registry_factory(request, tmp_path):
    counter = 0
    def factory():
        nonlocal counter
        counter += 1
        return (InMemoryArtifactRegistry() if request.param == 'memory' else
                FilesystemArtifactRegistry(tmp_path / str(counter)))
    return factory


@pytest.fixture
def registry(registry_factory):
    return registry_factory()


class _ArtifactModule(pytest.Module):
    def _getobj(self):
        name = '_sski_phase3_tests_' + self.path.stem
        spec = importlib.util.spec_from_file_location(name, self.path)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
        return module


def pytest_pycollect_makemodule(module_path, parent):
    return _ArtifactModule.from_parent(parent, path=module_path)


def pytest_collection_modifyitems(session):
    # Frozen Phase 2 performs a runtime `from conftest import _memory_overlap`.
    # Preserve that original module binding; do not replace any test/helper.
    identity_conftest = Path(__file__).parents[1] / 'identity' / 'conftest.py'
    for plugin in session.config.pluginmanager.get_plugins():
        filename = getattr(plugin, '__file__', None)
        if filename and Path(filename).resolve() == identity_conftest.resolve():
            sys.modules['conftest'] = plugin
            break
