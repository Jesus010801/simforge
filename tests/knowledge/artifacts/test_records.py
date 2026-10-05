from sski_artifact_contract import RegistryBehavior


class TestRegistryContract(RegistryBehavior):
    pass


import pytest
from sski_artifact_contract import ref
from simforge.knowledge.storage.artifact_registry import InvalidArtifactOperationError


@pytest.mark.parametrize('value', [None, {}, 'reference', 1])
def test_invalid_reference(registry, value):
    with pytest.raises(InvalidArtifactOperationError) as caught:
        registry.register(value, b'payload')
    assert caught.value.field_path == ('reference',)


@pytest.mark.parametrize('field,bad', [('sha256', 'z' * 64), ('artifact_id', '../escape')])
def test_nested_bypass(registry, field, bad):
    reference = ref()
    object.__setattr__(getattr(reference, field), 'value', bad)
    with pytest.raises(InvalidArtifactOperationError):
        registry.register(reference, b'payload')


def test_argument_binding_remains_type_error(registry):
    with pytest.raises(TypeError):
        registry.register(ref())
