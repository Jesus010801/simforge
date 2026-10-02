"""Shared result semantics of every transactional primitive (core.transaction).

``ok`` (valid terminal outcome) and ``changed`` (files/state mutated) are
independent: an idempotent NOT_REQUIRED must never stop a pipeline.
"""
import pytest

from core.gromacs.models import AddIonsResult, SetBoxResult, SolvateResult
from core.ligand_ops.models import IntegrateTopologyResult, PlaceLigandResult, PrepareParameterizationResult
from core.transaction.models import OperationResult, OpStatus

EXPECTED = {
    OpStatus.SUCCEEDED: (True, True),
    OpStatus.REUSED: (True, False),
    OpStatus.NOT_REQUIRED: (True, False),
    OpStatus.RENDERED: (False, False),
    OpStatus.FAILED: (False, False),
    OpStatus.PRECONDITION_FAILED: (False, False),
    OpStatus.TOOL_UNAVAILABLE: (False, False),
    OpStatus.OUTPUT_PROMOTED_PROVENANCE_FAILED: (False, True),
}
RESULT_TYPES = [OperationResult, SetBoxResult, SolvateResult, AddIonsResult,
                PlaceLigandResult, PrepareParameterizationResult, IntegrateTopologyResult]


def test_every_status_is_classified():
    assert set(EXPECTED) == set(OpStatus)


@pytest.mark.parametrize("cls", RESULT_TYPES)
@pytest.mark.parametrize("status", list(OpStatus))
def test_ok_and_changed(cls, status):
    r = cls(operation="x", status=status, request={})
    assert (r.ok, r.changed) == EXPECTED[status]


def test_not_required_is_distinct_from_succeeded():
    assert OpStatus.NOT_REQUIRED != OpStatus.SUCCEEDED
    nr = OperationResult(operation="x", status=OpStatus.NOT_REQUIRED, request={})
    assert nr.ok and not nr.changed and nr.status.value == "not_required"
