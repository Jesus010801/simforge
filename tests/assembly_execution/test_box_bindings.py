"""S5d box bindings through the fixed-point executor (real set_box; post-topology tail faked)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from core.assembly.adapters.structure import read_gro
from core.assembly.attestations import read_attestations
from core.assembly.models import FacetStatus
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.target import AssemblyTarget
from core.assembly.workspace import WorkspaceLayout
from core.assembly_execution.box_bindings import NormalizeBoxBinding, ValidateBoxBinding
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from tests.assembly import _toy
from tests.assembly_execution import _fake
from tests.assembly_execution.conftest import journal, tree_hash, user_files
from tests.gromacs._helpers import requires_gmx

REG = lambda: _fake.tail_registry().with_bindings(NormalizeBoxBinding(), ValidateBoxBinding())


def run(root, box, **kw):
    t = AssemblyTarget.model_validate({"box": box})
    return execute(root, ExecuteOptions(assemble=AssembleOptions(target=t), **kw), registry=REG())


def ops(r):
    return [it.operation for it in r.iterations if it.outcome]


@pytest.fixture
def membrane(tmp_path):
    root = tmp_path / "m"
    _toy.build(root, ligand="integrated", master=True, water=0)
    return root


@pytest.fixture
def solute(tmp_path):
    root = tmp_path / "s"
    _toy.build(root, ligand="integrated", master=True, water=0, membrane=False)
    return root


def _out(root, r):
    it = next(it for it in r.iterations if it.operation == "NORMALIZE_BOX")
    return it, root / it.outcome.outputs[0]["path"]


def test_missing_recenter_is_a_decision(membrane):
    before = tree_hash(membrane)
    r = run(membrane, {"mode": "normal_axis_only", "normal_length_nm": 15.0})
    assert r.stop_reason == StopReason.DECISION_REQUIRED and [d["id"] for d in r.decisions] == ["target.box.recenter"]
    assert tree_hash(membrane) == before


@requires_gmx
def test_normal_axis_only_preserve_box_center_through_the_executor(membrane):
    before_files = user_files(membrane)
    gro0 = read_gro(membrane / "system.gro")
    r = run(membrane, {"mode": "normal_axis_only", "normal_length_nm": 15.0, "recenter": "preserve_box_center"})
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert ops(r)[0] == "NORMALIZE_BOX" and "VALIDATE_BOX" not in ops(r)      # compliance recognized directly
    it, out = _out(membrane, r)
    assert it.effect["observed"]["box_valid"] == "satisfied"
    res = it.outcome.result
    L0 = np.array(gro0.box_lengths())
    assert res["requested_translation_nm"] == [0.0, 0.0, round((15.0 - L0[2]) / 2, 6)]
    gro1 = read_gro(out)
    assert np.allclose(gro1.box_lengths(), [L0[0], L0[1], 15.0])
    d = gro1.coords - gro0.coords
    assert np.allclose(d - d.mean(0), 0, atol=1.1e-3) and np.allclose(d.mean(0), [0, 0, (15.0 - L0[2]) / 2], atol=1e-3)
    o = reason(membrane, AssembleOptions(mode="execute"))
    edge = [e for e in o.lineage.verified if e.operation == "set_box"][0]
    assert [r_ for r_, _, _ in edge.outputs] == ["output_coordinates"]          # coordinates-only lineage
    assert user_files(membrane) == before_files                                # topology (and inputs) untouched


@requires_gmx
@pytest.mark.parametrize("policy", ["none", "geometric", "preserve_box_center"])
def test_fixed_box_recenter_policies(solute, policy):
    gro0 = read_gro(solute / "system.gro")
    r = run(solute, {"mode": "fixed", "vectors_nm": [8.0, 8.0, 14.0], "recenter": policy})
    assert r.stop_reason == StopReason.CONVERGED
    _, out = _out(solute, r)
    gro1 = read_gro(out)
    t = (gro1.coords - gro0.coords).mean(0)
    L0, L1 = np.array(gro0.box_lengths()), np.array([8.0, 8.0, 14.0])
    expected = {"none": np.zeros(3), "geometric": L1 / 2 - gro0.coords.mean(0),
                "preserve_box_center": (L1 - L0) / 2}[policy]
    assert np.allclose(t, expected, atol=1.1e-3)


@requires_gmx
def test_padding_for_a_non_membrane_solute(solute):
    r = run(solute, {"mode": "padding", "padding_nm": 2.5, "recenter": "geometric"})
    assert r.stop_reason == StopReason.CONVERGED and ops(r)[0] == "NORMALIZE_BOX"


def test_membrane_padding_and_lateral_changes_need_permission(membrane):
    r = run(membrane, {"mode": "padding", "padding_nm": 5.0, "recenter": "geometric"})   # needs a bigger box
    assert r.stop_reason == StopReason.PRECONDITION_FAILED and "lateral" in r.message
    r = run(membrane, {"mode": "fixed", "vectors_nm": [7.0, 6.0, 12.0], "recenter": "none"})
    assert r.stop_reason == StopReason.PRECONDITION_FAILED and "allow_lateral_change" in r.message


def test_a_solvated_box_is_never_mutated(tmp_path):
    root = tmp_path / "solv"
    _toy.build(root, ligand="integrated", master=True, water=20, membrane=False)
    r = run(root, {"mode": "fixed", "vectors_nm": [8.0, 8.0, 14.0], "recenter": "none"})
    assert r.stop_reason == StopReason.PRECONDITION_FAILED and "already solvated" in r.message


def test_an_invalid_preserved_box_is_never_mutated(solute):
    r = run(solute, {"mode": "preserve", "cutoff_nm": 4.0})                     # 6 nm < 2 x 4 nm
    assert r.stop_reason == StopReason.BLOCKED and "preserves it" in r.message


@requires_gmx
def test_second_run_is_idempotent(membrane):
    box = {"mode": "normal_axis_only", "normal_length_nm": 15.0, "recenter": "preserve_box_center"}
    run(membrane, box)
    snapshot = tree_hash(membrane)
    r = run(membrane, box)
    assert r.stop_reason == StopReason.NOTHING_TO_DO and r.operations_executed == 0
    assert tree_hash(membrane) == snapshot
    assert len([e for e in journal(membrane) if e["event"] == "OPERATION_STARTED"
                and e["operation"] == "NORMALIZE_BOX"]) == 1                     # never translated twice


def _outside_box(root):
    """A solvated system whose waters lie outside a smaller box: box_valid is UNKNOWN."""
    _toy.build(root, ligand="integrated", master=True, water=20, membrane=False)
    gro = root / "system.gro"
    lines = gro.read_text().splitlines()
    gro.write_text("\n".join(lines[:-1] + ["   6.00000   6.00000   6.30000"]) + "\n")


def test_validate_box_reports_generic_validity_and_target_compliance(tmp_path):
    root = tmp_path / "u"
    _outside_box(root)
    assert reason(root, AssembleOptions(mode="execute")).state.facets["box_valid"].status == FacetStatus.UNKNOWN
    r = run(root, {"mode": "preserve"})
    assert "VALIDATE_BOX" in ops(r) and r.stop_reason == StopReason.CONVERGED
    (att,) = [a for a, _ in read_attestations(WorkspaceLayout(root))[0] if a.facet == "box_valid"
              and not a.derived_from]                                    # (the fake ADD_IONS propagates it)
    assert att.status == FacetStatus.SATISFIED
    assert att.summary["generic_valid"] is True and att.summary["target_compliant"] is None
    names = {c["name"] for c in att.summary["criteria"]}
    assert {"positive_lengths", "minimum_image", "molecules_whole"} <= names
    assert [c for c in att.summary["criteria"] if c["name"] == "minimum_image"][0]["evaluated"] is False


def test_box_attestation_goes_stale_with_coordinates_and_target(tmp_path):
    root = tmp_path / "st"
    _outside_box(root)
    box = {"mode": "fixed", "vectors_nm": [6.0, 6.0, 6.3], "recenter": "none"}
    run(root, box, max_operations=1)
    o = reason(root, AssembleOptions(mode="execute", target=AssemblyTarget.model_validate({"box": box})))
    assert o.state.facets["box_valid"].status == FacetStatus.SATISFIED
    other = dict(box, vectors_nm=[6.0, 6.0, 6.30001])                     # same geometry within tolerance
    o = reason(root, AssembleOptions(mode="execute", target=AssemblyTarget.model_validate({"box": other})))
    assert any(not v.valid and "box_target" in v.reason for v in o.attestations)
    gro = root / "system.gro"
    gro.write_text(gro.read_text().replace("toy system", "toy system (edited)"))
    o = reason(root, AssembleOptions(mode="execute", target=AssemblyTarget.model_validate({"box": box})))
    assert o.state.facets["box_valid"].status == FacetStatus.UNKNOWN
