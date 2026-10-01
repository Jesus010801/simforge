"""State -> operation tables for the declarative planner (no files involved)."""
from __future__ import annotations

import pytest

from core.assembly.models import Facet, FacetStatus, MolecularState, Progress
from core.assembly.operations import CATALOG, OperationSpec
from core.assembly.planner import plan_assembly
from core.assembly.state import FACET_ORDER

S, A, I, U, NA = (FacetStatus.SATISFIED, FacetStatus.ABSENT, FacetStatus.INCONSISTENT,
                  FacetStatus.UNKNOWN, FacetStatus.NOT_APPLICABLE)


def state(progress=Progress.SOLVATED, **over):
    base = {p: S for p in FACET_ORDER}
    base.update(over)
    return MolecularState(root="/x", progress=progress,
                          facets={p: Facet(name=p, status=s, detail=f"{p}:{s.value}") for p, s in base.items()})


def names(plan):
    return [o.operation for o in plan.operations]


def test_everything_satisfied_means_nothing_to_do():
    plan = plan_assembly(state())
    assert plan.status == "nothing_to_do" and plan.operations == []


def test_unknown_facet_schedules_validation_not_construction():
    plan = plan_assembly(state(membrane_core_water=U))
    assert names(plan) == ["VALIDATE_MEMBRANE_CORE_WATER"]
    assert all(o.kind.value == "validate" for o in plan.operations)


def test_unknown_without_a_validator_blocks():
    plan = plan_assembly(state(ligand_parameterization=U))
    assert plan.status == "blocked"
    assert "PARAMETERIZE_LIGAND" not in names(plan)
    assert any("ligand_parameterization is unknown" in r for r in plan.blocking_reasons)


def test_solvation_invalidation_pulls_in_cleanup_sync_and_ions():
    plan = plan_assembly(state(Progress.ASSEMBLED, solvent=A, ions=A, preflight=U))
    seq = names(plan)
    assert seq.index("SOLVATE") < seq.index("CLEAN_MEMBRANE_CORE_WATER") < seq.index("SYNCHRONIZE_TOPOLOGY") \
        < seq.index("ADD_IONS") < seq.index("GROMPP_PREFLIGHT")


def test_without_membrane_solvation_does_not_create_cleanup():
    plan = plan_assembly(state(Progress.ASSEMBLED, solvent=A, ions=A, preflight=U, membrane_core_water=NA))
    assert names(plan) == ["SOLVATE", "ADD_IONS", "GROMPP_PREFLIGHT"]


def test_inconsistent_ions_are_never_rebuilt_automatically():
    plan = plan_assembly(state(Progress.IONIZED, ions=I))
    assert "ADD_IONS" not in names(plan) and plan.status == "blocked"


def test_count_drift_is_repaired_not_rebuilt():
    plan = plan_assembly(state(topology_synchronized=I, preflight=U))
    assert names(plan) == ["SYNCHRONIZE_TOPOLOGY", "GROMPP_PREFLIGHT"]


def test_catalog_order_does_not_change_the_plan():
    st = state(Progress.PARTIALLY_ASSEMBLED, ligand_topology_normalized=A, ligand_parameterized_pose=A,
               ligand_pose_geometry=A, atomtype_namespace=A, master_topology=A, topology_synchronized=A,
               topology_validated=A, solvent=A, ions=A, preflight=U)
    a = plan_assembly(st)
    b = plan_assembly(st, catalog=tuple(reversed(CATALOG)))
    assert names(a) == names(b)


def test_every_planned_dependency_precedes_its_dependent():
    st = state(Progress.INPUTS, protein_topology=A, ligand_topology_normalized=A, ligand_parameterized_pose=A,
               ligand_pose_geometry=A, atomtype_namespace=A, master_topology=A, topology_synchronized=A,
               topology_validated=A, box_valid=A, solvent=A, ions=A, preflight=U)
    plan = plan_assembly(st)
    pos = {o.step_id: k for k, o in enumerate(plan.operations)}
    for o in plan.operations:
        assert all(pos[d] < pos[o.step_id] for d in o.depends_on)
    assert plan.mermaid                                    # rendered by WorkflowGraph


def test_simulation_started_short_circuits():
    plan = plan_assembly(state(Progress.SIMULATION_STARTED, membrane_core_water=U))
    assert plan.operations == [] and plan.status == "nothing_to_do"
    assert all("already entered simulation" in s.reason for s in plan.skipped)


def test_catalog_is_declarative():
    for op in CATALOG:
        assert isinstance(op, OperationSpec)
        assert not any(callable(getattr(op, f)) for f in ("requires", "establishes", "invalidates"))
        assert set(op.requires) | set(op.establishes) | set(op.invalidates) <= set(FACET_ORDER)
