"""S5c ligand bindings on toy projects (real S3 primitives; the post-topology tail is faked)."""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from core.assembly.adapters.topology import parse_topology
from core.assembly.pipeline import AssembleOptions
from core.assembly.target import AssemblyTarget
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.ligand_bindings import (
    AssembleTopologyBinding, PlaceLigandBinding, PrepareParameterizationBinding,
)
from core.assembly_execution.models import StopReason
from core.provenance import gromacs_data_prefix
from tests.assembly import _toy
from tests.assembly_execution import _fake
from tests.assembly_execution.conftest import journal, tree_hash, user_files

TARGET = {"solvent": {"water_include": "toyff.ff/water.itp"}, "ions": {"include": "toyff.ff/ions.itp"}}


def registry(place=None):
    return _fake.tail_registry().with_bindings(PrepareParameterizationBinding(), place or PlaceLigandBinding(),
                                               AssembleTopologyBinding())


def run(root, t=None, reg=None, **kw):
    t = AssemblyTarget.model_validate(TARGET if t is None else t)
    return execute(root, ExecuteOptions(assemble=AssembleOptions(target=t), **kw), registry=reg or registry())


def ops(r):
    return [it.operation for it in r.iterations if it.outcome is not None]


def started(root, op):
    return [e for e in journal(root) if e["event"] == "OPERATION_STARTED" and e["operation"] == op]


def results(r):
    return {it.operation: it.outcome.result for it in r.iterations if it.outcome and it.outcome.result}


@pytest.fixture
def pose(tmp_path):
    root = tmp_path / "pose"
    _toy.build(root, ligand="pose")                    # rotated coordinate-only TOLU pose, no master
    return root


# ── grouping, compose branch, charges ───────────────────────────────────────

def test_grouped_operations_run_once_and_compose_converges(pose):
    before = user_files(pose)
    r = run(pose)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert ops(r)[:3] == ["NORMALIZE_LIGAND_PARAMETERIZATION", "TRANSFER_LIGAND_POSE", "ASSEMBLE_TOPOLOGY"]
    # NORMALIZE+RESOLVE and TRANSFER+REPLACE: one transaction each, the second concept never selected
    assert len(started(pose, "NORMALIZE_LIGAND_PARAMETERIZATION")) == 1 and not started(pose, "RESOLVE_ATOMTYPE_NAMESPACE")
    assert len(started(pose, "TRANSFER_LIGAND_POSE")) == 1 and not started(pose, "REPLACE_LIGAND_COORDINATES")
    first = r.iterations[0]
    assert set(first.effect["expected"]) >= {"ligand_topology_normalized", "atomtype_namespace"}
    assert first.effect["missing"] == []
    res = results(r)
    prep = res["NORMALIZE_LIGAND_PARAMETERIZATION"]
    assert prep["namespace_prefix"] == "TOL" and prep["total_charge_before_e"] == prep["total_charge_after_e"] == 0.0001
    tr = res["TRANSFER_LIGAND_POSE"]["transfer"]
    assert tr["decision"] == "rigid_transfer" and tr["direct_pose_rmsd_nm"] > 1.0 and tr["correspondence_fit_rmsd_nm"] < 0.01
    asm = res["ASSEMBLE_TOPOLOGY"]
    assert asm["mode"] == "compose_from_components" and asm["component_charges_e"]["TOL"] == 0.0001
    top = parse_topology(pose / ".simforge/assembly/artifacts" / Path(asm["outputs"][0]["path"]).name,
                         data_dir=gromacs_data_prefix())
    assert top.molecules[:3] == [("Protein_chain_A", 1), ("DPP", 1), ("TOL", 1)]          # DPP 1 = one molecule
    assert not top.missing_includes
    assert user_files(pose) == before


def test_second_run_is_idempotent(pose):
    run(pose)
    snapshot = tree_hash(pose)
    r = run(pose)
    assert r.stop_reason == StopReason.NOTHING_TO_DO and r.operations_executed == 0
    assert tree_hash(pose) == snapshot


def test_already_normalized_parameterization_is_never_prepared_again(pose):
    r = run(pose, max_operations=1)
    assert ops(r) == ["NORMALIZE_LIGAND_PARAMETERIZATION"]
    r2 = run(pose)
    assert "NORMALIZE_LIGAND_PARAMETERIZATION" not in ops(r2) and "RESOLVE_ATOMTYPE_NAMESPACE" not in ops(r2)
    assert len(started(pose, "NORMALIZE_LIGAND_PARAMETERIZATION")) == 1


def test_same_pose_inserts_the_full_ligand_without_a_transform(tmp_path):
    root = tmp_path / "inplace"
    _toy.build(root, ligand="pose_in_place")
    r = run(root)
    assert r.stop_reason == StopReason.CONVERGED
    assert "TRANSFER_LIGAND_POSE" not in ops(r) and "REPLACE_LIGAND_COORDINATES" in ops(r)
    pl = results(r)["REPLACE_LIGAND_COORDINATES"]
    assert pl["transfer"]["decision"] == "no_transfer_required"
    assert (pl["ligand_atoms_before"], pl["ligand_atoms_after"], pl["hydrogens_transferred"]) == (7, 15, 8)


# ── integrate branch, includes ──────────────────────────────────────────────

def test_integrate_into_a_coherent_partial_master(tmp_path):
    root = tmp_path / "master"
    _toy.build(root, ligand="pose", master=True)       # master covers everything except the ligand
    r = run(root)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    asm = results(r)["ASSEMBLE_TOPOLOGY"]
    assert asm["mode"] == "extend_existing_master"
    art = root / ".simforge/assembly/artifacts"
    assert list(art.glob(".input-*.top"))                                      # relocated, verified master
    top = parse_topology(art / Path(asm["outputs"][0]["path"]).name, data_dir=gromacs_data_prefix())
    assert not top.missing_includes and ("TOL", 1) in top.molecules and ("DPP", 1) in top.molecules
    assert (root / "topol.top").read_text().count("TOL") == 0                 # the user's master untouched


def test_inconsistent_master_is_never_repaired(tmp_path):
    root = tmp_path / "bad"
    _toy.build(root, ligand="pose", master=True)
    top = root / "topol.top"
    top.write_text(top.read_text().replace("DPP             1", "DPP             2"))
    r = run(root)
    assert r.stop_reason == StopReason.PRECONDITION_FAILED and "not repaired" in r.message
    assert "ASSEMBLE_TOPOLOGY" not in ops(r)


def test_missing_composition_includes_are_decisions(pose):
    r = run(pose, t={})
    assert r.stop_reason == StopReason.DECISION_REQUIRED
    assert {d["id"] for d in r.decisions} == {"target.solvent.water_include", "target.ions.include"}
    assert "ASSEMBLE_TOPOLOGY" not in ops(r)


# ── mapping freshness / policies ────────────────────────────────────────────

class _ConcurrentGeometryEdit(PlaceLigandBinding):
    """Edits the parameterized geometry once, after observation and before execution."""

    def __init__(self):
        self.done = False

    def prepare(self, ctx):
        if not self.done:
            self.done = True
            geo = ctx.root / "TOL_ligpargen.gro"
            geo.write_text(geo.read_text().replace("LIGPARGEN GENERATED GRO FILE", "LIGPARGEN (edited)"))
        return super().prepare(ctx)


def test_stale_mapping_is_reobserved_not_executed(pose):
    r = run(pose, reg=registry(place=_ConcurrentGeometryEdit()))
    assert r.stop_reason == StopReason.CONVERGED
    stale = [e for e in journal(pose) if e["event"] == "PLAN_STALE"]
    assert stale and "changed since the mapping was resolved" in stale[0]["reason"]
    assert len(started(pose, "TRANSFER_LIGAND_POSE")) == 1                # executed once, on the fresh mapping


def test_incompatible_conformer_stops_before_any_placement(tmp_path):
    root = tmp_path / "conf"
    _toy.build(root, ligand="pose")
    geo = root / "TOL_ligpargen.gro"
    lines = geo.read_text().splitlines()
    x = float(lines[8][20:28]) + 1.2                    # distort the methyl carbon: another conformer
    lines[8] = lines[8][:20] + f"{x:8.3f}" + lines[8][28:]
    geo.write_text("\n".join(lines) + "\n")
    r = run(root)
    assert r.stop_reason == StopReason.DECISION_REQUIRED
    assert not started(root, "TRANSFER_LIGAND_POSE") and not started(root, "REPLACE_LIGAND_COORDINATES")


@pytest.mark.parametrize("policy,ok", [("reject", False), ("drop_all", True)])
def test_velocity_policy(tmp_path, policy, ok):
    root = tmp_path / "vel"
    _toy.build(root, ligand="pose")
    segs = _toy.protein_segs() + _toy.lipid_segs() + [_toy.ligand_pose_seg()]
    _toy.write_gro(root / "system.gro", segs, box=(6.0, 6.0, 12.0), velocities=True)
    r = run(root, t={**TARGET, "ligand": {"velocity_policy": policy}})
    if ok:
        assert r.stop_reason == StopReason.CONVERGED
    else:
        assert r.stop_reason == StopReason.PRECONDITION_FAILED and "velocities" in r.failure.reason


def test_multiple_pending_ligands_are_unsupported_not_first_wins(tmp_path):
    root = tmp_path / "two"
    _toy.build(root, ligand="pose")
    segs = _toy.protein_segs() + _toy.lipid_segs() + [_toy.ligand_pose_seg(),
                                                      _toy.ligand_pose_seg(center=(4.5, 2.0, 4.0), rot_seed=3)]
    _toy.write_gro(root / "system.gro", segs, box=(6.0, 6.0, 12.0))
    before = user_files(root)
    r = run(root)
    assert r.stop_reason == StopReason.UNSUPPORTED_OPERATION and "exactly one ligand" in r.message
    assert r.operations_executed == 0 and user_files(root) == before


def test_dry_run_reports_the_multi_ligand_boundary_execution_stops_on(tmp_path):
    """1U72 R1: the plan names the same unsupported-operation boundary, with the same message."""
    from core.assembly.pipeline import reason
    root = tmp_path / "two"
    _toy.build(root, ligand="pose")
    segs = _toy.protein_segs() + _toy.lipid_segs() + [_toy.ligand_pose_seg(),
                                                      _toy.ligand_pose_seg(center=(4.5, 2.0, 4.0), rot_seed=3)]
    _toy.write_gro(root / "system.gro", segs, box=(6.0, 6.0, 12.0))
    plan = reason(root, AssembleOptions(target=AssemblyTarget.model_validate(TARGET))).manifest.plan
    r = run(root)
    assert plan.status == "unsupported" and plan.unsupported == [r.message]
    assert r.stop_reason == StopReason.UNSUPPORTED_OPERATION


def test_partial_inconsistent_ligand_state_stops(tmp_path):
    """The ligand atomtypes are defined in no file attributable to it: no guessing."""
    root = tmp_path / "partial"
    _toy.build(root, ligand="pose")
    from core.ligand_ops.parameterization import prepare_ligand_parameterization
    prepare_ligand_parameterization(root / "TOLitp", root / "TOL_ns.itp", root / "TOL_ns_atomtypes.itp",
                                    forcefield_dir=root / "toyff.ff", provenance_path=root / "lost.json")
    (root / "lost.json").unlink()                          # provenance gone: companion not provable
    (root / "TOLitp").unlink()
    r = run(root)
    assert r.stop_reason in (StopReason.DECISION_REQUIRED, StopReason.BLOCKED)
    assert r.operations_executed == 0


def test_unresolvable_master_does_not_block_composition_but_stays_visible(pose):
    """Semantic evidence, not names: a master that references a missing include cannot be
    shown to describe this system; it is rejected (with its reason) and reported."""
    (pose / "old_master.top").write_text(
        '#include "toyff.ff/forcefield.itp"\n#include "topol_Protein_chain_A.itp"\n#include "topol_DPP.itp"\n'
        '#include "gone.itp"\n\n[ system ]\nold\n\n[ molecules ]\nProtein_chain_A 1\nDPP 1\nTOL 1\n')
    from core.assembly.pipeline import reason
    o = reason(pose, AssembleOptions(mode="execute", target=AssemblyTarget.model_validate(TARGET)))
    rec = {a.path: a for a in o.manifest.artifacts}["old_master.top"]
    assert rec.status.value == "superseded" and "does not reproduce" in rec.status_reason
    assert rec.summary["missing_includes"] == ["gone.itp"]
    assert any(s["path"] == "old_master.top" for s in o.state.frontier.superseded)
    r = run(pose)
    assert r.stop_reason == StopReason.CONVERGED
    asm = next(it for it in r.iterations if it.operation == "ASSEMBLE_TOPOLOGY")
    assert "ignored unresolvable master old_master.top" in asm.outcome.message


def test_resolvable_master_claiming_the_system_still_blocks(tmp_path):
    root = tmp_path / "claim"
    _toy.build(root, ligand="pose")
    (root / "claims.top").write_text(
        '#include "toyff.ff/forcefield.itp"\n#include "topol_Protein_chain_A.itp"\n#include "topol_DPP.itp"\n'
        '\n[ system ]\nclaims\n\n[ molecules ]\nProtein_chain_A 1\nDPP 2\n')
    r = run(root)
    assert r.stop_reason == StopReason.PRECONDITION_FAILED and "claims.top describes these molecules" in r.message
