"""MEUG from the coordinate-only ligand pose to simulation_ready (gated; copied to tmp).

Earliest state handled by committed SimForge primitives without running LigParGen:
the channel with a 13-heavy-atom MEUG pose, the raw LigParGen ``MEUGitp`` and its
geometry ``MUG_0525BB.gro``, protein/DPP topologies, no master topology.  The
planner discovers the path; the box is preserved (no study-specific box), so
post-solvation numbers are checked as scientific invariants, not against the
historical manual workflow.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

from core.assembly.adapters.structure import read_gro
from core.assembly.adapters.topology import parse_topology
from core.assembly.pipeline import AssembleOptions
from core.assembly.target import AssemblyTarget
from core.assembly.topology_alignment import align_declared, net_charge
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from core.provenance import gromacs_data_prefix
from tests.assembly_execution.conftest import journal
from tests.gromacs._helpers import requires_gmx

R1 = Path(os.environ.get("SIMFORGE_MEUG_DIR", "/home/jesusxd/Escritorio/Canal_MEUG_M2/R-1"))
pytestmark = [requires_gmx, pytest.mark.membrane_regression,
              pytest.mark.skipif(not (R1 / "R2_MEUG_intermediate_M2.gro").is_file(),
                                 reason="real MEUG channel directory not available")]

COPY = ["R2_MEUG_intermediate_M2.gro", "MUG_0525BB.gro", "MEUGitp", "topol_DPP.itp", "posre_DPP.itp", "ions.mdp",
        "em.mdp"] + [f"{k}_Protein_chain_{c}.itp" for k in ("topol", "posre") for c in "ABCDE"] + \
       [f"strong_posre_{c}.itp" for c in "ABCDE"]       # nested in each posre_Protein_chain_X.itp
TARGET = {"solvent": {"water_include": "oplsaa_membrane.ff/fbamem.itp"},
          "ions": {"neutralize": True, "concentration_M": 0.15, "concentration_basis": "box_volume", "cation": "NA",
                   "anion": "CL", "seed": 2026, "mdp": "ions.mdp", "include": "oplsaa_membrane.ff/ions.itp"},
          "preflight": {"mdp": "em.mdp", "expected_warnings": ["net_charge_residual"]}}


@pytest.fixture(scope="module")
def meug(tmp_path_factory):
    w = tmp_path_factory.mktemp("meug_ligand")
    for f in COPY:
        shutil.copy(R1 / f, w / f)
    shutil.copytree(R1 / "oplsaa_membrane.ff", w / "oplsaa_membrane.ff")
    t = AssemblyTarget.model_validate(TARGET)
    first = execute(w, ExecuteOptions(assemble=AssembleOptions(target=t)))
    second = execute(w, ExecuteOptions(assemble=AssembleOptions(target=t)))
    return w, first, second


def _res(r):
    return {it.operation: it.outcome.result for it in r.iterations if it.outcome and it.outcome.result}


def test_converges_without_spurious_decision_or_effect_failure(meug):
    w, r, _ = meug
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert not [e for e in journal(w) if e["event"] in ("DECISION_REQUIRED", "PLAN_STALE")]
    assert all(not it.effect or not it.effect["missing"] for it in r.iterations)
    seq = [it.operation for it in r.iterations if it.outcome]
    # the planner's own order; the second concept of each grouped pair never runs
    assert seq.index("NORMALIZE_LIGAND_PARAMETERIZATION") < seq.index("REPLACE_LIGAND_COORDINATES") \
        < seq.index("ASSEMBLE_TOPOLOGY") < seq.index("SOLVATE")
    assert "RESOLVE_ATOMTYPE_NAMESPACE" not in seq and "TRANSFER_LIGAND_POSE" not in seq
    assert seq[-1] == "GROMPP_PREFLIGHT" and seq.count("NORMALIZE_LIGAND_PARAMETERIZATION") == 1


def test_ligand_preparation_and_placement(meug):
    w, r, _ = meug
    res = _res(r)
    prep = res["NORMALIZE_LIGAND_PARAMETERIZATION"]
    assert prep["moleculetype"] == "MUG" and prep["namespace_prefix"] == "MUG"
    assert prep["total_charge_before_e"] == prep["total_charge_after_e"] == 0.0001
    assert all(v.startswith("MUG_") for v in prep["atomtype_renames"].values())
    pl = res["REPLACE_LIGAND_COORDINATES"]
    tr = pl["transfer"]
    assert tr["decision"] == "no_transfer_required" and tr["heavy_atoms_mapped"] == 13
    assert tr["direct_pose_rmsd_nm"] < 0.01 and tr["correspondence_fit_rmsd_nm"] < 0.01
    assert (pl["ligand_atoms_before"], pl["ligand_atoms_after"], pl["hydrogens_transferred"]) == (13, 27, 14)
    placed = w / pl["outputs"][0]["path"]
    reference = R1 / "R2_MEUG_M2_hydrogenated.gro"
    if reference.is_file():                                # the validated manual result
        assert placed.read_text().splitlines()[1:] == reference.read_text().splitlines()[1:]


def test_composed_master_topology(meug):
    w, r, _ = meug
    asm = _res(r)["ASSEMBLE_TOPOLOGY"]
    assert asm["mode"] == "compose_from_components"
    top_path = w / asm["outputs"][0]["path"]
    top = parse_topology(top_path, data_dir=gromacs_data_prefix())
    assert top.molecules == [(f"Protein_chain_{c}", 1) for c in "ABCDE"] + [("DPP", 1), ("MUG", 1)]
    assert not top.missing_includes
    specs = [i["spec"] for i in top.includes if i["from"] == str(top_path)]
    at = next(k for k, s in enumerate(specs) if s.endswith(".atomtypes.itp"))
    first_mol = next(k for k, s in enumerate(specs) if "topol_Protein_chain_A" in s)
    assert at < first_mol and any(s.startswith("ligand-parameterization-") and s.endswith(".itp")
                                  and not s.endswith(".atomtypes.itp") for s in specs)
    gro = w / _res(r)["REPLACE_LIGAND_COORDINATES"]["outputs"][0]["path"]
    al = align_declared(top, read_gro(gro))
    assert al.consistent and al.detail.startswith("59902/59902")
    assert round(top.moleculetype("MUG").total_charge, 6) == 0.0001
    assert round(net_charge(top, al.blocks), 4) == 25.0001
    assert asm["component_charges_e"]["MUG"] == 0.0001 and asm["system_net_charge_e"] == 25.0001


def test_tail_reaches_a_valid_preflight(meug):
    w, r, _ = meug
    res = _res(r)
    clean = res["CLEAN_MEMBRANE_CORE_WATER"]
    assert clean["n_input_water"] == clean["n_removed"] + clean["n_preserved"] and clean["n_removed"] > 0
    ions = res["ADD_IONS"]
    assert ions["n_cations"] > 0 and ions["n_anions"] - ions["n_cations"] == 25        # +25.0001 e neutralized
    assert abs(ions["net_charge_after_e"] - 0.0001) < 1e-9                              # residual kept
    assert abs(ions["salt_pair_molarity_from_box_volume"] - 0.15) < 0.001
    pre = res["GROMPP_PREFLIGHT"]
    assert pre["net_charge_integral_e"] == 0 and abs(pre["net_charge_residual_e"] - 0.0001) < 1e-9
    assert [w_["category"] for w_ in pre["grompp_warning_policy"]["observed"]] == ["net_charge_residual"]
    assert set(r.final_facets.values()) <= {"satisfied", "not_applicable"}


def test_second_run_is_idempotent(meug):
    _, _, r2 = meug
    assert r2.stop_reason == StopReason.NOTHING_TO_DO and r2.operations_executed == 0 and not r2.workspace_written


def test_user_inputs_untouched(meug):
    w, _, _ = meug
    for f in COPY:
        assert (w / f).read_bytes() == (R1 / f).read_bytes()
