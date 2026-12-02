"""Prepared MEUG tail through --execute (gated; data copied to tmp, never committed).

Frontier: the post-ligand, boxed channel ``R2_MEUG_M2_box19p2.gro`` with its dry
topology (the ligand portion is NOT executed in S5b).  Expected, chosen by the
planner from state: SOLVATE -> VALIDATE_MCW (inconsistent) -> CLEAN_MCW ->
ADD_IONS -> VALIDATE_ION_STATE -> GROMPP_PREFLIGHT.  No MD.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

from core.assembly.pipeline import AssembleOptions
from core.assembly.target import AssemblyTarget
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from tests.gromacs._helpers import requires_gmx

R1 = Path(os.environ.get("SIMFORGE_MEUG_DIR", "/home/jesusxd/Escritorio/Canal_MEUG_M2/R-1"))
pytestmark = [requires_gmx, pytest.mark.membrane_regression,
              pytest.mark.skipif(not (R1 / "R2_MEUG_M2_box19p2.gro").is_file(),
                                 reason="real MEUG channel directory not available")]

COPY = ["R2_MEUG_M2_box19p2.gro", "MUG.itp", "MUG_atomtypes.itp", "topol_DPP.itp", "posre_DPP.itp", "ions.mdp",
        "em.mdp"] + [f"{k}_Protein_chain_{c}.itp" for k in ("topol", "posre") for c in "ABCDE"] + \
       [f"strong_posre_{c}.itp" for c in "ABCDE"]       # nested in each posre_Protein_chain_X.itp
TARGET = {"ions": {"neutralize": True, "concentration_M": 0.15, "concentration_basis": "box_volume",
                   "cation": "NA", "anion": "CL", "seed": 2026, "mdp": "ions.mdp"},
          # the 0.0001 e residue of rounded partial charges (reported, never altered) makes
          # grompp warn under PME; accepting it is an explicit target choice
          "preflight": {"mdp": "em.mdp", "expected_warnings": ["net_charge_residual"]}}


@pytest.fixture(scope="module")
def tail(tmp_path_factory):
    w = tmp_path_factory.mktemp("meug_tail")
    for f in COPY:
        shutil.copy(R1 / f, w / f)
    shutil.copytree(R1 / "oplsaa_membrane.ff", w / "oplsaa_membrane.ff")
    lines = (R1 / "topol.top").read_text().splitlines()
    (w / "topol.top").write_text("\n".join(l for l in lines if l.split()[:1] not in (["SOL"], ["NA"], ["CL"]))
                                 + "\n")
    t = AssemblyTarget.model_validate(TARGET)
    first = execute(w, ExecuteOptions(assemble=AssembleOptions(target=t)))
    second = execute(w, ExecuteOptions(assemble=AssembleOptions(target=t)))
    return w, first, second


def test_meug_tail_reaches_simulation_ready(tail):
    _, r, _ = tail
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert [it.operation for it in r.iterations if it.outcome] == [
        "SOLVATE", "VALIDATE_MEMBRANE_CORE_WATER", "CLEAN_MEMBRANE_CORE_WATER", "ADD_IONS",
        "VALIDATE_ION_STATE", "GROMPP_PREFLIGHT"]
    res = {it.operation: it.outcome.result for it in r.iterations if it.outcome and it.outcome.result}
    assert res["SOLVATE"]["waters_added"] == 71137                      # = the manual aasolv.gro
    clean = res["CLEAN_MEMBRANE_CORE_WATER"]
    assert clean["n_input_water"] == 71137 == clean["n_removed"] + clean["n_preserved"]
    assert (clean["n_removed"], clean["n_preserved"]) == (4045, 67092)  # S4 production algorithm
    ions = res["ADD_IONS"]
    assert (ions["n_cations"], ions["n_anions"]) == (269, 294)          # = the manual topol.top
    assert abs(ions["net_charge_after_e"]) < 1e-3
    pre = res["GROMPP_PREFLIGHT"]
    assert [w["category"] for w in pre["grompp_warning_policy"]["observed"]] == ["net_charge_residual"]
    assert r.final_progress == "ionized"
    assert set(r.final_facets.values()) <= {"satisfied", "not_applicable"}


def test_meug_tail_second_run_is_idempotent(tail):
    _, _, r2 = tail
    assert r2.stop_reason == StopReason.NOTHING_TO_DO and r2.operations_executed == 0
    assert not r2.workspace_written


def test_meug_tail_user_files_untouched(tail):
    w, _, _ = tail
    for f in COPY:
        assert (w / f).read_bytes() == (R1 / f).read_bytes()
