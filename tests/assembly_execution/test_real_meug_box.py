"""MEUG study box as an explicit reproducibility target (gated; copied to tmp).

19.2 nm is the comparative study's choice, given here as an explicit target —
never a SimForge default.  The expected translation is derived from the observed
old box, and the result must reproduce the historical ``R2_MEUG_M2_box19p2.gro``
placement atom for atom.  Solvation equivalence is not part of this test.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from core.assembly.adapters.structure import read_gro
from core.assembly.pipeline import AssembleOptions
from core.assembly.target import AssemblyTarget
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from tests.gromacs._helpers import requires_gmx

R1 = Path(os.environ.get("SIMFORGE_MEUG_DIR", "/home/jesusxd/Escritorio/Canal_MEUG_M2/R-1"))
pytestmark = [requires_gmx, pytest.mark.membrane_regression,
              pytest.mark.skipif(not (R1 / "R2_MEUG_M2_box19p2.gro").is_file(),
                                 reason="real MEUG channel directory not available")]

COPY = ["R2_MEUG_intermediate_M2.gro", "MUG_0525BB.gro", "MEUGitp", "topol_DPP.itp", "posre_DPP.itp"] + \
       [f"{k}_Protein_chain_{c}.itp" for k in ("topol", "posre") for c in "ABCDE"] + \
       [f"strong_posre_{c}.itp" for c in "ABCDE"]       # nested in each posre_Protein_chain_X.itp
STUDY_NORMAL_NM = 19.2                                  # the study's explicit choice


@pytest.fixture(scope="module")
def boxed(tmp_path_factory):
    w = tmp_path_factory.mktemp("meug_box")
    for f in COPY:
        shutil.copy(R1 / f, w / f)
    shutil.copytree(R1 / "oplsaa_membrane.ff", w / "oplsaa_membrane.ff")
    t = AssemblyTarget.model_validate({
        "box": {"mode": "normal_axis_only", "normal_length_nm": STUDY_NORMAL_NM, "recenter": "preserve_box_center"},
        "solvent": {"water_include": "oplsaa_membrane.ff/fbamem.itp"},
        "ions": {"include": "oplsaa_membrane.ff/ions.itp"}})
    seq = []
    for _ in range(6):                                  # one operation per run, until the box is normalized
        r = execute(w, ExecuteOptions(assemble=AssembleOptions(target=t), max_operations=1))
        seq += [it.operation for it in r.iterations if it.outcome]
        hit = [it for it in r.iterations if it.operation == "NORMALIZE_BOX" and it.outcome is not None]
        if hit:
            return w, hit[0], seq
        assert r.stop_reason == StopReason.OPERATION_LIMIT, (r.message, r.failure)
    pytest.fail(f"NORMALIZE_BOX never selected: {seq}")


def test_box_normalization_reproduces_the_historical_placement(boxed):
    w, it, seq = boxed
    assert seq.count("NORMALIZE_BOX") == 1
    res = it.outcome.result
    assert it.outcome.status.value == "succeeded" and it.effect["observed"]["box_valid"] == "satisfied"
    L_old = np.array(res["box_before_nm"][:3])
    L_new = np.array(res["box_after_nm"][:3])
    expected_dz = (STUDY_NORMAL_NM - L_old[2]) / 2               # derived, not hard-coded
    assert res["recenter"] == "preserve_box_center" and res["membrane_normal_axis"] == "z"
    assert np.allclose(L_new, [L_old[0], L_old[1], STUDY_NORMAL_NM])         # lateral preserved
    assert res["requested_translation_nm"] == [0.0, 0.0, round(expected_dz, 6)]
    assert abs(expected_dz - (-0.627545)) < 1e-6                 # the historical value, as a cross-check only
    assert "-noc" in res["invocations"][0]["argv"]
    out = read_gro(w / it.outcome.outputs[0]["path"])
    ref = read_gro(R1 / "R2_MEUG_M2_box19p2.gro")
    assert out.n_atoms == ref.n_atoms == 59902
    assert np.abs(out.coords - ref.coords).max() < 1e-6           # atom-for-atom the historical geometry
    assert out.atomname == ref.atomname and out.resname == ref.resname
