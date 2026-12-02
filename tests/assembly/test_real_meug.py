"""S1 acceptance on the real MEUG channel directory (skipped when not present).

``SIMFORGE_MEUG_DIR`` points at a ``Canal_MEUG_M2/R-1``-like directory.  The
reduced fixture is *copied* into ``tmp_path``; the full directory is only read.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

from core.assembly.models import Progress, Tier
from core.assembly.pipeline import reason

MEUG = Path(os.environ.get("SIMFORGE_MEUG_DIR", "/home/jesusxd/Escritorio/Canal_MEUG_M2/R-1"))
pytestmark = pytest.mark.skipif(not (MEUG / "R2_MEUG_intermediate_M2.gro").is_file(),
                                reason="real MEUG channel directory not available")

REDUCED = ["R2_MEUG_intermediate_M2.gro", "MUG_0525BB.gro", "MEUGitp", "topol_DPP.itp", "posre_DPP.itp"] + \
          [f"topol_Protein_chain_{c}.itp" for c in "ABCDE"] + [f"posre_Protein_chain_{c}.itp" for c in "ABCDE"] + \
          [f"strong_posre_{c}.itp" for c in "ABCDE"]       # nested in each posre_Protein_chain_X.itp


@pytest.fixture(scope="module")
def reduced(tmp_path_factory):
    root = tmp_path_factory.mktemp("meug_reduced")
    for f in REDUCED:
        shutil.copy(MEUG / f, root / f)
    shutil.copytree(MEUG / "oplsaa_membrane.ff", root / "oplsaa_membrane.ff")
    return root


def test_reduced_meug_inputs(reduced):
    m = reason(reduced).manifest
    st = m.initial_state
    assert st.progress in (Progress.INPUTS, Progress.PARTIALLY_ASSEMBLED)
    rel = [r for r in m.relationships if r.kind == "ligand_pose_parameterization"]
    assert len(rel) == 1
    r = rel[0]
    assert r.subject.startswith("MEUG") and r.details["parameterization"]["moleculetype"] == "MUG"
    assert r.classification.tier in (Tier.HIGH, Tier.CERTAIN)
    assert r.details["pose_heavy_atoms"] == r.details["reference_heavy_atoms"] == 13
    assert r.details["reference_hydrogens"] == 14
    assert r.details["method"] == "graph_isomorphism"
    assert not [e for e in r.classification.evidence if e.contradiction]
    g, pt = r.details["geometry"], r.details["pose_transfer"]
    assert g["correspondence_fit_rmsd_nm"] < 0.005
    assert g["direct_pose_rmsd_nm"] < 0.005                 # MUG_0525BB.gro already sits in the pose
    assert g["rotation_determinant"] == 1.0
    assert pt["decision"] == "skip" and "direct (in-place)" in pt["reason"]
    protein = [c for c in st.components if c.kind == "protein"][0]
    assert protein.segments == 5 and protein.topology_covered
    membrane = [c for c in st.components if c.kind == "membrane"][0]
    assert membrane.resnames == ["DPP"] and membrane.topology_covered
    assert st.facets["solvent"].status.value == "absent"
    assert st.facets["ions"].status.value == "absent"
    assert st.facets["atomtype_namespace"].status.value == "absent"       # opls_8xx vs oplsaa_membrane.ff
    seq = [o.operation for o in m.plan.operations]
    assert m.plan.status == "ready" and seq
    for op in ("ASSEMBLE_TOPOLOGY", "SOLVATE", "CLEAN_MEMBRANE_CORE_WATER", "SYNCHRONIZE_TOPOLOGY",
               "ADD_IONS", "GROMPP_PREFLIGHT"):
        assert op in seq
    assert seq.index("SOLVATE") < seq.index("CLEAN_MEMBRANE_CORE_WATER") < seq.index("ADD_IONS")


def _molecular_snapshot(root: Path) -> dict:
    return {p.name: (p.stat().st_size, p.stat().st_mtime_ns) for p in root.iterdir()
            if p.is_file() and p.suffix in (".gro", ".top", ".itp", ".pdb", ".ndx", ".mdp")}


def test_real_r1_is_simulation_started_with_zero_operations():
    before = _molecular_snapshot(MEUG)
    m = reason(MEUG).manifest
    after = _molecular_snapshot(MEUG)
    paths = {a.id: a.path for a in m.artifacts}
    st = m.initial_state
    assert st.progress == Progress.SIMULATION_STARTED
    assert m.plan.operations == []
    assert paths[st.frontier.coordinates] == "aaions.gro"
    assert paths[st.frontier.topology] == "topol.top"
    assert st.frontier.superseded and st.frontier.run_products
    assert {"aasolv.gro", "R2_MEUG_M2_hydrogenated.gro"} <= {s["path"] for s in st.frontier.superseded}
    assert before == after
