"""S4 regression on the real MEUG channel (gated; data copied to tmp, never committed).

Two distinct contracts:

* legacy  (box origin, voxel-column core, K=1): reproduces the historical
  production cleanup byte-for-byte — compatibility evidence only;
* production (intrinsic frame, continuous core, K=4): validated by physical
  invariants and exact accounting, *not* by reproducing 4052.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from core.membrane_ops.classify import classify_membrane_water
from core.membrane_ops.clean import clean_membrane_water
from core.membrane_ops.models import MembraneWaterRequest
from core.transaction.models import OpStatus

R1 = Path(os.environ.get("SIMFORGE_MEUG_DIR", "/home/jesusxd/Escritorio/Canal_MEUG_M2/R-1"))
pytestmark = pytest.mark.skipif(not (R1 / "aasolv.gro").is_file() or not (R1 / "aasolv_poreaware_GT626.gro").is_file(),
                                reason="real MEUG channel directory not available")


@pytest.fixture(scope="module")
def work(tmp_path_factory):
    w = tmp_path_factory.mktemp("channel")
    for f in ["aasolv.gro", "MUG.itp", "MUG_atomtypes.itp", "topol_DPP.itp", "posre_DPP.itp"] + \
             [f"{k}_Protein_chain_{c}.itp" for k in ("topol", "posre") for c in "ABCDE"]:
        shutil.copy(R1 / f, w / f)
    shutil.copytree(R1 / "oplsaa_membrane.ff", w / "oplsaa_membrane.ff")
    # the solvated, pre-cleanup topology = topol_poreaware.top with the pre-cleanup water count
    lines = (R1 / "topol_poreaware.top").read_text().splitlines()
    (w / "topol_solvated.top").write_text("\n".join("SOL             71137" if l.split()[:1] == ["SOL"] else l
                                                    for l in lines) + "\n")
    return w


@pytest.fixture(scope="module")
def production(work):
    return classify_membrane_water(work / "aasolv.gro", work / "topol_solvated.top")


def test_legacy_reproduces_historical_cleanup(work):
    r = clean_membrane_water(work / "aasolv.gro", work / "topol_solvated.top", work / "legacy.gro",
                             work / "legacy.top", MembraneWaterRequest.legacy())
    assert r.status == OpStatus.SUCCEEDED, ([c for c in r.checks if not c.passed], r.preconditions)
    assert (r.n_input_water, r.n_removed, r.n_preserved) == (71137, 4052, 67085)
    assert r.classification_summary["category_counts"] == {
        "outside_core": 67071, "external_core": 1634, "protein_internal_core": 14, "protein_excluded_core": 123,
        "hard_clash": 2295, "phase_dependent": 0}
    ours = (work / "legacy.gro").read_text().splitlines()[1:]
    historical = (R1 / "aasolv_poreaware_GT626.gro").read_text().splitlines()[1:]
    assert ours == historical                                                  # byte-identical apart from the title
    assert (r.topology_water_before, r.topology_water_after) == (71137, 67085)


def test_production_classification(production):
    c = production
    assert c.ok and c.request["lattice_anchor"] == "intrinsic" and c.request["core_boundary"] == "continuous"
    assert len(c.phase_runs) == 4 and c.geometry.grid_shape == [83, 83, 128]
    assert c.geometry.normal_axis == "z" and c.geometry.frame_resultants["protein_x"] > 0.5
    assert sum(c.stability_counts.values()) == sum(c.category_counts.values()) == c.n_input_water == 71137
    assert c.action_counts["remove"] + c.action_counts["preserve"] == 71137
    assert c.category_counts["hard_clash"] == 2295                             # continuous, phase independent
    assert 0 < c.stability_counts["boundary_sensitive"] <= 40                  # small and explicit
    assert all(set(s.categories_per_phase) and len(s.categories_per_phase) == 4 for s in c.boundary_sensitive)
    assert c.action_counts["remove"] == c.stability_counts["stable_remove"]     # boundary_sensitive preserved
    assert c.runtime_s < 120


def _translated(src: Path, dst: Path, delta) -> Path:
    from utils.gro_parser import parse_gro, write_gro
    g = parse_gro(src)
    L = np.array(g.box[:3])
    for a in g.atoms:
        a.x, a.y, a.z = (np.array([a.x, a.y, a.z]) + delta) % L
    write_gro(g, dst)
    return dst


def test_production_translation_invariance(work, production):
    moved = classify_membrane_water(_translated(work / "aasolv.gro", work / "moved.gro", np.array([0.37, 1.13, 2.29])))
    assert moved.ok
    assert set(moved.remove_indices) == set(production.remove_indices)
    assert {s.index for s in moved.boundary_sensitive} == {s.index for s in production.boundary_sensitive}


def test_production_cleanup(work, production):
    r = clean_membrane_water(work / "aasolv.gro", work / "topol_solvated.top", work / "clean.gro", work / "clean.top",
                             classification=production)
    assert r.status == OpStatus.SUCCEEDED, ([c for c in r.checks if not c.passed], r.preconditions)
    assert r.n_input_water == r.n_removed + r.n_preserved == 71137 and r.n_output_water == r.n_preserved
    assert r.topology_water_after == 71137 - r.n_removed
    assert r.check("topology_coordinates_consistent").passed and r.check("other_molecules_unchanged").passed
    assert r.boundary_sensitive_preserved == production.stability_counts["boundary_sensitive"]
    again = clean_membrane_water(work / "clean.gro", work / "clean.top", work / "x.gro", work / "x.top")
    assert again.status == OpStatus.NOT_REQUIRED and not (work / "x.gro").exists()
