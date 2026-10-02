"""Regression against the real MEUG channel workflow (gated; data stays external).

Reproduces two steps that were performed manually in ``Canal_MEUG_M2/R-1``:

* solvating ``R2_MEUG_M2_box19p2.gro`` gave ``aasolv.gro`` (71137 waters,
  273313 atoms);
* ionizing ``aasolv_poreaware_GT626.gro`` (0.15 M NaCl, neutral) gave the
  NA 269 / CL 294 recorded in ``topol.top``.

Ion *counts* depend only on charge and box volume, so they are reproducible;
the replaced solvent identities depend on genion's seed, which the original
manual run did not fix — they are not compared.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

from core.assembly.adapters.structure import read_gro
from core.gromacs.ions import add_ions
from core.gromacs.models import IonRequest, OpStatus, SolvateRequest
from core.gromacs.solvate import solvate
from tests.gromacs._helpers import requires_gmx

R1 = Path(os.environ.get("SIMFORGE_MEUG_DIR", "/home/jesusxd/Escritorio/Canal_MEUG_M2/R-1"))
pytestmark = [requires_gmx, pytest.mark.skipif(not (R1 / "R2_MEUG_M2_box19p2.gro").is_file(),
                                               reason="real MEUG channel directory not available")]

COPY = ["R2_MEUG_M2_box19p2.gro", "aasolv_poreaware_GT626.gro", "topol_poreaware.top", "MUG.itp",
        "MUG_atomtypes.itp", "topol_DPP.itp", "posre_DPP.itp"] + \
       [f"{k}_Protein_chain_{c}.itp" for k in ("topol", "posre") for c in "ABCDE"]


@pytest.fixture(scope="module")
def work(tmp_path_factory):
    w = tmp_path_factory.mktemp("channel")
    for f in COPY:
        shutil.copy(R1 / f, w / f)
    shutil.copytree(R1 / "oplsaa_membrane.ff", w / "oplsaa_membrane.ff")
    # the pre-solvation topology = the final one without solvent/ion lines
    lines = (R1 / "topol.top").read_text().splitlines()
    (w / "topol_dry.top").write_text("\n".join(l for l in lines if l.split()[:1] not in (["SOL"], ["NA"], ["CL"]))
                                     + "\n")
    return w


def test_channel_solvation_reproduces_manual_workflow(work):
    r = solvate(work / "R2_MEUG_M2_box19p2.gro", work / "topol_dry.top", work / "solv.gro",
                work / "topol_solv.top", SolvateRequest(water_coordinates="spc216.gro"))
    assert r.status == OpStatus.SUCCEEDED, (r.preconditions, [c for c in r.checks if not c.passed])
    assert r.n_atoms_in == 59902
    assert r.waters_added == 71137 and r.topology_water_after == 71137
    assert r.n_atoms_out == 273313 == read_gro(R1 / "aasolv.gro").n_atoms
    assert r.check("topology_coordinates_consistent").passed
    assert any("membrane system" in w for w in r.warnings)          # cleanup is a separate operation


def test_channel_ionization_counts_reproduce_manual_workflow(work):
    r = add_ions(work / "aasolv_poreaware_GT626.gro", work / "topol_poreaware.top", work / "ions.gro",
                 work / "topol_ions.top",
                 IonRequest(cation="NA", anion="CL", neutralize=True, target_concentration_molar=0.15, seed=1))
    assert r.status == OpStatus.SUCCEEDED, (r.preconditions, [c for c in r.checks if not c.passed])
    assert (r.n_cations, r.n_anions) == (269, 294)
    assert r.n_salt_pairs == 269 and r.net_counterions == -25
    assert r.net_charge_before_e == pytest.approx(25.0001, abs=1e-4)
    assert r.net_charge_after_e == pytest.approx(0.0001, abs=1e-4)         # MUG rounding residual, reported
    assert any("non-integral net charge" in w for w in r.warnings)
    assert r.solvent_before - r.solvent_after == 563
    assert r.salt_pair_molarity_from_box_volume == pytest.approx(0.15, abs=0.001)
    # membrane volume makes the water-ratio estimate differ: it is labelled an estimate
    assert r.salt_pair_molarity_from_water_ratio_estimate > 0.2
    assert r.check("topology_coordinates_consistent").passed
