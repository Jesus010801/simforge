"""Regressions for the 1U72 (DHFR + methotrexate + NADPH) reproducers, real GROMACS + AMBER.

* R1  protein without a topology + two fully parameterized ligands (inline [ atomtypes ]), no
      master: the dry-run reported a ready plan while execution stopped, after generating the
      protein topology, on the one-relationship boundary.  The plan now reports that boundary,
      with the message execution stops on.
* R2  two ligands whose ITPs both define [ atomtypes ], no protein, no master: the composed master
      included both verbatim ([ atomtypes ] after a [ moleculetype ]).  The master is now valid
      (merged atomtypes, derived component copies).
* R2  (diagnostics) the grompp fatal error that pre-fix composition caused at ADD_IONS was reported
      as a warning-policy mismatch; a fatal grompp error is now reported as such, first.

The ligands are synthetic (toluene and a united-atom C7 chain, inline atomtypes): no untracked inputs.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import numpy as np
import pytest

from core.assembly.adapters.topology import clear_cache, parse_topology
from core.assembly.operations import multi_ligand_message
from core.assembly.pipeline import AssembleOptions, reason
from core.assembly_execution.executor import ExecuteOptions, execute
from core.assembly_execution.models import StopReason
from core.gromacs.ions import add_ions
from core.gromacs.models import IonRequest
from core.gromacs.preflight import PreflightRequest, grompp_preflight
from core.provenance import gromacs_data_prefix
from core.transaction.models import OpStatus
from tests.assembly import _toy
from tests.assembly_execution.test_structural_components_amber import EM_MDP, IONS_MDP, needs_amber, target
from tests.gromacs._helpers import requires_gmx
from tests.gromacs._protein import atoms, with_ter

pytestmark = [requires_gmx, needs_amber]


def _het(serial: int, name: str, resname: str, resnum: int, xyz_ang) -> str:
    return (f"HETATM{serial:5d} {name:<4s} {resname:>3s} B{resnum:4d}    "
            f"{xyz_ang[0]:8.3f}{xyz_ang[1]:8.3f}{xyz_ang[2]:8.3f}  1.00 10.00          {name[0]:>2s}")


def hep_itp(path: Path, *, shared: bool) -> None:
    """A united-atom C7 chain 'HEP' with inline [ atomtypes ]: a different graph than toluene (each
    pose matches exactly one parameterization).  ``shared``: its one atomtype row is toluene's
    L_opls_800 row verbatim (identical definitions in two files)."""
    t = "L_opls_800" if shared else "M_opls_900"
    lines = ["[ atomtypes ]", f"  {t}  C{t[-3:]}  12.0110  0.000  A  3.55000E-01  2.92880E-01", "",
             "[ moleculetype ]", "HEP  3", "", "[ atoms ]"]
    lines += [f"{k:6d} {t:>14s} 1   HEP {f'C{k}':>5s} 1 {0.0:9.4f} {12.011:9.4f}" for k in range(1, 8)]
    lines += ["", "[ bonds ]"] + [f"{k} {k + 1} 1 0.1456 300000" for k in range(1, 7)]
    path.write_text("\n".join(lines) + "\n")


def _ligand_files(root: Path, *, shared: bool) -> None:
    _toy.ligand_itp(root / "TOL_GMX.itp", name="TOL", prefix="L_", ligpargen_header=False,
                    charge_shift=-0.0001)                        # exactly neutral
    hep_itp(root / "HEP_GMX.itp", shared=shared)
    (root / "em.mdp").write_text(EM_MDP)
    (root / "ions.mdp").write_text(IONS_MDP)


def _segs(centers) -> list:
    return [_toy.ligand_full_seg("TOL", center=centers[0]), _toy.wrong_ligand_seg("HEP", center=centers[1])]


def r1_project(tmp_path: Path) -> Path:
    """AMBER protein fragment (PDB, no topology) + TOL + HEP at their parameterized geometry."""
    root = tmp_path / "r1"
    root.mkdir()
    prot = with_ter(atoms("single_his.pdb"))
    c = np.mean([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in prot if l.startswith("ATOM")], axis=0)
    het, serial = [], 9000
    for k, seg in enumerate(_segs([(0.0, 0.0, 0.0), (1.0, 0.0, 0.0)])):
        for n, x in zip(seg.atoms, seg.xyz * 10 + c + np.array([16.0, 0.0, 0.0])):   # clear of the fragment
            serial += 1
            het.append(_het(serial, n, seg.resname, 1 + k, x))
    (root / "complex.pdb").write_text("\n".join(prot + het + ["END"]) + "\n")
    _ligand_files(root, shared=False)
    return root


def r2_project(tmp_path: Path, *, shared: bool = True) -> Path:
    """Two ligands only (.gro), both ITPs with inline [ atomtypes ]."""
    root = tmp_path / "r2"
    root.mkdir()
    _toy.write_gro(root / "ligands.gro", _segs([(1.5, 2.0, 2.0), (2.8, 2.0, 2.0)]), box=(4.5, 4.0, 4.0))
    _ligand_files(root, shared=shared)
    return root


def test_r1_dry_run_reports_the_boundary_execution_stops_on(tmp_path):
    root = r1_project(tmp_path)
    m = reason(root, AssembleOptions(target=target())).manifest
    names = [f"{lg.residue_name} {lg.residue_number}" for lg in m.initial_state.ligands]
    expected = multi_ligand_message("NORMALIZE_LIGAND_PARAMETERIZATION", names)
    assert names == ["TOL 1", "HEP 2"]
    assert m.plan.status == "unsupported" and m.plan.unsupported == [expected]
    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=target())))
    assert r.stop_reason == StopReason.UNSUPPORTED_OPERATION and r.message == expected
    assert [it.operation for it in r.iterations if it.outcome is not None][0] == "GENERATE_PROTEIN_TOPOLOGY"


def test_r2_two_ligands_with_inline_atomtypes_compose_a_valid_master(tmp_path):
    root = r2_project(tmp_path)
    before = {f: (root / f).read_bytes() for f in ("TOL_GMX.itp", "HEP_GMX.itp")}
    r = execute(root, ExecuteOptions(assemble=AssembleOptions(target=target(protein_topology=None))))
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    ops = [it.operation for it in r.iterations if it.outcome is not None]
    assert ops[0] == "ASSEMBLE_TOPOLOGY" and ops[-1] == "GROMPP_PREFLIGHT"     # final grompp, expected_warnings []
    assert {f: (root / f).read_bytes() for f in before} == before
    it = next(it for it in r.iterations if it.operation == "ASSEMBLE_TOPOLOGY")
    hoisted = it.outcome.result["atomtypes_hoisted_from"]
    assert sorted(hoisted) == ["../../../HEP_GMX.itp", "../../../TOL_GMX.itp"]
    master = next(Path(root / o["path"]) for o in it.outcome.outputs if o["role"] == "output_topology")
    clear_cache()
    top = parse_topology(master, project_root=master.parent, data_dir=gromacs_data_prefix())
    assert top.molecules[:2] == [("TOL", 1), ("HEP", 1)] and not top.atomtype_redefinitions
    assert master.read_text().count(" L_opls_800 ") == 1                       # shared row merged once


def _invalid_order_system(tmp_path: Path) -> tuple[Path, Path]:
    """The pre-fix R2 composition: both ITPs included verbatim, then solvated by gmx solvate.
    Charged (-1 e), as 1U72 was (-5 e): the net-charge warning is then *expected* before
    ionization, and its absence (grompp stopped first) used to hide the fatal error."""
    root = r2_project(tmp_path, shared=False)
    _toy.ligand_itp(root / "TOL_GMX.itp", name="TOL", prefix="L_", ligpargen_header=False, charge_shift=-1.0001)
    (root / "bad.top").write_text(
        '#include "amber99sb-ildn.ff/forcefield.itp"\n#include "TOL_GMX.itp"\n#include "HEP_GMX.itp"\n'
        '#include "amber99sb-ildn.ff/tip3p.itp"\n#include "amber99sb-ildn.ff/ions.itp"\n\n'
        "[ system ]\nbad\n\n[ molecules ]\nTOL 1\nHEP 1\n")
    subprocess.run(["gmx", "solvate", "-cp", "ligands.gro", "-cs", "spc216.gro", "-p", "bad.top", "-o", "solv.gro"],
                   cwd=root, check=True, capture_output=True)
    return root / "solv.gro", root / "bad.top"


def test_r2_add_ions_reports_the_grompp_fatal_error_not_a_policy_mismatch(tmp_path):
    gro, top = _invalid_order_system(tmp_path)
    (gro.parent / "ions.mdp").write_text(IONS_MDP)
    res = add_ions(gro, top, gro.parent / "out.gro", gro.parent / "out.top",
                   IonRequest(cation="NA", anion="CL", neutralize=True, seed=1, mdp=str(gro.parent / "ions.mdp")))
    assert res.status == OpStatus.FAILED
    assert res.warnings[0].startswith("gmx grompp failed"), res.warnings
    assert "Invalid order for directive atomtypes" in res.warnings[0]
    assert not (gro.parent / "out.gro").exists()


def test_preflight_reports_the_grompp_fatal_error_first(tmp_path):
    gro, top = _invalid_order_system(tmp_path)
    (gro.parent / "em.mdp").write_text(EM_MDP)
    res = grompp_preflight(gro, top, PreflightRequest(mdp=str(gro.parent / "em.mdp"),
                                                      expected_warnings=["net_charge_before_ionization"]))
    assert res.status == OpStatus.FAILED
    assert res.diagnostics[0].startswith("gmx grompp failed") and "Invalid order for directive atomtypes" in \
        res.diagnostics[0], res.diagnostics
