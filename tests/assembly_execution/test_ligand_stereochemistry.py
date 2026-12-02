"""A geometry of the opposite enantiomer must not be placed silently.

Both molecules are chiral only through hydrogens (vinyl/ethyl, NH3+/NH2): their hydrogen-free
skeleton is symmetric, so the wrong enantiomer superposes on the pose within the 0.02 nm rigid
placement tolerance by exchanging the two branches.  ``OTHER`` has the residue name, atom names,
order and bonds of ``TARGET_XYZ`` (nm; MMFF geometries, torsions of OTHER chosen to superpose)."""
from __future__ import annotations

import numpy as np
import pytest

from core.assembly.adapters.structure import read_gro
from core.assembly_execution.models import StopReason
from tests.assembly import _toy
from tests.assembly_execution.test_ligand_bindings import TARGET, results, run, started

MASS = {**_toy.MASS}
NAMED = {**TARGET, "ligand": {"moleculetype_name": "CHI"}}
MOLECULES = {
    # 1-penten-3-ol; stereocentre atom 2
    "distinguishable": {
        "elements": "CCCOCCHHHHHHHHHH",
        "bonds": [(0, 1), (1, 2), (2, 3), (2, 4), (4, 5), (0, 6)]
                 + [(0, 7), (0, 8), (1, 9), (1, 10), (2, 11), (3, 12), (4, 13), (5, 14), (5, 15)],
        "target": [
            [0.19, -0.03, 0.029], [0.085, -0.08, -0.07], [-0.034, 0.015, -0.091], [0.013, 0.141, -0.139],
            [-0.116, 0.037, 0.032], [-0.246, 0.006, 0.043], [0.149, -0.019, 0.13], [0.273, -0.101, 0.034],
            [0.232, 0.067, -0.003], [0.049, -0.178, -0.036], [0.135, -0.095, -0.166], [-0.096, -0.027, -0.171],
            [0.036, 0.196, -0.062], [-0.067, 0.082, 0.118], [-0.301, 0.025, 0.135], [-0.301, -0.038, -0.04]],
        "other": [
            [-0.169, -0.091, -0.006], [-0.118, 0.053, -0.013], [0.03, 0.063, -0.051], [0.04, 0.129, -0.176],
            [0.112, 0.14, 0.049], [0.085, 0.266, 0.087], [-0.276, -0.091, 0.016], [-0.152, -0.143, -0.101],
            [-0.119, -0.147, 0.074], [-0.177, 0.108, -0.086], [-0.136, 0.103, 0.083], [0.071, -0.038, -0.065],
            [0.014, 0.222, -0.163], [0.198, 0.09, 0.092], [-0.0, 0.32, 0.047], [0.147, 0.317, 0.159]]},
    # 1,3-diamino-2-propanol; stereocentre atom 2
    "indistinguishable": {
        "elements": "NCCOCNHHHHHHHHHHH",
        "bonds": [(0, 1), (1, 2), (2, 3), (2, 4), (4, 5), (0, 6)]
                 + [(0, 7), (1, 8), (1, 9), (2, 10), (3, 11), (4, 12), (4, 13), (5, 14), (5, 15), (5, 16)],
        "target": [
            [0.214, 0.076, -0.041], [0.149, -0.04, 0.018], [0.002, -0.009, 0.053], [-0.064, -0.125, 0.107],
            [-0.078, 0.032, -0.072], [-0.223, 0.021, -0.038], [0.305, 0.047, -0.081], [0.241, 0.143, 0.032],
            [0.203, -0.072, 0.107], [0.153, -0.124, -0.052], [-0.004, 0.069, 0.129], [-0.007, -0.16, 0.179],
            [-0.059, 0.135, -0.104], [-0.062, -0.037, -0.155], [-0.254, 0.095, 0.025], [-0.283, 0.019, -0.121],
            [-0.234, -0.069, 0.013]],
        "other": [
            [0.222, 0.048, -0.105], [0.104, -0.037, -0.101], [0.022, -0.002, 0.024], [0.023, 0.141, 0.043],
            [-0.124, -0.044, 0.014], [-0.126, -0.192, -0.011], [0.292, 0.016, -0.037], [0.269, 0.038, -0.196],
            [0.045, -0.016, -0.191], [0.131, -0.143, -0.102], [0.068, -0.046, 0.113], [0.112, 0.169, 0.013],
            [-0.177, -0.03, 0.108], [-0.178, 0.005, -0.068], [-0.053, -0.231, 0.052], [-0.097, -0.217, -0.106],
            [-0.215, -0.236, 0.012]]},
}


def chirality(m, xyz):
    """Sign of the labelled heavy neighbours (constitution from the topology) of the stereocentre."""
    nb = sorted(j for b in m["bonds"] for j in b if 2 in b and j != 2 and m["elements"][j] != "H")
    return np.sign(np.linalg.det(xyz[nb] - xyz[2]))


def project(root, m, geometries, pose_hydrogens=False):
    _toy.build(root, ligand=None, ligand_param=False)
    el, names = m["elements"], [f"{e}{k:02X}" for k, e in enumerate(m["elements"])]
    xyz = {k: np.array(m[k]) for k in ("target", "other")}
    assert chirality(m, xyz["target"]) == -chirality(m, xyz["other"])
    atoms = [f"{k + 1} chi{e} 1 CHI {n} 1 0.0 {MASS[e]}" for k, (e, n) in enumerate(zip(el, names))]
    types = [f" chi{e} {e} {MASS[e]} 0.0 A 0.3 0.2" for e in sorted(set(el))]
    (root / "lig.itp").write_text("\n".join(["[ atomtypes ]"] + types + ["", "[ moleculetype ]", "CHI 3", "", "[ atoms ]"]
                                            + atoms + ["", "[ bonds ]"]
                                            + [f"{i + 1} {j + 1} 1 0.14 300000" for i, j in m["bonds"]]) + "\n")
    for k, name in geometries.items():
        _toy.write_gro(root / name, [_toy.Seg("CHI", names, (xyz[k] - xyz[k].mean(0)) @ _toy.rotation(5).T + 3.0)],
                       box=(6.0, 6.0, 6.0))
    use = [i for i, e in enumerate(el) if pose_hydrogens or e != "H"]
    order = [use[i] for i in np.random.default_rng(7).permutation(len(use))]
    pose = (xyz["target"] - xyz["target"].mean(0)) @ _toy.rotation(7).T + np.array([2.0, 4.0, 4.0])
    seg = _toy.Seg("CHI", [f"{el[i]}{k + 1}" for k, i in enumerate(order)], pose[order])
    _toy.write_gro(root / "system.gro", _toy.protein_segs() + _toy.lipid_segs() + [seg], box=(6.0, 6.0, 12.0))
    return root


def placed_chirality(root, m):
    (f,) = (root / ".simforge/assembly/artifacts").glob("place-ligand-*.gro")
    out = read_gro(f)
    return chirality(m, out.coords[[i for i, r in enumerate(out.resname) if r == "CHI"]])


@pytest.mark.parametrize("kind", MOLECULES)
def test_valid_geometry_is_placed(tmp_path, kind):
    m = MOLECULES[kind]
    root = project(tmp_path / "p", m, {"target": "lig.gro"})
    r = run(root, t=NAMED)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert results(r)["TRANSFER_LIGAND_POSE"]["transfer"]["correspondence_fit_rmsd_nm"] < 0.002
    assert placed_chirality(root, m) == chirality(m, np.array(m["target"]))


@pytest.mark.parametrize("pose_hydrogens", [False, True])
def test_opposite_enantiomer_is_not_placed(tmp_path, pose_hydrogens):
    kind = "indistinguishable" if pose_hydrogens else "distinguishable"      # hydrogens in the pose settle it
    root = project(tmp_path / "p", MOLECULES[kind], {"other": "lig.gro"}, pose_hydrogens)
    r = run(root, t=NAMED)
    assert r.stop_reason == StopReason.DECISION_REQUIRED and r.operations_executed <= 1
    (d,) = r.decisions
    assert d["id"] == "ligand_parameterization:CHI17" and "Unusable geometry: lig.gro" in d["context"]
    key = next(o["key"] for o in d["options"] if o["key"] != "none")
    r = run(root, t=NAMED, decide={d["id"]: key})         # accepting the topology does not accept the geometry
    assert r.stop_reason == StopReason.BLOCKED and not started(root, "TRANSFER_LIGAND_POSE")


@pytest.mark.parametrize("names", [("a.gro", "z.gro"), ("z.gro", "a.gro")])
def test_the_pose_selects_between_both_enantiomers(tmp_path, names):
    m = MOLECULES["distinguishable"]
    root = project(tmp_path / "p", m, dict(zip(("target", "other"), names)))
    assert run(root, t=NAMED).stop_reason == StopReason.CONVERGED
    assert placed_chirality(root, m) == chirality(m, np.array(m["target"]))


@pytest.mark.parametrize("geometries", [("other",), ("target", "other")])
def test_indistinguishable_geometry_needs_explicit_selection(tmp_path, geometries):
    m = MOLECULES["indistinguishable"]
    root = project(tmp_path / "p", m, {g: f"{g}.gro" for g in geometries})
    r = run(root, t=NAMED)
    assert r.stop_reason == StopReason.DECISION_REQUIRED and not started(root, "TRANSFER_LIGAND_POSE")
    (d,) = r.decisions
    assert d["id"] == "ligand_geometry:CHI17" and {o["label"] for o in d["options"]} == {f"{g}.gro" for g in geometries}
    assert "Stereochemistry not established: other.gro" in d["context"]
    pick = geometries[0]
    r = run(root, t=NAMED, decide={d["id"]: next(o["key"] for o in d["options"] if o["label"] == f"{pick}.gro")})
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert placed_chirality(root, m) == chirality(m, np.array(m[pick]))


def test_exact_mirror_image_is_still_refused_by_the_fit(tmp_path):
    m = MOLECULES["distinguishable"]
    mirrored = {**m, "other": (np.array(m["target"]) * [1, 1, -1]).tolist()}
    root = project(tmp_path / "p", mirrored, {"other": "lig.gro"})
    r = run(root, t=NAMED)
    assert r.stop_reason in (StopReason.PRECONDITION_FAILED, StopReason.DECISION_REQUIRED)
    assert not list((root / ".simforge/assembly/artifacts").glob("place-ligand-*.gro"))
