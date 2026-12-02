"""S3 regression on the real MEUG channel data (gated; data copied to tmp, never committed).

S1 resolves identity and mapping; S3 executes it.  Compared with the manually
prepared R2_MEUG_M2_hydrogenated.gro / MUG.itp / MUG_atomtypes.itp.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import numpy as np
import pytest

from core.assembly.adapters.structure import read_gro
from core.assembly.adapters.topology import parse_topology
from core.assembly.pipeline import reason
from core.ligand_ops.mapping import mapping_from_manifest
from core.ligand_ops.models import ComposeMasterRequest
from core.ligand_ops.parameterization import prepare_ligand_parameterization
from core.ligand_ops.pose import place_ligand
from core.ligand_ops.topology import compose_master_from_resolved_components, integrate_into_existing_master
from core.transaction.models import OpStatus
from tests.assembly import _toy
from tests.gromacs._helpers import HAVE_GMX

R1 = Path(os.environ.get("SIMFORGE_MEUG_DIR", "/home/jesusxd/Escritorio/Canal_MEUG_M2/R-1"))
pytestmark = pytest.mark.skipif(not (R1 / "R2_MEUG_intermediate_M2.gro").is_file(),
                                reason="real MEUG channel directory not available")
FILES = ["R2_MEUG_intermediate_M2.gro", "MUG_0525BB.gro", "MEUGitp", "topol_DPP.itp", "posre_DPP.itp"] + \
        [f"{k}_Protein_chain_{c}.itp" for k in ("topol", "posre") for c in "ABCDE"]
CHAINS = [f"Protein_chain_{c}" for c in "ABCDE"]


def _copy(dst: Path) -> Path:
    dst.mkdir(parents=True)
    for f in FILES:
        shutil.copy(R1 / f, dst / f)
    shutil.copytree(R1 / "oplsaa_membrane.ff", dst / "oplsaa_membrane.ff")
    return dst


def _mapping(root: Path):
    m = reason(root).manifest
    rel = next(r for r in m.relationships if r.kind == "ligand_pose_parameterization")
    return rel, mapping_from_manifest(m, rel.id)


@pytest.fixture(scope="module")
def meug(tmp_path_factory):
    root = _copy(tmp_path_factory.mktemp("meug") / "w")
    rel, mapping = _mapping(root)
    placed = place_ligand(root / "R2_MEUG_intermediate_M2.gro", root / "MUG_0525BB.gro", root / "MEUGitp", mapping,
                          root / "placed.gro")
    prepared = prepare_ligand_parameterization(root / "MEUGitp", root / "MUG.itp", root / "MUG_atomtypes.itp",
                                               forcefield_dir=root / "oplsaa_membrane.ff")
    return root, rel, mapping, placed, prepared


def test_mapping_and_placement(meug):
    root, rel, mapping, p, _ = meug
    assert rel.details["method"] == "graph_isomorphism" and mapping.confidence == "HIGH"
    assert rel.details["pose_heavy_atoms"] == 13 and rel.details["reference_hydrogens"] == 14
    assert p.status == OpStatus.SUCCEEDED, (p.preconditions, p.checks)
    assert p.transfer.decision == "no_transfer_required"
    assert p.transfer.direct_pose_rmsd_nm == pytest.approx(0.0008, abs=2e-4)
    assert (p.ligand_atoms_before, p.ligand_atoms_after, p.hydrogens_transferred) == (13, 27, 14)
    assert (p.resname_before, p.resname_after, p.resnum) == ("MEUG", "MUG", 2696)
    out = read_gro(root / "placed.gro")
    lig = next(r for r in out.residues() if r.resname == "MUG")
    mt = parse_topology(root / "MEUGitp").moleculetypes[0]
    assert out.atomname[lig.start:lig.end] == [a.name for a in mt.atoms]
    manual = (R1 / "R2_MEUG_M2_hydrogenated.gro").read_text().splitlines()[1:]
    assert (root / "placed.gro").read_text().splitlines()[1:] == manual         # identical to the manual system


def test_parameterization(meug):
    root, *_, q = meug
    assert q.status == OpStatus.SUCCEEDED, (q.preconditions, q.checks)
    assert len(q.atomtype_renames) == 27 and all(v == "MUG_" + k for k, v in q.atomtype_renames.items())
    assert q.total_charge_before_e == q.total_charge_after_e == pytest.approx(0.0001, abs=1e-6)
    assert q.bonded_terms.safe and q.bonded_terms.gen_pairs is True and not q.bonded_terms.implicit_type_lookup
    ours = parse_topology(root / "MUG_atomtypes.itp").atomtypes
    manual = parse_topology(R1 / "MUG_atomtypes.itp").atomtypes
    assert {k: v.params for k, v in ours.items()} == {k: v.params for k, v in manual.items()}
    a, b = parse_topology(root / "MUG.itp").moleculetypes[0], parse_topology(R1 / "MUG.itp").moleculetypes[0]
    assert [(x.atype, x.name, x.charge, x.mass) for x in a.atoms] == [(x.atype, x.name, x.charge, x.mass) for x in b.atoms]
    assert a.bonds == b.bonds


def test_compose_master_with_real_preflight(meug):
    root, *_ = meug
    req = ComposeMasterRequest(forcefield_include="./oplsaa_membrane.ff/forcefield.itp",
                               moleculetype_includes=[f"topol_{c}.itp" for c in CHAINS] + ["topol_DPP.itp"],
                               molecules=[(c, 1) for c in CHAINS] + [("DPP", 1)])
    r = compose_master_from_resolved_components(root / "placed.gro", req, root / "MUG.itp", root / "MUG_atomtypes.itp",
                                                root / "topol.top", preflight=HAVE_GMX)
    assert r.status == OpStatus.SUCCEEDED, (r.preconditions, [c for c in r.checks if not c.passed])
    assert r.check("topology_coordinates_consistent").passed and r.molecules_entry_index == 6
    assert r.system_net_charge_e == pytest.approx(25.0001, abs=1e-4)
    if HAVE_GMX:
        pol = r.preflight["warning_policy"]
        assert r.preflight["returncode"] == 0 and pol["passed"]
        assert [w["category"] for w in pol["observed"]] == ["net_charge_before_ionization"]
    again = integrate_into_existing_master(root / "placed.gro", root / "topol.top", root / "MUG.itp",
                                           root / "MUG_atomtypes.itp", root / "topol_again.top")
    assert again.status == OpStatus.NOT_REQUIRED and not (root / "topol_again.top").exists()


def test_integrate_into_the_existing_pre_ligand_master(meug, tmp_path):
    root, *_ = meug
    lines = (R1 / "topol.top").read_text().splitlines()
    keep = [l for l in lines if l.split()[:1] not in (["SOL"], ["NA"], ["CL"], ["MUG"])
            and "MUG" not in l.split(";")[0]]
    (root / "topol_premug.top").write_text("\n".join(keep) + "\n")
    r = integrate_into_existing_master(root / "placed.gro", root / "topol_premug.top", root / "MUG.itp",
                                       root / "MUG_atomtypes.itp", root / "topol_integrated.top")
    assert r.status == OpStatus.SUCCEEDED, (r.preconditions, [c for c in r.checks if not c.passed])
    assert r.check("include_order_valid").passed and r.molecules_entry_index == 6


def test_synthetic_rotated_parameterization_requires_rigid_transfer(tmp_path):
    root = _copy(tmp_path / "rot")
    src = read_gro(root / "MUG_0525BB.gro")
    R, t = _toy.rotation(5), np.array([1.5, -2.0, 0.7])
    moved = src.coords @ R.T + t
    segs = [_toy.Seg("MUG", src.atomname, moved)]
    _toy.write_gro(root / "MUG_0525BB.gro", segs, box=(src.box or [5, 5, 5])[:3], title="rotated MUG")
    rel, mapping = _mapping(root)
    p = place_ligand(root / "R2_MEUG_intermediate_M2.gro", root / "MUG_0525BB.gro", root / "MEUGitp", mapping,
                     root / "placed.gro")
    assert p.status == OpStatus.SUCCEEDED, (p.preconditions, p.checks)
    d = p.transfer
    assert d.decision == "rigid_transfer" and d.rotation_determinant == 1.0
    assert d.correspondence_fit_rmsd_nm < 0.005 and d.direct_pose_rmsd_nm > 0.5
    out = read_gro(root / "placed.gro")
    lig = next(r for r in out.residues() if r.resname == "MUG")
    placed = out.coords[lig.start:lig.end]
    pose = read_gro(R1 / "R2_MEUG_intermediate_M2.gro")
    pres = next(r for r in pose.residues() if r.resname == "MEUG")
    heavy = sorted(mapping.reference_to_pose)
    target = pose.coords[pres.start:pres.end][[mapping.reference_to_pose[i] for i in heavy]]
    assert np.abs(placed[heavy] - target).max() <= 0.003                     # heavy atoms recover the pose
    d0 = np.linalg.norm(src.coords[:, None] - src.coords[None], axis=-1)     # all 27 atoms, same rigid motion:
    d1 = np.linalg.norm(placed[:, None] - placed[None], axis=-1)             # internal geometry (incl. H) preserved
    assert np.abs(d0 - d1).max() <= 0.004
