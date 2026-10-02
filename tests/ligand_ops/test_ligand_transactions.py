"""Transactional ligand primitives on the synthetic toy system (no GROMACS needed).

The toy places the coordinate-only TOLU pose *between* the membrane and the
water, so replacement is exercised in the middle of the system.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from core.assembly.adapters.structure import read_gro
from core.assembly.pipeline import reason
from core.ligand_ops import pose as pose_mod
from core.ligand_ops.mapping import mapping_from_manifest
from core.ligand_ops.models import ComposeMasterRequest
from core.ligand_ops.parameterization import prepare_ligand_parameterization
from core.ligand_ops.pose import place_ligand
from core.ligand_ops.topology import compose_master_from_resolved_components, integrate_into_existing_master
from core.transaction.models import OpStatus
from tests.assembly import _toy
from tests.gromacs._helpers import staging_dirs, tree_hash

WATERS = 10


@pytest.fixture
def toy(tmp_path):
    root = tmp_path / "toy"
    _toy.build(root, ligand="pose", water=WATERS, master=True)
    m = reason(root).manifest
    rel = next(r for r in m.relationships if r.kind == "ligand_pose_parameterization")
    return root, mapping_from_manifest(m, rel.id)


def place(root, mapping, out="placed.gro", **kw):
    return place_ligand(root / "system.gro", root / "TOL_ligpargen.gro", root / "TOLitp", mapping, root / out, **kw)


def prepare(root, **kw):
    return prepare_ligand_parameterization(root / "TOLitp", root / "TOL.itp", root / "TOL_atomtypes.itp",
                                           forcefield_dir=root / "toyff.ff", **kw)


# ── A: full chain ───────────────────────────────────────────────────────────

def test_full_ligand_chain_in_the_middle_of_the_system(toy):
    root, mapping = toy
    before = read_gro(root / "system.gro")
    p = place(root, mapping)
    assert p.status == OpStatus.SUCCEEDED, (p.preconditions, p.checks)
    assert p.transfer.decision == "rigid_transfer"
    assert p.transfer.correspondence_fit_rmsd_nm < 1e-3 and p.transfer.direct_pose_rmsd_nm > 0.5
    assert (p.ligand_atoms_before, p.ligand_atoms_after, p.hydrogens_transferred) == (7, 15, 8)
    assert (p.resname_before, p.resname_after) == ("TOLU", "TOL")
    after = read_gro(root / "placed.gro")
    lig_start = next(r.start for r in before.residues() if r.resname == "TOLU")
    n_after_lig = before.n_atoms - lig_start - 7
    assert after.n_atoms == before.n_atoms + 8
    # everything after the ligand (the water) is scientifically identical
    assert after.resname[-n_after_lig:] == before.resname[-n_after_lig:]
    assert np.array_equal(after.coords[-n_after_lig:], before.coords[-n_after_lig:])
    assert after.atomname[:lig_start] == before.atomname[:lig_start]

    q = prepare(root)
    assert q.status == OpStatus.SUCCEEDED, (q.preconditions, q.checks)
    assert q.atomtype_renames == {f"opls_{800 + k}": f"TOL_opls_{800 + k}" for k in range(15)}
    assert q.total_charge_before_e == q.total_charge_after_e == pytest.approx(0.0001)

    t = integrate_into_existing_master(root / "placed.gro", root / "topol.top", root / "TOL.itp",
                                       root / "TOL_atomtypes.itp", root / "topol_lig.top")
    assert t.status == OpStatus.SUCCEEDED, (t.preconditions, [c for c in t.checks if not c.passed])
    assert t.molecules_entry_index == 2                                   # protein, DPP, TOL, SOL
    assert t.system_net_charge_e == pytest.approx(1.0001)
    lines = (root / "topol_lig.top").read_text().splitlines()
    mol = lines[lines.index("[ molecules ]") + 1:]
    assert [l.split()[0] for l in mol] == ["Protein_chain_A", "DPP", "TOL", "SOL"]
    assert not staging_dirs(root)


# ── B / C / D: idempotency without writes ───────────────────────────────────

def test_idempotency_b_c_d(toy):
    root, mapping = toy
    place(root, mapping)
    prepare(root)
    integrate_into_existing_master(root / "placed.gro", root / "topol.top", root / "TOL.itp",
                                   root / "TOL_atomtypes.itp", root / "topol_lig.top")
    snap = tree_hash(root)
    b = place_ligand(root / "placed.gro", root / "TOL_ligpargen.gro", root / "TOLitp", mapping, root / "x.gro")
    c = prepare_ligand_parameterization(root / "TOL.itp", root / "y.itp", root / "y_at.itp",
                                        forcefield_dir=root / "toyff.ff", companion_atomtypes=root / "TOL_atomtypes.itp")
    d = integrate_into_existing_master(root / "placed.gro", root / "topol_lig.top", root / "TOL.itp",
                                       root / "TOL_atomtypes.itp", root / "z.top")
    assert (b.status, c.status, d.status) == (OpStatus.NOT_REQUIRED,) * 3
    assert all(r.ok and not r.changed for r in (b, c, d))                # successful terminal no-ops
    assert tree_hash(root) == snap                                         # no writes at all


# ── E: partial / inconsistent ───────────────────────────────────────────────

def test_partial_integration_is_refused(toy):
    root, mapping = toy
    place(root, mapping)
    prepare(root)
    top = root / "topol.top"
    top.write_text(top.read_text().replace("DPP             1", "DPP             1\nTOL             1"))
    r = integrate_into_existing_master(root / "placed.gro", top, root / "TOL.itp", root / "TOL_atomtypes.itp",
                                       root / "t.top")
    assert r.status == OpStatus.PRECONDITION_FAILED
    assert any("partially integrated" in v.message for v in r.preconditions)
    assert not (root / "t.top").exists()


def test_topology_without_ligand_coordinates_is_refused(toy):
    root, mapping = toy
    prepare(root)
    r = integrate_into_existing_master(root / "system.gro", root / "topol.top", root / "TOL.itp",
                                       root / "TOL_atomtypes.itp", root / "t.top")
    assert r.status == OpStatus.PRECONDITION_FAILED                       # 7-atom pose, 15-atom moleculetype


# ── mapping contract ────────────────────────────────────────────────────────

def test_stale_mapping_is_refused(toy):
    root, mapping = toy
    gro = root / "system.gro"
    gro.write_text(gro.read_text().replace("toy system", "toy system (edited)", 1))
    r = place(root, mapping)
    assert r.status == OpStatus.PRECONDITION_FAILED
    assert any("stale mapping" in v.message for v in r.preconditions)
    assert not (root / "placed.gro").exists()


def test_low_confidence_mapping_is_refused(toy):
    root, mapping = toy
    r = place(root, mapping.model_copy(update={"confidence": "MEDIUM"}))
    assert any("below HIGH" in v.message for v in r.preconditions)


# ── velocities ──────────────────────────────────────────────────────────────

def _with_velocities(root: Path, mapping):
    gro = root / "system.gro"
    lines = gro.read_text().splitlines()
    n = int(lines[1])
    lines[2:2 + n] = [l + "  0.1000 -0.2000  0.0300" for l in lines[2:2 + n]]
    gro.write_text("\n".join(lines) + "\n")
    from analysis.campaign.fingerprint import fingerprint_file
    return mapping.model_copy(update={"pose": mapping.pose.model_copy(update={"digest": fingerprint_file(gro).digest})})


def test_velocities_are_rejected_by_default(toy):
    root, mapping = toy
    mapping = _with_velocities(root, mapping)
    r = place(root, mapping)
    assert r.status == OpStatus.PRECONDITION_FAILED
    assert any("velocities" in v.message for v in r.preconditions)


def test_drop_all_removes_velocities_from_every_atom(toy):
    root, mapping = toy
    mapping = _with_velocities(root, mapping)
    r = place(root, mapping, velocity_policy="drop_all")
    assert r.status == OpStatus.SUCCEEDED and r.request["velocity_policy"] == "drop_all"
    lines = (root / "placed.gro").read_text().splitlines()
    assert all(len(l) == 44 for l in lines[2:-1])                          # no atom keeps a velocity


# ── rollback ────────────────────────────────────────────────────────────────

def test_failed_validation_promotes_nothing(toy, monkeypatch):
    root, mapping = toy
    real = pose_mod.splice_residue

    def corrupt(g, start, end, **kw):
        out = real(g, start, end, **kw)
        out.atom_lines[0] = out.atom_lines[0][:20] + "  99.999" + out.atom_lines[0][28:]   # move an upstream atom
        return out

    monkeypatch.setattr(pose_mod, "splice_residue", corrupt)
    r = place(root, mapping)
    assert r.status == OpStatus.FAILED
    assert not r.check("unaffected_atoms_identical").passed
    assert not (root / "placed.gro").exists() and not (root / "placed.gro.provenance.json").exists()
    assert r.staging_dir and (Path(r.staging_dir) / "output.gro").is_file()


# ── parameterization specifics ──────────────────────────────────────────────

def test_colliding_policy_renames_only_ff_collisions(toy):
    root, _ = toy
    q = prepare(root, ns_policy="colliding")
    assert q.status == OpStatus.SUCCEEDED
    assert q.atomtype_renames == {"opls_800": "TOL_opls_800", "opls_801": "TOL_opls_801"}


def test_generic_ligpargen_name_needs_explicit_identity(tmp_path):
    _toy.ligand_itp(tmp_path / "unk.itp", name="UNK")
    _toy.ff_dir(tmp_path)
    r = prepare_ligand_parameterization(tmp_path / "unk.itp", tmp_path / "o.itp", tmp_path / "o_at.itp",
                                        forcefield_dir=tmp_path / "toyff.ff")
    assert any("generic LigParGen moleculetype" in v.message for v in r.preconditions)
    ok = prepare_ligand_parameterization(tmp_path / "unk.itp", tmp_path / "o.itp", tmp_path / "o_at.itp",
                                         forcefield_dir=tmp_path / "toyff.ff", moleculetype_name="TOL")
    assert ok.status == OpStatus.SUCCEEDED and ok.moleculetype == "TOL"
    assert "TOL_opls_800" in (tmp_path / "o_at.itp").read_text()
    from core.assembly.adapters.topology import parse_topology
    mt = parse_topology(tmp_path / "o.itp").moleculetypes[0]
    assert mt.name == "TOL" and {a.resname for a in mt.atoms} == {"TOL"}


def test_implicit_bonded_dependency_blocks_namespacing(toy):
    root, _ = toy
    itp = root / "TOLitp"
    itp.write_text(itp.read_text().replace(" 1 0.14 300000", " 1"))          # bonds lose their parameters
    q = prepare(root)
    assert q.status == OpStatus.PRECONDITION_FAILED
    assert q.bonded_terms.implicit_type_lookup == {"bonds": 15}
    assert any("implicit bonded-type dependency" in v.message for v in q.preconditions)


# ── compose mode ────────────────────────────────────────────────────────────

def test_compose_master_requires_explicit_inputs_and_coordinate_order(tmp_path):
    root = tmp_path / "c"
    _toy.build(root, ligand="pose", membrane=True)                           # no master, ligand last
    m = reason(root).manifest
    rel = next(r for r in m.relationships if r.kind == "ligand_pose_parameterization")
    place_ligand(root / "system.gro", root / "TOL_ligpargen.gro", root / "TOLitp", mapping_from_manifest(m, rel.id),
                 root / "placed.gro")
    prepare(root)
    req = ComposeMasterRequest(forcefield_include="toyff.ff/forcefield.itp",
                               moleculetype_includes=["topol_Protein_chain_A.itp", "topol_DPP.itp"],
                               molecules=[("Protein_chain_A", 1), ("DPP", 1)])
    r = compose_master_from_resolved_components(root / "placed.gro", req, root / "TOL.itp", root / "TOL_atomtypes.itp",
                                                root / "topol.top")
    assert r.status == OpStatus.SUCCEEDED, (r.preconditions, [c for c in r.checks if not c.passed])
    text = (root / "topol.top").read_text()
    assert "water.itp" not in text and "ions.itp" not in text               # nothing guessed
    bad = req.model_copy(update={"molecules": [("Protein_chain_A", 1)]})
    r2 = compose_master_from_resolved_components(root / "placed.gro", bad, root / "TOL.itp", root / "TOL_atomtypes.itp",
                                                 root / "t2.top")
    assert r2.status == OpStatus.PRECONDITION_FAILED and not (root / "t2.top").exists()
