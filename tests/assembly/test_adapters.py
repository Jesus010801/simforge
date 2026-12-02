"""Format adapters and the centralized topology <-> coordinate alignment rule."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

from core.assembly.adapters.sniff import sniff_file
from core.assembly.adapters.structure import read_gro, read_pdb
from core.assembly.adapters.topology import parse_topology
from core.assembly.models import Tier
from core.assembly.topology_alignment import align_declared, align_inferred, expected_atom_count
from tests.assembly import _toy


# ── content-based format detection ──────────────────────────────────────────

@pytest.fixture
def project(tmp_path):
    _toy.build(tmp_path / "p", water=3, ions=(0, 1), master=True, ligand="integrated")
    return tmp_path / "p"


@pytest.mark.parametrize("src,new,fmt", [
    ("system.gro", "coords.dat", "gro"),
    ("topol.top", "master_topology", "top"),
    ("topol_DPP.itp", "lipid.txt", "itp"),
    ("tol.itp", "TOLitp", "itp"),
])
def test_detection_is_content_based_not_extension(project, src, new, fmt):
    (project / src).rename(project / new)
    got, cls = sniff_file(project / new)
    assert got == fmt
    assert cls.tier == Tier.CERTAIN
    assert any(e.kind == "content_signature" for e in cls.evidence)


def test_misleading_extension_does_not_win(tmp_path):
    p = tmp_path / "ligand.gro"            # actually an ITP
    _toy.ligand_itp(p)
    fmt, cls = sniff_file(p)
    assert fmt == "itp"
    hint = [e for e in cls.evidence if e.kind == "extension_hint"]
    assert hint and hint[0].strength.value == "weak"


def test_pdb_and_ndx_and_posre(tmp_path):
    _toy.write_pdb(tmp_path / "x", _toy.protein_segs())
    assert sniff_file(tmp_path / "x")[0] == "pdb"
    (tmp_path / "i").write_text("[ System ]\n 1 2 3 4\n[ Protein ]\n 1 2\n")
    assert sniff_file(tmp_path / "i")[0] == "ndx"
    (tmp_path / "posre.itp").write_text("[ position_restraints ]\n 1 1 1000 1000 1000\n")
    assert sniff_file(tmp_path / "posre.itp")[0] == "itp"


@pytest.mark.parametrize("text,fmt", [
    ("data_1ABC\nloop_\n_atom_site.group_PDB\nATOM\n", "cif"),
    ("lig\n  RDKit\n\n  1  0  0  0  0  0  0  0  0  0999 V2000\n    0.0 0.0 0.0 C   0\nM  END\n$$$$\n", "sdf"),
    ("@<TRIPOS>MOLECULE\nlig\n 1 0\n@<TRIPOS>ATOM\n1 C1 0 0 0 C.3\n", "mol2"),
])
def test_recognized_but_not_adapted_formats(tmp_path, text, fmt):
    (tmp_path / "blob").write_text(text)
    assert sniff_file(tmp_path / "blob")[0] == fmt


def test_xdr_magic(tmp_path):
    import struct
    (tmp_path / "t").write_bytes(struct.pack(">ii", 1995, 42) + b"\x00" * 64)
    assert sniff_file(tmp_path / "t")[0] == "xtc"


# ── structure / topology adapters ───────────────────────────────────────────

def test_pdb_conect_and_elements(tmp_path):
    p = tmp_path / "l.pdb"
    p.write_text(
        "HETATM    1  C1  LIG A   1       0.000   0.000   0.000  1.00  0.00           C\n"
        "HETATM    2  O1  LIG A   1       1.430   0.000   0.000  1.00  0.00           O\n"
        "CONECT    1    2\nEND\n")
    v = read_pdb(p)
    assert v.n_atoms == 2 and v.elements == ["C", "O"] and v.conect == [(0, 1)]
    assert np.allclose(v.coords[1], [0.143, 0, 0])


def test_topology_preprocessor_and_multiple_moleculetypes(project):
    topo = parse_topology(project / "topol.top", project_root=project)
    names = [m.name for m in topo.moleculetypes]
    assert {"Protein_chain_A", "DPP", "TOL", "SOL", "NA", "CL"} <= set(names)
    sol = topo.moleculetype("SOL")
    assert sol.n_atoms == 3 and sorted(sol.bonds) == [(0, 1), (0, 2)]      # SETTLE, not FLEXIBLE bonds
    assert not topo.missing_includes
    assert "opls_116" in topo.atomtypes


def test_missing_include_is_recorded_not_guessed(tmp_path):
    (tmp_path / "t.top").write_text('#include "nowhere.itp"\n[ system ]\nx\n[ molecules ]\nX 1\n')
    topo = parse_topology(tmp_path / "t.top", project_root=tmp_path)
    assert topo.missing_includes == ["nowhere.itp"]
    assert expected_atom_count(topo) == (None, ["X"])


# ── the alignment rule ──────────────────────────────────────────────────────

def test_one_moleculetype_many_residues_is_one_molecule(project):
    """`DPP 1` holding 8 lipid residues must be consistent — never residue counting."""
    topo = parse_topology(project / "topol.top", project_root=project)
    view = read_gro(project / "system.gro")
    al = align_declared(topo, view)
    assert al.consistent, al.to_dict()
    dpp = [b for b in al.blocks if b.moleculetype == "DPP"][0]
    assert dpp.matched_count == 1 and dpp.end - dpp.start == 4 * _toy.N_LIPIDS
    lipid_residues = sum(1 for r in view.residues() if r.resname == "DPP")
    assert lipid_residues == _toy.N_LIPIDS != dpp.matched_count


def test_count_drift_is_detected(project):
    top = project / "topol.top"
    top.write_text(top.read_text().replace("SOL             3", "SOL             5"))
    al = align_declared(parse_topology(top, project_root=project), read_gro(project / "system.gro"))
    assert al.status == "count_mismatch"
    assert {"moleculetype": "SOL", "declared": 5, "observed": 3} in al.count_discrepancies


def test_overflow_of_previous_block_is_counted(project):
    top = project / "topol.top"
    top.write_text(top.read_text().replace("SOL             3", "SOL             2"))
    al = align_declared(parse_topology(top, project_root=project), read_gro(project / "system.gro"))
    assert al.status == "count_mismatch"
    assert {"moleculetype": "SOL", "declared": 2, "observed": 3} in al.count_discrepancies
    assert not al.uncovered


def test_uncovered_coordinate_only_ligand(tmp_path):
    _toy.build(tmp_path, ligand="pose")
    lib = []
    for f in ("topol_Protein_chain_A.itp", "topol_DPP.itp"):
        lib += parse_topology(tmp_path / f, project_root=tmp_path).moleculetypes
    al = align_inferred(lib, read_gro(tmp_path / "system.gro"))
    assert al.status == "partial"
    assert [u["resname"] for u in al.uncovered] == ["TOLU"]
    assert [b.moleculetype for b in al.blocks] == ["Protein_chain_A", "DPP"]
