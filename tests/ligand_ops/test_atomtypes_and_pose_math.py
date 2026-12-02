"""Pure units: section-aware atomtype rewriting, namespace planning, bonded-term
safety, rigid pose-transfer decisions and GRO splicing."""
from __future__ import annotations

import numpy as np
import pytest

from core.assembly.adapters.topology import AtomType
from core.ligand_ops.atomtypes import (
    atomtype_references, classify_bonded_terms, plan_namespace, rewrite_atomtype_references,
)
from core.ligand_ops.gro_splice import format_atom, has_velocities, read_gro_text, splice_residue, write_gro_text
from core.ligand_ops.pose import compute_pose_transfer
from tests.assembly import _toy

ITP = """; header mentions opls_804 and must stay byte-identical
[ atomtypes ]
  opls_804  C804  12.0110  0.000  A  3.55000E-01  2.92880E-01 ; opls_804 comment
  opls_805  H805   1.0080  0.000  A  2.42000E-01  1.25520E-01
[ pairtypes ]
  opls_804  opls_805  1  0.3  0.2
[ nonbond_params ]
  opls_804  opls_805  1  0.3  0.2
[ moleculetype ]
MUG 3
[ atoms ]
     1   opls_804      1    MUG   C00      1     -0.103    12.0110  opls_805  0.0  12.011 ; opls_804 here
     2   opls_805      1    MUG   H0D      1      0.103     1.0080
[ bonds ]
    2     1     1      0.1090 284512.0  ; opls_804-opls_805
[ pairs ]
     1     2    1
"""
REN = {"opls_804": "MUG_opls_804", "opls_805": "MUG_opls_805"}


def test_rewrite_is_section_aware_and_keeps_comments_byte_identical():
    out = rewrite_atomtype_references(ITP, REN)
    old, new = ITP.splitlines(), out.splitlines()
    assert old[0] == new[0]                                              # header comment untouched
    assert new[2].startswith("  MUG_opls_804  C804") and new[2].endswith("; opls_804 comment")
    assert new[5].split()[:2] == ["MUG_opls_804", "MUG_opls_805"]        # pairtypes
    assert new[7].split()[:2] == ["MUG_opls_804", "MUG_opls_805"]        # nonbond_params
    atom = new[11]
    assert atom.split()[1] == "MUG_opls_804" and atom.split()[8] == "MUG_opls_805"   # type + typeB
    assert atom.endswith("; opls_804 here") and "MUG   C00" in atom     # atom/residue names untouched
    assert new[14] == old[14]                                             # [ bonds ] incl. its comment
    assert new[16] == old[16]                                             # [ pairs ]
    assert "C804" in new[2]                                               # bond_type untouched


def test_rewrite_without_renames_is_identity():
    assert rewrite_atomtype_references(ITP, {}) == ITP


def test_atomtype_references():
    assert atomtype_references(ITP) == {"opls_804", "opls_805"}


def _at(name, mass=12.011, sig=0.355, src="lig"):
    return AtomType(name=name, mass=mass, params=(name[-3:], mass, 0.0, "A", sig, 0.29), source=src)


def test_component_policy_renames_all_and_never_twice():
    own = {"opls_800": _at("opls_800"), "MUG_opls_801": _at("MUG_opls_801")}
    plan = plan_namespace(own, {}, "MUG", "component")
    assert plan.renames == {"opls_800": "MUG_opls_800"} and not plan.violations


def test_colliding_policy_renames_only_true_collisions():
    own = {"opls_800": _at("opls_800"), "opls_801": _at("opls_801"), "opls_802": _at("opls_802")}
    ff = {"opls_800": _at("opls_800", mass=1.008, src="ff"),            # different params -> collision
          "opls_801": _at("opls_801", src="ff")}                       # identical -> benign
    plan = plan_namespace(own, ff, "MUG", "colliding")
    assert plan.renames == {"opls_800": "MUG_opls_800"}
    assert "opls_801" in plan.reused


def test_generated_name_conflict_fails_and_identical_is_reused():
    own = {"opls_800": _at("opls_800")}
    assert plan_namespace(own, {"MUG_opls_800": _at("MUG_opls_800", sig=0.9, src="x")}, "MUG").violations
    ok = plan_namespace(own, {"MUG_opls_800": _at("opls_800", src="x")}, "MUG")
    assert not ok.violations and ok.reused == ["MUG_opls_800"]


def test_bonded_terms_explicit_vs_implicit():
    safe = classify_bonded_terms(ITP, gen_pairs=True)
    assert safe.safe and safe.explicit == {"bonds": 1} and safe.generated_pairs == 1
    assert not classify_bonded_terms(ITP, gen_pairs=False).safe              # pairs need gen-pairs
    implicit = classify_bonded_terms("[ bonds ]\n 1 2 1\n[ angles ]\n 1 2 3 1\n", gen_pairs=True)
    assert not implicit.safe and implicit.implicit_type_lookup == {"bonds": 1, "angles": 1}


# ── rigid pose transfer ─────────────────────────────────────────────────────

def _toluene():
    names, el, xyz, bonds = _toy.toluene_geometry()
    heavy = [i for i, e in enumerate(el) if e != "H"]
    return el, xyz, heavy


def test_same_pose_needs_no_transfer_and_uses_coordinates_verbatim():
    el, xyz, heavy = _toluene()
    dec, placed = compute_pose_transfer({i: i for i in heavy}, xyz, el, xyz[heavy], ["C"] * 7)
    assert dec.decision == "no_transfer_required" and dec.direct_pose_rmsd_nm == 0.0
    assert np.array_equal(placed, xyz)


def test_moved_pose_rigid_transfer_moves_every_atom_together():
    el, xyz, heavy = _toluene()
    R = _toy.rotation(11)
    t = np.array([2.0, -1.0, 3.0])
    pose = xyz[heavy] @ R.T + t
    shuffle = [3, 6, 0, 5, 1, 4, 2]
    mapping = {heavy[k]: shuffle.index(k) for k in range(7)}
    dec, placed = compute_pose_transfer(mapping, xyz, el, pose[shuffle], ["C"] * 7)
    assert dec.decision == "rigid_transfer"
    assert dec.correspondence_fit_rmsd_nm < 1e-6 and dec.direct_pose_rmsd_nm > 1.0
    assert dec.rotation_determinant == 1.0 and dec.translation_nm > 1.0
    assert np.allclose(placed, xyz @ R.T + t, atol=1e-9)                    # H follow the same (R, t)
    d0 = np.linalg.norm(xyz[:, None] - xyz[None], axis=-1)
    d1 = np.linalg.norm(placed[:, None] - placed[None], axis=-1)
    assert np.allclose(d0, d1)                                               # internal geometry preserved


def test_different_conformer_is_geometry_incompatible():
    el, xyz, heavy = _toluene()
    pose = xyz[heavy].copy()
    pose[6] += np.array([0.0, 0.0, 0.08])                                   # bend the methyl out of plane
    pose += 4.0
    dec, placed = compute_pose_transfer({i: i for i in heavy}, xyz, el, pose, ["C"] * 7)
    assert dec.decision == "geometry_incompatible" and placed is None
    assert dec.max_heavy_displacement_nm > 0.02


@pytest.mark.parametrize("mapping", [{0: 0, 1: 1}, {i: 0 for i in range(7)}])
def test_invalid_mapping(mapping):
    el, xyz, heavy = _toluene()
    dec, placed = compute_pose_transfer(mapping, xyz, el, xyz[heavy], ["C"] * 7)
    assert dec.decision == "mapping_invalid" and placed is None


# ── GRO splice ──────────────────────────────────────────────────────────────

def _gro(lines, box="   5.00000   5.00000   5.00000"):
    return "\n".join(["t", f"{len(lines):5d}", *lines, box]) + "\n"


def test_splice_in_the_middle_keeps_neighbours_byte_identical():
    atoms = [format_atom(1, "ALA", "N", 1, (1, 1, 1)), format_atom(2, "LIG", "C1", 2, (2, 2, 2)),
             format_atom(3, "SOL", "OW", 3, (3, 3, 3)), format_atom(3, "SOL", "HW1", 4, (3.1, 3, 3))]
    g = read_gro_text(_gro(atoms))
    new = splice_residue(g, 1, 2, resnum=2, resname="MUG", atom_names=["C00", "H01"],
                         coords=np.array([[2, 2, 2], [2.1, 2, 2]]))
    assert new.atom_lines[0] == atoms[0] and new.box_line == g.box_line
    assert new.atom_lines[3][:15] == atoms[2][:15] and new.atom_lines[3][20:] == atoms[2][20:]
    assert [int(line[15:20]) for line in new.atom_lines] == [1, 2, 3, 4, 5]
    assert write_gro_text(new).splitlines()[1].strip() == "5"


def test_splice_serials_wrap_like_gromacs():
    atoms = [format_atom(1, "LIG", "C1", 99998, (1, 1, 1)), format_atom(2, "SOL", "OW", 99999, (2, 2, 2)),
             format_atom(2, "SOL", "HW1", 0, (2, 2, 2))]
    g = read_gro_text(_gro(atoms))
    lead = read_gro_text(_gro([format_atom(0, "X", "X", k + 1, (0, 0, 0)) for k in range(99997)] + atoms))
    new = splice_residue(lead, 99997, 99998, resnum=1, resname="MUG", atom_names=["C00", "H01"],
                         coords=np.zeros((2, 3)))
    assert [int(line[15:20]) for line in new.atom_lines[-4:]] == [99998, 99999, 0, 1]


def test_velocity_detection():
    plain = read_gro_text(_gro([format_atom(1, "A", "N", 1, (1, 1, 1))]))
    with_v = read_gro_text(_gro([format_atom(1, "A", "N", 1, (1, 1, 1)) + "  0.1000 -0.2000  0.0300"]))
    assert not has_velocities(plain) and has_velocities(with_v)
