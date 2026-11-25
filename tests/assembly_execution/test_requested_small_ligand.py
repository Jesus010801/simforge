"""An explicitly requested ligand (target.ligand.moleculetype_name) below the 7-heavy-atom
screening threshold: identified, or a blocking diagnostic — never a silent "no ligand"."""
from __future__ import annotations

import numpy as np
import pytest

from core.assembly.pipeline import AssembleOptions, reason
from core.assembly.target import AssemblyTarget
from core.assembly_execution.models import StopReason
from tests.assembly import _toy
from tests.assembly_execution.test_ligand_bindings import TARGET, ops, results, run

# 1-propanol: 4 heavy atoms + 8 H (nm)
NAMES = ["C1", "H1", "H2", "H3", "C2", "H4", "H5", "C3", "H6", "H7", "O1", "HO"]
XYZ = np.array([[1.359, 1.488, 1.510], [1.330, 1.457, 1.410], [1.368, 1.399, 1.572], [1.278, 1.549, 1.551],
                [1.490, 1.568, 1.507], [1.476, 1.657, 1.445], [1.514, 1.604, 1.607], [1.608, 1.487, 1.450],
                [1.697, 1.551, 1.442], [1.585, 1.450, 1.350], [1.637, 1.378, 1.535], [1.657, 1.411, 1.621]])
BONDS = [(1, 2), (1, 3), (1, 4), (1, 5), (5, 6), (5, 7), (5, 8), (8, 9), (8, 10), (8, 11), (11, 12)]
HEAVY = [0, 4, 7, 10]
NAMED = {**TARGET, "ligand": {"moleculetype_name": "POL"}}


def pose_seg(resname="POL", center=(2.0, 4.0, 4.0), seed=7):
    xyz = (XYZ[HEAVY] - XYZ.mean(0)) @ _toy.rotation(seed).T + np.array(center)
    order = [2, 0, 3, 1]
    return _toy.Seg(resname, [["CA", "CB", "CC", "OA"][i] for i in order], xyz[order])


def parameters(root, name="POL", geometry=True):
    el = [n[0] for n in NAMES]
    at = ["[ atomtypes ]"] + [f"  opls_{900 + k}  {e}{900 + k}  {_toy.MASS.get(e, 15.9994):.4f}  0.000  A  0.3E+00  0.2E+00"
                              for k, e in enumerate(el)]
    atoms = [f"{k + 1} opls_{900 + k} 1 {name} {n} 1 0.0 {_toy.MASS.get(e, 15.9994):.4f}"
             for k, (n, e) in enumerate(zip(NAMES, el))]
    (root / "lig.itp").write_text("\n".join(at + ["", "[ moleculetype ]", f"{name} 3", "", "[ atoms ]"] + atoms + [
        "", "[ bonds ]"] + [f"{i} {j} 1 0.14 300000" for i, j in BONDS]) + "\n")
    if geometry:
        _toy.write_gro(root / "lig.gro", [_toy.Seg(name, NAMES, XYZ)], box=(6.0, 6.0, 6.0))


def project(root, *segs, **kw):
    _toy.build(root, ligand=None, ligand_param=False)
    _toy.write_gro(root / "system.gro", _toy.protein_segs() + _toy.lipid_segs() + list(segs), box=(6.0, 6.0, 12.0))
    if kw.pop("param", True):
        parameters(root, **kw)
    return root


def observe(root, t=NAMED):
    return reason(root, AssembleOptions(mode="execute", target=AssemblyTarget.model_validate(t)))


@pytest.mark.parametrize("resname,name", [("POL", "POL"), ("POL", "UNK"), ("LIG", "UNK"), ("XXX", "POL")])
def test_requested_small_ligand_resolves_and_is_assembled(tmp_path, resname, name):
    root = project(tmp_path / "p", pose_seg(resname), name=name)
    o = observe(root)
    (lr,) = o.resolution.ligands
    assert lr.molecule.heavy_atoms == 4 and lr.molecule.kind == "ligand" and o.plan.status == "ready"
    assert o.state.progress.value == "partially_assembled"
    r = run(root, t=NAMED)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert "TRANSFER_LIGAND_POSE" in ops(r) and not r.decisions
    pl = results(r)["TRANSFER_LIGAND_POSE"]
    assert (pl["ligand_atoms_before"], pl["ligand_atoms_after"], pl["hydrogens_transferred"]) == (4, 12, 8)
    assert run(root, t=NAMED).stop_reason == StopReason.NOTHING_TO_DO


def test_masses_from_the_system_forcefield_identify_the_ligand(tmp_path):
    """Force-field-typed topology (like the library 1-propanol): no own atomtypes, no masses."""
    root = project(tmp_path / "p", pose_seg())
    text = (root / "toyff.ff/ffnonbonded.itp").read_text()
    extra = "".join(f"  {t}  {e}  0  {_toy.MASS.get(e, 15.9994):.4f}  0.0  A  0.3  0.2\n"
                    for e, t in {"C": "tpC", "O": "tpO", "H": "tpH"}.items())
    (root / "toyff.ff/ffnonbonded.itp").write_text(text.rstrip("\n") + "\n" + extra)
    atoms = [f"{k + 1} tp{n[0]} 1 POL {n} 1 0.0" for k, n in enumerate(NAMES)]
    (root / "lig.itp").write_text("\n".join(["[ moleculetype ]", "POL 3", "", "[ atoms ]"] + atoms + [
        "", "[ bonds ]"] + [f"{i} {j} 1 0.14 300000" for i, j in BONDS]) + "\n")
    r = run(root, t=NAMED)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)


def blocked(root, t=NAMED):
    o = observe(root, t)
    assert o.plan.status == "blocked"
    r = run(root, t=t)
    assert r.stop_reason in (StopReason.BLOCKED, StopReason.EXTERNAL_REQUIRED) and r.operations_executed == 0
    assert not r.decisions
    (msg,) = [e for e in o.resolution.input_errors if "requested ligand 'POL'" in e]
    assert msg in o.plan.blocking_reasons
    return msg


def test_requested_ligand_absent_from_the_coordinates_blocks(tmp_path):
    msg = blocked(project(tmp_path / "p"))
    assert "has no coordinates" in msg and "POL (lig.itp)" in msg


def test_requested_ligand_without_parameters_blocks(tmp_path):
    msg = blocked(project(tmp_path / "p", pose_seg(), param=False))
    assert "POL 901" not in msg and "no compatible parameterization" in msg and "4 heavy atoms" in msg


def test_requested_ligand_without_geometry_blocks(tmp_path):
    assert "provide the parameterized geometry" in blocked(project(tmp_path / "p", pose_seg(), geometry=False))


def test_residue_that_matches_nothing_blocks(tmp_path):
    msg = blocked(project(tmp_path / "p", _toy.Seg("GOL", ["C1", "C2", "O1"], np.array(
        [[2.0, 4.0, 4.0], [2.15, 4.0, 4.0], [2.2, 4.14, 4.0]]))))
    assert "has no matching topology" in msg and "GOL 17" in msg


def test_several_matching_small_residues_block_as_ambiguous(tmp_path):
    for k, names in enumerate((("POL", "POL"), ("LIG", "XXX"))):
        root = project(tmp_path / f"p{k}", pose_seg(names[0]), pose_seg(names[1], (4.5, 2.0, 4.0), 3), name="UNK")
        assert "is ambiguous" in blocked(root)


def test_unique_residue_name_decides_between_matching_residues(tmp_path):
    root = project(tmp_path / "p", pose_seg("POL"), pose_seg("XXX", (4.5, 2.0, 4.0), 3), name="UNK")
    (lr,) = observe(root).resolution.ligands
    assert lr.molecule.resname == "POL"


def test_no_request_keeps_the_screening_threshold(tmp_path):
    root = project(tmp_path / "p", pose_seg())
    o = observe(root, TARGET)
    assert o.resolution.ligands == [] and o.resolution.input_errors == []
    assert o.state.facets["ligand_parameterization"].detail == "no ligand in the frontier"
    assert [s.kind for s in o.resolution.frontier_comp.small_molecules] == ["other"] and o.plan.status == "ready"


def test_no_request_and_no_ligand(tmp_path):
    root = project(tmp_path / "p", param=False)
    r = run(root)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)


# ── existing targets and diagnostics ────────────────────────────────────────

def test_requested_name_of_an_integrated_generic_ligand_changes_nothing(tmp_path):
    import re
    root = tmp_path / "p"
    _toy.build(root, ligand="integrated", master=True)
    for f, pat, new in (("tol.itp", r"\bTOL\b(?=\s)", "UNK"), ("topol.top", r"(?m)^TOL\b", "UNK"),
                        ("system.gro", "TOL  ", "UNK  ")):
        (root / f).write_text(re.sub(pat, new, (root / f).read_text()))
    t = {**TARGET, "ligand": {"moleculetype_name": "CNL"}}
    o = observe(root, t)
    assert o.resolution.ligands[0].covering_moleculetype == "UNK" and not o.resolution.input_errors
    assert run(root, t=t).stop_reason == StopReason.CONVERGED


@pytest.mark.parametrize("resname,name", [("TOLU", "MUG"), ("MUG", "MUG")])
def test_large_requested_ligand_without_topology_says_so(tmp_path, resname, name):
    root = tmp_path / "p"
    _toy.build(root, ligand="pose", ligand_param=False)
    _toy.write_gro(root / "system.gro", _toy.protein_segs() + _toy.lipid_segs() + [_toy.ligand_pose_seg(resname)],
                   box=(6.0, 6.0, 12.0))
    (msg,) = observe(root, {**TARGET, "ligand": {"moleculetype_name": name}}).resolution.input_errors
    assert ("no matching topology" in msg or "no compatible parameterization" in msg) and resname in msg


def test_another_resolved_ligand_is_an_identity_mismatch(tmp_path):
    root = tmp_path / "p"
    _toy.build(root, ligand="pose")
    (msg,) = observe(root, {**TARGET, "ligand": {"moleculetype_name": "FOO"}}).resolution.input_errors
    assert "does not match the system" in msg and "= TOL" in msg


def test_requested_name_of_a_known_class_is_explained(tmp_path):
    (msg,) = observe(project(tmp_path / "p"), {**TARGET, "ligand": {"moleculetype_name": "DPP"}}).resolution.input_errors
    assert "classified as lipid" in msg


def test_decision_answered_none_does_not_hide_the_request(tmp_path):
    root = tmp_path / "p"
    _toy.build(root, ligand="wrong")
    o = reason(root, AssembleOptions(target=AssemblyTarget.model_validate({**TARGET, "ligand": {"moleculetype_name": "FOO"}}),
                                     decisions={"ligand_parameterization:HEPT17": "none"}))
    assert o.plan.status == "blocked" and any("'FOO'" in e for e in o.resolution.input_errors)


# ── masses: one precedence for identification, placement and assembly ───────

GOOD = {"C": 12.011, "H": 1.008, "O": 15.9994}


def _types(prefix, masses):
    return [f" {prefix}{e} {e} 0 {m} 0.0 A 0.3 0.2" for e, m in masses.items()]


def _itp(root, prefix, *, inline=(), atom_masses=False):
    atoms = [f"{k + 1} {prefix}{n[0]} 1 POL {n} 1 0.0 {GOOD[n[0]] if atom_masses else ''}" for k, n in enumerate(NAMES)]
    head = ["[ atomtypes ]", *inline, ""] if inline else []
    (root / "lig.itp").write_text("\n".join(head + ["[ moleculetype ]", "POL 3", "", "[ atoms ]"] + atoms + [
        "", "[ bonds ]"] + [f"{i} {j} 1 0.14 300000" for i, j in BONDS]) + "\n")


def _forcefield(root, lines):
    p = root / "toyff.ff/ffnonbonded.itp"
    p.write_text(p.read_text().rstrip("\n") + "\n" + "\n".join(lines) + "\n")


BAD = {e: 99.0 for e in "CHO"}


@pytest.mark.parametrize("case", ["own_types", "own_types_over_ff", "atom_masses_over_ff", "atom_masses_over_own",
                                  "ff", "master_over_ff"])
def test_mass_precedence(tmp_path, case):
    root = project(tmp_path / "p", pose_seg())
    if case in ("own_types", "own_types_over_ff"):        # masses survive NORMALIZE only in the companion file
        _itp(root, "lg", inline=_types("lg", GOOD))
        if case == "own_types_over_ff":
            _forcefield(root, _types("lg", BAD))
    elif case == "atom_masses_over_ff":
        _forcefield(root, _types("lg", BAD)); _itp(root, "lg", atom_masses=True)
    elif case == "atom_masses_over_own":
        _itp(root, "lg", inline=_types("lg", BAD), atom_masses=True)
    elif case == "ff":
        _forcefield(root, _types("lg", GOOD)); _itp(root, "lg")
    else:                                                 # defined by a project file the master includes
        _itp(root, "lg")
        (root / "extra.itp").write_text("[ atomtypes ]\n" + "\n".join(_types("lg", GOOD)) + "\n")
        _toy.master_top(root / "topol.top", [("Protein_chain_A", 1), ("DPP", 1)],
                        ["extra.itp", "topol_Protein_chain_A.itp", "topol_DPP.itp", "toyff.ff/water.itp",
                         "toyff.ff/ions.itp"])
    r = run(root, t=NAMED)
    assert r.stop_reason == StopReason.CONVERGED, (r.message, r.failure)
    assert results(r)["TRANSFER_LIGAND_POSE"]["hydrogens_transferred"] == 8
    # the elements used for placement are those of the assembled topology
    from core.assembly.adapters.topology import atom_mass, parse_topology
    from core.provenance import gromacs_data_prefix
    from pathlib import Path
    top = parse_topology(root / ".simforge/assembly/artifacts" / Path(results(r)["ASSEMBLE_TOPOLOGY"]["outputs"][0]["path"])
                         .name, data_dir=gromacs_data_prefix())
    assert [round(atom_mass(a, top.atomtypes), 3) for a in top.moleculetype("POL").atoms] == \
        [round(GOOD[n[0]], 3) for n in NAMES]


def test_unresolved_mass_is_named(tmp_path):
    root = project(tmp_path / "p", pose_seg())
    _itp(root, "zz")
    msg = blocked(root)
    assert "mass unresolved for atom type(s) ['zzC', 'zzH', 'zzO']" in msg and "toyff.ff" in msg
