"""Pose transfer (pure decision) and in-place ligand replacement (transaction).

S3 conformer policy — rigid only:

* direct (as-is) heavy-atom RMSD <= threshold  -> ``no_transfer_required``:
  the parameterized coordinates are used verbatim (hydrogens included);
* compatible conformer in another rigid pose    -> ``rigid_transfer``: one
  (R, t), from ``utils.geometry_alignment.align`` (det R = +1), applied to
  *every* parameterized atom, hydrogens included;
* otherwise -> ``geometry_incompatible`` (a Decision), never a silent fit.

The legacy local-frame hydrogen reconstruction of ``LigandPoseRewriter`` is
deliberately not used: it can force a different heavy-atom conformation.
"""
from __future__ import annotations

from pathlib import Path
from typing import Literal, Optional

import numpy as np

from core.assembly.adapters.structure import read_gro
from core.assembly.adapters.topology import atom_mass, parse_topology
from core.assembly.chemistry import element_from_mass, element_from_name, stretched_bonds
from core.ligand_ops.gro_splice import (
    GroSpliceError, has_velocities, read_gro_text, splice_residue, strip_velocities, write_gro_text,
)
from core.ligand_ops.mapping import confidence_ok, stale_bindings
from core.ligand_ops.models import (
    LigandMapping, PlaceLigandResult, PoseTransferDecision, PoseTransferPolicy,
)
from core.provenance import simforge_version
from core.transaction.files import (
    Staging, commit, default_provenance_path, fingerprint, result_from_sidecar, target_violations, try_reuse,
)
from core.transaction.models import Check, OpStatus, Violation
from utils.geometry_alignment import align

STAGED_OUT = "output.gro"


def compute_pose_transfer(reference_to_pose: dict[int, int], param_coords: np.ndarray,
                          param_elements: list[str], pose_coords: np.ndarray, pose_elements: list[str],
                          policy: Optional[PoseTransferPolicy] = None
                          ) -> tuple[PoseTransferDecision, Optional[np.ndarray]]:
    """Return ``(decision, placed_coords)``; ``placed_coords`` covers every
    parameterized atom (None unless the decision permits placement)."""
    policy = policy or PoseTransferPolicy()
    dec = PoseTransferDecision(decision="mapping_invalid", policy=policy)
    heavy = [i for i, e in enumerate(param_elements) if e != "H"]
    pose_heavy = [j for j, e in enumerate(pose_elements) if e != "H"]
    m = reference_to_pose
    problems = []
    if sorted(m) != heavy:
        problems.append(f"mapping covers {len(m)} reference atoms; the parameterization has {len(heavy)} heavy atoms")
    if len(set(m.values())) != len(m):
        problems.append("mapping is not injective")
    if sorted(m.values()) != pose_heavy:
        problems.append(f"mapping does not cover exactly the {len(pose_heavy)} pose heavy atoms")
    bad = [i for i, j in m.items() if 0 <= j < len(pose_elements) and param_elements[i] != pose_elements[j]]
    if bad:
        problems.append(f"element mismatch for reference atoms {[i + 1 for i in bad][:6]}")
    if problems:
        dec.reasons = problems
        return dec, None
    dec.heavy_atoms_mapped = len(m)
    idx = sorted(m)
    a = param_coords[idx]
    b = pose_coords[[m[i] for i in idx]]
    direct = float(np.sqrt(((a - b) ** 2).sum(1).mean()))
    _, R, fit = align(a, b)
    ca, cb = a.mean(0), b.mean(0)
    dec.direct_pose_rmsd_nm = round(direct, 5)
    dec.correspondence_fit_rmsd_nm = round(float(fit), 5)
    dec.translation_nm = round(float(np.linalg.norm(cb - ca)), 4)
    dec.rotation_angle_deg = round(float(np.degrees(np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1)))), 3)
    dec.rotation_determinant = round(float(np.linalg.det(R)), 6)
    if direct <= policy.pose_transfer_threshold_nm:
        dec.decision = "no_transfer_required"
        dec.max_heavy_displacement_nm = round(float(np.linalg.norm(a - b, axis=1).max()), 5)
        dec.reasons.append(f"direct RMSD {direct:.4f} nm <= {policy.pose_transfer_threshold_nm} nm: "
                           "parameterized geometry already occupies the pose; used verbatim")
        return dec, param_coords.copy()
    placed = (param_coords - ca) @ R + cb
    disp = float(np.linalg.norm(placed[idx] - b, axis=1).max())
    dec.max_heavy_displacement_nm = round(disp, 5)
    dec.rotation = [[float(x) for x in row] for row in R]
    dec.reference_centroid_nm = [float(x) for x in ca]
    dec.pose_centroid_nm = [float(x) for x in cb]
    if fit > policy.fit_threshold_nm or disp > policy.rigid_placement_tolerance_nm:
        dec.decision = "geometry_incompatible"
        dec.reasons.append(f"rigid transfer would leave heavy atoms up to {disp:.3f} nm from the pose (fit RMSD "
                           f"{fit:.3f} nm; tolerance {policy.rigid_placement_tolerance_nm} nm): different "
                           "conformer — a decision is required (S3 performs rigid transfer only)")
        return dec, None
    dec.decision = "rigid_transfer"
    dec.reasons.append(f"rigid transfer: translation {dec.translation_nm} nm, rotation {dec.rotation_angle_deg} deg, "
                       f"fit RMSD {fit:.4f} nm; all atoms moved by the same (R, t)")
    return dec, placed


def _residue_at(view, start0: int, end0: int):
    for r in view.residues():
        if r.start == start0 and r.end == end0:
            return r
    return None


def place_ligand(system_gro: Path, parameterized_gro: Path, parameterized_itp: Path, mapping: LigandMapping,
                 output_gro: Path, *, policy: Optional[PoseTransferPolicy] = None,
                 velocity_policy: Literal["reject", "drop_all"] = "reject", overwrite: bool = False,
                 reuse: bool = False, execute: bool = True, provenance_path: Optional[Path] = None,
                 reference_atomtypes: Optional[dict] = None) -> PlaceLigandResult:
    """Replace the coordinate-only pose residue by the parameterized ligand, in place.

    ``reference_atomtypes``: atomtypes of the system supplying the masses (hence the elements) of
    atoms whose types the ligand topology itself does not define; its own definitions and explicit
    ``[ atoms ]`` masses win, as in the assembled topology."""
    system_gro, parameterized_gro, parameterized_itp = Path(system_gro), Path(parameterized_gro), Path(parameterized_itp)
    output_gro = Path(output_gro)
    prov = Path(provenance_path) if provenance_path else default_provenance_path(output_gro)
    policy = policy or PoseTransferPolicy()
    req = {"mapping": mapping.model_dump(mode="json"), "policy": policy.model_dump(mode="json"),
           "velocity_policy": velocity_policy}
    res = PlaceLigandResult(status=OpStatus.PRECONDITION_FAILED, request=req, simforge_version=simforge_version(),
                            mapping_method=mapping.method, mapping_confidence=mapping.confidence,
                            velocity_policy=velocity_policy, resnum=mapping.pose_resnum,
                            staged_files={STAGED_OUT: "system coordinates with the ligand replaced in place"})
    inputs = {"system_coordinates": system_gro, "parameterized_geometry": parameterized_gro,
              "parameterized_topology": parameterized_itp}
    outputs = {"output_coordinates": output_gro}
    V = res.preconditions
    for role, p in inputs.items():
        if not p.is_file():
            V.append(Violation(field=role, message=f"not found: {p}"))
    if V:
        return res

    # ── molecule definition + parameterized geometry ───────────────────
    topo = parse_topology(parameterized_itp)
    mt = topo.moleculetype(mapping.moleculetype)
    if mt is None:
        V.append(Violation(field="parameterized_topology", message=f"moleculetype {mapping.moleculetype!r} not defined"))
        return res
    pgeo = read_gro(parameterized_gro)
    names = [a.name for a in mt.atoms]
    lig_resname = mt.atoms[0].resname
    types = {**(reference_atomtypes or {}), **topo.atomtypes}
    elements = [element_from_mass(atom_mass(a, types)) for a in mt.atoms]
    if any(atom_mass(a, topo.atomtypes) is None for a in mt.atoms):     # provenance / reuse identity
        req["reference_masses"] = {a.atype: atom_mass(a, types) for a in mt.atoms if atom_mass(a, topo.atomtypes) is None}
        res.request = req
    n_h = sum(1 for e in elements if e == "H")
    if [n[:5] for n in pgeo.atomname] != [n[:5] for n in names]:
        V.append(Violation(field="parameterized_geometry", message="atom sequence of the parameterized geometry "
                           "does not match the moleculetype"))
        return res
    system = read_gro(system_gro)
    res.system_atoms_before = system.n_atoms

    # ── B: already replaced -> NOT_REQUIRED (no writes) ────────────────
    for r in system.residues():
        if r.resnum == mapping.pose_resnum and r.resname == lig_resname[:5] and r.end - r.start == mt.n_atoms \
                and [a[:5] for a in system.atomname[r.start:r.end]] == [n[:5] for n in names]:
            res.status = OpStatus.NOT_REQUIRED
            res.resname_before = res.resname_after = r.resname
            res.ligand_atoms_before = res.ligand_atoms_after = mt.n_atoms
            res.warnings.append(f"residue {r.resnum} already is {lig_resname} with the parameterized atom sequence")
            return res

    unresolved = sorted({a.atype for a in mt.atoms if atom_mass(a, types) is None})
    if unresolved:
        V.append(Violation(field="parameterized_topology", message=f"mass unresolved for atom type(s) {unresolved[:6]}: "
                           "not in [ atoms ], the topology's [ atomtypes ] or the system's atomtypes"))
        return res
    bad = stretched_bonds(elements, mt.bonds, pgeo.coords)
    if bad:
        i, j, d = bad[0]
        V.append(Violation(field="parameterized_geometry", message=f"{len(bad)} bond(s) of {mt.name} do not exist in "
                           f"{parameterized_gro.name} (e.g. {names[i]}-{names[j]} {d} nm): not a geometry of this "
                           "topology"))
        return res
    for msg in stale_bindings(mapping, pose=system_gro, topology=parameterized_itp, geometry=parameterized_gro):
        V.append(Violation(field="mapping", message=msg))
    if not confidence_ok(mapping):
        V.append(Violation(field="mapping", message=f"mapping confidence {mapping.confidence} below HIGH and no "
                           "resolved decision"))
    start0, end0 = mapping.pose_atom_range[0] - 1, mapping.pose_atom_range[1]
    target = _residue_at(system, start0, end0)
    if target is None or target.resname != mapping.pose_resname or target.resnum != mapping.pose_resnum:
        V.append(Violation(field="mapping", message="the mapped atom range is not the pose residue "
                           f"{mapping.pose_resname} {mapping.pose_resnum}"))
    gtext = read_gro_text(system_gro.read_text())
    if has_velocities(gtext) and velocity_policy == "reject":
        V.append(Violation(field="system_coordinates", message="the system carries velocities (a dynamical state); "
                           "replacing a ligand would leave new atoms without velocities — rejected "
                           "(velocity_policy='drop_all' removes them from every atom, explicitly)"))
    if V:
        return res
    res.resname_before, res.ligand_atoms_before = target.resname, target.end - target.start
    pose_names = system.atomname[start0:end0]
    pose_elements = [e if e else element_from_name(n)
                     for e, n in zip(system.elements[start0:end0], pose_names)]
    dec, placed = compute_pose_transfer(mapping.reference_to_pose, pgeo.coords, elements,
                                        system.coords[start0:end0], pose_elements, policy)
    res.transfer = dec
    if placed is None:
        V.append(Violation(field="pose_transfer", message=f"{dec.decision}: {'; '.join(dec.reasons)}"))
        return res
    if not execute:
        res.status = OpStatus.RENDERED
        return res
    if reuse:
        doc, why = try_reuse("place_ligand", res.request, inputs, outputs, prov, None)
        if doc is not None:
            return result_from_sidecar(PlaceLigandResult, doc, prov)
        res.warnings.append(f"reuse not possible: {why}")
    V.extend(target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite))
    if V:
        return res
    res.inputs = [fingerprint(r, p) for r, p in inputs.items()]

    # ── transform in staging ────────────────────────────────────────────
    st = Staging(output_gro.parent, "place_ligand")
    res.staging_dir = str(st.path)
    if has_velocities(gtext):
        gtext = strip_velocities(gtext)
        res.warnings.append("velocity_policy='drop_all': velocities removed from every atom")
    try:
        new = splice_residue(gtext, start0, end0, resnum=mapping.pose_resnum, resname=lig_resname,
                             atom_names=names, coords=placed)
    except GroSpliceError as exc:
        res.status = OpStatus.FAILED
        res.warnings.append(f"splice failed: {exc}")
        return res
    st.write(STAGED_OUT, write_gro_text(new))

    # ── blocking postconditions ─────────────────────────────────────────
    out = read_gro(st.path / STAGED_OUT)
    n_new = mt.n_atoms
    res.system_atoms_after, res.ligand_atoms_after = out.n_atoms, n_new
    res.resname_after, res.hydrogens_transferred = lig_resname, n_h
    lig = _residue_at(out, start0, start0 + n_new)
    C = res.checks.append
    C(Check(name="atom_count_accounting", passed=out.n_atoms == system.n_atoms - (end0 - start0) + n_new,
            values={"before": system.n_atoms, "after": out.n_atoms, "removed": end0 - start0, "inserted": n_new}))
    C(Check(name="ligand_matches_moleculetype", passed=lig is not None and
            [a[:5] for a in out.atomname[start0:start0 + n_new]] == [n[:5] for n in names]
            and lig.resname == lig_resname[:5] and lig.resnum == mapping.pose_resnum,
            detail=f"{n_new} atoms in {mt.name} order, residue {mapping.pose_resnum} {lig_resname}"))
    C(Check(name="hydrogen_count", passed=n_h == sum(1 for e in elements if e == "H")
            and n_new - len(mapping.reference_to_pose) == n_h,
            values={"hydrogens": n_h, "heavy_mapped": len(mapping.reference_to_pose)}))
    up_ok = gtext.atom_lines[:start0] == new.atom_lines[:start0]
    down_old, down_new = gtext.atom_lines[end0:], new.atom_lines[start0 + n_new:]
    down_ok = len(down_old) == len(down_new) and all(o[:15] == n_[:15] and o[20:] == n_[20:]
                                                     for o, n_ in zip(down_old, down_new))
    C(Check(name="unaffected_atoms_identical", passed=up_ok and down_ok,
            detail="lines before/after the ligand byte-identical except the renumbered atom serial"))
    C(Check(name="box_unchanged", passed=new.box_line == gtext.box_line))
    placed_heavy = out.coords[start0:start0 + n_new][sorted(mapping.reference_to_pose)]
    target_heavy = system.coords[start0:end0][[mapping.reference_to_pose[i] for i in sorted(mapping.reference_to_pose)]]
    disp = float(np.linalg.norm(placed_heavy - target_heavy, axis=1).max())
    C(Check(name="heavy_atoms_on_target_pose", passed=disp <= policy.rigid_placement_tolerance_nm + 0.0011,
            values={"max_displacement_nm": round(disp, 5)}))
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res
    return commit(res, st, {STAGED_OUT: ("output_coordinates", output_gro)}, prov)
