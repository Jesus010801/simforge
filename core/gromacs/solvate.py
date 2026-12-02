"""``solvate`` — add solvent with placement geometry kept separate from water physics.

``request.water_coordinates`` (e.g. ``spc216.gro``) only provides *positions*.
The interactions come from the topology's water moleculetype (e.g. a 3-site
TIP3P in a membrane force field).  Compatibility is checked structurally —
atoms per molecule, atom names/order, residue name used for the
``[ molecules ]`` entry — and no water model is inferred from a file name.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np

from core.gromacs import checks as C
from core.gromacs.commands import IN_GRO, OUT_GRO, TOPOL, solvate_args
from core.gromacs.models import Check, GmxInvocation, OpStatus, SolvateRequest, SolvateResult, Violation
from core.gromacs.runner import gmx_available, gmx_version
from core.gromacs.staging import (
    Staging, commit, default_provenance_path, fingerprint, result_from_sidecar, run_staged, target_violations,
    try_reuse,
)
from core.provenance import gromacs_data_prefix, simforge_version

TEMPLATE_STAGED = "water_template.gro"


def _resolve_template(name: str) -> tuple[Optional[Path], str]:
    """(file to inspect, argv value).  A path is staged; a library name is passed through."""
    p = Path(name)
    if p.is_file():
        return p, TEMPLATE_STAGED
    data = gromacs_data_prefix()
    if data is not None and (Path(data) / name).is_file():
        return Path(data) / name, name
    return None, name


def _relative_include_violations(top_in, topology_in: Path, topology_out: Path) -> list[Violation]:
    out = []
    data = gromacs_data_prefix()
    for inc in top_in.includes:
        if Path(inc["from"]) != topology_in.resolve() or Path(inc["spec"]).is_absolute():
            continue
        if not (topology_out.parent / inc["spec"]).is_file() and not (data and (Path(data) / inc["spec"]).is_file()):
            out.append(Violation(field="topology_out", message=f'#include "{inc["spec"]}" would not resolve '
                                 f"from {topology_out.parent} (keep topology_out next to its includes)"))
    return out


def solvate(input_gro: Path, topology_in: Path, output_gro: Path, topology_out: Path,
            request: SolvateRequest, *, overwrite: bool = False, reuse: bool = False,
            execute: bool = True, gmx: str = "gmx", provenance_path: Optional[Path] = None) -> SolvateResult:
    input_gro, topology_in = Path(input_gro), Path(topology_in)
    output_gro, topology_out = Path(output_gro), Path(topology_out)
    prov = Path(provenance_path) if provenance_path else default_provenance_path(output_gro)
    template_file, template_arg = _resolve_template(request.water_coordinates)
    args = solvate_args(template_arg)
    res = SolvateResult(status=OpStatus.PRECONDITION_FAILED, request=request.model_dump(mode="json"),
                        invocations=[GmxInvocation(argv=[gmx, *args])], water_template=request.water_coordinates,
                        staged_files={IN_GRO: "input coordinates (copy)", TOPOL: "topology (copy; updated by gmx)",
                                      OUT_GRO: "solvated coordinates"},
                        simforge_version=simforge_version())
    if template_arg == TEMPLATE_STAGED:
        res.staged_files[TEMPLATE_STAGED] = "water placement template (copy)"
    inputs = {"input_coordinates": input_gro, "input_topology": topology_in}
    if template_file is not None:
        inputs["water_template"] = template_file
    outputs = {"output_coordinates": output_gro, "output_topology": topology_out}
    V = res.preconditions

    # ── preconditions ───────────────────────────────────────────────────
    for role, p in (("input_coordinates", input_gro), ("input_topology", topology_in)):
        if not p.is_file():
            V.append(Violation(field=role, message=f"not found: {p}"))
    if template_file is None:
        V.append(Violation(field="water_coordinates", message=f"placement template {request.water_coordinates!r} "
                           "is neither a file nor in the GROMACS library"))
    if V:
        return res
    view = C.read(input_gro)
    top = C.load_topology(topology_in, topology_in.parent)
    res.n_atoms_in = view.n_atoms
    if view.box_lengths() is None or (view.box_lengths() <= 0).any():
        V.append(Violation(field="input_coordinates", message="no valid simulation box; run set_box first"))
    chk, _ = C.alignment_check("input_topology_consistent", top, view)
    if not chk.passed:
        V.append(Violation(field="input_topology", message=f"topology does not reproduce the input coordinates "
                           f"({chk.detail}); solvent accounting would be meaningless"))
    waters = C.water_moleculetypes(top)
    if request.water_moleculetype:
        mt = top.moleculetype(request.water_moleculetype)
        if mt is None:
            V.append(Violation(field="water_moleculetype", message=f"{request.water_moleculetype!r} is not defined "
                               "in the topology (is the water model #included?)"))
        elif mt not in waters:
            V.append(Violation(field="water_moleculetype", message=f"{mt.name!r} is not a water moleculetype"))
    else:
        mt = waters[0] if len(waters) == 1 else None
        if not waters:
            V.append(Violation(field="water_moleculetype", message="the topology includes no water moleculetype"))
        elif len(waters) > 1:
            V.append(Violation(field="water_moleculetype", message=f"several water moleculetypes "
                               f"{[w.name for w in waters]}; name one explicitly"))
    tpl = C.read(template_file)
    tres = tpl.residues()
    apw = (tres[0].end - tres[0].start) if tres else 0
    t_names = tpl.atomname[:apw]
    if not tres or any((r.end - r.start) != apw or tpl.atomname[r.start:r.end] != t_names
                       or r.resname != tres[0].resname for r in tres):
        V.append(Violation(field="water_coordinates", message="placement template is not a uniform set of "
                           "identical solvent residues"))
    if mt is not None and tres:
        res.water_moleculetype, res.atoms_per_water = mt.name, apw
        if mt.n_atoms != apw:
            V.append(Violation(field="water_coordinates", message=f"template has {apw} atoms per molecule but "
                               f"moleculetype {mt.name} has {mt.n_atoms} (e.g. a 4-site model with a 3-site template)"))
        elif [a.name[:5] for a in mt.atoms] != [n[:5] for n in t_names]:
            V.append(Violation(field="water_coordinates", message=f"template atom order {t_names} does not match "
                               f"moleculetype {mt.name} atoms {[a.name for a in mt.atoms]}"))
        if tres[0].resname != mt.name:
            V.append(Violation(field="water_coordinates", message=f"gmx solvate records the template residue name "
                               f"{tres[0].resname!r} in [ molecules ], which is not the moleculetype {mt.name!r}"))
    V.extend(_relative_include_violations(top, topology_in, topology_out))
    if not execute:
        res.status = OpStatus.RENDERED if not V else OpStatus.PRECONDITION_FAILED
        return res
    if reuse:
        doc, why = try_reuse("solvate", res.request, inputs, outputs, prov, gmx_version(gmx))
        if doc is not None:
            return result_from_sidecar(SolvateResult, doc, prov)
        res.warnings.append(f"reuse not possible: {why}")
    V.extend(target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite))
    if V:
        return res
    if not gmx_available(gmx):
        res.status = OpStatus.TOOL_UNAVAILABLE
        res.warnings.append(f"GROMACS binary '{gmx}' not found")
        return res
    res.inputs = [fingerprint(r, p) for r, p in inputs.items()]
    before_count = C.molecules_count(top, mt.name)
    res.topology_water_before = before_count
    if C.membrane_normal_axis(view) is not None:
        res.warnings.append("membrane system: gmx solvate also fills the bilayer core; core-water cleanup is a "
                            "separate operation (not performed here)")

    # ── execute ─────────────────────────────────────────────────────────
    st = Staging(output_gro.parent, "solvate")
    st.stage(input_gro, IN_GRO)
    st.stage(topology_in, TOPOL)
    if template_arg == TEMPLATE_STAGED:
        st.stage(template_file, TEMPLATE_STAGED)
    r, inv = run_staged(args, st, gmx=gmx)
    res.invocations, res.gromacs_version, res.staging_dir = [inv], inv.gmx_version, str(st.path)
    if not r.ok:
        res.status = OpStatus.FAILED
        res.warnings.append(f"gmx solvate failed: {inv.error_summary}")
        return res

    # ── postconditions ──────────────────────────────────────────────────
    out_path = st.path / OUT_GRO
    res.checks.append(Check(name="output_exists", passed=out_path.is_file()))
    if out_path.is_file():
        after = C.read(out_path)
        res.n_atoms_out = after.n_atoms
        n_in = view.n_atoms
        kept = after.n_atoms >= n_in and C.same_identity(view, after, n_in) and bool(
            np.abs(after.coords[:n_in] - view.coords).max(initial=0.0) <= C.GRO_POSITION_TOL_NM)
        res.checks.append(Check(name="input_atoms_preserved", passed=kept,
                                detail="first N atoms keep identity and position"))
        added = after.n_atoms - n_in
        whole = apw > 0 and added % apw == 0
        n_w = added // apw if whole else 0
        res.waters_added = n_w
        res.checks.append(Check(name="solvent_added", passed=whole and n_w > 0,
                                values={"atoms_added": added, "atoms_per_water": apw, "waters_added": n_w}))
        new_res = [r_ for r_ in after.residues() if r_.start >= n_in]
        ident = all(r_.resname == tres[0].resname and after.atomname[r_.start:r_.end] == t_names for r_ in new_res)
        res.checks.append(Check(name="added_solvent_identity", passed=ident and len(new_res) == n_w,
                                detail=f"every added residue is {tres[0].resname} {t_names}"))
        top_out = C.load_topology(st.path / TOPOL, topology_in.parent)
        after_count = C.molecules_count(top_out, mt.name)
        res.topology_water_after = after_count
        res.checks.append(Check(name="topology_solvent_count", passed=after_count == before_count + n_w,
                                values={"before": before_count, "after": after_count, "added": n_w}))
        chk, _ = C.alignment_check("topology_coordinates_consistent", top_out, after)
        res.checks.append(chk)
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res

    return commit(res, st, {OUT_GRO: ("output_coordinates", output_gro),
                            TOPOL: ("output_topology", topology_out)}, prov)
