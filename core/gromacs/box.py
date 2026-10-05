"""``set_box`` — explicit simulation-box change with a rigid-geometry guarantee.

Distinct concepts, kept distinct:

* change box vectors    — always (that is the operation)
* translate coordinates — the explicit ``recenter`` policy (``BoxRequest.placement``),
  computed here and applied with ``-noc -translate t``; GROMACS' implicit
  centring under ``-box`` is never relied on (it would also silently ignore
  ``-translate``).  Distance mode is the only centring mode (explicit ``-c``).
* center system         — ``geometric``: the centroid goes to the new box centre
* rotate system         — never (``-princ`` is not supported)

Postconditions: relative molecular geometry unchanged (output - input is one
translation, to GRO precision), that translation equals the requested one,
atom order/identity and velocities unchanged.  A box that already has the
requested vectors and needs no translation is NOT_REQUIRED (no writes).
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

import numpy as np

from core.gromacs import checks as C
from core.gromacs.commands import IN_GRO, OUT_GRO, editconf_args
from core.gromacs.models import BoxRequest, Check, GmxInvocation, OpStatus, SetBoxResult, Violation
from core.gromacs.runner import gmx_available, gmx_version
from core.gromacs.staging import (
    Staging, commit, default_provenance_path, fingerprint, result_from_sidecar, run_staged, target_violations,
    try_reuse,
)
from core.provenance import simforge_version


def set_box(input_gro: Path, output_gro: Path, request: BoxRequest, *, overwrite: bool = False,
            reuse: bool = False, execute: bool = True, gmx: str = "gmx",
            provenance_path: Optional[Path] = None) -> SetBoxResult:
    input_gro, output_gro = Path(input_gro), Path(output_gro)
    prov = Path(provenance_path) if provenance_path else default_provenance_path(output_gro)
    res = SetBoxResult(status=OpStatus.PRECONDITION_FAILED, request=request.model_dump(mode="json"),
                       recenter=request.placement,
                       staged_files={IN_GRO: "input coordinates (copy)", OUT_GRO: "boxed coordinates"},
                       simforge_version=simforge_version())
    inputs = {"input_coordinates": input_gro}
    outputs = {"output_coordinates": output_gro}

    # ── preconditions (read-only) ───────────────────────────────────────
    if not input_gro.is_file():
        res.preconditions.append(Violation(field="input_coordinates", message=f"not found: {input_gro}"))
        return res
    try:
        before = C.read(input_gro)
    except ValueError as exc:
        res.preconditions.append(Violation(field="input_coordinates", message=f"unreadable GRO: {exc}"))
        return res
    res.atom_count = before.n_atoms
    res.box_before_nm = list(before.box or [])
    L_old = C.box_lengths(before)
    t = np.zeros(3)
    if request.mode == "vectors":
        if before.box and len(before.box) == 9 and any(abs(x) > 1e-6 for x in before.box[3:]):
            res.preconditions.append(Violation(field="input_coordinates", message="triclinic input cell: vector "
                                               "mode writes a rectangular box and would distort the lattice"))
        L_new = np.array(request.vectors_nm, float)
        if request.placement == "geometric":
            t = L_new / 2 - before.coords.mean(axis=0)
        elif request.placement == "preserve_box_center":
            if L_old is None:
                res.preconditions.append(Violation(field="recenter", message="preserve_box_center needs an input box"))
            else:
                changed = np.abs(L_new - L_old) > C.BOX_TOL_NM
                t = np.where(changed, (L_new - L_old) / 2, 0.0)
    res.requested_translation_nm = [round(float(x), 6) for x in t]
    args = editconf_args(request, t)
    res.invocations = [GmxInvocation(argv=[gmx, *args])]
    axis = C.membrane_normal_axis(before)
    if axis is not None:
        res.membrane_normal_axis = "xyz"[axis]
        if request.membrane_policy == "normal_axis_only":
            if request.mode == "distance":
                res.preconditions.append(Violation(
                    field="request.mode", message="distance mode would resize the lateral dimensions of a "
                    "periodic membrane; give explicit vectors (or membrane_policy='allow_lateral_change')"))
            else:
                L = C.box_lengths(before)
                for a in range(3):
                    if a != axis and (L is None or abs(request.vectors_nm[a] - L[a]) > 1e-3):
                        res.preconditions.append(Violation(
                            field="request.vectors_nm", message=f"membrane lateral axis {'xyz'[a]} would change "
                            f"({None if L is None else round(float(L[a]), 5)} -> {request.vectors_nm[a]}); only the "
                            f"normal axis {'xyz'[axis]} may change under membrane_policy='normal_axis_only'"))
    if request.mode == "vectors" and not res.preconditions and L_old is not None \
            and np.all(np.abs(np.array(request.vectors_nm) - L_old) <= C.BOX_TOL_NM) \
            and float(np.abs(t).max()) <= 5e-4:
        res.status = OpStatus.NOT_REQUIRED          # already the requested box and placement: no writes
        res.box_after_nm = res.box_before_nm
        res.warnings.append("the input already has the requested box vectors; no translation is required")
        return res
    if not execute:
        res.status = OpStatus.RENDERED if not res.preconditions else OpStatus.PRECONDITION_FAILED
        return res
    if reuse:
        doc, why = try_reuse("set_box", res.request, inputs, outputs, prov, gmx_version(gmx))
        if doc is not None:
            return result_from_sidecar(SetBoxResult, doc, prov)
        res.warnings.append(f"reuse not possible: {why}")
    res.preconditions += target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite)
    if res.preconditions:
        return res
    if not gmx_available(gmx):
        res.status = OpStatus.TOOL_UNAVAILABLE
        res.warnings.append(f"GROMACS binary '{gmx}' not found")
        return res
    res.inputs = [fingerprint("input_coordinates", input_gro)]

    # ── execute in staging ──────────────────────────────────────────────
    st = Staging(output_gro.parent, "set_box")
    st.stage(input_gro, IN_GRO)
    r, inv = run_staged(args, st, gmx=gmx)
    res.invocations = [inv]
    res.gromacs_version = inv.gmx_version
    res.staging_dir = str(st.path)
    if not r.ok:
        res.status = OpStatus.FAILED
        res.warnings.append(f"gmx editconf failed: {inv.error_summary}")
        return res

    # ── postconditions ──────────────────────────────────────────────────
    out_path = st.path / OUT_GRO
    res.checks.append(Check(name="output_exists", passed=out_path.is_file(), detail=OUT_GRO))
    if out_path.is_file():
        after = C.read(out_path)
        res.box_after_nm = list(after.box or [])
        res.checks.append(Check(name="atom_count_unchanged", passed=after.n_atoms == before.n_atoms,
                                values={"before": before.n_atoms, "after": after.n_atoms}))
        if after.n_atoms == before.n_atoms:
            res.checks.append(Check(name="atom_identity_unchanged", passed=C.same_identity(before, after),
                                    detail="residue and atom names, in order"))
            observed, dev = C.rigid_translation(before, after)
            res.translation_nm = [round(float(x), 4) for x in observed]
            res.max_internal_deviation_nm = round(dev, 5)
            res.checks.append(Check(name="relative_geometry_unchanged", passed=dev <= C.GRO_POSITION_TOL_NM,
                                    detail="output - input is one rigid translation (no rotation/deformation)",
                                    values={"max_deviation_nm": dev, "tolerance_nm": C.GRO_POSITION_TOL_NM}))
            if request.mode == "vectors":
                dt = np.abs(np.array(observed) - t)
                res.checks.append(Check(name="translation_matches_request",
                                        passed=bool(dt.max() <= C.GRO_POSITION_TOL_NM),
                                        detail=f"recenter={request.placement}: observed uniform translation == "
                                               "requested translation",
                                        values={"requested_nm": res.requested_translation_nm,
                                                "observed_nm": res.translation_nm}))
                if request.placement == "none":
                    res.checks.append(Check(name="no_translation_requested",
                                            passed=bool(np.abs(observed).max() <= C.GRO_POSITION_TOL_NM),
                                            detail="recenter=none: coordinates must not move",
                                            values={"translation_nm": res.translation_nm}))
            res.checks.append(Check(name="velocities_preserved", passed=_velocities(input_gro) == _velocities(out_path),
                                    detail="velocity columns byte-identical (or absent in both)"))
        if axis is not None and request.membrane_policy == "normal_axis_only" and L_old is not None:
            L_after = C.box_lengths(after)
            lateral = [a for a in range(3) if a != axis]
            res.checks.append(Check(name="box_changed_only_on_permitted_axes",
                                    passed=L_after is not None and all(abs(L_after[a] - L_old[a]) <= C.BOX_TOL_NM
                                                                       for a in lateral),
                                    detail=f"membrane lateral axes {['xyz'[a] for a in lateral]} unchanged"))
        res.checks.append(_box_check(request, before, after))
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res

    return commit(res, st, {OUT_GRO: ("output_coordinates", output_gro)}, prov)


def _velocities(path: Path) -> list[str]:
    lines = Path(path).read_text().splitlines()
    n = int(lines[1].split()[0])
    return [l[44:].rstrip() for l in lines[2:2 + n]]


def _box_check(req: BoxRequest, before, after) -> Check:
    L = C.box_lengths(after)
    if L is None:
        return Check(name="box_matches_request", passed=False, detail="output has no box")
    if req.mode == "vectors":
        off = after.box[3:] if len(after.box) == 9 else []
        ok = bool(np.all(np.abs(L - np.array(req.vectors_nm)) <= C.BOX_TOL_NM)) and all(abs(x) < 1e-6 for x in off)
        return Check(name="box_matches_request", passed=ok,
                     values={"requested_nm": list(req.vectors_nm), "final_nm": [float(x) for x in L],
                             "tolerance_nm": C.BOX_TOL_NM})
    ext = before.coords.max(0) - before.coords.min(0)
    if req.box_type in ("rectangular", "cubic"):
        need = ext + 2 * req.distance_nm - C.GRO_POSITION_TOL_NM
        ok = bool(np.all(L >= need))
        return Check(name="box_matches_request", passed=ok,
                     detail="every box length >= solute extent + 2 x distance",
                     values={"final_nm": [float(x) for x in L], "required_min_nm": [float(x) for x in need]})
    vol = C.box_volume_nm3(after) or 0.0
    return Check(name="box_matches_request", passed=vol > 0, severity="blocking",
                 detail=f"{req.box_type} box written (volume {vol:.3f} nm^3); distance is enforced by GROMACS",
                 values={"box": after.box})

