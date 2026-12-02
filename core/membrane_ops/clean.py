"""``clean_membrane_water`` — transactional removal of classified waters (S4).

    immutable inputs -> classify (or verify a supplied, input-bound classification)
    -> staging: delete whole water records (every other line byte-identical,
       velocities of retained atoms kept, serial gaps left as valid GRO)
    -> sync the water [ molecules ] count with validators.topology_sync
    -> blocking validation -> promote GRO + TOP + provenance as one unit

Nothing removable -> NOT_REQUIRED (ok, unchanged, zero writes).  A failed,
uncertain or stale classification never mutates anything.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

from core.assembly.adapters.structure import read_gro
from core.assembly.adapters.topology import parse_topology
from core.assembly.classify import moleculetype_kind
from core.assembly.topology_alignment import align_declared
from core.membrane_ops.classify import _sha, classify_membrane_water
from core.membrane_ops.models import (
    MembraneWaterClassification, MembraneWaterCleanupResult, MembraneWaterRequest,
)
from core.provenance import gromacs_data_prefix, simforge_version
from core.transaction.files import (
    Staging, commit, default_provenance_path, fingerprint, result_from_sidecar, target_violations, try_reuse,
)
from core.transaction.models import Check, OpStatus, Violation
from utils.gro_text import delete_atom_lines, has_velocities, read_gro_text, write_gro_text

STAGED_GRO = "output.gro"
STAGED_TOP = "topol.top"


def _topology(top: Path, include_root: Path):
    """Parse ``top`` resolving relative includes from the *original* topology directory
    (a staged copy lives elsewhere)."""
    from core.assembly.adapters.topology import clear_cache
    clear_cache()
    return parse_topology(top, project_root=include_root, data_dir=gromacs_data_prefix())


def clean_membrane_water(system_gro: Path, topology_in: Path, output_gro: Path, topology_out: Path,
                         request: Optional[MembraneWaterRequest] = None, *,
                         classification: Optional[MembraneWaterClassification] = None, overwrite: bool = False,
                         reuse: bool = False, execute: bool = True,
                         provenance_path: Optional[Path] = None) -> MembraneWaterCleanupResult:
    req = request or MembraneWaterRequest()
    system_gro, topology_in = Path(system_gro), Path(topology_in)
    output_gro, topology_out = Path(output_gro), Path(topology_out)
    prov = Path(provenance_path) if provenance_path else default_provenance_path(output_gro)
    res = MembraneWaterCleanupResult(status=OpStatus.PRECONDITION_FAILED, request=req.model_dump(mode="json"),
                                     algorithm=req.algorithm, algorithm_version=req.algorithm_version,
                                     simforge_version=simforge_version(),
                                     staged_files={STAGED_GRO: "coordinates without the removed waters",
                                                   STAGED_TOP: "topology with the water count synchronized"})
    inputs = {"input_coordinates": system_gro, "input_topology": topology_in}
    outputs = {"output_coordinates": output_gro, "output_topology": topology_out}
    V = res.preconditions
    for role, p in inputs.items():
        if not p.is_file():
            V.append(Violation(field=role, message=f"not found: {p}"))
    if V:
        return res

    # ── classification: supplied (must be bound to these inputs) or computed ─
    if classification is not None:
        stale = []
        if classification.coordinates is None or classification.coordinates.sha256 != _sha(system_gro):
            stale.append("coordinates changed since classification")
        if classification.topology is not None and classification.topology.sha256 != _sha(topology_in):
            stale.append("topology changed since classification")
        if classification.request != req.model_dump(mode="json"):
            stale.append("classification was computed with a different request")
        for msg in stale:
            V.append(Violation(field="classification", message=f"stale classification: {msg}"))
        if V:
            return res
        cls = classification
    else:
        cls = classify_membrane_water(system_gro, topology_in, req)
    res.classification_runtime_s = cls.runtime_s
    res.classification_summary = {"status": cls.status, "category_counts": cls.category_counts,
                                  "stability_counts": cls.stability_counts, "action_counts": cls.action_counts,
                                  "geometry": cls.geometry.model_dump(), "warnings": cls.warnings,
                                  "boundary_policy": req.boundary_policy}
    if cls.status == "capability_unavailable":
        res.status = OpStatus.TOOL_UNAVAILABLE
        res.warnings.extend(cls.violations)
        return res
    if not cls.ok:
        V.extend(Violation(field="classification", message=m) for m in cls.violations)
        return res
    res.n_input_water = cls.n_input_water
    res.removed = list(cls.remove)
    res.n_removed = len(cls.remove)
    res.n_preserved = cls.n_input_water - res.n_removed
    removed_set = {w.index for w in cls.remove}
    res.preserved_internal = [w for w in cls.internal_waters if w.index not in removed_set]
    res.boundary_sensitive_preserved = sum(1 for s in cls.boundary_sensitive if s.index not in removed_set)

    # ── topology: semantic water block, consistent with the coordinates ─────
    top = _topology(topology_in, topology_in.parent)
    view = read_gro(system_gro)
    al = align_declared(top, view)
    if not al.consistent:
        V.append(Violation(field="input_topology", message=f"topology does not reproduce the coordinates "
                           f"({al.status}: {al.detail})"))
        return res
    water_blocks = [b for b in al.blocks if top.moleculetype(b.moleculetype) is not None
                    and moleculetype_kind(top.moleculetype(b.moleculetype)) == "water"]
    names = {b.moleculetype for b in water_blocks}
    if len(names) != 1 or [n for n, _ in top.molecules].count(next(iter(names), "")) != 1:
        V.append(Violation(field="input_topology", message=f"expected exactly one water [ molecules ] entry; found "
                           f"{sorted(names)} in {len(water_blocks)} block(s)"))
        return res
    wb = water_blocks[0]
    res.water_moleculetype = wb.moleculetype
    res.topology_water_before = wb.matched_count
    if wb.matched_count != cls.n_input_water:
        V.append(Violation(field="classification", message=f"{cls.n_input_water} classified waters but the topology "
                           f"water block holds {wb.matched_count}"))
        return res
    apw = wb.atoms_per_molecule
    gtext = read_gro_text(system_gro.read_text())
    res.velocities_present = has_velocities(gtext)
    drop = []
    for w in cls.remove:
        a, b = w.atom_range
        if not (wb.start < a <= b <= wb.end) or (b - a + 1) != apw:
            V.append(Violation(field="classification", message=f"water {w.index} atoms {w.atom_range} are not a "
                               f"complete {wb.moleculetype} molecule of the topology water block"))
            return res
        drop.extend(range(a - 1, b))

    # ── idempotency ─────────────────────────────────────────────────────────
    if not removed_set:
        res.status = OpStatus.NOT_REQUIRED
        res.n_output_water = cls.n_input_water
        res.topology_water_after = res.topology_water_before
        res.warnings.append("no removable membrane-core water: nothing to do")
        return res
    if not execute:
        res.status = OpStatus.RENDERED
        return res
    if reuse:
        doc, why = try_reuse("clean_membrane_water", res.request, inputs, outputs, prov, None)
        if doc is not None:
            return result_from_sidecar(MembraneWaterCleanupResult, doc, prov)
        res.warnings.append(f"reuse not possible: {why}")
    V.extend(target_violations({**outputs, "provenance": prov}, inputs, overwrite=overwrite))
    if V:
        return res
    res.inputs = [fingerprint(r, p) for r, p in inputs.items()]

    # ── mutate in staging ───────────────────────────────────────────────────
    from validators.topology_sync import sync_topology_molecule_count
    st = Staging(output_gro.parent, "clean_water")
    res.staging_dir = str(st.path)
    out_text = delete_atom_lines(gtext, drop)
    st.write(STAGED_GRO, write_gro_text(out_text))
    st.stage(topology_in, STAGED_TOP)
    sync = sync_topology_molecule_count(st.path / STAGED_GRO, st.path / STAGED_TOP, wb.moleculetype,
                                        report_path=st.path / "topology_sync_report.json",
                                        molecule_count_override=res.n_preserved)

    # ── blocking validation ─────────────────────────────────────────────────
    C = res.checks.append
    drop_set = set(drop)
    kept_idx = [i for i in range(gtext.n_atoms) if i not in drop_set]
    C(Check(name="retained_lines_byte_identical",
            passed=out_text.atom_lines == [gtext.atom_lines[i] for i in kept_idx]
            and out_text.box_line == gtext.box_line and out_text.title == gtext.title,
            detail="every non-removed atom record, title and box unchanged"))
    after = read_gro(st.path / STAGED_GRO)
    top_out = _topology(st.path / STAGED_TOP, topology_in.parent)
    al2 = align_declared(top_out, after)
    out_wb = [b for b in al2.blocks if b.moleculetype == wb.moleculetype]
    res.topology_water_after = [c for n, c in top_out.molecules if n == wb.moleculetype][0] \
        if wb.moleculetype in [n for n, _ in top_out.molecules] else None
    res.n_output_water = out_wb[0].matched_count if out_wb else 0
    C(Check(name="water_accounting", passed=res.n_input_water == res.n_removed + res.n_preserved
            and res.n_output_water == res.n_preserved and len(removed_set) == res.n_removed,
            values={"input": res.n_input_water, "removed": res.n_removed, "preserved": res.n_preserved,
                    "output": res.n_output_water}))
    C(Check(name="topology_water_count", passed=bool(sync.get("synchronized"))
            and res.topology_water_after == res.topology_water_before - res.n_removed,
            values={"before": res.topology_water_before, "after": res.topology_water_after}))
    others_before = [(n, c) for n, c in top.molecules if n != wb.moleculetype]
    others_after = [(n, c) for n, c in top_out.molecules if n != wb.moleculetype]
    C(Check(name="other_molecules_unchanged", passed=others_before == others_after))
    C(Check(name="topology_coordinates_consistent", passed=al2.consistent, detail=f"{al2.status}: {al2.detail}"))
    C(Check(name="atom_count_accounting", passed=after.n_atoms == view.n_atoms - res.n_removed * apw,
            values={"before": view.n_atoms, "after": after.n_atoms}))
    if res.velocities_present:
        C(Check(name="velocities_retained", passed=has_velocities(out_text)))
    if not all(c.passed for c in res.checks if c.severity == "blocking"):
        res.status = OpStatus.FAILED
        return res
    return commit(res, st, {STAGED_GRO: ("output_coordinates", output_gro),
                            STAGED_TOP: ("output_topology", topology_out)}, prov)
