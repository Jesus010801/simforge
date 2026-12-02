"""``classify_membrane_water`` — read-only membrane-water classification (S4 production).

Production algorithm ``core_exterior/2.0``:

1. **Intrinsic frame** — lattice anchored to the system, not the box origin:
   lateral origin = circular mean of protein heavy atoms (fractional coords),
   normal origin = membrane center (circular mean of leaflet headgroups).
   PBC-reimaging- and translation-invariant by construction; an ill-defined
   circular mean (resultant below ``min_frame_resultant``) is a precondition
   failure, never a silent box-origin fallback.
2. **Continuous quantities**, computed once (no voxels): hard clashes,
   protein clearance, and the membrane-core boundary evaluated with the
   leaflet IDW rule at each water's *own* lateral position.
3. **Voxel accessibility** (core/exterior flood) over K deterministic intrinsic
   sub-voxel phases (``models.PHASE_OFFSETS``).
4. **Unanimity**: same REMOVE action in every phase -> stable_remove; same
   PRESERVE -> stable_preserve; otherwise boundary_sensitive (no majority vote).
   ``hard_clash`` is continuous and therefore never phase-dependent.

Explicit modes: ``MembraneWaterRequest.legacy()`` reproduces the historical
box-origin/voxel-column classifier; ``algorithm="atlas"`` runs the full atlas as
a deep diagnostic with its own (conservative) policy.  Nothing is written.
"""
from __future__ import annotations

import hashlib
import resource
import time
from collections import Counter
from pathlib import Path
from typing import Optional

import numpy as np

from core.membrane_ops.models import (
    CATEGORIES, PHASE_OFFSETS, REMOVE_CATEGORIES, Binding, MembraneGeometryReport, MembraneWaterClassification,
    MembraneWaterRequest, PhaseRun, SensitiveWater, WaterId,
)

_AXES = "xyz"


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _circular_mean(frac: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    z = np.exp(2j*np.pi*frac).mean(axis=0)
    return (np.angle(z)/(2*np.pi)) % 1, np.abs(z)


def _wid(w) -> WaterId:
    return WaterId(index=w.uid, resnum=w.residue_number, atom_range=(min(w.atom_indices)+1, max(w.atom_indices)+1))


def _membrane_params(req: MembraneWaterRequest) -> dict:
    return dict(head_names=tuple(req.headgroup_reference_atoms), k=req.leaflet_k,
                min_weight_distance=req.leaflet_min_weight, support_distance=req.leaflet_support_distance_nm,
                variance_limit=req.leaflet_variance_limit, thickness_range=tuple(req.leaflet_thickness_range_nm),
                max_slope=req.leaflet_max_slope)


def classify_membrane_water(system_gro: Path, topology: Optional[Path] = None,
                            request: Optional[MembraneWaterRequest] = None) -> MembraneWaterClassification:
    t0 = time.time()
    req = request or MembraneWaterRequest()
    system_gro = Path(system_gro)
    out = MembraneWaterClassification(status="precondition_failed", algorithm=req.algorithm,
                                      algorithm_version=req.algorithm_version, request=req.model_dump(mode="json"))
    if not system_gro.is_file():
        out.violations.append(f"coordinates not found: {system_gro}")
        return out
    out.coordinates = Binding(path=str(system_gro.resolve()), sha256=_sha(system_gro))
    if topology is not None:
        out.topology = Binding(path=str(Path(topology).resolve()), sha256=_sha(Path(topology)))

    from validators.membrane_water_v2.periodic import scipy_available
    if not scipy_available():
        out.status = "capability_unavailable"
        out.violations.append("SciPy is required (install the 'spatial' extra: pip install simforge[spatial])")
        return out
    try:
        if req.algorithm == "atlas":
            _classify_atlas(out, system_gro, req)
        else:
            _classify_core_exterior(out, system_gro, req)
    finally:
        out.runtime_s = round(time.time() - t0, 3)
        out.peak_rss_mb = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024, 1)
    if not out.violations:
        out.status = "valid"
    return out


def _load(system_gro: Path, req: MembraneWaterRequest):
    from validators.membrane_water_v2.identity import load_system
    if req.residue_taxonomy == "canonical":
        from analysis.campaign.structure.residue_classes import AMINO_ACIDS, LIPID_RESNAMES
        return load_system(system_gro, lipid_resnames=LIPID_RESNAMES, protein_resnames=AMINO_ACIDS)
    return load_system(system_gro)


def _classify_core_exterior(out: MembraneWaterClassification, system_gro: Path, req: MembraneWaterRequest) -> None:
    from validators.membrane_water_v2.cell import Lattice
    from validators.membrane_water_v2.clearance import ClearanceIndex
    from validators.membrane_water_v2.core_exterior import build_core_exterior, classify_core_points
    from validators.membrane_water_v2.identity import PROTEIN
    from validators.membrane_water_v2.membrane_atlas import leaflet_heights_at, leaflet_references
    from validators.membrane_water_v2.models import ExclusionModel
    from validators.membrane_water_v2.periodic import protein_geometry

    V = out.violations
    system = _load(system_gro, req)
    g = system.geometry
    waters = system.waters
    out.n_input_water = len(waters)
    bad = [w.uid for w in waters if not w.valid]
    if bad:
        V.append(f"{len(bad)} malformed water instance(s) (e.g. index {bad[0]}); repair the input first")
    try:
        g.cell.require_orthogonal()
    except ValueError as exc:
        V.append(f"unsupported cell: {exc}")
    if g.warnings:
        out.warnings.extend(g.warnings)
    if V:
        return
    exclusion = ExclusionModel(probe_radius_nm=req.probe_radius_nm, hard_contact_scale=req.hard_clash_scale,
                               oxygen_radius_nm=req.oxygen_radius_nm, radius_uncertainty_nm=req.radius_uncertainty_nm)
    mparams = _membrane_params(req)
    source, axis, center = leaflet_references(g, tuple(req.headgroup_reference_atoms))
    out.geometry.n_headgroup_references = int(len(source))
    if len(source) < 6:
        V.append(f"insufficient leaflet headgroup references ({len(source)}; atoms {list(req.headgroup_reference_atoms)})")
        return
    shape = np.array(Lattice.create(g.cell, req.grid_spacing_nm).shape)
    out.geometry.grid_shape = shape.tolist()
    out.geometry.normal_axis = _AXES[axis]
    out.geometry.center_fraction = round(center, 6)
    tangents = [a for a in range(3) if a != axis]

    # ── 1. reference frame ────────────────────────────────────────────────
    if req.lattice_anchor == "intrinsic":
        origin = np.zeros(3)
        origin[axis] = center
        prot = g.species == PROTEIN
        resultants = {}
        if prot.any():
            pc, pr = _circular_mean(g.cell.fractional(g.coordinates[prot]) % 1)
            for a in tangents:
                origin[a] = pc[a]
                resultants[f"protein_{_AXES[a]}"] = round(float(pr[a]), 4)
                if pr[a] < req.min_frame_resultant:
                    V.append(f"intrinsic frame undefined: protein circular-mean resultant along {_AXES[a]} is "
                             f"{pr[a]:.3f} < {req.min_frame_resultant}")
        else:
            out.warnings.append("no protein: the lateral anchor is irrelevant (no protein-dependent voxel decisions)")
        _, mr = _circular_mean(source)
        resultants[f"membrane_{_AXES[axis]}"] = round(float(mr[axis]), 4)
        if mr[axis] < req.min_frame_resultant:
            V.append(f"intrinsic frame undefined: membrane-center circular-mean resultant along {_AXES[axis]} is "
                     f"{mr[axis]:.3f} < {req.min_frame_resultant} (bilayer spans about half the box)")
        out.geometry.frame_resultants = resultants
        out.geometry.intrinsic_origin_fraction = [round(float(x), 6) for x in origin]
        if V:
            return
        phases = [tuple(float(x) for x in (0.5 + origin*shape + np.array(off)) % 1)
                  for off in PHASE_OFFSETS[:req.phase_consensus]]
        offsets = list(PHASE_OFFSETS[:req.phase_consensus])
    else:
        phases = [(0.5, 0.5, 0.5)]
        offsets = [(0.0, 0.0, 0.0)]
        out.warnings.append("legacy_box_origin lattice: classification is not translation invariant "
                            "(compatibility mode)")

    # ── 2. continuous quantities (phase independent) ──────────────────────
    pts = np.array([[system.gro.atoms[w.oxygen_index].x, system.gro.atoms[w.oxygen_index].y,
                     system.gro.atoms[w.oxygen_index].z] for w in waters]).reshape(-1, 3)
    _, hard, _ = ClearanceIndex(g).query(pts, exclusion)
    hard_clash = hard < 0
    pg = protein_geometry(g)
    pclear = ClearanceIndex(pg).query(pts, exclusion)[0] if len(pg.coordinates) else np.full(len(pts), np.inf)
    in_core_cont = None
    if req.core_boundary == "continuous":
        L = g.cell.lengths
        f = g.cell.fractional(pts) % 1
        along = ((f[:, axis] - center + .5) % 1 - .5) * L[axis]
        lower, upper = leaflet_heights_at(g, source, axis, center, f[:, tangents] * L[tangents],
                                          k=req.leaflet_k, min_weight_distance=req.leaflet_min_weight)
        in_core_cont = (along > lower + req.core_inset_nm) & (along < upper - req.core_inset_nm)

    # ── 3. voxel accessibility per phase ───────────────────────────────────
    code = {c: i for i, c in enumerate(CATEGORIES)}
    per_phase = []
    for k, (phase, off) in enumerate(zip(phases, offsets)):
        try:
            r = build_core_exterior(g, spacing=req.grid_spacing_nm, phase=phase, exclusion=exclusion,
                                    max_voxels=req.max_voxels, core_inset_nm=req.core_inset_nm,
                                    membrane_params=mparams)
        except ValueError as exc:
            V.append(f"core/exterior geometry unavailable: {exc}")
            return
        if k == 0:
            mem = r.membrane
            sup = float(mem.supported.mean())
            out.geometry.supported_fraction = round(sup, 4)
            if mem.supported.any():
                out.geometry.mean_thickness_nm = round(float((mem.upper - mem.lower)[mem.supported].mean()), 4)
            if 1 - sup > req.max_unsupported_fraction:
                V.append(f"{1 - sup:.1%} of leaflet patches unsupported (limit {req.max_unsupported_fraction:.0%}); "
                         "classification would be uncertain")
                return
            out.warnings.extend(w for w in r.warnings if w not in out.warnings)
        idx = tuple(r.field.lattice.indices(pts).T)
        if in_core_cont is None:                                  # legacy voxel-column boundary
            status, _ = classify_core_points(r, pts, hard_clash, pclear)
            cat = np.array([code[s] for s in status], np.int8)
        else:
            cat = np.where(in_core_cont, code["external_core"], code["outside_core"]).astype(np.int8)
            cat[in_core_cont & r.internal[idx]] = code["protein_internal_core"]
            excluded = (~r.field.nominal_free[idx]) | (pclear <= exclusion.probe_radius_nm)
            cat[in_core_cont & excluded] = code["protein_excluded_core"]
            cat[hard_clash] = code["hard_clash"]
        per_phase.append(cat)
        occ = Counter(int(x) for x in r.labels[idx][cat == code["protein_internal_core"]])
        out.phase_runs.append(PhaseRun(offset=off, phase=phase,
                                       category_counts={c: int((cat == i).sum()) for c, i in code.items()},
                                       internal_components=int(r.component_count),
                                       internal_component_occupancy={str(k_): v for k_, v in sorted(occ.items())}))

    # ── 4. unanimity + final action ────────────────────────────────────────
    C = np.array(per_phase)                                       # (K, n)
    rm_codes = [code[c] for c in REMOVE_CATEGORIES]
    act = np.isin(C, rm_codes)
    stable_rm = act.all(0)
    stable_keep = (~act).all(0)
    sensitive = ~(stable_rm | stable_keep)
    unanimous = (C == C[0]).all(0)
    final_cat = Counter()
    for i in range(C.shape[1]):
        final_cat[CATEGORIES[C[0, i]] if unanimous[i] else "phase_dependent"] += 1
    out.category_counts = {c: final_cat.get(c, 0) for c in (*CATEGORIES, "phase_dependent")}
    out.stability_counts = {"stable_remove": int(stable_rm.sum()), "stable_preserve": int(stable_keep.sum()),
                            "boundary_sensitive": int(sensitive.sum())}
    remove_mask = stable_rm | (sensitive & (req.boundary_policy == "remove"))
    out.action_counts = {"remove": int(remove_mask.sum()), "preserve": int((~remove_mask).sum())}
    out.stable_remove = [int(i) for i in np.flatnonzero(stable_rm)]
    out.stable_preserve = [int(i) for i in np.flatnonzero(stable_keep)]
    out.boundary_sensitive = [SensitiveWater(**_wid(waters[i]).model_dump(),
                                             categories_per_phase=[CATEGORIES[c] for c in C[:, i]])
                              for i in np.flatnonzero(sensitive)]
    out.remove = [_wid(waters[i]) for i in np.flatnonzero(remove_mask)]
    out.preserve_count = int((~remove_mask).sum())
    internal_stable = unanimous & (C[0] == code["protein_internal_core"])
    out.internal_waters = [_wid(waters[i]) for i in np.flatnonzero(internal_stable)]
    # exact accounting
    assert sum(out.stability_counts.values()) == out.n_input_water
    assert sum(out.category_counts.values()) == out.n_input_water
    assert out.action_counts["remove"] + out.action_counts["preserve"] == out.n_input_water


def _classify_atlas(out: MembraneWaterClassification, system_gro: Path, req: MembraneWaterRequest) -> None:
    """Deep diagnostic: full atlas with its own conservative policy (different semantics)."""
    from validators.membrane_water_v2.engine import build_atlas
    from validators.membrane_water_v2.models import ExclusionModel
    from validators.membrane_water_v2.policy import decide
    from validators.membrane_water_v2.water_mapping import map_waters
    exclusion = ExclusionModel(probe_radius_nm=req.probe_radius_nm, hard_contact_scale=req.hard_clash_scale,
                               oxygen_radius_nm=req.oxygen_radius_nm, radius_uncertainty_nm=req.radius_uncertainty_nm)
    try:
        system, atlas = build_atlas(system_gro, spacing=req.grid_spacing_nm, exclusion=exclusion,
                                    max_voxels=req.max_voxels)
    except ValueError as exc:
        out.violations.append(f"atlas unavailable: {exc}")
        return
    maps = map_waters(system, atlas, atlas.exclusion)
    by_uid = {w.uid: w for w in system.waters}
    out.n_input_water = len(system.waters)
    out.warnings.append("atlas diagnostic: categories are atlas regions and actions follow the atlas 'conservative' "
                        "policy — not comparable 1:1 with core_exterior")
    out.warnings.extend(atlas.warnings)
    cats = Counter(m.classification for m in maps)
    out.category_counts = dict(sorted(cats.items()))
    remove = sorted(m.molecule_uid for m in maps if decide(m, "conservative").action == "REMOVE")
    out.stable_remove = remove
    out.stable_preserve = sorted(set(by_uid) - set(remove))
    out.stability_counts = {"stable_remove": len(remove), "stable_preserve": len(out.stable_preserve),
                            "boundary_sensitive": 0}
    out.action_counts = {"remove": len(remove), "preserve": out.n_input_water - len(remove)}
    out.remove = [_wid(by_uid[u]) for u in remove]
    out.preserve_count = out.n_input_water - len(remove)
