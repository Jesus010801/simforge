"""Binary membrane-core reachability (core/exterior), independent of cleanup policy.

Production geometry primitive of the S4 membrane-water classifier
(``core.membrane_ops``).  Only protein excluded volume blocks flood
propagation.  Internal component IDs are derived after the exterior mask and
are never a preservation criterion.  Generic periodic primitives live in
``periodic.py`` (no dependency on experimental modules or scripts).
"""
from dataclasses import dataclass

import numpy as np

from .clearance import build_field, ClearanceIndex
from .membrane_atlas import CORE_INSET_NM, build_membrane, membrane_fields
from .models import ExclusionModel
from .periodic import lateral_components as _lateral_components
from .periodic import periodic_components as _periodic_components  # noqa: F401  (kept name for existing importers)
from .periodic import protein_geometry as _protein_geometry


@dataclass
class CoreExterior:
    field: object
    membrane: object
    exclusion: ExclusionModel
    core: np.ndarray
    core_free: np.ndarray
    lateral_seeds: np.ndarray
    exterior: np.ndarray
    internal: np.ndarray
    labels: np.ndarray
    component_count: int
    warnings: list[str]
    core_inset_nm: float = CORE_INSET_NM


def exterior_from_field(protein_field, membrane, exclusion=None, core_inset_nm=CORE_INSET_NM):
    """Flood the 3D core from its periodic lateral exterior.

    Nonwinding slice pockets are NOT automatically preserved: any route from
    them to an exterior seed through neighboring core slices exposes them.
    No seed or propagation through the upper/lower bulk reservoir is allowed.
    """
    lattice = protein_field.lattice
    lattice.cell.require_orthogonal()
    if not membrane.supported.any():
        raise ValueError('No supported membrane patches; cannot define a cleanup core')
    _, _, core, _ = membrane_fields(membrane, lattice, core_inset=core_inset_nm)
    core_free = core & protein_field.nominal_free
    seeds = np.zeros(lattice.shape, bool)
    axis = membrane.normal_axis
    for k in range(lattice.shape[axis]):
        selector = [slice(None)]*3
        selector[axis] = k
        selector = tuple(selector)
        if not core_free[selector].any():
            continue
        # A winding component reaches the periodic box-side membrane domain.
        # Merely touching a box face is insufficient: a seam lumen is internal.
        # Test the full plane so clipping a curved slab cannot manufacture a
        # protein wall. Then restrict seeds and all flood paths to the core.
        _, enclosed = _lateral_components(protein_field.nominal_free[selector])
        seeds[selector] = core_free[selector] & ~enclosed

    # Unwrap the slab about its lipid-derived center. Lateral directions are
    # periodic; the ends of this normal ordering are not bulk shortcuts.
    q = (np.arange(lattice.shape[axis])+lattice.phase[axis])/lattice.shape[axis]
    order = np.argsort((q-membrane.center_fraction+.5) % 1-.5)
    periodic = tuple(a != axis for a in range(3))
    free_labels, count = _periodic_components(np.take(core_free, order, axis=axis), periodic)
    free_labels = np.take(free_labels, np.argsort(order), axis=axis)
    reached = np.zeros(count+1, bool)
    reached[np.unique(free_labels[seeds])] = True
    reached[0] = False
    exterior = core_free & reached[free_labels]
    internal = core_free & ~exterior
    # Labels only describe the already-decided binary internal mask.
    ids = np.unique(free_labels[internal])
    lut = np.zeros(count+1, np.int32)
    lut[ids] = np.arange(1, len(ids)+1)
    labels = lut[free_labels]
    # The detector's legacy warning includes a policy-specific preservation
    # promise. Keep its geometric diagnostic without importing that policy.
    warnings = [w.replace('; no defect removal there', '') for w in membrane.warnings]
    if not membrane.supported.all():
        warnings.append('Inferred core includes unsupported leaflet patches; support is metadata, not a preservation exemption')
    return CoreExterior(protein_field, membrane, exclusion or ExclusionModel(), core, core_free,
                        seeds, exterior, internal, labels, len(ids), warnings, core_inset_nm)


def build_core_exterior(geometry, spacing=.15, phase=(.5, .5, .5), exclusion=None,
                        membrane=None, max_voxels=30_000_000, core_inset_nm=CORE_INSET_NM, membrane_params=None):
    exclusion = exclusion or ExclusionModel()
    protein_field = build_field(_protein_geometry(geometry), exclusion, spacing, phase, max_voxels)
    if membrane is None:
        membrane = build_membrane(geometry, protein_field.lattice, **(membrane_params or {}))
    result = exterior_from_field(protein_field, membrane, exclusion, core_inset_nm)
    result.warnings.extend(geometry.warnings)
    return result


def core_point_locations(result, points):
    lattice, mem = result.field.lattice, result.membrane
    points = np.asarray(points, float).reshape(-1, 3)
    ijk = lattice.indices(points)
    f = lattice.cell.fractional(points) % 1
    along = ((f[:, mem.normal_axis]-mem.center_fraction+.5) % 1-.5)*lattice.cell.lengths[mem.normal_axis]
    tangent = tuple(ijk[:, a] for a in mem.tangent_axes)
    inset = result.core_inset_nm
    in_core = (along > mem.lower[tangent]+inset) & (along < mem.upper[tangent]-inset)
    return ijk, in_core, mem.supported[tangent]


def classify_core_points(result, points, hard_clash=None, protein_clearance=None):
    """Preserve only binary internal free space; IDs and uncertainty do not vote."""
    ijk, in_core, _ = core_point_locations(result, points)
    index = tuple(ijk.T)
    status = np.full(len(ijk), 'outside_core', dtype=object)
    status[in_core] = 'external_core'
    status[in_core & result.internal[index]] = 'protein_internal_core'
    excluded = ~result.field.nominal_free[index]
    if protein_clearance is not None:
        excluded |= np.asarray(protein_clearance) <= result.exclusion.probe_radius_nm
    status[in_core & excluded] = 'protein_excluded_core'
    if hard_clash is not None:
        status[np.asarray(hard_clash, bool)] = 'hard_clash'
    ids = result.labels[index].copy()
    ids[status != 'protein_internal_core'] = 0
    return status, ids


def map_core_waters(system, result):
    points = np.array([(system.gro.atoms[w.oxygen_index].x,
                        system.gro.atoms[w.oxygen_index].y,
                        system.gro.atoms[w.oxygen_index].z) for w in system.waters]).reshape(-1, 3)
    _, hard, _ = ClearanceIndex(system.geometry).query(points, result.exclusion)
    clearance, _, _ = ClearanceIndex(_protein_geometry(system.geometry)).query(points, result.exclusion)
    status, labels = classify_core_points(result, points, hard < 0, clearance)
    _, in_core, supported = core_point_locations(result, points)
    return [{'water_id': w.uid, 'classification': str(status[i]), 'component_id': int(labels[i]),
             'membrane_core': bool(in_core[i]), 'membrane_supported': bool(supported[i]),
             'valid_identity': w.valid} for i, w in enumerate(system.waters)]


def core_water_action(classification):
    """Experimental comparison only; production cleanup policy is not called."""
    if classification in {'external_core', 'protein_excluded_core', 'hard_clash'}:
        return 'REMOVE'
    if classification in {'outside_core', 'protein_internal_core'}:
        return 'PRESERVE'
    raise ValueError(f'Unknown core classification: {classification}')
