"""Periodic leaflet patches in an intrinsic cell frame.

This backend represents single-valued, gently curved leaflets along a detected
cell axis. Unsupported/multiply-valued patches are marked uncertain. No fixed
Cartesian Z or synthetic fallback slab authorizes removal.
"""
import numpy as np
try:  # guarded: SciPy is the declared 'spatial' capability
    from scipy.spatial import cKDTree
except ImportError:  # pragma: no cover
    cKDTree = None
from .identity import LIPID
from .models import MembraneAtlas

#: Versioned leaflet-geometry defaults (explicit parameters of build_membrane;
#: production callers pass them from a typed request and record them).
HEADGROUP_REFERENCE_ATOMS = ("P", "P1", "O33", "N", "O11")
LEAFLET_K = 6
LEAFLET_MIN_WEIGHT_DISTANCE_NM = .15
LEAFLET_SUPPORT_DISTANCE_NM = 5.0
LEAFLET_VARIANCE_LIMIT_NM2 = .5**2
LEAFLET_THICKNESS_RANGE_NM = (.8, 7.)
LEAFLET_MAX_SLOPE = 1.0
CORE_INSET_NM = .35
INTERFACE_MARGIN_NM = .25


def _kdtree():
    if cKDTree is None:
        from .periodic import SpatialCapabilityError
        raise SpatialCapabilityError("membrane geometry requires SciPy (install the 'spatial' extra)")
    return cKDTree


def leaflet_references(geometry, head_names=HEADGROUP_REFERENCE_ATOMS):
    """``(fractional coords, normal axis, center fraction)`` of one ranked headgroup
    reference site per lipid instance (independent of atom/file ordering).

    One reference site per lipid instance avoids mixing P/N/O heights; one pass
    over lipid atoms (grouped by molecule-instance ID) avoids quadratic rescans."""
    lipid = np.flatnonzero(geometry.species == LIPID)
    preference = {name: rank for rank, name in enumerate(head_names)}
    chosen = {}
    for i in lipid:
        name = geometry.atom_names[i]
        rank = preference.get(name)
        if rank is None:
            continue
        mid = int(geometry.molecule_ids[i])
        previous = chosen.get(mid)
        if previous is None or rank < previous[0]:
            chosen[mid] = (rank, int(i))
    heads = [x[1] for x in chosen.values()]
    source = geometry.cell.fractional(geometry.coordinates[heads]) % 1 if heads else np.empty((0, 3))
    concentration = np.abs(np.exp(2j*np.pi*source).mean(axis=0)) if len(source) else np.array([0, 0, 1])
    axis = int(np.argmax(concentration))
    center = float(np.angle(np.exp(2j*np.pi*source[:, axis]).mean()) / (2*np.pi)) % 1 if len(source) else .5
    return source, axis, center


def leaflet_heights_at(geometry, source, axis, center, lateral_points, *, k=LEAFLET_K,
                       min_weight_distance=LEAFLET_MIN_WEIGHT_DISTANCE_NM):
    """Continuous lower/upper leaflet heights (relative to the membrane center) at
    arbitrary lateral positions, with the same periodic IDW rule as build_membrane."""
    tangents = [i for i in range(3) if i != axis]
    L = geometry.cell.lengths
    height = ((source[:, axis] - center + .5) % 1 - .5) * L[axis]
    query = np.asarray(lateral_points, float) % L[tangents]
    out = []
    for side in (-1, 1):
        selected = height * side > 0
        if selected.sum() < 3:
            out.append(np.zeros(len(query)))
            continue
        tree = _kdtree()(source[selected][:, tangents]*L[tangents], boxsize=L[tangents])
        distance, near = tree.query(query, k=min(k, int(selected.sum())))
        weights = 1 / np.maximum(distance, min_weight_distance)**2
        out.append((height[selected][near]*weights).sum(axis=1) / weights.sum(axis=1))
    return out[0], out[1]


def build_membrane(geometry, lattice, *, head_names=HEADGROUP_REFERENCE_ATOMS, k=LEAFLET_K,
                   min_weight_distance=LEAFLET_MIN_WEIGHT_DISTANCE_NM,
                   support_distance=LEAFLET_SUPPORT_DISTANCE_NM, variance_limit=LEAFLET_VARIANCE_LIMIT_NM2,
                   thickness_range=LEAFLET_THICKNESS_RANGE_NM, max_slope=LEAFLET_MAX_SLOPE):
    source, axis, center = leaflet_references(geometry, head_names)
    tangents = tuple(i for i in range(3) if i != axis)
    shape = tuple(lattice.shape[i] for i in tangents)
    normal = geometry.cell.basis[:,axis]
    if len(source) < 6:
        return MembraneAtlas(axis, tangents, center, np.zeros(shape), np.zeros(shape), np.zeros(shape,bool), normal,
                             ["Insufficient leaflet references; membrane interpretation unresolved"])
    height = ((source[:,axis] - center + .5) % 1 - .5) * geometry.cell.lengths[axis]
    # Split relative to circular bilayer center, not Cartesian Z.
    surfaces, supports = [], []
    grids = np.meshgrid(*[(np.arange(lattice.shape[i])+lattice.phase[i])*lattice.steps[i] for i in tangents], indexing="ij")
    query = np.stack(grids, axis=-1).reshape(-1,2) % geometry.cell.lengths[list(tangents)]
    for side in (-1, 1):
        selected = height * side > 0
        if selected.sum() < 3:
            surfaces.append(np.zeros(shape)); supports.append(np.zeros(shape,bool)); continue
        tree = _kdtree()(source[selected][:,tangents]*geometry.cell.lengths[list(tangents)], boxsize=geometry.cell.lengths[list(tangents)])
        distance, near = tree.query(query, k=min(k, int(selected.sum())))
        weights = 1 / np.maximum(distance, min_weight_distance)**2
        values = height[selected][near]
        avg = (values*weights).sum(axis=1) / weights.sum(axis=1)
        variance = ((values-avg[:,None])**2*weights).sum(axis=1) / weights.sum(axis=1)
        surfaces.append(avg.reshape(shape))
        supports.append(((distance[:,0] < support_distance) & (variance < variance_limit)).reshape(shape))
    lower, upper = surfaces
    support = supports[0] & supports[1] & (upper-lower > thickness_range[0]) & (upper-lower < thickness_range[1])
    for surf in surfaces:
        slopes = [(np.roll(surf,-1,a)-np.roll(surf,1,a))/(2*lattice.steps[tangents[a]]) for a in range(2)]
        support &= np.hypot(*slopes) < max_slope
    warnings = []
    if not support.all():
        warnings.append(f"{1-support.mean():.1%} of leaflet patches unresolved; no defect removal there")
    return MembraneAtlas(axis, tangents, center, lower, upper, support, normal, warnings)


def membrane_fields(membrane, lattice, interface_margin=INTERFACE_MARGIN_NM, core_inset=CORE_INSET_NM):
    axis = membrane.normal_axis
    q = (np.arange(lattice.shape[axis])+lattice.phase[axis])/lattice.shape[axis]
    height = ((q-membrane.center_fraction+.5)%1-.5)*lattice.cell.lengths[axis]
    view = [1,1,1]; view[axis] = len(height)
    h = height.reshape(view)
    low = np.expand_dims(membrane.lower, axis)
    high = np.expand_dims(membrane.upper, axis)
    supported = np.broadcast_to(np.expand_dims(membrane.supported,axis),lattice.shape)
    above = np.broadcast_to(h > high + interface_margin, lattice.shape)
    below = np.broadcast_to(h < low - interface_margin, lattice.shape)
    # A headgroup-to-headgroup band is not all hydrocarbon: inset it.
    core = np.broadcast_to((h > low+core_inset)&(h < high-core_inset),lattice.shape)
    return above, below, core, supported
