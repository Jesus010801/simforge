"""Generic periodic-geometry primitives used by the production membrane-water classifier.

Extracted verbatim (bodies unchanged) from the experimental modules so the
production path has no dependency on experimental code:

    lateral_components   <- protein_shield._lateral_components
    protein_geometry     <- protein_shield._protein_geometry
    periodic_components  <- core_exterior._periodic_components

SciPy is a declared capability (``pip install simforge[spatial]``); importing
this module without it is allowed, calling a labeling primitive is not.
"""
from itertools import product
from collections import defaultdict

import numpy as np

try:  # guarded: capability, not an undeclared hard dependency
    from scipy import ndimage
except ImportError:  # pragma: no cover - exercised via capability tests
    ndimage = None

from .identity import PROTEIN
from .models import SystemGeometry


class SpatialCapabilityError(RuntimeError):
    """SciPy (the ``spatial`` extra) is required for membrane-water geometry."""


def scipy_available() -> bool:
    return ndimage is not None


def _require_scipy():
    if ndimage is None:
        raise SpatialCapabilityError("membrane-water classification requires SciPy "
                                     "(install the 'spatial' extra: pip install simforge[spatial])")


def lateral_components(free):
    """Eight-connected torus components and their enclosure status.

    Label within one image, then connect labels across seams with integer image
    displacements. An inconsistent displacement around a cycle proves winding.
    A seam crossing alone is not evidence of exterior (a seam lumen is bounded).
    """
    _require_scipy()
    labels, count = ndimage.label(free, structure=np.ones((3, 3), bool))
    graph = defaultdict(set)
    shape = free.shape
    for axis in (0, 1):
        other = 1-axis
        for q in range(shape[other]):
            source = [0, 0]
            source[axis] = shape[axis]-1
            source[other] = q
            a = int(labels[tuple(source)])
            if not a:
                continue
            for offset in (-1, 0, 1):
                target = source.copy()
                target[axis] = 0
                target[other] = (q+offset) % shape[other]
                b = int(labels[tuple(target)])
                if not b:
                    continue
                shift = [0, 0]
                shift[axis] = 1
                shift[other] = (q+offset)//shape[other]
                dx, dy = shift
                graph[a].add((b, dx, dy))
                graph[b].add((a, -dx, -dy))
    lut = np.zeros(count+1, np.int32)
    enclosed = [False]
    for start in range(1, count+1):
        if lut[start]:
            continue
        cid = len(enclosed)
        lut[start] = cid
        positions = {start: (0, 0)}
        stack = [start]
        winds = False
        while stack:
            a = stack.pop()
            x, y = positions[a]
            for b, dx, dy in graph[a]:
                proposed = (x+dx, y+dy)
                if b in positions:
                    winds |= positions[b] != proposed
                else:
                    positions[b] = proposed
                    lut[b] = cid
                    stack.append(b)
        enclosed.append(not winds)
    periodic_labels = lut[labels]
    return periodic_labels, np.asarray(enclosed, bool)[periodic_labels]


def periodic_components(mask, periodic):
    """26-connected components with exact face/edge/corner seam equivalence."""
    _require_scipy()
    labels, count = ndimage.label(mask, structure=np.ones((3, 3, 3), bool))
    parent = np.arange(count+1)

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for axis, wraps in enumerate(periodic):
        if not wraps:
            continue
        source = np.take(labels, -1, axis=axis)
        target = np.take(labels, 0, axis=axis)
        remaining = [a for a in range(3) if a != axis]
        for offsets in product((-1, 0, 1), repeat=2):
            a, b = source, target
            sa, sb = [slice(None)]*2, [slice(None)]*2
            for dim, (other, offset) in enumerate(zip(remaining, offsets)):
                if periodic[other]:
                    b = np.roll(b, -offset, axis=dim)
                elif offset > 0:
                    sa[dim], sb[dim] = slice(None, -offset), slice(offset, None)
                elif offset < 0:
                    sa[dim], sb[dim] = slice(-offset, None), slice(None, offset)
            aa, bb = a[tuple(sa)].ravel(), b[tuple(sb)].ravel()
            valid = (aa > 0) & (bb > 0)
            for u, v in np.unique(np.stack((aa[valid], bb[valid]), axis=1), axis=0):
                ru, rv = root(u), root(v)
                parent[max(ru, rv)] = min(ru, rv)
    roots = np.array([root(i) for i in range(count+1)])
    _, compact = np.unique(roots, return_inverse=True)
    return compact[labels].astype(np.int32), int(compact.max())


def protein_geometry(geometry):
    mask = geometry.species == PROTEIN
    return SystemGeometry(geometry.cell, geometry.coordinates[mask], geometry.radii[mask],
                          geometry.species[mask], tuple(np.asarray(geometry.atom_names)[mask]),
                          geometry.molecule_ids[mask], geometry.radius_known[mask])
