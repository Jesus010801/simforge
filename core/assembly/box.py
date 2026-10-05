"""Box semantics (read-only, pure): generic validity vs explicit target compliance.

Two different questions, never conflated:

* **generic validity** — can this box be simulated at all?  (positive,
  non-degenerate lengths; minimum-image feasibility when a cutoff is known;
  coordinates representable under PBC — molecules whole)
* **target compliance** — does the box satisfy an *explicit* ``BoxTarget``?
  (``fixed`` vectors, or ``normal_axis_only`` length / padding along the
  observed membrane normal).  A box can be generically valid and still not
  comply with a study's reproducibility target; only an explicit target makes
  that a reason to mutate it.

The membrane normal is always taken from the observed lipid geometry, never
assumed to be z.  Placement (``recenter``) is not observable in a final state:
it is recorded in provenance, never re-evaluated (so it is never re-applied).
"""
from __future__ import annotations

from typing import Any, Optional

import numpy as np

from analysis.campaign.structure.residue_classes import classify_resname

_SOLVENT = ("water", "ion")


def membrane_normal_axis(view, L: Optional[np.ndarray] = None) -> Optional[int]:
    """Axis along which the lipids are thinnest relative to the box (None without lipids)."""
    L = view.box_lengths() if L is None else L
    idx = [i for r in view.residues() if classify_resname(r.resname) == "lipid" for i in range(r.start, r.end)]
    if not idx or L is None:
        return None
    ext = view.coords[idx].max(0) - view.coords[idx].min(0)
    return int(np.argmin(ext / L))


def solute_extent(view) -> Optional[np.ndarray]:
    """Extent of every non-solvent atom (water / ions excluded)."""
    idx = [i for r in view.residues() if classify_resname(r.resname) not in _SOLVENT for i in range(r.start, r.end)]
    if not idx:
        return None
    xyz = view.coords[idx]
    return xyz.max(0) - xyz.min(0)


def required_box(view, L: np.ndarray, mode: Optional[str], *, vectors=None, normal_length=None,
                 normal_padding=None) -> tuple[Optional[np.ndarray], str]:
    """The box an explicit target requires for this system, or ``(None, why)`` when it cannot
    be derived from the evidence (e.g. normal_axis_only without a membrane)."""
    if mode == "fixed":
        return np.array(vectors, float), "fixed target vectors"
    if mode == "normal_axis_only":
        axis = membrane_normal_axis(view, L)
        if axis is None:
            return None, "normal_axis_only requires a membrane; no lipid normal is observed"
        want = np.array(L, float).copy()
        if normal_length is not None:
            want[axis] = normal_length
            return want, f"membrane normal {'xyz'[axis]} = {normal_length} nm (lateral preserved)"
        ext = solute_extent(view)
        want[axis] = float(ext[axis]) + 2 * normal_padding
        return want, (f"membrane normal {'xyz'[axis]} = solute extent {ext[axis]:.3f} + 2 x {normal_padding} nm "
                      "(lateral preserved)")
    return None, ""


def target_compliance(view, L: np.ndarray, mode: Optional[str], tol: float, **kw) -> tuple[Optional[bool], str]:
    """``None`` when the target states no box geometry (preserve / padding)."""
    if mode not in ("fixed", "normal_axis_only"):
        return None, ""
    want, why = required_box(view, L, mode, **kw)
    if want is None:
        return False, why
    ok = bool(np.abs(np.array(L) - want).max() <= tol)
    return ok, (f"{why}: box {np.round(L, 5).tolist()} "
                + ("complies" if ok else f"!= required {np.round(want, 5).tolist()}"))


def generic_validity(view, L, *, cutoff_nm: Optional[float] = None, molecules=None) -> tuple[bool, list[dict[str, Any]]]:
    """Criteria actually evaluated (each ``{name, passed, detail}``; unevaluable ones say so).

    ``molecules``: optional ``[(first_atom, [(i, j), ...]), ...]`` bonded pairs per molecule
    (0-based within the molecule) for the PBC wholeness check."""
    out: list[dict[str, Any]] = []
    ok_len = L is not None and bool((np.asarray(L) > 0).all())
    out.append({"name": "positive_lengths", "passed": ok_len,
                "detail": "box lengths" + (f" {np.round(L, 5).tolist()}" if L is not None else " missing")})
    tric = len(view.box or []) == 9 and any(abs(x) > 1e-6 for x in view.box[3:])
    if tric:
        b = view.box
        ok_tri = abs(b[3]) <= b[0] / 2 + 1e-6 and abs(b[4]) <= b[0] / 2 + 1e-6 and abs(b[5]) <= b[1] / 2 + 1e-6 \
            and abs(b[6]) <= b[1] / 2 + 1e-6 and abs(b[7]) <= b[0] / 2 + 1e-6 and abs(b[8]) <= b[1] / 2 + 1e-6
        out.append({"name": "triclinic_reduced", "passed": ok_tri,
                    "detail": "off-diagonal elements within GROMACS' half-length restrictions"})
    if cutoff_nm is None:
        out.append({"name": "minimum_image", "passed": True, "evaluated": False,
                    "detail": "no cutoff known (target/MDP); deferred to grompp preflight"})
    elif ok_len:
        ok_mi = float(np.min(L)) >= 2 * cutoff_nm
        out.append({"name": "minimum_image", "passed": ok_mi,
                    "detail": f"min box length {float(np.min(L)):.3f} nm vs 2 x cutoff {2 * cutoff_nm} nm"})
    if molecules is None:
        out.append({"name": "molecules_whole", "passed": True, "evaluated": False,
                    "detail": "no bonded topology available"})
    elif ok_len:
        half = float(np.min(L)) / 2
        broken = 0
        for first, bonds in molecules:
            for i, j in bonds:
                if np.linalg.norm(view.coords[first + i] - view.coords[first + j]) > half:
                    broken += 1
                    break
        out.append({"name": "molecules_whole", "passed": broken == 0,
                    "detail": f"{broken} molecule(s) with a bond longer than half the box (split across PBC)"})
    return all(c["passed"] for c in out), out
