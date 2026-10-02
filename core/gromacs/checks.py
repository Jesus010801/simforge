"""Shared preconditions / postconditions for the GROMACS primitives.

Topology <-> coordinate consistency always goes through the single S1 rule
(``core.assembly.topology_alignment.align_declared``); the primitives never
re-derive counts from residues.  Those S1 modules are used read-only.
"""
from __future__ import annotations

import re as _re
from pathlib import Path
from typing import Optional

import numpy as np

from analysis.campaign.structure.residue_classes import classify_resname
from core.assembly.adapters.structure import StructureView, read_gro
from core.assembly.adapters.topology import MoleculeType, ParsedTopology, parse_topology
from core.assembly.classify import moleculetype_kind
from core.assembly.topology_alignment import AlignmentResult, align_declared
from core.gromacs.models import Check, GromppWarning, GromppWarningPolicy
from core.provenance import gromacs_data_prefix

#: GRO coordinates carry 3 decimals (nm); two roundings + slack
GRO_POSITION_TOL_NM = 0.0021
BOX_TOL_NM = 1e-4


def load_topology(top: Path, include_root: Path) -> ParsedTopology:
    """Parse ``top`` resolving relative includes from ``include_root`` (the
    original topology directory) and the GROMACS data directory."""
    from core.assembly.adapters.topology import clear_cache
    clear_cache()
    return parse_topology(Path(top), project_root=Path(include_root), data_dir=gromacs_data_prefix())


def alignment_check(name: str, topo: ParsedTopology, view: StructureView) -> tuple[Check, AlignmentResult]:
    al = align_declared(topo, view)
    return Check(name=name, passed=al.consistent,
                 detail=f"{al.status}: {al.detail}",
                 values={"count_discrepancies": al.count_discrepancies,
                         "uncovered": al.uncovered[:5], "missing": al.missing_moleculetypes}), al


def molecules_count(topo: ParsedTopology, name: str) -> int:
    return sum(c for n, c in topo.molecules if n == name)


def water_moleculetypes(topo: ParsedTopology) -> list[MoleculeType]:
    names = {n for n, _ in topo.molecules} | {m.name for m in topo.moleculetypes}
    out, seen = [], set()
    for m in topo.moleculetypes:
        if m.name in names and moleculetype_kind(m) == "water" and m.name not in seen:
            out.append(m); seen.add(m.name)
    return out


def box_lengths(view: StructureView) -> Optional[np.ndarray]:
    return view.box_lengths()


def box_volume_nm3(view: StructureView) -> Optional[float]:
    b = view.box or []
    if len(b) == 3:
        return float(np.prod(b))
    if len(b) == 9:
        # GRO order: v1(x) v2(y) v3(z) v1(y) v1(z) v2(x) v2(z) v3(x) v3(y)
        m = np.array([[b[0], b[3], b[4]], [b[5], b[1], b[6]], [b[7], b[8], b[2]]])
        return float(abs(np.linalg.det(m)))
    return None


def same_identity(a: StructureView, b: StructureView, n: Optional[int] = None) -> bool:
    n = a.n_atoms if n is None else n
    return a.resname[:n] == b.resname[:n] and a.atomname[:n] == b.atomname[:n]


def rigid_translation(a: StructureView, b: StructureView) -> tuple[np.ndarray, float]:
    """(mean displacement, max deviation from it) — zero deviation means a pure translation."""
    d = b.coords - a.coords
    t = d.mean(axis=0)
    dev = float(np.abs(d - t).max()) if len(d) else 0.0
    return t, dev


def membrane_normal_axis(view: StructureView) -> Optional[int]:
    """Axis along which the lipids are thinnest relative to the box (None if no lipids)."""
    idx = [i for r in view.residues() if classify_resname(r.resname) == "lipid" for i in range(r.start, r.end)]
    L = view.box_lengths()
    if not idx or L is None:
        return None
    ext = view.coords[idx].max(0) - view.coords[idx].min(0)
    return int(np.argmin(ext / L))


def read(path: Path) -> StructureView:
    return read_gro(Path(path))


# ═══════════════════════════════════════════════════════════════════════════════
# grompp warning policy (semantic, never "maxwarn N and hope")
# ═══════════════════════════════════════════════════════════════════════════════

#: Ewald-family electrostatics for which GROMACS warns about a net charge
EWALD_COULOMB = frozenset({"pme", "ewald", "p3m-ad", "pme-switch", "pme-user", "pme-user-switch"})
NET_CHARGE_BEFORE_IONIZATION = "net_charge_before_ionization"
_WARNING_HEAD = _re.compile(r"^WARNING\s+\d+\s*\[(?P<loc>[^\]]*)\]:\s*$")
#: any GROMACS message header — a block ends at the next one even without a blank line
_ANY_HEAD = _re.compile(r"^(WARNING|NOTE|ERROR)\s+\d+\s*\[[^\]]*\]:\s*$")
_CATEGORIES = (
    (NET_CHARGE_BEFORE_IONIZATION, ("ewald electrostatics in a system with net charge",)),
)


def parse_grompp_warnings(output: str) -> list[tuple[str, str]]:
    """``(location, full text)`` of every ``WARNING n [loc]:`` block (NOTEs are not warnings)."""
    out: list[tuple[str, str]] = []
    lines = output.splitlines()
    k = 0
    while k < len(lines):
        m = _WARNING_HEAD.match(lines[k].strip())
        if not m:
            k += 1
            continue
        body: list[str] = []
        k += 1
        while k < len(lines) and lines[k].strip() and not _ANY_HEAD.match(lines[k].strip()):
            body.append(lines[k].strip())
            k += 1
        out.append((m.group("loc").replace("file ", ""), " ".join(body)))
    return out


def classify_grompp_warning(text: str) -> str:
    low = " ".join(text.lower().split())
    for category, needles in _CATEGORIES:
        if any(n in low for n in needles):
            return category
    return "unclassified"


def expected_ionization_warnings(coulombtype: Optional[str], net_charge: Optional[float]) -> list[str]:
    """A charged system under Ewald-family electrostatics must warn before ionization."""
    if coulombtype and coulombtype.lower() in EWALD_COULOMB and net_charge is not None and abs(net_charge) >= 0.5:
        return [NET_CHARGE_BEFORE_IONIZATION]
    return []


def evaluate_warning_policy(policy: GromppWarningPolicy, output: str) -> GromppWarningPolicy:
    """Accept exactly the expected warnings: observed count == expected count,
    each accepted warning in an expected category; anything else is unexpected."""
    remaining = list(policy.expected)
    policy.observed, policy.unexpected = [], []
    for loc, text in parse_grompp_warnings(output):
        cat = classify_grompp_warning(text)
        ok = cat in remaining
        if ok:
            remaining.remove(cat)
        w = GromppWarning(category=cat, accepted=ok, location=loc, text=text)
        policy.observed.append(w)
        if not ok:
            policy.unexpected.append(w)
    policy.passed = not policy.unexpected and not remaining
    return policy
