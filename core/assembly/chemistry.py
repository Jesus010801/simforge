"""Dependency-light chemical graphs for identity evidence (no RDKit required).

Connectivity provenance is part of the graph and of the evidence:

* ``explicit_topology`` — ``[ bonds ]`` / ``[ constraints ]`` / ``[ settles ]``
* ``explicit_conect``   — PDB ``CONECT`` records
* ``perceived``         — covalent-radius perception from coordinates

Perception is conservative: a pair whose distance falls in the grey zone
between a clear bond and a clear non-bond, or an atom that would exceed its
maximum valence, is *recorded as uncertainty* — never resolved by adding or
dropping a bond to make a graph fit.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np

# Covalent radii (nm), Cordero et al. 2008 (single-bond values)
COVALENT_RADII_NM = {
    "H": 0.031, "B": 0.084, "C": 0.076, "N": 0.071, "O": 0.066, "F": 0.057,
    "Si": 0.111, "P": 0.107, "S": 0.105, "Cl": 0.102, "Se": 0.120, "Br": 0.120, "I": 0.139,
}
MAX_VALENCE = {"H": 1, "B": 4, "C": 4, "N": 4, "O": 3, "F": 1, "Si": 4, "P": 6, "S": 6,
               "Cl": 1, "Se": 6, "Br": 1, "I": 1}
BOND_TOLERANCE_NM = 0.040        # bonded if d <= r_i + r_j + tolerance
GREY_ZONE_NM = (0.025, 0.060)    # (r_sum + lo, r_sum + hi] is reported as uncertain
MIN_DISTANCE_NM = 0.040          # closer than this is a clash, not a bond

_MASS_TABLE = [(1.008, "H"), (10.81, "B"), (12.011, "C"), (14.007, "N"), (15.999, "O"),
               (18.998, "F"), (28.085, "Si"), (30.974, "P"), (32.06, "S"), (35.45, "Cl"),
               (78.97, "Se"), (79.904, "Br"), (126.904, "I")]
_TWO_LETTER = ("CL", "BR", "SI", "SE")


def element_from_mass(mass: Optional[float]) -> str:
    if mass is None:
        return "X"
    for ref, sym in _MASS_TABLE:
        if abs(mass - ref) < 0.5:
            return sym
    return "X"


def element_from_name(name: str) -> str:
    """Element guess from a small-molecule atom name (weak; GRO has no element column)."""
    s = name.strip().lstrip("0123456789").upper()
    if not s:
        return "X"
    if s[:2] in _TWO_LETTER:
        return s[0] + s[1].lower()
    return s[0] if s[0] in "HBCNOFPSI" else "X"


@dataclass
class MolGraph:
    names: list[str]
    elements: list[str]
    bonds: set[tuple[int, int]]
    connectivity: str                                   # explicit_topology | explicit_conect | perceived
    coords: Optional[np.ndarray] = None                 # (N, 3) nm
    element_source: str = ""                            # mass | element_column | atom_name
    uncertain_pairs: list[tuple[int, int, float]] = field(default_factory=list)
    valence_violations: list[int] = field(default_factory=list)
    clashes: list[tuple[int, int, float]] = field(default_factory=list)

    @property
    def n(self) -> int:
        return len(self.elements)

    def heavy_indices(self) -> list[int]:
        return [i for i, e in enumerate(self.elements) if e != "H"]

    def hydrogen_count(self) -> int:
        return sum(1 for e in self.elements if e == "H")

    def adjacency(self) -> list[set[int]]:
        adj = [set() for _ in range(self.n)]
        for i, j in self.bonds:
            adj[i].add(j); adj[j].add(i)
        return adj

    def heavy_subgraph(self) -> "HeavyGraph":
        heavy = self.heavy_indices()
        pos = {g: k for k, g in enumerate(heavy)}
        adj_full = self.adjacency()
        adj = [set() for _ in heavy]
        h_count = [0] * len(heavy)
        for k, g in enumerate(heavy):
            for nb in adj_full[g]:
                if nb in pos:
                    adj[k].add(pos[nb])
                elif self.elements[nb] == "H":
                    h_count[k] += 1
        coords = self.coords[heavy] if self.coords is not None and len(heavy) else None
        return HeavyGraph(atom_index=heavy, elements=[self.elements[g] for g in heavy],
                          names=[self.names[g] for g in heavy], adj=adj, h_count=h_count,
                          coords=coords)

    def composition(self, heavy_only: bool = True) -> dict[str, int]:
        out: dict[str, int] = {}
        for e in self.elements:
            if heavy_only and e == "H":
                continue
            out[e] = out.get(e, 0) + 1
        return dict(sorted(out.items()))


@dataclass
class HeavyGraph:
    atom_index: list[int]                    # index into the parent MolGraph
    elements: list[str]
    names: list[str]
    adj: list[set[int]]
    h_count: list[int]                       # attached hydrogens (explicit graphs only)
    coords: Optional[np.ndarray] = None

    @property
    def n(self) -> int:
        return len(self.elements)

    @property
    def n_bonds(self) -> int:
        return sum(len(a) for a in self.adj) // 2

    def is_connected(self) -> bool:
        if not self.n:
            return False
        seen = {0}
        stack = [0]
        while stack:
            for nb in self.adj[stack.pop()]:
                if nb not in seen:
                    seen.add(nb); stack.append(nb)
        return len(seen) == self.n


def perceive_bonds(elements: list[str], coords: np.ndarray) -> tuple[set[tuple[int, int]],
                                                                    list[tuple[int, int, float]],
                                                                    list[tuple[int, int, float]]]:
    """Return (bonds, uncertain_pairs, clashes) from covalent radii."""
    bonds: set[tuple[int, int]] = set()
    uncertain: list[tuple[int, int, float]] = []
    clashes: list[tuple[int, int, float]] = []
    n = len(elements)
    if n == 0:
        return bonds, uncertain, clashes
    d = np.linalg.norm(coords[:, None, :] - coords[None, :, :], axis=-1)
    for i in range(n):
        ri = COVALENT_RADII_NM.get(elements[i])
        for j in range(i + 1, n):
            rj = COVALENT_RADII_NM.get(elements[j])
            dij = float(d[i, j])
            if dij < MIN_DISTANCE_NM:
                clashes.append((i, j, round(dij, 4)))
                continue
            if ri is None or rj is None:
                continue
            rsum = ri + rj
            if dij <= rsum + BOND_TOLERANCE_NM:
                bonds.add((i, j))
            if rsum + GREY_ZONE_NM[0] < dij <= rsum + GREY_ZONE_NM[1]:
                uncertain.append((i, j, round(dij, 4)))
    return bonds, uncertain, clashes


def stretched_bonds(elements: list[str], bonds, coords: np.ndarray) -> list[tuple[int, int, float]]:
    """Declared bonds these coordinates cannot hold (longer than the upper perception limit).  Atom
    names say a geometry belongs to a topology; only its bonds show that each atom is the one the
    topology means (generic LigParGen names are shared by different molecules)."""
    out = []
    for i, j in sorted({(min(b), max(b)) for b in bonds if b[0] != b[1]}):
        if not (0 <= i < len(elements) and 0 <= j < len(elements)):
            continue
        ri, rj = COVALENT_RADII_NM.get(elements[i]), COVALENT_RADII_NM.get(elements[j])
        d = float(np.linalg.norm(coords[i] - coords[j]))
        if ri is not None and rj is not None and d > ri + rj + GREY_ZONE_NM[1]:
            out.append((i, j, round(d, 4)))
    return out


def _valence_violations(elements: list[str], bonds: set[tuple[int, int]]) -> list[int]:
    deg = [0] * len(elements)
    for i, j in bonds:
        deg[i] += 1; deg[j] += 1
    return [i for i, e in enumerate(elements) if e in MAX_VALENCE and deg[i] > MAX_VALENCE[e]]


def graph_from_topology(names: list[str], masses: list[Optional[float]],
                        bonds: list[tuple[int, int]], coords: Optional[np.ndarray] = None) -> MolGraph:
    elements = [element_from_mass(m) for m in masses]
    bset = {(min(i, j), max(i, j)) for i, j in bonds if 0 <= i < len(names) and 0 <= j < len(names) and i != j}
    return MolGraph(names=list(names), elements=elements, bonds=bset, connectivity="explicit_topology",
                    coords=coords, element_source="mass",
                    valence_violations=_valence_violations(elements, bset))


def graph_from_coordinates(names: list[str], coords: np.ndarray,
                           explicit_elements: Optional[list[str]] = None,
                           conect: Optional[list[tuple[int, int]]] = None) -> MolGraph:
    if explicit_elements and all(explicit_elements):
        elements = [e.capitalize() for e in explicit_elements]
        src = "element_column"
    else:
        elements = [element_from_name(n) for n in names]
        src = "atom_name"
    if conect:
        bset = {(min(i, j), max(i, j)) for i, j in conect}
        g = MolGraph(names=list(names), elements=elements, bonds=bset, connectivity="explicit_conect",
                     coords=coords, element_source=src)
    else:
        bset, uncertain, clashes = perceive_bonds(elements, coords)
        g = MolGraph(names=list(names), elements=elements, bonds=bset, connectivity="perceived",
                     coords=coords, element_source=src, uncertain_pairs=uncertain, clashes=clashes)
    g.valence_violations = _valence_violations(elements, g.bonds)
    return g
