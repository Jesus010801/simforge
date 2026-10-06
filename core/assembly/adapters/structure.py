"""Structure adapters: GRO / PDB -> ``StructureView`` (format-independent).

GRO parsing reuses ``utils.gro_parser.parse_gro``.  PDB parsing is a minimal
fixed-column reader that additionally keeps the explicit element column and
``CONECT`` connectivity (needed as *explicit* bond evidence for ligand
identity) — the existing PDB readers drop one or the other.

Coordinates are always in nm.  Nothing here classifies or interprets residues.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numpy as np

from utils.gro_parser import parse_gro

_ANG_TO_NM = 0.1


@dataclass
class Residue:
    index: int            # 0-based position among residues of the file
    resnum: int
    resname: str
    chain: str
    start: int            # 0-based first atom
    end: int              # exclusive


@dataclass
class StructureView:
    path: Path
    format: str
    title: str
    resnum: list[int]
    resname: list[str]
    atomname: list[str]
    chain: list[str]
    coords: np.ndarray                      # (N, 3) nm
    elements: list[str]                     # explicit element column ("" if absent)
    box: Optional[list[float]] = None       # GRO box line (3 or 9 floats, nm) / CRYST1 lengths
    has_velocities: bool = False
    conect: list[tuple[int, int]] = field(default_factory=list)   # 0-based explicit bonds
    warnings: list[str] = field(default_factory=list)
    # PDB evidence (read-only; never resolved here): alternate locations, occupancies,
    # number of MODEL records (only the first model's atoms are in this view)
    altloc: list[str] = field(default_factory=list)
    occupancy: list[Optional[float]] = field(default_factory=list)
    n_models: int = 1
    _residues: Optional[list[Residue]] = None

    @property
    def n_atoms(self) -> int:
        return len(self.atomname)

    def residues(self) -> list[Residue]:
        if self._residues is None:
            out: list[Residue] = []
            start = 0
            n = self.n_atoms
            for i in range(1, n + 1):
                if (i == n or self.resnum[i] != self.resnum[start]
                        or self.resname[i] != self.resname[start]
                        or self.chain[i] != self.chain[start]):
                    out.append(Residue(len(out), self.resnum[start], self.resname[start],
                                       self.chain[start], start, i))
                    start = i
            self._residues = out
        return self._residues

    def box_lengths(self) -> Optional[np.ndarray]:
        """Diagonal box lengths (nm) — rectangular part of the box."""
        if not self.box or len(self.box) < 3:
            return None
        return np.array(self.box[:3], dtype=float)


def read_gro(path: Path) -> StructureView:
    gro = parse_gro(path)
    atoms = gro.atoms
    coords = np.array([(a.x, a.y, a.z) for a in atoms], dtype=float).reshape(-1, 3)
    return StructureView(
        path=Path(path), format="gro", title=gro.title.strip(),
        resnum=[a.residue_number for a in atoms],
        resname=[a.residue_name for a in atoms],
        atomname=[a.atom_name for a in atoms],
        chain=["" for _ in atoms],
        coords=coords,
        elements=["" for _ in atoms],
        box=list(gro.box) or None,
        has_velocities=bool(atoms) and all(a.vx is not None for a in atoms[:50]),
    )


def read_pdb(path: Path) -> StructureView:
    resnum: list[int] = []
    resname: list[str] = []
    atomname: list[str] = []
    chain: list[str] = []
    elements: list[str] = []
    xyz: list[tuple[float, float, float]] = []
    serial_to_idx: dict[int, int] = {}
    conect: set[tuple[int, int]] = set()
    title = ""
    box: Optional[list[float]] = None
    warnings: list[str] = []
    altloc: list[str] = []
    occupancy: list[Optional[float]] = []
    n_models = 0
    in_first_model = True
    for line in Path(path).read_text(errors="replace").splitlines():
        rec = line[:6]
        if rec.startswith("TITLE") and not title:
            title = line[10:].strip()
        elif rec == "CRYST1":
            try:
                box = [float(line[6:15]) * _ANG_TO_NM, float(line[15:24]) * _ANG_TO_NM,
                       float(line[24:33]) * _ANG_TO_NM]
            except ValueError:
                pass
        elif rec.strip() == "MODEL":
            n_models += 1
        elif rec.strip() == "ENDMDL":
            in_first_model = False
        elif rec in ("ATOM  ", "HETATM") and in_first_model:
            try:
                x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                rn = int(line[22:26])
            except ValueError:
                warnings.append(f"unparseable atom record skipped: {line[:27]!r}")
                continue
            try:
                serial = int(line[6:11])
                serial_to_idx[serial] = len(atomname)
            except ValueError:
                pass
            atomname.append(line[12:16].strip())
            resname.append(line[17:21].strip())
            chain.append(line[21:22].strip())
            resnum.append(rn)
            elements.append(line[76:78].strip().capitalize() if len(line) >= 78 else "")
            xyz.append((x * _ANG_TO_NM, y * _ANG_TO_NM, z * _ANG_TO_NM))
            altloc.append(line[16:17].strip())
            try:
                occupancy.append(float(line[54:60]))
            except ValueError:
                occupancy.append(None)
        elif rec == "CONECT":
            fields = [line[i:i + 5] for i in range(6, min(len(line), 31), 5)]
            try:
                ids = [int(f) for f in fields if f.strip()]
            except ValueError:
                continue
            if not ids or ids[0] not in serial_to_idx:
                continue
            a = serial_to_idx[ids[0]]
            for other in ids[1:]:
                if other in serial_to_idx:
                    b = serial_to_idx[other]
                    if a != b:
                        conect.add((min(a, b), max(a, b)))
    n_alt = sum(1 for a in altloc if a)
    if n_alt:
        warnings.append(f"{n_alt} atom record(s) carry alternate locations (altloc); unresolved here")
    if n_models > 1:
        warnings.append(f"{n_models} MODEL records; only the first model is represented")
    return StructureView(
        path=Path(path), format="pdb", title=title, resnum=resnum, resname=resname,
        atomname=atomname, chain=chain,
        coords=np.array(xyz, dtype=float).reshape(-1, 3), elements=elements,
        box=box, conect=sorted(conect), warnings=warnings,
        altloc=altloc, occupancy=occupancy, n_models=max(n_models, 1),
    )


def read_structure(path: Path, fmt: str) -> StructureView:
    if fmt == "gro":
        return read_gro(path)
    if fmt == "pdb":
        return read_pdb(path)
    raise ValueError(f"no structure adapter for format {fmt!r}")
