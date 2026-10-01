"""Synthetic, hand-built molecular projects for the assembly reasoning tests.

A toy force field (``toyff.ff``) defines every atomtype the toy molecules use
plus ``opls_800``/``opls_801`` with parameters that *collide* with the toy
ligand's LigParGen-style inline atomtypes.  Geometry is physically sensible
where it matters (the toluene ligand, for covalent-radius bond perception);
elsewhere atoms are simply placed on a grid.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import numpy as np

# ── toluene (C7H8) ───────────────────────────────────────────────────────────

def toluene_geometry() -> tuple[list[str], list[str], np.ndarray, list[tuple[int, int]]]:
    """LigParGen-style names, elements, coordinates (nm, centred) and bonds (0-based)."""
    pos: list[tuple[float, float, float]] = []
    el: list[str] = []
    for i in range(6):                                   # ring C00..C05
        a = math.radians(60 * i)
        pos.append((1.39 * math.cos(a), 1.39 * math.sin(a), 0.0)); el.append("C")
    pos.append((1.39 + 1.51, 0.0, 0.0)); el.append("C")  # methyl C06
    bonds = [(i, (i + 1) % 6) for i in range(6)] + [(0, 6)]
    for i in range(1, 6):                                # ring H on C01..C05
        a = math.radians(60 * i)
        pos.append((2.47 * math.cos(a), 2.47 * math.sin(a), 0.0)); el.append("H")
        bonds.append((i, len(pos) - 1))
    c7 = np.array(pos[6])
    for v in ((0.36, 1.03, 0.0), (0.36, -0.51, 0.89), (0.36, -0.51, -0.89)):
        v = np.array(v) / np.linalg.norm(v) * 1.09
        pos.append(tuple(c7 + v)); el.append("H")
        bonds.append((6, len(pos) - 1))
    xyz = np.array(pos) * 0.1
    xyz -= xyz.mean(0)
    names = [f"{e}{k:02X}" for k, e in enumerate(el)]
    return names, el, xyz, bonds


MASS = {"C": 12.011, "H": 1.008, "N": 14.007, "O": 15.999, "P": 30.974, "Na": 22.99, "Cl": 35.45}


def rotation(seed: int = 7) -> np.ndarray:
    rng = np.random.default_rng(seed)
    q = rng.normal(size=4); q /= np.linalg.norm(q)
    w, x, y, z = q
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


# ── writers ──────────────────────────────────────────────────────────────────

@dataclass
class Seg:
    resname: str
    atoms: list[str]
    xyz: np.ndarray          # (n, 3) nm


def write_gro(path: Path, segs: list[Seg], box=(6.0, 6.0, 9.0), title="toy system", velocities=False) -> int:
    lines, n, resnr = [], 0, 0
    for s in segs:
        resnr += 1
        for name, (x, y, z) in zip(s.atoms, s.xyz):
            n += 1
            line = f"{resnr % 100000:5d}{s.resname:<5s}{name:>5s}{n % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}"
            if velocities:
                line += f"{0.1:8.4f}{-0.1:8.4f}{0.0:8.4f}"
            lines.append(line)
    path.write_text("\n".join([title, f"{n:5d}"] + lines + ["   " + "   ".join(f"{b:.5f}" for b in box)]) + "\n")
    return n


def write_pdb(path: Path, segs: list[Seg], chain="A", cryst=None) -> None:
    out = []
    if cryst:
        out.append("CRYST1%9.3f%9.3f%9.3f  90.00  90.00  90.00 P 1           1" % tuple(10 * c for c in cryst))
    n = 0
    for r, s in enumerate(segs, 1):
        for name, (x, y, z) in zip(s.atoms, s.xyz * 10):
            n += 1
            el = name[0]
            out.append(f"ATOM  {n:5d} {name:<4s} {s.resname:<4s}{chain}{r:4d}    {x:8.3f}{y:8.3f}{z:8.3f}"
                       f"  1.00  0.00          {el:>2s}")
    out.append("END")
    path.write_text("\n".join(out) + "\n")


# ── toy molecules ────────────────────────────────────────────────────────────

PROTEIN_RES = ["ALA", "LYS", "GLY", "SER", "LEU", "VAL", "THR", "ALA"]
PROTEIN_ATOMS = ["N", "CA", "C", "O"]
LIPID_ATOMS = ["N4", "P8", "C20", "C30"]
N_LIPIDS = 8


def protein_segs(offset=(1.0, 1.0, 3.0)) -> list[Seg]:
    segs = []
    for i, rn in enumerate(PROTEIN_RES):
        base = np.array(offset) + np.array([0.0, 0.0, 0.38 * i])
        xyz = base + np.array([[0, 0, 0], [0.145, 0, 0], [0.25, 0.1, 0], [0.25, 0.22, 0]])
        segs.append(Seg(rn, PROTEIN_ATOMS, xyz))
    return segs


def lipid_segs() -> list[Seg]:
    segs = []
    for i in range(N_LIPIDS):
        x, y = 0.6 + 1.4 * (i % 4), 1.0 + 3.0 * (i // 4)
        z0 = 4.4 if i % 2 == 0 else 3.6
        sgn = -1 if i % 2 == 0 else 1
        xyz = np.array([[x, y, z0], [x, y, z0 + sgn * 0.3], [x, y, z0 + sgn * 0.7], [x, y, z0 + sgn * 0.9]])
        segs.append(Seg("DPP", LIPID_ATOMS, xyz))
    return segs


def water_segs(n: int, z0: float = 7.0) -> list[Seg]:
    segs = []
    for i in range(n):
        o = np.array([0.5 + 0.4 * (i % 10), 0.5 + 0.4 * (i // 10 % 10), z0 + 0.4 * (i // 100)])
        segs.append(Seg("SOL", ["OW", "HW1", "HW2"], np.array([o, o + [0.0957, 0, 0], o + [-0.024, 0.0927, 0]])))
    return segs


def ff_dir(root: Path, *, collide: bool = True) -> Path:
    ff = root / "toyff.ff"
    ff.mkdir()
    at = ["[ atomtypes ]",
          "; name  bond_type mass charge ptype sigma epsilon",
          "  opls_001  N  14.00670  0.000  A  3.25000e-01  7.11280e-01",
          "  opls_002  C  12.01100  0.000  A  3.50000e-01  2.76144e-01",
          "  opls_003  O  15.99940  0.000  A  2.96000e-01  8.78640e-01",
          "  opls_004  P  30.97376  0.000  A  3.74000e-01  8.36800e-01",
          "  opls_116  OW 15.99940  0.000  A  3.16557e-01  6.50194e-01",
          "  opls_117  HW  1.00800  0.000  A  0.00000e+00  0.00000e+00",
          "  opls_407  Na 22.98977  0.000  A  3.33045e-01  1.15980e-02",
          "  opls_401  Cl 35.45300  0.000  A  4.41724e-01  4.92833e-01"]
    if collide:
        at += ["  opls_800  H800  1.00800  0.000  A  2.42000e-01  1.25520e-01",
               "  opls_801  H801  1.00800  0.000  A  2.42000e-01  1.25520e-01"]
    (ff / "forcefield.itp").write_text("#define _FF_TOY\n\n[ defaults ]\n1  3  yes  0.5  0.5\n\n"
                                       "#include \"ffnonbonded.itp\"\n")
    (ff / "ffnonbonded.itp").write_text("\n".join(at) + "\n")
    (ff / "water.itp").write_text(
        "[ moleculetype ]\nSOL  2\n\n[ atoms ]\n"
        "1  opls_116  1  SOL  OW   1  -0.8476  15.9994\n"
        "2  opls_117  1  SOL  HW1  1   0.4238   1.008\n"
        "3  opls_117  1  SOL  HW2  1   0.4238   1.008\n\n"
        "#ifndef FLEXIBLE\n[ settles ]\n1  1  0.1  0.16330\n\n[ exclusions ]\n1 2 3\n2 1 3\n3 1 2\n"
        "#else\n[ bonds ]\n1 2 1 0.1 345000\n1 3 1 0.1 345000\n#endif\n")
    (ff / "ions.itp").write_text(
        "[ moleculetype ]\nNA  1\n\n[ atoms ]\n1  opls_407  1  NA  NA  1  1  22.98977\n\n"
        "[ moleculetype ]\nCL  1\n\n[ atoms ]\n1  opls_401  1  CL  CL  1  -1  35.453\n")
    return ff


def protein_itp(path: Path, name="Protein_chain_A") -> None:
    lines = ["; generated by pdb2gmx (toy)", "[ moleculetype ]", f"{name}  3", "", "[ atoms ]"]
    n = 0
    types = {"N": ("opls_001", 14.0067), "CA": ("opls_002", 12.011), "C": ("opls_002", 12.011),
             "O": ("opls_003", 15.9994)}
    for r, rn in enumerate(PROTEIN_RES, 1):
        for a in PROTEIN_ATOMS:
            n += 1
            q = 1.0 if (rn == "LYS" and a == "N") else 0.0
            t, m = types[a]
            lines.append(f"{n:6d} {t:>10s} {r:6d} {rn:>6s} {a:>6s} {n:6d} {q:10.4f} {m:10.4f}")
    lines += ["", "[ bonds ]"] + [f"{i} {i + 1} 1" for i in range(1, n)]
    lines += ["", "#ifdef POSRES", '#include "posre_Protein_chain_A.itp"', "#endif"]
    path.write_text("\n".join(lines) + "\n")


def membrane_itp(path: Path, name="DPP") -> None:
    lines = ["[ moleculetype ]", f"{name}  3", "", "[ atoms ]"]
    n = 0
    tm = {"N4": ("opls_001", 14.0067, 0.5), "P8": ("opls_004", 30.97376, -0.5),
          "C20": ("opls_002", 12.011, 0.0), "C30": ("opls_002", 12.011, 0.0)}
    for r in range(1, N_LIPIDS + 1):
        for a in LIPID_ATOMS:
            n += 1
            t, m, q = tm[a]
            lines.append(f"{n:6d} {t:>10s} {r:6d} {'DPP':>6s} {a:>6s} {n:6d} {q:10.4f} {m:10.4f}")
    lines += ["", "[ bonds ]"]
    for r in range(N_LIPIDS):
        b = 4 * r + 1
        lines += [f"{b} {b + 1} 1", f"{b + 1} {b + 2} 1", f"{b + 2} {b + 3} 1"]
    path.write_text("\n".join(lines) + "\n")


def ligand_itp(path: Path, *, name="TOL", inline_atomtypes=True, prefix="", charge_shift=0.0,
               ligpargen_header=True) -> None:
    names, el, _, bonds = toluene_geometry()
    lines = []
    if ligpargen_header:
        lines += [";", "; GENERATED BY LigParGen Server", "; Jorgensen Lab @ Yale University", ";"]
    types = [f"{prefix}opls_{800 + k}" for k in range(len(names))]
    if inline_atomtypes:
        lines += ["[ atomtypes ]"]
        for t, e in zip(types, el):
            sig, eps = (0.355, 0.29288) if e == "C" else (0.242, 0.12552)
            lines.append(f"  {t}  {e}{t[-3:]}  {MASS[e]:.4f}  0.000  A  {sig:.5E}  {eps:.5E}")
    lines += ["", "[ moleculetype ]", f"{name}  3", "", "[ atoms ]"]
    charges = [-0.115 if e == "C" else 0.0944 for e in el]
    charges[6] = -0.0651                                 # total +0.0001 e: a rounded LigParGen-like residue
    charges[0] += charge_shift
    for k, (nm, e) in enumerate(zip(names, el), 1):
        lines.append(f"{k:6d} {types[k - 1]:>14s} 1 {name:>5s} {nm:>5s} 1 {charges[k - 1]:9.4f} {MASS[e]:9.4f}")
    lines += ["", "[ bonds ]"] + [f"{i + 1} {j + 1} 1 0.14 300000" for i, j in bonds]
    path.write_text("\n".join(lines) + "\n")


def ligand_param_gro(path: Path, name="TOL") -> None:
    names, _, xyz, _ = toluene_geometry()
    write_gro(path, [Seg(name, names, xyz + PARAM_GRO_OFFSET)], box=(6.0, 6.0, 6.0),
              title="LIGPARGEN GENERATED GRO FILE")


PARAM_GRO_OFFSET = 3.0          # ligand_param_gro places the molecule at xyz + 3.0 nm


def ligand_pose_seg(resname="TOLU", *, shuffle=True, rot_seed=7, center=(2.0, 4.0, 4.0),
                    in_place: bool = False) -> Seg:
    """Coordinate-only heavy-atom pose.  ``in_place``: exactly the parameterized
    geometry's heavy atoms (no rotation/translation) — transfer is redundant."""
    names, el, xyz, _ = toluene_geometry()
    heavy = [i for i, e in enumerate(el) if e != "H"]
    if in_place:
        coords = np.round(xyz[heavy] + PARAM_GRO_OFFSET, 3)
    else:
        coords = xyz[heavy] @ rotation(rot_seed).T + np.array(center)
    pose_names = [f"C{k + 1}" for k in range(len(heavy))]
    order = list(range(len(heavy)))
    if shuffle:
        order = [3, 6, 0, 5, 1, 4, 2]
    return Seg(resname, [pose_names[i] for i in order], coords[order])


def wrong_ligand_seg(resname="HEPT", center=(2.0, 4.0, 4.0)) -> Seg:
    """A C7 zig-zag chain: same heavy composition as toluene, different bond graph."""
    xyz = np.array([[0.126 * k, 0.073 * (k % 2), 0.0] for k in range(7)]) + np.array(center)
    return Seg(resname, [f"C{k + 1}" for k in range(7)], xyz)


def ligand_full_seg(name="TOL", center=(2.0, 4.0, 4.0)) -> Seg:
    names, _, xyz, _ = toluene_geometry()
    return Seg(name, names, xyz + np.array(center))


def master_top(path: Path, molecules: list[tuple[str, int]], includes: list[str]) -> None:
    lines = ['#include "toyff.ff/forcefield.itp"'] + [f'#include "{i}"' for i in includes]
    lines += ["", "[ system ]", "toy", "", "[ molecules ]"] + [f"{n:<16s}{c}" for n, c in molecules]
    path.write_text("\n".join(lines) + "\n")


def mdrun_log(path: Path, natoms: int, deffnm="md") -> None:
    path.write_text("                      :-) GROMACS - gmx mdrun, 2025.2 (-:\n\n"
                    "Executable:   /usr/local/gromacs/bin/gmx\n"
                    "Command line:\n"
                    f"  gmx mdrun -v -deffnm {deffnm}\n\n"
                    f"There are: {natoms} Atoms\n")


# ── scenario builder ─────────────────────────────────────────────────────────

def build(root: Path, *, protein: str = "gro_itp", membrane: bool = True, ligand: Optional[str] = "pose",
          ligand_param: bool = True, water: int = 0, ions: tuple[int, int] = (0, 0),
          master: bool = False, simulation: bool = False, coord_name="system.gro",
          ligand_itp_name="TOLitp", collide: bool = True) -> dict:
    """Write a toy project.

    ``ligand``: None | "pose" (coordinate-only, rotated + translated) | "pose_in_place"
    (coordinate-only, already at the parameterized geometry) | "wrong" (different
    molecule, same composition) | "integrated".
    """
    root.mkdir(parents=True, exist_ok=True)
    info: dict = {}
    ff_dir(root, collide=collide)
    segs: list[Seg] = []
    if protein:
        segs += protein_segs()
    if protein == "gro_itp":
        protein_itp(root / "topol_Protein_chain_A.itp")
    if membrane:
        segs += lipid_segs()
        membrane_itp(root / "topol_DPP.itp")
    if ligand == "pose":
        segs.append(ligand_pose_seg())
    elif ligand == "pose_in_place":
        segs.append(ligand_pose_seg(in_place=True))
    elif ligand == "wrong":
        segs.append(wrong_ligand_seg())
    elif ligand == "integrated":
        segs.append(ligand_full_seg())
    if ligand_param and ligand in ("pose", "pose_in_place", "wrong", None):
        ligand_itp(root / ligand_itp_name)
        ligand_param_gro(root / "TOL_ligpargen.gro")
    if ligand == "integrated":
        ligand_itp(root / "tol.itp", inline_atomtypes=False, prefix="TOL_")
        at = ["[ atomtypes ]"]
        names, el, _, _ = toluene_geometry()
        for k, e in enumerate(el):
            sig, eps = (0.355, 0.29288) if e == "C" else (0.242, 0.12552)
            at.append(f"  TOL_opls_{800 + k}  {e}{800 + k}  {MASS[e]:.4f}  0.000  A  {sig:.5E}  {eps:.5E}")
        (root / "tol_atomtypes.itp").write_text("\n".join(at) + "\n")
    segs += water_segs(water)
    na, cl = ions
    for i in range(na):
        segs.append(Seg("NA", ["NA"], np.array([[0.3 + 0.3 * i, 5.8, 8.5]])))
    for i in range(cl):
        segs.append(Seg("CL", ["CL"], np.array([[0.3 + 0.3 * i, 5.5, 8.5]])))
    if protein == "pdb":
        write_pdb(root / "protein.pdb", protein_segs(), cryst=None)
        info["n_atoms"] = None
    else:
        info["n_atoms"] = write_gro(root / coord_name, segs, box=(6.0, 6.0, 12.0))
    if master:
        mols, inc = [], []
        if protein:
            mols.append(("Protein_chain_A", 1)); inc.append("topol_Protein_chain_A.itp")
        if membrane:
            mols.append(("DPP", 1)); inc.append("topol_DPP.itp")
        if ligand == "integrated":
            mols.append(("TOL", 1)); inc = ["tol_atomtypes.itp"] + inc + ["tol.itp"]
        inc += ["toyff.ff/water.itp", "toyff.ff/ions.itp"]
        if water:
            mols.append(("SOL", water))
        if na:
            mols.append(("NA", na))
        if cl:
            mols.append(("CL", cl))
        master_top(root / "topol.top", mols, inc)
    if simulation:
        write_gro(root / "md.gro", segs, box=(6.0, 6.0, 12.0), velocities=True)
        mdrun_log(root / "md.log", info["n_atoms"])
    return info
