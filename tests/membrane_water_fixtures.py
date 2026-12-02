"""Synthetic membrane-water geometry fixtures (tracked).

``fixture``, ``molecular_tube`` and ``write_molecular_fixture`` are extracted
verbatim from the experimental ``tests/test_membrane_water_v2_protein_shield.py``
(which stays outside the production test set).  ``write_channel_system`` builds
on them to produce a complete GRO + topology for the transactional primitives.
"""
from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np

from validators.membrane_water_v2.cell import Lattice, PeriodicCell
from validators.membrane_water_v2.models import MembraneAtlas, SystemGeometry


def fixture(kind, axis=2, seam=False):
    cell=PeriodicCell(np.diag([6.,6.,6.]))
    lattice=Lattice.create(cell,.15)
    tangent=tuple(a for a in range(3) if a!=axis)
    xyz=lattice.points(np.arange(np.prod(lattice.shape))).reshape(*lattice.shape,3)
    center=np.array([3.,3.,3.]);center[tangent[0]]=0 if seam else 3
    delta=(xyz-center+3)%6-3
    r=np.hypot(delta[...,tangent[0]],delta[...,tangent[1]])
    height=delta[...,axis]
    radius=.85+.2*np.cos(height*2) if kind=='varying' else .85
    wall=(r>=radius)&(r<radius+.5)
    if kind=='none':wall[:]=False
    if kind=='solid':wall=r<1.1
    if kind=='gap':wall &= ~((delta[...,tangent[0]]>0)&(np.abs(delta[...,tangent[1]])<.3))
    if kind=='cavity':wall |= (r<.85)&(np.abs(height)>.65)
    if kind=='two':
        r1=np.hypot(delta[...,tangent[0]]-1.5,delta[...,tangent[1]])
        r2=np.hypot(delta[...,tangent[0]]+1.5,delta[...,tangent[1]])
        wall=((r1>=.6)&(r1<1.))|((r2>=.6)&(r2<1.))
    field=SimpleNamespace(lattice=lattice,nominal_free=~wall,possible_free=~wall,uncertain=np.zeros_like(wall))
    shape=tuple(lattice.shape[a] for a in tangent)
    mem=MembraneAtlas(axis,tangent,.5,np.full(shape,-1.8),np.full(shape,1.8),np.ones(shape,bool),cell.basis[:,axis])
    return field,mem,center


def molecular_tube():
    theta=np.arange(48)*2*np.pi/48
    z=np.arange(0,6,.15)
    coords=np.array([[3+np.cos(t),3+np.sin(t),h] for h in z for t in theta])
    n=len(coords)
    return SystemGeometry(PeriodicCell(np.diag([6.,6.,6.])),coords,np.full(n,.17),np.ones(n,np.uint8),('C',)*n,np.arange(n),np.ones(n,bool))


def write_molecular_fixture(path):
    g=molecular_tube()
    atoms=[(i+1,'ALA','C',*p) for i,p in enumerate(g.coordinates)]
    for x in [.5,2.5,4.5]:
        for y in [.5,2.5,4.5]:
            for z in [1.6,4.4]:
                atoms.append((len(atoms)+1,'DPP','P',x,y,z))
    # Protected, lateral, bulk, clash, uncertain lumen boundary.
    points=np.array([[3,3,3],[5,3,3],[5,3,5.5],[4,3,3],[3.6,3,3]])
    for i,p in enumerate(points):
        for name,shift in [('OW',[0,0,0]),('HW1',[.01,0,0]),('HW2',[0,.01,0])]:
            atoms.append((9000+i,'SOL',name,*(p+shift)))
    lines=['molecular shield fixture',str(len(atoms))]
    for i,(rid,rn,an,x,y,z) in enumerate(atoms):
        lines.append(f'{rid:5d}{rn:<5}{an:>5}{i+1:5d}{x:8.3f}{y:8.3f}{z:8.3f}')
    path.write_text('\n'.join(lines+['6.0 6.0 6.0'])+'\n')
    return path


# ── complete channel system (GRO + TOP) for core.membrane_ops ──────────────

#: water oxygen positions and their intended geometric category
CHANNEL_WATERS = (
    ((3.0, 3.0, 3.0), "protein_internal_core"),   # inside the lumen
    ((3.6, 3.0, 3.0), "protein_internal_core"),   # lumen, near the wall
    ((5.0, 3.0, 3.0), "external_core"),           # lateral membrane core
    ((5.0, 3.0, 5.5), "outside_core"),            # bulk
    ((4.0, 3.0, 3.0), "hard_clash"),              # on a wall atom
    ((3.72, 3.0, 3.0), "protein_excluded_core"),  # within the probe of the wall, no hard clash
    ((1.0, 1.0, 0.3), "outside_core"),            # bulk, other side
)


def _ring_atoms():
    return molecular_tube().coordinates


def write_channel_system(root: Path, *, velocities: bool = False, shift=(0.0, 0.0, 0.0),
                         water_order=None, reimage_protein: bool = False, box=(6.0, 6.0, 6.0),
                         triclinic: bool = False, chains: int = 1) -> dict:
    """Protein tube (one moleculetype, 1920 one-atom ALA residues), a DPP-like membrane
    (ONE moleculetype holding 18 lipid residues: ``DPP 1``) and 7 waters."""
    root.mkdir(parents=True, exist_ok=True)
    L = np.array(box)
    ring = _ring_atoms()
    heads = [(x, y, z) for x in (.5, 2.5, 4.5) for y in (.5, 2.5, 4.5) for z in (1.6, 4.4)]
    order = list(range(len(CHANNEL_WATERS))) if water_order is None else list(water_order)
    sh = np.array(shift, float)
    lines, n = [], 0

    def add(resnum, resname, name, xyz, image=(0, 0, 0)):
        """Shift by ``shift``, wrap into the box, then optionally place in another periodic image."""
        nonlocal n
        n += 1
        p = (np.array(xyz, float) + sh) % L + L * np.array(image)
        v = "  0.1000 -0.2000  0.0300" if velocities else ""
        lines.append(f"{resnum % 100000:5d}{resname:<5s}{name:>5s}{n % 100000:5d}{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}{v}")

    for i, p in enumerate(ring):
        add(i + 1, "ALA", "C", p, image=(1, 0, 0) if (reimage_protein and i % 2) else (0, 0, 0))
    for k, h in enumerate(heads):
        add(k + 1, "DPP", "P", h)
    for j, w in enumerate(order):
        o = np.array(CHANNEL_WATERS[w][0])
        for name, d in (("OW", (0, 0, 0)), ("HW1", (.0957, 0, 0)), ("HW2", (-.024, .0927, 0))):
            add(9000 + j, "SOL", name, o + np.array(d))
    box_line = "   " + "   ".join(f"{b:.5f}" for b in box)
    if triclinic:
        box_line += "   0.00000   0.00000   0.00000   0.00000   1.00000   0.00000"
    (root / "system.gro").write_text("\n".join(["channel fixture", f"{n:5d}", *lines, box_line]) + "\n")

    per = len(ring) // chains
    names = ["Protein"] if chains == 1 else [f"Protein_chain_{chr(65 + c)}" for c in range(chains)]
    prot = []
    for c, mol in enumerate(names):
        prot += ["[ moleculetype ]", f"{mol}  3", "", "[ atoms ]"]
        prot += [f"{i + 1:6d}  opls_135  {c * per + i + 1:5d}  ALA  C  {i + 1:5d}  0.000  12.011" for i in range(per)]
        prot.append("")
    (root / "protein.itp").write_text("\n".join(prot) + "\n")
    memb = ["[ moleculetype ]", "DPP  3", "", "[ atoms ]"]
    memb += [f"{k + 1:6d}  opls_440  {k + 1:5d}  DPP  P  {k + 1:5d}  0.000  30.974" for k in range(len(heads))]
    (root / "dpp.itp").write_text("\n".join(memb) + "\n")
    (root / "water.itp").write_text(
        "[ moleculetype ]\nSOL  2\n\n[ atoms ]\n1 opls_116 1 SOL OW 1 -0.8476 15.9994\n"
        "2 opls_117 1 SOL HW1 1 0.4238 1.008\n3 opls_117 1 SOL HW2 1 0.4238 1.008\n\n"
        "[ settles ]\n1 1 0.1 0.16330\n")
    (root / "topol.top").write_text(
        "[ defaults ]\n1 3 yes 0.5 0.5\n\n[ atomtypes ]\n"
        "opls_135 CT 12.011 0.0 A 3.5e-01 2.76e-01\nopls_440 P 30.974 0.0 A 3.74e-01 8.37e-01\n"
        "opls_116 OW 15.9994 0.0 A 3.166e-01 6.50e-01\nopls_117 HW 1.008 0.0 A 0.0 0.0\n\n"
        '#include "protein.itp"\n#include "dpp.itp"\n#include "water.itp"\n\n'
        "[ system ]\nchannel fixture\n\n[ molecules ]\n" + "".join(f"{m}  1\n" for m in names) +
        "DPP  1\nSOL  %d\n" % len(order))
    return {"order": order, "n_atoms": n}
