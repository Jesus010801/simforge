"""PDB variants for the S6a protein-topology tests (column-exact edits of the small fixtures)."""
from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Callable, Optional

from core.provenance import gromacs_data_prefix

SMALL = Path(__file__).resolve().parents[1] / "fixtures" / "protein_small"


def oplsaa() -> Optional[Path]:
    data = gromacs_data_prefix()
    d = None if data is None else Path(data) / "oplsaa.ff"
    return d if d is not None and (d / "forcefield.itp").is_file() else None


def atoms(name: str) -> list[str]:
    return [l.rstrip("\n") for l in (SMALL / name).read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]


def resnum(line: str) -> int:
    return int(line[22:26])


def write(path: Path, lines: list[str]) -> Path:
    path.write_text("\n".join(lines) + "\nEND\n")
    return path


def with_ter(lines: list[str]) -> list[str]:
    """One TER after every chain-id change and at the end."""
    out = []
    for i, l in enumerate(lines):
        out.append(l)
        if i + 1 == len(lines) or lines[i + 1][21] != l[21]:
            out.append("TER")
    return out


def edit(lines: list[str], pred: Callable[[str], bool], fn: Callable[[str], str]) -> list[str]:
    return [fn(l) if pred(l) else l for l in lines]


def rename_residue(lines: list[str], num: int, new: str) -> list[str]:
    return edit(lines, lambda l: resnum(l) == num, lambda l: l[:17] + f"{new:<4s}" + l[21:])


def set_altloc(line: str, alt: str, occ: float) -> str:
    line = line.ljust(66)
    return line[:16] + alt + line[17:54] + f"{occ:6.2f}" + line[60:]


def shift(line: str, dx_ang: float) -> str:
    return line[:30] + f"{float(line[30:38]) + dx_ang:8.3f}" + line[38:]


def with_altloc(lines: list[str], num: int, atom: str, occ_a: float, occ_b: float) -> list[str]:
    """Residue ``num``'s ``atom`` as two conformers A / B (B shifted 0.3 A)."""
    out = []
    for l in lines:
        if resnum(l) == num and l[12:16].strip() == atom:
            out += [set_altloc(l, "A", occ_a), set_altloc(shift(l, 0.3), "B", occ_b)]
        else:
            out.append(l)
    return out


def ligand_lines(x_ang: float = 400.0, resname: str = "LIG", chain: str = "X") -> list[str]:
    return [f"HETATM 9001  C1  {resname} {chain} 901    {x_ang:8.3f}  40.000  40.000  1.00  0.00           C",
            f"HETATM 9002  O1  {resname} {chain} 901    {x_ang + 1.2:8.3f}  40.000  40.000  1.00  0.00           O"]


def protonated(src: Path, dst: Path, gmx: str = "gmx") -> Path:
    """A hydrogen-complete copy of ``src`` (written by pdb2gmx itself, OPLS-AA names)."""
    work = dst.parent / (dst.stem + "_work")
    work.mkdir(parents=True, exist_ok=True)
    r = subprocess.run([gmx, "pdb2gmx", "-f", str(src), "-o", str(dst), "-p", str(work / "t.top"),
                        "-i", str(work / "p.itp"), "-ff", "oplsaa", "-water", "none", "-ignh"],
                       cwd=work, capture_output=True, text=True, input="")
    assert r.returncode == 0, r.stderr[-1500:]
    return dst
