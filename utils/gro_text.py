"""Text-level GRO primitives shared by the mutation layers (byte-preserving).

    read_gro_text / write_gro_text   keep atom records verbatim
    has_velocities / strip_velocities
    delete_atom_lines                remove whole records, keep the rest byte-identical

Atom-serial gaps left by deletions are valid GRO (GROMACS does not use the
serial field); only insertions renumber downstream serials (see
``core.ligand_ops.gro_splice``).
"""
from __future__ import annotations

from dataclasses import dataclass


class GroTextError(ValueError):
    pass


@dataclass
class GroText:
    title: str
    atom_lines: list[str]
    box_line: str

    @property
    def n_atoms(self) -> int:
        return len(self.atom_lines)


def read_gro_text(text: str) -> GroText:
    lines = text.splitlines()
    if len(lines) < 3:
        raise GroTextError("too few lines for a GRO file")
    n = int(lines[1].strip())
    if len(lines) < n + 3:
        raise GroTextError(f"declared {n} atoms but the file is truncated")
    return GroText(title=lines[0], atom_lines=lines[2:2 + n], box_line=lines[2 + n])


def has_velocities(g: GroText) -> bool:
    """True if atom records carry the three velocity fields (columns 45-68)."""
    for line in g.atom_lines[:200]:
        if len(line.rstrip()) >= 68:
            try:
                float(line[44:52]); float(line[52:60]); float(line[60:68])
                return True
            except ValueError:
                continue
    return False


def write_gro_text(g: GroText) -> str:
    return "\n".join([g.title, f"{g.n_atoms:5d}", *g.atom_lines, g.box_line]) + "\n"


def strip_velocities(g: GroText) -> GroText:
    return GroText(title=g.title, atom_lines=[line[:44] for line in g.atom_lines], box_line=g.box_line)


def delete_atom_lines(g: GroText, indices) -> GroText:
    """Remove the atom records at 0-based ``indices``; every other line is kept verbatim."""
    drop = set(int(i) for i in indices)
    if any(i < 0 or i >= g.n_atoms for i in drop):
        raise GroTextError("atom index out of range")
    return GroText(title=g.title, atom_lines=[l for k, l in enumerate(g.atom_lines) if k not in drop],
                   box_line=g.box_line)
