"""Byte-preserving in-place replacement of one residue in a GRO file.

Lines outside the replaced residue are kept verbatim except the atom-serial
field (columns 16-20), which is renumbered downstream when the atom count
changes (serials wrap modulo 100000 exactly as GROMACS writes them).  Title
and box lines are untouched.
"""
from __future__ import annotations

import numpy as np

from utils.gro_text import (  # noqa: F401  (re-exported S3 API)
    GroText, GroTextError, has_velocities, read_gro_text, strip_velocities, write_gro_text,
)


class GroSpliceError(ValueError):
    pass


def format_atom(resnum: int, resname: str, atomname: str, serial: int, xyz) -> str:
    x, y, z = (float(v) for v in xyz)
    return f"{resnum % 100000:5d}{resname:<5s}{atomname:>5s}{serial % 100000:5d}{x:8.3f}{y:8.3f}{z:8.3f}"


def _with_serial(line: str, serial: int) -> str:
    return line[:15] + f"{serial % 100000:5d}" + line[20:]


def splice_residue(g: GroText, start: int, end: int, *, resnum: int, resname: str,
                   atom_names: list[str], coords: np.ndarray) -> GroText:
    """Replace atoms ``[start, end)`` (0-based) by the given atoms, in the given order."""
    if not (0 <= start < end <= g.n_atoms):
        raise GroSpliceError(f"invalid residue range [{start}, {end}) for {g.n_atoms} atoms")
    if len(atom_names) != len(coords):
        raise GroSpliceError("atom names / coordinates length mismatch")
    new_block = [format_atom(resnum, resname, name, start + 1 + k, xyz)
                 for k, (name, xyz) in enumerate(zip(atom_names, coords))]
    shift = len(new_block) - (end - start)
    tail = g.atom_lines[end:]
    if shift:
        first = start + len(new_block)
        tail = [_with_serial(line, first + 1 + k) for k, line in enumerate(tail)]
    return GroText(title=g.title, atom_lines=g.atom_lines[:start] + new_block + tail, box_line=g.box_line)


