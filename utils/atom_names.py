"""Atom-name primitives shared by the analysis and assembly layers.

Kept dependency-free so low-level layers (``core.assembly``) and higher ones
(``analysis.campaign``) can share one rule instead of importing each other's
private helpers.
"""
from __future__ import annotations


def is_heavy_atom_name(atom_name: str) -> bool:
    """Heavy (non-hydrogen) atom by name: leading digits stripped, first letter not ``H``.

    A naming heuristic for formats without an element column (GRO); callers
    that need chemical certainty must use masses or explicit elements.
    """
    name = atom_name.lstrip("0123456789")
    return bool(name) and name[0].upper() != "H"
