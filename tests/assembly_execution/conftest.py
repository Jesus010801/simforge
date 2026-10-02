from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from tests.assembly import _toy


def tree_hash(root: Path) -> str:
    """Every path, size, mtime and byte under ``root`` (hidden ones included)."""
    h = hashlib.sha256()
    for p in sorted(root.rglob("*")):
        st = p.lstat()
        h.update(f"{p.relative_to(root)}|{p.is_dir()}|{st.st_size}|{st.st_mtime_ns}".encode())
        if p.is_file():
            h.update(p.read_bytes())
    return h.hexdigest()


def user_files(root: Path) -> dict[str, str]:
    """Content of every file outside the assembly workspace."""
    return {str(p.relative_to(root)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(root.rglob("*")) if p.is_file() and ".simforge" not in p.parts}


def journal(root: Path) -> list[dict]:
    p = root / ".simforge/assembly/journal.jsonl"
    return [json.loads(l) for l in p.read_text().splitlines() if l.strip()] if p.is_file() else []


@pytest.fixture
def unsolvated(tmp_path) -> Path:
    """Protein + integrated ligand, master topology, no solvent: SOLVATE -> ADD_IONS -> PREFLIGHT."""
    root = tmp_path / "unsolvated"
    _toy.build(root, ligand="integrated", water=0, master=True, membrane=False)
    return root


@pytest.fixture
def membrane(tmp_path) -> Path:
    """Solvated membrane system: VALIDATE_MEMBRANE_CORE_WATER -> ADD_IONS -> PREFLIGHT."""
    root = tmp_path / "membrane"
    _toy.build(root, ligand="integrated", water=20, master=True)
    return root
