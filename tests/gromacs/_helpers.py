"""Shared helpers for the core.gromacs tests."""
from __future__ import annotations

import hashlib
import shutil
from pathlib import Path

import pytest

from core.gromacs.runner import gmx_available

FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "gromacs_tiny"
HAVE_GMX = gmx_available("gmx")
requires_gmx = pytest.mark.skipif(not HAVE_GMX, reason="needs a GROMACS gmx binary on PATH")


def tree_hash(root: Path) -> str:
    h = hashlib.sha256()
    for p in sorted(Path(root).rglob("*")):
        h.update(str(p.relative_to(root)).encode())
        if p.is_file():
            h.update(p.read_bytes())
    return h.hexdigest()


def copy_tiny(dst: Path) -> Path:
    dst.mkdir(parents=True, exist_ok=True)
    for f in FIXTURE.iterdir():
        shutil.copy(f, dst / f.name)
    return dst


def staging_dirs(root: Path) -> list[Path]:
    return sorted(Path(root).glob(".simforge-staging-*"))
