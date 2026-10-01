"""Artifact discovery: walk the project root, sniff formats, fingerprint content.

Determinism: directory listing order never matters — entries are sorted by
their relative path before anything else happens, and every later tie-break
uses content ids.  Discovery is read-only and non-recursive: subdirectories
that are not force-field directories are reported, not scanned (a parent
directory holding several independent replicas is not one system).
"""
from __future__ import annotations

import hashlib
import os
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

from analysis.campaign.fingerprint import fingerprint_file
from core.assembly.adapters.sniff import is_forcefield_dir, sniff_file
from core.assembly.models import (
    ArtifactRecord, ArtifactStatus, Classification, Evidence, Strength,
)

_GMX_BACKUP_RE = re.compile(r"^#.+\.\d+#$")


@dataclass
class DiscoveredArtifact:
    record: ArtifactRecord
    abspath: Path


@dataclass
class Discovery:
    root: Path
    artifacts: list[DiscoveredArtifact] = field(default_factory=list)
    not_scanned: list[dict] = field(default_factory=list)

    def by_id(self, aid: str) -> DiscoveredArtifact:
        for a in self.artifacts:
            if a.record.id == aid:
                return a
        raise KeyError(aid)

    def of_format(self, *formats: str) -> list[DiscoveredArtifact]:
        return [a for a in self.artifacts if a.record.format in formats
                and a.record.status != ArtifactStatus.DUPLICATE
                and not a.record.summary.get("gromacs_backup")]


def _dir_digest(path: Path) -> tuple[str, int]:
    h = hashlib.sha256()
    total = 0
    for f in sorted(p for p in path.iterdir() if p.is_file()):
        fp = fingerprint_file(f)
        total += fp.size_bytes
        h.update(f"{f.name}:{fp.digest}\n".encode())
    return h.hexdigest(), total


def discover(root: Path, *, listdir: Optional[Callable[[Path], list[str]]] = None) -> Discovery:
    root = Path(root).resolve()
    names = list(listdir(root)) if listdir is not None else os.listdir(root)
    disc = Discovery(root=root)
    seen_digest: dict[str, str] = {}
    for name in sorted(names):
        if name.startswith("."):
            continue
        path = root / name
        if path.is_dir():
            if is_forcefield_dir(path):
                digest, size = _dir_digest(path)
                cls = Classification.from_evidence("ff_dir", [Evidence(
                    kind="content_signature", detail="directory containing forcefield.itp",
                    strength=Strength.DECISIVE)])
                rec = ArtifactRecord(id=digest[:12], path=name, sha256=digest, size_bytes=size,
                                     format="ff_dir", format_classification=cls)
                disc.artifacts.append(DiscoveredArtifact(rec, path))
            else:
                disc.not_scanned.append({"path": name, "reason": "subdirectory (discovery is non-recursive)"})
            continue
        if not path.is_file():
            continue
        try:
            fmt, cls = sniff_file(path)
            fp = fingerprint_file(path)
        except OSError as exc:          # e.g. a checkpoint rotated by a running mdrun
            disc.not_scanned.append({"path": name, "reason": f"unreadable during discovery: {exc}"})
            continue
        aid = fp.digest[:12]
        rec = ArtifactRecord(id=aid, path=name, sha256=fp.digest, fingerprint_mode=fp.mode,
                             size_bytes=fp.size_bytes, format=fmt, format_classification=cls)
        if _GMX_BACKUP_RE.match(name):
            rec.summary["gromacs_backup"] = True
            rec.status = ArtifactStatus.SUPERSEDED
            rec.status_reason = "GROMACS automatic backup (#name.N#) — history, not parsed"
        if fp.digest in seen_digest:
            n = sum(1 for a in disc.artifacts if a.record.sha256 == fp.digest) + 1
            rec.id = f"{aid}~{n}"
            rec.duplicate_of = seen_digest[fp.digest]
            rec.status = ArtifactStatus.DUPLICATE
            rec.status_reason = f"byte-identical to artifact {seen_digest[fp.digest]}"
        else:
            seen_digest[fp.digest] = aid
        disc.artifacts.append(DiscoveredArtifact(rec, path))
    return disc
