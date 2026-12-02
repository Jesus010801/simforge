"""Assembly workspace writer: creation, exclusive lock, deterministic names, run snapshots.

Layout (``<root>/.simforge/assembly/``)::

    artifacts/      generated molecular artifacts + provenance sidecars
                    (<operation-slug>-<key12>.<ext>; key = hash(operation,
                    normalized request, input content digests))
    attestations/   <facet>-<id16>.json (immutable; stale ones are kept)
    runs/<run_id>/  observation-NNN.json (immutable snapshots) + report.json
    journal.jsonl   append-only execution history
    assembly_decisions.yaml
    lock            exclusive; one ``--execute`` at a time

The workspace is created lazily — only immediately before the first write —
so a run that has nothing to do writes nothing at all.  Nothing outside this
directory is ever written, and no existing file is ever overwritten.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import secrets
import socket
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

from core.assembly.workspace import WorkspaceLayout


class LockHeld(RuntimeError):
    pass


class SnapshotExists(RuntimeError):
    pass


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def new_run_id() -> str:
    return datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + secrets.token_hex(3)


def call_key(operation: str, request: dict[str, Any], inputs: dict[str, str]) -> str:
    """Deterministic key of one operation call: same operation + request + input content
    -> same key (and the same output names, hence provenance-verified reuse)."""
    doc = {"operation": operation, "request": request, "inputs": dict(sorted(inputs.items()))}
    return hashlib.sha256(json.dumps(doc, sort_keys=True, separators=(",", ":"), default=str).encode()).hexdigest()


def slug(operation: str) -> str:
    return re.sub(r"[^a-z0-9]+", "-", operation.lower()).strip("-")


class Workspace(WorkspaceLayout):
    def __init__(self, root: Path):
        super().__init__(root)
        self._locked_by: Optional[str] = None

    # ── creation / lock ─────────────────────────────────────────────────────
    def create(self) -> None:
        for d in (self.dir, self.artifacts, self.attestations, self.runs):
            d.mkdir(parents=True, exist_ok=True)

    def acquire(self, run_id: str) -> None:
        self.create()
        info = {"run_id": run_id, "pid": os.getpid(), "host": socket.gethostname(), "created_at": now()}
        try:
            fd = os.open(self.lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
        except FileExistsError:
            raise LockHeld(self._holder()) from None
        with os.fdopen(fd, "w") as fh:
            json.dump(info, fh)
        self._locked_by = run_id

    def _holder(self) -> str:
        try:
            info = json.loads(self.lock.read_text())
        except (OSError, ValueError):
            return f"{self.rel(self.lock)} exists (unreadable)"
        alive = None
        if info.get("host") == socket.gethostname():
            try:
                os.kill(int(info.get("pid", -1)), 0)
                alive = True
            except (OSError, ValueError):
                alive = False
        msg = f"another assemble --execute holds {self.rel(self.lock)} (run {info.get('run_id')}, pid {info.get('pid')})"
        if alive is False:
            msg += "; that process no longer exists — remove the lock file if no run is active"
        return msg

    def release(self) -> None:
        if self._locked_by is None:
            return
        try:
            info = json.loads(self.lock.read_text())
            if info.get("run_id") == self._locked_by:
                self.lock.unlink()
        except (OSError, ValueError):
            pass
        self._locked_by = None

    @property
    def locked(self) -> bool:
        return self._locked_by is not None

    # ── names ───────────────────────────────────────────────────────────────
    def artifact_path(self, operation: str, key: str, ext: str) -> Path:
        ext = ext if ext.startswith(".") else "." + ext
        return self.artifacts / f"{slug(operation)}-{key[:12]}{ext}"

    def run_dir(self, run_id: str) -> Path:
        return self.runs / run_id

    def write_once(self, path: Path, text: str) -> Path:
        """Create ``path`` exclusively — snapshots and attestations are never rewritten."""
        path.parent.mkdir(parents=True, exist_ok=True)
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
        except FileExistsError:
            raise SnapshotExists(str(path)) from None
        with os.fdopen(fd, "w") as fh:
            fh.write(text)
            fh.flush()
            os.fsync(fh.fileno())
        return path
