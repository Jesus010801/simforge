"""Read-only layout of the assembly execution workspace.

``<root>/.simforge/assembly/`` is written only by ``simforge assemble
--execute`` (``core.assembly_execution``).  The reasoning layer merely knows
where to *read* it: generated molecular artifacts and their provenance
sidecars, attestations, the journal and persisted decision answers.  No other
hidden directory is ever scanned.
"""
from __future__ import annotations

from pathlib import Path

WORKSPACE_REL = Path(".simforge") / "assembly"
ARTIFACTS = "artifacts"
ATTESTATIONS = "attestations"
RUNS = "runs"
JOURNAL = "journal.jsonl"
DECISIONS = "assembly_decisions.yaml"
LOCK = "lock"


class WorkspaceLayout:
    def __init__(self, root: Path):
        self.root = Path(root).resolve()
        self.dir = self.root / WORKSPACE_REL

    @property
    def artifacts(self) -> Path:
        return self.dir / ARTIFACTS

    @property
    def attestations(self) -> Path:
        return self.dir / ATTESTATIONS

    @property
    def runs(self) -> Path:
        return self.dir / RUNS

    @property
    def journal(self) -> Path:
        return self.dir / JOURNAL

    @property
    def decisions(self) -> Path:
        return self.dir / DECISIONS

    @property
    def lock(self) -> Path:
        return self.dir / LOCK

    def exists(self) -> bool:
        return self.dir.is_dir()

    def rel(self, path: Path) -> str:
        """Path relative to the project root (POSIX), or absolute when outside it."""
        p = Path(path).resolve()
        try:
            return p.relative_to(self.root).as_posix()
        except ValueError:
            return str(p)
